"""Physical residual rows, independent-parameter derivatives and display data.

Rows use delta = target - value and J = d(value - target)/dx. Their physical
weights determine the normal equations; optional reporting weights determine R.
The least-squares builder supplies lambda/A exactly once.
The smtbx Jacobian retains its riding approximation (dfix-weights.md section 6).

The rows are sparse (sparse_rows.py) and every kind of restraint makes its rows for all its items at once, in arrays
(docs/findings/restraint-speed.md).  `distance_and_gradient`, `volume_and_gradient`, `adp_projection` and
`adp_pair_value_and_gradient` are the formulas of one row; the tests compare the arrays with them.
"""
from dataclasses import dataclass, replace
from itertools import combinations

import numpy as np
from cctbx import adptbx, sgtbx
from cctbx.array_family import flex

from .shelx import insfile, restraints as source
from .sparse_rows import Rows, assemble


@dataclass(frozen=True)
class DisplayRow:
    kind: str
    atoms: tuple
    target: float
    value: float
    sigma: float
    record: object
    group: int | None = None        # SIMU and ISOR: the component, see ADP_COMPONENTS
    pair_indices: tuple = ()
    zero_target: bool = False
    variables: tuple = ()
    flat_values: tuple = ()
    flat_index: int = 0
    display_group: int | None = None


RULE_DIVISOR = 100

# Rotation parts of a fourfold site symmetry about z (identity included).
FOURFOLD_Z_ROTATIONS = frozenset((
    (1., 0., 0., 0., 1., 0., 0., 0., 1.),
    (0., -1., 0., 1., 0., 0., 0., 0., 1.),
    (-1., 0., 0., 0., -1., 0., 0., 0., 1.),
    (0., 1., 0., -1., 0., 0., 0., 0., 1.),
))


def effective_sigma(sigma, delta):
    """shelxl's sigma_eff = max(sigma', |delta|/100) of a restraint row (docs/findings/restraint-weight-rule.md).

    delta = target - value at the start of the cycle.  The normal equations use 1/sigma_eff^2;
    R and the restrained GooF keep 1/sigma'^2, sigma' being the sigma with its floor applied.
    """
    return np.maximum(sigma, np.abs(delta) / RULE_DIVISOR)


@dataclass(frozen=True)
class Distance:
    kind: str
    atoms: tuple
    target: object
    sigma: float
    lower_bound: bool
    record: object


@dataclass(frozen=True)
class Target:
    coefficient: float
    variable: int | None = None
    offset: float = 0.

    @classmethod
    def read(cls, written):
        value = abs(written)
        if value < 15:
            return cls(value)
        coded = insfile.Coded(value)
        return cls(coded.p, coded.m)

    def value(self, variables):
        return self.coefficient * (1 if self.variable is None else variables[self.variable] + self.offset)


@dataclass(frozen=True)
class ChiralVolume:
    atoms: tuple
    target: Target
    sigma: float
    record: object


def _chiv_neighbour_sets(ins, instruction, graph, centre):
    """The partners of a chiral centre, one list for each PART the volume is made in.

    An atom without a PART has the partners of its table.  A centre with a PART has one volume, of the partners in PART 0 and
    in its PART (the partners of other PARTs that `BIND m n` links to it do not count).  A centre in PART 0 has a volume for
    each PART that its partners are in: the partners in PART 0 and in that PART (a centre in PART 0 with a partner in PART 1
    and one in PART 2 has two volumes, each with its own).  Partners that are not 3 in every volume are not verified, but for
    the volumes with fewer than 3 where the bond table has 3 or more partners: those are none, and shelxl says nothing
    (`compile_chiv`)."""
    neighbours = graph.neighbours(centre.index)
    if centre.part:
        return [tuple(n for n in neighbours if not n.part or abs(n.part) == abs(centre.part))]
    parts = sorted({abs(n.part) for n in neighbours if n.part})
    if not parts:
        return [neighbours]
    return [tuple(n for n in neighbours if not n.part or abs(n.part) == p) for p in parts]


def _chiv_names(ins, neighbours):
    """The partners of a chiral centre by name, with their PART."""
    return ', '.join(insfile.display_name(ins.atoms[n.index]) + (' (PART %d)' % ins.atoms[n.index].part if ins.atoms[n.index].part < 0 else '')
                     for n in neighbours)


def compile_chiv(ins, xs, notes):
    from .shelx import connectivity
    instructions = [i for i in source.read_instructions(ins) if i.keyword == 'CHIV']
    if not instructions:
        return ()
    graph = connectivity.build(ins, xs)
    operations = {n.operation for a in ins.atoms for n in graph.neighbours(a.index)
                  if n.operation != source.IDENTITY}
    explicit_eqiv = any(r.keyword == 'EQIV' for r in ins.records)
    resolver = source.Resolver(ins)
    result, bad = [], 0
    first_atom = {}
    for a in ins.atoms:
        first_atom.setdefault(a.residue_number, a.index)
    for instruction in instructions:
        written, sigma = instruction.parameters
        if not instruction.tokens:
            continue        # (CHIV without atom names restrains nothing in shelxl)
        if abs(written) >= 15:
            if written not in (21.5, -21.5) or len(ins.fvar) < 2:
                raise insfile.ShelxError(instruction.record, 'Unverified CHIV free-variable target')
            target = Target(1.5, 2, -1. if written < 0 else 0.)
            if written < 0:
                target = Target(-1.5, 2, -1.)
        else:
            target = Target(written)
        resolved_items = resolver.resolve(instruction)
        if instruction.suffix and not instruction.suffix.isdigit():
            # a class or `*`: the residues in the order of the file, as for FLAT (shelxl)
            resolved_items = sorted(resolved_items, key=lambda item: first_atom.get(item.residue, len(ins.atoms)))
        # shelxl takes the names in turn and, for each, the residues of a class or `*` (C1 in every residue, then C2
        # in every residue)
        depth = max((len(item.selections) for item in resolved_items), default=0)
        centres = [centre for k in range(depth) for item in resolved_items
                   if k < len(item.selections) for centre in item.selections[k]]
        for centre in centres:
            if centre.symmetry is not None:
                raise insfile.ShelxError(instruction.record, 'Unverified CHIV symmetry equivalent centre %s' % ins.atoms[centre.index].label)
            if len(xs.site_symmetry_table().get(centre.index).matrices()) != 1:
                raise insfile.ShelxError(instruction.record, 'Unverified CHIV special-position centre %s' % ins.atoms[centre.index].label)
            for neighbours in _chiv_neighbour_sets(ins, instruction, graph, centre):
                if len(neighbours) < 3 <= len(graph.neighbours(centre.index)):
                    # partners of other PARTs are in the bond table but not in the volume: with fewer than 3 in
                    # the volume and 3 or more in the table, shelxl makes no volume and says nothing (a table of 2 or fewer is "Bad CHIV",
                    # and 4 or more in the volume as well; docs/findings/same.md)
                    continue
                if len(neighbours) != 3:
                    if len(neighbours) not in (2, 4):
                        raise insfile.ShelxError(instruction.record,
                            'Unverified CHIV coordination number for %s: %d partners (%s) (only 3 partners, or 2 or 4 that '
                            'shelxl ignores, are verified)' % (
                                insfile.display_name(ins.atoms[centre.index]), len(neighbours), _chiv_names(ins, neighbours)))
                    labels = ' '.join(ins.atoms[n.index].label for n in neighbours)
                    notes.append('** CHIV centre %s ignored; neighbours: %s **' % (ins.atoms[centre.index].label, labels))
                    bad += 1
                    continue
                special = [n for n in neighbours
                           if len(xs.site_symmetry_table().get(n.index).matrices()) != 1]
                if special:
                    identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
                    axis = (-1., 0., 0., 0., 1., 0., 0., 0., -1.)
                    rotations = frozenset(tuple(op.r().as_double()) for op in
                        xs.site_symmetry_table().get(special[0].index).matrices())
                    if (len(special) != 1 or rotations != frozenset((identity, axis))
                            or any(n.operation != source.IDENTITY for n in neighbours)):
                        labels = ', '.join(ins.atoms[n.index].label for n in special)
                        raise insfile.ShelxError(instruction.record,
                            'Unverified CHIV special-position neighbour ' + labels)
                names = [ins.atoms[n.index].name.upper() for n in neighbours]
                # shelxl orders them by the name alone, whatever residue they are in; two of the same name stay in
                # the order of its bond table, which is that of `graph` (findings/macromolecules.md).  Two images of one
                # atom were not tried
                if len({n.index for n in neighbours}) != 3:
                    raise insfile.ShelxError(instruction.record,
                        'Unverified CHIV neighbour ordering for %s: the partners %s include one atom twice' % (
                            insfile.display_name(ins.atoms[centre.index]), _chiv_names(ins, neighbours)))
                neighbours = tuple(n for _, n in sorted(zip(names, neighbours), key=lambda t: t[0]))
                if len(operations) == 1 and not explicit_eqiv:
                    neighbours = tuple(replace(n, symmetry=1) if n.operation in operations else n
                                       for n in neighbours)
                result.append(ChiralVolume((centre,) + neighbours, target, max(sigma, .0001), instruction.record))
    if bad:
        notes.append('** CHIV centres ignored: %d **' % bad)
    return tuple(result)


def volume_and_gradient(xs, atoms):
    """Scalar triple product and full fractional-coordinate derivatives."""
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    operations = [sgtbx.rt_mx(ref.operation) for ref in atoms]
    xyz = [orth @ np.array(op * xs.scatterers()[ref.index].site)
           for ref, op in zip(atoms, operations)]
    a, b, c = (p - xyz[0] for p in xyz[1:])
    ga, gb, gc = np.cross(b, c), np.cross(c, a), np.cross(a, b)
    gradients = (-ga-gb-gc, ga, gb, gc)
    full = np.zeros(xs.parameter_map().n_parameters)
    pm = xs.parameter_map()
    for ref, op, gradient in zip(atoms, operations, gradients):
        index = pm[ref.index].site
        if index >= 0:
            full[index:index+3] += gradient @ orth @ np.array(op.r().as_double()).reshape(3, 3)
    return float(a @ np.cross(b, c)), full


@dataclass(frozen=True)
class AdpPair:
    atoms: tuple
    sigma: float
    record: object
    order: int
    # RIGU only: shelxl leaves out the zz (bond-direction) row when the two
    # atomic numbers differ by 8 or more (1,2 and 1,3 pairs; decisions D72).
    skip_zz: bool = False


def _special_in_pairs(xs, graph, selected, n_orders):
    """The atoms on special positions among `selected` that are in some 1,2, 1,3 (or 1,4) pair of a DELU or RIGU."""
    special = [i for i in sorted(selected) if len(xs.site_symmetry_table().get(i).matrices()) != 1]
    if not special:
        return []
    involved = {ref.index for order in range(1, n_orders + 1)
                for pair in graph.pairs(order, selected=selected, identity_only=True, for_adp=True, include_shorter=True)
                for ref in pair}
    return [i for i in special if i in involved]


def _note_isotropic(graph, ins, instruction, selections, used, isotropic):
    """Add the record of a DELU or RIGU line without pairs to `isotropic` when the atoms that it selects would
    have some if they were anisotropic."""
    if used is None or isotropic is None or id(instruction.record) in used:
        return
    for selection in selections:
        heavy = {ref.index for ref in selection.atoms if not insfile._is_hydrogen(ins.atoms[ref.index])}
        if any(ins.atoms[i].is_isotropic for i in heavy) and any(
                graph.pairs(order, selected=heavy, identity_only=True, for_adp=True, include_shorter=True)
                for order in range(1, len(instruction.parameters) + 1)):
            isotropic.add(id(instruction.record))
            return


def compile_delu(ins, xs, used=None, isotropic=None):
    """Compile only DELU selections whose pair semantics have been checked.  `used` (a dict) gets, for the
    record of each line, the pairs (or atoms) that the line selects, whatever other lines select; `isotropic`
    (a set) the record of a line that has none because its atoms are isotropic."""
    from .shelx import connectivity
    instructions = [i for i in source.read_instructions(ins) if i.keyword == 'DELU']
    if not instructions:
        return ()
    graph = connectivity.build(ins, xs)
    resolver = source.Resolver(ins)
    pairs = {}
    for instruction in instructions:
        selections = resolver.resolve(instruction)
        for selection in selections:
            refs = selection.atoms
            if any(ref.symmetry is not None for ref in refs):
                raise insfile.ShelxError(instruction.record, 'Unverified DELU symmetry reference: ' + ', '.join(ins.atoms[r.index].label for r in refs if r.symmetry is not None))
            selected = {ref.index for ref in refs if not insfile._is_hydrogen(ins.atoms[ref.index])
                        and not ins.atoms[ref.index].is_isotropic}
            # (a special atom in no pair of the line, an isolated water for one, has no row and is not checked)
            special = _special_in_pairs(xs, graph, selected, len(instruction.parameters))
            if special:
                identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
                axis = (-1., 0., 0., 0., 1., 0., 0., 0., -1.)
                inversion = (-1., 0., 0., 0., -1., 0., 0., 0., -1.)
                rotations = frozenset(tuple(op.r().as_double()) for op in
                    xs.site_symmetry_table().get(special[0]).matrices())
                verified = (len(special) == 1 and len(refs) == len(selected) == 2
                            and not any(ins.atoms[ref.index].part for ref in refs)
                            and rotations in (frozenset((identity, axis)),
                                              frozenset((identity, inversion))))
                if not verified:
                    labels = ', '.join(ins.atoms[i].label for i in special)
                    raise insfile.ShelxError(instruction.record,
                        'Unverified DELU special position for ' + labels)
            for order, sigma in enumerate(instruction.parameters, 1):
                for pair in graph.pairs(order, selected=selected, identity_only=True,
                                        for_adp=True, include_shorter=True):
                    key = connectivity.pair_key(*pair)
                    sigma = max(abs(sigma), .001)
                    if used is not None:
                        used.setdefault(id(instruction.record), {})[key] = pair
                    # a pair that several DELU select is restrained once, with the smallest sigma (shelxl)
                    if key not in pairs or sigma < pairs[key].sigma:
                        pairs[key] = AdpPair(pair, sigma, instruction.record, order)
        _note_isotropic(graph, ins, instruction, selections, used, isotropic)
    return tuple(pairs.values())


def adp_u_star_coefficients(cell, cart_vector):
    """Coefficients of v.T Ucart v with respect to the six U-star components."""
    orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    v = orth.T @ np.asarray(cart_vector)
    return np.array([v[0]**2, v[1]**2, v[2]**2,
                     2*v[0]*v[1], 2*v[0]*v[2], 2*v[1]*v[2]])


def adp_pair_value_and_gradient(xs, atoms, coefficients):
    """An ADP component difference and its full U-star derivative."""
    full = np.zeros(xs.parameter_map().n_parameters)
    value = 0.
    for sign, ref in zip((1, -1), atoms):
        scatterer = xs.scatterers()[ref.index]
        value += sign * float(coefficients @ np.array(scatterer.u_star))
        index = xs.parameter_map()[ref.index].u_aniso
        if index >= 0:
            full[index:index+6] += sign * coefficients
    return value, full


def adp_independent_gradient(full, jacobian_transpose):
    """Chain a full ADP derivative through the refinement constraints."""
    return (jacobian_transpose * flex.double(full)).as_numpy_array().copy()


def adp_cell_scale(cell, record=None):
    """SHELXL's ADP projection scale, including triclinic cells."""
    angles = np.radians(cell.parameters()[3:])
    c, sine = np.cos(angles), np.sin(angles)
    volume_sq = 1 - c @ c + 2 * np.prod(c)
    denominator = 1 - c @ c + 2 * np.prod(sine)
    if not np.isfinite(denominator) or denominator <= 0:
        raise insfile.ShelxError(record, 'Unverified ADP projection for cell %s' % (cell.parameters(),))
    scale_sq = 3 * volume_sq / denominator
    if not np.isfinite(scale_sq) or scale_sq <= 0:
        raise insfile.ShelxError(record, 'Unverified ADP projection for cell %s' % (cell.parameters(),))
    return np.sqrt(scale_sq)


def compile_rigu(ins, xs, used=None, isotropic=None):
    """Compile verified RIGU pairs; the middle atom must be selected and anisotropic."""
    from .shelx import connectivity, sfac
    instructions = [i for i in source.read_instructions(ins) if i.keyword == 'RIGU']
    if not instructions:
        return ()
    graph = connectivity.build(ins, xs)
    resolver = source.Resolver(ins)
    pairs = {}
    for instruction in instructions:
        for sigma in instruction.parameters:
            if sigma < .001:
                raise insfile.ShelxError(instruction.record, 'RIGU sigma must be at least .001')
        selections = resolver.resolve(instruction)
        for selection in selections:
            refs = selection.atoms
            if any(ref.symmetry is not None for ref in refs):
                raise insfile.ShelxError(instruction.record, 'Unverified RIGU symmetry reference: ' + ', '.join(ins.atoms[r.index].label for r in refs if r.symmetry is not None))
            selected = {ref.index for ref in refs if not insfile._is_hydrogen(ins.atoms[ref.index])
                        and not ins.atoms[ref.index].is_isotropic}
            special = _special_in_pairs(xs, graph, selected, len(instruction.parameters))
            if special:
                identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
                axis = (-1., 0., 0., 0., 1., 0., 0., 0., -1.)
                inversion = (-1., 0., 0., 0., -1., 0., 0., 0., -1.)
                rotations = frozenset(tuple(op.r().as_double()) for op in
                    xs.site_symmetry_table().get(special[0]).matrices())
                verified = (len(special) == 1 and not any(ref.part for ref in refs)
                            and all(insfile._is_hydrogen(ins.atoms[ref.index]) or
                                    not ins.atoms[ref.index].is_isotropic for ref in refs)
                            and rotations in (frozenset((identity, axis)),
                                              frozenset((identity, inversion))))
                if not verified:
                    labels = ', '.join(ins.atoms[i].label for i in special)
                    raise insfile.ShelxError(instruction.record,
                        'Unverified RIGU special position for ' + labels)
            for order, sigma in enumerate(instruction.parameters, 1):
                for pair in graph.pairs(order, selected=selected, identity_only=True,
                                        for_adp=True, include_shorter=True):
                    key = connectivity.pair_key(*pair)
                    if used is not None:
                        used.setdefault(id(instruction.record), {})[key] = pair
                    if key not in pairs or sigma < pairs[key].sigma:
                        z_a, z_b = (sfac.electrons(ins, ins.atoms[ref.index].sfac - 1) for ref in pair)
                        pairs[key] = AdpPair(pair, sigma, instruction.record, order,
                                             skip_zz=sfac.rigu_skips_zz(z_a, z_b))
        _note_isotropic(graph, ins, instruction, selections, used, isotropic)
    return tuple(pairs.values())


def adp_projection(xs, atoms, record=None):
    """DELU projection and full U-star derivative, with direction held fixed."""
    cell = xs.unit_cell()
    orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    vector = orth @ (np.array(xs.scatterers()[atoms[0].index].site) -
                     np.array(xs.scatterers()[atoms[1].index].site))
    length = np.linalg.norm(vector)
    if length == 0:
        raise ValueError('DELU pair has zero separation')
    direction = vector / length
    t = adp_cell_scale(cell, record)
    projected = np.array([t * direction[0], t * direction[1], direction[2]])
    coefficients = adp_u_star_coefficients(cell, projected)
    return adp_pair_value_and_gradient(xs, atoms, coefficients)


# the names of the components of the SIMU and ISOR rows (DisplayRow.group)
ADP_COMPONENTS = ('Uiso', 'U11', 'U22', 'U33', 'U12', 'U13', 'U23')


@dataclass(frozen=True)
class SimilarAdp:
    kind: str
    atoms: tuple
    sigma: float
    record: object


def _pairs_within(xs, refs, limit):
    """The pairs (a, b) of `refs` (a before b, in the order of `combinations`) of two atoms whose distance, in the coordinates as
    they are (no symmetry), is at most `limit`.  The distances are made a block of atoms at a time, not for every pair in Python."""
    n = len(refs)
    if n < 2:
        return
    index = np.array([ref.index for ref in refs])
    sites = np.asarray(xs.scatterers().extract_sites().as_double().as_numpy_array()).reshape(-1, 3)[index]
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    block = max(1, (1 << 21) // n)
    for start in range(0, n - 1, block):
        end = min(start + block, n - 1)
        cart = (sites[start:end, None, :] - sites[None, :, :]) @ orth.T
        close = np.sqrt(np.einsum("ijk,ijk->ij", cart, cart)) <= limit
        close &= np.arange(n)[None, :] > np.arange(start, end)[:, None]
        close &= index[start:end, None] != index[None, :]
        for i, j in zip(*np.nonzero(close)):
            yield refs[start + i], refs[j]


def compile_similar_adp(ins, xs, used=None, isotropic=None):
    """Compile verified SIMU/ISOR selections in the input coordinate frame."""
    from .shelx import connectivity
    instructions = [i for i in source.read_instructions(ins) if i.keyword in ('SIMU', 'ISOR')]
    if not instructions:
        return ()
    graph = connectivity.build(ins, xs)
    resolver = source.Resolver(ins)
    selected_rows = {}
    for instruction in instructions:
        if instruction.keyword == 'SIMU':
            s, st, cutoff = instruction.parameters
        else:
            s, st = instruction.parameters
        for name, value in (('s', s), ('st', st)):
            prefix = f'{instruction.keyword} {name} {value:g}'
            if value < 0:
                raise insfile.ShelxError(instruction.record, f'{prefix} must not be negative')
            if value == 0 and instruction.keyword == 'SIMU':
                raise insfile.ShelxError(instruction.record, f'{prefix} must be positive')
            if 0 < value < .0001:
                raise insfile.ShelxError(instruction.record,
                    f'{prefix} is below .0001 (positive sigmas under .0001 are not supported)')
        if instruction.keyword == 'SIMU' and cutoff <= 0:
            raise insfile.ShelxError(instruction.record,
                                     f'SIMU dmax {cutoff:g} must be positive')
        atoms_of_isor = []
        for selection in resolver.resolve(instruction):
            # (an H or D atom that a SIMU names is restrained, as by shelxl; ISOR acts on anisotropic atoms only)
            named = instruction.keyword == 'SIMU' and instruction.tokens
            refs = tuple(r for r in selection.atoms if named or not insfile._is_hydrogen(ins.atoms[r.index]))
            if any(r.symmetry is not None for r in refs):
                raise insfile.ShelxError(instruction.record, 'Unverified ADP symmetry reference in %s: %s' % (instruction.keyword, ', '.join(ins.atoms[r.index].label for r in refs if r.symmetry is not None)))
            # (what follows looks at the atoms other than isotropic H and D: these have no constraint of their U, and SIMU
            # with them next to a special atom was compared with shelxl on a centre and a two-fold axis)
            checked = [r for r in refs if not (insfile._is_hydrogen(ins.atoms[r.index]) and ins.atoms[r.index].is_isotropic)]
            # a SIMU makes rows for the pairs of atoms within dmax only, so a special atom that is in none (an isolated
            # water for one) has nothing to check
            pairs = list(_pairs_within(xs, refs, cutoff + 1e-8)) if instruction.keyword == 'SIMU' else None
            paired = None if pairs is None else {atom.index for pair in pairs for atom in pair}
            for ref in checked:
                if paired is not None and ref.index not in paired:
                    continue
                operations = xs.site_symmetry_table().get(ref.index).matrices()
                if len(operations) == 1:
                    continue
                if instruction.keyword == 'ISOR' and ins.atoms[ref.index].is_isotropic:
                    # an isotropic atom has no ISOR row (it is skipped below), wherever it is and in whichever PART
                    # (docs/findings/cif-inputs.md)
                    continue
                if instruction.keyword == 'SIMU' and ins.atoms[ref.index].is_isotropic and not ref.part:
                    # the site symmetry does not constrain an isotropic U, so a row with it is the same as for an atom
                    # in a general position (compared with shelxl on a diagonal twofold axis with isotropic and
                    # anisotropic partners, findings/macromolecules.md)
                    continue
                rotations = frozenset(tuple(op.r().as_double()) for op in operations)
                identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
                supported = (
                    frozenset((identity, (-1., 0., 0., 0., 1., 0., 0., 0., -1.))),
                    frozenset((identity, (-1., 0., 0., 0., -1., 0., 0., 0., -1.))),
                    frozenset((identity, (1., 0., 0., 0., -1., 0., 0., 0., 1.))),
                    FOURFOLD_Z_ROTATIONS,
                )
                if instruction.keyword == 'ISOR':
                    # an anisotropic atom: any special position in PART 0 (the rows are those of its U, whatever the site
                    # constrains; docs/findings/cif-inputs.md, macromolecules.md); on a two-fold axis along y the PART may
                    # be any positive number
                    verified = not ref.part or (ref.part > 0 and rotations == supported[0])
                elif not any(r.part for r in checked):
                    # SIMU in PART 0: compared with shelxl on centres, two-fold axes along an axis and diagonal, and
                    # threefold axes, with isotropic and anisotropic partners and more than one special atom
                    verified = True
                else:
                    special_count = sum(len(xs.site_symmetry_table().get(r.index).matrices()) != 1
                                        for r in checked)
                    ordinary_parts = all(not r.part for r in checked if r.index != ref.index)
                    part_verified = (not ref.part or
                                     (ref.part == 1 and rotations == supported[0] and len(checked) == 2))
                    all_anisotropic = all(not ins.atoms[r.index].is_isotropic for r in checked)
                    mixed_pair = (len(checked) == 2 and not ref.part and rotations == supported[0]
                                  and not ins.atoms[ref.index].is_isotropic
                                  and sum(ins.atoms[r.index].is_isotropic for r in checked) == 1)
                    verified = (special_count == 1 and rotations in supported[:2]
                                and ordinary_parts and part_verified
                                and (all_anisotropic or mixed_pair))
                if not verified:
                    atom = ins.atoms[ref.index].label
                    raise insfile.ShelxError(instruction.record,
                        f'Unverified {instruction.keyword} special position for {atom}')
            if instruction.keyword == 'SIMU':
                terminal = {}
                for a, b in pairs:
                    for atom in (a.index, b.index):
                        if atom not in terminal:
                            terminal[atom] = graph.terminal(atom)
                    sigma = st if terminal[a.index] or terminal[b.index] else s
                    key = ('SIMU', min(a.index, b.index), max(a.index, b.index))
                    item = SimilarAdp('SIMU', (a, b), sigma, instruction.record)
                    if used is not None:
                        used.setdefault(id(instruction.record), {})[key] = (a, b)
                    if key not in selected_rows or sigma < selected_rows[key].sigma:
                        selected_rows[key] = item
            else:
                atoms_of_isor.extend(refs)
                for a in refs:
                    if ins.atoms[a.index].is_isotropic:
                        continue
                    sigma = st if graph.isor_end(a.index) else s
                    if sigma <= 0:
                        continue
                    key = ('ISOR', a.index)
                    item = SimilarAdp('ISOR', (a,), sigma, instruction.record)
                    if used is not None:
                        used.setdefault(id(instruction.record), {})[key] = (a,)
                    if key not in selected_rows or sigma < selected_rows[key].sigma:
                        selected_rows[key] = item
        if isotropic is not None and atoms_of_isor and all(ins.atoms[a.index].is_isotropic for a in atoms_of_isor):
            isotropic.add(id(instruction.record))
    return tuple(selected_rows.values())


@dataclass(frozen=True)
class Flat:
    atoms: tuple
    sigma: float
    record: object


def _part_groups(links, parts, what, record):
    """`parts` (signed PART numbers, in the order of their first atom in the list) in groups, for the PARTs that `BIND m n` links (links:
    source.part_links; the PARTs m and n themselves, not -m and -n).  Shelxl takes the last PART and, one after the other from the end,
    the PARTs that are linked to all of the group, and goes on with the PARTs left (BIND 1 2 and 2 3 make {3, 2} and {1}).  That was
    found for 3 PARTs or fewer, and for more where the PARTs that `BIND` links are linked each to each (a PART that no BIND links is a
    group of its own and stops nothing); where a PART is linked to some of a group of linked PARTs only (a chain, a star), the groups of
    shelxl depend on the places of the PARTs in a way that was not found."""
    linked = {part: {other for other in parts if frozenset((part, other)) in links} | {part} for part in parts}
    if len(parts) > 3 and any(linked[part] != linked[other] for part in parts for other in linked[part]):
        raise insfile.ShelxError(record, 'Unverified %s: BIND m n links some of the PARTs %s but not each to each (shelxl groups more '
                                 'than 3 PARTs of a chain or a star in an order not found; link every pair or none)'
                                 % (what, ', '.join(str(part) for part in parts)))
    todo, groups = list(reversed(parts)), []
    while todo:
        group = [todo.pop(0)]
        for part in list(todo):
            if all(part in linked[member] for member in group):
                group.append(part)
                todo.remove(part)
        groups.append(group)
    return groups


def _lists_of_parts(ins, atoms, what='FLAT or SAME', record=None):
    """The atom lists that shelxl makes of the atoms of a FLAT or SAME, in their order: one of all of them, whatever their PARTs, unless
    atoms of one name are in several PARTs, by the name alone or with the PARTs written; then one for each group of PARTs, of its atoms
    and those of PART 0.  PARTs that `BIND m n` links are in one group (`_part_groups`; docs/findings/same.md)."""
    parts = list(dict.fromkeys(ref.part for ref in atoms if ref.part))
    if len(parts) < 2:
        return (tuple(atoms),)
    names = {}
    for ref in atoms:
        atom = ins.atoms[ref.index]
        names.setdefault((atom.residue_number, atom.name.upper()), set()).add(ref.part)
    if all(len(found) == 1 for found in names.values()):
        return (tuple(atoms),)
    links = source.part_links(ins)
    groups = _part_groups(links, parts, what, record)
    # the lists in the order of shelxl: by the first PART of each in the list, the one of the first PART last (BIND 1 2 and 1 3 for the
    # PARTs 1, 2 and 3 in the list is the exception: the list of 1 and 3 first)
    groups = sorted(groups, key=lambda group: min(parts.index(part) for part in group))
    groups = [group for group in groups if parts[0] not in group] + [group for group in groups if parts[0] in group]
    if len(parts) == 3 and set(groups[-1]) == {parts[0], parts[2]} and frozenset(parts[:2]) in links:
        groups.reverse()
    group_of = {part: number for number, group in enumerate(groups) for part in group}
    return tuple(tuple(ref for ref in atoms if not ref.part or group_of[ref.part] == number) for number in range(len(groups)))


def compile_flat(ins, xs):
    resolver = source.Resolver(ins)
    groups = []
    for instruction in source.read_instructions(ins):
        if instruction.keyword != 'FLAT':
            continue
        if not instruction.tokens:
            raise insfile.ShelxError(instruction.record, 'Unverified FLAT without atom names')
        selectors = [source.parse_selector(t, instruction.record) for t in instruction.tokens
                     if t not in ('>', '<')]
        if any(s.name == 'LAST' or s.name.startswith('$') for s in selectors):
            raise insfile.ShelxError(instruction.record, 'Unverified FLAT atom selector')
        resolved_groups = resolver.resolve(instruction)
        if instruction.suffix and not instruction.suffix.isdigit():
            # a class or `*`: one plane for each residue, in the order of the residues in the file (shelxl, class
            # and * over 4 residues numbered 30, 10, 40, 20, with the line before and inside the residues)
            first = {}
            for a in ins.atoms:
                first.setdefault(a.residue_number, a.index)
            resolved_groups = sorted(resolved_groups, key=lambda item: first.get(item.residue, len(ins.atoms)))
        for resolved in resolved_groups:
            everything = resolved.ordered_atoms or resolved.atoms
            if any(a.symmetry is not None for a in everything) and any(a.part for a in everything):
                raise insfile.ShelxError(instruction.record, 'Unverified FLAT PART expansion with a symmetry equivalent: ' +
                                         ', '.join(ins.atoms[a.index].label for a in everything if a.part))
            if resolved.ambiguous_ends:
                # shelxl puts the atoms of such a range in an order of its own (the end of the first PART in the middle of
                # the list, atoms after the end), which takanawa does not follow
                raise insfile.ShelxError(instruction.record, 'Unverified FLAT range with an end that is in several PARTs: ' +
                                         ', '.join(resolved.ambiguous_ends) + ' (write the PART, as C1^a > C6^a)')
            # (the planes: one, or one for each PART)
            for atoms in _lists_of_parts(ins, everything, 'FLAT', instruction.record):
                groups.extend(_flat_plane(ins, xs, instruction, atoms))
    return tuple(groups)


def _flat_plane(ins, xs, instruction, atoms):
    special_refs = [a for a in atoms
                    if len(xs.site_symmetry_table().get(a.index).matrices()) != 1]
    if special_refs:
        identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
        axis = (-1., 0., 0., 0., 1., 0., 0., 0., -1.)
        mirror = (1., 0., 0., 0., -1., 0., 0., 0., 1.)
        rotations = [frozenset(tuple(op.r().as_double()) for op in
                     xs.site_symmetry_table().get(a.index).matrices())
                     for a in special_refs]
        one_axis = (len(special_refs) == 1 and special_refs[0] == atoms[0]
                    and rotations[0] == frozenset((identity, axis)))
        same_mirror = (len(special_refs) == 4 and all(
            r == frozenset((identity, mirror)) for r in rotations) and len({
            tuple(op.as_xyz() for op in xs.site_symmetry_table().get(a.index).matrices())
            for a in special_refs}) == 1)
        verified = (len(atoms) == 4 and len({a.index for a in atoms}) == 4
                    and not any(a.symmetry is not None for a in atoms)
                    and (one_axis or same_mirror))
        if any(a.part for a in special_refs):
            raise insfile.ShelxError(instruction.record, 'Unverified FLAT PART expansion: ' +
                                     ', '.join(ins.atoms[a.index].label for a in special_refs if a.part))
        if not verified:
            labels = ', '.join(ins.atoms[a.index].label for a in special_refs)
            raise insfile.ShelxError(instruction.record,
                'Unverified FLAT special position for ' + labels)
    hydrogens = [a for a in atoms if insfile._is_hydrogen(ins.atoms[a.index])]
    if hydrogens:
        raise insfile.ShelxError(instruction.record, 'Unverified FLAT hydrogen: ' +
                                 ', '.join(ins.atoms[a.index].label for a in hydrogens))
    return [Flat(atoms, max(instruction.parameters[0], .0001), instruction.record)]


@dataclass(frozen=True)
class Sump:
    target: float
    sigma: float
    terms: tuple
    record: object


def compile_sump(ins):
    result = []
    twin = [r for r in ins.by_keyword('TWIN') if r not in ins.after_hklf]
    basf = [r for r in ins.by_keyword('BASF') if r not in ins.after_hklf]
    # The overall scale factor is number 1 even without an FVAR line.  The BASF numbers follow
    # the free variables and the EXTI number follows the BASF numbers, as Refinement numbers
    # them (shelxl's .lst parameter table has the BASF rows first, and in `SUMP 0 0.001 1 2`
    # and `1 3` of an input with one BASF and EXTI, 2 was the BASF and 3 the EXTI: step 28b).
    # A SUMP term with the EXTI number is refused below: it is neither an FVAR nor a BASF.
    first_basf = max(len(ins.fvar), 1) + 1
    basf_numbers = (set(range(first_basf, first_basf + sum(len(r.words) for r in basf)))
                    if len(twin) == 1 and basf else set())
    for instruction in source.read_instructions(ins):
        if instruction.keyword != 'SUMP':
            continue
        numbers = instruction.numbers
        if instruction.tokens:
            raise insfile.ShelxError(instruction.record, 'Atom names are not allowed in SUMP')
        if instruction.suffix or len(numbers) < 4 or len(numbers) % 2:
            raise insfile.ShelxError(instruction.record, 'Unverified SUMP arguments')
        if any(abs(value) >= 15 for value in (numbers[0], *numbers[2::2])):
            # read as a coded free-variable reference in DFIX; the SUMP reading is not verified
            raise insfile.ShelxError(instruction.record, 'Unverified SUMP target or coefficient of 15 or more')
        terms = []
        for coefficient, number in zip(numbers[2::2], numbers[3::2]):
            if (not number.is_integer() or number < 2 or
                    (number > len(ins.fvar) and number not in basf_numbers)):
                raise insfile.ShelxError(instruction.record, 'SUMP requires a defined FVAR number above 1')
            number = int(number)
            if coefficient == 0 or any(n == number for _, n in terms):
                raise insfile.ShelxError(instruction.record, 'Unverified SUMP coefficient or repeated FVAR')
            terms.append ( (coefficient, number) )
        result.append(Sump(numbers[0], max(numbers[1], .0001), tuple(terms), instruction.record))
    return tuple(result)


class FreeScalar:
    """A target-only FVAR in smtbx's independent parameter vector."""
    constrained_parameters = ()

    def __init__(self, number, value):
        self.number = number
        self.initial = value
        self.parameter = None

    @property
    def value(self):
        return self.initial if self.parameter is None else self.parameter.value

    def add_to(self, rp):
        from smtbx.refinement import constraints
        self.parameter = rp.add(constraints.independent_scalar_parameter, self.value)


def compile_distances(ins):
    result = []
    resolver = source.Resolver(ins)
    resolved_distances = (resolved for instruction in source.read_instructions(ins)
                          if instruction.keyword in ('DFIX', 'DANG')
                          for resolved in resolver.resolve(instruction))
    for resolved in resolved_distances:
        instruction = resolved.instruction
        target, sigma = instruction.parameters
        expression = Target.read(target)
        if expression.variable is not None and expression.variable > len(ins.fvar):
            raise insfile.ShelxError(instruction.record,
                                    'Distance target references an undefined FVAR')
        if sigma == 0:
            raise insfile.ShelxError(instruction.record, 'Distance restraint sigma must be nonzero')
        if sigma < 0:
            # shelxl reads a negative sigma as the other command (DFIX as DANG and
            # DANG as DFIX), which changes the table and, with a negative target,
            # the anti-bump rule; not built yet (findings/silent-input-audit-2.md A01, O21).
            raise insfile.ShelxError(instruction.record,
                                     'Negative DFIX/DANG sigma is not supported')
        for pair in resolved.pairs:
            result.append(Distance(instruction.keyword, pair, expression, abs(sigma),
                                   instruction.keyword == 'DFIX' and target < 0,
                                   instruction.record))
    return tuple(result)


@dataclass(frozen=True)
class EquivalentDistances:
    pairs: tuple
    sigma: float
    record: object = None
    display_indices: tuple = ()
    display_group: int | None = None
    display_pairs: tuple = ()


def _written_pair_key(pair):
    # EQIV identity is its written number, even for equivalent operations.
    return tuple(sorted(((ref.index, -1 if ref.symmetry is None else ref.symmetry)
                         for ref in pair)))


def merge_equivalent_distances(groups):
    """Merge transitively overlapping groups of equal sigma for SADI and SAME."""
    merged = []             # (group, the written keys of its pairs)
    for group in groups:
        pairs = dict((_written_pair_key(p), p) for p in group.pairs)
        if not pairs:
            continue
        matches = []
        changed = True
        while changed:
            changed = False
            for i, (other, keys) in enumerate(merged):
                if i not in matches and other.sigma == group.sigma and any(key in pairs for key in keys):
                    matches.append(i)
                    pairs.update(zip(keys, other.pairs))
                    changed = True
        for i in sorted(matches, reverse=True):
            merged.pop(i)
        merged.append((EquivalentDistances(tuple(pairs.values()), group.sigma, group.record), list(pairs)))
    return tuple(group for group, _ in merged)


def same_correspondences(ins, instruction, resolver):
    """(reference refs, target refs) of each correspondence of a SAME instruction.

    The target is the atoms that follow, whatever their PART.  The reference is one list, whatever the PARTs of its atoms,
    unless it has atoms of one name in several PARTs, by the name alone or with the PARTs written: then each PART has a list of
    its own, with its atoms and those of PART 0, against the same target (docs/findings/same.md, the PARTs; FLAT makes its
    planes by the same rule).  PARTs that `BIND m n` links count as one.

    A plain SAME, and a SAME with a residue number, match the names it lists to the atoms other than H and D that
    follow the line.  A SAME with a class or `*` expands to every pair of residues that have the names: the
    residues are taken in the order of their first atom other than H and D in the file, and for each pair the
    later residue j gives the reference (its names are resolved in j) and the earlier residue i the target, the
    atoms other than H and D from the first of i.  Names written with an explicit residue number resolve to the
    same atoms for every pair (docs/findings/same-order.md, class and * expansion, 147 inputs compared with
    shelxl)."""
    resolved = resolver.resolve(instruction)
    heavy = [a for a in ins.atoms if not insfile._is_hydrogen(a)]
    if not (instruction.suffix and not instruction.suffix.isdigit()):
        if len(resolved) != 1 or not instruction.tokens:
            raise insfile.ShelxError(instruction.record, 'SAME requires a verified atom list')
        starts = [(resolved[0], instruction.atom_position)]
    else:
        if not instruction.tokens:
            raise insfile.ShelxError(instruction.record, 'SAME requires a verified atom list')
        first = {}
        for a in heavy:
            first.setdefault(a.residue_number, a.index)
        try:
            resolved = sorted(resolved, key=lambda item: first[item.residue])
        except KeyError:
            raise insfile.ShelxError(instruction.record,
                                     'SAME with a residue that has only hydrogen atoms is not supported')
        starts = [(resolved[j], first[resolved[i].residue])
                  for j in range(1, len(resolved)) for i in range(j)]
    result = []
    for item, start in starts:
        ordered = item.ordered_atoms or item.atoms
        references = [ordered]
        if any(ref.part for ref in ordered):
            equivalents = [insfile.display_name(ins.atoms[ref.index]) for ref in ordered if ref.symmetry is not None]
            if equivalents:
                # (shelxl leaves out distances between an equivalent and an atom of a PART: docs/findings/same.md)
                raise insfile.ShelxError(instruction.record, 'SAME with a symmetry equivalent (%s) and atoms of a PART is not supported'
                                         % ', '.join(equivalents))
            references = _lists_of_parts(ins, ordered, 'SAME', instruction.record)
        for reference in references:
            following = [a for a in heavy if a.index >= start][:len(reference)]
            target = tuple(source.AtomRef(a.index, part=a.part) for a in following)
            result.append((reference[:len(target)], target))
    return result


def same_element_warnings(ins):
    """Describe element mismatches in each verified SAME correspondence."""
    resolver = source.Resolver(ins)
    warnings = []
    for instruction in source.read_instructions(ins):
        if instruction.keyword != 'SAME':
            continue
        for reference, target in same_correspondences(ins, instruction, resolver):
            for ref, atom in zip(reference, target):
                other, atom = ins.atoms[ref.index], ins.atoms[atom.index]
                if other.element.upper() != atom.element.upper():
                    warnings.append('Warning: SAME matches %s (%s) with %s (%s), different elements'
                                    % (other.name, other.element, atom.name, atom.element))
    return list(dict.fromkeys(warnings))        # (the atoms of PART 0 are in the list of every PART)


def _same_groups(ins, instruction, resolver, graph, display=False):
    """Build corresponding distance pairs from the following atoms' bond table."""
    sigmas = instruction.parameters
    # shelxl drops the 1,2 or 1,3 distances for a zero or negative sigma and
    # raises small positive ones to .0001; the owner chose errors (decisions D70).
    for name, value in zip(('s1', 's2'), sigmas):
        prefix = f'SAME {name} {value:g}'
        if value <= 0:
            raise insfile.ShelxError(instruction.record, f'{prefix} must be positive')
        if value < .0001:
            raise insfile.ShelxError(instruction.record,
                f'{prefix} is below .0001 (positive sigmas under .0001 are not supported)')
    result = []
    for reference, target in same_correspondences(ins, instruction, resolver):
        result.extend(_same_pair_groups(ins, instruction, graph, sigmas, reference, target, display))
    return tuple(result)


def _same_edges(graph):
    """Index pairs of the 1,2 and 1,3 relations by an identity operation, of the whole structure (kept on the
    graph, because a SAME with a class makes many correspondences)."""
    cached = getattr(graph, '_same_edge_sets', None)
    if cached is None:
        cached = graph._same_edge_sets = [
            {frozenset((a.index, b.index)) for a, b in graph.pairs(depth, any_parts=True)
             if b.operation == source.IDENTITY} for depth in (1, 2)]
    return cached


def _same_pair_groups(ins, instruction, graph, sigmas, reference, target, display):
    special_refs = [ref for ref in reference + target if len(graph._site_ops[ref.index]) > 1]
    if special_refs:
        identity = (1., 0., 0., 0., 1., 0., 0., 0., 1.)
        axis = (-1., 0., 0., 0., 1., 0., 0., 0., -1.)
        rotations = frozenset(tuple(op.r().as_double()) for op in graph._site_ops[special_refs[0].index])
        verified = (len(reference) == len(target) == 3 and len(special_refs) == 1
                    and len({ref.index for ref in reference + target}) == 6
                    and special_refs[0].index in (reference[0].index, target[0].index)
                    and rotations == frozenset((identity, axis))
                    and all(not ref.part and ref.symmetry is None for ref in reference + target))
        if not verified:
            labels = ', '.join(ins.atoms[ref.index].label for ref in special_refs)
            raise insfile.ShelxError(instruction.record,
                'SAME at a special position is not supported: ' + labels)
    # shelxl goes along the atoms that follow up to the first one that has no bond (to another atom than hydrogen), and takes the
    # distances from each to the atoms after it, behind that one too
    bonded = next((i for i, ref in enumerate(target) if not graph.neighbours(ref.index)), len(target))
    result = []
    # Build paths using the whole graph: a 1,3 intermediate can lie outside
    # the target sequence. Restrict only the endpoints to the correspondence.
    by_depth = _same_edges(graph)
    indices = ([(i, j, depth) for j in range(1, len(target)) for i in range(j)
                for depth in (0, 1)] if display else
               [(i, j, depth) for depth in (0, 1)
                for i, j in combinations(range(len(target)), 2)])
    # a distance between two PARTs is none (PART n and -n too, which the table bonds), unless `BIND m n` links them
    links = source.part_links(ins)
    for i, j, depth in indices:
        if i >= bonded or (not display and reference[i] == reference[j]):
            continue
        if (frozenset((target[i].index, target[j].index)) in by_depth[depth]
                and source.compatible_parts(target[i], target[j], links)
                and source.compatible_parts(reference[i], reference[j], links)):
            result.append(EquivalentDistances(((reference[i], reference[j]),
                                               (target[i], target[j])),
                                              sigmas[depth], instruction.record))
    return tuple(result)




def _same_display_order(raw):
    """Order presentation groups independently of the refinement equations."""
    items = [(group, [_written_pair_key(p) for p in group.pairs]) for group in raw]       # (group, the keys of its pairs)
    i = 0
    while i < len(items):
        group, keys = items[i]
        if len(set(keys)) < 2 or any(a.index == b.index and a.operation == b.operation for a, b in group.pairs):
            items[i] = items[-1]
            items.pop()
        else:
            i += 1
    start = 0
    for sigma in sorted({group.sigma for group, _ in items}):
        left, right = start, len(items) - 1
        while left <= right:
            while left <= right and items[left][0].sigma == sigma:
                left += 1
            while left <= right and items[right][0].sigma != sigma:
                right -= 1
            if left < right:
                items[left], items[right] = items[right], items[left]
                left += 1
                right -= 1
        start = left
    result = []
    start = 0
    while start < len(items):
        sigma = items[start][0].sigma
        keys = set(items[start][1])
        end = start + 1
        changed = True
        while changed:
            changed = False
            for i in range(end, len(items)):
                if items[i][0].sigma == sigma and any(key in keys for key in items[i][1]):
                    keys.update(items[i][1])
                    items[end], items[i] = items[i], items[end]
                    end += 1
                    changed = True
        pairs = {}
        for group, group_keys in items[start:end]:
            for pair, key in zip(group.pairs, group_keys):
                pairs.setdefault(key, tuple(sorted(pair, key=lambda ref: ref.index)))
        if len(pairs) > 1:
            result.append((sigma, pairs))
        start = end
    return result


def _assign_same_display(groups, raw):
    display = _same_display_order(raw)
    lookup = {(sigma, frozenset(pairs)): (rank, pairs)
              for rank, (sigma, pairs) in enumerate(display)}
    active = [g for g in groups if len(g.pairs) > 1]
    if len(lookup) != len(display) or len(lookup) != len(active):
        raise ValueError('SAME display and calculation groups differ')
    result = []
    for group in groups:
        if len(group.pairs) < 2:
            result.append(group)
            continue
        key = (group.sigma, frozenset(_written_pair_key(p) for p in group.pairs))
        if key not in lookup:
            raise ValueError('SAME display and calculation groups differ')
        rank, pairs = lookup.pop(key)
        indices = {key: i for i, key in enumerate(pairs)}
        result.append(replace(group, display_group=rank,
                              display_indices=tuple(indices[_written_pair_key(p)] for p in group.pairs),
                              display_pairs=tuple(pairs[_written_pair_key(p)] for p in group.pairs)))
    return tuple(result)


def compile_sadi(ins, xs=None, used=None):
    resolver = source.Resolver(ins)
    instructions = source.read_instructions(ins)
    graph = None
    if any(i.keyword == 'SAME' for i in instructions):
        from .shelx import connectivity
        graph = connectivity.build(ins, xs)

    groups = []
    first_seen = {}
    display_raw = []
    has_same = graph is not None
    for instruction in instructions:
        if instruction.keyword == 'SAME':
            display_raw.extend(_same_groups(ins, instruction, resolver, graph, display=True))
            for group in _same_groups(ins, instruction, resolver, graph):
                keys = tuple(_written_pair_key(pair) for pair in group.pairs)
                if used is not None and len(set(keys)) > 1:
                    used.setdefault(id(instruction.record), {})[keys] = group.pairs
                for pair in group.pairs:
                    key = (group.sigma, _written_pair_key(pair))
                    first_seen.setdefault(key, len(first_seen))
                groups.append(group)
            continue
        if instruction.keyword != 'SADI':
            continue
        sigma, = instruction.parameters
        if sigma <= 0:
            raise insfile.ShelxError(instruction.record, 'SADI sigma must be positive')
        pairs = []
        for resolved in resolver.resolve(instruction):
            pairs.extend(resolved.pairs)
        for pair in pairs:
            key = (sigma, _written_pair_key(pair))
            first_seen.setdefault(key, len(first_seen))
        groups.append(EquivalentDistances(tuple(pairs), sigma, instruction.record))
        if has_same:
            display_raw.append(EquivalentDistances(tuple(pairs), sigma, instruction.record))
    result = []
    for group in merge_equivalent_distances(groups):
        ordered = sorted(range(len(group.pairs)),
                         key=lambda i: first_seen[(group.sigma, _written_pair_key(group.pairs[i]))])
        ranks = {index: rank for rank, index in enumerate(ordered)}
        result.append(EquivalentDistances(group.pairs, group.sigma, group.record,
                                          tuple(ranks[i] for i in range(len(group.pairs)))))
    return _assign_same_display(result, display_raw) if has_same else tuple(result)


def distance_and_gradient(xs, atoms):
    """Evaluate the explicitly selected images, without a nearest-image search."""
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    sites = xs.scatterers()
    operations = [sgtbx.rt_mx(ref.operation) for ref in atoms]
    a, b = [np.array(op * sites[ref.index].site) for ref, op in zip(atoms, operations)]
    vector = orth @ (a - b)
    distance = float(np.linalg.norm(vector))
    if distance == 0:
        raise ValueError('Distance restraint has coincident selected atom images')
    gradient = vector @ orth / distance
    pm = xs.parameter_map()
    full = np.zeros(pm.n_parameters)
    for sign, ref, op in zip((1, -1), atoms, operations):
        index = pm[ref.index].site
        if index >= 0:
            full[index:index+3] += sign * gradient @ np.array(op.r().as_double()).reshape(3, 3)
    return distance, full


# ---------------------------------------------------------------------------------------------------------------------
# The rows of each kind of restraint, for all its items at once (docs/findings/restraint-speed.md).
#
# `Context` holds what the rows of one build share: the structure as arrays and the Jacobian of the reparametrisation
# (`chain` takes the derivatives of the full parameters to those of the independent ones).  What does not change over the
# cycles (the numbers of the atoms of each item, their symmetry operations, the sigmas) is made once for a kind of restraint
# and kept (`_plan`).  Every evaluate_* function takes `derivatives=False` for a build that is not made into the normal
# equations: its values, weights and tables only.
# ---------------------------------------------------------------------------------------------------------------------

_PLANS = {}


def _plan(compiled, name, make):
    """The arrays of a tuple of compiled restraints, made once (the tuple is kept, so that its place is its own)."""
    if not isinstance(compiled, tuple):
        return make(compiled)
    held = _PLANS.get((id(compiled), name))
    if held is None or held[0] is not compiled:
        if len(_PLANS) >= 64:
            _PLANS.clear()
        held = _PLANS[(id(compiled), name)] = (compiled, make(compiled))
    return held[1]


def _jacobian_columns(rp, jt=None):
    """The Jacobian of the full parameters as (starts, independent parameters, values): the entries of the full parameter c are
    entries[starts[c]:starts[c + 1]].  `jt` None: that of the reparametrisation."""
    from itertools import islice
    if jt is None:
        jt = rp.jacobian_transpose_matching_grad_fc()
    if jt.n_rows != rp.n_independents:
        raise ValueError("the Jacobian has %d rows, but there are %d independent parameters" % (jt.n_rows, rp.n_independents))
    starts, rows, values = [0], [], []
    for column in jt.cols():
        for row, value in islice(column, column.non_zeroes):
            rows.append(row)
            values.append(value)
        starts.append(len(rows))
    return np.array(starts, dtype=np.int64), np.array(rows, dtype=np.int64), np.array(values, dtype=float)


class Context:
    """The structure of one build as arrays, for the rows of every kind of restraint."""

    def __init__(self, xs, rp, jacobian_transpose=None):
        self.xs, self.rp = xs, rp
        self.jacobian_transpose = jacobian_transpose        # (that of a block of BLOC: blocked.py)
        scatterers = xs.scatterers()
        self.cell = xs.unit_cell()
        self.orth = np.array(self.cell.orthogonalization_matrix()).reshape(3, 3)
        self.sites = np.asarray(scatterers.extract_sites().as_double().as_numpy_array()).reshape(-1, 3)
        self.u_star = np.asarray(scatterers.extract_u_star().as_double().as_numpy_array()).reshape(-1, 6)
        self.u_iso = np.asarray(scatterers.extract_u_iso().as_numpy_array())
        self.aniso = np.array(scatterers.extract_use_u_aniso().as_numpy_array(), dtype=bool)
        pm = xs.parameter_map()
        entries = [pm[i] for i in range(len(scatterers))]
        self.site_column = np.array([e.site for e in entries], dtype=np.int64)
        self.u_iso_column = np.array([e.u_iso for e in entries], dtype=np.int64)
        self.u_aniso_column = np.array([e.u_aniso for e in entries], dtype=np.int64)
        self.n_independent = rp.n_independents
        self._jacobian = None

    def chain(self, rows, columns, values):
        """The entries (rows, columns of the full parameters, values) in the independent parameters: each full parameter
        has the entries of its column of the Jacobian (a column that is -1 is a parameter that is not refined: no entries)."""
        if self._jacobian is None:
            self._jacobian = _jacobian_columns(self.rp, self.jacobian_transpose)
        starts, independent, factors = self._jacobian
        kept = columns >= 0
        if not kept.all():
            rows, columns, values = rows[kept], columns[kept], values[kept]
        first = starts[columns]
        count = starts[columns + 1] - first
        if (count == 1).all():
            place = first
        else:
            owner = np.repeat(np.arange(len(columns)), count)
            place = first[owner] + np.arange(len(owner)) - np.repeat(np.cumsum(count) - count, count)
            rows, values = rows[owner], values[owner]
        return rows, independent[place], values * factors[place]

    def empty(self):
        return Rows(np.zeros(0), np.zeros(0), np.zeros(0), self.n_independent, np.zeros(1, dtype=np.int64),
                    np.zeros(0, dtype=np.int32), np.zeros(0))

    def rows(self, delta, weights, reporting, display, parts):
        """Rows with the entries `parts` (a list of (rows, columns, values) in the independent parameters), or without
        any where `parts` is None."""
        if parts is None:
            return Rows(delta, weights, reporting, self.n_independent, display=display)
        rows, columns, values = (np.concatenate(p) for p in zip(*parts)) if len(parts) > 1 else parts[0]
        return Rows(delta, weights, reporting, self.n_independent, *assemble(len(delta), rows, columns, values),
                    display=display)

    def physical_rows(self, delta, sigma, display, parts):
        """Rows whose normal-equation weights are 1/sigma_eff^2 and whose reported weights are 1/sigma'^2."""
        return self.rows(delta, 1 / effective_sigma(sigma, delta)**2, 1 / sigma**2, display, parts)


def _triples(base):
    """The columns base, base + 1, base + 2 of each parameter group (all -1 where the group is not refined)."""
    return np.where(base[:, None] >= 0, base[:, None] + np.arange(3), -1)


def _sextuples(base):
    return np.where(base[:, None] >= 0, base[:, None] + np.arange(6), -1)


class Refs:
    """The atoms that a kind of restraint names, one for each place of an item, as arrays: the number of the atom and its
    symmetry operation (the numbers of the operation where it is not the identity)."""

    def __init__(self, refs):
        refs = tuple(refs)
        self.index = np.array([ref.index for ref in refs], dtype=np.int64)
        self.identity = np.array([ref.operation == source.IDENTITY for ref in refs], dtype=bool)
        self.rotation = np.tile(np.eye(3), (len(refs), 1, 1))
        self.translation = np.zeros((len(refs), 3))
        parsed = {}
        for place, ref in enumerate(refs):
            if not self.identity[place]:
                if ref.operation not in parsed:
                    op = sgtbx.rt_mx(ref.operation)
                    parsed[ref.operation] = (np.array(op.r().as_double()).reshape(3, 3), np.array(op.t().as_double()))
                self.rotation[place], self.translation[place] = parsed[ref.operation]
        self.all_identity = bool(self.identity.all())

    def positions(self, ctx):
        """The fractional coordinates of the images (`op * site` of smtbx)."""
        sites = ctx.sites[self.index]
        if not self.all_identity:
            moved = ~self.identity
            sites[moved] = np.einsum("nij,nj->ni", self.rotation[moved], sites[moved]) + self.translation[moved]
        return sites

    def fractional(self, gradient):
        """A derivative in Cartesian coordinates of an image after the orthogonalisation, as one of the coordinates of the
        atom: times the rotation of the operation."""
        if self.all_identity:
            return gradient
        moved = ~self.identity
        gradient = gradient.copy()
        gradient[moved] = np.einsum("nj,njk->nk", gradient[moved], self.rotation[moved])
        return gradient


def _target_values(plan, variables):
    """The targets of the items of a plan with `coefficient`, `variable` and `offset` (Target.value)."""
    target = plan.coefficient.copy()
    for i in plan.with_variable:
        target[i] = plan.coefficient[i] * (variables[plan.variable[i]] + plan.offset[i])
    return target


def _variable_part(plan, rows, variable_gradients):
    """The entries of -coefficient * (the derivative of the free variable) of the items `rows` (their numbers in the plan, in
    order), as (rows, columns, values) of the independent parameters, or None."""
    positions = {int(item): place for place, item in enumerate(rows)}
    found = [(positions[i], plan.variable[i], plan.coefficient[i]) for i in plan.with_variable if i in positions]
    if not found:
        return None
    parts = []
    for place, number, coefficient in found:
        gradient = variable_gradients[number]
        columns = np.flatnonzero(gradient)
        parts.append((np.full(len(columns), place), columns, -coefficient * gradient[columns]))
    return tuple(np.concatenate(p) for p in zip(*parts))


# --- DFIX, DANG, BUMP -------------------------------------------------------------------------------------------------

class _DistancePlan:
    def __init__(self, compiled):
        self.a, self.b = Refs(item.atoms[0] for item in compiled), Refs(item.atoms[1] for item in compiled)
        self.coefficient = np.array([item.target.coefficient for item in compiled], dtype=float)
        self.variable = [item.target.variable for item in compiled]
        self.with_variable = [i for i, v in enumerate(self.variable) if v is not None]
        self.offset = np.array([item.target.offset for item in compiled], dtype=float)
        self.lower = np.array([item.lower_bound for item in compiled], dtype=bool)
        self.sigma = np.array([item.sigma for item in compiled], dtype=float)


def distance_values(ctx, plan):
    """(vector, distance) of each distance of a plan: the vector between the images in Cartesian coordinates."""
    vector = (plan.a.positions(ctx) - plan.b.positions(ctx)) @ ctx.orth.T
    distance = np.sqrt(np.einsum("ni,ni->n", vector, vector))
    if not distance.all():
        raise ValueError('Distance restraint has coincident selected atom images')
    return vector, distance


def evaluate_distances(compiled, xs, reparametrisation, variables=None, variable_gradients=None, derivatives=True,
                       context=None):
    variables = variables or {}
    variable_gradients = variable_gradients or {}
    ctx = context or Context(xs, reparametrisation)
    if not len(compiled):
        return ctx.empty()
    plan = _plan(compiled, "distances", _DistancePlan)
    vector, distance = distance_values(ctx, plan)
    target = _target_values(plan, variables)
    active = np.flatnonzero(~(plan.lower & (distance >= target)))     # a lower limit that is kept has no row
    delta = (target - distance)[active]
    sigma = plan.sigma[active]
    shown = (active, target[active].tolist(), distance[active].tolist())

    def display():
        return [DisplayRow('BUMP' if compiled[i].lower_bound else compiled[i].kind, compiled[i].atoms, t, v,
                           compiled[i].sigma, compiled[i].record) for i, t, v in zip(*shown)]

    parts = None
    if derivatives:
        gradient = np.einsum("ni,ij->nj", vector, ctx.orth) / distance[:, None]
        values = np.concatenate([plan.a.fractional(gradient)[active], -plan.b.fractional(gradient)[active]], axis=1)
        columns = np.concatenate([_triples(ctx.site_column[plan.a.index[active]]),
                                  _triples(ctx.site_column[plan.b.index[active]])], axis=1)
        parts = [ctx.chain(np.repeat(np.arange(len(active)), 6), columns.ravel(), values.ravel())]
        extra = _variable_part(plan, active, variable_gradients)
        if extra is not None:
            parts.append(extra)
    return ctx.physical_rows(delta, sigma, display, parts)


# --- CHIV and FLAT: the volume of 4 atoms -------------------------------------------------------------------------------

def volumes(ctx, refs, derivatives=True):
    """(volume, derivatives) of the scalar triple product of the atoms of `refs` (4 Refs of equal length: the atom that the
    others are measured from, then 3).  The derivatives are those of the coordinates of each atom: an array (items, 4, 3)."""
    xyz = [r.positions(ctx) @ ctx.orth.T for r in refs]
    a, b, c = (p - xyz[0] for p in xyz[1:])
    bc = np.cross(b, c)
    volume = np.einsum("ni,ni->n", a, bc)
    if not derivatives:
        return volume, None
    ga, gb, gc = bc, np.cross(c, a), np.cross(a, b)
    gradients = (-ga - gb - gc, ga, gb, gc)
    return volume, np.stack([r.fractional(g @ ctx.orth) for r, g in zip(refs, gradients)], axis=1)


def _volume_entries(ctx, refs, gradient):
    """The entries (rows, columns, values) of the independent parameters of the volume rows."""
    columns = np.concatenate([_triples(ctx.site_column[r.index]) for r in refs], axis=1)
    return ctx.chain(np.repeat(np.arange(len(columns)), 12), columns.ravel(), gradient.reshape(len(columns), 12).ravel())


class _ChivPlan:
    def __init__(self, compiled):
        self.refs = [Refs(item.atoms[k] for item in compiled) for k in range(4)]
        self.coefficient = np.array([item.target.coefficient for item in compiled], dtype=float)
        self.variable = [item.target.variable for item in compiled]
        self.with_variable = [i for i, v in enumerate(self.variable) if v is not None]
        self.offset = np.array([item.target.offset for item in compiled], dtype=float)
        self.sigma = np.array([item.sigma for item in compiled], dtype=float)


def evaluate_chiv(compiled, xs, rp, variables=None, variable_gradients=None, derivatives=True, context=None):
    variables, variable_gradients = variables or {}, variable_gradients or {}
    ctx = context or Context(xs, rp)
    if not len(compiled):
        return ctx.empty()
    plan = _plan(compiled, "chiv", _ChivPlan)
    value, gradient = volumes(ctx, plan.refs, derivatives)
    target = _target_values(plan, variables)
    shown_targets, shown_values = target.tolist(), value.tolist()

    def display():
        return [DisplayRow('CHIV', item.atoms, t, v, item.sigma, item.record,
                           zero_target=item.target.variable is None and item.target.coefficient == 0)
                for item, t, v in zip(compiled, shown_targets, shown_values)]

    parts = None
    if derivatives:
        parts = [_volume_entries(ctx, plan.refs, gradient)]
        extra = _variable_part(plan, np.arange(len(compiled)), variable_gradients)
        if extra is not None:
            parts.append(extra)
    return ctx.physical_rows(target - value, plan.sigma, display, parts)


class _FlatPlan:
    def __init__(self, groups):
        self.groups = [g for g in groups if len(g.atoms) > 3]
        rows = [(g.atoms[0], g.atoms[1], g.atoms[2], atom) for g in self.groups for atom in g.atoms[3:]]
        self.refs = [Refs(row[k] for row in rows) for k in range(4)]
        self.count = np.array([len(g.atoms) - 3 for g in self.groups], dtype=np.int64)
        self.sigma = np.repeat([g.sigma for g in self.groups], self.count).astype(float)


def evaluate_flat(groups, xs, rp, derivatives=True, context=None):
    ctx = context or Context(xs, rp)
    plan = _plan(groups, "flat", _FlatPlan)
    if not len(plan.sigma):
        return ctx.empty()
    value, gradient = volumes(ctx, plan.refs, derivatives)
    ends = np.cumsum(plan.count)

    def display():
        # one row for each plane: that of the largest volume (the first, where there are several)
        result, start = [], 0
        for group, end in zip(plan.groups, ends):
            shown = value[start:end].tolist()
            index = max(range(len(shown)), key=lambda i: abs(shown[i]))
            result.append(DisplayRow('FLAT', group.atoms[:3] + (group.atoms[3 + index],), 0., shown[index], group.sigma,
                                     group.record, flat_values=tuple(shown), flat_index=index))
            start = end
        return result

    parts = [_volume_entries(ctx, plan.refs, gradient)] if derivatives else None
    return ctx.physical_rows(-value, plan.sigma, display, parts)


# --- ADP rows: DELU, RIGU, SIMU and ISOR ------------------------------------------------------------------------------

def u_star_coefficients(ctx, cart_vector):
    """`adp_u_star_coefficients` for each row of the array `cart_vector` (rows, 3): an array (rows, 6)."""
    v = cart_vector @ ctx.orth
    return np.stack([v[:, 0]**2, v[:, 1]**2, v[:, 2]**2, 2*v[:, 0]*v[:, 1], 2*v[:, 0]*v[:, 2], 2*v[:, 1]*v[:, 2]], axis=1)


def _adp_pair_entries(ctx, a, b, coefficient):
    """The entries of the rows that are `coefficient` times the U* of the atom a less the U* of b (a and b: the numbers of
    the atoms, one for each row; the rows 0 to len(a) - 1), as (rows, columns, values) of the independent parameters."""
    columns = np.concatenate([_sextuples(ctx.u_aniso_column[a]), _sextuples(ctx.u_aniso_column[b])], axis=1)
    values = np.concatenate([coefficient, -coefficient], axis=1)
    return ctx.chain(np.repeat(np.arange(len(a)), 12), columns.ravel(), values.ravel())


def _pair_values(ctx, a, b, coefficient):
    return (np.einsum("ni,ni->n", coefficient, ctx.u_star[a]) - np.einsum("ni,ni->n", coefficient, ctx.u_star[b]))


class _PairPlan:
    def __init__(self, compiled):
        self.a = np.array([item.atoms[0].index for item in compiled], dtype=np.int64)
        self.b = np.array([item.atoms[1].index for item in compiled], dtype=np.int64)
        self.sigma = np.array([item.sigma for item in compiled], dtype=float)
        self.skip_zz = np.array([item.skip_zz for item in compiled], dtype=bool)


def evaluate_delu(compiled, xs, rp, derivatives=True, context=None):
    ctx = context or Context(xs, rp)
    if not len(compiled):
        return ctx.empty()
    plan = _plan(compiled, "delu", _PairPlan)
    vector = (ctx.sites[plan.a] - ctx.sites[plan.b]) @ ctx.orth.T
    length = np.sqrt(np.einsum("ni,ni->n", vector, vector))
    if not length.all():
        raise ValueError('DELU pair has zero separation')
    direction = vector / length[:, None]
    t = adp_cell_scale(ctx.cell, compiled[0].record)
    coefficient = u_star_coefficients(ctx, np.stack([t * direction[:, 0], t * direction[:, 1], direction[:, 2]], axis=1))
    value = _pair_values(ctx, plan.a, plan.b, coefficient)
    values = value.tolist()

    def display():
        return [DisplayRow('DELU', item.atoms, 0., v, item.sigma, item.record, group=item.order)
                for item, v in zip(compiled, values)]

    parts = [_adp_pair_entries(ctx, plan.a, plan.b, coefficient)] if derivatives else None
    return ctx.physical_rows(-value, plan.sigma, display, parts)


RIGU_REFERENCE = np.array((23., 37., 41.)) / np.linalg.norm((23., 37., 41.))


def evaluate_rigu(compiled, xs, rp, derivatives=True, context=None):
    """RIGU rows; axes and sigmas are held fixed while differentiating U."""
    ctx = context or Context(xs, rp)
    if not len(compiled):
        return ctx.empty()
    plan = _plan(compiled, "rigu", _PairPlan)
    cell = ctx.cell
    scale = adp_cell_scale(cell, compiled[0].record)
    vector = (ctx.sites[plan.b] - ctx.sites[plan.a]) @ ctx.orth.T
    distance = np.sqrt(np.einsum("ni,ni->n", vector, vector))
    with np.errstate(all="ignore"):
        z = vector / distance[:, None]
        x = np.cross(z, RIGU_REFERENCE)
        norm = np.sqrt(np.einsum("ni,ni->n", x, x))
        ueq = ctx.u_star[plan.a] @ _UEQ(cell) + ctx.u_star[plan.b] @ _UEQ(cell)
        bad = (distance == 0) | (norm < np.sin(np.radians(.3))) | (1 + ueq / .16 <= 0)
    if bad.any():
        # the first item with a fault, and its first fault (as the items were taken one after the other)
        i = int(np.argmax(bad))
        a, b = (xs.scatterers()[k] for k in (plan.a[i], plan.b[i]))
        if distance[i] == 0:
            raise ValueError('RIGU pair %s-%s has zero separation' % (a.label, b.label))
        if norm[i] < np.sin(np.radians(.3)):
            raise ValueError('RIGU bond %s-%s is within 0.3 degrees of the unverified reference '
                             'direction (23, 37, 41)' % (a.label, b.label))
        raise ValueError('RIGU pair has unverified nonpositive sigma factor')
    x /= norm[:, None]
    y = np.cross(x, z)
    factor = distance * np.sqrt(1 + ueq / .16)
    transform = np.array((scale, scale, 1.))
    dz = z * transform
    kept = np.ones((len(compiled), 3), dtype=bool)
    kept[plan.skip_zz, 0] = False                       # (the rows of an item, z then x then y)
    item = np.repeat(np.arange(len(compiled)), 3)[kept.ravel()]
    power = np.tile((1, 2, 3), len(compiled))[kept.ravel()]
    axes = np.stack([z * transform, x * transform, y * transform], axis=1).reshape(-1, 3)[kept.ravel()]
    dz = dz[item]
    coefficient = (u_star_coefficients(ctx, axes + dz) - u_star_coefficients(ctx, axes - dz)) / 4
    a, b = plan.a[item], plan.b[item]
    value = _pair_values(ctx, a, b, coefficient)
    sigma = plan.sigma[item] * factor[item]**power
    values, sigmas = value.tolist(), sigma.tolist()

    def display():
        return [DisplayRow('RIGU', compiled[i].atoms, 0., v, s, compiled[i].record, group=int(p))
                for i, p, v, s in zip(item.tolist(), power.tolist(), values, sigmas)]

    parts = [_adp_pair_entries(ctx, a, b, coefficient)] if derivatives else None
    return ctx.physical_rows(-value, sigma, display, parts)


def _UEQ(cell):
    """The Ueq (adptbx.u_star_as_u_iso) of a U*, as the coefficients of its 6 components."""
    return np.array([adptbx.u_star_as_u_iso(cell, tuple(v)) for v in np.eye(6)])


class _SimilarPlan:
    def __init__(self, compiled):
        self.simu = np.array([item.kind == 'SIMU' for item in compiled], dtype=bool)
        self.a = np.array([item.atoms[0].index for item in compiled], dtype=np.int64)
        self.b = np.array([item.atoms[-1].index for item in compiled], dtype=np.int64)     # (an ISOR row has the one atom)
        self.sigma = np.array([item.sigma for item in compiled], dtype=float)
        self.reversed = np.array([item.kind == 'SIMU' and item.atoms[0].index > item.atoms[1].index for item in compiled],
                                 dtype=bool)


def evaluate_similar_adp(compiled, xs, rp, derivatives=True, context=None):
    ctx = context or Context(xs, rp)
    if not len(compiled):
        return ctx.empty()
    plan = _plan(compiled, "similar", _SimilarPlan)
    cell = ctx.cell
    basis = np.eye(6)
    cif = np.array([adptbx.u_star_as_u_cif(cell, tuple(v)) for v in basis]).T
    ueq = _UEQ(cell)
    isotropic = np.array(adptbx.u_star_as_u_cif(cell, adptbx.u_iso_as_u_star(cell, 1.)))
    m = len(compiled)
    # for each item and each of the 6 components: the coefficients of U*, and the numbers that stand for U of an isotropic atom
    # (the value takes iso_coefficient times its U, its derivative is iso_slope)
    matrix = np.where(plan.simu[:, None, None], cif, cif - np.outer(isotropic, ueq))        # (item, component, 6)
    iso_coefficient = np.where(plan.simu[:, None], isotropic, 0.)                            # (item, component)
    iso_slope = iso_coefficient.copy()
    low, high = np.minimum(plan.a, plan.b), np.maximum(plan.a, plan.b)
    first, second = ctx.aniso[low], ctx.aniso[high]
    # an isotropic atom before an anisotropic one in the file: its U is the value of all six components, its derivative the
    # isotropic tensor (docs/findings/simu-isor.md)
    leading = plan.simu & ~first & second
    iso_coefficient[leading] = 1.
    both_isotropic = plan.simu & ~first & ~second
    number = np.tile(np.arange(1, 7), (m, 1))
    number[both_isotropic, 0] = 0
    matrix[both_isotropic, 0] = 0.                       # two isotropic atoms: one row, the difference of their U
    iso_coefficient[both_isotropic, 0] = 1.
    iso_slope[both_isotropic, 0] = 1.
    kept = np.ones((m, 6), dtype=bool)
    kept[both_isotropic, 1:] = False
    item = np.repeat(np.arange(m), 6)[kept.ravel()]
    component = number.ravel()[kept.ravel()]
    coefficient = matrix.reshape(-1, 6)[kept.ravel()]
    iso_coefficient, iso_slope = iso_coefficient.ravel()[kept.ravel()], iso_slope.ravel()[kept.ravel()]
    a, b, simu = plan.a[item], plan.b[item], plan.simu[item]

    def term(atom, sign):
        """sign times the value that the atom adds: its U* by the coefficients, or its U for an isotropic atom."""
        return np.where(ctx.aniso[atom], sign * np.einsum("ni,ni->n", coefficient, ctx.u_star[atom]),
                        (sign * iso_coefficient) * ctx.u_iso[atom])

    value = term(a, 1.)
    value = np.where(simu, value + term(b, -1.), value)       # (an ISOR row has the atom a only)
    sigma = plan.sigma[item]
    shown = np.where(simu, value, -value)
    shown = np.where(plan.reversed[item], -shown, shown)
    shown_values = shown.tolist()

    def display():
        result = []
        for i, k, v in zip(item.tolist(), component.tolist(), shown_values):
            it = compiled[i]
            result.append(DisplayRow(it.kind, it.atoms[::-1] if plan.reversed[i] else it.atoms, 0., v, it.sigma, it.record,
                                     group=k))
        return result

    parts = None
    if derivatives:
        def entries(atom, sign, present):
            columns, values = np.full((len(item), 6), -1), np.zeros((len(item), 6))
            anisotropic = ctx.aniso[atom] & present
            columns[anisotropic] = _sextuples(ctx.u_aniso_column[atom[anisotropic]])
            values[anisotropic] = sign * coefficient[anisotropic]
            isotropic_atom = ~ctx.aniso[atom] & present
            columns[isotropic_atom, 0] = ctx.u_iso_column[atom[isotropic_atom]]
            values[isotropic_atom, 0] = sign * iso_slope[isotropic_atom]
            return columns, values
        (columns_a, values_a), (columns_b, values_b) = entries(a, 1., np.ones(len(item), dtype=bool)), entries(b, -1., simu)
        parts = [ctx.chain(np.repeat(np.arange(len(item)), 12), np.concatenate([columns_a, columns_b], axis=1).ravel(),
                           np.concatenate([values_a, values_b], axis=1).ravel())]
    return ctx.rows(-value, 1 / sigma**2, 1 / sigma**2, display, parts)


# --- SADI and SAME -------------------------------------------------------------------------------------------------------

class _EquivalentPlan:
    def __init__(self, groups):
        self.groups = [(number, g) for number, g in enumerate(groups) if len(g.pairs) >= 2]
        pairs = [pair for _, g in self.groups for pair in g.pairs]
        self.a, self.b = Refs(p[0] for p in pairs), Refs(p[1] for p in pairs)
        first, local_i, local_j, size, sigma = [], [], [], [], []
        start = 0
        for _, g in self.groups:
            m = len(g.pairs)
            i, j = np.triu_indices(m, 1)
            first.append(np.stack([start + i, start + j], axis=1))
            local_i.append(i)
            local_j.append(j)
            size.append(np.full(len(i), m))
            sigma.append(np.full(len(i), g.sigma))
            start += m
        self.rows = np.concatenate(first) if first else np.zeros((0, 2), dtype=np.int64)
        self.local = np.stack([np.concatenate(local_i), np.concatenate(local_j)], axis=1) if first else self.rows
        self.size = np.concatenate(size) if first else np.zeros(0, dtype=np.int64)
        self.sigma = np.concatenate(sigma) if first else np.zeros(0)
        self.row_group = np.repeat(np.arange(len(self.groups)), [len(g.pairs) * (len(g.pairs) - 1) // 2
                                                                  for _, g in self.groups])


def evaluate_equivalent_distances(groups, xs, rp, derivatives=True, context=None):
    """All pairwise distance differences with separate fit and report weights."""
    ctx = context or Context(xs, rp)
    plan = _plan(groups, "equivalent", _EquivalentPlan)
    if not len(plan.rows):
        return ctx.empty()
    vector, distance = distance_values(ctx, plan)
    i, j = plan.rows[:, 0], plan.rows[:, 1]
    delta = distance[j] - distance[i]
    weights = (2 / plan.size) / effective_sigma(plan.sigma, delta)**2
    reporting = 1 / plan.sigma**2
    shown_targets, shown_values = distance[j].tolist(), distance[i].tolist()

    def display():
        result = []
        for r, (li, lj) in enumerate(plan.local.tolist()):
            number, group = plan.groups[plan.row_group[r]]
            indices = group.display_indices or tuple(range(len(group.pairs)))
            pairs = group.display_pairs or group.pairs
            result.append(DisplayRow('SADI', (pairs[li], pairs[lj]), shown_targets[r], shown_values[r], group.sigma, group.record,
                                     number, (indices[li], indices[lj]), display_group=group.display_group))
        return result

    parts = None
    if derivatives:
        gradient = np.einsum("ni,ij->nj", vector, ctx.orth) / distance[:, None]
        per_distance = np.concatenate([plan.a.fractional(gradient), -plan.b.fractional(gradient)], axis=1)
        columns = np.concatenate([_triples(ctx.site_column[plan.a.index]), _triples(ctx.site_column[plan.b.index])], axis=1)
        values = np.concatenate([per_distance[i], -per_distance[j]], axis=1)
        columns = np.concatenate([columns[i], columns[j]], axis=1)
        parts = [ctx.chain(np.repeat(np.arange(len(i)), 12), columns.ravel(), values.ravel())]
    return ctx.rows(delta, weights, reporting, display, parts)


# --- SUMP -------------------------------------------------------------------------------------------------------------

def evaluate_sump(compiled, variables, gradients, n_independents):
    deltas, design, weights, reporting, display = [], [], [], [], []
    for item in compiled:
        value = sum(coefficient * variables[number] for coefficient, number in item.terms)
        row = sum((coefficient * gradients[number] for coefficient, number in item.terms),
                  np.zeros(n_independents))
        for _, number in item.terms:
            if not np.any(gradients[number]):
                # the term would count in the value but move nothing: the occupancies that this
                # free variable sets are not refined here (unverified; docs/findings/sump.md)
                raise ValueError('SUMP %g: FVAR %d has no derivative (its occupancies are not '
                                 'refined); not verified' % (item.target, number))
        delta = item.target - value
        # shelxl puts the row into the normal equations with sigma_eff = max(sigma', |delta|/100),
        # the sigma' = max(sigma, .0001) staying in the restraint statistics (docs/findings/sump.md)
        sigma_eff = float(effective_sigma(item.sigma, delta))
        deltas.append(delta)
        design.append(row)
        weights.append(1 / sigma_eff**2)
        reporting.append(1 / item.sigma**2)
        display.append(DisplayRow('SUMP', (), item.target, value, item.sigma, item.record,
                                  variables=item.terms))
    if not deltas:
        return Rows(np.zeros(0), np.zeros(0), np.zeros(0), n_independents, np.zeros(1, dtype=np.int64),
                    np.zeros(0, dtype=np.int32), np.zeros(0))
    return Rows.from_dense(deltas, design, weights, reporting, tuple(display))
