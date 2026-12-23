"""Physical residual rows, independent-parameter derivatives and display data.

Rows use delta = target - value and J = d(value - target)/dx. Their physical
weights determine the normal equations; optional reporting weights determine R.
The least-squares builder supplies lambda/A exactly once.
The smtbx Jacobian retains its riding approximation (dfix-weights.md section 6).
"""
from dataclasses import dataclass, replace
from itertools import combinations

import numpy as np
from cctbx import adptbx, sgtbx
from cctbx.array_family import flex

from . import blas
from .shelx import insfile, restraints as source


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


@dataclass
class Rows:
    delta: np.ndarray
    design: np.ndarray
    weights: np.ndarray
    reported_count: int
    display_rows: tuple = ()
    reporting_weights: np.ndarray | None = None

    @property
    def sum_z2(self):
        return float((self.weights if self.reporting_weights is None else self.reporting_weights) @ self.delta**2)

    def add_to(self, packed, rhs, factor):
        if not len(self.delta):
            return
        # only the columns that the rows touch: a few hundred of the parameters of a large structure
        n = self.design.shape[1]
        columns = np.flatnonzero(self.design.any(axis=0))
        weighted = self.design[:, columns] * np.sqrt(self.weights)[:, None]
        with blas.threads(1):       # the same bits with any -t
            normal = factor * (weighted.T @ weighted)
        i, j = np.nonzero(np.triu(normal))
        rows = columns[i]
        packed.add_selected(flex.size_t(rows * (2 * n - rows - 1) // 2 + columns[j]), flex.double(normal[i, j]))
        rhs += flex.double(factor * (self.design.T @ (self.weights * self.delta)))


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


def _rows(deltas, design, sigmas, n_columns, display):
    """Rows whose normal-equation weights are 1/sigma_eff^2 and whose reported weights are 1/sigma'^2."""
    deltas, sigmas = np.array(deltas, float), np.array(sigmas, float)
    return Rows(deltas, np.array(design).reshape(len(deltas), n_columns), 1 / effective_sigma(sigmas, deltas)**2,
                len(deltas), tuple(display), 1 / sigmas**2)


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
        if abs(written) >= 15:
            if written not in (21.5, -21.5) or len(ins.fvar) < 2:
                raise insfile.ShelxError(instruction.record, 'Unverified CHIV free-variable target')
            target = Target(1.5, 2, -1. if written < 0 else 0.)
            if written < 0:
                target = Target(-1.5, 2, -1.)
        else:
            target = Target(written)
        if not instruction.tokens:
            raise insfile.ShelxError(instruction.record, 'Unverified CHIV without atom names')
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
                    if len(neighbours) not in (2, 4) or any(n.part for n in neighbours) or centre.part:
                        raise insfile.ShelxError(instruction.record,
                            'Unverified CHIV coordination number for %s: %d partners (%s)%s' % (
                                insfile.display_name(ins.atoms[centre.index]), len(neighbours), _chiv_names(ins, neighbours),
                                ', in the PART of the centre or the partners (only 3 partners in a PART are verified)'
                                if any(n.part for n in neighbours) or centre.part else
                                ' (only 3 partners, or 2 or 4 that shelxl ignores in PART 0, are verified)'))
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
                if len(set(names)) != 3 or len({ins.atoms[n.index].residue_number for n in neighbours}) > 1:
                    raise insfile.ShelxError(instruction.record,
                        'Unverified CHIV neighbour ordering for %s: the partners %s have the same name or are in different '
                        'residues (shelxl orders them by name)' % (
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


def evaluate_chiv(compiled, xs, rp, variables=None, variable_gradients=None):
    variables, variable_gradients = variables or {}, variable_gradients or {}
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        value, full = volume_and_gradient(xs, item.atoms)
        target = item.target.value(variables)
        row = (jac * flex.double(full)).as_numpy_array().copy()
        if item.target.variable is not None:
            row -= item.target.coefficient * variable_gradients[item.target.variable]
        deltas.append(target-value)
        design.append(row)
        sigmas.append(item.sigma)
        display.append(DisplayRow('CHIV', item.atoms, target, value, item.sigma, item.record,
                                  zero_target=item.target.variable is None and item.target.coefficient == 0))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


@dataclass(frozen=True)
class AdpPair:
    atoms: tuple
    sigma: float
    record: object
    order: int
    # RIGU only: shelxl leaves out the zz (bond-direction) row when the two
    # atomic numbers differ by 8 or more (1,2 and 1,3 pairs; decisions D72).
    skip_zz: bool = False


def compile_delu(ins, xs):
    """Compile only DELU selections whose pair semantics have been checked."""
    from .shelx import connectivity
    instructions = [i for i in source.read_instructions(ins) if i.keyword == 'DELU']
    if not instructions:
        return ()
    graph = connectivity.build(ins, xs)
    resolver = source.Resolver(ins)
    pairs = {}
    for instruction in instructions:
        for selection in resolver.resolve(instruction):
            refs = selection.atoms
            if any(ref.symmetry is not None for ref in refs):
                raise insfile.ShelxError(instruction.record, 'Unverified DELU symmetry reference: ' + ', '.join(ins.atoms[r.index].label for r in refs if r.symmetry is not None))
            selected = {ref.index for ref in refs if not insfile._is_hydrogen(ins.atoms[ref.index])
                        and not ins.atoms[ref.index].is_isotropic}
            special = [i for i in sorted(selected)
                       if len(xs.site_symmetry_table().get(i).matrices()) != 1]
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
            local_pairs = {}
            for order, sigma in enumerate(instruction.parameters, 1):
                for pair in graph.pairs(order, selected=selected, identity_only=True,
                                        for_adp=True, include_shorter=True):
                    key = connectivity.pair_key(*pair)
                    sigma = max(abs(sigma), .001)
                    if key not in local_pairs or sigma < local_pairs[key].sigma:
                        local_pairs[key] = AdpPair(pair, sigma, instruction.record, order)
            if pairs.keys() & local_pairs.keys():
                raise insfile.ShelxError(instruction.record, 'Unverified overlapping DELU pairs')
            pairs.update(local_pairs)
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


def compile_rigu(ins, xs):
    """Compile verified RIGU pairs; the middle atom must be selected and anisotropic."""
    from .shelx import connectivity
    from .fcf import atomic_number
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
        for selection in resolver.resolve(instruction):
            refs = selection.atoms
            if any(ref.symmetry is not None for ref in refs):
                raise insfile.ShelxError(instruction.record, 'Unverified RIGU symmetry reference: ' + ', '.join(ins.atoms[r.index].label for r in refs if r.symmetry is not None))
            selected = {ref.index for ref in refs if not insfile._is_hydrogen(ins.atoms[ref.index])
                        and not ins.atoms[ref.index].is_isotropic}
            special = [i for i in sorted(selected)
                       if len(xs.site_symmetry_table().get(i).matrices()) != 1]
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
                    if key not in pairs or sigma < pairs[key].sigma:
                        z_a, z_b = (atomic_number(ins.atoms[ref.index].element) for ref in pair)
                        pairs[key] = AdpPair(pair, sigma, instruction.record, order,
                                             skip_zz=abs(z_a - z_b) >= 8)
    return tuple(pairs.values())


def evaluate_rigu(compiled, xs, rp):
    """RIGU rows; axes and sigmas are held fixed while differentiating U."""
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    cell = xs.unit_cell()
    orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    scale = adp_cell_scale(cell, compiled[0].record) if compiled else 1.
    transform = np.diag((scale, scale, 1.))
    reference = np.array((23., 37., 41.))
    reference /= np.linalg.norm(reference)
    for item in compiled:
        a, b = (xs.scatterers()[ref.index] for ref in item.atoms)
        vector = orth @ (np.array(b.site) - np.array(a.site))
        distance = np.linalg.norm(vector)
        if distance == 0:
            raise ValueError('RIGU pair %s-%s has zero separation' % (a.label, b.label))
        z = vector / distance
        x = np.cross(z, reference)
        norm = np.linalg.norm(x)
        if norm < np.sin(np.radians(.3)):
            raise ValueError('RIGU bond %s-%s is within 0.3 degrees of the unverified reference '
                             'direction (23, 37, 41)' % (a.label, b.label))
        x /= norm
        y = np.cross(x, z)
        ueq = sum(adptbx.u_star_as_u_iso(cell, atom.u_star) for atom in (a, b))
        if 1 + ueq / .16 <= 0:
            raise ValueError('RIGU pair has unverified nonpositive sigma factor')
        factor = distance * np.sqrt(1 + ueq / .16)
        dz = transform @ z
        for power, axis in enumerate((z, x, y), 1):
            if power == 1 and item.skip_zz:
                continue
            da = transform @ axis
            coeff = (adp_u_star_coefficients(cell, da + dz)
                     - adp_u_star_coefficients(cell, da - dz)) / 4
            value, full = adp_pair_value_and_gradient(xs, item.atoms, coeff)
            deltas.append(-value)
            design.append(adp_independent_gradient(full, jac))
            sigma = item.sigma * factor**power
            sigmas.append(sigma)
            display.append(DisplayRow('RIGU', item.atoms, 0., value, sigma, item.record, group=power))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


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


def evaluate_delu(compiled, xs, rp):
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        value, full = adp_projection(xs, item.atoms, item.record)
        deltas.append(-value)
        design.append(adp_independent_gradient(full, jac))
        sigmas.append(item.sigma)
        display.append(DisplayRow('DELU', item.atoms, 0., value, item.sigma,
                                  item.record, group=item.order))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


# the names of the components of the SIMU and ISOR rows (DisplayRow.group)
ADP_COMPONENTS = ('Uiso', 'U11', 'U22', 'U33', 'U12', 'U13', 'U23')


@dataclass(frozen=True)
class SimilarAdp:
    kind: str
    atoms: tuple
    sigma: float
    record: object


def compile_similar_adp(ins, xs):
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
        for selection in resolver.resolve(instruction):
            refs = tuple(r for r in selection.atoms if not insfile._is_hydrogen(ins.atoms[r.index]))
            if any(r.symmetry is not None for r in refs):
                raise insfile.ShelxError(instruction.record, 'Unverified ADP symmetry reference in %s: %s' % (instruction.keyword, ', '.join(ins.atoms[r.index].label for r in refs if r.symmetry is not None)))
            for ref in refs:
                operations = xs.site_symmetry_table().get(ref.index).matrices()
                if len(operations) == 1:
                    continue
                if instruction.keyword == 'ISOR' and ins.atoms[ref.index].is_isotropic:
                    # an isotropic atom has no ISOR row (it is skipped below), wherever it is and in whichever PART
                    # (docs/findings/cif-inputs.md)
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
                    # an anisotropic atom: PART 0 on a two-fold axis, a mirror, a centre or a four-fold axis; on a two-fold
                    # axis (along y) the PART may be any positive number (docs/findings/cif-inputs.md)
                    verified = ((not ref.part and rotations in supported) or
                                (ref.part > 0 and rotations == supported[0]))
                else:
                    special_count = sum(len(xs.site_symmetry_table().get(r.index).matrices()) != 1
                                        for r in refs)
                    ordinary_parts = all(not r.part for r in refs if r.index != ref.index)
                    part_verified = (not ref.part or
                                     (ref.part == 1 and rotations == supported[0] and len(refs) == 2))
                    all_anisotropic = all(not ins.atoms[r.index].is_isotropic for r in refs)
                    mixed_pair = (len(refs) == 2 and not ref.part and rotations == supported[0]
                                  and not ins.atoms[ref.index].is_isotropic
                                  and sum(ins.atoms[r.index].is_isotropic for r in refs) == 1)
                    verified = (special_count == 1 and rotations in supported[:2]
                                and ordinary_parts and part_verified
                                and (all_anisotropic or mixed_pair))
                if not verified:
                    atom = ins.atoms[ref.index].label
                    raise insfile.ShelxError(instruction.record,
                        f'Unverified {instruction.keyword} special position for {atom}')
            if instruction.keyword == 'SIMU':
                for a, b in combinations(refs, 2):
                    if a.index == b.index:
                        continue
                    distance = np.linalg.norm(np.array(xs.unit_cell().orthogonalize(
                        tuple(np.array(xs.scatterers()[a.index].site)-np.array(xs.scatterers()[b.index].site)))))
                    if distance > cutoff + 1e-8:
                        continue
                    sigma = st if graph.terminal(a.index) or graph.terminal(b.index) else s
                    key = ('SIMU', min(a.index, b.index), max(a.index, b.index))
                    item = SimilarAdp('SIMU', (a, b), sigma, instruction.record)
                    if key not in selected_rows or sigma < selected_rows[key].sigma:
                        selected_rows[key] = item
            else:
                for a in refs:
                    if ins.atoms[a.index].is_isotropic:
                        continue
                    sigma = st if graph.isor_end(a.index) else s
                    if sigma <= 0:
                        continue
                    key = ('ISOR', a.index)
                    item = SimilarAdp('ISOR', (a,), sigma, instruction.record)
                    if key not in selected_rows or sigma < selected_rows[key].sigma:
                        selected_rows[key] = item
    return tuple(selected_rows.values())


def evaluate_similar_adp(compiled, xs, rp):
    cell = xs.unit_cell()
    basis = np.eye(6)
    cif = np.array([adptbx.u_star_as_u_cif(cell, tuple(v)) for v in basis]).T
    ueq = np.array([adptbx.u_star_as_u_iso(cell, tuple(v)) for v in basis])
    isotropic = np.array(adptbx.u_star_as_u_cif(cell, adptbx.u_iso_as_u_star(cell, 1.)))
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        matrix = cif if item.kind == 'SIMU' else cif - np.outer(isotropic, ueq)
        components = [(number, coeff, u, u) for number, coeff, u in zip(range(1, 7), matrix, isotropic if item.kind == 'SIMU' else np.zeros(6))]
        if item.kind == 'SIMU':
            first, second = (xs.scatterers()[index].flags.use_u_aniso() for index in sorted(ref.index for ref in item.atoms))
            if not first and not second:
                # two isotropic atoms: one row, the difference of their U (`SIMU Uiso C1 C2` of shelxl)
                components = [(0, np.zeros(6), 1., 1.)]
            elif not first:
                # an isotropic atom before an anisotropic one in the file: shelxl takes its U for the value of all six components, U23,
                # U13 and U12 too, and the isotropic tensor for their derivatives; after one, the isotropic tensor for both
                # (docs/findings/simu-isor.md)
                components = [(number, coeff, 1., slope) for number, coeff, _, slope in components]
        for component, coeff, iso_coeff, iso_slope in components:
            full, value = np.zeros(xs.parameter_map().n_parameters), 0.
            for sign, ref in zip((1, -1), item.atoms):
                scatterer = xs.scatterers()[ref.index]
                pm = xs.parameter_map()[ref.index]
                if scatterer.flags.use_u_aniso():
                    value += sign * float(coeff @ np.array(scatterer.u_star))
                    if pm.u_aniso >= 0:
                        full[pm.u_aniso:pm.u_aniso+6] += sign * coeff
                else:
                    value += sign * iso_coeff * scatterer.u_iso
                    if pm.u_iso >= 0:
                        full[pm.u_iso] += sign * iso_slope
            deltas.append(-value)
            design.append(adp_independent_gradient(full, jac))
            sigmas.append(item.sigma)
            atoms = item.atoms
            displayed = value if item.kind == 'SIMU' else -value
            if item.kind == 'SIMU' and atoms[0].index > atoms[1].index:
                atoms = atoms[::-1]
                displayed = -displayed
            display.append(DisplayRow(item.kind, atoms, 0., displayed, item.sigma, item.record, group=component))
    sigmas = np.array(sigmas, float)
    return Rows(np.array(deltas, float), np.array(design).reshape(len(deltas), jac.n_rows),
                1 / sigmas**2, len(deltas), tuple(display), 1 / sigmas**2)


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
            # and * over 4 residues numbered 30, 10, 40, 20, with the line before and inside the residues).  It
            # ignores a residue number written on an atom name, which takanawa does not; those are refused
            if any(s.residue is not None for s in selectors):
                raise insfile.ShelxError(instruction.record,
                    'Unverified FLAT residue number on an atom of a class or * instruction')
            first = {}
            for a in ins.atoms:
                first.setdefault(a.residue_number, a.index)
            resolved_groups = sorted(resolved_groups, key=lambda item: first.get(item.residue, len(ins.atoms)))
        for resolved in resolved_groups:
            everything = resolved.ordered_atoms or resolved.atoms
            if len({ins.atoms[a.index].residue_number for a in everything}) > 1:
                raise insfile.ShelxError(instruction.record, 'Unverified FLAT cross-residue selection: ' +
                                         ', '.join(ins.atoms[a.index].label for a in everything))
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


def evaluate_flat(groups, xs, rp):
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for group in groups:
        evaluated = []
        for atom in group.atoms[3:]:
            atoms = group.atoms[:3] + (atom,)
            value, full = volume_and_gradient(xs, atoms)
            deltas.append(-value)
            design.append((jac * flex.double(full)).as_numpy_array().copy())
            sigmas.append(group.sigma)
            evaluated.append((abs(value), atoms, value))
        if evaluated:
            index = max(range(len(evaluated)), key=lambda i: evaluated[i][0])
            _, atoms, value = evaluated[index]
            display.append(DisplayRow('FLAT', atoms, 0., value, group.sigma, group.record,
                                      flat_values=tuple(item[2] for item in evaluated),
                                      flat_index=index))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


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
    return Rows(np.array(deltas), np.array(design).reshape(len(deltas), n_independents),
                np.array(weights), len(deltas), tuple(display), np.array(reporting))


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
    merged = []
    for group in groups:
        pairs = dict((_written_pair_key(p), p) for p in group.pairs)
        if not pairs:
            continue
        matches = []
        changed = True
        while changed:
            changed = False
            for i, other in enumerate(merged):
                if i not in matches and other.sigma == group.sigma and any(
                        _written_pair_key(p) in pairs for p in other.pairs):
                    matches.append(i)
                    pairs.update((_written_pair_key(p), p) for p in other.pairs)
                    changed = True
        for i in sorted(matches, reverse=True):
            merged.pop(i)
        merged.append(EquivalentDistances(tuple(pairs.values()), group.sigma, group.record))
    return tuple(merged)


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
    items = list(raw)
    i = 0
    while i < len(items):
        pairs = items[i].pairs
        if (len({_written_pair_key(p) for p in pairs}) < 2
                or any(a.index == b.index and a.operation == b.operation for a, b in pairs)):
            items[i] = items[-1]
            items.pop()
        else:
            i += 1
    start = 0
    for sigma in sorted({group.sigma for group in items}):
        left, right = start, len(items) - 1
        while left <= right:
            while left <= right and items[left].sigma == sigma:
                left += 1
            while left <= right and items[right].sigma != sigma:
                right -= 1
            if left < right:
                items[left], items[right] = items[right], items[left]
                left += 1
                right -= 1
        start = left
    result = []
    start = 0
    while start < len(items):
        sigma = items[start].sigma
        keys = {_written_pair_key(p) for p in items[start].pairs}
        end = start + 1
        changed = True
        while changed:
            changed = False
            for i in range(end, len(items)):
                if items[i].sigma == sigma and any(_written_pair_key(p) in keys for p in items[i].pairs):
                    keys.update(_written_pair_key(p) for p in items[i].pairs)
                    items[end], items[i] = items[i], items[end]
                    end += 1
                    changed = True
        pairs = {}
        for group in items[start:end]:
            for pair in group.pairs:
                pairs.setdefault(_written_pair_key(pair), tuple(sorted(pair, key=lambda ref: ref.index)))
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


def compile_sadi(ins, xs=None):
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


def evaluate_equivalent_distances(groups, xs, rp):
    """All pairwise distance differences with separate fit and report weights."""
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, weights, report, display = [], [], [], [], []
    for group_index, group in enumerate(groups):
        m = len(group.pairs)
        if m < 2:
            # A single distance makes no rows, so its distance is never needed.
            continue
        evaluated = [distance_and_gradient(xs, pair) for pair in group.pairs]
        for i, j in combinations(range(m), 2):
            di, gi = evaluated[i]
            dj, gj = evaluated[j]
            deltas.append(dj - di)
            design.append((jac * flex.double(gi - gj)).as_numpy_array().copy())
            report.append(1 / group.sigma**2)
            weights.append((2 / m) / float(effective_sigma(group.sigma, dj - di))**2)
            indices = group.display_indices or tuple(range(m))
            pairs = group.display_pairs or group.pairs
            display.append(DisplayRow('SADI', (pairs[i], pairs[j]),
                                      dj, di, group.sigma, group.record, group_index,
                                      (indices[i], indices[j]), display_group=group.display_group))
    return Rows(np.array(deltas), np.array(design).reshape(len(deltas), jac.n_rows),
                np.array(weights), len(deltas), tuple(display), np.array(report))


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


def evaluate_distances(compiled, xs, reparametrisation, variables=None, variable_gradients=None):
    variables = variables or {}
    variable_gradients = variable_gradients or {}
    jac = reparametrisation.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        value, full = distance_and_gradient(xs, item.atoms)
        target = item.target.value(variables)
        if item.lower_bound and value >= target:
            continue
        deltas.append(target - value)
        row = (jac * flex.double(full)).as_numpy_array().copy()
        if item.target.variable is not None:
            row -= item.target.coefficient * variable_gradients[item.target.variable]
        design.append(row)
        sigmas.append(item.sigma)
        display.append(DisplayRow('BUMP' if item.lower_bound else item.kind, item.atoms, target, value,
                                  item.sigma, item.record))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


