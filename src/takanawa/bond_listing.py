"""Connectivity and bond geometry in the listing."""
from __future__ import annotations

from cctbx import sgtbx
from cctbx.eltbx import covalent_radii

from . import listing
from .shelx import insfile, sfac
from .shelx.pairs import operations
from .shelx.restraints import IDENTITY


class Operators:
    def __init__(self, ins):
        self.ins = ins
        self.operations = {}
        for r in ins.records:
            if r.keyword == 'HKLF':
                break
            if r.keyword == 'EQIV' and len(r.words) >= 2:
                self.operations.setdefault(sgtbx.rt_mx(''.join(r.words[1:]).lower()).as_xyz(),
                                           int(r.words[0][1:]))
        self.used_numbers = set(self.operations.values())
        self.used_ops = set()

    def name(self, ref):
        a = self.ins.atoms[ref.index]
        number = None
        if ref.operation != IDENTITY:
            operation = sgtbx.rt_mx(ref.operation).as_xyz()
            if operation not in self.operations:
                new = 1
                while new in self.used_numbers:
                    new += 1
                self.operations[operation] = new
                self.used_numbers.add(new)
            self.used_ops.add(operation)
            number = self.operations[operation]
        return listing.display_name(a.name, a.element, a.residue_number, a.part, number)

    def legend(self):
        if not self.used_ops:
            return []
        lines = [' Operators for generating equivalent atoms:']
        for op in sorted(self.operations, key=self.operations.get):
            lines.append(' $%d   %s' % (self.operations[op], op.replace(',', ', ')))
        return lines + ['', '']


def same_shared_group(ins, a, b):
    return any(a in group and b in group for group in ins.shared_sites)


def display_neighbours(graph, index):
    """Suppress a zero-length edge and duplicate physical neighbour sites."""
    origin = graph.sites[index]
    uc = graph.structure.unit_cell()
    seen = []
    result = []
    for ref in graph.neighbours(index):
        point = sgtbx.rt_mx(ref.operation) * graph.sites[ref.index]
        if uc.distance(origin, point) < 1e-7:
            continue
        if any(uc.distance(point, other_point) < 1e-7 and
               (ref.index == other_ref.index or same_shared_group(graph.ins, ref.index, other_ref.index))
               for other_ref, other_point in seen):
            continue
        seen.append((ref, point))
        result.append(ref)
    return tuple(result)


def assign_operators(graph, operators):
    """Allocate the numbers of the generated operations as SHELXL does (of 50 SHELXL legends, 46 agree
    in full and 44 in the numbers that the rows use): first the operation that is applied to the atom
    of the lower number of each pair of atoms (the pairs by the lower number and then the higher, a
    pair with itself after the other pairs of that atom, the operations of a pair in the order of the
    space group), then the other operations in the order of the table."""
    group_ops = [op.r().as_xyz() for op in graph.structure.space_group().all_ops()]
    edges = [(i, ref) for i in range(len(graph.ins.atoms))
             for ref in display_neighbours(graph, i) if ref.operation != IDENTITY]

    def key(item):
        i, ref = item
        operation = sgtbx.rt_mx(ref.operation)
        rotation = operation.r().as_xyz()
        return (ref.index, ref.index == i, i,
                group_ops.index(rotation) if rotation in group_ops else len(group_ops),
                tuple(operation.t().as_double()))
    for i, ref in sorted((item for item in edges if item[1].index <= item[0]), key=key):
        operators.name(ref)
    for _, ref in edges:
        operators.name(ref)


def add_note(notes, reason, item):
    """Collect the rows of one reason, in the order they are met."""
    notes.setdefault(reason, []).append(item)


def note_lines(notes, prefix='BOND'):
    """One warning for each reason: the first three affected rows and the count of the rest."""
    return ['Warning: %s %s: %s' % (prefix, reason, summarize_warnings(items))
            for reason, items in notes.items()]


def summarize_warnings(items):
    """List the first three affected rows and count the remainder."""
    summary = '; '.join(items[:3])
    if len(items) > 3:
        summary += '; and %d more' % (len(items) - 3)
    return summary


# SHELXL works in single precision, so a difference of the distances of some 1e-6 A can swap two
# neighbours; a conservative width, as for the restraint tables
TIE_WIDTH = 5e-5


def order_warnings(graph, operators):
    """Identify rows whose essentially equal distances have unverified tie order."""
    from .shelx.restraints import AtomRef
    warnings = []
    for atom in graph.ins.atoms:
        refs = display_neighbours(graph, atom.index)
        for i, ref in enumerate(refs):
            for other in refs[i+1:]:
                if abs(graph.distance(atom.index, ref) - graph.distance(atom.index, other)) < TIE_WIDTH:
                    warnings.append('%s: %s %s' % (operators.name(AtomRef(atom.index)),
                        operators.name(ref), operators.name(other)))
    return warnings


def htab_with_eqiv(ins):
    """Whether an HTAB names an atom of an EQIV, as in 'HTAB N2 Br1_$1'."""
    return any(r.keyword == 'HTAB' and any('$' in word for word in r.words) for r in ins.records)


def operator_order_warnings(graph, operators, equal_distances=False):
    """Name the rows whose symmetry operator numbers are not verified.  The numbers follow the order
    of the rows, so they may differ from SHELXL's where two neighbours are at equal distances
    (`equal_distances`).  SHELXL's legend can also show an operation that no row uses: with an HTAB
    that names an EQIV, or with a negative PART.  Without one of these nothing is named.  Equal
    distances alone do not matter with a single generated operation: its number is $1 either way."""
    from .shelx.restraints import AtomRef
    generated = {ref.operation for atom in graph.ins.atoms
                 for ref in display_neighbours(graph, atom.index) if ref.operation != IDENTITY}
    if not ((equal_distances and len(generated) > 1) or htab_with_eqiv(graph.ins)
            or any(atom.part < 0 for atom in graph.ins.atoms)):
        return []
    return [operators.name(AtomRef(atom.index)) + ': ' + ' '.join(
        operators.name(ref) for ref in display_neighbours(graph, atom.index)
        if ref.operation != IDENTITY)
        for atom in graph.ins.atoms
        if any(ref.operation != IDENTITY for ref in display_neighbours(graph, atom.index))]


class CovarianceSource:
    """The covariance of the sites in Cartesian axes and that of the cell, which the tables of the geometry (BOND,
    CONF, RTAB, MPLA, HTAB) take their su from.  `error` is the message of a failure (the su are then not
    written), `cell_unverified` is set where the cell's su is used with a lattice that was not verified."""

    def __init__(self, graph, refinement, has_su):
        self.cart_cov = self.cell_cov = self.parameter_map = None
        self.error = None
        self.blocks = []        # with BLOC, the covariance of each kept cycle (blocked.BlockSites)
        xs = graph.structure
        self.cell_unverified = (has_su and any(graph.ins.cell_su or ()) and
                                xs.space_group().crystal_system() not in
                                ('Triclinic', 'Monoclinic', 'Orthorhombic'))
        if not has_su:
            return
        from cctbx import covariance
        from cctbx.array_family import flex
        try:
            refinement.build_covariance()
            cov = refinement.full_covariance()
            self.parameter_map = xs.parameter_map()
            self.cart_cov = covariance.orthogonalize_covariance_matrix(cov, xs.unit_cell(), self.parameter_map)
            cell_cov = flex.double(flex.grid(6, 6), 0)
            for i, su in enumerate(graph.ins.cell_su or (0,)*6):
                cell_cov[i, i] = su**2
            self.cell_cov = cell_cov.matrix_symmetric_as_packed_u()
            self.blocks = refinement.block_sites()
        except Exception as error:     # noqa: BLE001 - the tables name the failure
            self.error = str(error)

    def refined(self, indices):
        """Whether a cycle gives the coordinates of one of the atoms a covariance: with BLOC, SHELXL writes no su of a
        measurement of atoms none of which a cycle refined."""
        return not self.blocks or any(part.sites_covariance(list(indices)).as_numpy_array().any()
                                      for part in self.blocks)

    def variants(self):
        """The covariances that the su of a measurement is the largest of: with BLOC that of each kept cycle, else
        the one of the structure."""
        return self.blocks or (self,)

    def sites_covariance(self, indices):
        """The packed covariance of the Cartesian sites of the atoms `indices` (a list of atom numbers)."""
        from cctbx import covariance
        from cctbx.array_family import flex
        return covariance.extract_covariance_matrix_for_sites(
            flex.size_t(list(indices)), self.cart_cov, self.parameter_map)


def covariance_source(graph, refinement, has_su):
    """The CovarianceSource of a refinement, made once for its present state: the tables of the geometry share
    the orthogonalised matrix (the full covariance is cached by the refinement itself, and it is the same
    object for one state of the structure)."""
    if not has_su or refinement is None:
        return CovarianceSource(graph, refinement, False)
    try:
        cov = refinement.full_covariance()
    except Exception:       # noqa: BLE001 - CovarianceSource names the failure
        return CovarianceSource(graph, refinement, True)
    cached = getattr(refinement, '_geometry_covariance', None)
    if cached is not None and cached[0] is cov:
        return cached[1]
    source = CovarianceSource(graph, refinement, True)
    refinement._geometry_covariance = (cov, source)
    return source


class AfixSu:
    """Whether the AFIX groups of an atom let SHELXL write the su of a measurement (a distance, an angle, a
    torsion angle, a plane), and the reason why it is not verified: of 50 BOND tables, a rigid group in one
    symmetry operation writes no su, a riding or rotating atom writes none in an angle at the parent and none
    in a distance to it unless the group refines its bond length (AFIX n = 4, 8)."""

    def __init__(self, refinement):
        self.riding = {}
        self.fixed = set()      # atoms of an AFIX n = 1 or 2 group, or of a placed group: not verified
        self.rigid_groups = []
        if refinement is not None:
            for group in refinement.model.afix_groups:
                if group.kind in ('riding_h', 'riding', 'rotating'):
                    for index in group.atoms:
                        self.riding[index] = group
                if group.kind == 'fixed' or group.placed:
                    self.fixed.update(group.atoms)
                if group.kind == 'rigid':
                    self.rigid_groups.append(group)

    def rule(self, refs, kind):
        """(whether an su is written, why it is not verified) for a measurement of the atoms `refs`; `kind` is
        'distance', 'angle' (the centre is refs[1]), or 'torsion' and 'plane' (the rows of CONF, RTAB, MPLA)."""
        if any(ref.index in self.fixed for ref in refs):
            return False, 'AFIX n = 1 or 2, or placed atom, not verified'
        if any(all(ref.index in group.atoms for ref in refs) for group in self.rigid_groups):
            if len({ref.operation for ref in refs}) == 1:
                return False, None
            return False, 'rigid group atoms in different symmetry operations, not verified'
        members = [ref for ref in refs if ref.index in self.riding]
        if not members:
            return True, None
        if kind in ('torsion', 'plane'):
            return False, 'riding atom, not verified'
        if kind == 'angle':
            centre = refs[1]
            if centre.index not in self.riding and all(
                    ref.operation == IDENTITY and self.riding[ref.index].pivot == centre.index
                    for ref in members):
                return False, None
        else:
            centre, other = refs
            if centre.index not in self.riding and other.index in self.riding:
                group = self.riding[other.index]
                if other.operation == IDENTITY and group.pivot == centre.index:
                    return group.sizeable, None
        return False, 'riding atom not at its parent, not verified'


def covalent_radius(element):
    """The radius of an SFAC element, and whether cctbx has none (then 0.0): T has that of H."""
    try:
        return covalent_radii.table('H' if element.upper() == 'T' else element).radius(), True
    except Exception:       # noqa: BLE001 - a label that is no element of the table
        return 0.0, False


def connectivity_lines(graph, operators=None, notes=None):
    """Format the initial heavy-atom connectivity and its symmetry operators.  An SFAC label with
    no radius in the table is written with 0.000 and named in `notes`."""
    ins = graph.ins
    operators = operators or Operators(ins)
    assign_operators(graph, operators)
    name = operators.name
    # SHELXL fills the heading with spaces to 119 characters
    lines = [(' Covalent radii and connectivity table for  ' + ins.title).ljust(119)]
    for k, element in enumerate(ins.sfac):
        own = sfac.radius(ins, k)
        radius, known = covalent_radius(element) if own is None else (own, True)
        if not known and notes is not None:
            add_note(notes, 'has no radius for the SFAC label (0.000 written)', element)
        lines.append(' %-4s %7.3f' % (element, radius))
    lines.append('')
    from .shelx.restraints import AtomRef
    for atom in ins.atoms:
        if insfile._is_hydrogen(atom):
            continue
        head = ' ' + name(AtomRef(atom.index)) + ' - '
        neighbours = [name(ref) for ref in display_neighbours(graph, atom.index)]
        if not neighbours:
            lines.append(head + 'no bonds found')
            continue
        lines.append(head + ' '.join(neighbours))
    lines += ['', '']
    return lines + operators.legend()


def verified_hydrogen_image(op, site):
    """A translation, or a two-fold axis, a mirror plane or an inversion centre through the site of
    the parent: the images of a hydrogen atom that SHELXL was seen not to list."""
    if op.r().is_unit_mx():
        return True
    if op.r().info().type() not in (2, -1, -2):
        return False
    moved = op * site
    return all(abs(m - s - round(m - s)) < 1e-4 for m, s in zip(moved, site))


def hydrogen_neighbours(graph, images=None):
    """Hydrogen neighbours appended after the heavy-atom graph for BOND $H, in the order of the
    atom list.  SHELXL lists no image of a hydrogen atom (a translation, a two-fold axis, a mirror
    plane or an inversion centre at the parent were compared); the rows of other images that
    would be listed are collected in `images` as (heavy atom, hydrogen atom, operation)."""
    from .shelx.restraints import AtomRef
    result = [[] for _ in graph.ins.atoms]
    if not any(insfile._is_hydrogen(a) for a in graph.ins.atoms):
        return result
    cutoff = 2 * max(graph.radii, default=0) + .5
    pairs = graph.structure.pair_asu_table(distance_cutoff=cutoff).extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    for i, row in enumerate(pairs):
        a = graph.ins.atoms[i]
        if insfile._is_hydrogen(a):
            continue
        for j, ops in row.items():
            b = graph.ins.atoms[j]
            if not insfile._is_hydrogen(b):
                continue
            for op in operations(ops):
                if a.part and b.part and abs(a.part) != abs(b.part):
                    continue
                ref = AtomRef(j, op.as_xyz(), b.part)
                if graph.distance(i, ref) >= graph.radii[i] + graph.radii[j] + .5:
                    continue
                if op.is_unit_mx():
                    result[i].append(ref)
                elif images is not None and a.part >= 0 and b.part >= 0:
                    verified = verified_hydrogen_image(op, graph.sites[i])
                    if not verified:
                        images.append((i, j, op.as_xyz()))
        result[i].sort(key=lambda ref: (ref.index, ref.operation))
    return result


def bond_lines(graph, operators, refinement=None, has_su=False, include_h=False, hydrogens=None,
               images=None):
    """Build the BOND geometry rows in the current fractional coordinates.  Returns the lines and
    the notes (reason -> rows) of the rows that are not verified (`note_lines` makes the warnings)."""
    import math
    from cctbx import geometry
    from .shelx.restraints import AtomRef

    xs = graph.structure
    uc = xs.unit_cell()
    sites = xs.sites_frac()
    notes = {}
    source = covariance_source(graph, refinement, has_su)
    cart_cov, cell_cov = source.cart_cov, source.cell_cov
    covariance_error, cell_unverified = source.error, source.cell_unverified

    def site(ref):
        return uc.orthogonalize(sgtbx.rt_mx(ref.operation) * sites[ref.index])

    afix_su = AfixSu(refinement)

    def su_rule(refs, angle):
        return afix_su.rule(refs, 'angle' if angle else 'distance')

    def value(refs, angle=False):
        xyz = [site(ref) for ref in refs]
        try:
            measurement = geometry.angle(xyz) if angle else geometry.distance(xyz)
            v = measurement.angle_model if angle else measurement.distance_model
            sigma = None
            row_name = '-'.join(operators.name(r) for r in refs)
            if covariance_error is not None:
                add_note(notes, 'su not calculated (covariance: %s)' % covariance_error, row_name)
            elif cell_unverified:
                add_note(notes, 'su: cell covariance not verified', row_name)
            su_written, su_reason = su_rule(refs, angle) if has_su else (False, None)
            su_written = su_written and source.refined([ref.index for ref in refs])
            if su_reason:
                add_note(notes, 'su: ' + su_reason, row_name)
            linear = angle and (abs(v) < 1e-7 or abs(v - 180) < 1e-7)
            if cart_cov is not None and su_written and not linear:
                try:
                    ops = tuple(sgtbx.rt_mx(ref.operation) for ref in refs)
                    variances = []
                    for part in source.variants():
                        sub = part.sites_covariance([ref.index for ref in refs])
                        # (with BLOC the derivatives are those of the coordinates after the cycle of the covariance)
                        taken = getattr(part, 'sites', None)
                        at = measurement
                        if taken is not None:
                            moved = [uc.orthogonalize(sgtbx.rt_mx(ref.operation) * taken[ref.index]) for ref in refs]
                            at = geometry.angle(moved) if angle else geometry.distance(moved)
                        if angle:
                            site_variance = at.variance(sub, uc, ops)
                            total = at.variance(sub, cell_cov, uc, ops)
                            # cctbx returns the cell contribution in radians squared,
                            # while the site contribution is in degrees squared.
                            variances.append(site_variance + (total - site_variance) * (180 / math.pi)**2)
                        else:
                            variances.append(at.variance(sub, cell_cov, uc, ops[1]))
                    variance = max(variances)
                    if variance > 2e-16:
                        sigma = math.sqrt(variance)
                except Exception as error:
                    add_note(notes, 'su not calculated', '%s (%s)' % (row_name, error))
            return v, sigma
        except Exception as error:
            add_note(notes, 'value not calculated and written as 0.0',
                     '%s (%s)' % ('-'.join(operators.name(r) for r in refs), error))
            return 0.0, None

    def field(v, sigma, angle=False):
        digits = 2 if angle else 4
        if sigma is not None:
            sigma = min(sigma, 9.99 if angle else 9.999)
        number = ('%7.' + str(digits) + 'f') % v
        return (number + ((' (%.*f)' % (digits, sigma)) if sigma is not None else ' ' * (digits+5))
                + ('' if angle else ' '))

    if hydrogens is None:
        images = []
        hydrogens = hydrogen_neighbours(graph, images) if include_h else [[] for _ in graph.ins.atoms]
    for i, j, operation in images or ():
        add_note(notes, 'hydrogen image not listed (not verified)', '%s: %s (%s)' % (
            operators.name(AtomRef(i)), operators.name(AtomRef(j)), operation))
    if not any(display_neighbours(graph, atom.index) for atom in graph.ins.atoms
               if not insfile._is_hydrogen(atom)):
        # SHELXL writes no heading and no block when the heavy atoms have no bond at all, also not
        # the blocks of the H atoms of BOND $H
        return [], notes
    lines = [' Bond lengths and angles', '']
    seen_centres = []
    for atom in graph.ins.atoms:
        if insfile._is_hydrogen(atom):
            continue
        point = sites[atom.index]
        if graph.ins.shared_sites and any(uc.distance(point, previous_point) < 1e-7 and
                                          same_shared_group(graph.ins, atom.index, previous_index)
                                          for previous_index, previous_point in seen_centres):
            continue
        seen_centres.append((atom.index, point))
        refs = display_neighbours(graph, atom.index) + tuple(hydrogens[atom.index])
        if not refs:
            continue
        centre = AtomRef(atom.index)
        label = operators.name(centre)
        lines.append(' %-15s Distance        Angles' % (label + ' -'))
        for i, ref in enumerate(refs):
            d, sigma = value((centre, ref))
            row = ' %-9.9s' % operators.name(ref) + field(d, sigma)
            for previous in refs[:min(i, 7)]:
                a, a_sigma = value((ref, centre, previous), angle=True)
                row += field(a, a_sigma, angle=True)
            lines.append(row)
        lines.append(('                 ' + '%-16s' % label + ''.join(
            '%-14s' % operators.name(ref) for ref in refs[:min(len(refs)-1, 7)]))[:-1])
        lines.append('')
    return lines, notes
