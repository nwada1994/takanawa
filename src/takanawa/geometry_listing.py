"""The tables of the geometry that use the covariance in the listing: the torsion angles of CONF, the tables of
RTAB, the least-squares planes of MPLA and the hydrogen bonds of HTAB (step L-6d, docs/findings/listing-geometry.md).

Every table is written in the words, the columns and the blank lines of SHELXL's name.lst; where a rule was not
seen in SHELXL's output (a form of the instruction, a case of the atom's AFIX group) the table is written as far
as it is verified and the case is named in a warning, as the BOND tables are (bond_listing.py)."""
from __future__ import annotations

import math
import re
from types import SimpleNamespace

import numpy as np
from cctbx import geometry, sgtbx

from . import bond_listing, listing
from .shelx import insfile, restraints, sfac
from .shelx.pairs import operations
from .shelx.restraints import AtomRef, IDENTITY

# a torsion angle of CONF is listed about a bond shorter than this (CONF d changes it), when neither of the angles
# at the bond is nearly 180 degrees (the largest one listed is 165.2, the smallest one left out 170.3)
CONF_BOND = 1.9
LINEAR_ANGLE = 170.0
# the hydrogen bonds of HTAB: H...A shorter than r(A) + 2.0 A, the angle D-H...A above 110 degrees, and the
# elements that SHELXL takes as acceptors (Cl, F, N, O, S, Br seen; C, B and the metals never)
HTAB_REACH = 2.0
HTAB_ANGLE = 110.0
ACCEPTORS = frozenset(('N', 'O', 'F', 'S', 'CL', 'BR'))
# acceptors SHELXL was seen to leave out (C, B, Cu, Rb, Zn); the other main-group elements that could accept (Se, I, P,
# Si ...) were not seen in a structure, so a contact to them is named
UNVERIFIED_ACCEPTORS = frozenset(('SE', 'I', 'P', 'SI', 'AS', 'TE', 'GE', 'SN', 'SB'))
DONORS = frozenset(('C', 'N', 'O'))
# the covalent radii of the acceptors that SHELXL prints in the heading of every listing (the cctbx radii of Cordero differ:
# F 0.57, Cl 1.02, Br 1.20): the limit of H...A is r(A) + 2.0.  A contact this close to the limit is named
HTAB_RADII = {'N': 0.70, 'O': 0.66, 'F': 0.64, 'S': 1.03, 'CL': 0.99, 'BR': 1.14}
HTAB_BAND = 0.01
# the rule by which SHELXL writes a row for `HTAB D A` (the H of D nearest to A) or `No suitable H-bond found`, from 45
# pairs (8 rows, 37 without) of two runs of step L-6r on one structure (docs/findings/output-review.md, section 11): a row for H...A up to
# 3.42 A with the angle D-H...A from 95.3 degrees; none for H...A from 3.73 A (angles of 104 to 152 degrees) and for
# angles up to 68.8 degrees (H...A of 2.55 to 3.40 A).  Between them the rule was not found: a pair there is written by
# the round limits 3.5 A and 90 degrees and named
SPECIFIED_ROW_MAX_HA = 3.42
SPECIFIED_ROW_MIN_ANGLE = 95.3
SPECIFIED_NONE_MIN_HA = 3.73
SPECIFIED_NONE_MAX_ANGLE = 68.8
SPECIFIED_LIMIT_HA = 3.5
SPECIFIED_LIMIT_ANGLE = 90.0
# the pairs that the rule was seen for: a C donor and an N or O acceptor (the 45 pairs of the two runs, docs/findings/
# output-review.md, section 11.2).  A pair of another element is written by the same rule and named (step L-6r)
RULE_DONOR = 'C'
RULE_ACCEPTORS = frozenset(('N', 'O'))
CONF_HEADING = ' Selected torsion angles'
RTAB_HEADINGS = {'DIST': ' Distance DIST  ', 'CONT': ' Distance CONT  ', 'ANGL': ' Angle ANGL  ',
                 'TORS': ' Dihedral angle TORS  '}
RTAB_COUNTS = {'DIST': 2, 'CONT': 2, 'ANGL': 3, 'TORS': 4}
MPLA_HEADING = ' Least-squares planes (x,y,z in crystal coordinates) and deviations from them'
MPLA_NOTE = ' (* indicates atom used to define plane)'
SPECIFIED_HEADING = ' Specified hydrogen bonds (with esds except fixed and riding H)'
SPECIFIED_COLUMNS = '  D-H          H...A        D...A        <(DHA)'
HTAB_HEADING = ' Hydrogen bonds with  H..A < r(A) + 2.000 Angstroms  and  <DHA > 110 deg.'
HTAB_NOTE = ' Appropriate HTAB instructions appended to .res file for future use.'
HTAB_COLUMNS = ' D-H                    d(D-H)   d(H..A)   <DHA    d(D..A)    A'
RES_HTAB_REM = 'REM Instructions for potential hydrogen bonds'


def instructions(ins, keyword):
    """The records of an instruction before HKLF."""
    after = {id(record) for record in ins.after_hklf}
    return [r for r in ins.records if r.keyword == keyword and id(r) not in after]


def has_geometry_tables(ins):
    return any(instructions(ins, keyword) for keyword in ('CONF', 'RTAB', 'MPLA', 'HTAB'))


def _numbers(words):
    return [w for w in words if insfile.is_number(w)]


def _names(words):
    return [w for w in words if not insfile.is_number(w)]


class Names:
    """The atoms that the names of an instruction stand for (with the residue in force, a class suffix, the part
    and the symmetry of _$n), as the restraint instructions read their names."""

    def __init__(self, ins):
        self.ins = ins
        self.resolver = restraints.Resolver(ins)
        after = {id(r) for r in ins.after_hklf}
        operations = []
        for r in ins.records:
            if r.keyword == 'EQIV' and len(r.words) >= 2 and id(r) not in after and r.words[0].startswith('$'):
                try:
                    operations.append((int(r.words[0][1:]), sgtbx.rt_mx(''.join(r.words[1:]).lower()).as_xyz()))
                except (ValueError, RuntimeError):
                    continue
        self.operations = tuple(operations)

    def residues(self, record):
        """The residues that a line is applied to; `*` does not take residue 0, as for the restraints (shelxl)."""
        residues = insfile.residues_of(self.ins, record)
        return [n for n in residues if n != 0] if record.suffix == '*' else residues

    def refs(self, record, token, residue):
        """The AtomRefs of `token` in `residue`: () when no atom has the name."""
        instruction = SimpleNamespace(record=record, keyword=record.keyword, suffix=record.suffix,
                                      operations=self.operations)
        try:
            return tuple(AtomRef(r.index, sgtbx.rt_mx(r.operation).as_xyz(), r.part, r.symmetry)
                         for r in self.resolver._select(token, instruction, residue))
        except insfile.ShelxError:
            return ()


# a torsion angle this close to 0 or 180 degrees may be fixed by the symmetry (SHELXL writes its su as 0.00)
SYMMETRIC_TORSION = 0.005


def image_rotation(refs, M):
    """blockdiag(M R M^-1) of the atoms of `refs`: the Cartesian covariance of a symmetry equivalent is that of its
    atom turned by the rotation R of its operation (the translation does not change a covariance)."""
    n = len(refs)
    T = np.zeros((3 * n, 3 * n))
    inverse = np.linalg.inv(M)
    for i, ref in enumerate(refs):
        R = np.array(sgtbx.rt_mx(ref.operation).r().as_double()).reshape(3, 3)
        T[3 * i:3 * i + 3, 3 * i:3 * i + 3] = M @ R @ inverse
    return T


def image_fractions(sites, refs):
    """The fractional coordinates of the atoms of `refs` after their operations, (n, 3)."""
    return np.array([np.array(sgtbx.rt_mx(ref.operation) * sites[ref.index]) for ref in refs])


def fixed_by_symmetry(graph, refs, value):
    """Whether a torsion angle of 0 or 180 degrees has an atom on a special position, where the symmetry may fix it:
    its su is then not verified (takanawa's 0.05 where SHELXL writes 0.00, docs/findings/listing-geometry.md, 6)."""
    if min(abs(value), abs(abs(value) - 180.0)) > SYMMETRIC_TORSION:
        return False
    table = graph.structure.site_symmetry_table()
    return any(not table.get(ref.index).is_point_group_1() for ref in refs)


class Measure:
    """The values of the distances, angles and torsion angles of atoms with their su, from the covariance of the
    sites (the BOND tables' way, bond_listing.bond_lines)."""

    def __init__(self, graph, operators, refinement=None, has_su=False):
        self.graph = graph
        self.operators = operators
        self.uc = graph.structure.unit_cell()
        self.sites = graph.sites
        self.has_su = has_su
        self.notes = {}
        self._cell_matrices = {}
        self.source = bond_listing.covariance_source(graph, refinement, has_su)
        self.afix = bond_listing.AfixSu(refinement)

    def note(self, reason, item):
        bond_listing.add_note(self.notes, reason, item)

    def cartesian(self, ref):
        return self.uc.orthogonalize(sgtbx.rt_mx(ref.operation) * self.sites[ref.index])

    def label(self, refs):
        return '-'.join(self.operators.name(r) for r in refs)

    def su_allowed(self, refs, kind):
        """Whether the su is written, naming the rows whose rule is not verified."""
        if not self.has_su:
            return False
        source = self.source
        if source.error is not None:
            self.note('su not calculated (covariance: %s)' % source.error, self.label(refs))
            return False
        if source.cell_unverified:
            self.note('su: cell covariance not verified', self.label(refs))
        written, reason = self.afix.rule(refs, kind)
        if reason:
            self.note('su: ' + reason, self.label(refs))
        return written and source.refined([ref.index for ref in refs])

    def _torsion_variance(self, refs):
        """The variance of a torsion angle in degrees squared by the propagation of the covariance of the four
        sites (and of the cell) with numerical derivatives.  cctbx's dihedral.variance is not used: its gradient
        d_angle_d_sites is right for the first two atoms, has the sign of the fourth atom's gradient reversed, and
        gives the third atom its true gradient plus twice the true gradient of the fourth (at a general set of sites),
        so its variance is wrong for any covariance, not only with correlations (docs/findings/listing-geometry.md,
        3).  The numerical propagation agrees with SHELXL's su to two decimals."""
        source = self.source
        M = np.array(self.uc.orthogonalization_matrix()).reshape(3, 3)
        ops = [sgtbx.rt_mx(ref.operation) for ref in refs]
        T = image_rotation(refs, M)
        indices = [ref.index for ref in refs]
        covs = [T @ part.sites_covariance(indices).matrix_packed_u_as_symmetric().as_numpy_array() @ T.T
                for part in source.variants()]
        # (with BLOC the derivatives are those of the coordinates after the cycle of each covariance)
        places = [np.array([c for ref in refs for c in (
            self.cartesian(ref) if getattr(part, 'sites', None) is None
            else self.uc.orthogonalize(sgtbx.rt_mx(ref.operation) * part.sites[ref.index]))])
                  for part in source.variants()]

        def torsion(x):
            return geometry.dihedral([tuple(p) for p in x.reshape(4, 3).tolist()]).dihedral_model
        values = []
        for x0, cov in zip(places, covs):
            jac = np.zeros(12)
            for k in range(12):
                plus, minus = x0.copy(), x0.copy()
                plus[k] += 1e-5
                minus[k] -= 1e-5
                delta = (torsion(plus) - torsion(minus) + 180) % 360 - 180
                jac[k] = delta / 2e-5
            values.append(float(jac @ cov @ jac))
        variance = max(values)
        cell_su = np.array(self.graph.ins.cell_su or (0,) * 6, dtype=float)
        if cell_su.any():
            from cctbx import uctbx
            fractions = [np.array(op.r().as_double()).reshape(3, 3) @ np.array(self.sites[ref.index])
                         + np.array(op.t().as_double()) for ref, op in zip(refs, ops)]
            cell0 = np.array(self.uc.parameters())

            def by_cell(cell, k, side):
                # (the matrix of a changed cell is the same for every torsion angle)
                key = (k, side)
                if key not in self._cell_matrices:
                    self._cell_matrices[key] = np.array(
                        uctbx.unit_cell(tuple(float(c) for c in cell)).orthogonalization_matrix()).reshape(3, 3)
                m = self._cell_matrices[key]
                return torsion(np.array([c for f in fractions for c in m @ f]))
            for k in range(6):
                if cell_su[k]:
                    plus, minus = cell0.copy(), cell0.copy()
                    h = 1e-6 * max(1.0, cell0[k])
                    plus[k] += h
                    minus[k] -= h
                    delta = (by_cell(plus, k, 1) - by_cell(minus, k, -1) + 180) % 360 - 180
                    variance += (delta / (2 * h) * cell_su[k]) ** 2
        return variance

    def _variance(self, measurement, refs, kind):
        if kind == 'torsion':
            return self._torsion_variance(refs)
        return max(self._variance_of(part, measurement, refs, kind) for part in self.source.variants())

    def _variance_of(self, part, measurement, refs, kind):
        source = self.source
        sub = part.sites_covariance([ref.index for ref in refs])
        ops = tuple(sgtbx.rt_mx(ref.operation) for ref in refs)
        taken = getattr(part, 'sites', None)
        if taken is not None:       # (BLOC: the coordinates after the cycle of the covariance)
            moved = [self.uc.orthogonalize(op * taken[ref.index]) for op, ref in zip(ops, refs)]
            measurement = (geometry.distance if kind == 'distance' else geometry.angle)(moved)
        if kind == 'distance':
            return measurement.variance(sub, source.cell_cov, self.uc, ops[1])
        site_variance = measurement.variance(sub, self.uc, ops)
        total = measurement.variance(sub, source.cell_cov, self.uc, ops)
        # cctbx returns the cell contribution in radians squared, the site contribution in degrees squared
        return site_variance + (total - site_variance) * (180 / math.pi) ** 2

    def value(self, refs, kind):
        """(value, su or None) of the distance, angle (centre refs[1]) or torsion angle of the atoms."""
        xyz = [self.cartesian(ref) for ref in refs]
        if kind == 'distance' and refs[0].operation != IDENTITY:
            # the distance does not change when both sites move by the first operation's inverse
            relative = sgtbx.rt_mx(refs[0].operation).inverse().multiply(sgtbx.rt_mx(refs[1].operation))
            refs = (AtomRef(refs[0].index), AtomRef(refs[1].index, relative.as_xyz()))
            xyz = [self.cartesian(ref) for ref in refs]
        try:
            measurement = {'distance': geometry.distance, 'angle': geometry.angle,
                           'torsion': geometry.dihedral}[kind](xyz)
        except Exception as error:      # noqa: BLE001
            self.note('value not calculated and written as 0.0', '%s (%s)' % (self.label(refs), error))
            return 0.0, None
        value = {'distance': lambda m: m.distance_model, 'angle': lambda m: m.angle_model,
                 'torsion': lambda m: m.dihedral_model}[kind](measurement)
        sigma = None
        if self.su_allowed(refs, kind):
            try:
                variance = self._variance(measurement, refs, kind)
                if variance > 2e-16:
                    sigma = math.sqrt(variance)
                elif kind == 'torsion':
                    sigma = 0.0     # a torsion angle of exactly 0 or 180 degrees (a mirror plane): ( 0.00)
            except Exception as error:      # noqa: BLE001
                self.note('su not calculated', '%s (%s)' % (self.label(refs), error))
        if kind == 'torsion' and sigma and fixed_by_symmetry(self.graph, refs, value):
            self.note('torsion angle of 0 or 180 degrees with an atom on a special position: su not verified',
                      self.label(refs))
        if kind == 'torsion' and value < -179.995:
            value = 180.0       # SHELXL writes +180.00
        return value, sigma


def angle_between(p, q, r):
    """The angle in degrees at q of three Cartesian points."""
    a, b = np.array(p) - np.array(q), np.array(r) - np.array(q)
    c = float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def same_atom(a, b):
    return a.index == b.index and sgtbx.rt_mx(a.operation).as_xyz() == sgtbx.rt_mx(b.operation).as_xyz()


def parts_agree(ins, refs):
    """Atoms of different disorder parts (a part of 0 goes with every part) are not in one torsion angle."""
    return len({abs(ins.atoms[r.index].part) for r in refs} - {0}) <= 1


# ---------------------------------------------------------------------------------------------------------
# CONF and RTAB
# ---------------------------------------------------------------------------------------------------------

def conf_torsions(graph, max_bond=CONF_BOND):
    """The torsion angles A-B-C-D of CONF without atom names, as SHELXL lists them: for each atom C in the order
    of the atom list, each bond to an earlier atom B of the asymmetric unit (in the order of the connectivity table)
    shorter than `max_bond`, each atom D bonded to C (the outer loop) and each atom A bonded to B.  A and D may be
    symmetry equivalents; the torsion angle is left out when A and D are one atom, when the atoms are in
    different parts, or when the angle at B or C is more than LINEAR_ANGLE.  Hydrogen atoms are not in the graph."""
    ins = graph.ins
    uc = graph.structure.unit_cell()
    sites = graph.sites
    rows = []

    def xyz(ref):
        return uc.orthogonalize(sgtbx.rt_mx(ref.operation) * sites[ref.index])
    for c, atom in enumerate(ins.atoms):
        if insfile._is_hydrogen(atom):
            continue
        centre = AtomRef(c, IDENTITY, atom.part)
        neighbours_c = bond_listing.display_neighbours(graph, c)
        for b in neighbours_c:
            if b.operation != IDENTITY or b.index >= c or graph.distance(c, b) >= max_bond:
                continue
            neighbours_b = bond_listing.display_neighbours(graph, b.index)
            for d in neighbours_c:
                if d.index == b.index and d.operation == b.operation:
                    continue
                for a in neighbours_b:
                    if (a.index == c and a.operation == IDENTITY) or same_atom(a, d):
                        continue
                    refs = (a, b, centre, d)
                    if not parts_agree(ins, refs):
                        continue
                    points = [xyz(r) for r in refs]
                    if (angle_between(points[0], points[1], points[2]) > LINEAR_ANGLE
                            or angle_between(points[1], points[2], points[3]) > LINEAR_ANGLE):
                        continue
                    rows.append(refs)
    return rows


def read_conf(ins, names, notes):
    """(the largest bond length of the table of all the torsion angles or None, the torsion angles of the names, whether
    the table of all of them is asked for) of the CONF instructions: no names and no number, or one number, is the
    table of all the torsion angles (CONF d: the largest length of the central bond), four atom names one torsion angle
    per residue.  Any other form, and a second CONF, is named."""
    records = instructions(ins, 'CONF')
    all_torsions, max_bond, explicit = False, CONF_BOND, []
    for k, record in enumerate(records):
        numbers, words = _numbers(record.words), _names(record.words)
        if k:
            bond_listing.add_note(notes, 'form not verified (a second CONF instruction; the first one only is used)',
                                  record.text.strip())
            continue
        if not words and len(numbers) <= 1 and record.suffix is None:
            all_torsions = True
            if numbers:
                max_bond = float(numbers[0])
        elif len(words) == 4 and not numbers:
            for residue in names.residues(record):
                found = [names.refs(record, w, residue) for w in words]
                if not all(found):
                    bond_listing.add_note(notes, 'atom not found, no row written', record.text.strip())
                    continue
                if any(len(f) > 1 for f in found):
                    bond_listing.add_note(notes, 'a name matches several atoms (the first is used, not verified)',
                                          record.text.strip())
                explicit.append(tuple(f[0] for f in found))
        else:
            bond_listing.add_note(notes, 'form not verified, not written', record.text.strip())
    return (max_bond if all_torsions else None), explicit, all_torsions


def angle_row(value, sigma, label, trailing=''):
    if sigma is not None:
        return ' %8.2f ( %4.2f)  %s%s' % (value, min(sigma, 99.99), label, trailing)
    return ' %8.2f  %s%s' % (value, label, trailing)


def distance_row(value, sigma, label, trailing=''):
    if sigma is not None:
        return ' %9.4f (%6.4f)  %s%s' % (value, min(sigma, 9.9999), label, trailing)
    return ' %9.4f  %s%s' % (value, label, trailing)


def conf_lines(measure, rows):
    """The table of CONF: heading, a blank line, the rows (with su if the covariance is there)."""
    lines = [CONF_HEADING, '']
    for refs in rows:
        value, sigma = measure.value(refs, 'torsion')
        lines.append(angle_row(value, sigma, ' - '.join(measure.operators.name(r) for r in refs)))
    return lines


def read_rtab(ins, names, notes):
    """[(code, [refs of one row ...])] of the RTAB instructions, a table per code in the order the codes first
    appear, a row per instruction."""
    tables = {}
    for record in instructions(ins, 'RTAB'):
        words = record.words
        if not words:
            bond_listing.add_note(notes, 'form not verified, not written', record.text.strip())
            continue
        code, atoms = words[0].upper(), words[1:]
        if code not in RTAB_COUNTS or len(atoms) != RTAB_COUNTS[code]:
            bond_listing.add_note(notes, 'code or number of atoms not verified, not written', record.text.strip())
            continue
        for residue in names.residues(record):
            found = [names.refs(record, w, residue) for w in atoms]
            if not all(found):
                bond_listing.add_note(notes, 'atom not found, no row written', record.text.strip())
                continue
            if any(len(f) > 1 for f in found):
                bond_listing.add_note(notes, 'a name matches several atoms (the first is used, not verified)',
                                      record.text.strip())
            tables.setdefault(code, []).append(tuple(f[0] for f in found))
    return tables


def rtab_lines(measure, code, rows):
    """One table of RTAB: the heading and the rows (no blank line between)."""
    kind = {'DIST': 'distance', 'CONT': 'distance', 'ANGL': 'angle', 'TORS': 'torsion'}[code]
    lines = [RTAB_HEADINGS[code]]
    for refs in rows:
        value, sigma = measure.value(refs, kind)
        label = ' - '.join(measure.operators.name(r) for r in refs)
        lines.append((distance_row if kind == 'distance' else angle_row)(value, sigma, label, ' '))
    return lines


# ---------------------------------------------------------------------------------------------------------
# MPLA
# ---------------------------------------------------------------------------------------------------------

def fit_plane(points):
    """(unit normal, distance from the origin) of the unweighted least-squares plane of Cartesian points; the
    normal is turned so that the distance is positive, as SHELXL prints it."""
    centre = points.mean(axis=0)
    normal = np.linalg.svd(points - centre)[2][-1]
    distance = float(normal @ centre)
    if distance < 0:
        normal, distance = -normal, -distance
    return normal, distance


def _jacobian(function, x0, step=1e-5):
    f0 = np.atleast_1d(function(x0))
    jac = np.zeros((len(f0), len(x0)))
    for i in range(len(x0)):
        plus, minus = x0.copy(), x0.copy()
        plus[i] += step
        minus[i] -= step
        jac[:, i] = (np.atleast_1d(function(plus)) - np.atleast_1d(function(minus))) / (2 * step)
    return jac


class Plane:
    """A least-squares plane of MPLA: the atoms (refs) and how many of them define it."""

    def __init__(self, refs, defining):
        self.refs = refs
        self.defining = defining


def read_mpla(ins, names, notes):
    """The planes of the MPLA instructions, one for each residue the instruction applies to (the residue in force,
    the number, the class or * of its suffix).  A suffix is not seen in SHELXL's listings: it is named once."""
    planes = []
    for record in instructions(ins, 'MPLA'):
        words = record.words
        defining = None
        if words and insfile.is_number(words[0]):
            defining, words = int(float(words[0])), words[1:]
        if record.suffix is not None:
            bond_listing.add_note(notes, 'residue suffix: one plane for each residue, the form not verified',
                                  record.text.strip())
        for residue in names.residues(record):
            found = []
            for word in insfile.expand_ranges(ins, words, residue):
                refs = names.refs(record, word, residue)
                if not refs:
                    bond_listing.add_note(notes, 'atom not found, left out', '%s: %s' % (record.text.strip(), word))
                    continue
                if len(refs) > 1:
                    bond_listing.add_note(notes, 'a name matches several atoms (the first is used, not verified)',
                                          record.text.strip())
                found.append(refs[0])
            if any(r.operation != IDENTITY for r in found):
                bond_listing.add_note(notes, 'atoms in symmetry equivalents: not verified', record.text.strip())
            count = len(found) if defining is None or defining > len(found) or defining <= 0 else defining
            if len(found) == 1:
                planes.append(Plane(found, 1))       # SHELXL writes NaN for the plane of one atom
                continue
            if count < 3:
                bond_listing.add_note(notes, 'fewer than three atoms define the plane, not written',
                                      record.text.strip())
                continue
            planes.append(Plane(found, count))
    return planes


def mpla_lines(measure, planes):
    """The least-squares planes of MPLA.  Each plane: p x + q y + r z = s in crystal coordinates (the unit normal
    n in Cartesian axes gives p, q, r = M^T n, s = n.c), the deviation of every atom with * for those that define
    the plane, the rms deviation of the fitted atoms, and the angle to the previous plane (the acute one).  The su
    are those of the propagation of the covariance of all the atoms of the plane, with the cell's; the su of the
    angle is approximate (`angle_esd`)."""
    M = np.array(measure.uc.orthogonalization_matrix()).reshape(3, 3)
    lines = [MPLA_HEADING, MPLA_NOTE, '']
    previous = None
    for number, plane in enumerate(planes):
        refs, k = plane.refs, plane.defining
        if len(refs) == 1:
            lines += (['', ''] if number else []) + [' - NaN x -  NaN y -  NaN z =  NaN ', '']
            if previous is not None:
                lines += [' Angle to previous plane =   NaN', '']
            lines += [' *     NaN  %s' % measure.operators.name(refs[0]), '', ' Rms deviation of fitted atoms =      NaN']
            previous = None
            continue
        x0 = np.array([c for r in refs for c in measure.cartesian(r)])
        points = x0.reshape(-1, 3)
        normal, distance = fit_plane(points[:k])
        pqr = M.T @ normal
        deviations = points @ normal - distance
        rms = math.sqrt(float(np.mean(deviations[:k] ** 2)))
        written = measure.su_allowed(refs, 'plane')
        sigma_plane = sigma_dev = s_normal = None
        if written:
            try:
                sigma_plane, sigma_dev, s_normal = _plane_su(measure, refs, k, x0, M)
            except Exception as error:      # noqa: BLE001
                measure.note('su not calculated', '%s (%s)' % (measure.label(refs), error))
                written = False
        equation = ''
        for i in range(3):
            negative = pqr[i] < 0
            equation += (' ' + ('- ' if negative else ' ') if i == 0 else (' - ' if negative else ' + ') + ' ')
            equation += '%.4f' % abs(pqr[i])
            if written:
                equation += ' (%6.4f)' % sigma_plane[i]
            equation += ' ' + 'xyz'[i]
        equation += ' =  %.4f' % distance
        if written:
            equation += ' (%6.4f)' % sigma_plane[3]
        equation += ' '
        lines += ['', '', equation, ''] if number else [equation, '']
        if previous is not None:
            theta = math.degrees(math.acos(min(1.0, abs(float(normal @ previous[0])))))
            if written and previous[1] is not None:
                esd = angle_esd(normal, s_normal, previous[0], previous[1])
                lines += [' Angle to previous plane (with approximate esd) = %6.3f ( %5.3f )' % (theta, esd), '']
            else:
                lines += [' Angle to previous plane = %5.2f' % theta, '']
        for i, ref in enumerate(refs):
            mark = '*' if i < k else ' '
            name = measure.operators.name(ref)
            if written:
                lines.append(' %s%8.4f (%6.4f)  %s' % (mark, deviations[i], sigma_dev[i], name))
            else:
                lines.append(' %s%8.4f  %s' % (mark, deviations[i], name))
        lines += ['', ' Rms deviation of fitted atoms = %8.4f' % rms]
        previous = (normal, s_normal)
    return lines


def _plane_su(measure, refs, k, x0, M):
    """(su of p, q, r, s; su of the deviations; the covariance of the unit normal's Cartesian components) of a
    plane from the covariance of the sites (position and cell).  With BLOC each is the largest that one of the kept
    cycles gives (the covariance of the normal: the one whose variances of the normal are largest)."""
    parts = [_plane_su_of(measure, part, refs, k, x0, M) for part in measure.source.variants()]
    if len(parts) == 1:
        return parts[0]
    s_normal = max((part[2] for part in parts), key=np.trace)
    return (np.max([part[0] for part in parts], axis=0), np.max([part[1] for part in parts], axis=0), s_normal)


def _plane_su_of(measure, part, refs, k, x0, M):
    """`_plane_su` from the covariance of `part`."""
    indices = [r.index for r in refs]
    sub = part.sites_covariance(indices).matrix_packed_u_as_symmetric().as_numpy_array()
    # a symmetry equivalent: its Cartesian covariance is its atom's turned by the operation (as for the torsion angles)
    T = image_rotation(refs, M)
    sub = T @ sub @ T.T

    def parameters(x):
        normal, distance = fit_plane(x.reshape(-1, 3)[:k])
        return np.concatenate([M.T @ normal, [distance]])

    def deviations(x):
        points = x.reshape(-1, 3)
        normal, distance = fit_plane(points[:k])
        return points @ normal - distance
    jp = _jacobian(parameters, x0)
    cov_p = jp @ sub @ jp.T
    jd = _jacobian(deviations, x0)
    cov_d = jd @ sub @ jd.T
    # the cell: the fractional coordinates (after the operations) stay, the Cartesian ones and M move with the cell
    frac = image_fractions(measure.sites, refs)
    cell0 = np.array(measure.uc.parameters())
    cell_su = np.array(measure.graph.ins.cell_su or (0,) * 6, dtype=float)
    if cell_su.any():
        from cctbx import uctbx

        def by_cell(cell):
            m = np.array(uctbx.unit_cell(tuple(float(c) for c in cell)).orthogonalization_matrix()).reshape(3, 3)
            normal, distance = fit_plane((frac @ m.T)[:k])
            return np.concatenate([m.T @ normal, [distance]])
        jc = _jacobian(by_cell, cell0, step=1e-6)
        cov_p = cov_p + jc @ np.diag(cell_su ** 2) @ jc.T
    normal = fit_plane(x0.reshape(-1, 3)[:k])[0]
    minv_t = np.linalg.inv(M.T)
    s_normal = minv_t @ cov_p[:3, :3] @ minv_t.T
    return (np.sqrt(np.clip(np.diag(cov_p), 0, None)), np.sqrt(np.clip(np.diag(cov_d), 0, None)), s_normal)


def angle_esd(normal, s_normal, previous_normal, previous_s):
    """The approximate esd of the angle between two planes: the variance of cos(angle) from the diagonal of the
    covariances of the unit normals' Cartesian components (the correlations are left out), divided by sin(angle)."""
    c = abs(float(normal @ previous_normal))
    sin = math.sqrt(max(1 - c * c, 1e-30))
    if sin < 1e-6:
        return 0.0
    variance = sum(previous_normal[i] ** 2 * s_normal[i, i] + normal[i] ** 2 * previous_s[i, i] for i in range(3))
    return math.degrees(math.sqrt(variance) / sin)


# ---------------------------------------------------------------------------------------------------------
# HTAB
# ---------------------------------------------------------------------------------------------------------

class HBond(SimpleNamespace):
    """A hydrogen bond D-H...A: the atoms (indices, the acceptor's operation), the distances and the angle."""


def htab_requests(ins):
    """(whether an HTAB without atom names asks for the search, the records with two atom names, the records that
    are not of either form).  `HTAB 2.0` and `HTAB` are the search (the reach is not read: the heading shows 2.000).
    The records stand in the order of the rows of SHELXL, in name.lst and name.cif: those with a class or `*` after the
    others."""
    search, reach, named, odd = False, HTAB_REACH, [], []
    for record in instructions(ins, 'HTAB'):
        words, numbers = _names(record.words), _numbers(record.words)
        if not words and len(numbers) <= 1:
            search = True
            if numbers and abs(float(numbers[0]) - HTAB_REACH) > 1e-9:
                odd.append(record.text.strip())
        elif len(words) == 2 and not numbers:
            named.append(record)
        else:
            odd.append(record.text.strip())
    named.sort(key=lambda r: bool(r.suffix) and not r.suffix.isdigit())
    return search, named, odd


def hydrogen_donors(graph, notes=None):
    """{index of H: index of the heavy atom it is bonded to}: the nearest heavy atom of the asymmetric unit
    within the sum of the radii and 0.5 A, as the BOND $H table finds the parent.  A hydrogen atom without a parent
    in the asymmetric unit is left out of the search (not in symmetry equivalents); it is named in `notes`."""
    ins = graph.ins
    uc = graph.structure.unit_cell()
    heavy = [a.index for a in ins.atoms if not insfile._is_hydrogen(a)]
    donors = {}
    sites = graph.sites
    for h in (a.index for a in ins.atoms if insfile._is_hydrogen(a)):
        best = None
        for j in heavy:
            distance = uc.distance(sites[h], sites[j])
            if distance < graph.radii[h] + graph.radii[j] + .5 and (best is None or distance < best[0]):
                best = (distance, j)
        if best is not None:
            donors[h] = best[1]
        elif notes is not None:
            bond_listing.add_note(notes, 'hydrogen atom without a parent in the asymmetric unit: left out of the '
                                  'search and of HTAB D A', _plain_name(ins, AtomRef(h), False))
    return donors


def contacts_of_hydrogens(graph, donors, reach):
    """{h: [(j, operation rt_mx, d(H..A))]}: the heavy atoms of the structure within `reach` of each donor H."""
    xs = graph.structure
    uc = xs.unit_cell()
    table = xs.pair_asu_table(distance_cutoff=reach).extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    out = {}
    for h in donors:
        row = []
        for j, ops in table[h].items():
            if insfile._is_hydrogen(graph.ins.atoms[j]):
                continue
            for op in operations(ops):
                row.append((j, op, uc.distance(graph.sites[h], op * graph.sites[j])))
        out[h] = row
    return out


def find_hydrogen_bonds(graph, donors=None, unverified=None):
    """The hydrogen bonds of the HTAB search: every H of a donor, every acceptor (N, O, F, S, Cl, Br) of the
    structure and its symmetry equivalents with H...A < r(A) + 2.0 A and the angle D-H...A above 110 degrees, the
    atoms of different parts left out; the rows in the order of the atom list (the donor, the hydrogen atom,
    the acceptor).  Returns (the bonds, the contacts within HTAB_BAND of the limit: named); the contacts to the acceptors of UNVERIFIED_ACCEPTORS go into the list `unverified` when it is given."""
    ins = graph.ins
    uc = graph.structure.unit_cell()
    donors = hydrogen_donors(graph) if donors is None else donors
    own = sfac.radii_by_type(ins)      # a long SFAC line gives the acceptor's radius
    reach = max([*HTAB_RADII.values(), *own.values()]) + HTAB_REACH + HTAB_BAND
    contacts = contacts_of_hydrogens(graph, donors, reach)
    bonds, near = [], []
    for h, row in contacts.items():
        d = donors[h]
        for j, op, d_ha in row:
            acceptor = ins.atoms[j]
            element = acceptor.element.upper()
            if element not in ACCEPTORS and not (unverified is not None and element in UNVERIFIED_ACCEPTORS):
                continue
            if j == d and op.is_unit_mx():
                continue
            limit = (sfac.radius(ins, acceptor.sfac - 1) or HTAB_RADII.get(element, graph.radii[j])) + HTAB_REACH
            if d_ha >= limit + HTAB_BAND:
                continue
            ref = AtomRef(j, op.as_xyz(), acceptor.part)
            if not parts_agree(ins, (AtomRef(d), AtomRef(h), ref)):
                continue
            points = [uc.orthogonalize(graph.sites[d]), uc.orthogonalize(graph.sites[h]),
                      uc.orthogonalize(op * graph.sites[j])]
            angle = angle_between(points[0], points[1], points[2])
            if angle <= HTAB_ANGLE:
                continue
            bond = HBond(donor=d, hydrogen=h, acceptor=ref, d_dh=uc.distance(graph.sites[d], graph.sites[h]),
                         d_ha=d_ha, angle=angle, d_da=uc.distance(graph.sites[d], op * graph.sites[j]))
            if element not in ACCEPTORS:
                if d_ha < limit:
                    unverified.append(bond)     # not listed: SHELXL's rule for this acceptor was not seen
                continue
            if abs(d_ha - limit) < HTAB_BAND:
                near.append(bond)
            if d_ha < limit:
                bonds.append(bond)
    bonds.sort(key=lambda b: (b.donor, b.hydrogen, b.acceptor.index, b.acceptor.operation))
    return bonds, near


def operation_text(operation):
    """' [ x-1, y, z ]' of the operation the way SHELXL writes it."""
    return '[ %s ]' % sgtbx.rt_mx(operation).as_xyz().replace(',', ', ')


def htab_table_lines(operators, bonds):
    """The table of the search: the heading, the note, a blank line, the columns and a row per hydrogen bond."""
    lines = [HTAB_HEADING, HTAB_NOTE, '', HTAB_COLUMNS]
    for bond in bonds:
        label = '%s-%s' % (operators.name(AtomRef(bond.donor)), operators.name(AtomRef(bond.hydrogen)))
        acceptor = operators.name(AtomRef(bond.acceptor.index))
        operation = '' if bond.acceptor.operation == IDENTITY else operation_text(bond.acceptor.operation)
        lines.append(' %-24s%5.3f%9.3f%9.2f%9.3f    %s %s' % (label, bond.d_dh, bond.d_ha, bond.angle, bond.d_da,
                                                              acceptor, operation))
    return lines


def cif_number(value, sigma, digits):
    """The number with its su in brackets in the units of the last digit as SHELXL's CIF style has it: one digit
    of su (2 to 9), or two (10 to 19) when the su begins with 1, at the decimals that make it so; without su,
    `digits` decimals."""
    if sigma is None:
        return '%.*f' % (digits, value)
    if sigma <= 0:
        return '%.*f(0)' % (digits, value)
    exponent = math.floor(math.log10(sigma))
    decimals = max(0, -exponent)
    if sigma * 10 ** decimals < 2 and round(sigma * 10 ** (decimals + 1)) < 20:
        decimals += 1       # the su begins with 1: two digits of it (10 to 19)
    if decimals > 0 and 9.5 <= sigma * 10 ** decimals < 10:
        decimals -= 1       # 9.9 units rounds to 10, which is 1 unit of the digit before
    return '%.*f(%d)' % (decimals, value, round(sigma * 10 ** decimals))


def specified_suitable(d_ha, angle):
    """(whether SHELXL writes a row for `HTAB D A` whose nearest H of D is `d_ha` from A with the angle D-H...A
    `angle`, whether the pair lies where its rule was not found: `SPECIFIED_ROW_MAX_HA` and the next)."""
    sure_row = d_ha <= SPECIFIED_ROW_MAX_HA and angle >= SPECIFIED_ROW_MIN_ANGLE
    sure_none = d_ha >= SPECIFIED_NONE_MIN_HA or angle <= SPECIFIED_NONE_MAX_ANGLE
    suitable = d_ha < SPECIFIED_LIMIT_HA and angle > SPECIFIED_LIMIT_ANGLE
    return suitable, not (sure_row or sure_none)


def rule_seen_for(donor, acceptor):
    """Whether the rule of `specified_suitable` was seen for these elements (a C donor, an N or O acceptor)."""
    return donor.upper() == RULE_DONOR and acceptor.upper() in RULE_ACCEPTORS


def _placed_hydrogen(measure, h):
    """Whether the H atom `h` is one that the refinement places or keeps, whose distances are written without su."""
    return h in measure.afix.riding or h in measure.afix.fixed or any(h in group.atoms for group in measure.afix.rigid_groups)


def _no_bond_line(measure, ins, d, a, distance, su):
    """The line of an HTAB without a row, with the names of D and A and a distance: 2 decimals with the su of the CIF
    form, 3 without a su (CGLS, L.S. 0)."""
    return ' ** No suitable H-bond found for %s...%s = %s A **' % (
        measure.operators.name(AtomRef(d.index)), _plain_name(ins, a, True),
        cif_number(distance, su, 2 if su is not None else 3))


def _several_residues(measure, graph, ins, found, donors):
    """(None, the line) for a class or `*` HTAB with both atoms in several residues (`found`: (D, A) in the order of the
    file).  SHELXL writes the names of the first residue; with two residues its distance is from the H atom of D to A of
    the second (from D where no residue has the H atom), with three or more the distances seen follow no rule, and the
    same as for two is written here (docs/findings/restraint-names.md)."""
    last_d, last_a = found[-1]
    uc = graph.structure.unit_cell()
    acceptor = sgtbx.rt_mx(last_a.operation) * graph.sites[last_a.index]
    start, placed = AtomRef(last_d.index), False
    for donor, _ in reversed(found):
        hydrogens = [h for h, parent in donors.items() if parent == donor.index]
        if hydrogens:
            h = min(hydrogens, key=lambda i: uc.distance(graph.sites[i], acceptor))
            start, placed = AtomRef(h), _placed_hydrogen(measure, h)
            break
    distance, su = measure.value((start, last_a), 'distance') if not placed else (
        uc.distance(graph.sites[start.index], acceptor), None)
    return None, _no_bond_line(measure, ins, *found[0], distance, su)


def specified_row(measure, graph, ins, record, names, notes, donors, collect=None):
    """(the row of `HTAB D A`, None), (None, the line `No suitable H-bond found`) or (None, None): the hydrogen atom of
    D nearest to A is the one of the bond.  A class or `*` gives the row of the one residue that has both atoms; where
    several have them SHELXL writes no row (`_several_residues`).  With `collect` (a list, for name.cif) the atoms and
    the (value, su) of the row are appended to it."""
    residues = names.residues(record)
    if not residues:
        bond_listing.add_note(notes, 'residue not found, no row written', record.text.strip())
        return None, None
    donor_words = _names(record.words)
    found = []              # (D, A) of each residue that has both
    for residue in residues:
        d_refs, a_refs = names.refs(record, donor_words[0], residue), names.refs(record, donor_words[1], residue)
        if d_refs and a_refs:
            found.append((d_refs[0], a_refs[0]))
    if not found:
        bond_listing.add_note(notes, 'atom not found, no row written', record.text.strip())
        return None, None
    found.sort(key=lambda pair: pair[0].index)          # the residues in the order of the file
    d, a = found[0]
    if d.operation != IDENTITY:
        bond_listing.add_note(notes, 'donor with a symmetry operation: not verified, no row written',
                              record.text.strip())
        return None, None
    if len(found) > 1:
        bond_listing.add_note(
            notes, 'several residues have both atoms: no row is written for any of them, as by SHELXL, and the '
            'distance on the line in its place is not that of the two atoms named there; write a line HTAB_n for each '
            'residue n', '%s (line %d)' % (record.text.strip(), record.first_line))
        return _several_residues(measure, graph, ins, found, donors)
    hydrogens = [h for h, parent in donors.items() if parent == d.index]
    uc = graph.structure.unit_cell()
    acceptor = sgtbx.rt_mx(a.operation) * graph.sites[a.index]
    d_da, s_da = measure.value((d, a), 'distance')

    def none():
        return None, _no_bond_line(measure, ins, d, a, d_da, s_da)
    if not hydrogens:
        return none()
    h = min(hydrogens, key=lambda i: uc.distance(graph.sites[i], acceptor))
    h_ref = AtomRef(h)
    suitable, between = specified_suitable(
        uc.distance(graph.sites[h], acceptor),
        angle_between(uc.orthogonalize(graph.sites[d.index]), uc.orthogonalize(graph.sites[h]),
                      uc.orthogonalize(acceptor)))
    if between:
        bond_listing.add_note(
            notes, 'the rule by which SHELXL writes a row or no row was not found between H...A 3.42 and 3.73 A and '
            'between the angles 69 and 95 degrees (rows were seen up to 3.42 A from 95 degrees, none from 3.73 A '
            'and up to 69 degrees); written by the limits 3.5 A and 90 degrees',
            '%s...%s: %s' % (measure.operators.name(AtomRef(d.index)), _plain_name(ins, a, True),
                             'row' if suitable else 'no row'))
    if not rule_seen_for(ins.atoms[d.index].element, ins.atoms[a.index].element):
        bond_listing.add_note(
            notes, 'the rule by which SHELXL writes a row or no row was seen for a C donor and an N or O acceptor only '
            '(45 pairs); written by it here for this donor and acceptor',
            '%s...%s: %s' % (measure.operators.name(AtomRef(d.index)), _plain_name(ins, a, True),
                             'row' if suitable else 'no row'))
    if not suitable:
        return none()
    riding = _placed_hydrogen(measure, h)
    d_dh, s_dh = measure.value((d, h_ref), 'distance') if not riding else (
        uc.distance(graph.sites[d.index], graph.sites[h]), None)
    d_ha, s_ha = measure.value((h_ref, a), 'distance') if not riding else (
        uc.distance(graph.sites[h], acceptor), None)
    angle, s_angle = measure.value((d, h_ref, a), 'angle') if not riding else (
        angle_between(uc.orthogonalize(graph.sites[d.index]), uc.orthogonalize(graph.sites[h]),
                      uc.orthogonalize(acceptor)), None)
    label = '%s-%s...%s' % (measure.operators.name(AtomRef(d.index)), measure.operators.name(h_ref),
                            _plain_name(ins, a, True))
    cells = (cif_number(d_dh, s_dh, 2), cif_number(d_ha, s_ha, 2), cif_number(d_da, s_da, 3),
             cif_number(angle, s_angle, 1))
    if collect is not None:
        collect.append({'donor': d, 'hydrogen': h_ref, 'acceptor': a, 'dh': (d_dh, s_dh), 'ha': (d_ha, s_ha),
                        'da': (d_da, s_da), 'angle': (angle, s_angle)})
    return '  ' + ''.join('%-13s' % c for c in cells) + label, None


def _plain_name(ins, ref, with_symmetry):
    atom = ins.atoms[ref.index]
    return listing.display_name(atom.name, atom.element, atom.residue_number, atom.part,
                                ref.symmetry if with_symmetry else None)


def res_htab_lines(graph, bonds, names):
    """The lines of the .res that follow the WGHT (SHELXL appends the pairs of the search for later runs): an
    empty line, the REM line and `HTAB D A` per row, with `EQIV $n x, y, z` before the first row that needs an
    operation the .ins does not define (numbered with the lowest number the .ins does not use)."""
    ins = graph.ins
    numbers = {op: n for n, op in names.operations}
    used = set(numbers.values())
    sites = graph.structure.site_symmetry_table()
    lines = ['', RES_HTAB_REM]
    for bond in bonds:
        a = bond.acceptor
        label = _plain_name_no_part(ins, a.index)
        if a.operation != IDENTITY:
            operation = sgtbx.rt_mx(a.operation).as_xyz()
            # an acceptor on a special position has more than one operation for its site: one that the .ins defines
            # is the one SHELXL writes (docs/findings/listing-geometry.md, 2.5)
            for m in sites.get(a.index).matrices():
                equivalent = sgtbx.rt_mx(a.operation).multiply(m).as_xyz()
                if equivalent in numbers:
                    operation = equivalent
                    break
            if operation not in numbers:
                # the lowest number the .ins does not use, as the legend of the listing numbers a new operation:
                # SHELXL filled the gap of an .ins with EQIV $1 and $3 ($2, then $4; step L-6r)
                n = 1
                while n in used:
                    n += 1
                numbers[operation] = n
                used.add(n)
                lines.append('EQIV $%d %s' % (n, operation.replace(',', ', ')))
            label += '_$%d' % numbers[operation]
        lines.append('HTAB %s %s' % (_plain_name_no_part(ins, bond.donor), label))
    return lines


def _plain_name_no_part(ins, index):
    """The name of an atom as the HTAB lines of the .res write it: with its residue, without its part."""
    atom = ins.atoms[index]
    return listing.display_name(atom.name, atom.element, atom.residue_number)


def htab_notes(operators, near, unverified, graph, bonds=None):
    """{reason: [rows]} to name after the table of the search: the contacts within HTAB_BAND of the limit of the
    reach (a contact on the other side of it may differ in single precision), the contacts to
    acceptors whose rule was not seen, and the donors that are not C, N, O."""
    def label(bond):
        return '%s-%s...%s' % (operators.name(AtomRef(bond.donor)), operators.name(AtomRef(bond.hydrogen)),
                               operators.name(bond.acceptor))
    notes = {}
    special = [b for b in bonds_with_special_acceptor(graph, bonds)] if bonds is not None else []
    if special:
        bond_listing.add_note(notes, 'operation of an acceptor on a special position not verified (SHELXL may write '
                              'another of its operations)', ', '.join(label(b) for b in special[:3])
                              + ('; and %d more' % (len(special) - 3) if len(special) > 3 else ''))
    if near:
        bond_listing.add_note(notes, 'a contact within %.2f A of the limit of H...A (it may be listed or left '
                              'out by SHELXL)' % HTAB_BAND, ', '.join(label(b) for b in near[:3])
                              + ('; and %d more' % (len(near) - 3) if len(near) > 3 else ''))
    if unverified:
        bond_listing.add_note(notes, 'a contact to an acceptor of an element not seen in SHELXL\'s tables '
                              'is left out', ', '.join(label(b) for b in unverified[:3])
                              + ('; and %d more' % (len(unverified) - 3) if len(unverified) > 3 else ''))
    return notes


def htab_operations(ins):
    """The operations (as `x,y,z` text) of the EQIV equivalents that `HTAB D A_$n` names: SHELXL lists them in the
    legend of the equivalent atoms with those of the restraints (the EQIV that no HTAB or restraint names are not)."""
    names = Names(ins)
    operations = dict(names.operations)
    found = set()
    for record in instructions(ins, 'HTAB'):
        for word in _names(record.words):
            match = re.search(r'_\$(\d+)', word)
            if match and int(match.group(1)) in operations:
                found.add(operations[int(match.group(1))])
    return found


def bonds_with_special_acceptor(graph, bonds):
    """The bonds whose acceptor atom is on a special position: its site has more than one operation, and SHELXL's
    choice of the one it writes was not found (the same names, 110 of 161 listings agreed in the operation)."""
    table = graph.structure.site_symmetry_table()
    return [b for b in bonds if not table.get(b.acceptor.index).is_point_group_1()]
