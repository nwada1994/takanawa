"""The torsion angle of a riding group (AFIX n = 7, 8) whose parent has a bond, to an atom of another PART, that is nearer than the bond
the group counts (docs/findings/cif-inputs.md, 2.1.5).

The group is placed about the bond P-X that it counts.  SHELXL takes the derivative of the torsion angle from a turn about the bond from
P to the nearest of the atoms bonded to P, whatever its PART (X'): each hydrogen atom moves along the tangent of its circle about P-X'
by the length r * shift, r being the radius of the group about P-X.  The shift so found is then applied as that length along the circle
of the first hydrogen atom of the group about P-X', and the torsion angle about P-X is the one that atom then has.  takanawa does the same
(where X' is X, nothing is changed, and this module does not touch the group): the Jacobian row of the torsion angle is made for the turn
about P-X', and its shift is turned into the change of smtbx's angle about P-X before it is applied.

Where bonds of P to different places are as near as the nearest one (`as_near`), SHELXL's choice turns on the rounding of its own
distances.  takanawa takes X if it is one of them, else the one of the lowest atom and operation (not the nearest of its own distances,
which turn on rounding too), and says so in a warning (`hydrogens.check_riding_groups`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import smtbx.refinement.constraints as smtbx_constraints
from scitbx.matrix import col

ROTATING_M = (3, 8, 13, 14)     # the AFIX m whose groups of n = 7, 8 have a torsion angle
ON_AXIS = 1e-6                  # A: a hydrogen atom this near the axis P-X' has no tangent
AS_NEAR = 1e-6                  # bonds of P within this times the longest cell edge of the nearest are as near as it (`as_near`)
SAME_SITE = 1e-3                # A: two bonds to one place (EXYZ) are one axis


@dataclass(frozen=True)
class TurningGroup:
    """A riding group with a torsion angle whose parent P has a nearer bond (at the start) than the one, to X, that the group counts:
    `atoms` its hydrogen atoms in the order of the input, `pivot` P, `counted` X and `nearest` X' (each an atom and an operation)."""
    atoms: tuple
    pivot: int
    counted: tuple
    nearest: tuple


def as_near(unit_cell):
    """The difference (A) of two bonds of a parent within which SHELXL's choice between them turns on the rounding of its distances,
    which grows with the cell (its coordinates have the precision of a single): measured with cubic cells of 12 to 100 A, SHELXL took
    the longer bond up to 4e-7 times the edge and never at 1e-6 times it or more (docs/findings/cif-inputs.md, 2.1.5)."""
    return AS_NEAR * max(unit_cell.parameters()[:3])


def _order(bond):
    """The order in which takanawa takes one of bonds that are as near as each other: the atom, then the operation of its image (the
    atom itself first).  Neither depends on a distance, so a run from the .res takes the same."""
    _, _, atom, op = bond
    return atom, not op.is_unit_mx(), op.as_xyz()


def turning_groups(groups, heavy, found):
    """(the TurningGroup of each of the riding groups `groups` that has a torsion angle and takes its derivative from a turn about another
    bond than the one it counts, the groups whose axis takanawa cannot tell from SHELXL's).  `found`: {id(group): the bonds that it
    counts} (`HeavyAtoms.neighbours`).  SHELXL chooses the nearest bond with the atoms of the start and keeps it.  Where bonds to two
    or more places are as near as the nearest one (`as_near`), the axis is the counted bond if it is one of them, else the first of
    them by `_order`, and the second list has (group, the bonds, the bond taken)."""
    out, tied = [], []
    for g in groups:
        if g.n not in (7, 8) or g.m not in ROTATING_M or len(found[id(g)]) != 1 or not g.atoms:
            continue
        every = heavy.neighbours(g.pivot)
        counted = found[id(g)][0]
        window = as_near(heavy.unit_cell)
        near = sorted((t for t in every if t[0] - every[0][0] < window), key=_order)     # (not by distance: rounding orders equal ones)
        places = []
        for t in near:
            if all((t[1] - u[1]).length() > SAME_SITE for u in places):
                places.append(t)
        axis = counted if any((t[1] - counted[1]).length() <= SAME_SITE for t in near) else near[0]
        if len(places) > 1:
            tied.append((g, places, axis))
        if (axis[1] - counted[1]).length() > SAME_SITE:
            out.append(TurningGroup(tuple(g.atoms), g.pivot, (counted[2], counted[3]), (axis[2], axis[3])))
    return out, tied


def _rotated(v, axis, angle):
    """`v` turned by `angle` (radians) about the unit vector `axis`."""
    c, s = math.cos(angle), math.sin(angle)
    return v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1 - c))


class Reparametrisation(smtbx_constraints.reparametrisation):
    """smtbx's reparametrisation with SHELXL's torsion angle where the parent has a nearer bond than the one the group counts
    (`turning`: the TurningGroup of the model)."""

    def __init__(self, structure, constraints, connectivity_table, turning=(), **kwds):
        self.turning = tuple(turning)
        self._turned = {}           # row of the torsion angle -> what turns its shift into that of smtbx's angle
        self.azimuths = {}          # filled by the classes of `constraints.riding_hydrogen_type` while smtbx adds the constraints
        super().__init__(structure, constraints, connectivity_table, **kwds)
        # {frozenset of the hydrogen atoms: the row of the torsion angle} of the rotating groups.  A parameter keeps the
        # reparametrisation alive (in a cycle that gc does not see), so only its row is kept.
        self._torsion_rows = {sites: parameter.index for sites, parameter in self.azimuths.items() if parameter.index >= 0}
        del self.azimuths

    def jacobian_transpose_matching_grad_fc(self):
        jacobian = super().jacobian_transpose_matching_grad_fc()
        self._turned = {}
        if not self.turning:
            return jacobian
        rows = self._torsion_rows
        scatterers = self.structure.scatterers()
        unit_cell = self.structure.unit_cell()
        columns = self.structure.parameter_map()

        def position(j, op=None):
            site = scatterers[j].site
            return col(unit_cell.orthogonalize(site if op is None else op * site))

        for group in self.turning:
            row = rows.get(frozenset(group.atoms))
            if row is None:
                continue
            parent = position(group.pivot)
            axis = (parent - position(*group.counted)).normalize()
            foreign = (parent - position(*group.nearest)).normalize()
            first = position(group.atoms[0]) - parent
            tangent = axis.cross(first)
            radius = tangent.length()
            start = columns[group.atoms[0]].site
            true = col(unit_cell.orthogonalize(tuple(jacobian[row, start + k] for k in range(3))))
            if radius < ON_AXIS or true.length() == 0:
                continue
            sense = 1.0 if true.dot(tangent) > 0 else -1.0
            for i in group.atoms:
                tangent = foreign.cross(position(i) - parent)
                length = tangent.length()
                move = tangent * (sense * radius / length) if length > ON_AXIS else col((0.0, 0.0, 0.0))
                move = unit_cell.fractionalize(tuple(move))
                for k in range(3):
                    jacobian[row, columns[i].site + k] = move[k]
            self._turned[row] = (sense, axis, foreign, first, radius)
        # an assignment over an entry that is there adds a second record to the column, and the products of scitbx take both
        # (the C++ kernel's reading compacts the columns, `jacobian * v` does not)
        jacobian.compact()
        return jacobian

    def apply_shifts(self, shifts):
        if self._turned:
            shifts = shifts.deep_copy()
            for row, (sense, axis, foreign, first, radius) in self._turned.items():
                shifts[row] = _angle_about_the_counted_bond(shifts[row], sense, axis, foreign, first, radius)
        super().apply_shifts(shifts)


def _angle_about_the_counted_bond(shift, sense, axis, foreign, first, radius):
    """The change of the torsion angle about P-X (`axis`, unit, from X to P) that SHELXL makes of `shift`: the first hydrogen atom
    (`first`, from P) is turned about P-X' (`foreign`) so far that it moves the length radius * shift, and its angle about P-X is read."""
    distance = foreign.cross(first).length()
    if distance <= ON_AXIS:
        return 0.0
    moved = _rotated(first, foreign, sense * radius * shift / distance)
    before = first - axis * axis.dot(first)
    after = moved - axis * axis.dot(moved)
    return sense * math.atan2(axis.dot(before.cross(after)), before.dot(after))
