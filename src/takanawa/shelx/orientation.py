"""Which substituent Z of the atom X (the neighbour of the parent P of a riding group) orients the group: the staggered CH3 (AFIX m = 3),
the OH that takanawa places (m = 8) and the plane of =CH2 (m = 9).  One function for every place that needs it: the constraint that
smtbx evaluates (`constraints.py`), the checks that SHELXL stops on (`hydrogens.check_riding_groups`), the first position of an OH
and the order of the atoms of a group (`hydrogens`, `torsion`), and the Conformation column of the listing (`hydrogen_listing`).
The rule was read from the output of SHELXL 2025/1 on made-up atoms (docs/findings/cif-inputs.md, 2.1.4).  SHELXL has two rules, by
the stage at which it places the group:

- PLANE (=CH2, and a CH3 whose hydrogen atoms have coordinates): the substituents of X are taken nearest first (a distance within TIE of
  another is a tie: the order they come in decides; an equivalent of P that X has by symmetry is a substituent, P itself is not), and the
  reference is the first that does not lie in line with P and X (the cosine of the angle X-P-Z at P not above LINE_PLANAR).  SHELXL stops
  with `BAD AFIX` when every substituent lies in line.
- PLACED (a CH3 or an OH of no coordinates, that is what HFIX makes, and the order of the atoms of a rotating group): the reference is the
  nearest, whatever its element, unless it lies in line (the cosine above LINE_BEYOND): then the first carbon of the two nearest, if there is
  one.  SHELXL stops with `BAD CONNECTIVITY OR GEOMETRY FOR AFIX` where the first carbon of the two nearest (the nearest where neither is a
  carbon) lies in line with P and X (the cosine above LINE_STAGGERED).  A nearest that is no carbon and has the cosine between LINE_STAGGERED
  and LINE_BEYOND is the reference and does not stop when the second is a carbon that does not lie in line.

The n of the AFIX does not change the stops: SHELXL places a CH3 or an OH of no coordinates as n = 3 first, so AFIX and HFIX 30, 31, 32,
33, 34, 37, 38 and 80 to 88 stop alike.  The place where the CH3 of n = 7 or 8 (AFIX and HFIX 37, 38) of no coordinates starts is not that of
n = 3 where the nearest substituent is no carbon and the second is: TURNING staggers it on the substituent that decides the stop (the first
carbon of the two nearest, the nearest where neither is a carbon; docs/findings/cif-inputs.md, 2.1.4).  The stops are read once, from the
input (`hydrogens.check_riding_groups`); the constraint built at every cycle takes the reference of the same rule and does not stop (the two
rules choose the same reference where PLACED does not stop).  Where PLANE has no reference during the cycles (every substituent has come in line:
`order` is empty), the constraint takes the nearest substituent (`constraints.py`); SHELXL stops there (docs/findings/cif-inputs.md, 2.1.4).  A
CH3 of n = 7 or 8 that has coordinates (AFIX 37, 38) is a rotating group as AFIX 137 and 138 are: SHELXL does not stop on it, and takanawa
gives it their constraint (`build._riding_hydrogen`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

# the cosine of the angle X-P-Z (P is its vertex) that SHELXL calls in line (the limits were read between 0.9950 and 0.9951 and between
# 0.99900 and 0.99905 in three sets of distances, docs/findings/cif-inputs.md, 2.1.4)
LINE_STAGGERED = 0.995
LINE_BEYOND = 0.999
LINE_PLANAR = 0.999
TIE = 1e-6          # A: distances of substituents that differ by less are equal (a rounding of the positions must not change the choice)

PLANE = "plane"
PLACED = "placed"
TURNING = "turning"


def rule_for(m, no_coordinates, n=3):
    """The rule (PLANE, PLACED or TURNING) of a group with the AFIX mn whose hydrogen atoms have no coordinates (`no_coordinates`) or have.  A
    CH3 of n = 7 or 8 that has coordinates is a rotating group, as AFIX 137 and 138 are (`PLACED`); one that has none is put staggered on the
    substituent that decides the stop and then turns (`TURNING`)."""
    if m == 3 and no_coordinates and n in (7, 8):
        return TURNING
    return PLACED if m in (8, 13, 14) or (m == 3 and (no_coordinates or n in (7, 8))) else PLANE


@dataclass
class Orientation:
    """`order`: the indices of the candidates, the reference first and then the others nearest first (empty where no candidate can be the
    reference: PLANE with every one in line).  `stop`: SHELXL stops on this group.  `listed`: the
    candidates in the order that the text of SHELXL's message names them (PLACED: the one that decided, then the others; PLANE: none)."""
    order: list
    stop: bool = False
    listed: list = None


def _cosine(parent, x, z):
    """The cosine of the angle X-P-Z at P (the three positions are sequences of three numbers)."""
    a = [x[i] - parent[i] for i in range(3)]
    b = [z[i] - parent[i] for i in range(3)]
    la, lb = math.sqrt(sum(v * v for v in a)), math.sqrt(sum(v * v for v in b))
    if la == 0.0 or lb == 0.0:
        return 1.0
    return sum(a[i] * b[i] for i in range(3)) / (la * lb)


def nearest_first(distances):
    """The indices in the order of the distances, those within TIE of each other in the order they were given."""
    return sorted(range(len(distances)), key=lambda i: round(distances[i] / TIE))


def orient(rule, parent, x, candidates):
    """The `Orientation` of the group of the rule (PLANE, PLACED or TURNING) on the atom at `parent`, bonded to X at `x`.
    `candidates`: (distance from X, position, is it a carbon atom) of the substituents of X, in any order (the positions in the same
    coordinates as `parent` and `x`).  TURNING is PLACED with the reference that decides the stop (`rule_for`)."""
    nearest = nearest_first([c[0] for c in candidates])
    if not nearest:
        return Orientation([], False, [])
    cosine = {i: _cosine(parent, x, candidates[i][1]) for i in nearest}
    if rule == PLANE:
        out_of_line = [i for i in nearest if cosine[i] <= LINE_PLANAR]
        if not out_of_line:
            return Orientation([], True, [])
        reference = out_of_line[0]
        return Orientation([reference] + [i for i in nearest if i != reference], False, [])
    first = nearest[0]
    decides = next((i for i in nearest[:2] if candidates[i][2]), first)
    stop = cosine[decides] > LINE_STAGGERED
    reference = decides if cosine[first] > LINE_BEYOND or rule == TURNING else first
    listed = [decides] + [i for i in nearest if i != decides]
    return Orientation([reference] + [i for i in nearest if i != reference], stop, listed)
