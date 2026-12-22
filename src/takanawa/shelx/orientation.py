"""Which substituent Z of the atom X (the neighbour of the parent P of a riding group) orients the group: the staggered CH3 (AFIX m = 3),
the OH that takanawa places (m = 8) and the plane of =CH2 (m = 9).  One function for every place that needs it: the constraint that
smtbx evaluates (`constraints.py`), the checks that SHELXL stops on (`hydrogens.check_riding_groups`), the first position of an OH
and the order of the atoms of a group (`hydrogens`, `torsion`), and the Conformation column of the listing (`hydrogen_listing`).
The rule was read from the output of SHELXL 2025/1 on made-up atoms (docs/findings/cif-inputs.md, 2.1.4):

- The substituents of X are taken nearest first (a distance within TIE of another is a tie, the order they come in decides).  P itself is
  not one of them, but an equivalent of P that X has by symmetry is.
- For a CH3 and an OH, the reference is the nearest, whatever its element, unless it lies in line with P and X (the cosine of the angle
  X-P-Z above LINE_BEYOND): then the reference is the first carbon of the two nearest, if there is one (the nearest otherwise).  SHELXL stops
  with `BAD CONNECTIVITY OR GEOMETRY FOR AFIX` when the first carbon of the two nearest (the nearest where none of them is a carbon) lies
  in line with P and X (the cosine above LINE_STAGGERED).  A nearest that is not a carbon and lies in line by LINE_STAGGERED but not by
  LINE_BEYOND is the reference when the second is a carbon that does not.
- For =CH2 the plane is that of P, X and the nearest Z that is not in line with P and X (the cosine of the angle X-P-Z not above
  LINE_PLANAR); SHELXL stops with `BAD AFIX` when none is.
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

# the AFIX m of the groups that SHELXL cannot place with a substituent in line with P and X
STAGGERED = (3, 8)
PLANAR = 9


@dataclass
class Orientation:
    """`order`: the indices of the candidates, the reference first and then the others nearest first (empty for a group that SHELXL
    stops on where no candidate can be the reference: m = 9 with every one in line).  `stop`: SHELXL stops on this group.  `listed`: the
    candidates in the order that the text of SHELXL's message names them (m = 3, 8: the one that decided, then the others; m = 9 none)."""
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


def orient(m, parent, x, candidates):
    """The `Orientation` of the group with the AFIX m on the atom at `parent`, bonded to X at `x`.  `candidates`: (distance from X,
    position, is it a carbon atom) of the substituents of X, in any order (the positions in the same coordinates as `parent` and `x`)."""
    nearest = nearest_first([c[0] for c in candidates])
    if not nearest:
        return Orientation([], False, [])
    cosine = {i: _cosine(parent, x, candidates[i][1]) for i in nearest}
    if m == PLANAR:
        out_of_line = [i for i in nearest if cosine[i] <= LINE_PLANAR]
        if not out_of_line:
            return Orientation([], True, [])
        reference = out_of_line[0]
        return Orientation([reference] + [i for i in nearest if i != reference], False, [])
    first = nearest[0]
    decides = next((i for i in nearest[:2] if candidates[i][2]), first)
    stop = m in STAGGERED and cosine[decides] > LINE_STAGGERED
    reference = decides if cosine[first] > LINE_BEYOND else first
    listed = [decides] + [i for i in nearest if i != decides]
    return Orientation([reference] + [i for i in nearest if i != reference], stop, listed)
