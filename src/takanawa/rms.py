"""The rms deviations that shelxl prints after the final statistics (docs/findings/listing-basics.md,
section 3): the bond length deviation of the DFIX rows, and the bond angle deviation implied by
the DANG rows.

- DFIX: the root mean square of value - target over the DFIX rows of the final evaluation (the
  rows that are applied: a DFIX between atoms of two parts is not, shelxl and takanawa both give
  0 restraints for it), without the rows with a hydrogen end: shelxl leaves those out of its value
  beside a heavy row, and writes no line for hydrogen rows alone.  Checked with shelxl for one row
  (0.3936 A), two rows (0.2789 A), two pairs in one instruction (0.4092 A), with refinement (0.3924 A,
  0.0045 A, 2.1589 A), for a DFIX inside one part (PART 1 and PART -1, 0.0500 A), for a heavy DFIX
  beside two hydrogen DFIX rows (shelxl 0.1000 A, the heavy row alone), and for the two hydrogen DFIX
  rows of a water alone (no line).  Not explained: CCDC 2333601 gives a different value from these rows;
  its differing rows are its PART -1 rows.  Named: every row with a PART atom, and
  every row with a hydrogen end (the hydrogen rows are checked for one geometry only, so they are
  named; a row with both is named for its hydrogen end alone, as it is not in the value).
- DANG: a row is a 1,3 pair when its two ends are both bonded to one central atom, in the bond
  graph of connectivity (heavy atoms only, as in the connectivity table of shelxl; its edges carry
  the symmetry operations).  The ends are put in the frame of the first end (which then sits at its
  own site), and the central atom is found there as a neighbour of both.  A row that is not a 1,3
  pair is left out, as shelxl leaves it out (checked: a 1,2 row beside a 1,3 row gives the 1,3 value
  8.40 deg.).  A row with a hydrogen end is left out too, and named: with a heavy 1,3 row beside it
  shelxl gives the heavy value (2.89 deg.), and it writes no line for the hydrogen row alone.  For a
  1,3 pair, the deviation is the angle at the central atom from d(k,a), d(k,b) and the row's
  distance, at the value minus the angle at the target, in degrees.  The line is the root mean square
  of these; when no row gives a deviation, the line is 0 (D-89), with the rows named.  Checked with
  shelxl for one restraint (8.40 deg.), two restraints (7.09 deg.), two pairs in one instruction
  (9.28 deg.), with refinement and a DFIX (8.33 deg.), an end that is a symmetry image (EQIV, 2.89
  deg.), and a central atom split between PART 1 and PART 2 in both orders of the file (2.89 deg.
  in both: shelxl takes C2 each time, so the first in the file is not its rule; takanawa takes
  the first in the file and names it).  Named, with the reason (the constants below): a row with
  PART atoms (CCDC 2333601 gives a different value from these rows), a symmetry operation on an
  end or on the central atom (a centre image: 2.18 deg. where shelxl gives 2.89 deg., its first
  atom in the file being an image), more than one central atom, central atoms at one site (EXYZ:
  counted as one), a cosine out of [-1, 1] (rounded), ends bonded to each other (3-membered ring or
  eta2: the angle at their common neighbour is taken), and rows that cannot be evaluated (the ends
  or the central atom at one point: left out of the value).  The name of the central atom is given
  with the row.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from cctbx import sgtbx

from .shelx import connectivity, insfile
from .shelx.restraints import IDENTITY

# the reasons of the warnings (one warning line per reason and rms in job.py)
PART_ATOM = "a PART atom in the row: the value is taken, and SHELXL may write another"
SYMMETRY = "a symmetry operation on an end or on the central atom: the value is taken with it"
SEVERAL_CENTRES = "more than one central atom: the first in the file is taken"
ONE_SITE = "central atoms at one site (EXYZ): counted as one"
ROUNDED = "cosine out of [-1, 1]: rounded to the nearest end, and the value is taken"
BONDED_ENDS = "the ends are bonded to each other (3-membered ring or eta2): the angle at their common neighbour is taken"
NOT_EVALUATED = "not evaluated: left out of the value (the ends or the central atom are at one point)"
HYDROGEN_DANG = "a hydrogen end: left out of the value (hydrogen is not in the connectivity, as in SHELXL)"
HYDROGEN_DFIX = "a hydrogen end: left out of the value (as in SHELXL beside a heavy row)"

# two points closer than this (A) are one point (EXYZ sites are equal; distinct atoms are not this close)
SAME_POINT = 1e-3


@dataclass(frozen=True)
class Named:
    """A row that may count differently from shelxl's value, with the reason (the wording of the
    warning) and the central atom it is evaluated with (None when there is none).  The row is the
    DisplayRow."""
    reason: str
    row: object
    centre: object = None


@dataclass(frozen=True)
class Rms:
    """One rms line.  `value` is None when no row of the form shelxl counts is left (then no line
    is written); `named` are the Named rows of the warnings."""
    value: float | None
    named: tuple = ()


def _rms(values):
    return math.sqrt(sum(v * v for v in values) / len(values))


def _hydrogen_end(ins, row):
    """Whether an end of the row is a hydrogen (or a deuterium): the connectivity has no such atom."""
    return any(insfile._is_hydrogen(ins.atoms[ref.index]) for ref in row.atoms)


def dfix_rms(rows, ins):
    """Rms(the rms of value - target over the DFIX rows with no hydrogen end, or None when there is no
    such row (shelxl writes no line for hydrogen rows alone); the DFIX rows with a PART atom, and those
    with a hydrogen end, named).  A row with a hydrogen end is left out of the value, so it is named for
    that reason only: the PART reason says the value is taken."""
    rows = [r for r in rows if r.kind == "DFIX"]
    heavy = [r for r in rows if not _hydrogen_end(ins, r)]
    if not heavy:
        return Rms(None)
    named = []
    for r in rows:
        if _hydrogen_end(ins, r):
            named.append(Named(HYDROGEN_DFIX, r))
        elif any(ref.part for ref in r.atoms):
            named.append(Named(PART_ATOM, r))
    return Rms(_rms([r.value - r.target for r in heavy]), tuple(named))


def _implied_angle(d12, d23, d13):
    """(the angle at the central atom in degrees, whether its cosine was out of [-1, 1] and so rounded)."""
    cosine = (d12 * d12 + d23 * d23 - d13 * d13) / (2.0 * d12 * d23)
    rounded = abs(cosine) > 1.0
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine)))), rounded


def _evaluate(graph, row):
    """None when the DANG row is not a 1,3 pair (no central atom bonded to both ends); otherwise
    (the deviation in degrees, or None when the row cannot be evaluated; the reasons it is named; the
    central atom it is evaluated with, or None)."""
    a, b = row.atoms
    cell, sites = graph.structure.unit_cell(), graph.sites
    frame = connectivity.relative_operation(a, b)       # the second end, in the frame of the first
    a_point = sites[a.index]
    b_point = frame * sites[b.index]
    b_points = [frame.multiply(sgtbx.rt_mx(r.operation)) * sites[r.index] for r in graph.neighbours(b.index)]
    a_bonded = [(r, sgtbx.rt_mx(r.operation) * sites[r.index]) for r in graph.neighbours(a.index)]
    found = [(r, p) for r, p in a_bonded if any(cell.distance(p, q) < SAME_POINT for q in b_points)]
    if not found:
        return None
    reasons = []
    if any(ref.part for ref in row.atoms):
        reasons.append(PART_ATOM)
    if any(ref.operation != IDENTITY for ref in row.atoms):
        reasons.append(SYMMETRY)
    if cell.distance(a_point, b_point) < SAME_POINT:
        return None, tuple(reasons + [NOT_EVALUATED]), None
    if any(cell.distance(b_point, p) < SAME_POINT for _, p in a_bonded):
        reasons.append(BONDED_ENDS)
    usable = [(r, p) for r, p in found
              if cell.distance(a_point, p) >= SAME_POINT and cell.distance(b_point, p) >= SAME_POINT]
    if not usable:
        return None, tuple(reasons + [NOT_EVALUATED]), None
    points = []                                          # the distinct sites of the central atoms
    for _, p in usable:
        if not any(cell.distance(p, q) < SAME_POINT for q in points):
            points.append(p)
    if len(points) > 1:
        reasons.append(SEVERAL_CENTRES)
    for p in points:
        if len({r.index for r, q in usable if cell.distance(p, q) < SAME_POINT}) > 1:
            reasons.append(ONE_SITE)
            break
    # the identity image of an atom comes before its other images (the same site for one atom)
    centre, p = min(usable, key=lambda item: (item[0].index, item[0].operation != IDENTITY, item[0].operation))
    if centre.part:
        reasons.append(PART_ATOM)
    d12, d23 = cell.distance(a_point, p), cell.distance(b_point, p)
    observed, rounded_observed = _implied_angle(d12, d23, row.value)
    target, rounded_target = _implied_angle(d12, d23, row.target)
    if rounded_observed or rounded_target:
        reasons.append(ROUNDED)
    if centre.operation != IDENTITY:
        reasons.append(SYMMETRY)
    return observed - target, tuple(dict.fromkeys(reasons)), centre


def dang_rms(rows, ins, structure):
    """Rms(the rms of the angle deviations of the DANG rows that are 1,3 pairs, in degrees, or None
    when there is no 1,3 pair; the named rows, with their reasons and central atoms)."""
    rows = [r for r in rows if r.kind == "DANG"]
    if not rows:
        return Rms(None)
    graph = connectivity.build(ins, structure)
    deviations, named, hydrogen, pairs = [], [], [], 0
    for row in rows:
        if _hydrogen_end(ins, row):         # hydrogen is not in the connectivity: no 1,3 pair here
            hydrogen.append(Named(HYDROGEN_DANG, row))
            continue
        found = _evaluate(graph, row)
        if found is None:                   # not a 1,3 pair: shelxl leaves it out too
            continue
        pairs += 1
        deviation, reasons, centre = found
        if deviation is not None:
            deviations.append(deviation)
        named += [Named(reason, row, centre) for reason in reasons]
    if not pairs:                           # no line, so no warning (shelxl writes none either)
        return Rms(None)
    return Rms(_rms(deviations) if deviations else 0.0, tuple(named + hydrogen))
