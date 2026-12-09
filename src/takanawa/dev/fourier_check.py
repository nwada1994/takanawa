"""Compare the Highest peak and Deepest hole of takanawa with shelxl's (spec §2, §9.2).

The lines are picked out of the standard output by the same words, in shelxl's and in takanawa's.  Positions
are compared as points of the crystal, so that two symmetry equivalents (or
points a lattice translation apart) are the same peak: shelxl and takanawa may
report different copies when the grid differs (docs/findings/fourier.md).

Two comparisons, from one run of shelxl and one of takanawa:
- shelxl_own_rows: the map calculated here from shelxl's own .fcf (LIST 6) and
  the grid it prints, against shelxl's two lines.  Nothing of takanawa's
  refinement enters: it checks the grid, the weights, the phase shift (fourier.TWIST)
  and the finding of the peaks;
- compare: takanawa's two lines against shelxl's, which adds the differences of
  the two refinements.

Development tool (needs shelxl through dev.shelxl.run).  Run it on a CIF:
    env/bin/python -m takanawa.dev.fourier_check tests/data/cod/1573263.cif
"""

from __future__ import annotations

import argparse
import math
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from cctbx.array_family import flex

from .. import fourier, grids
from ..shelx import build, lexer
from . import cifref, fcf_check, listing_check, shelxl

PEAK = re.compile(r"(Highest peak|Deepest hole)\s+(\S+)\s+at\s+(\S+)\s+(\S+)\s+(\S+)"
                  r"\s+\[\s*(\S+) A from (\S+)\s*\]")

# spec §2: Q peak heights within 0.02 e/A^3 or within 2 % of shelxl's height, whichever
# is larger (D-47), positions within 0.02 A; the atom named in the brackets the same, its
# distance within 0.025 A (the 0.02 A of the position and 0.005 A for the printing of the
# distance, D28); peaks of the same printed height (within 0.01 e/A^3) may come in the
# other order (D-39)
HEIGHT_TOLERANCE = 0.02
RELATIVE_HEIGHT_TOLERANCE = 0.02
POSITION_TOLERANCE = 0.02
DISTANCE_TOLERANCE = 0.025
EQUAL_HEIGHT = 0.01


def height_tolerance(shelxl_height):
    """How far a height may be from `shelxl_height` (e/A^3, a hole is negative): 0.02, or
    2 % of the height if that is more (spec §2, D-47)."""
    return max(HEIGHT_TOLERANCE, RELATIVE_HEIGHT_TOLERANCE * abs(shelxl_height))


@dataclass
class Line:
    kind: str
    height: float
    frac: tuple
    distance: float
    atom: str


@dataclass
class Row:
    kind: str
    shelxl: Line | None
    takanawa: Line | None
    d_height: float | None = None
    d_position: float | None = None     # Angstrom, modulo symmetry
    same_frame: bool | None = None      # the same copy of the point
    same_atom: bool | None = None
    d_distance: float | None = None
    swapped: bool = False       # another peak of the same printed height, at takanawa's position (D-39)
    partner: tuple | None = None    # (height, fractional position) of that peak, for a swap

    def finite(self):
        """Whether the differences are numbers (a line that prints nan is not a match)."""
        return all(v is not None and math.isfinite(v)
                   for v in (self.d_height, self.d_position, self.d_distance))

    @property
    def ok(self):
        """Within the criteria of spec §2.  For a swap takanawa's line is another real
        peak of the same printed height (found by compare_lines), so the height and
        the position are those of the partner; the atom and the distance in the
        brackets are still checked, against the partner's nearest atom.  The height may
        differ by 0.02 or by 2 % of shelxl's, whichever is larger (D-47)."""
        if not self.finite() or abs(self.d_height) > height_tolerance(self.shelxl.height) + 1e-9:
            return False
        if not self.swapped and self.d_position > POSITION_TOLERANCE + 1e-9:
            return False
        return (bool(self.same_atom) and self.d_distance is not None
                and abs(self.d_distance) <= DISTANCE_TOLERANCE + 1e-9)


def parse(text):
    """{'Highest peak': Line, 'Deepest hole': Line} from shelxl's (or takanawa's) output."""
    out = {}
    for m in PEAK.finditer(text):
        out[m.group(1)] = Line(m.group(1), float(m.group(2)),
                               tuple(float(m.group(i)) for i in (3, 4, 5)),
                               float(m.group(6)), m.group(7))
    return out


@dataclass
class QLine:
    """A Q peak line of a .res (or a QPeak of takanawa put in the same form)."""
    name: str
    height: float
    frac: tuple
    occupancy: float        # the p of the sof 10 + p


def q_lines(res_text, *, allow_missing_end=False):
    """[QLine] of the Q peaks after END in a .res (shelxl's or takanawa's); the lines of
    a negative height are the holes of a list with both.

    Some completed zero-WGHT SHELXL controls omit END.  Their callers may opt in
    after independently checking successful map output; then a numeric map REM
    after HKLF, outside FRAG, marks the start of a contiguous Q tail.  Arbitrary
    input is not enough.
    """
    out = []
    after_end = False
    lines, _ = lexer.split_lines(res_text)
    missing_end = allow_missing_end and not any(
        re.match(r"END(?:\s|!|$)", line, re.IGNORECASE) for line in lines)
    if missing_end:
        start = _map_rem_after_hklf(res_text)
        if start is None:
            return out
        lines = lines[start:]
        after_end = True
    for line in lines:
        if missing_end and line.strip() and not re.match(r"Q\d+\s", line):
            break
        if re.match(r"END(?:\s|!|$)", line, re.IGNORECASE):
            after_end = True
            continue
        if not after_end:
            continue
        words = line.split()
        if len(words) >= 8 and re.fullmatch(r"Q\d+", words[0]):
            sof = float(words[5])
            out.append(QLine(words[0], float(words[7]), tuple(float(w) for w in words[2:5]),
                             sof - 10.0 if sof >= 10.0 else sof))
    return out


def _map_rem_after_hklf(res_text):
    """First line after a numeric map summary outside FRAG, or None.

    Use records so indented comments and continuation lines cannot supply an
    apparent HKLF or map summary.  A malformed/truncated prefix is not a tail.
    """
    try:
        records = lexer.lex(res_text)
    except lexer.LexError:
        return None
    fragment = False
    after_hklf = False
    for record in records:
        if record.kind == lexer.INSTRUCTION:
            if record.keyword == "FRAG":
                fragment = True
            elif record.keyword == "FEND":
                fragment = False
            elif record.keyword == "HKLF" and not fragment and record.words:
                after_hklf = True
        if fragment or not after_hklf or record.keyword != "REM":
            continue
        summary = REM_PEAK.fullmatch(record.text.rstrip())
        if summary is None:
            continue
        try:
            numbers = [float(word) for word in summary.groups()]
        except ValueError:
            continue
        if all(math.isfinite(number) for number in numbers):
            return record.first_line + len(record.lines) - 1
    return None


def q_peaks(res_text):
    """[(height, (x, y, z))] of the Q peaks after END in a shelxl .res."""
    return [(q.height, q.frac) for q in q_lines(res_text)]


REM_PEAK = re.compile(r"REM Highest difference peak\s*(\S+?),\s+deepest hole\s*(\S+?),\s+1-sigma level\s*(\S+)")


def rem_peak(res_text):
    """(highest, deepest, sigma) of the REM Highest difference peak line of a .res as
    floats (None for the stars of a grid with no interior node), or None if it has no
    such line."""
    m = REM_PEAK.search(res_text)
    if m is None:
        return None
    number = lambda text: None if "*" in text else float(text)
    return number(m.group(1)), number(m.group(2)), number(m.group(3))


def compare(shelxl_text, takanawa_text, xs, peaks=()):
    """One Row per kind of line; `xs` gives the cell, the space group and the atoms.
    `peaks` are the Q peaks of shelxl's .res (see compare_lines)."""
    return compare_lines(parse(shelxl_text), parse(takanawa_text), xs, peaks)


def _swap_partner(kind, s, t, xs, peaks, real_peak, shelxl_in_map):
    """(height, frac) of the peak that takanawa's line `t` is, when it is not the
    peak of shelxl's line `s` but another of the same printed height (D-39); None
    if it is not.

    takanawa's position must be a real peak: a Q peak of shelxl's own list (for the
    highest peak) or a local maximum of the map (`real_peak(kind, frac)`: the
    extremum of the reference map near the point, or None) within the position
    tolerance, and its height within EQUAL_HEIGHT of shelxl's printed height.  That
    shelxl's peak is one of the map as well is required when `shelxl_in_map`
    (the map is then ours, which has to hold shelxl's peak too)."""
    sg, uc = xs.space_group(), xs.unit_cell()

    def distance(p, q):
        return float(fourier.image_distances(p, [q], sg, uc)[0])

    def same_height(height):
        return abs(height - s.height) <= EQUAL_HEIGHT + 1e-9

    if shelxl_in_map:
        mine = real_peak(kind, s.frac) if real_peak is not None else None
        if mine is None or not same_height(mine.height) or distance(mine.frac, s.frac) > POSITION_TOLERANCE:
            return None
    candidates = []
    if kind == "Highest peak":
        candidates += [(height, frac) for height, frac in peaks if same_height(height)]
    if real_peak is not None:
        other = real_peak(kind, t.frac)
        if other is not None and same_height(other.height):
            candidates.append((other.height, other.frac))
    for height, frac in candidates:
        if distance(frac, t.frac) <= POSITION_TOLERANCE and distance(frac, s.frac) > POSITION_TOLERANCE:
            return height, tuple(frac)
    return None


def compare_lines(a, b, xs, peaks=(), real_peak=None, shelxl_in_map=False):
    """Rows for the lines of `a` (shelxl) and `b` (takanawa), spec §2.

    A line that misses by position is accepted as a swap of two peaks of the same
    printed height (D-39) only if takanawa's position is itself a real peak of that
    height (_swap_partner): one of the Q peaks of shelxl's .res (`peaks`, for the
    highest peak), or the extremum of the reference map near it (`real_peak`).  The
    atom named in the brackets and its distance are then checked against the nearest
    atom of the real peak, so that a swap does not excuse them.  `shelxl_in_map` also
    asks shelxl's own peak to be found in the map, for the comparison where the map
    is ours."""
    rows = []
    sg, uc = xs.space_group(), xs.unit_cell()
    for kind in ("Highest peak", "Deepest hole"):
        s, t = a.get(kind), b.get(kind)
        row = Row(kind, s, t)
        if s is not None and t is not None:
            row.d_height = t.height - s.height
            row.d_position = float(fourier.image_distances(t.frac, [s.frac], sg, uc)[0])
            row.same_frame = uc.distance(s.frac, t.frac) < 0.1
            row.same_atom = s.atom.upper() == t.atom.upper()
            row.d_distance = t.distance - s.distance
            if row.d_position > POSITION_TOLERANCE:
                partner = _swap_partner(kind, s, t, xs, peaks, real_peak, shelxl_in_map)
                if partner is not None:
                    row.swapped, row.partner = True, partner
                    row.d_height = t.height - partner[0]
                    near = fourier.nearest_atom(partner[1], xs)
                    row.same_atom = near is not None and near[1].upper() == t.atom.upper()
                    row.d_distance = t.distance - near[0] if near is not None else None
        rows.append(row)
    return rows


def format_rows(name, rows):
    lines = ["## %s" % name]
    for r in rows:
        if r.shelxl is None or r.takanawa is None:
            lines.append("- %s: shelxl %s, takanawa %s" % (r.kind, r.shelxl, r.takanawa))
            continue
        lines.append("- %s: %s | shelxl %.2f at %s [%.2f %s], takanawa %.2f at %s [%.2f %s] | "
                     "dh %+.2f, dpos %.3f A%s, dd %s%s" % (
                         r.kind, "ok  " if r.ok else "FAIL", r.shelxl.height, r.shelxl.frac,
                         r.shelxl.distance, r.shelxl.atom, r.takanawa.height, r.takanawa.frac,
                         r.takanawa.distance, r.takanawa.atom, r.d_height, r.d_position,
                         "" if r.same_frame else " (other copy)",
                         "?" if r.d_distance is None else "%+.2f" % r.d_distance,
                         " (another peak of the same height %.2f at %s; dd and atom are against it)"
                         % r.partner if r.swapped else ""))
    return "\n".join(lines)


def check_known(known, name, rows):
    """The rows of structure `name` outside the criteria of spec §2 that the table
    `known` does not account for, as tuples for the failure message.

    `known[(name, kind)] = (height, position, distance, atom, why)`: the row may miss by
    at most `height` e/A^3, `position` A and `distance` A, and takanawa must name `atom`
    in the brackets (None: the atom shelxl names).  The limits are meant to be close to
    the observed differences, so that a change that makes them larger is caught.  An
    entry whose row now agrees is a warning: take it out."""
    import warnings
    unexpected, used = [], set()
    for r in rows:
        if r.shelxl is None or r.takanawa is None:
            unexpected.append((r.kind, "a line is missing"))
        elif not r.ok:
            limit = known.get((name, r.kind))
            if limit is None:
                unexpected.append((r.kind, r.d_height, r.d_position, r.d_distance, r.takanawa.atom))
                continue
            used.add(r.kind)
            height, position, distance, atom, _ = limit
            atom_ok = r.same_atom if atom is None else r.takanawa.atom.upper() == atom.upper()
            if (not r.finite() or abs(r.d_height) > height + 1e-9 or r.d_position > position + 1e-9
                    or r.d_distance is None or abs(r.d_distance) > distance + 1e-9 or not atom_ok):
                unexpected.append((r.kind, "beyond the limit %s" % (limit[:4],), r.d_height,
                                   r.d_position, r.d_distance, r.takanawa.atom))
    for (known_name, kind), limit in known.items():
        if known_name == name and kind not in used:
            warnings.warn("%s %s no longer differs: %s; take it out of KNOWN" % (name, kind, limit[4]))
    return unexpected


# ---------------------------------------------------------------- the Q peak lists

# the 1-sigma level is not in spec §2 (the lines of §9.2 are the highest peak and the deepest hole,
# and the REM line is not picked out by them): it must agree within this fraction, or the 0.0005 that the
# three decimals of the line leave
SIGMA_TOLERANCE = 0.03
SIGMA_ABSOLUTE = 0.0006


@dataclass
class ListResult:
    """The comparison of two Q peak lists (compare_peak_lists)."""
    n_shelxl: int
    n_takanawa: int
    pairs: list                                         # [(shelxl index, takanawa index)]
    only_shelxl: list = field(default_factory=list)     # indices (in the list) of the unmatched
    only_takanawa: list = field(default_factory=list)
    misordered: list = field(default_factory=list)      # [(i1, i2)]: shelxl's peaks i1 < i2 that takanawa lists the other way round
    tied_at_cut: list = field(default_factory=list)     # [(side, index)] peaks with no partner that the other list has just below its end
    at_same_place: int = 0      # peaks of shelxl with one of takanawa's at the same position and occupancy, whatever the height
    max_d_height_same_place: float = 0.0    # the largest difference of heights among those
    max_rel_height_same_place: float = 0.0  # and relative to shelxl's height
    out_of_order: int = 0       # pairs whose ranks differ (a peak is missing before it, or the same printed height)
    copies: int = 0             # pairs not at the same copy of the point (information only)
    max_d_height: float = 0.0   # over the pairs
    max_d_position: float = 0.0
    shelxl: list = field(default_factory=list)
    takanawa: list = field(default_factory=list)
    shelxl_all: list = field(default_factory=list)      # the whole lists, before the cut at count: the
    takanawa_all: list = field(default_factory=list)    # indices of misordered refer to these

    @property
    def n_wrong(self):
        """The number of Q peaks that have no partner: the larger of the two sides' unmatched
        numbers (a missing peak that makes the list end with another is one miss)."""
        return max(len(self.only_shelxl), len(self.only_takanawa))

    @property
    def ok(self):
        return self.n_shelxl == self.n_takanawa and self.n_wrong == 0 and not self.misordered


def _matching(compatible, n_a, n_b):
    """A largest set of pairs (i, j), each i and j once, among `compatible(i, j)`:
    the augmenting paths of Kuhn's algorithm."""
    partner_of_b = [None] * n_b

    def augment(i, seen):
        for j in range(n_b):
            if compatible(i, j) and j not in seen:
                seen.add(j)
                if partner_of_b[j] is None or augment(partner_of_b[j], seen):
                    partner_of_b[j] = i
                    return True
        return False

    for i in range(n_a):
        augment(i, set())
    return sorted((i, j) for j, i in enumerate(partner_of_b) if i is not None)


def compare_peak_lists(a, b, xs, position_tolerance=None, count=None):
    """Compare the Q peak lists `a` (shelxl) and `b` (takanawa), lists of QLine, as spec
    §2 asks: the same number of peaks in the same order, each at the same position
    (0.02 A, as points of the crystal) with the same occupancy and a height that agrees
    (height_tolerance, D-47); peaks of the same printed height (within 0.01 e/A^3, D-39)
    may come in the other order.

    A peak of one list is paired with the peak of the other that agrees in position,
    occupancy and height (as many pairs as can be).  The peaks without a partner are
    missing from one list or the other.  Two paired peaks whose heights in shelxl's list
    differ by more than EQUAL_HEIGHT must come in the same order in both lists
    (`misordered` lists the pairs that do not).

    `count` is the number of peaks that the .res asks for (PLAN): the lists may be longer (a
    run with PLAN 40) and only their first `count` peaks are compared.  A peak that one list
    has and the other lacks is not a miss if the other list has it just after its end, within
    EQUAL_HEIGHT of its last peak: the peaks of that height are the same printed height, and
    which of them ends the list is a swap (D-39).  `tied_at_cut` lists them.  Such a pair is
    still a pair of the order check: the two peaks of it are at other ranks, so two of them
    that differ by more than EQUAL_HEIGHT are misordered (their indices are those of the whole
    lists, `shelxl_all` and `takanawa_all`).

    `position_tolerance` (default POSITION_TOLERANCE, spec §2) is for looking at the lists with
    a coarser eye: weak peaks of a map are flat, and a small change of the map moves them by
    more than 0.02 A."""
    if position_tolerance is None:
        position_tolerance = POSITION_TOLERANCE
    sg, uc = xs.space_group(), xs.unit_cell()
    whole_a, whole_b = a, b
    rest_a, rest_b = (a[count:], b[count:]) if count is not None else ([], [])
    if count is not None:
        a, b = a[:count], b[:count]
    close = {}

    def distance(p, q):
        key = (p.frac, q.frac)
        if key not in close:
            close[key] = float(fourier.image_distances(p.frac, [q.frac], sg, uc)[0])
        return close[key]

    def same_place(p, q):
        return abs(q.occupancy - p.occupancy) <= 1e-4 and distance(p, q) <= position_tolerance + 1e-9

    def agree(p, q):
        return abs(q.height - p.height) <= height_tolerance(p.height) + 1e-9 and same_place(p, q)

    pairs = _matching(lambda i, j: agree(a[i], b[j]), len(a), len(b))
    result = ListResult(len(a), len(b), pairs, shelxl=a, takanawa=b, shelxl_all=whole_a, takanawa_all=whole_b)
    place = _matching(lambda i, j: same_place(a[i], b[j]), len(a), len(b))
    result.at_same_place = len(place)
    for i, j in place:
        result.max_d_height_same_place = max(result.max_d_height_same_place, abs(b[j].height - a[i].height))
        result.max_rel_height_same_place = max(result.max_rel_height_same_place,
                                               abs(b[j].height - a[i].height) / max(abs(a[i].height), 1e-9))
    result.only_shelxl = sorted(set(range(len(a))) - {i for i, _ in pairs})
    result.only_takanawa = sorted(set(range(len(b))) - {j for _, j in pairs})
    # a peak that the other list has below its end, at the height of its last peak; the pair
    # made that way is kept (in the indices of the whole lists) for the order check below
    made_at_cut = []
    for side, indices, mine, rest, other in (("shelxl", result.only_shelxl, a, rest_b, b),
                                             ("takanawa", result.only_takanawa, b, rest_a, a)):
        if not other:
            continue
        end = other[-1].height
        taken = set()
        for i in list(indices):
            for k, q in enumerate(rest):
                p = mine[i]
                found = agree(p, q) if side == "shelxl" else agree(q, p)
                if k not in taken and found and abs(q.height - end) <= EQUAL_HEIGHT + 1e-9:
                    taken.add(k)
                    indices.remove(i)
                    result.tied_at_cut.append((side, i))
                    made_at_cut.append((i, count + k) if side == "shelxl" else (count + k, i))
                    break
    for n, (i, j) in enumerate(pairs):
        result.out_of_order += i != j
        result.max_d_height = max(result.max_d_height, abs(b[j].height - a[i].height))
        result.max_d_position = max(result.max_d_position, distance(a[i], b[j]))
        result.copies += uc.distance(a[i].frac, b[j].frac) > POSITION_TOLERANCE
    # the order of all the pairs, those made at the cut too: a peak that the other list has
    # at another rank by more than EQUAL_HEIGHT is a miss, however it was paired
    ordered = sorted(pairs + made_at_cut)
    for n, (i, j) in enumerate(ordered):
        for i2, j2 in ordered[n + 1:]:
            if j2 < j and abs(whole_a[i].height - whole_a[i2].height) > EQUAL_HEIGHT + 1e-9:
                result.misordered.append((i, i2))
    return result


def format_list(name, result, limit=8):
    lines = ["## %s: %d Q peaks of shelxl, %d of takanawa; %d paired (%d at another rank, %d in the wrong "
             "order, %d at another copy), largest difference %.3f e/A^3 and %.3f A" % (
                 name, result.n_shelxl, result.n_takanawa, len(result.pairs), result.out_of_order,
                 len(result.misordered), result.copies, result.max_d_height, result.max_d_position)]
    if result.tied_at_cut:
        lines.append("- peaks of the same height at the end of the list, which the other list has just after "
                     "its end: %s" % ", ".join("%s %s" % (side, (result.shelxl if side == "shelxl" else result.takanawa)[i].name)
                                                for side, i in result.tied_at_cut))
    if result.at_same_place != len(result.pairs):
        lines.append("- at the same position and occupancy whatever the height: %d, heights differ by up to "
                     "%.2f e/A^3 (%.1f %%)" % (result.at_same_place, result.max_d_height_same_place,
                                               100 * result.max_rel_height_same_place))
    for i, i2 in result.misordered[:limit]:
        a = result.shelxl_all
        lines.append("- in the wrong order: shelxl %s %.2f before %s %.2f" % (
            a[i].name, a[i].height, a[i2].name, a[i2].height))
    for label, side, indices in (("shelxl only", result.shelxl, result.only_shelxl),
                                 ("takanawa only", result.takanawa, result.only_takanawa)):
        for k in indices[:limit]:
            q = side[k]
            lines.append("- %s: %s %.2f at %s (occupancy %.5f)" % (
                label, q.name, q.height, tuple(round(x, 4) for x in q.frac), q.occupancy))
        if len(indices) > limit:
            lines.append("- %s: ... and %d more" % (label, len(indices) - limit))
    return "\n".join(lines)


def compare_rem(shelxl_res, takanawa_res):
    """The problems (a list of text) of the REM Highest difference peak line of takanawa's
    .res against shelxl's: the highest peak and the deepest hole within the height
    tolerance of spec §2, the 1-sigma level within SIGMA_TOLERANCE."""
    a, b = rem_peak(shelxl_res), rem_peak(takanawa_res)
    if a is None or b is None:
        return [] if a is None and b is None else ["REM line: shelxl %s, takanawa %s" % (a, b)]
    if any(v is not None and not math.isfinite(v) for v in a + b):
        return ["non-finite REM field"]
    problems = []
    for what, x, y in (("highest difference peak", a[0], b[0]), ("deepest hole", a[1], b[1])):
        if (x is None) != (y is None) or (x is not None
                                          and abs(x - y) > height_tolerance(x) + 1e-9):
            problems.append("%s: shelxl %s, takanawa %s" % (what, x, y))
    if (a[2] is None) != (b[2] is None) or (
            a[2] is not None and abs(a[2] - b[2]) > max(SIGMA_TOLERANCE * a[2], SIGMA_ABSOLUTE)):
        problems.append("1-sigma level: shelxl %s, takanawa %s" % (a[2], b[2]))
    return problems


def check_known_list(known, name, result):
    """The problems of the comparison `result` of a Q peak list of structure `name`
    that the table `known` does not account for.

    `known[name] = (wrong, misordered, height, position, why)`: at most `wrong` peaks of
    each list may have no partner (and the numbers of peaks may differ by as many), at
    most `misordered` pairs of peaks may be in the other order, and the pairs differ by at
    most `height` e/A^3 and `position` A (the pairing is made with the tolerances of spec
    §2, so these limits are those of the paired ones).  An entry whose list now agrees is
    a warning: take it out."""
    import warnings
    if any(not np.isfinite([p.height, p.occupancy, *p.frac]).all()
           for p in result.shelxl + result.takanawa):
        return ["non-finite Q peak"]
    limit = known.get(name)
    if result.ok:
        if limit is not None:
            warnings.warn("%s Q peak list no longer differs: %s; take it out of KNOWN" % (name, limit[4]))
        return []
    if limit is None:
        return ["the Q peak list differs and is not in KNOWN"]
    wrong, misordered, height, position, _ = limit
    problems = []
    if result.n_wrong > wrong:
        problems.append("%d peaks without a partner, more than the %d of KNOWN" % (result.n_wrong, wrong))
    if abs(result.n_shelxl - result.n_takanawa) > wrong:
        problems.append("%d peaks of shelxl, %d of takanawa" % (result.n_shelxl, result.n_takanawa))
    if len(result.misordered) > misordered:
        problems.append("%d pairs in the wrong order, more than the %d of KNOWN" % (
            len(result.misordered), misordered))
    if result.max_d_height > height + 1e-9 or result.max_d_position > position + 1e-9:
        problems.append("the pairs differ by %.3f e/A^3 and %.3f A, beyond %.3f and %.3f" % (
            result.max_d_height, result.max_d_position, height, position))
    return problems


def peak_offset_vectors(peak, reference, xs):
    """Cartesian offsets from `reference` to the nearest symmetry images of `peak`.

    Keep all equally near images: the reference can be on a special position.
    These offsets describe known failures without storing absolute structure sites.
    """
    images = np.asarray([op * peak.frac for op in xs.space_group().all_ops()])
    delta = images - np.asarray(reference.frac)
    lengths, shifts = fourier.shortest_vectors(delta, xs.unit_cell())
    matrix = np.asarray(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    return ((delta + shifts) @ matrix.T)[lengths <= lengths.min() + 1e-6]


# The Q peaks are printed with four decimals of each fractional coordinate, so one unit of the
# last digit is 0.0001 of an axis.  A recorded offset may move by that much in each of the two
# positions it is the difference of, and by the printing of the record itself (0.0001 A).
PRINTED_FRACTION = 0.0001
PRINTED_OFFSET = 0.0001


def printing_margin(xs):
    """How far an unmatched peak may move from its recorded offset (A) by the printing alone: one
    unit of the last printed digit along each cell vector, and the printing of the offset.  For a
    10 A cube it is 0.0031 A."""
    matrix = np.asarray(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    return PRINTED_FRACTION * float(np.linalg.norm(matrix, axis=0).sum()) + PRINTED_OFFSET


def check_known_peak_offsets(known, name, result, xs, position=None):
    """Pin each unmatched peak to its observed offset from a particular reference peak.

    A profile is (missing shelxl ranks, [(reference rank, Cartesian offset, height
    offset, occupancy, recorded takanawa rank)]), with ranks starting at 1.  The
    offsets themselves are known errors, not extra compatibility tolerances.  An
    unmatched peak must stay within printing_margin(xs) of its recorded offset (the
    offsets are those of the printed lines, so only the printing may move them), and
    within `position` (the largest position difference of the structure's KNOWN entry,
    when given) if that is smaller; and within 0.01 e/A^3 of its recorded height error.
    A recorded rank can change only across peaks of the same printed height (D-39).  A
    count-only KNOWN entry cannot hide arbitrary peaks.
    """
    if result.ok:
        return []
    profile = known.get(name)
    if profile is None:
        return ["no position/height profile for the known Q-list failure"]
    missing, expected = profile
    if tuple(i + 1 for i in result.only_shelxl) != tuple(missing):
        return ["the unmatched shelxl ranks changed"]
    actual = [result.takanawa[i] for i in result.only_takanawa]
    if len(actual) != len(expected):
        return ["the number of recorded unmatched peaks changed"]
    bound = printing_margin(xs)
    if position is not None:
        bound = min(bound, position)

    def agrees(i, j):
        rank, offset, height_offset, occupancy, _ = expected[i]
        if not 1 <= rank <= len(result.shelxl):
            return False
        p, reference = actual[j], result.shelxl[rank - 1]
        if not np.isfinite([p.height, p.occupancy, *p.frac]).all():
            return False
        if abs(p.occupancy - occupancy) > 1e-4:
            return False
        if abs(p.height - reference.height - height_offset) > 0.01 + 1e-9:
            return False
        vectors = peak_offset_vectors(p, reference, xs)
        return bool(np.any(np.linalg.norm(vectors - np.asarray(offset), axis=1)
                           <= bound + 1e-9))

    paired = _matching(agrees, len(expected), len(actual))
    if len(paired) != len(expected):
        return ["the known peak offsets changed"]
    # Use reference/recorded heights, so altering the tested heights cannot turn
    # two different recorded heights into a new tie and bypass the order check.
    reference_heights = {j: result.shelxl[i].height for i, j in result.pairs}
    for i, j in paired:
        reference_heights[result.only_takanawa[j]] = (
            result.shelxl[expected[i][0] - 1].height + expected[i][2])
    for i, j in paired:
        recorded_rank = expected[i][4]
        actual_rank = result.only_takanawa[j] + 1
        if not 1 <= recorded_rank <= len(result.takanawa):
            return ["invalid recorded Q-peak rank"]
        height = reference_heights[actual_rank - 1]
        crossed = range(min(recorded_rank, actual_rank) - 1, max(recorded_rank, actual_rank))
        if any(abs(reference_heights.get(k, result.takanawa[k].height) - height)
               > EQUAL_HEIGHT + 1e-9 for k in crossed):
            return ["the known peak order changed"]
    return []


def check_known_rem_offsets(known, name, shelxl_res, takanawa_res):
    """Bound known REM-line errors numerically, including the 1-sigma level.

    The profile records three signed errors, not just the names of fields allowed
    to differ.  Two units of the printed last digit cover roundoff of both lines.
    """
    expected = known.get(name)
    if expected is None:
        return compare_rem(shelxl_res, takanawa_res)
    a, b = rem_peak(shelxl_res), rem_peak(takanawa_res)
    if a is None or b is None or any(v is None for v in a + b):
        return ["missing numerical REM fields in a known difference"]
    if not np.isfinite([*a, *b]).all():
        return ["non-finite REM field"]
    errors = np.asarray(b) - np.asarray(a) - np.asarray(expected)
    return [] if np.abs(errors).max() <= 0.002 + 1e-9 else ["the known REM offsets changed"]


GRID = re.compile(r"FMAP\s+(\d+)\s+(\d)\s*(-?\d+)\s*\n\s*GRID\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)")


def printed_grid(lst_text):
    """The Grid of the FMAP and GRID lines shelxl prints in name.lst when it sets
    them itself (a negative layer count marks the 103-node sections); None if it
    printed none."""
    m = GRID.search(lst_text)
    if m is None:
        return None
    return grids.explicit_grid(int(m.group(2)), int(m.group(3)),
                               *(float(m.group(i)) for i in range(4, 10)))


GRID_LINES = re.compile(r"FMAP\s+(\d+)\s+(\d)\s*(-?\d+)\s*\n\s*GRID\s+(.+)")


def grid_instructions(lst_text):
    """The two instructions, `FMAP code axis nl` and `GRID sl sa sd dl da dd`, that make a
    run use the grid shelxl chose itself, from the lines it prints in name.lst when it sets them;
    None if it printed none.  (The numbers are those printed, to three decimals.)"""
    m = GRID_LINES.search(lst_text)
    if m is None:
        return None
    return ["FMAP %s %s %s" % (m.group(1), m.group(2), m.group(3)), "GRID " + " ".join(m.group(4).split())]


def with_grid(ins_text, instructions):
    """`ins_text` with its FMAP line replaced by the two instructions of grid_instructions()
    (and any GRID line dropped)."""
    lines = []
    for line in ins_text.splitlines():
        word = line.split()[0].upper() if line.split() else ""
        if word == "GRID":
            continue
        if word == "FMAP":
            lines += instructions
            continue
        lines.append(line)
    return "\n".join(lines) + "\n"


def run_takanawa(ins_text, hkl_text, workdir, name, fab_text=None):
    """takanawa alone on the input (one thread): returns {"takanawa": (stdout, name.lst),
    "takanawa_res": text of its .res, "takanawa_fcf": ...}."""
    import io
    from .. import job
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    for suffix in (".res", ".lst", ".fcf"):
        (workdir / (name + suffix)).unlink(missing_ok=True)
    (workdir / (name + ".ins")).write_text(ins_text, encoding="latin-1")
    (workdir / (name + ".hkl")).write_text(hkl_text, encoding="latin-1")
    if fab_text is not None:
        (workdir / (name + ".fab")).write_text(fab_text, encoding="latin-1")
    buf = io.StringIO()
    job.run(str(workdir / name), threads=1, stream=buf)
    read = lambda suffix: (workdir / (name + suffix)).read_text(encoding="latin-1") \
        if (workdir / (name + suffix)).exists() else ""
    return {"takanawa": (buf.getvalue(), read(".lst")), "takanawa_res": read(".res"),
            "takanawa_fcf": read(".fcf")}


def data_resolution(fcf_text):
    """d_min of the data of the Fourier calculation, from the .fcf header."""
    return float(re.search(r"_reflns_d_resolution_high\s+(\S+)", fcf_text).group(1))


def run(ins_text, hkl_text, workdir, name, mem="2g", fab_text=None):
    """Both programs on the same input; returns (rows, xs, out) with `out` as
    listing_check.run_both gives it, and shelxl's .res as out["shelxl_res"]."""
    out = listing_check.run_both(ins_text, hkl_text, workdir, name, mem=mem, fab_text=fab_text)
    for program in ("shelxl", "takanawa"):
        out[program + "_res"] = (Path(workdir) / program / (name + ".res")).read_text(encoding="latin-1")
    return analyse(out, ins_text)


def analyse(out, ins_text):
    """The rows of takanawa's two lines against shelxl's, from the outputs of both
    programs (`out`, as run() has them): returns (rows, xs, out).  `xs` is shelxl's
    final model (its .res; the input `ins_text` if shelxl wrote none): the nearest
    atom of a swapped peak is that of the refined structure, not of the input."""
    res = out.get("shelxl_res", "")
    xs = fourier.output_structure(build.build(res if res.strip() else ins_text))
    grid = printed_grid(out["shelxl"][1])
    shelxl_map = None
    if grid is not None:
        shelxl_map = FcfMap(out["shelxl_fcf"], xs, grid, operators_of(res if res.strip() else ins_text))
    rows = compare_lines(parse(out["shelxl"][0]), parse(out["takanawa"][0]), xs,
                         q_peaks(res),
                         real_peak=shelxl_map.near if shelxl_map is not None else None)
    return rows, xs, out


def operators_of(res_text):
    """The SYMM operators of a .res or .ins as cctbx matrices (fourier.listed_operators)."""
    from ..shelx import insfile
    return fourier.listed_operators(insfile.read(res_text))


class FcfMap:
    """The difference map calculated from a LIST 6 .fcf (the Fo'^2, sigma', |F0| and
    phase of each reflection class) on `grid`, with the atoms of `xs` for the names
    and distances.  Nothing of takanawa's refinement enters."""

    def __init__(self, fcf_text, xs, grid, operators=()):
        doc = fcf_check.read(fcf_text)
        if doc.list_code != 6:
            raise ValueError("the .fcf is not LIST 6")
        column = lambda key: np.array([r.values[key] for r in doc.rows], dtype=float)
        f0 = column("fc") * np.exp(1j * np.radians(column("phase")))
        coefficient = fourier.coefficients(column("fo2"), column("sigma"), f0)
        indices = flex.miller_index([tuple(r.hkl) for r in doc.rows])
        self.xs, self.grid = xs, grid
        self.h, f = fourier.p1_coefficients(indices, coefficient, xs.crystal_symmetry())
        self.h, f = fourier.limit_plane_indices(self.h, f, indices, xs.space_group(), grid)
        f = fourier.layer_axial(self.h, f, grid, operators)
        self.f = fourier.twisted(self.h, f, grid)
        self.volume = xs.unit_cell().volume()
        self.values = fourier.density_on_grid(self.h, self.f, self.volume, grid)

    def _density(self, frac):
        return fourier.density_at(self.h, self.f, self.volume, frac)

    def lines(self):
        """{kind: Line} for the highest peak and the deepest hole ({} if the grid has
        no interior node)."""
        result = fourier.extrema(self.values, self.grid, self.xs, self._density)
        if result is None:
            return {}
        return {kind: Line(kind, e.height, e.frac, e.distance, e.atom)
                for kind, e in (("Highest peak", result.highest), ("Deepest hole", result.deepest))}

    def peaks(self, count=20, signed=False):
        """The Q peaks of this map as they would be printed in a .res: [QLine]."""
        return lines_from(fourier.peak_list(self.values, self.grid, self.xs, count, self._density,
                                            signed))

    def near(self, kind, frac):
        """The Peak of this map nearest to the point `frac` (the extremum among the
        nodes around it), put on its special position as the lines are; None if
        there is none."""
        peak = fourier.extremum_near(self.values, self.grid, frac, 1 if kind == "Highest peak" else -1)
        if peak is None:
            return None
        sg, uc = self.xs.space_group(), self.xs.unit_cell()
        special = fourier.on_special_position(peak.frac, uc, sg)
        if fourier.image_distances(special, [peak.frac], sg, uc)[0] > 1e-6:
            peak = fourier.Peak(peak.height + self._density(special) - self._density(peak.frac),
                                special, peak.node)
        return peak


def lines_from(peaks):
    """[QLine] of the QPeak list of fourier.peak_list as the .res prints it (the height to
    two decimals, the position to four, the occupancy to five)."""
    return [QLine("Q%d" % k, round(p.height, 2), tuple(round(x, 4) for x in p.frac),
                  round(p.occupancy, 5)) for k, p in enumerate(peaks, 1)]


def map_lines(fcf_text, xs, grid, operators=()):
    """The Highest peak and Deepest hole lines of FcfMap: {kind: Line}."""
    return FcfMap(fcf_text, xs, grid, operators).lines()


def shelxl_own_rows(out):
    """shelxl's own map against its own two lines: the map calculated here from
    shelxl's .fcf and the grid it printed (the model: shelxl's final .res).  `out`
    as run() gives it.  Returns (rows, xs of shelxl's final model); None for the
    rows if shelxl printed no grid."""
    grid = printed_grid(out["shelxl"][1])
    xs = fourier.output_structure(build.build(out["shelxl_res"]))
    if grid is None:
        return None, xs
    ours = FcfMap(out["shelxl_fcf"], xs, grid, operators_of(out["shelxl_res"]))
    return compare_lines(parse(out["shelxl"][0]), ours.lines(), xs, q_peaks(out["shelxl_res"]),
                         real_peak=ours.near, shelxl_in_map=True), xs


def shelxl_own_peaks(out, count=20, signed=False):
    """shelxl's Q peaks against the list made here from its own .fcf and the grid it printed
    (the model: shelxl's final .res), a ListResult; None if shelxl printed no grid or no
    interior node."""
    grid = printed_grid(out["shelxl"][1])
    if grid is None or min(grid.count) < 3:
        return None
    xs = fourier.output_structure(build.build(out["shelxl_res"]))
    ours = FcfMap(out["shelxl_fcf"], xs, grid, operators_of(out["shelxl_res"]))
    return compare_peak_lists(q_lines(out["shelxl_res"]), ours.peaks(count, signed), xs)


def takanawa_peaks_against_own(out, count=20):
    """takanawa's Q peaks (its .res) against the list made here from shelxl's own .fcf and the grid it printed, a ListResult; None
    if shelxl printed no grid or no interior node.  Where a weak peak of shelxl's .res is not in takanawa's list but takanawa's list
    is the one of shelxl's own .fcf, the difference is the printing of the .fcf (two decimals), not takanawa's map."""
    grid = printed_grid(out["shelxl"][1])
    if grid is None or min(grid.count) < 3:
        return None
    xs = fourier.output_structure(build.build(out["shelxl_res"]))
    ours = FcfMap(out["shelxl_fcf"], xs, grid, operators_of(out["shelxl_res"]))
    return compare_peak_lists(ours.peaks(count, False), q_lines(out["takanawa_res"]), xs, count=count)


def takanawa_peaks(out):
    """shelxl's Q peaks against the ones in takanawa's .res, a ListResult; `out` as run() gives
    it (the model: shelxl's final .res)."""
    xs = fourier.output_structure(build.build(out["shelxl_res"]))
    return compare_peak_lists(q_lines(out["shelxl_res"]), q_lines(out["takanawa_res"]), xs)


def same_grid(a, b):
    """Whether two grids are the same as shelxl prints them: the axis, the number
    of nodes, and the starts and increments (times 100) to the printed three
    decimals."""
    pa, pb = a.printed(), b.printed()
    if (pa[0], pa[3]) != (pb[0], pb[3]):
        return False
    return all(abs(x - y) <= 0.0015 for u, v in ((pa[1], pb[1]), (pa[2], pb[2]))
               for x, y in zip(u, v))


def prepared(res_text, cycles=10, peaks=20):
    """The .ins of a deposit for this comparison: no ACTA, LIST, FMAP, PLAN or GRID of
    its own, FMAP 2 and PLAN `peaks` added."""
    return shelxl.edited(res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID"},
                         ls_cycles=cycles, add=["FMAP 2", "PLAN %d" % peaks])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", type=Path, help="a SHELXL CIF with _shelx_res_file")
    parser.add_argument("--cycles", type=int, default=10)
    args = parser.parse_args(argv)
    d = cifref.read_deposit(args.cif)
    with tempfile.TemporaryDirectory(prefix="fourier_") as tmp:
        rows, xs, out = run(prepared(d.res_text, args.cycles), d.hkl_text, tmp, args.cif.stem)
    own, _ = shelxl_own_rows(out)
    if own is not None:
        print(format_rows(args.cif.stem + ", shelxl's own .fcf", own))
    print(format_rows(args.cif.stem, rows))
    want = printed_grid(out["shelxl"][1])
    if want is not None:
        got = grids.automatic_grid(xs.space_group(), xs.unit_cell(),
                                   data_resolution(out["takanawa_fcf"]))
        print("- grid: %s" % ("the same as shelxl's" if same_grid(want, got)
                            else "shelxl %s, takanawa %s" % (want, got)))
    return 0 if all(r.ok for r in rows) and all(r.ok for r in own or ()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
