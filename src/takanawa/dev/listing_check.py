"""Compare the lines of spec §9.2 and §9.3, from shelxl and from takanawa.

The lines are picked out of shelxl's standard output and name.lst, and of
takanawa's, by the same words (the same test on both), and the lines of each
kind are paired in order and checked:

- layout: the words and their columns must be the same.  The numbers and the
  names after 'for' and 'from' (atoms, parameters) are not compared: those
  depend on the path of the cycles, which is not the same before convergence
  (spec §2);
- final: R1 must agree in its printed digits, and the count of Fo > 4 sigma
  may be higher by the ties at 2 sigma (D-53); the wR2, GooF and Restrained
  GooF of the final calculation agree within the printed digits widened by
  shelxl's printing noise (D-52, compare.printed_pair_agrees); the other
  numbers must agree exactly;
- cycle: the numbers of data, parameters and restraints must agree; the
  values of the cycles before convergence are not compared (spec §2), the
  last one is, with wR2 and GooF judged as in final (D-52);
- table: the most disagreeable reflections, by symmetry-equivalent index
  (reflections equal under the space group are the same reflection, whichever
  index the program gives): the values of Fo^2, Fc^2, Error/esd, Fc/Fc(max)
  and d must agree to the printed digits (with a small allowance for the scale
  factor of the last cycle).
- classical: the two values of Flack x: x agrees within spec section 2 including
  printed rounding, the printed su differs by at most one unit, and the number of
  quotients (Parsons' method) is the same (but for two pairs at 3 sigma). The absence of a line is a failure.

The absolute-structure methods below are selected from standard output only.
In name.lst Parsons is a continuation line without the "Flack x =" prefix, which
listing_format_check compares.

Development tool (needs shelxl through dev.shelxl.run).  Run it on a CIF:
    env/bin/python -m takanawa.dev.listing_check tests/data/cod/1573263.cif
"""

from __future__ import annotations

import argparse
import io
import re
import tempfile
from dataclasses import dataclass, field
from decimal import Decimal
from itertools import zip_longest
from pathlib import Path

from cctbx import miller
from cctbx.array_family import flex

from .. import job, listing
from ..shelx import build, insfile
from . import cifref, compare, listing_format_check, shelxl

NUMBER = re.compile(r"[-+]?\d+(?:\.\d+)?")
# the words and the punctuation the layout is made of (numbers are not words)
WORD = re.compile(r"[A-Za-z][A-Za-z0-9.^'\"/()]*|[=/+\[\]*]")
# the statistics lines of listing.py, with the printed numbers (decimals always printed)
PRINTED = r"[-+]?\d+\.\d+"
CYCLE_WR2 = re.compile(r"wR2 =\s*(%s) before cycle\s+\d+ for\s+(\d+) data and\s+\d+ /\s*(\d+)"
                       r" parameters" % PRINTED)        # wR2, n data, p parameters
CYCLE_GOOF = re.compile(r"GooF = S =\s*(%s);\s*Restrained GooF =\s*(%s) for\s+(\d+) restraints"
                        % (PRINTED, PRINTED))           # GooF, Restrained GooF, r
FINAL_WR2 = re.compile(r"wR2 =\s*(%s), GooF = S =\s*(%s), Restrained GooF =\s*(%s) for all data"
                       % (PRINTED, PRINTED, PRINTED))
FINAL_R1 = re.compile(r"R1 =\s*(%s) for\s+(\d+) Fo > 4sig\(Fo\) and\s*(%s) for all\s+(\d+) data"
                      % (PRINTED, PRINTED))
# after 'for' or 'from', the words up to one of these are names (atoms,
# parameters) and are not compared
STOP = {"at", "Max.", "]", "restraints", "data", "parameters", "unique", "suppressed",
        "after", "Fourier", "all", "A", "dU", "Fo"}
# the tolerances of the table, (absolute, relative).  The table is made from the
# final model, so it inherits the agreement of the parameters (0.05 su): weak
# reflections move by up to ~0.5 % in Fc^2 (2244034, where the N-H distances
# of AFIX 23 differ, spec 1-6), and Error/esd, which depends on Fc, by as much
TABLE_TOLERANCE = {"fo_sq": (0.02, 0.006), "fc_sq": (0.02, 0.006), "error": (0.03, 0.01),
                   "fc_rel": (0.0015, 0.0), "d": (0.005, 0.0)}


def numbers(line):
    return NUMBER.findall(line)


def layout(line):
    """(column, word) for the words and punctuation of the line.  The names
    after 'for' and 'from' are skipped.  The columns after a name depend on its
    length (shelxl pads the atom to a fixed width, the 'Max. dU' after it does
    not), so they are not compared; 'at' is compared from its 'for', as the
    16-column parameter field of the shift lines ends there."""
    out, skipping, anchor, after_name = [], False, 0, False
    for m in WORD.finditer(line):
        word = m.group(0)
        if word in ("for", "from"):
            skipping, anchor, after_name = True, m.start(), True
        elif skipping and word in STOP:
            skipping = False
        elif skipping:
            continue
        if not after_name:
            column = m.start()
        else:
            column = m.start() - anchor if word == "at" else None
        out.append((column, word))
    return out


def _is_total(line):
    return "Total elapsed time:" in line


# the kinds of line of spec §9.2 and §9.3: (name, test, how to check, where it is)
# where: "out" for the standard output, "lst" for name.lst
KINDS = (
    ("running", lambda s: "Running" in s and "threads on" in s and "processors" in s,
     "layout", "out"),
    ("data", lambda s: "R(int)" in s and "R(sigma)" in s, "final", "out"),
    ("cycle wR2", lambda s: "wR2 =" in s and "before cycle" in s, "cycle", "out"),
    ("cycle GooF", lambda s: "GooF = S =" in s and "for all data" not in s, "cycle", "out"),
    ("cycle mean shift", lambda s: "Mean shift/esd" in s, "layout", "out"),
    ("cycle max shift", lambda s: "Max. shift" in s, "layout", "out"),
    ("final structure factor", lambda s: "Final Structure Factor" in s, "layout", "lst"),
    ("final wR2", lambda s: "wR2 =" in s and "for all data" in s, "final", "out"),
    ("final R1", lambda s: "Fo > 4sig(Fo)" in s and not s.lstrip().startswith("R1(Free)"), "final", "out"),
    # R_free (docs/findings/rfree.md): the line of both outputs, the sums of name.lst, and the Sigma-A line (its shells are not
    # shelxl's: the values are compared within the differences that were measured)
    ("R1(Free)", lambda s: s.lstrip().startswith("R1(Free)"), "free", "out"),
    ("Nfree", lambda s: s.lstrip().startswith("Nfree("), "nfree", "lst"),
    ("Sigma-A", lambda s: s.lstrip().startswith("Sigma-A ="), "sigma_a", "out"),
    ("R1 after merging", lambda s: "unique reflections after merging" in s, "final", "out"),
    ("highest peak", lambda s: "Highest peak" in s, "layout", "out"),
    ("deepest hole", lambda s: "Deepest hole" in s, "layout", "out"),
    ("Flack x", lambda s: s.lstrip().startswith("Flack x =")
     and "by classical fit to all intensities" in s, "classical", "out"),
    ("Parsons x", lambda s: s.lstrip().startswith("Flack x =")
     and "selected quotients (Parsons' method)" in s, "classical", "out"),
    ("no quotients", lambda s: s.startswith(" No quotients, so Flack x"), "final", "out"),
    ("too few quotients", lambda s: "too few to estimate Flack x by Parsons' method" in s, "final", "out"),
    ("classical preferred", lambda s: "Classical Flack determination preferred" in s, "final", "out"),
    ("too few Friedel pairs", lambda s: "too few Friedel pairs to determine Flack" in s, "final", "out"),
    ("absolute structure", lambda s: s.startswith(" ** Absolute structure ") or s.startswith(" ** Possible inversion twin"), "final", "out"),
    ("disagreeable restraints", lambda s: "Disagreeable restraints" in s, "layout", "lst"),
    ("total elapsed", _is_total, "layout", "out"),
)


# the lines of the absolute structure: one of them that is missing is a failure
ABSOLUTE = ("Flack x", "Parsons x", "no quotients", "too few quotients", "classical preferred", "too few Friedel pairs",
            "absolute structure", "absolute structure block")


@dataclass
class Pair:
    kind: str
    shelxl: str
    takanawa: str
    layout_ok: bool
    values_ok: bool | None      # None: not compared
    note: str = ""


@dataclass
class TableRow:
    key: tuple                  # symmetry-equivalent index (asymmetric unit)
    shelxl: tuple | None        # (hkl, Fo^2, Fc^2, Error/esd, Fc/Fc(max), d)
    takanawa: tuple | None
    ok: bool | None
    note: str = ""


@dataclass
class Report:
    name: str
    pairs: list = field(default_factory=list)
    missing: list = field(default_factory=list)     # kinds shelxl prints, takanawa does not
    extra: list = field(default_factory=list)       # kinds takanawa prints, shelxl does not, and its lines of no kind
    table: list = field(default_factory=list)       # TableRow
    unreadable: list = field(default_factory=list)  # TableRow (key None) for each line of a table that is not a row

    @property
    def failures(self):
        """Differing pairs, including missing lines of the absolute structure (ABSOLUTE).

        Other missing kinds remain explicitly listed in missing.
        """
        return [p for p in self.pairs if (p.kind in ABSOLUTE or p.kind not in self.missing)
                and (not p.layout_ok or p.values_ok is False)]

    @property
    def table_failures(self):
        return [r for r in self.table if r.ok is not True] + self.unreadable


def _lines_of(kind, text):
    return [line for line in text.splitlines() if kind[1](line)]


def _row(line):
    """(h k l, Fo^2, Fc^2, Error/esd, Fc/Fc(max), d, starred) of a row of the table, or None when the
    line is not 8 numbers.  shelxl marks a suppressed or Rfree reflection with a '*' in the first two
    columns (' *', the h field being 6 wide); the h of such a row may run into the '*' (' *-100')."""
    starred = line.startswith(" *")
    words = (line[2:] if starred else line).split()
    if len(words) != 8:
        return None
    try:
        hkl = tuple(int(w) for w in words[:3])
        values = tuple(float(w) for w in words[3:])
    except ValueError:
        return None
    return hkl, values[0], values[1], values[2], values[3], values[4], starred


def _table(lst_text):
    """The rows of the table of the most disagreeable reflections, read the way shelxl writes it
    (spec §9.3): the table starts after the exact header and the blank line under it, and ends at
    the next blank line (or at the end).  Returns (rows, unreadable): the rows as _row gives them,
    and the (line number, line) of each line of the table that is not a row.  The unreadable lines
    are not skipped; they make the comparison fail."""
    rows, unreadable = [], []
    lines = lst_text.splitlines()
    if listing.WORST_HEADER not in lines:
        return rows, unreadable
    i = lines.index(listing.WORST_HEADER) + 1
    while i < len(lines) and not lines[i].strip():
        i += 1
    while i < len(lines) and lines[i].strip():
        row = _row(lines[i])
        if row is None:
            unreadable.append((i + 1, lines[i]))
        else:
            rows.append(row)
        i += 1
    return rows, unreadable


def _asu_keys(indices, symmetry):
    """The index of each reflection in the asymmetric unit of the space group
    (no inversion added: symmetry-equivalent reflections share it)."""
    if symmetry is None:
        return [tuple(h) for h in indices]
    ms = miller.set(symmetry, flex.miller_index(list(indices)), anomalous_flag=True)
    return [tuple(h) for h in ms.map_to_asu().indices()]


def compare_tables(rows_s, rows_t, symmetry=None):
    """TableRow for each row of shelxl's table, with the takanawa row of the same
    symmetry-equivalent reflection; takanawa's rows that shelxl does not have
    are added at the end."""
    keys_s = _asu_keys([r[0] for r in rows_s], symmetry)
    keys_t = _asu_keys([r[0] for r in rows_t], symmetry)
    by_key = {}
    for key, row in zip(keys_t, rows_t):
        by_key.setdefault(key, row)
    out, used = [], set()
    for key, row in zip(keys_s, rows_s):
        other = by_key.get(key)
        if other is None:
            out.append(TableRow(key, row, None, False, "not in takanawa's table"))
            continue
        used.add(key)
        names = ("fo_sq", "fc_sq", "error", "fc_rel", "d")
        bad = []
        for name, a, b in zip(names, row[1:6], other[1:6]):
            absolute, relative = TABLE_TOLERANCE[name]
            if abs(a - b) > absolute + relative * abs(a):
                bad.append("%s %s/%s" % (name, a, b))
        if row[6] != other[6]:
            bad.append("starred %s/%s" % (row[6], other[6]))
        out.append(TableRow(key, row, other, not bad, "; ".join(bad)))
    for key, row in zip(keys_t, rows_t):
        if key not in used and key not in {r.key for r in out}:
            out.append(TableRow(key, None, row, False, "not in shelxl's table"))
    return out


def compare_tables_by_index(rows_s, rows_t):
    """The rows of shelxl's table of the most disagreeable reflections that takanawa's table lacks, for HKLF 5 data,
    whose measurements are not merged and so give the same index several rows: a row of shelxl's table is found in
    takanawa's when one has the same index as written, the same ` *` mark and the values within TABLE_TOLERANCE
    (each row of takanawa's is used once).  Returns the list of TableRow of the rows of shelxl's that are not found
    (ok False) and of takanawa's that are left (ok False); empty when the two tables agree."""
    left = list(rows_t)
    missing = []
    names = ("fo_sq", "fc_sq", "error", "fc_rel", "d")
    for row in rows_s:
        for k, other in enumerate(left):
            if other[0] != row[0] or other[6] != row[6]:
                continue
            if all(abs(a - b) <= TABLE_TOLERANCE[name][0] + TABLE_TOLERANCE[name][1] * abs(a)
                   for name, a, b in zip(names, row[1:6], other[1:6])):
                del left[k]
                break
        else:
            missing.append(TableRow(tuple(row[0]), row, None, False, "not in takanawa's table"))
    return missing + [TableRow(tuple(row[0]), None, row, False, "not in shelxl's table") for row in left]


def _statistics_blocks(text):
    """The statistics block of each cycle of a run, in order: its 'wR2 ... before cycle' line and
    the GooF line after it (None where that is missing).  The last block is the final one's."""
    blocks = []
    for line in text.splitlines():
        if "wR2 =" in line and "before cycle" in line:
            blocks.append([line, None])
        elif ("GooF = S =" in line and "for all data" not in line and blocks
              and blocks[-1][1] is None):
            blocks[-1][1] = line
    return [tuple(block) for block in blocks]


def _block_counts(block):
    """(n data, p parameters, r restraints) of a statistics block, or None if it is incomplete."""
    if block is None or block[0] is None or block[1] is None:
        return None
    m, g = CYCLE_WR2.search(block[0]), CYCLE_GOOF.search(block[1])
    if m is None or g is None:
        return None
    return int(m.group(2)), int(m.group(3)), int(g.group(3))


def _block_verdicts(s, t, n_terms, restrained_terms=None):
    """Whether wR2, GooF and Restrained GooF of one statistics block agree within the printing
    noise (D-52).  s and t are (wR2, GooF, Restrained GooF) as printed by shelxl and by takanawa;
    n_terms = n - p, restrained_terms = n - p + r (None: the Restrained GooF is not judged).  A is
    takanawa's (decisions D48), estimated from takanawa's printed values only: the factor of wR2 is the value
    at the printed digits, and the ulp of all three is that of the largest value the digits allow
    (compare.sum_w_fo4_estimate).  shelxl's printed values are not used for A.
    For Restrained GooF the printed takanawa ratio estimates 1/(1 + R/n)."""
    a_mid, a_top = compare.sum_w_fo4_estimate(float(t[1]), float(t[0]), n_terms)
    wr2 = compare.printed_pair_agrees(float(s[0]), float(t[0]), 4, a_mid, a_top)
    goof = compare.printed_pair_agrees(float(s[1]), float(t[1]), 3, n_terms, a_top)
    if restrained_terms is None:
        return wr2, goof, None
    # Recover the factor in data-Q units from takanawa's printed statistics.
    # The ratio equals 1/(1 + R/n); the overall scale n cancels.
    restrained = float(t[2])
    goof_value = float(t[1])
    factor = (n_terms * (goof_value / restrained) ** 2
              if restrained > 0 and goof_value > 0 else restrained_terms)
    rgoof = compare.printed_pair_agrees(float(s[2]), restrained, 3, factor, a_top)
    return wr2, goof, rgoof


def _cycle_verdicts(blocks, i):
    """(wR2, GooF) of the statistics block i agree (D-52), or None where a block is incomplete."""
    bs = blocks["shelxl"][i] if i < len(blocks["shelxl"]) else None
    bt = blocks["takanawa"][i] if i < len(blocks["takanawa"]) else None
    cs, ct = _block_counts(bs), _block_counts(bt)
    if cs is None or ct is None:
        return None
    s = (CYCLE_WR2.search(bs[0]).group(1), CYCLE_GOOF.search(bs[1]).group(1), None)
    t = (CYCLE_WR2.search(bt[0]).group(1), CYCLE_GOOF.search(bt[1]).group(1), None)
    wr2, goof, _ = _block_verdicts(s, t, cs[0] - cs[1])
    return wr2, goof


def _final_wr2_values(sa, sb, blocks):
    """wR2, GooF and Restrained GooF of the final calculation (D-52); the counts n, p, r are
    those of its block (shelxl's)."""
    ms, mt = FINAL_WR2.search(sa), FINAL_WR2.search(sb)
    counts = _block_counts(blocks["shelxl"][-1]) if blocks["shelxl"] else None
    if ms is None or mt is None or counts is None:
        return False, "not read"
    n, p, r = counts
    wr2, goof, rgoof = _block_verdicts(ms.groups(), mt.groups(), n - p, n - p + r)
    failed = [name for name, ok in (("wR2", wr2), ("GooF", goof), ("Restrained GooF", rgoof))
              if not ok]
    return not failed, ("%s outside the printing noise" % ", ".join(failed)) if failed else ""


def _final_r1_values(sa, sb, ties):
    """R1(all) and the count of data agree in their printed digits, and so does R1(Fo>4sig), and the count of Fo > 4 sigma agrees within
    the ties at 2 sigma (D-53); without the ties of takanawa's merged reflections the count must be equal.

    Where shelxl's count is higher than takanawa's by some of the ties (the x86_64 SHELXL counts a tie at 2 sigma that the arm64 one does
    not, in the synthetic data of ABIN and of EXTI), R1(Fo>4sig) is not compared here: it has the reflections that are the difference
    in it, and only the arrays tell which of the ties (D-63, compare.fo4sig_r1_agrees, where a comparison of the statistics has them)."""
    ms, mt = FINAL_R1.search(sa), FINAL_R1.search(sb)
    if ms is None or mt is None:
        return False, "not read"
    notes = []
    n_s, n_t = int(ms.group(2)), int(mt.group(2))
    if ties is None:
        count_ok = n_s == n_t
    else:
        count_ok = compare.fo4sig_agrees(n_s, n_t, ties)
    tied = count_ok and n_s != n_t
    r1_gt_s, r1_gt_t = float(ms.group(1)), float(mt.group(1))
    if (float(ms.group(3)), int(ms.group(4))) != (float(mt.group(3)), int(mt.group(4))) or (r1_gt_s != r1_gt_t and not tied):
        notes.append("R1 or the count of data differs")
    if not count_ok:
        notes.append("Fo > 4 sigma count outside the ties at 2 sigma")
    return not notes, "; ".join(notes)


FREE_R1 = re.compile(r"R1\(Free\) =\s*(%s) for\s+(\d+) Fo > 4sig\(Fo\) and\s*(%s) for all\s+(\d+) data" % (PRINTED, PRINTED))
NFREE = re.compile(r"Nfree\((?:I>2sig|all)\)\s+(\d+)\s+Sum\|Fo-Fc\|\s+(\S+)\s+Sum\(Fo\)\s+(\S+)\s*$")


def _free_r1_values(sa, sb):
    """R1(Free): the numbers of reflections equal, the two R1 within one unit of the last printed digit (the free reflections
    are few, and the model's agreement with shelxl's is of that order; the sums of the Nfree lines are compared too)."""
    ms, mt = FREE_R1.search(sa), FREE_R1.search(sb)
    if ms is None or mt is None:
        return False, "not read"
    notes = []
    if (int(ms.group(2)), int(ms.group(4))) != (int(mt.group(2)), int(mt.group(4))):
        notes.append("the numbers of free reflections differ")
    if any(abs(float(ms.group(i)) - float(mt.group(i))) > 1.0001e-4 for i in (1, 3)):
        notes.append("R1(Free) differs by more than a unit of the last digit")
    return not notes, "; ".join(notes)


def _nfree_values(sa, sb):
    """The Nfree lines: the same number of reflections, Sum(Fo) within 1e-4 and Sum|Fo-Fc| within 1 % (the model of takanawa
    is that of shelxl up to 0.05 su, which moves the sum of a few free reflections by that much)."""
    ms, mt = NFREE.match(sa.strip()), NFREE.match(sb.strip())
    if ms is None or mt is None:
        return False, "not read"
    notes = []
    if ms.group(1) != mt.group(1):
        notes.append("the number of free reflections differs")
    fo_s, fo_t = float(ms.group(3)), float(mt.group(3))
    if abs(fo_s - fo_t) > 1e-4 * max(abs(fo_s), 1e-30):
        notes.append("Sum(Fo) differs")
    d_s, d_t = float(ms.group(2)), float(mt.group(2))
    if abs(d_s - d_t) > 0.01 * max(abs(d_s), abs(d_t)) + 1e-9:
        notes.append("Sum|Fo-Fc| differs by more than 1 %")
    return not notes, "; ".join(notes)


SIGMA_A = re.compile(r"Sigma-A =\s*(\S+) for reference set and\s*(\S+) for working set, ratio =\s*(\S+)\s*$")
# 1.5 times the largest differences measured against shelxl with the shells of rfree.sigma_a (docs/findings/rfree.md, section 1.8):
# 0.0027 in a value and 0.0049 in the ratio over 38 structures not used to find the shells
SIGMA_A_TOLERANCE = 0.004
SIGMA_A_RATIO_TOLERANCE = 0.0075


def _sigma_a_values(sa, sb):
    """The Sigma-A lines: a NaN where shelxl has one, the values within SIGMA_A_TOLERANCE and the ratio within
    SIGMA_A_RATIO_TOLERANCE (the shells of the two programs are not the same)."""
    ms, mt = SIGMA_A.search(sa), SIGMA_A.search(sb)
    if ms is None or mt is None:
        return False, "not read"
    notes = []
    for name, tolerance, a, b in zip(("reference", "working", "ratio"), (SIGMA_A_TOLERANCE,) * 2 + (SIGMA_A_RATIO_TOLERANCE,),
                                     ms.groups(), mt.groups()):
        if (a == "NaN") != (b == "NaN"):
            notes.append("%s: NaN in one line only" % name)
        elif a != "NaN" and abs(float(a) - float(b)) > tolerance:
            notes.append("%s differs by more than %g" % (name, tolerance))
    return not notes, "; ".join(notes)


CLASSICAL = re.compile(
    r"^\s*Flack x =\s*([-+]?\d+\.\d{3})\((\d+)\) (?:by classical fit to all intensities|from (\d+) selected quotients \(Parsons' method\))\s*$")


def _classical_values(sa, sb):
    """Compare printed x intervals and su units without binary rounding drift."""
    a, b = CLASSICAL.fullmatch(sa), CLASSICAL.fullmatch(sb)
    if a is None or b is None:
        return False, "classical result not read"
    su_a, su_b = int(a.group(2)), int(b.group(2))
    # Each x is printed to .001, giving a combined half-unit allowance of .001.
    x_limit = Decimal(su_a) * Decimal('0.00005') + Decimal('0.001')
    x_ok = abs(Decimal(a.group(1)) - Decimal(b.group(1))) < x_limit
    su_ok = abs(su_a - su_b) <= 1
    # pairs at 3 sigma may fall on the other side: data of two decimals have some at exactly 3 sigma (COD 1571068 has three)
    n_a, n_b = int(a.group(3) or 0), int(b.group(3) or 0)
    quotients_ok = bool(a.group(3)) == bool(b.group(3)) and abs(n_a - n_b) <= 2
    failed = [name for name, ok in (("x", x_ok), ("su", su_ok), ("quotients", quotients_ok)) if not ok]
    return not failed, ("%s outside tolerance" % ", ".join(failed)) if failed else ""


def _classical_layout(line):
    """Do not treat an allowed su digit-count change (99 to 100) as a word shift."""
    return layout(re.sub(r'\(\d+\)(?= by classical fit| from \d+ selected)', '(SU)', line))


def absolute_block(lst, own_warnings=False):
    """What name.lst says from the line of the classical Flack x to the next section, whatever the kinds of the lines are: the
    lines with their numbers as '#'; [] without the line.  `own_warnings`: the listing is takanawa's, whose warnings of its own
    are left out."""
    lines = lst.splitlines()
    start = next((i for i, line in enumerate(lines) if line.startswith(" Flack x = ")), None)
    out = []
    for line in lines[start:] if start is not None else []:
        if line.startswith((" Occupancy sum", " R.m.s.", " Extinction")):
            break
        if line.strip() and not (own_warnings and "Warning:" in line and "too few Friedel pairs" not in line):
            out.append(" ".join(NUMBER.sub("#", line).split()))
    return out


def check(shelxl_stdout, shelxl_lst, takanawa_stdout, takanawa_lst, name="case",
          symmetry=None, ties=None):
    """`ties`: the number of takanawa's reflections at 2 sigma (compare.takanawa_ties); None when it
    is not known, and then the count of Fo > 4 sigma must be equal."""
    report = Report(name)
    text = {"shelxl": {"out": shelxl_stdout, "lst": shelxl_lst},
            "takanawa": {"out": takanawa_stdout, "lst": takanawa_lst}}
    blocks = {"shelxl": _statistics_blocks(shelxl_stdout),
              "takanawa": _statistics_blocks(takanawa_stdout)}
    block = [absolute_block(text[program]["lst"], own_warnings=program == "takanawa") for program in ("shelxl", "takanawa")]
    if block[0] != block[1]:
        report.pairs.append(Pair("absolute structure block", " | ".join(block[0]), " | ".join(block[1]), False, False, "lines differ"))
    for kind_name, test, how, where in KINDS:
        a = [line for line in text["shelxl"][where].splitlines() if test(line)]
        b = [line for line in text["takanawa"][where].splitlines() if test(line)]
        if a and not b:
            report.missing.append(kind_name)
        if b and not a:
            report.extra.append(kind_name)
        for i, (sa, sb) in enumerate(zip_longest(a, b, fillvalue="")):
            last = i == len(a) - 1
            if not sa or not sb:
                report.pairs.append(Pair(kind_name, sa, sb, False, False, "count differs"))
                continue
            lay = layout(sa) == layout(sb)
            values, note = None, ""
            if how == "classical":
                lay = _classical_layout(sa) == _classical_layout(sb)
                values, note = _classical_values(sa, sb)
            elif kind_name == "final wR2":
                values, note = _final_wr2_values(sa, sb, blocks)
            elif kind_name == "final R1":
                values, note = _final_r1_values(sa, sb, ties)
            elif how == "free":
                values, note = _free_r1_values(sa, sb)
            elif how == "sigma_a":
                values, note = _sigma_a_values(sa, sb)
            elif how == "nfree":
                values, note = _nfree_values(sa, sb)
            elif how == "final":
                values = numbers(sa) == numbers(sb)
                note = "" if values else "values differ"
            elif how == "cycle" and kind_name == "cycle wR2":
                # the counts of data and of parameters (the last three integers)
                ints_a = [x for x in numbers(sa) if "." not in x][-3:]
                ints_b = [x for x in numbers(sb) if "." not in x][-3:]
                values = ints_a == ints_b
                note = "" if values else "counts differ"
                if values and last:
                    verdict = _cycle_verdicts(blocks, i)
                    values = verdict is not None and verdict[0]
                    note = "" if values else "wR2 of the last cycle outside the printing noise"
            elif how == "cycle":
                # GooF of a cycle: its restraints must agree; its value is compared
                # for the last cycle only (earlier cycles are not converged)
                ra = re.search(r"for\s+(\d+)\s+restraints", sa)
                rb = re.search(r"for\s+(\d+)\s+restraints", sb)
                values = bool(ra and rb and ra.group(1) == rb.group(1))
                note = "" if values else "restraints differ"
                if values and last:
                    verdict = _cycle_verdicts(blocks, i)
                    values = verdict is not None and verdict[1]
                    note = "" if values else "GooF of the last cycle outside the printing noise"
                elif values and numbers(sa)[0] != numbers(sb)[0]:
                    note = "GooF differs before convergence"
            report.pairs.append(Pair(kind_name, sa, sb, lay, values, note))
    # a line of a kind that is none of the KINDS (which are the lines of spec §9.2 and §9.3) and that shelxl has nothing like
    # is takanawa's own, counted with the kinds it writes alone (step L-6r, review 2-1; warnings are not counted)
    for where, label in (("out", "terminal"), ("lst", "name.lst")):
        for line, _ in listing_format_check.takanawa_only_lines(text["shelxl"][where], text["takanawa"][where]):
            report.extra.append("%s: %s" % (label, line.strip()[:70]))
    rows_s, bad_s = _table(shelxl_lst)
    rows_t, bad_t = _table(takanawa_lst)
    report.table = compare_tables(rows_s, rows_t, symmetry)
    for side, bad in (("shelxl", bad_s), ("takanawa", bad_t)):
        for number, line in bad:
            report.unreadable.append(TableRow(None, None, None, False, "%s's table, line %d, is not a row of 8 numbers: %r"
                                              % (side, number, line[:70])))
    return report


def run_both(ins_text, hkl_text, workdir, name, mem="2g", fab_text=None, shelxl_may_stop=False):
    """shelxl and takanawa on the same input, both with one thread: returns
    {program: (standard output, name.lst)}, the symmetry of the input, and the
    ties at 2 sigma of takanawa's reflections (D-53, compare.takanawa_ties).
    ShelxlStopped if shelxl does not go through, unless `shelxl_may_stop` (a run where it is to stop)."""
    workdir = Path(workdir)
    ins = insfile.read(ins_text)
    have = {k.upper() for k in ins.disp} | {e.label.upper() for e in ins.sfac_long.values()}
    if any(el.upper() not in have for el in ins.sfac):
        disp = compare.learn_disp(ins_text, hkl_text, workdir / "disp", name, mem=mem, fab_text=fab_text)
        ins_text = shelxl.with_disp(ins_text, disp)
    for program in ("shelxl", "takanawa"):
        d = workdir / program
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf", ".cif", ".fab"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins_text, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl_text, encoding="latin-1")
        if fab_text is not None:
            (d / (name + ".fab")).write_text(fab_text, encoding="latin-1")
    out = {}
    proc = shelxl.run(workdir / "shelxl", name, flags=("-t1",), mem=mem)
    out["shelxl"] = (proc.stdout, (workdir / "shelxl" / (name + ".lst")).read_text(
        encoding="latin-1"))
    if not shelxl_may_stop:
        shelxl.require_finished(out["shelxl"][1], "shelxl on %s" % name, proc)
    buf = io.StringIO()
    job.run(str(workdir / "takanawa" / name), threads=1, stream=buf)
    out["takanawa"] = (buf.getvalue(), (workdir / "takanawa" / (name + ".lst")).read_text(
        encoding="latin-1"))
    out["symmetry"] = build.crystal_symmetry(ins)
    out["ties"] = compare.takanawa_ties(ins_text, hkl_text)
    for program in ("shelxl", "takanawa"):
        fcf_path = workdir / program / (name + ".fcf")
        out[program + "_fcf"] = fcf_path.read_text(encoding="latin-1") \
            if fcf_path.exists() else ""
    return out


def format_report(report):
    lines = ["## %s" % report.name, ""]
    n_ok = sum(1 for p in report.pairs if p.layout_ok and p.values_ok is not False)
    lines.append("- %d lines paired, %d agree in layout and in the values checked"
                 % (len(report.pairs), n_ok))
    if report.missing:
        lines.append("- not written by takanawa yet: %s" % ", ".join(report.missing))
    if report.extra:
        lines.append("- written by takanawa only: %s" % ", ".join(report.extra))
    lines += ["", "| kind | shelxl | takanawa | layout | values | note |",
              "|---|---|---|---|---|---|"]
    for p in report.pairs:
        lines.append("| %s | `%s` | `%s` | %s | %s | %s |" % (
            p.kind, p.shelxl.rstrip(), p.takanawa.rstrip(),
            "yes" if p.layout_ok else "**no**",
            {True: "yes", False: "**no**", None: "-"}[p.values_ok], p.note))
    if report.table:
        ok = sum(1 for r in report.table if r.ok)
        lines += ["", "most disagreeable reflections (symmetry-equivalent index): %d rows, "
                  "%d agree in h k l and in the values" % (len(report.table), ok)]
        for r in report.table:
            if r.ok is not True:
                lines.append("- %s: shelxl %s, takanawa %s %s" % (
                    r.key, r.shelxl and r.shelxl[0], r.takanawa and r.takanawa[0], r.note))
    for r in report.unreadable:
        lines.append("- %s" % r.note)
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cif", type=Path, help="a SHELXL CIF with _shelx_res_file")
    parser.add_argument("--cycles", type=int, default=10)
    args = parser.parse_args(argv)
    d = cifref.read_deposit(args.cif)
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=args.cycles)
    with tempfile.TemporaryDirectory(prefix="listing_") as tmp:
        out = run_both(ins, d.hkl_text, tmp, args.cif.stem)
        report = check(out["shelxl"][0], out["shelxl"][1],
                       out["takanawa"][0], out["takanawa"][1], args.cif.stem,
                       symmetry=out["symmetry"], ties=out["ties"])
    print(format_report(report))
    return 1 if report.failures or report.table_failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
