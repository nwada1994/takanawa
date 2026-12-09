"""The Q peaks in the .res against shelxl's (spec §2, §8.6, §9.1; docs/findings/qpeaks.md).

What is compared (takanawa.dev.fourier_check):

- the lines after the WGHT: the REM line (`Highest difference peak`, `deepest hole`, `1-sigma level`)
  and the Q lines.  Every line of shelxl's is read and written again with takanawa's formats and has
  to come out the same; the lines after END have the same shape;
- the list: the same number of peaks in the same order, each within 0.02 A and the height tolerance
  of D-47 (0.02 e/A^3 or 2 % of shelxl's), peaks of the same printed height possibly in the other
  order (D-39), and the Q peaks that two lists of the same printed height end with possibly
  different (the ties at the cut: both programs are asked for 40 peaks and the first 20 compared).
  The whole lists (the 40 asked for) have the same number of peaks, unless KNOWN_TOTALS says otherwise.

The map has to be the same before the lists can be, and takanawa's grid is a fit of the one shelxl
chooses (grids.py): it is shelxl's in 27 of 34 structures.  So the lists are compared in two ways
from one run of each program:

- on shelxl's grid: takanawa is run again with the FMAP and GRID shelxl printed, so that only the
  map and the finding of the peaks are tested (test_list_on_shelxls_grid);
- on the grid takanawa sets (test_list_on_takanawas_grid): where it is shelxl's, the list has to be
  the same as on shelxl's grid; where it is not, the list is compared in the same way, and what is
  observed there is recorded (KNOWN_OTHER_GRID, OTHER_GRID_OFFSETS: a limit that catches regressions,
  not a pass); test_grid_is_shelxls says which grids are which.

Slow (a few minutes for 34 structures) and only where shelxl is installed:

    env/bin/python -m pytest -m slow tests/shelxl/test_qpeaks_compare.py

The structures are the 18 of tests/data/cod, with which the map was made to agree, and the 16 of
tests/data/cod/extra, which nothing was fitted to.  Lists that differ are allowed only where KNOWN
says so, with limits close to the differences seen (fourier_check.check_known_list) and the reason.
"""

import re
import sys
from pathlib import Path

import pytest
from cctbx import crystal, miller, uctbx
from cctbx.array_family import flex
import numpy as np

from takanawa import fourier, grids
from takanawa.dev import cifref, fourier_check as fc, shelxl
from takanawa.shelx import build, write_res

import probe
from qpeaks_offsets import SAME_GRID_OFFSETS, FCF_OFFSETS, AUTO_OFFSETS, OTHER_GRID_OFFSETS, REM_OFFSETS

DATA = Path(__file__).parents[1] / "data" / "cod"
COD = sorted(DATA.glob("*.cif"))
EXTRA = sorted((DATA / "extra").glob("*.cif"))
# the hold-out CODs of the rule of D-109 (docs/findings/qpeaks-near-atoms.md 2.17, 2.18, tests/data/cod/holdout29)
# whose automatic grid is shelxl's: 2023600; the other five are recorded in test_qpeaks_other_grid.py
HOLDOUT = sorted((DATA / "holdout29").glob("2023600.cif"))
CIFS = COD + EXTRA + HOLDOUT

# Inputs that takanawa refuses on purpose (the messages it prints, in its order), so that it writes no .res and
# no .fcf and there is no list of its own to compare.  COD 1569883: H6B is a riding hydrogen of a negative PART
# on the mirror (AFIX 137, U riding); step 22b accepts a riding group near a symmetry element only for AFIX 23 near
# a 2-fold axis (spec 6.2, D-99, docs/findings/negative-part.md, exti.md, swat.md).  shelxl's own output is still
# read (test_list_from_shelxls_fcf); test_the_refused_input_gets_the_error_and_no_output checks the refusal.
REFUSED = {
    "1569883": ("takanawa does not support AFIX 137 with negative PART atom H6B near symmetry m",
                "takanawa does not support riding U with negative PART atom H6B near symmetry m"),
}
COMPARED = [c for c in CIFS if c.stem not in REFUSED]

PEAKS = 40          # asked of the programs; the first COUNT are compared
COUNT = 20

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

HIGH = ("cubic or tetragonal: shelxl's map differs from ours made from its own .fcf, by 4-30 % at the "
        "axes of the group and more elsewhere (spec I-27, docs/findings/qpeaks.md section 6)")
TIES = ("peaks of 0.1-0.3 e/A^3 on a flat ridge, which take any change of the map by 0.001 e/A^3: two nodes "
        "of nearly the same height, or the vertex of the parabola put 0.02-0.06 A apart "
        "(docs/findings/qpeaks.md section 4)")
R3 = ("R-3 (cell angle 120 degrees): shelxl leaves out the weak peaks that are close to an atom, takanawa too since "
      "D-109 (d^2 < 0.3 in a cell with an angle of 110 degrees or more, docs/findings/qpeaks-near-atoms.md 2.11, 2.17); "
      "one flat peak of 0.19 e/A^3 that shelxl lists 0.52 A (d^2 0.27) from N1 is left out by D-109, and a "
      "candidate 0.07 A from it, 0.556 A (d^2 0.31) from N1, takes its place: a miss that the rule makes, not a "
      "shift of a flat peak")

# (peaks without a partner in each list, pairs in the wrong order, height, position, why):
# These are known failures, not compatibility passes.  Unmatched positions and heights
# are additionally pinned by qpeaks_offsets.py; the counts alone cannot protect them.
# (KNOWN_FCF starts from this table: the two entries of 1569783 and 1570811 hold for the .fcf map too)
KNOWN_SAME_GRID = {
    "1569783": (3, 0, 0.025, 0.017, "Fm-3m: " + HIGH),  # D-51 (decisions D47): recorded with a limit, not a pass
    "1570811": (3, 0, 0.025, 0.003, "Fd-3m: " + HIGH),  # D-51 (decisions D47): recorded with a limit, not a pass
    "2243923": (1, 0, 0.015, 0.005, R3),     # 4 unpaired before D-109 (the peaks 0.38-0.53 A from N1, O1, H112, H113)
    "2244034": (1, 0, 0.005, 0.006, TIES),   # 3 unpaired before D-109
}
# the same from shelxl's own .fcf (the map calculated here from it, on the grid it printed, with its final
# model: nothing of takanawa's refinement): the lists differ as much, so the misses are not the
# differences of the two refinements.  Where it differs from the table above, the entry is here
KNOWN_FCF = dict(KNOWN_SAME_GRID)
KNOWN_FCF.update({
    "2022811": (1, 0, 0.005, 0.006, TIES),
    "2023081": (1, 0, 0.015, 0.01, TIES),
    "1569379": (1, 0, 0.015, 0.01, TIES),
    "2244034": (1, 0, 0.005, 0.008, TIES),
    "2023244": (1, 0, 0.015, 0.008, "P4bm: " + HIGH),  # D-51 (decisions D47): recorded with a limit, not a pass
})
# the problems of the REM line that are allowed (names of the problems fourier_check.compare_rem gives).
# None left: the REM lines agree with shelxl's on its grid in all 34 structures (decisions D47, 2026-10-24)
KNOWN_REM = {}
# structures whose list on shelxl's grid does not have the number of peaks of shelxl's (the
# lists of cubic structures are short: a dozen)
SHORT_LIST = {"1569783", "1570560"}

# the numbers of Q peaks of the whole lists (PLAN 40) that differ, as (shelxl, takanawa, why); every other
# structure must have the same numbers (assert_totals).  The first COUNT of each list are the ones compared
KNOWN_TOTALS = {
    "1570811": (24, 23, "Fd-3m: the same before the review fixes (decisions D47, 2026-10-24); the 20 compared agree "
                        "within KNOWN_SAME_GRID, the peaks after them are not compared; cause not studied"),
}

# The lists on the grid takanawa sets where it is not shelxl's (the else branch of test_list_on_takanawas_grid):
# the 7 structures of KNOWN_GRID here and of test_fourier_compare.KNOWN_GRID.  Recorded to catch regressions
# in them, not a pass: on shelxl's grid these lists agree (1570811 within KNOWN_SAME_GRID, and the .fcf list of
# 1569379 within KNOWN_FCF).  The limits are the observed differences with the printing margin: height + 0.005
# e/A^3, position + printing_margin(xs) (0.0034 to 0.0050 A here), rounded up to 0.001 A.  wrong is the number
# of unpaired peaks of each list: 20 (COUNT) is the most there can be, so for 1569379 and 2023294, where no
# peak is paired, the offsets of OTHER_GRID_OFFSETS are what binds (and the height and position limits do nothing).
GRID_OTHER = ("the flat ridges move with the nodes of a grid that is not shelxl's; "
              "recorded to catch regressions, not a pass")
KNOWN_OTHER_GRID = {
    "1569231": (6, 0, 0.015, 0.023, "axis 2 in both, 28 nodes against 29; " + GRID_OTHER),
    "1569379": (20, 0, 0.005, 0.005, "layers along axis 3, shelxl's along axis 2; no peak paired; " + GRID_OTHER),
    "1569852": (19, 0, 0.015, 0.024, "layers along axis 1, shelxl's along axis 3; " + GRID_OTHER),
    "1570811": (3, 0, 0.025, 0.005, "Fd-3m: the box in shelxl starts at 0.11 on the third axis, a rule not "
                                    "found (test_fourier_compare.KNOWN_GRID); " + GRID_OTHER),
    "2023082": (17, 0, 0.025, 0.020, "layers along axis 2, shelxl's along axis 1; " + GRID_OTHER),
    "2023294": (20, 0, 0.005, 0.004, "layers along axis 1, shelxl's along axis 3; no peak paired; " + GRID_OTHER),
    "2244157": (19, 0, 0.025, 0.021, "Pnnm: shelxl takes the layers along c, takanawa along b "
                                    "(test_fourier_compare.KNOWN_GRID); " + GRID_OTHER),
}

# the automatic grid takanawa sets where it is not shelxl's, with the grid shelxl prints (both as
# Grid.printed() gives them: axis, starts and increments times 100, nodes); fixed, so that a change of
# the rule is seen: take the entry out when it agrees.  The grids of tests/data/cod are in
# test_fourier_compare.py
KNOWN_GRID = {
    "2023294": ((3, (-1.724, -2.0, -2.0), (1.724, 2.0, 2.0), (32, 53, 53)),
                (1, (-1.786, -2.0, -2.0), (1.786, 2.0, 2.0), (31, 53, 53))),
    "1569852": ((3, (-1.852, -2.0, -2.0), (1.852, 2.0, 2.0), (30, 53, 53)),
                (1, (-1.613, -2.0, -2.0), (1.613, 2.0, 2.0), (34, 53, 53))),
    "1569379": ((2, (-5.0, -1.0, -1.0), (5.0, 1.0, 1.0), (23, 53, 53)),
                (3, (-0.758, -2.0, -2.0), (0.758, 2.0, 2.0), (36, 53, 53))),
    "1569231": ((2, (-0.962, -2.0, -2.0), (0.962, 2.0, 2.0), (29, 53, 53)),
                (2, (-1.0, -2.0, -2.0), (1.0, 2.0, 2.0), (28, 53, 53))),
    "2023082": ((1, (-2.778, -1.0, -2.0), (2.778, 1.0, 2.0), (39, 53, 53)),
                (2, (-1.316, -2.0, -2.0), (1.316, 2.0, 2.0), (41, 53, 53))),
}

_RUNS = {}


class Run:
    """One run of both programs on a structure, and takanawa again on shelxl's grid."""

    def __init__(self, out, xs, on_grid):
        self.out, self.xs, self.on_grid = out, xs, on_grid

    @property
    def shelxl_peaks(self):
        return fc.q_lines(self.out["shelxl_res"])


def _run(cif, tmp_path_factory):
    key = cif.stem
    if key not in _RUNS:
        d = cifref.read_deposit(cif)
        ins = fc.prepared(d.res_text, peaks=PEAKS)
        wd = tmp_path_factory.mktemp(key)
        rows, xs, out = fc.run(ins, d.hkl_text, wd, key)
        instructions = fc.grid_instructions(out["shelxl"][1])
        shelxl_ins = (wd / "shelxl" / (key + ".ins")).read_text(encoding="latin-1")
        on_grid = fc.run_takanawa(fc.with_grid(shelxl_ins, instructions), d.hkl_text,
                                  wd / "takanawa_grid", key) if instructions else None
        _RUNS[key] = Run(out, xs, on_grid)
    return _RUNS[key]


def _grid_is_shelxls(run):
    want = fc.printed_grid(run.out["shelxl"][1])
    got = grids.automatic_grid(run.xs.space_group(), run.xs.unit_cell(),
                               fc.data_resolution(run.out["takanawa_fcf"]))
    return want, got, fc.same_grid(want, got)


def _unexpected_rem(problems, key):
    allowed = KNOWN_REM.get(key, ())
    return [p for p in problems if p.split(":")[0] not in allowed]


# ---------------------------------------------------------------- the lists

def known_position(table, stem):
    """The largest position difference the KNOWN entry of `stem` allows (None if it has none): it
    bounds the peaks without a partner too, where it is smaller than the printing margin."""
    entry = table.get(stem)
    return None if entry is None else entry[3]


def assert_totals(stem, shelxl_peaks, takanawa_peaks):
    """The numbers of peaks that the two whole lists have, before the first COUNT are taken for the
    comparison (the peaks after them settle only the ties at the cut): the same, or as KNOWN_TOTALS
    has them, and at least COUNT unless the structure is in SHORT_LIST.  A list that is shorter than
    shelxl's fails here even when the first COUNT agree."""
    if stem in KNOWN_TOTALS:
        assert (len(shelxl_peaks), len(takanawa_peaks)) == KNOWN_TOTALS[stem][:2], \
            "%s: %d Q peaks of shelxl, %d of takanawa; KNOWN_TOTALS has %d and %d" % (
                stem, len(shelxl_peaks), len(takanawa_peaks), *KNOWN_TOTALS[stem][:2])
    else:
        assert len(shelxl_peaks) == len(takanawa_peaks), \
            "%s: %d Q peaks of shelxl, %d of takanawa" % (stem, len(shelxl_peaks), len(takanawa_peaks))
    if stem not in SHORT_LIST:
        assert min(len(shelxl_peaks), len(takanawa_peaks)) >= COUNT, \
            "%s: %d Q peaks listed, %d are asked for in the comparison" % (
                stem, min(len(shelxl_peaks), len(takanawa_peaks)), COUNT)


@pytest.mark.slow
@pytest.mark.parametrize("cif", COMPARED, ids=[c.stem for c in COMPARED])
def test_list_on_shelxls_grid(cif, tmp_path_factory):
    run = _run(cif, tmp_path_factory)
    assert run.on_grid is not None, "shelxl printed no grid"
    res = run.on_grid["takanawa_res"]
    mine = fc.q_lines(res)
    result = fc.compare_peak_lists(run.shelxl_peaks, mine, run.xs, count=COUNT)
    print(fc.format_list(cif.stem, result))
    assert fc.check_known_list(KNOWN_SAME_GRID, cif.stem, result) == [], fc.format_list(cif.stem, result)
    assert fc.check_known_peak_offsets(SAME_GRID_OFFSETS, cif.stem, result, run.xs,
                                       position=known_position(KNOWN_SAME_GRID, cif.stem)) == [], fc.format_list(cif.stem, result)
    assert_totals(cif.stem, run.shelxl_peaks, mine)
    problems = fc.compare_rem(run.out["shelxl_res"], res)
    assert _unexpected_rem(problems, cif.stem) == [], problems
    assert fc.check_known_rem_offsets(REM_OFFSETS, cif.stem, run.out["shelxl_res"], res) == []


@pytest.mark.slow
@pytest.mark.parametrize("cif", CIFS, ids=[c.stem for c in CIFS])
def test_list_from_shelxls_fcf(cif, tmp_path_factory):
    """The Q peaks of the map made from shelxl's own .fcf (docs/findings/qpeaks.md section 4): it tests the
    finding of the peaks, the weights and the twist of the map without takanawa's refinement."""
    run = _run(cif, tmp_path_factory)
    grid = fc.printed_grid(run.out["shelxl"][1])
    ours = fc.FcfMap(run.out["shelxl_fcf"], run.xs, grid, fc.operators_of(run.out["shelxl_res"])).peaks(PEAKS)
    result = fc.compare_peak_lists(run.shelxl_peaks, ours, run.xs, count=COUNT)
    assert fc.check_known_list(KNOWN_FCF, cif.stem, result) == [], fc.format_list(cif.stem, result)
    assert fc.check_known_peak_offsets(FCF_OFFSETS, cif.stem, result, run.xs,
                                       position=known_position(KNOWN_FCF, cif.stem)) == [], fc.format_list(cif.stem, result)
    assert_totals(cif.stem, run.shelxl_peaks, ours)


@pytest.mark.slow
@pytest.mark.parametrize("cif", COMPARED, ids=[c.stem for c in COMPARED])
def test_list_on_takanawas_grid(cif, tmp_path_factory):
    run = _run(cif, tmp_path_factory)
    _, _, same = _grid_is_shelxls(run)
    mine = fc.q_lines(run.out["takanawa_res"])
    result = fc.compare_peak_lists(run.shelxl_peaks, mine, run.xs, count=COUNT)
    assert_totals(cif.stem, run.shelxl_peaks, mine)
    if same:
        # the grid is shelxl's (to the printed decimals): the list is as good as on the grid shelxl
        # printed, with the same limits (the order of peaks of one height and the nodes of a flat
        # ridge change with the last decimals of the grid)
        assert fc.check_known_list(KNOWN_SAME_GRID, cif.stem, result) == [], fc.format_list(cif.stem, result)
        assert fc.check_known_peak_offsets(AUTO_OFFSETS, cif.stem, result, run.xs,
                                           position=known_position(KNOWN_SAME_GRID, cif.stem)) == [], fc.format_list(cif.stem, result)
    else:
        # another grid: the lists differ, as the flat ridges move with the nodes.  What is observed is
        # recorded (KNOWN_OTHER_GRID, OTHER_GRID_OFFSETS) and may not grow: a regression check, not a pass
        assert fc.check_known_list(KNOWN_OTHER_GRID, cif.stem, result) == [], fc.format_list(cif.stem, result)
        assert fc.check_known_peak_offsets(OTHER_GRID_OFFSETS, cif.stem, result, run.xs,
                                           position=known_position(KNOWN_OTHER_GRID, cif.stem)) == [], fc.format_list(cif.stem, result)


@pytest.mark.slow
@pytest.mark.parametrize("cif", [c for c in EXTRA + HOLDOUT if c.stem not in REFUSED],
                         ids=[c.stem for c in EXTRA + HOLDOUT if c.stem not in REFUSED])
def test_grid_is_shelxls_for_the_second_set(cif, tmp_path_factory):
    run = _run(cif, tmp_path_factory)
    want, got, same = _grid_is_shelxls(run)
    if cif.stem in KNOWN_GRID:
        want_printed, got_printed = KNOWN_GRID[cif.stem]
        assert not same, "%s now has shelxl's grid: take it out of KNOWN_GRID" % cif.stem
        assert _close(want.printed(), want_printed), "shelxl now prints %s" % (want.printed(),)
        assert _close(got.printed(), got_printed), "takanawa's grid changed: %s" % (got.printed(),)
    else:
        assert same, (want.printed(), got.printed())


@pytest.mark.slow
@pytest.mark.parametrize("cif", HOLDOUT, ids=[c.stem for c in HOLDOUT])
def test_d109_removes_a_peak_shelxl_does_not_list_and_loses_none_in_the_obtuse_holdout_cell(cif, tmp_path_factory):
    """COD 2023600 (P1n1, beta 115.7 degrees; findings 2.18): of shelxl's first COUNT peaks none is within d^2 < 0.3 A^2
    of an atom, takanawa's list on the map of shelxl's .fcf has one peak (0.13 e/A^3, 0.485 A from H9) with the rule
    before D-109 that shelxl does not list and D-109 leaves out, and no peak of shelxl's list is lost."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
    import probe_qpeaks_near_atoms_account as account
    run = _run(cif, tmp_path_factory)
    assert max(run.xs.unit_cell().parameters()[3:]) >= fourier.OBTUSE_ANGLE
    assert [q.name for q in run.shelxl_peaks[:COUNT]
            if fourier.nearest_atom(q.frac, run.xs)[0] ** 2 < 0.3] == []
    ms = fc.FcfMap(run.out["shelxl_fcf"], run.xs, fc.printed_grid(run.out["shelxl"][1]),
                   fc.operators_of(run.out["shelxl_res"]))
    with account.rule("old"):
        old = ms.peaks(PEAKS)
    with account.rule("d109"):
        new = ms.peaks(PEAKS)
    a = account.account(run.shelxl_peaks, old, new, run.xs, COUNT)
    assert (len(a["removed_correctly"]), len(a["lost"])) == (1, 0), account.describe(a)


def _close(a, b):
    if (a[0], a[3]) != (b[0], b[3]):
        return False
    flat = lambda g: [v for part in g[1:3] for v in part]
    return all(abs(x - y) <= 0.0015 for x, y in zip(flat(a), flat(b)))


# ---------------------------------------------------------------- the lines themselves

QLINE = re.compile(r"Q\d+\s")


def tail_shape(res_text):
    """The kinds of the lines after END: the next WGHT, the REM line, a run of Q lines; anything
    else (the empty lines, the blanks of END and of the line before WGHT) as it is."""
    tail = res_text.split("\nEND", 1)[1].split("\n")[1:]
    shape = []
    skipping = False
    for line in tail:
        # the suggestions of HTAB that shelxl writes before the peaks (output only, spec §3) are not ours
        if line.startswith("REM Instructions for potential hydrogen bonds"):
            skipping = True
        if skipping:
            skipping = bool(line.strip())
            continue
        kind = ("WGHT" if line.startswith("WGHT") else "REM peak" if line.startswith("REM Highest")
                else "Q" if QLINE.match(line) else line)
        if kind != "Q" or not shape or shape[-1] != "Q":
            shape.append(kind)
    return shape


def read_back(res_text):
    """shelxl's REM line and Q lines written again with takanawa's formats: the lines that
    differ from shelxl's (as pairs)."""
    different = []
    for line in res_text.splitlines():
        if line.startswith("REM Highest"):
            r = fc.rem_peak(line)
            mine = write_res.rem_peak_line(*r) if r[0] is not None else write_res.rem_peak_line(None, None, 0.0)
        elif QLINE.match(line) and len(line.split()) >= 8:
            w = line.split()
            mine = write_res.q_peak_line(int(w[0][1:]), tuple(float(x) for x in w[2:5]),
                                         float(w[5]) - 10.0, float(w[7]))
        else:
            continue
        if mine != line:
            different.append((line, mine))
    return different


@pytest.mark.slow
@pytest.mark.parametrize("cif", COMPARED, ids=[c.stem for c in COMPARED])
def test_the_lines_are_shelxls_in_form_and_place(cif, tmp_path_factory):
    run = _run(cif, tmp_path_factory)
    shelxl_res = run.out["shelxl_res"]
    assert fc.q_lines(shelxl_res), "no Q peaks in shelxl's .res"
    assert read_back(shelxl_res) == []
    mine = run.on_grid["takanawa_res"]
    assert read_back(mine) == []
    assert tail_shape(mine) == tail_shape(shelxl_res)
    # the peaks keep their number and shelxl's sof of a special position: 10 + 1/(order of the site symmetry)
    for k, q in enumerate(fc.q_lines(mine), 1):
        assert q.name == "Q%d" % k


@pytest.mark.slow
@pytest.mark.parametrize("cif", [c for c in CIFS if c.stem in REFUSED],
                         ids=[c.stem for c in CIFS if c.stem in REFUSED])
def test_the_refused_input_gets_the_error_and_no_output(cif, tmp_path_factory):
    """takanawa stops at the input with the messages of REFUSED, writes no .res and no .fcf (the .lst has the
    messages), while shelxl refines the same input and lists its Q peaks."""
    run = _run(cif, tmp_path_factory)
    stdout, lst = run.out["takanawa"]
    for message in REFUSED[cif.stem]:
        assert " ** %s **" % message in stdout, stdout
        assert " ** %s **" % message in lst
    assert run.out["takanawa_res"].strip() == ""
    assert run.out["takanawa_fcf"].strip() == ""
    assert len(fc.q_lines(run.out["shelxl_res"])) >= COUNT, "shelxl lists no Q peaks: nothing to refuse for"


# ---------------------------------------------------------------- made-up input, fast

def strong_probe(extra, omit="C1 ", dummy=None, tmp=None, name="p", fvar=None):
    """The probe without C1 (its density is a peak of 8 e/A^3 in the map; L.S. 0 so that the models
    are the same), `extra` instructions for the map, and a dummy atom `dummy` = (x, y, z) of occupancy
    0.00001 where the peak is not (it counts as an atom).  `fvar` is the osf of the input."""
    ins = shelxl.edited(probe.ins_text(ls_cycles=0), drop={"FMAP", "PLAN", "GRID"}, add=list(extra))
    ins = "\n".join(l for l in ins.split("\n") if not l.startswith(omit))
    if dummy is not None:
        ins = ins.replace("PART 1\n", "XD 1 %.5f %.5f %.5f 10.00001 0.05\nPART 1\n" % dummy, 1)
    if fvar is not None:
        ins = ins.replace("FVAR 1.0 0.6", "FVAR %s 0.6" % fvar)
    hkl = probe.hkl_text(probe.ins_text(ls_cycles=10))
    return fc.run(ins, hkl, tmp, name)


def lists(out, count=None):
    xs = build.build(out["shelxl_res"]).xray_structure
    return fc.compare_peak_lists(fc.q_lines(out["shelxl_res"]), fc.q_lines(out["takanawa_res"]), xs, count=count)


def test_probe_signed_list_has_the_holes_as_shelxl_has_them(tmp_path):
    """FMAP -2: the list is of the size of the heights, holes (negative) among the peaks."""
    rows, xs, out = strong_probe(["FMAP -2", "PLAN 20"], tmp=tmp_path)
    mine = fc.q_lines(out["takanawa_res"])
    assert any(q.height < 0 for q in mine)
    result = lists(out)
    assert result.ok, fc.format_list("probe -2", result)
    assert fc.compare_rem(out["shelxl_res"], out["takanawa_res"]) == []
    assert read_back(out["takanawa_res"]) == [] and tail_shape(out["takanawa_res"]) == tail_shape(out["shelxl_res"])


def test_probe_unsigned_list_has_no_holes(tmp_path):
    rows, xs, out = strong_probe(["FMAP 2", "PLAN 40"], tmp=tmp_path)
    assert all(q.height > 0 for q in fc.q_lines(out["takanawa_res"]))
    assert len(fc.q_lines(out["takanawa_res"])) == len(fc.q_lines(out["shelxl_res"])) == 40
    # the first 20 agree but for ties of nodes of a flat ridge (docs/findings/qpeaks.md section 4)
    result = lists(out, count=20)
    assert result.n_wrong <= 2 and not result.misordered, fc.format_list("probe 2", result)
    assert fc.compare_rem(out["shelxl_res"], out["takanawa_res"]) == []


@pytest.mark.parametrize("plan, n", [("PLAN 3", 3), ("PLAN -5", 5), ("PLAN 0", 20), ("PLAN", 20), ("", 20)])
def test_probe_number_of_peaks_is_planned_as_shelxl_does(tmp_path, plan, n):
    rows, xs, out = strong_probe(["FMAP 2"] + ([plan] if plan else []), tmp=tmp_path)
    assert len(fc.q_lines(out["shelxl_res"])) == len(fc.q_lines(out["takanawa_res"])) == n
    # the strongest peaks, those of at least 0.9 e/A^3 here, are the same and in the same order
    result = lists(out, count=3)
    assert result.ok, fc.format_list(plan, result)


def test_probe_with_an_explicit_grid(tmp_path):
    rows, xs, out = strong_probe(["FMAP 2 3 38", "GRID -1.429 -2 -2 1.429 2 2", "PLAN 10"], tmp=tmp_path)
    result = lists(out)
    assert result.n_wrong <= 2 and len(fc.q_lines(out["takanawa_res"])) == 10, fc.format_list("grid", result)
    assert fc.compare_rem(out["shelxl_res"], out["takanawa_res"]) == []


@pytest.mark.parametrize("fvar", ["0.30", "0.45", "0.6"])
def test_probe_map_at_l_s_0_with_an_osf_is_made_on_the_scale_of_one_pass(tmp_path, fvar):
    """L.S. 0 with an osf that is not 1.0: shelxl's Fo' is on the scale of one least-squares pass at it (the
    .fcf scale, docs/findings/ls0-and-sigma0.md section 2.2).  The probe lacks C1, whose peak of 8 e/A^3 depends on
    the scale by 1 % over these osf: the REM line and the strongest peaks agree to the printed three decimals."""
    rows, xs, out = strong_probe(["FMAP 2", "PLAN 5"], fvar=fvar, tmp=tmp_path)
    shelxl_rem, mine = fc.rem_peak(out["shelxl_res"]), fc.rem_peak(out["takanawa_res"])
    assert all(abs(a - b) <= 0.0011 for a, b in zip(shelxl_rem, mine)), (shelxl_rem, mine)
    assert [q.height for q in fc.q_lines(out["shelxl_res"])[:3]] == [q.height for q in fc.q_lines(out["takanawa_res"])[:3]]


@pytest.mark.parametrize("distance, listed", [(0.30, False), (0.33, True), (0.36, True), (0.50, True)])
def test_a_peak_closer_than_sqrt_0_1_to_an_atom_is_left_out_as_shelxl_leaves_it_out(tmp_path, distance, listed):
    """A dummy atom `distance` away from the 8 e/A^3 peak of the omitted C1 (0.1, 0.2, 0.12), along x.  shelxl
    leaves the peak out of the Q peaks (not out of the Highest peak line) when it is within sqrt(0.1) = 0.316 A
    of an atom, takanawa too (docs/findings/qpeaks.md section 2)."""
    dummy = probe._offset(uctbx.unit_cell(probe.CELL), (0.1018, 0.2004, 0.1196), (distance, 0.0, 0.0))
    rows, xs, out = strong_probe(["FMAP 2", "PLAN 5"], dummy=dummy, tmp=tmp_path)
    for res in (out["shelxl_res"], out["takanawa_res"]):
        heights = [q.height for q in fc.q_lines(res)]
        assert (max(heights) > 5.0) is listed, (distance, heights)
        assert fc.rem_peak(res)[0] > 8.0           # the REM line has the peak whatever the atoms
        if distance == 0.33:
            peak = max(fc.q_lines(res), key=lambda p: p.height)
            nearest = fourier.nearest_atom(peak.frac, build.build(res).xray_structure)
            assert nearest[1] == "XD" and nearest[0] == pytest.approx(0.33, abs=0.002)
            assert nearest[0] ** 2 > fourier.MIN_ATOM_DISTANCE_SQ
    assert lists(out, count=3).ok


@pytest.mark.parametrize("nl", [1, 2, -1, -2, 3, 4, -3])
def test_few_layers_have_the_stars_of_shelxl_in_the_res(nl, tmp_path):
    """FMAP 2 3 nl with GRID 0 0 0 2 2 2: with one or two layers there is no node that has a neighbour on every side
    and shelxl writes REM Highest difference peak*******,  deepest hole*******,  1-sigma level  0.000 and no
    Q peaks (docs/findings/fourier.md section 2.10); from three layers on it writes the peaks."""
    ins = shelxl.edited(probe.ins_text(ls_cycles=0), drop={"FMAP", "PLAN", "GRID"},
                        add=["PLAN 20", "FMAP 2 3 %d" % nl, "GRID 0 0 0 2 2 2"])
    rows, xs, out = fc.run(ins, probe.hkl_text(ins), tmp_path, "few")
    for program in ("shelxl_res", "takanawa_res"):
        res = out[program]
        if abs(nl) < 3:
            assert fc.q_lines(res) == []
            assert "REM Highest difference peak*******,  deepest hole*******,  1-sigma level  0.000" in res
        else:
            assert len(fc.q_lines(res)) == 20
    assert tail_shape(out["takanawa_res"]) == tail_shape(out["shelxl_res"])
    if abs(nl) >= 3:
        result = lists(out)
        assert result.ok, fc.format_list("few layers", result)


@pytest.mark.slow
@pytest.mark.parametrize("symbol, seed", [("P 1", 20261019), ("P 1 21/c 1", 20261020),
                                         ("P 21 21 21", 20261021)])
def test_the_q_list_agrees_on_fresh_synthetic_structures(symbol, seed, tmp_path):
    """Fresh seeds were not used to choose the rules of the Q list."""
    import groups_synth
    ins, hkl = groups_synth.case(symbol, seed)
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl)
    shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    res = (tmp_path / "x.res").read_text(encoding="latin-1")
    xs = build.build(res).xray_structure
    grid = fc.printed_grid((tmp_path / "x.lst").read_text(encoding="latin-1"))
    mine = fc.FcfMap((tmp_path / "x.fcf").read_text(encoding="latin-1"), xs, grid,
                     fc.operators_of(res)).peaks(20)
    result = fc.compare_peak_lists(fc.q_lines(res), mine, xs)
    assert result.ok and result.n_shelxl == 20, fc.format_list(symbol, result)


@pytest.mark.slow
@pytest.mark.parametrize("separation, actual_distance, count", [(0.325, 0.3150, 1), (0.326, 0.3177, 2)])
def test_two_gaussian_peaks_bracket_shelxls_merging_distance(separation, actual_distance, count, tmp_path):
    """Synthetic constant SFAC and analytic map coefficients, with no internal tables."""
    import io
    cs = crystal.symmetry(unit_cell=(3, 3, 3, 90, 90, 90), space_group_symbol="P 1")
    ms = miller.build_set(cs, anomalous_flag=False, d_min=0.12)
    h = np.asarray(ms.indices(), dtype=float)
    first = np.array((0.2, 0.2, 0.2))
    second = first + (separation / 3, 0, 0)
    gaussian = np.exp(-2 * np.pi ** 2 * 0.03 ** 2 * np.asarray(ms.d_star_sq().data()))
    delta = 0.05 * gaussian * (np.cos(2 * np.pi * h @ first) + 0.8 * np.cos(2 * np.pi * h @ second))
    data = miller.array(ms, flex.double((100 + delta) ** 2), flex.double(ms.size(), 0.01))
    data.set_observation_type_xray_intensity()
    hkl = io.StringIO()
    data.export_as_shelx_hklf(file_object=hkl, normalise_if_format_overflow=False)
    ins = ("TITL Gaussian map peak pair\nCELL 0.71073 3 3 3 90 90 90\n"
           "ZERR 1 0.001 0.001 0.001 0 0 0\nLATT -1\n"
           "SFAC C 100 0 0 0 0 0 0 0 0 0 0 0 0.7 12\nUNIT 1\n"
           "L.S. 0\nWGHT 0 0\nFVAR 1\nC1 1 0 0 0 11 10\n"
           "FMAP 2 3 53\nGRID 0 0 0 1 1 1\nPLAN 10\nHKLF 4\nEND\n")
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text(hkl.getvalue())
    completed = shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    res = (tmp_path / "x.res").read_text(encoding="latin-1")
    # Only geometry comes from build: the unsupported long SFAC is used by shelxl alone.
    geometry = build.build(ins.replace("SFAC C 100 0 0 0 0 0 0 0 0 0 0 0 0.7 12", "SFAC C"))
    grid = fourier.settings(geometry.ins).explicit
    m = fc.FcfMap((tmp_path / "x.fcf").read_text(encoding="latin-1"), geometry.xray_structure, grid)
    candidates = [fourier._refine(m.values, grid, tuple(node), 1)
                  for node in fourier.local_maxima(m.values, 18)]
    strong = [p for p in candidates if p.height > 1]
    assert len(strong) == 2
    distance = geometry.xray_structure.unit_cell().distance(strong[0].frac, strong[1].frac)
    assert distance == pytest.approx(actual_distance, abs=0.0006)
    # These completed zero-WGHT controls omit END despite having it in the input.
    # Permit that boundary only after checking the run and its complete map output.
    listing = (tmp_path / "x.lst").read_text(encoding="latin-1")
    assert completed.returncode == 0
    assert "finished at" in listing and "Total elapsed time:" in listing
    assert set(fc.parse(listing)) == {"Highest peak", "Deepest hole"}
    assert fc.rem_peak(res) is not None
    reported = fc.q_lines(res, allow_missing_end=True)
    assert [q.name for q in reported] == ["Q%d" % n for n in range(1, 11)]
    want = [q for q in reported if q.height > 1]
    mine = [q for q in m.peaks(10) if q.height > 1]
    assert len(want) == len(mine) == count
    assert fc.compare_peak_lists(want, mine, geometry.xray_structure).ok
