"""Q peak lists where takanawa's automatic grid is not shelxl's, recorded with limits (step 29,
docs/findings/qpeaks-near-atoms.md section 1; spec §8.6, D-51 form, D-109).

Of the 137 automatic grids that shelxl's listings of earlier runs show, 35 are not takanawa's (D-108).  On
another grid the weak, flat peaks (0.1-0.4 e/A^3) of a map move by 0.02-0.1 A and the lists of the two programs do
not pair at 0.02 A (spec §2).  That is not a pass.  The lists of the inputs that can be made again are recorded
here as test_qpeaks_compare.KNOWN_OTHER_GRID records them: what is observed (the peaks without a partner, the
largest differences of the paired ones, the offset of each peak of takanawa without a partner from the nearest
peak of shelxl, and the pairing at a coarse 0.2 A) plus the printing margin, so that a change that widens the
difference fails.  The records are tests/shelxl/qpeaks_other_grid_records.py, written by
scripts/dev/probe_qpeaks_other_grid.py --record.

The inputs: three deposits of tests/data/cod/stage4 and eleven synthetic inputs (tests/shelxl/fourier_synth.py,
groups_synth.py), 14 of the 23 of the 35 that can be made again, COD 2237875 (Cc), whose grid is shelxl's and
whose list differs by one flat peak (findings section 3), and five of the six hold-out CODs of the rule of D-109
(tests/data/cod/holdout29, findings 2.17 and 2.18) whose automatic grid is not shelxl's (the sixth, 2023600, has
shelxl's grid and is in test_qpeaks_compare.py).  Where an input now has shelxl's grid, take it out of RECORDS.

For the hold-out CODs the premise and the effect of D-109 are fixed too (test_shelxls_list_..., test_d109_...).

    env/bin/python -m pytest -m slow tests/shelxl/test_qpeaks_other_grid.py
"""

import sys
from pathlib import Path

import pytest

from takanawa.dev import fourier_check as fc, shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
import probe_qpeaks_other_grid as po                                      # noqa: E402
import probe_qpeaks_near_atoms_account as po_account                      # noqa: E402

from qpeaks_other_grid_records import RECORDS                             # noqa: E402

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

COUNT = 20
WHY = "the flat ridges move with the nodes of a grid that is not shelxl's; recorded to catch regressions, not a pass"
_RUNS = {}


def _close(a, b):
    if (a[0], a[3]) != (b[0], b[3]):
        return False
    flat = lambda g: [v for part in g[1:3] for v in part]
    return all(abs(x - y) <= 0.0015 for x, y in zip(flat(a), flat(b)))


def _run(name, tmp_path_factory):
    if name not in _RUNS:
        ins, hkl = po.build_input(name)
        rec = RECORDS[name]
        assert (po.digest(ins), po.digest(hkl)) == (rec["ins"], rec["hkl"]), \
            "%s: the input made is not the one recorded (regenerate with probe_qpeaks_other_grid.py)" % name
        _RUNS[name] = fc.run(ins, hkl, tmp_path_factory.mktemp(po.slug(name)), "t")
    return _RUNS[name]


@pytest.mark.parametrize("name", list(RECORDS), ids=lambda n: po.slug(n))
def test_the_grids_are_the_recorded_ones(name, tmp_path_factory):
    rows, xs, out = _run(name, tmp_path_factory)
    rec = RECORDS[name]
    want, got = fc.printed_grid(out["shelxl"][1]), fc.printed_grid(out["takanawa"][1])
    now = fc.same_grid(want, got)
    assert now is rec["same_grid"], (
        "%s: takanawa's grid is %s shelxl's, recorded as %s (take it out of RECORDS if it agrees)"
        % (name, "now the same as" if now else "no longer the same as", "the same" if rec["same_grid"] else "not the same"))
    assert _close(want.printed(), rec["grid_shelxl"]), want.printed()
    assert _close(got.printed(), rec["grid_takanawa"]), got.printed()


@pytest.mark.parametrize("name", list(RECORDS), ids=lambda n: po.slug(n))
def test_the_q_lists_stay_within_the_recorded_limits(name, tmp_path_factory):
    """Where no peak pairs at 0.02 A (0/20: the synthetic Pna2_1, P12/m1, Pnma and R3:H) the limits of the heights
    and positions of the paired peaks bind nothing, and what holds the record is the offsets of the peaks
    without a partner (check_known_peak_offsets, with the numbers of the unpaired peaks and the coarse pairing at
    0.2 A); the same as KNOWN_OTHER_GRID of test_qpeaks_compare.py for 1569379 and 2023294."""
    rows, xs, out = _run(name, tmp_path_factory)
    rec = RECORDS[name]
    shelxl_peaks, mine = fc.q_lines(out["shelxl_res"]), fc.q_lines(out["takanawa_res"])
    assert (len(shelxl_peaks), len(mine)) == rec["totals"], (len(shelxl_peaks), len(mine))
    result = fc.compare_peak_lists(shelxl_peaks, mine, xs, count=COUNT)
    # a record without a limit (None) is a list that agrees with shelxl's: nothing may differ
    wrong, misordered, height, position = rec["limit"] or (0, 0, 0.0, 0.0)
    known = {name: (wrong, misordered, height, position, WHY)} if rec["limit"] else {}
    assert fc.check_known_list(known, name, result) == [], fc.format_list(name, result)
    assert fc.check_known_peak_offsets({name: rec["offsets"]}, name, result, xs, position=position) == [], \
        fc.format_list(name, result)
    # a coarse look at the same lists: the peaks without a partner at 0.02 A are bounded by how far they are
    # from the other list's peaks at 0.2 A (the offsets above bound each of them; this is the summary)
    paired, d_position, d_height = rec["coarse"]
    coarse = fc.compare_peak_lists(shelxl_peaks, mine, xs, position_tolerance=0.2, count=COUNT)
    assert len(coarse.pairs) >= paired, "%d peaks pair at 0.2 A, %d recorded" % (len(coarse.pairs), paired)
    assert coarse.max_d_position <= d_position + fc.printing_margin(xs) + 1e-9, coarse.max_d_position
    assert coarse.max_d_height <= d_height + 0.005 + 1e-9, coarse.max_d_height


@pytest.mark.parametrize("name", list(RECORDS), ids=lambda n: po.slug(n))
def test_the_list_from_shelxls_own_fcf_on_shelxls_grid_agrees_where_the_grid_was_the_difference(name, tmp_path_factory):
    """The map made from shelxl's .fcf on the grid shelxl printed (nothing of takanawa's refinement or grid enters)
    gives shelxl's 20 peaks to the printed digits, but for the inputs recorded with `fcf`: the difference of
    the lists above is the grid.  The seven inputs recorded with `fcf` differ by one flat peak each, all in cells
    with an angle of 112 degrees or more, none of them within d^2 < 0.3 of an atom (so D-109 does not decide it):

    - COD 2023221: a peak of 0.43 e/A^3, 1.0 A from Cl2, that shelxl does not list (0.476 A from shelxl's Q8);
    - the synthetic R3:H: a peak of 0.56 e/A^3, 1.9 A from N1, that shelxl does not list (0.442 A from Q11);
    - the hold-out CODs 2023450, 2023464, 2023575 of D-109: a flat peak, 0.7-1.1 A from an atom, that shelxl does
      not list (0.377, 0.543, 0.505 A, d^2 0.14-0.29, from a higher peak of shelxl's list);
    - the hold-out CODs 2023475, 2023477: a peak of shelxl's and one of takanawa's that are 0.041 A and 0.055 A apart.

    Noticed after the hold-out results were seen, not a rule that was tested: takanawa merges peaks closer than
    d^2 0.1 (fourier.MERGE_DISTANCE) and shelxl seems to merge them below d^2 0.3 in these cells.  The owner decided
    (2026-11-15) to record that and not to change MERGE_DISTANCE; the limits fix what is observed, not that it is right."""
    rows, xs, out = _run(name, tmp_path_factory)
    rec = RECORDS[name]["fcf"]
    grid = fc.printed_grid(out["shelxl"][1])
    ours = fc.FcfMap(out["shelxl_fcf"], xs, grid, fc.operators_of(out["shelxl_res"])).peaks(po.PEAKS)
    result = fc.compare_peak_lists(fc.q_lines(out["shelxl_res"]), ours, xs, count=COUNT)
    if rec is None:
        assert result.ok, fc.format_list(name, result)
        return
    wrong, misordered, height, position = rec["limit"]
    known = {name: (wrong, misordered, height, position, "peaks of the list of the map that shelxl does not list")}
    assert fc.check_known_list(known, name, result) == [], fc.format_list(name, result)
    assert fc.check_known_peak_offsets({name: rec["offsets"]}, name, result, xs, position=position) == [], \
        fc.format_list(name, result)


# The hold-out CODs of the rule of D-109 (findings 2.17, 2.18): (peaks that D-109 leaves out and shelxl does not list,
# peaks of shelxl's list that D-109 loses) on the map of shelxl's own .fcf on shelxl's grid, first COUNT peaks, against
# the rule before D-109 (d^2 < 0.1 in every cell).  Observed, not tuned: the rule and the inputs were not changed
# by what was seen.  (0, 0) for 2023475 and 2023575: nothing there to leave out (the list of the rule before D-109 has
# no peak within d^2 < 0.3 of an atom), so they only show that D-109 does no harm; D-109 acts on the other three.
D109_HOLDOUT = {"cod:2023450": (3, 0), "cod:2023464": (2, 0), "cod:2023475": (0, 0), "cod:2023477": (1, 0),
                "cod:2023575": (0, 0)}


@pytest.mark.parametrize("name", list(D109_HOLDOUT), ids=lambda n: po.slug(n))
def test_shelxls_list_has_no_peak_within_d2_0_3_of_an_atom_in_the_obtuse_holdout_cells(name, tmp_path_factory):
    """The premise of D-109 on a hold-out input: of shelxl's first COUNT peaks none is within d^2 < 0.3 A^2 of an
    atom (this cell has an angle of 112-124 degrees), and takanawa's list has none either."""
    from takanawa import fourier
    rows, xs, out = _run(name, tmp_path_factory)
    assert max(xs.unit_cell().parameters()[3:]) >= fourier.OBTUSE_ANGLE
    for who, text in (("shelxl", out["shelxl_res"]), ("takanawa", out["takanawa_res"])):
        near = [(q.name, round(d, 3)) for q in fc.q_lines(text)[:COUNT]
                for d, _ in [fourier.nearest_atom(q.frac, xs)] if d * d < 0.3]
        assert near == [], "%s lists %s within d^2 < 0.3 of an atom" % (who, near)


@pytest.mark.parametrize("name", list(D109_HOLDOUT), ids=lambda n: po.slug(n))
def test_d109_removes_peaks_shelxl_does_not_list_and_loses_none_in_the_obtuse_holdout_cells(name, tmp_path_factory):
    rows, xs, out = _run(name, tmp_path_factory)
    grid = fc.printed_grid(out["shelxl"][1])
    ms = fc.FcfMap(out["shelxl_fcf"], xs, grid, fc.operators_of(out["shelxl_res"]))
    with po_account.rule("old"):
        old = ms.peaks(po.PEAKS)
    with po_account.rule("d109"):
        new = ms.peaks(po.PEAKS)
    a = po_account.account(fc.q_lines(out["shelxl_res"]), old, new, xs, COUNT)
    assert (len(a["removed_correctly"]), len(a["lost"])) == D109_HOLDOUT[name], po_account.describe(a)
