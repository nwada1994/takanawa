"""A reflection whose Fc^2 is negative (a twin whose BASF went below 0 in the refinement) has
|Fc| = sqrt(max(Fc^2, 0)) in R1 and in the Most Disagreeable table, as in SHELXL's R1 (it printed 0.0331
and 0.0446 where the other two candidates, sign(Fc^2) sqrt|Fc^2| and sqrt|Fc^2|, do not give both,
docs/findings/differential-stage34-fixes.md).  takanawa's R1 was nan."""
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from cctbx import crystal, miller
from cctbx.array_family import flex
from takanawa import job, listing, refine, stats
from takanawa.dev import compare

ROOT = Path(__file__).resolve().parents[2]

FO_SQ = [100.0, 40.0, 3.0, 0.5, 25.0]
SIGMA = [5.0, 4.0, 2.0, 1.0, 3.0]
FC_SQ = [90.0, 44.0, -0.4, -1.2, 20.0]          # two negative: the weak reflections of a twin with BASF < 0


def _expected_r1(mask=None):
    fo = np.sqrt(np.maximum(FO_SQ, 0))
    fc = np.sqrt(np.maximum(FC_SQ, 0))
    mask = np.ones(len(fo), bool) if mask is None else mask
    return float(np.sum(np.abs(fo - fc)[mask]) / np.sum(fo[mask]))


def test_r1_of_negative_fc_squared_is_finite_and_uses_zero_for_them():
    fo_sq, sigma, fc_sq = (flex.double(v) for v in (FO_SQ, SIGMA, FC_SQ))
    result = stats.compute(fo_sq, sigma, fc_sq, flex.double([1.0] * 5), n_parameters=2)
    assert math.isfinite(result.r1_all) and math.isfinite(result.r1_gt)
    assert result.r1_all == pytest.approx(_expected_r1())
    gt = np.array([(o - 2 * s) > 0 for o, s in zip(FO_SQ, SIGMA)])
    assert result.r1_gt == pytest.approx(_expected_r1(gt))


def test_the_comparison_tools_recomputed_r1_follows_the_same_rule():
    fo_sq, sigma, fc_sq = (flex.double(v) for v in (FO_SQ, SIGMA, FC_SQ))
    result = stats.compute(fo_sq, sigma, fc_sq, flex.double([1.0] * 5), n_parameters=2)
    ok, basis = compare.fo4sig_r1_agrees(
        round(result.r1_gt, 4), result.n_gt, result.n_gt, result.r1_gt, fo_sq, sigma, fc_sq, 1.0)
    assert ok, basis


def test_r1_with_an_extinction_multiplier_uses_zero_for_a_negative_fc_squared():
    """Refinement._extinction_r1: Fo^2 / m against sqrt(max(K Fc^2 / m, 0))."""
    m = np.array([1.0, 0.9, 0.95, 1.0, 0.8])
    fake = SimpleNamespace(ls=SimpleNamespace(
        observations=SimpleNamespace(fo_sq=SimpleNamespace(
            data=lambda: flex.double(FO_SQ), sigmas=lambda: flex.double(SIGMA))),
        extinction_multipliers=m,
        fc_sq=SimpleNamespace(data=lambda: flex.double(list(np.array(FC_SQ) * m)))))
    r1_gt, r1_all = refine.Refinement._extinction_r1(fake, 1.0)
    fo = np.sqrt(np.maximum(np.array(FO_SQ) / m, 0))
    fc = np.sqrt(np.maximum(np.array(FC_SQ), 0))
    assert math.isfinite(r1_gt) and math.isfinite(r1_all)
    assert r1_all == pytest.approx(float(np.sum(np.abs(fo - fc)) / np.sum(fo)))


def test_most_disagreeable_table_has_a_finite_relative_fc_for_a_negative_fc_squared():
    """Fc/Fc(max) of a negative Fc^2 is sqrt|Fc^2| / Fc(max), as in SHELXL's table, whose row for such
    a reflection is starred and gives |Fc^2| (a1 and the first version of seed 74)."""
    symmetry = crystal.symmetry((10, 10, 10, 90, 90, 90), 'P1')
    indices = flex.miller_index([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1)])
    fo = miller.array(miller.set(symmetry, indices, anomalous_flag=False),
                      data=flex.double(FO_SQ), sigmas=flex.double(SIGMA))
    fake = SimpleNamespace(extinction=None, ls=SimpleNamespace(
        observations=SimpleNamespace(fo_sq=fo), scale_factor=lambda: 1.0,
        fc_sq=SimpleNamespace(data=lambda: flex.double(FC_SQ)),
        weights=flex.double([1.0 / s ** 2 for s in SIGMA])))
    rows = refine.Refinement.most_disagreeable(fake, 5)
    by_index = {row[0]: row for row in rows}
    fc_max = math.sqrt(max(FC_SQ))
    assert all(math.isfinite(row[4]) for row in rows)
    assert by_index[(0, 0, 1)][4] == pytest.approx(math.sqrt(0.4) / fc_max)       # the negative ones
    assert by_index[(1, 1, 0)][4] == pytest.approx(math.sqrt(1.2) / fc_max)
    assert by_index[(1, 0, 0)][4] == pytest.approx(math.sqrt(90.0) / fc_max)
    assert by_index[(1, 1, 0)][2] == -1.2                 # the row keeps the sign; job.py writes |Fc^2| and a star


def test_the_starred_row_is_shelxls():
    # the rows of SHELXL's tables of a1 (P-1, three components) and of the first version of seed 74
    assert listing.worst_row((-1, 2, 6), 1.64, 0.01, 2.07, 0.002, 1.65, starred=True) == (
        ' *  -1   2   6          1.64          0.01       2.07       0.002       1.65')
    assert listing.worst_row((0, 8, 5), 12.44, 0.01, 2.79, 0.001, 1.20, starred=True) == (
        ' *   0   8   5         12.44          0.01       2.79       0.001       1.20')
    assert listing.worst_row((0, 8, 5), 12.44, 0.01, 2.79, 0.001, 1.20) == (
        '     0   8   5         12.44          0.01       2.79       0.001       1.20')


@pytest.mark.parametrize('name', ['a1', 'a2'])
def test_refinement_of_a_general_twin_with_a_negative_basf_prints_a_finite_r1(name, tmp_path, monkeypatch):
    """a1 (P-1, three components, EXTI) and a2 (P212121, four components, no EXTI) of
    scripts/dev/differential_stage34_fixes.py: data without a twin component, so BASF goes to values
    near 0 and below.  R1 was nan in both; the .res says so.

    Only a1 asserts that Fc^2 < 0 is really reached at the end.  a2 ends with one such reflection
    at about -1e-4 on macOS, but at or above 0 on the Linux and Windows CI (takanawa has not
    converged there at L.S. 100), so for a2 the test only checks that R1 is finite."""
    sys.path.insert(0, str(ROOT / 'scripts' / 'dev'))
    import differential_stage34_fixes as fixes
    monkeypatch.setattr(fixes, 'OUT', tmp_path)
    ctx, hkl = fixes.write_inputs(name)
    directory = tmp_path / 'run'
    directory.mkdir()
    (directory / 't.ins').write_text(
        (fixes.inputs_dir(name) / 'start-100.ins').read_text(encoding='latin-1'), encoding='latin-1')
    (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    result = job.refine_files(directory / 't.ins', strict=True)
    ls = result.refinement.ls
    scaled = np.asarray(ls.fc_sq.data().as_numpy_array(), dtype=float) * ls.scale_factor()
    if name == 'a1':
        assert (scaled < 0).any()                 # the case really has Fc^2 < 0 at the end
    assert math.isfinite(result.final.r1_gt) and math.isfinite(result.final.r1_all)
    assert 'nan' not in (directory / 't.res').read_text(encoding='latin-1').lower().split('rem r1')[1][:80]
