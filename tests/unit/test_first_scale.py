"""The scale factor that the first build weighs with (docs/findings/ls0-and-sigma0.md, section 5; no shelxl): osf^2 of the input,
and a second start where the weights 1/sigma^2 of the first pass collapse the scale factor to 0."""

import itertools
import math

import numpy as np
import pytest

from takanawa import refine
from takanawa.refine import Refinement

from test_distance_restraints import probe


def _refinement(fvar, hkl=None):
    """The micro structure with `fvar` as its FVAR line (None: no line) and, where given, the reflections `hkl`."""
    text = probe.micro()
    line = "FVAR .8\n"
    assert line in text
    text = text.replace(line, "" if fvar is None else "FVAR %s\n" % fvar)
    return probe.base.refinement(text, hkl if hkl is not None else probe.data(text, dmin=2.0))


@pytest.mark.parametrize("fvar,expected", [
    ("0.5", 0.25), ("2", 4.0), ("0.8 0.3", 0.64),
    ("1.0", None), ("1.00000001", None),        # 1.0 in single precision, where SHELXL estimates one
    ("0", None), ("-0.5", None), (None, None),
])
def test_the_first_scale_is_osf_squared_where_shelxl_does_not_estimate_one(fvar, expected):
    r = _refinement(fvar)
    if expected is None:
        assert r.osf_start is None and r.scale is None
    else:
        assert r.scale == pytest.approx(expected, rel=1e-12)
        assert r.osf_start == pytest.approx(math.sqrt(expected), rel=1e-12)


def _weights(r, k):
    fo = r.ls.observations.fo_sq
    fo_sq = np.asarray(fo.data().as_numpy_array())
    sigma = np.asarray(fo.sigmas().as_numpy_array())
    fc_sq = np.asarray(r.ls.fc_sq.data().as_numpy_array())
    p = (np.maximum(fo_sq, 0) + 2 * k * fc_sq) / 3
    return fo_sq, sigma, fc_sq, 1.0 / (sigma ** 2 + (r.a * p) ** 2 + r.b * k * p)


@pytest.mark.parametrize("native", [True, False], ids=["kernel", "smtbx"])
def test_the_first_build_weighs_with_osf_squared(monkeypatch, native):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    r = _refinement("0.5")
    if not native:
        r.ls.native = None
    r.ls.build_up(objective_only=True)
    np.testing.assert_allclose(np.asarray(r.ls.weights.as_numpy_array()), _weights(r, 0.25)[3], rtol=1e-12)


def test_the_first_build_of_an_osf_of_one_finds_a_scale_with_the_weights_1_over_sigma_squared(monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    r = _refinement("1.0")
    r.ls.build_up(objective_only=True)
    fo_sq, sigma, fc_sq, _ = _weights(r, 1.0)
    w = 1.0 / sigma ** 2
    k0 = np.sum(w * fo_sq * fc_sq) / np.sum(w * fc_sq * fc_sq)
    np.testing.assert_allclose(np.asarray(r.ls.weights.as_numpy_array()), _weights(r, k0)[3], rtol=1e-12)


def test_the_statistics_of_the_first_cycle_are_those_at_the_osf_of_the_input_and_the_later_ones_are_not(monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    r = _refinement("0.3")
    r.evaluate()
    first = r.cycle()
    fo_sq, sigma, fc_sq, w = _weights(r, 0.09)      # (r.ls is the build of the cycle: Fc^2 before its shifts)
    k = np.sum(w * fo_sq * fc_sq) / np.sum(w * fc_sq * fc_sq)
    assert first.stats.r1_scale == pytest.approx(0.09, rel=1e-12)
    assert first.stats.scale == pytest.approx(k, rel=1e-12)
    assert first.stats.wr2 == pytest.approx(math.sqrt(np.sum(w * (fo_sq - k * fc_sq) ** 2) / np.sum(w * fo_sq ** 2)), rel=1e-12)
    n, p = fo_sq.size, first.stats.n_parameters
    assert first.stats.goof == pytest.approx(math.sqrt(np.sum(w * (fo_sq - k * fc_sq) ** 2) / (n - p)) * 0.09 / k, rel=1e-12)
    second = r.cycle()
    assert second.stats.r1_scale == pytest.approx(r.ls.scale_factor(), rel=1e-12)
    assert second.stats.r1_scale != pytest.approx(0.09, rel=1e-3)


def _collapsing_reflections(r, top_fo=0.0, top_sigma=0.05):
    """Reflections of the structure with Fo^2 = 0.5 Fc^2 and 5 % sigmas, but for the one of the largest Fc^2, which has `top_fo` and
    `top_sigma`.  With 0 and 0.05 the weights 1/sigma^2 give it so much of the sum that the scale factor of the first pass is a
    thousandth of the right one, and the scale factor of 0 is a fixed point of the builds with wR2 = 1.0000 (the real inputs that did it
    were two structures of 2541 and 6811 parameters with strong low-angle reflections that the model over-calculated).  With 5 and 0.05
    the builds end at wR2 = 0.995 (the scale factor is 0.003 of the right one): near 1, but not 1."""
    r.ls.build_up(objective_only=True)
    fc_sq = np.asarray(r.ls.fc_sq.data().as_numpy_array())
    indices = list(r.ls.observations.fo_sq.indices())
    top = int(np.argmax(fc_sq))
    lines = []
    for i, (h, k, l) in enumerate(indices):
        fo, sigma = (top_fo, top_sigma) if i == top else (0.5 * fc_sq[i], 0.05 * 0.5 * fc_sq[i] + 1.0)
        lines.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, fo, sigma))
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


@pytest.mark.parametrize("fvar", ["1.0", None])
@pytest.mark.parametrize("top_fo,wr2_between", [(0.0, (0.999, 1.0)), (5.0, (0.98, 0.999))], ids=["wr2-1", "wr2-0.99"])
def test_a_scale_that_collapsed_to_0_is_made_again_from_the_ratio_of_the_sums(monkeypatch, fvar, top_fo, wr2_between):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    hkl = _collapsing_reflections(_refinement("0.5"), top_fo)
    r = _refinement(fvar, hkl)
    # what the builds alone reach: the scale factor of 0 and a wR2 near 1 (not always above the threshold that was first chosen)
    r._setup()
    r._scale_fixed_point(10, 1e-7)
    collapsed = r._statistics()
    assert wr2_between[0] < collapsed.wr2 < wr2_between[1] and r.scale < 1e-2
    r2 = _refinement(fvar, hkl)
    stats = r2.evaluate()
    assert stats.wr2 < 0.3 and r2.scale == pytest.approx(0.485, abs=0.02)
    # and it is a fixed point of the builds: another evaluation does not move it
    assert r2.evaluate().wr2 == pytest.approx(stats.wr2, rel=1e-6)


def _noise_reflections(r, seed):
    """Reflections of the structure whose Fo^2 have nothing to do with its Fc^2 (a wrong model), with sigmas of 20 %."""
    r.ls.build_up(objective_only=True)
    fc_sq = np.asarray(r.ls.fc_sq.data().as_numpy_array())
    rng = np.random.default_rng(seed)
    fo = rng.permutation(fc_sq) * rng.uniform(0.3, 1.7, fc_sq.size)
    lines = ["%4d%4d%4d%8.2f%8.2f" % (h, k, l, f, 0.2 * f + 1.0)
             for (h, k, l), f in zip(r.ls.observations.fo_sq.indices(), fo)]
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


@pytest.mark.parametrize("fvar", ["0.5", "1.0", None])
def test_a_model_that_is_bad_at_its_own_scale_is_not_made_worse_by_the_second_start(monkeypatch, fvar):
    """Where the fit is bad (wR2 above the threshold at the right scale factor) the second start costs builds but keeps the end with the
    smaller wR2, and where that is not the second one the builds are made again from their own start: the answer is the one of the first
    start alone, to the last bit (the cycles that follow are not moved by a start that did not help)."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    hkl = _noise_reflections(_refinement("0.5"), 1)
    alone = _refinement(fvar, hkl)
    with monkeypatch.context() as patch:
        patch.setattr(refine, "COLLAPSED_WR2", 2.0)
        alone_stats = alone.evaluate()
    r = _refinement(fvar, hkl)
    stats = r.evaluate()
    assert alone_stats.wr2 > refine.COLLAPSED_WR2           # (the test is of what it says)
    assert stats.wr2 <= alone_stats.wr2
    if stats.wr2 == alone_stats.wr2:
        assert r.scale == alone.scale
    # a second start that does not end better leaves the answer as it was
    calls = itertools.count(1)
    original = Refinement._statistics

    def worse(self):
        stats = original(self)
        stats.wr2 += next(calls)        # larger each time that it is asked, so that the second start never ends better
        return stats

    kept = _refinement(fvar, hkl)
    monkeypatch.setattr(Refinement, "_statistics", worse)
    kept.evaluate()
    assert kept.scale == alone.scale


def test_an_osf_that_does_not_collapse_is_not_made_again(monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    called = []
    monkeypatch.setattr(Refinement, "_scale_not_collapsed", lambda *args: called.append(args))
    for fvar in ("0.5", "1.0", None):
        _refinement(fvar).evaluate()
    assert not called


def test_an_osf_of_the_input_starts_where_the_weights_of_sigma_collapse(monkeypatch):
    """With the osf of the input (0.7) the scale factor does not collapse: the first build has the weights of osf^2, and the answer is
    the same as the one that the ratio of the sums finds."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    hkl = _collapsing_reflections(_refinement("0.5"))
    called = []
    monkeypatch.setattr(Refinement, "_scale_not_collapsed", lambda *args: called.append(args))
    r = _refinement("0.7", hkl)
    stats = r.evaluate()
    assert not called
    assert stats.wr2 < 0.3 and r.scale == pytest.approx(0.485, abs=0.02)
