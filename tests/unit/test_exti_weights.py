"""The weights of an extinction-corrected refinement (SHELXL: b K m P, not b K P)."""

import numpy as np
import pytest
from cctbx import uctbx, xray
from smtbx.refinement import least_squares

from takanawa import extinction


def _indices():
    return [(1, 2, 3), (3, 1, 2), (2, -2, 1), (5, 4, 7), (0, 0, 6)]


CELL = uctbx.unit_cell((10, 11, 12, 90, 95, 90))


def _extinction(value):
    return xray.shelx_extinction_correction(CELL, 0.71073, value)


@pytest.mark.parametrize("value", [0.0, 0.02, 0.5])
def test_multipliers_are_recovered_from_the_corrected_intensity(value):
    ext = _extinction(value)
    raw = np.array([4000.0, 12.0, 900.0, 0.5, 100000.0])
    m = np.array([ext.compute(h, i, False)[0] for h, i in zip(_indices(), raw)])
    assert extinction.multipliers(ext, CELL, 0.71073, _indices(), m * raw) == pytest.approx(m, rel=1e-12)


def test_weights_without_extinction_are_smtbx_weights():
    rng = np.random.default_rng(3)
    fo = rng.normal(100, 80, 40)
    sigma = rng.uniform(1, 9, 40)
    fc = rng.uniform(1, 200, 40)
    scheme = least_squares.mainstream_shelx_weighting(0.04, 0.7)
    expected = [scheme(float(o), float(s), float(c), 0.83) for o, s, c in zip(fo, sigma, fc)]
    got = extinction.weights(fo, sigma, fc, np.ones(40), 0.83, 0.04, 0.7)
    assert got == pytest.approx(expected, rel=1e-13)


def test_b_term_carries_the_multiplier():
    fo, sigma, fc, scale, a, b = np.array([50.0]), np.array([3.0]), np.array([40.0]), 1.2, .05, 2.0
    m = np.array([0.8])
    p = (50 + 2 * scale * 40) / 3
    expected = 1 / (9 + (a * p) ** 2 + b * scale * 0.8 * p)
    assert extinction.weights(fo, sigma, fc, m, scale, a, b)[0] == pytest.approx(expected)


@pytest.mark.parametrize("b", [0.0, 0.5, 3.0])
def test_refinement_weights_are_shelxl_weights(b):
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = probe.micro()
    hkl = probe.data(text, dmin=2.0)
    baseline = probe.base.refinement(text, hkl)
    baseline.model.weighting["b"] = b
    ext = xray.shelx_extinction_correction(
        baseline.model.xray_structure.unit_cell(), baseline.model.wavelength, .1)
    ext.grad = True
    r = Refinement(baseline.model, baseline.fo_sq, extinction=ext)
    r.evaluate()
    ls = r.ls
    fo = ls.observations.fo_sq
    fo_sq = fo.data().as_numpy_array()
    sigma = fo.sigmas().as_numpy_array()
    corrected = ls.fc_sq.data().as_numpy_array()
    # the uncorrected Fc^2 from the structure factors, apart from the extinction code
    linear = ls.one_h_linearisation
    raw = []
    for h in fo.indices():
        linear.linearise(h)
        raw.append(linear.observable)
    raw = np.array(raw)
    m = np.array([ext.compute(h, i, False)[0] for h, i in zip(fo.indices(), raw)])
    assert corrected == pytest.approx(m * raw, rel=1e-12)
    assert m.min() < 0.999
    k = ls.scale_factor()
    w = np.asarray(ls.weights.as_numpy_array())
    # the weights of the last build use the scale of the previous one; at convergence these agree
    p = (np.maximum(fo_sq, 0) + 2 * k * corrected) / 3
    expected = 1 / (sigma ** 2 + (r.a * p) ** 2 + b * k * m * p)
    assert w == pytest.approx(expected, rel=1e-6)
    # and the scale factor is the weighted one
    assert k == pytest.approx(np.sum(w * fo_sq * corrected) / np.sum(w * corrected ** 2), rel=1e-12)
    assert ls.sum_w_yo_sq() == pytest.approx(np.sum(w * fo_sq ** 2), rel=1e-12)
    assert ls.objective() == pytest.approx(
        0.5 * (1 - np.sum(w * fo_sq * corrected) ** 2
               / (np.sum(w * corrected ** 2) * np.sum(w * fo_sq ** 2))), rel=1e-9)


def test_weights_are_unchanged_without_a_refined_extinction_correction():
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = probe.micro()
    baseline = probe.base.refinement(text, probe.data(text, dmin=2.0))
    r = Refinement(baseline.model, baseline.fo_sq)
    r.evaluate()
    ls = r.ls
    fo_sq = ls.observations.fo_sq.data().as_numpy_array()
    sigma = ls.observations.fo_sq.sigmas().as_numpy_array()
    corrected = ls.fc_sq.data().as_numpy_array()
    k = ls.scale_factor()
    expected = [least_squares.mainstream_shelx_weighting(r.a, r.b)(float(o), float(s), float(c), k)
                for o, s, c in zip(fo_sq, sigma, corrected)]
    assert np.asarray(ls.weights.as_numpy_array()) == pytest.approx(expected, rel=1e-6)


def _extinction_refinement(dmin=2.0, text=None):
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = text or probe.micro()
    baseline = probe.base.refinement(text, probe.data(text, dmin=dmin))
    ext = xray.shelx_extinction_correction(
        baseline.model.xray_structure.unit_cell(), baseline.model.wavelength, .3)
    ext.grad = True
    r = Refinement(baseline.model, baseline.fo_sq, extinction=ext)
    r.evaluate()
    return r, ext


def _raw_intensities(r):
    fo = r.ls.observations.fo_sq
    linear = r.ls.one_h_linearisation
    raw = []
    for h in fo.indices():
        linear.linearise(h)
        raw.append(linear.observable)
    return np.array(raw)


def test_most_disagreeable_reflections_are_on_the_uncorrected_scale():
    r, ext = _extinction_refinement()
    raw = _raw_intensities(r)
    fo = r.ls.observations.fo_sq
    m = np.array([ext.compute(h, i, False)[0] for h, i in zip(fo.indices(), raw)])
    assert m.min() < 0.95
    k = r.ls.scale_factor()
    lookup = {tuple(h): i for i, h in enumerate(fo.indices())}
    fo_sq = fo.data().as_numpy_array()
    rows = r.most_disagreeable(50)
    assert any(m[lookup[row[0]]] < 0.99 for row in rows)
    for hkl, fo_scaled, fc_sq, error, fc_rel, d in rows:
        i = lookup[hkl]
        assert fc_sq == pytest.approx(raw[i], rel=1e-9)
        assert fo_scaled == pytest.approx(fo_sq[i] / (k * m[i]), rel=1e-9)
        assert fc_rel == pytest.approx(np.sqrt(raw[i] / raw.max()), rel=1e-9)
    # Error/esd does not depend on the scale it is written on
    w = r.ls.weights.as_numpy_array()
    corrected = r.ls.fc_sq.data().as_numpy_array()
    wd2 = w * (fo_sq - k * corrected) ** 2
    expected = np.sqrt(wd2 / wd2.mean())
    assert [row[3] for row in rows] == pytest.approx(
        sorted(expected, reverse=True)[:50], rel=1e-9)


def test_wght_suggestion_is_searched_on_the_uncorrected_scale():
    from takanawa import weighting

    r, ext = _extinction_refinement()
    raw = _raw_intensities(r)
    fo = r.ls.observations.fo_sq
    m = np.array([ext.compute(h, i, False)[0] for h, i in zip(fo.indices(), raw)])
    fo_sq, sigma, fc_sq, k, n = weighting._data(r)
    assert fc_sq == pytest.approx(raw, rel=1e-9)
    assert fo_sq == pytest.approx(fo.data().as_numpy_array() / m, rel=1e-9)
    assert sigma == pytest.approx(fo.sigmas().as_numpy_array() / m, rel=1e-9)
    assert k == r.ls.scale_factor() and n == r.n_parameters


def test_extinction_with_partly_fixed_u_is_refused_not_dropped_from_the_listing():
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = probe.micro().replace("C1 1 0.142857143 0.133333333 0.125000000 11 0.025000",
                                 "C1 1 0.142857143 0.133333333 0.125000000 11 10.025000")
    baseline = probe.base.refinement(text, probe.data(text, dmin=2.0))
    ext = xray.shelx_extinction_correction(
        baseline.model.xray_structure.unit_cell(), baseline.model.wavelength, .1)
    ext.grad = True
    with pytest.raises(NotImplementedError, match="EXTI with linearly constrained or partly fixed U"):
        Refinement(baseline.model, baseline.fo_sq, extinction=ext)


def test_cycle_r1_is_that_of_the_state_before_the_shifts():
    r, ext = _extinction_refinement()
    before = r.evaluate()
    # the statistics of the first cycle are SHELXL's at the start, with the osf of the input (statistics_at_osf): the state
    # before the shifts, with the weights and Fc^2 at osf^2
    assert r.osf_start is not None
    at_start = r.statistics_at_osf(r.osf_start ** 2)
    value_before = ext.value
    cycle = r.cycle()
    assert ext.value != value_before
    after = r.evaluate()
    assert abs(after.r1_all - before.r1_all) > 1e-3
    assert cycle.stats.r1_gt == pytest.approx(at_start.r1_gt, rel=1e-6)
    assert cycle.stats.r1_all == pytest.approx(at_start.r1_all, rel=1e-6)
    assert cycle.stats.wr2 == pytest.approx(at_start.wr2, rel=1e-6)


def _refinement_with_b(b, k_res_used=False):
    from test_distance_restraints import probe
    from takanawa.refine import Refinement

    text = probe.micro()
    baseline = probe.base.refinement(text, probe.data(text, dmin=2.0))
    baseline.model.weighting["b"] = b
    ext = xray.shelx_extinction_correction(
        baseline.model.xray_structure.unit_cell(), baseline.model.wavelength, .3)
    ext.grad = True
    r = Refinement(baseline.model, baseline.fo_sq, extinction=ext)
    r.evaluate()
    return r, ext


@pytest.mark.parametrize("b", [0.0, 1.5])
def test_l_s_0_statistics_carry_the_multiplier_in_the_b_term(b):
    """L.S. 0 with an osf of the input (K_res = osf^2): the weights are 1/[s^2 + (aP)^2 +
    b K_res m P] with P from m I, the scale is the one pass at them (docs/findings/exti.md)."""
    from takanawa import fourier

    r, ext = _refinement_with_b(b)
    raw = _raw_intensities(r)
    fo = r.ls.observations.fo_sq
    m = np.array([ext.compute(h, i, False)[0] for h, i in zip(fo.indices(), raw)])
    assert m.min() < 0.95
    fo_sq = fo.data().as_numpy_array()
    sigma = fo.sigmas().as_numpy_array()
    corrected = m * raw
    k_res = 0.64
    p = (np.maximum(fo_sq, 0) + 2 * k_res * corrected) / 3
    w = 1 / (sigma ** 2 + (r.a * p) ** 2 + b * k_res * m * p)
    k = np.sum(w * fo_sq * corrected) / np.sum(w * corrected ** 2)
    stats = r.statistics_at_osf(k_res)
    assert stats.scale == pytest.approx(k, rel=1e-12)
    assert fourier.one_pass_scale(r, k_res) == pytest.approx(k, rel=1e-12)
    wr2 = np.sqrt(np.sum(w * (fo_sq - k * corrected) ** 2) / np.sum(w * fo_sq ** 2))
    assert stats.wr2 == pytest.approx(wr2, rel=1e-12)
    goof = np.sqrt(np.sum(w * (fo_sq - k * corrected) ** 2) / (len(fo_sq) - r.n_parameters)) * k_res / k
    assert stats.goof == pytest.approx(goof, rel=1e-12)
    # R1 is on Fo^2 / m and the uncorrected Fc at K_res
    f_obs = np.sqrt(np.maximum(fo_sq / m, 0))
    r1 = np.sum(np.abs(f_obs - np.sqrt(k_res * raw))) / np.sum(f_obs)
    assert stats.r1_all == pytest.approx(r1, rel=1e-9)


def test_fcf_scale_is_the_one_pass_scale_at_l_s_0_with_or_without_extinction():
    from takanawa import fourier

    r, ext = _refinement_with_b(1.5)
    assert r.k_res is None
    assert r.fcf_scale() == r.ls.scale_factor()
    r.k_res = 0.64
    assert r.fcf_scale() == pytest.approx(fourier.one_pass_scale(r, 0.64), rel=1e-14)
    assert r.fcf_scale() != pytest.approx(r.ls.scale_factor(), rel=1e-9)
    # without EXTI the scale of the .fcf is the one pass at osf^2 as well, as SHELXL's is (docs/findings/ls0-and-sigma0.md 2.2; it was
    # that of the least squares before the fix of T-1b: findings `T-1b fix`); with no osf of the input kept it is that of the least squares
    r.extinction = None
    assert r.fcf_scale() == pytest.approx(fourier.one_pass_scale(r, 0.64), rel=1e-14)
    r.k_res = None
    assert r.fcf_scale() == r.ls.scale_factor()
