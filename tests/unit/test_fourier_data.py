"""The Fourier data of fourier_data.py on small made-up reflections: the
anomalous part taken out of the amplitudes, the Friedel average with SHELX's
weights, the clipping of negative values, and R1 (checked against shelxl on
the structures in tests/shelxl/test_listing_compare.py)."""

import math

import numpy as np
import pytest
from cctbx import crystal

from takanawa import fourier_data


@pytest.fixture
def centric():
    return crystal.symmetry((10, 11, 12, 90, 100, 90), "P -1")


def test_single_reflection_without_anomalous_part(centric):
    # |F0| = |F| (no anomalous part): Fo' is Fo^2/k and R1 is zero against |F0|
    data = fourier_data.build([(1, 2, 3)], centric, fo_sq=[4.0], sigmas=[1.0],
                              fc_sq=[4.0], f0=[2.0], k=1.0)
    assert data.n == 1
    assert data.fo_sq[0] == pytest.approx(4.0)
    assert data.r1() == (pytest.approx(0.0), 1)


def test_anomalous_part_scales_the_amplitude(centric):
    # |F|^2 = 9 with f'' included, |F0|^2 = 4: Fo'^2 = Fo^2 / k * 4 / 9
    data = fourier_data.build([(1, 2, 3)], centric, fo_sq=[9.0], sigmas=[1.0],
                              fc_sq=[9.0], f0=[2.0], k=1.0)
    assert data.fo_sq[0] == pytest.approx(4.0)


def test_friedel_opposites_averaged_with_shelx_weights(centric):
    # (1 2 3) and (-1 -2 -3) are one class in P -1.  Weights: Fo^2/sigma^2 when
    # Fo^2 > 3 sigma (here 4 and 16), so the mean is (4*4 + 16*16) / (4 + 16)
    data = fourier_data.build([(1, 2, 3), (-1, -2, -3)], centric,
                              fo_sq=[4.0, 16.0], sigmas=[1.0, 1.0],
                              fc_sq=[4.0, 4.0], f0=[2.0, 2.0], k=1.0)
    assert data.n == 1
    assert data.fo_sq[0] == pytest.approx((4 * 4 + 16 * 16) / 20.0)
    # sigma' = (sum 1/sigma^2)^(-1/2)
    assert data.sigma[0] == pytest.approx(1 / math.sqrt(2))
    fo = math.sqrt(data.fo_sq[0])
    assert data.r1()[0] == pytest.approx(abs(fo - 2.0) / fo)


def test_weak_reflection_uses_3_over_sigma(centric):
    # Fo^2 = 1 with sigma 1 is not above 3 sigma: weight 3 / sigma
    data = fourier_data.build([(1, 2, 3), (-1, -2, -3)], centric,
                              fo_sq=[1.0, 5.0], sigmas=[1.0, 1.0],
                              fc_sq=[1.0, 1.0], f0=[1.0, 1.0], k=1.0)
    assert data.fo_sq[0] == pytest.approx((3 * 1.0 + 5.0 * 5.0) / (3 + 5.0))


def test_negative_average_counts_as_zero(centric):
    data = fourier_data.build([(1, 2, 3), (2, 0, 0)], centric,
                              fo_sq=[-5.0, 8.0], sigmas=[1.0, 1.0],
                              fc_sq=[4.0, 4.0], f0=[2.0, 2.0], k=1.0)
    assert np.any(data.fo_sq == 0.0)
    assert data.r1()[1] == 2


def test_class_whose_structure_factors_vanish_is_left_out(centric):
    # shelxl leaves such a class out of the Fourier data and of LIST 6
    # (docs/findings/fcf.md): (1 2 3) and (-1 -2 -3) have |F| = 0 and (2 0 0) stays
    data = fourier_data.build([(1, 2, 3), (-1, -2, -3), (2, 0, 0)], centric,
                              fo_sq=[4.0, 4.0, 8.0], sigmas=[1.0, 1.0, 1.0],
                              fc_sq=[0.0, 0.0, 4.0], f0=[0.0, 0.0, 2.0], k=1.0)
    assert data.n == 1
    assert data.f0[0] == pytest.approx(2.0)


def test_class_is_kept_when_one_of_its_structure_factors_does_not_vanish(centric):
    data = fourier_data.build([(1, 2, 3), (-1, -2, -3)], centric,
                              fo_sq=[4.0, 4.0], sigmas=[1.0, 1.0],
                              fc_sq=[0.0, 4.0], f0=[0.0, 2.0], k=1.0)
    assert data.n == 1


def test_extinction_restores_observed_intensity_and_sigma(centric):
    data = fourier_data.build([(1, 2, 3)], centric, fo_sq=[18.0], sigmas=[3.0],
                              fc_sq=[9.0], f0=[2.0], k=2.0,
                              extinction_multipliers=[0.5])
    assert data.fo_sq[0] == pytest.approx(8.0)
    assert data.sigma[0] == pytest.approx(3.0)


def test_extinction_weighs_the_merge_of_a_class_with_the_multipliers(centric):
    """SHELXL merges Fo^2/(K m) and sigma/(K m) with the weights of those, which are the weights of Fo^2 and sigma times m (decision A of
    T-1c, for every kind of data): two lines of a class with Fo^2 4 and 9, sigma 1, Fc^2 = |F0|^2 (the same), m 0.5 and 1, k 1."""
    data = fourier_data.build([(1, 2, 3), (-1, -2, -3)], centric, fo_sq=[4.0, 9.0], sigmas=[1.0, 1.0],
                              fc_sq=[4.0, 9.0], f0=[2.0, 3.0], k=1.0, extinction_multipliers=[0.5, 1.0])
    assert data.n == 1
    # Fo^2/(K m) = 8 and 9 with the weights Fo^2/sigma^2 m = 2 and 9
    assert data.fo_sq[0] == pytest.approx((2 * 8.0 + 9 * 9.0) / (2 + 9))
    assert data.fo_sq[0] != pytest.approx((4 * 8.0 + 9 * 9.0) / (4 + 9))
    assert data.sigma[0] == pytest.approx(1.0 / math.sqrt(0.25 + 1.0))
    # (a weak line, Fo^2 below 3 sigma, weighs 3 m / sigma)
    weak = fourier_data.build([(1, 2, 3), (-1, -2, -3)], centric, fo_sq=[1.0, 9.0], sigmas=[1.0, 1.0],
                              fc_sq=[1.0, 9.0], f0=[1.0, 3.0], k=1.0, extinction_multipliers=[0.5, 1.0])
    assert weak.fo_sq[0] == pytest.approx((3 * 0.5 * 2.0 + 9 * 9.0) / (3 * 0.5 + 9))


@pytest.mark.parametrize("symbol", ["P 1", "P 1 21/c 1", "P 63/m m c"])
def test_the_classes_are_those_of_np_unique_on_the_rows(symbol):
    from cctbx import miller
    from takanawa import reflections
    cs = crystal.symmetry(unit_cell=(10, 12, 14, 90, 90, 90) if symbol != "P 63/m m c" else (10, 10, 14, 90, 90, 120),
                          space_group_symbol=symbol)
    h = np.random.default_rng(2).integers(-15, 16, size=(4000, 3))
    unique, inverse = fourier_data.classes(h, cs)
    asu = reflections.index_array(miller.set(cs, reflections.miller_indices(h), anomalous_flag=False).map_to_asu().indices())
    expected, expected_inverse = np.unique(asu, axis=0, return_inverse=True)
    assert (unique == expected).all() and (inverse == np.asarray(expected_inverse).reshape(-1)).all()
    empty, none = fourier_data.classes(np.zeros((0, 3), dtype=int), cs)
    assert empty.shape == (0, 3) and none.shape == (0,)
