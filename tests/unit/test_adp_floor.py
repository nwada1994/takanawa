"""`adp.raised` answers most atoms from the leading minors, without the eigenvalues; what it answers is what the
eigenvalues say."""

import numpy as np
import pytest

from takanawa import adp


def _by_eigenvalues(c, floor):
    return np.linalg.eigh(adp._symmetric(c))[0][0] >= floor


def _u_cart(values, seed):
    q, _ = np.linalg.qr(np.random.default_rng(seed).standard_normal((3, 3)))
    m = q @ np.diag(values) @ q.T
    return (m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2])


@pytest.mark.parametrize("floor", [adp.U_FLOOR, -0.05, 0.0])
def test_above_only_where_the_eigenvalues_say_so(floor):
    rng = np.random.default_rng(1)
    bound = floor + adp.ABOVE_MARGIN
    found = 0
    for seed in range(3000):
        # principal values around the floor, at it to 1e-12, and ordinary ones
        near = floor + rng.choice([-1.0, 1.0]) * 10.0 ** rng.uniform(-13, -2)
        others = rng.uniform(-0.5, 2.0, 2) if seed % 2 else rng.uniform(0.01, 0.1, 2)
        c = _u_cart((near, *others), seed)
        if adp.all_above(c, bound):
            found += 1
            assert _by_eigenvalues(c, floor)
    assert found > 100


@pytest.mark.parametrize("largest", [10.0, 99.0, 1e3, 1e4, 1e6])
def test_a_large_u_near_the_floor_is_never_wrongly_above(largest):
    """The rounding of the minors grows with U: beyond ORDINARY_U nothing is answered from them."""
    rng = np.random.default_rng(2)
    for seed in range(1500):
        near = adp.U_FLOOR + rng.choice([-1.0, 1.0]) * 10.0 ** rng.uniform(-13, -2)
        c = _u_cart((near, rng.uniform(0.01, 1.0) * largest, largest), seed)
        if adp.all_above(c, adp.U_FLOOR + adp.ABOVE_MARGIN):
            assert max(c[:3]) <= adp.ORDINARY_U and _by_eigenvalues(c, adp.U_FLOOR)


def test_ordinary_atoms_need_no_eigenvalues():
    for seed in range(200):
        c = _u_cart(np.random.default_rng(seed).uniform(0.005, 0.3, 3), seed)
        assert adp.all_above(c, adp.U_FLOOR + adp.ABOVE_MARGIN)


@pytest.mark.parametrize("values", [(-0.02, 0.03, 0.04), (-0.02, -0.03, 0.04), (-0.02, -0.03, -0.04),
                                    (0.05, 0.05, -0.002), (float("nan"), 0.05, 0.05), (float("inf"), 0.05, 0.05)])
def test_below_the_floor_or_not_a_number_is_left_to_the_eigenvalues(values):
    c = (values[0], values[1], values[2], 0.0, 0.0, 0.0)
    assert not adp.all_above(c, adp.U_FLOOR + adp.ABOVE_MARGIN)
