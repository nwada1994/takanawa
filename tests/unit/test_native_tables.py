"""The C++ kernel's functions for the tables of a cycle (native_tables.py) against the dense numpy forms they replace.  The
structures are those of tests/data/cod; without the library (scripts/build_native.sh) the tests skip themselves."""

from pathlib import Path

import numpy as np
import pytest

from takanawa import cycle_tables, native_tables, reflections
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
needs = pytest.mark.skipif(not native_tables.available(), reason="the C++ kernel is not built (or is older than its tables)")


def packed_matrix(n, seed):
    """A symmetric matrix with a covariance's diagonal, its packed upper triangle by rows and its dense form."""
    rng = np.random.default_rng(seed)
    a = rng.normal(size=(n, n)) * rng.choice([0.0, 0.01, 0.4, 0.9], size=(n, n), p=[0.3, 0.4, 0.2, 0.1])
    dense = (a + a.T) / 2
    dense[np.arange(n), np.arange(n)] = 1.0 + rng.random(n)
    rows = [dense[i, i:] for i in range(n)]
    return np.concatenate(rows), dense


def numpy_pairs(dense, factor, inverse, limit, inclusive):
    """The dense form of cycle_tables._DenseCovariance.large: numpy's `corr` and its mask above the diagonal."""
    scaled = dense * factor
    return cycle_tables._DenseCovariance(scaled).large(inverse, limit, inclusive)


def test_the_positions_of_the_diagonal_in_the_packed_triangle():
    packed, dense = packed_matrix(9, 1)
    assert (packed[native_tables.diagonal_positions(9)] == np.diagonal(dense)).all()


@needs
@pytest.mark.parametrize("n,seed", [(1, 0), (2, 1), (7, 2), (60, 3), (203, 4)])
@pytest.mark.parametrize("limit,inclusive", [(0.5, False), (0.25, False), (0.1 - 1e-12, True)])
def test_the_large_correlations_are_those_of_the_dense_matrix_in_the_same_bits(n, seed, limit, inclusive):
    packed, dense = packed_matrix(n, seed)
    factor = 1.0000123
    sd = np.sqrt(np.diagonal(dense * factor))
    inverse = np.divide(1.0, sd, out=np.zeros(n), where=sd > 0)
    first, second, value = numpy_pairs(dense, factor, inverse, limit, inclusive)
    got = native_tables.large_correlations(packed, n, factor, inverse, limit, inclusive, capacity=3)
    assert len(got[0]) == len(first)
    assert (got[0] == first).all() and (got[1] == second).all() and (got[2] == value).all()


@needs
def test_the_correlations_grow_the_buffer_that_was_too_small():
    packed, dense = packed_matrix(40, 5)
    inverse = 1.0 / np.sqrt(np.diagonal(dense))
    small = native_tables.large_correlations(packed, 40, 1.0, inverse, 0.01, False, capacity=1)
    large = native_tables.large_correlations(packed, 40, 1.0, inverse, 0.01, False, capacity=10 ** 6)
    assert len(small[0]) > 100 and all((a == b).all() for a, b in zip(small, large))


@needs
@pytest.mark.parametrize("n,seed", [(1, 0), (5, 1), (130, 2), (517, 3)])
def test_the_symmetric_product_is_the_dense_product_to_the_order_of_the_additions(n, seed):
    packed, dense = packed_matrix(n, seed)
    x = np.random.default_rng(seed + 10).normal(size=n)
    y = native_tables.symmetric_product(packed, n, 1.7, x)
    expected = (dense * 1.7) @ x
    assert np.abs(y - expected).max() <= 1e-13 * np.abs(dense * 1.7).sum(axis=1).max() * np.abs(x).max()


def refinement(cod_id):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)


@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2023249"])
def test_the_tables_of_a_cycle_do_not_depend_on_the_route_of_the_covariance_matrix(cod_id, monkeypatch):
    """The packed route and the dense one list the same rows and the same correlations; the OSF row and its correlations
    (made with a product of the matrix with a vector) agree to the last digits."""
    def cycles():
        r = refinement(cod_id)
        r.run(2)
        return r.cycles

    packed_route = cycles()
    monkeypatch.setattr(native_tables, "available", lambda: False)
    dense_route = cycles()
    for a, b in zip(packed_route, dense_route):
        assert len(a.parameters) == len(b.parameters)
        for p, q in zip(a.parameters, b.parameters):
            assert (p.number, p.label, p.atom) == (q.number, q.label, q.atom)
            if p.label == "OSF":
                assert p.value == pytest.approx(q.value, rel=1e-13) and p.su == pytest.approx(q.su, rel=1e-12)
            else:
                assert (p.value, p.su, p.shift, p.change) == (q.value, q.su, q.shift, q.change)
        if a.correlation is None:
            assert b.correlation is None
            continue
        assert len(a.correlation.elements) == len(b.correlation.elements)
        for (r1, n1, m1), (r2, n2, m2) in zip(a.correlation.elements, b.correlation.elements):
            assert (n1, m1) == (n2, m2) and r1 == pytest.approx(r2, rel=1e-11)
