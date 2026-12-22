"""The rows and the product of the normal equations in single precision (src/takanawa/single.py, docs/findings/fp32.md): what
it gives against double, and its safeguards (the matrix of the final su, a DAMP below 0.7, a cycle without a Cholesky
factor, a block of rows beyond float's range, TAKANAWA_DOUBLE).  The structures are those of tests/data/cod (in git)."""

import io
import logging
import re
from pathlib import Path

import numpy as np
import pytest
from cctbx import adptbx

from takanawa import blas, fork_blocks, job, native_rows, reflections, single
from takanawa.dev import cifref, compare, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
DROP = {"ACTA", "EXTI", "TWIN", "BASF"}
needs = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None, reason="the C++ kernel is not built")
FLOAT, DOUBLE = np.dtype(np.float32), np.dtype(float)
BLOCK_PRODUCT = native_rows.block_product


def refinement(cod_id, damping=0.7):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop=DROP)
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, damping=damping, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)


def values_and_su(r):
    """{(atom, parameter): (value, su)} of the structure, the su of the matrix of its final su (a fresh build)."""
    su = compare.takanawa_su(r)
    xs = r.model.xray_structure
    cell = xs.unit_cell()
    out = {}
    for i, sc in enumerate(xs.scatterers()):
        entries = {"x": sc.site[0], "y": sc.site[1], "z": sc.site[2], "occ": sc.occupancy}
        if sc.flags.use_u_iso():
            entries["U"] = sc.u_iso
        if sc.flags.use_u_aniso():
            u = adptbx.u_star_as_u_cif(cell, sc.u_star)
            entries.update(zip(("U11", "U22", "U33", "U23", "U13", "U12"), (u[0], u[1], u[2], u[5], u[4], u[3])))
        out.update({(i, key): (value, su[i][key]) for key, value in entries.items() if key in su.get(i, {})})
    return out


@pytest.fixture
def products(monkeypatch):
    """The dtype of the rows of every block product that is made, in order (float32: single precision)."""
    seen = []

    def spy(design, *args):
        seen.append(design.dtype)
        return BLOCK_PRODUCT(design, *args)
    monkeypatch.setattr(native_rows, "block_product", spy)
    return seen


def break_products(monkeypatch, wanted, bad=None):
    """Leave a matrix that is not positive definite (the negative of the product), or `bad` (nan, inf), from the blocks that
    `wanted(dtype)` says."""
    def broken(design, w, fo, c, part, scratch):
        BLOCK_PRODUCT(design, w, fo, c, part, scratch)
        if wanted(design.dtype):
            part[0][...] = -part[0] if bad is None else bad
    monkeypatch.setattr(native_rows, "block_product", broken)


def test_what_makes_a_refinement_single(monkeypatch):
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    assert single.Single(0.7).on and single.Single(15.0).on
    below = single.Single(0.69999)
    assert not below.on and "DAMP" in below.reason
    assert not single.Single(0.0).on
    for value in ("1", "yes"):
        monkeypatch.setenv("TAKANAWA_DOUBLE", value)
        assert not single.Single(0.7).on and "TAKANAWA_DOUBLE" in single.Single(0.7).reason
    for value in ("", "0"):
        monkeypatch.setenv("TAKANAWA_DOUBLE", value)
        assert single.Single(0.7).on
    given_up = single.Single(0.7)
    given_up.give_up("a reason")
    assert not given_up.on and given_up.reason == "a reason"


@needs
@pytest.mark.parametrize("cod_id, cycles", [("2243923", 4), ("2023249", 5)])
def test_single_precision_gives_the_results_of_double(monkeypatch, products, cod_id, cycles):
    """Values within 0.01 su of the double route's, su within 0.1 %."""
    results = {}
    for double in (True, False):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        del products[:]
        r = refinement(cod_id)
        r.evaluate()
        r.run(cycles)
        in_cycles = list(products)
        results[double] = values_and_su(r)
        assert set(in_cycles) == ({DOUBLE} if double else {FLOAT})
        assert r.single.on is not double
        assert set(products[len(in_cycles):]) == {DOUBLE}       # the matrix of the final su is double
    keys = [k for k, (_, su) in results[True].items() if su > 0]
    assert len(keys) > 40
    assert max(abs(results[False][k][0] - results[True][k][0]) / results[True][k][1] for k in keys) < 0.01
    assert max(abs(results[False][k][1] / results[True][k][1] - 1) for k in keys) < 1e-3
    assert any(results[False][k][0] != results[True][k][0] for k in keys)       # it did something


@needs
def test_the_final_su_comes_from_a_double_matrix(monkeypatch, products):
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    r = refinement("2243923")
    r.evaluate()
    r.run(3)
    assert set(products) == {FLOAT} and r.single.on
    after_cycles = len(products)
    from_single_cycles = values_and_su(r)
    assert set(products[after_cycles:]) == {DOUBLE}
    r.single.give_up("the same structure, the matrix of the cycles in double")
    from_double = values_and_su(r)
    assert from_double.keys() == from_single_cycles.keys()
    # the same matrix up to the last bits of the riding U that the set-up of each build makes again (a float matrix: 1e-7)
    assert all(abs(from_single_cycles[k][1] / from_double[k][1] - 1) < 1e-12 for k in from_double if from_double[k][1] > 0)


@needs
def test_ls0_is_double_and_has_the_files_of_the_double_route(tmp_path, monkeypatch, products):
    deposit = cifref.read_deposit(COD / "2243923.cif")
    texts = {}
    for name in ("single", "double"):
        folder = tmp_path / name
        folder.mkdir()
        (folder / "x.ins").write_text(shelxl.edited(deposit.res_text, drop=DROP, ls_cycles=0), encoding="latin-1")
        (folder / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if name == "double" else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        assert job.run(str(folder / "x"), threads=2, stream=io.StringIO()) == 0
        texts[name] = {suffix: (folder / ("x" + suffix)).read_text(encoding="latin-1").splitlines()
                       for suffix in (".res", ".lst", ".fcf")}
        for suffix in (".res", ".lst"):         # the memory, the path and the times of the run
            texts[name][suffix] = [line for line in texts[name][suffix] if "emory" not in line and "x -a" not in line
                                   and not re.search(r"\d\d:\d\d:\d\d|elapsed|^\s+\d+\.\d\d: ", line)]
    assert FLOAT not in products
    assert texts["single"] == texts["double"]


@needs
def test_the_su_at_ls0_are_those_of_double(monkeypatch, products):
    results = []
    for double in (True, False):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        r = refinement("2243923")
        r.evaluate()
        results.append(values_and_su(r))
    assert products and set(products) == {DOUBLE}
    # the same matrix up to the last bits of the riding U that the set-up of each build makes again (a float matrix: 1e-7)
    assert all(abs(results[0][k][1] / results[1][k][1] - 1) < 1e-12 for k in results[0] if results[0][k][1] > 0)


@needs
@pytest.mark.parametrize("damp, single_precision", [("0.7 15", True), ("1", True), ("0.69", False), ("0.5 15", False)])
def test_a_damp_below_0_7_starts_in_double(tmp_path, monkeypatch, products, damp, single_precision):
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    deposit = cifref.read_deposit(COD / "2243923.cif")
    (tmp_path / "x.ins").write_text(shelxl.edited(deposit.res_text, drop=DROP, ls_cycles=2, add=["DAMP " + damp]),
                                    encoding="latin-1")
    (tmp_path / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
    result = job.refine_files(tmp_path / "x.ins", strict=True)
    assert result.refinement.single.on is single_precision
    assert (FLOAT in products) is single_precision


@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2023249"])      # 67 parameters (scitbx factorises) and 515 (LAPACK)
def test_a_cycle_without_a_cholesky_factor_is_made_again_in_double_and_the_rest_follow(monkeypatch, caplog, cod_id):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    reference = refinement(cod_id)
    reference.evaluate()
    reference.run(4)
    expected = values_and_su(reference)
    monkeypatch.delenv("TAKANAWA_DOUBLE")
    for failing_cycle in (1, 3):
        r = refinement(cod_id)
        r.evaluate()
        break_products(monkeypatch, lambda dtype: dtype == np.float32 and len(r.cycles) + 1 == failing_cycle)
        with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
            r.run(4)
        assert len(r.cycles) == 4 and not r.single.on
        assert "cycle %d" % failing_cycle in r.single.reason and "from now on" in caplog.text
        found = values_and_su(r)
        if failing_cycle == 1:      # every cycle was made in double: the double route (up to the last bits of the riding U)
            assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 1e-12
        else:
            assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 0.01


@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2023249"])
def test_the_run_stops_as_before_when_double_fails_too(monkeypatch, caplog, cod_id):
    break_products(monkeypatch, lambda dtype: True)
    r = refinement(cod_id)
    r.evaluate()
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        with pytest.raises(RuntimeError, match="cholesky.failure"):
            r.run(3)
    assert not r.single.on and len(r.cycles) == 0 and "from now on" in caplog.text
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")         # the double route alone stops with the same words
    r = refinement(cod_id)
    r.evaluate()
    with pytest.raises(RuntimeError, match="cholesky.failure"):
        r.run(3)


@needs
@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_sums_that_are_not_finite_are_made_again_in_double_in_the_same_build(monkeypatch, caplog, bad):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    reference = refinement("2243923")
    reference.evaluate()
    reference.run(3)
    expected = values_and_su(reference)
    monkeypatch.delenv("TAKANAWA_DOUBLE")
    break_products(monkeypatch, lambda dtype: dtype == np.float32, bad)
    r = refinement("2243923")
    r.evaluate()
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        r.run(3)
    assert r.single.on and len(r.cycles) == 3 and "not finite" in caplog.text     # the build, not the cycle, was made again
    found = values_and_su(r)
    assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 1e-12


@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2023249"])
def test_the_float_rows_are_those_of_the_double_kernel(cod_id):
    r = refinement(cod_id)
    ls = r.ls
    ls.reparametrisation.linearise()
    ls.reparametrisation.store()
    indices = ls.observations.fo_sq.indices()[:400]
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    kernel = native_rows.Kernel(native_rows.Structure(ls.xray_structure, indices), ls.xray_structure, jac)
    exact = np.empty((400, jac.n_rows))
    f0, i0 = kernel.rows(0, 400, exact)
    rows = np.empty(exact.shape, dtype=np.float32)
    f, i = kernel.rows(0, 400, rows)
    scale = np.maximum(np.abs(exact).max(axis=0), 1e-300)
    assert np.abs(f - f0).max() < 3e-6 * np.abs(f0).max()
    assert np.abs(i - i0).max() < 3e-6 * i0.max()
    assert (np.abs(rows - exact) / scale).max() < 3e-6
    assert np.abs(rows - exact).max() > 0           # float rows are not the double ones


@needs
def test_a_block_beyond_floats_range_is_made_again_in_double(caplog):
    r = refinement("2243923")
    ls = r.ls
    ls.reparametrisation.linearise()
    ls.reparametrisation.store()
    xs = ls.xray_structure
    indices = ls.observations.fo_sq.indices()
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    scatterer = next(s for s in xs.scatterers() if s.flags.use_u_iso() and not s.flags.use_u_aniso())
    scatterer.u_iso = -2.5          # exp(-2 pi^2 U d*^2) is beyond float's range for d* above 1 / 1.1 A (not beyond double's)
    kernel = native_rows.Kernel(native_rows.Structure(xs, indices), xs, jac)
    n = len(indices)
    exact = np.empty((n, jac.n_rows))
    f0, i0 = kernel.rows(0, n, exact)
    assert np.isfinite(exact).all() and i0.max() > 3.0e38       # the double rows are fine and float cannot hold them
    with pytest.raises(native_rows.FloatRange):
        kernel.rows(0, n, np.empty(exact.shape, dtype=np.float32))
    fo = np.asarray(ls.observations.fo_sq.data())
    designs = {}

    def make_rows(start, end, design):
        designs[start] = design.dtype
        i = kernel.rows(start, end, design)[1]
        return 1 / (1 + np.sqrt(np.minimum(i, 1e30))), np.minimum(i, 1e30)       # weights that the rows' size does not upset
    with blas.threads(1), caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        matrix, yo, yc = native_rows.normal_sums(kernel.n_rows, fo, make_rows, 1, 100, True)
        in_double = native_rows.normal_sums(kernel.n_rows, fo, make_rows, 1, 100, False)
    assert "left float's range" in caplog.text
    assert np.isfinite(matrix[np.triu_indices(kernel.n_rows)]).all()
    assert all(np.array_equal(a, b) for a, b in zip((np.triu(matrix), yo, yc), (np.triu(in_double[0]), *in_double[1:]))
               ) or np.abs(np.triu(matrix - in_double[0])).max() < 1e-5 * np.abs(in_double[0]).max()


@needs
@pytest.mark.parametrize("cod_id", ["2023249"])
def test_the_first_cycle_has_the_same_sums_with_any_number_of_threads(monkeypatch, cod_id):
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    sums = []
    for threads in (1, 2, 3, 8):
        monkeypatch.setattr(fork_blocks.SETTINGS, "workers", threads)
        r = refinement(cod_id)
        r.evaluate()
        r.ls.build_up()
        assert r.ls.built_single
        sums.append((np.array(r.ls.normal_matrix_packed_u()), np.array(r.ls.opposite_of_gradient())))
    assert all(np.array_equal(a, b) for result in sums[1:] for a, b in zip(result, sums[0]))


@needs
def test_the_float32_rows_and_product_count_in_the_threads_that_fit(monkeypatch):
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: 2 ** 30)
    assert native_rows.threads_that_fit(8, 500, 1000, True) == 8
    assert 1 < native_rows.threads_that_fit(8, 4000, 2048, True) <= native_rows.threads_that_fit(8, 4000, 2048) < 8
    assert native_rows.threads_that_fit(8, 40000, 2048, True) == 1
