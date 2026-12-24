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

from takanawa import blas, fork_blocks, job, native_rows, product_tiles, reflections, single
from takanawa.dev import cifref, compare, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build
from test_fork_blocks import PATHS, refinement_of, _model_of

COD = Path(__file__).parents[1] / "data" / "cod"
DROP = {"ACTA", "EXTI", "TWIN", "BASF"}
needs = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None, reason="the C++ kernel is not built")
FLOAT, DOUBLE = np.dtype(np.float32), np.dtype(float)
PRODUCT = product_tiles.product


@pytest.fixture(autouse=True)
def the_cpu_route(monkeypatch):
    """These tests look into the CPU's single-precision route (the products of the tiles, product_tiles.product): TAKANAWA_GPU=always
    in the environment (the whole suite on the card, docs/development.md) must not take the product away from it; the card's route
    has its own tests (test_gpu.py, test_gpu_run.py)."""
    monkeypatch.delenv("TAKANAWA_GPU", raising=False)


def refinement(cod_id, damping=0.7, edit=None):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop=DROP)
    if edit is not None:
        text = edit(text)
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
    """The dtype of the rows of every product of a block (or of a tile of it) that is made, in order (float32: single precision)."""
    seen = []

    def spy(design, *args):
        seen.append(design.dtype)
        return PRODUCT(design, *args)
    monkeypatch.setattr(product_tiles, "product", spy)
    return seen


def break_products(monkeypatch, wanted, bad=None):
    """Leave a matrix that is not positive definite (the negative of the product), or `bad` (nan, inf), from the blocks that
    `wanted(dtype)` says."""
    def broken(design, i0, i1, j0, j1, out):
        PRODUCT(design, i0, i1, j0, j1, out)
        if wanted(design.dtype):
            out[...] = -out if bad is None else bad
    monkeypatch.setattr(product_tiles, "product", broken)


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
    assert all(abs(from_single_cycles[k][1] / from_double[k][1] - 1) < 1e-9 for k in from_double if from_double[k][1] > 0)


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
    assert all(abs(results[0][k][1] / results[1][k][1] - 1) < 1e-9 for k in results[0] if results[0][k][1] > 0)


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
            assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 1e-9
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
    assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 1e-9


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
    assert np.isfinite(matrix).all()
    assert all(np.array_equal(a, b) for a, b in zip((matrix, yo, yc), in_double)
               ) or np.abs(matrix - in_double[0]).max() < 1e-5 * np.abs(in_double[0]).max()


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
def test_the_float32_rows_and_parts_count_in_the_threads_that_fit(monkeypatch):
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: 2 ** 30)
    assert native_rows.threads_that_fit(8, 500, 1000, True) == 8
    # float32 rows and parts take half of what double ones take: more threads fit than in double
    assert 1 < native_rows.threads_that_fit(8, 4000, 2048) < native_rows.threads_that_fit(8, 4000, 2048, True) <= 8
    assert native_rows.threads_that_fit(8, 40000, 2048, True) == 1


@needs
def test_the_factor_of_a_cycle_is_given_back_and_made_again_when_a_covariance_matrix_is_asked_for(monkeypatch):
    """The LAPACK factor and the inverse of a cycle are 1 to 2 triangles of the matrix: they go with the cycle, and the matrix of the
    last cycle (the one the su come from where the final structure has no factor) makes them again, the same."""
    from takanawa import refine
    seen = {}
    original = refine._stable_least_squares

    def watching(*args, **kwargs):
        ls = original(*args, **kwargs)
        release = ls.release_factor

        def release_and_note():
            seen["before"] = np.array(ls.covariance_matrix())
            assert ls._factor is not None
            release()
            seen["step"] = np.array(ls.step())
        ls.release_factor = release_and_note
        return ls
    monkeypatch.setattr(refine, "_stable_least_squares", watching)
    r = refinement("2244034")
    r.evaluate()
    r.run(2)
    ls = r._last_cycle[0]
    assert ls._factor is None and ls._lapack_step is not None
    assert np.array_equal(np.array(ls.step()), seen["step"])
    assert np.array_equal(np.array(ls.covariance_matrix()), seen["before"])
    assert ls._factor is not None


# ---- a column that is the scale factor's again: the floor of D-50 is made for double ---------------------------------

def tie_occupancies(text):
    """Every occupancy is FVAR 2 times what it was (FVAR 2 = 0.98): the derivatives with FVAR 2 are those of the scale factor,
    and the column is nothing once the scale factor is taken out."""
    text = re.sub(r"(?m)^(FVAR\s+\S+)", r"\1 0.98", text)
    return re.sub(r"(?m)^([A-Za-z]\w*\s+\d+\s+\S+\s+\S+\s+\S+\s+)1([01]\.\d+)", r"\g<1>2\2", text)


@needs
@pytest.mark.parametrize("cod_id", ["2022948", "2244034"])      # 88 parameters (scitbx factorises) and 344 (LAPACK)
def test_a_column_that_is_the_scale_factors_makes_the_cycle_double_as_the_floor_of_d50_needs(monkeypatch, caplog, cod_id):
    """In float the elimination of the scale factor leaves noise (about 1e-7 of the diagonal before it) in such a column,
    which is above the floor of D-50 for n = 88 as for n = 344: FVAR 2 moved off 0.98 and the run did not settle."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    reference = refinement(cod_id, edit=tie_occupancies)
    reference.evaluate()
    reference.run(6)
    expected, columns = reference.fvar(), reference.ls.regularized_columns
    assert columns and expected[1] == pytest.approx(0.98, abs=1e-12)        # double: the column is out of the step
    monkeypatch.delenv("TAKANAWA_DOUBLE")
    r = refinement(cod_id, edit=tie_occupancies)
    r.evaluate()
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        r.run(6)
    assert not r.single.on and "scale factor" in r.single.reason and "cycle 1," in r.single.reason
    assert "double precision from now on" in caplog.text
    assert r.ls.regularized_columns == columns
    assert r.fvar() == pytest.approx(expected, abs=1e-9)
    assert values_and_su(r).keys() == values_and_su(reference).keys()


def test_a_column_is_identified_when_it_keeps_a_ten_thousandth_of_its_diagonal():
    before = np.array([4.0, 2.0, 0.0, 1.0])
    single.require_identified(np.array([4.0, 1e-4 * 2.0, 0.0, 1.0]), before, "a test")       # a column with no derivative is exact
    for lost in (np.array([4.0, 0.9999e-4 * 2.0, 0.0, 1.0]), np.array([4.0, 2.0, 0.0, 0.0]), np.array([4.0, 2.0, 0.0, -1.0])):
        with pytest.raises(single.LostColumn, match="a test: column"):
            single.require_identified(lost, before, "a test")


@needs
def test_the_cycle_that_lost_a_column_is_made_again_in_double_and_the_rest_follow(monkeypatch, caplog):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    reference = refinement("2243923")
    reference.evaluate()
    reference.run(4)
    expected = values_and_su(reference)
    monkeypatch.delenv("TAKANAWA_DOUBLE")
    original = single.require_identified
    calls = []

    def lose_in_the_second_cycle(after, before, what):
        calls.append(what)
        if len(calls) == 2:
            raise single.LostColumn("a made-up column")
        original(after, before, what)
    monkeypatch.setattr(single, "require_identified", lose_in_the_second_cycle)
    r = refinement("2243923")
    r.evaluate()
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        r.run(4)
    assert len(r.cycles) == 4 and not r.single.on and r.single.reason == "cycle 2, a made-up column"
    assert len(calls) == 2          # cycles 2, 3 and 4 were made in double: nothing was asked of them
    found = values_and_su(r)
    assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 0.01
    # a double refinement that is run from the start is not asked
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    del calls[:]
    r = refinement("2243923")
    r.evaluate()
    r.run(2)
    assert not calls


# ---- the su of the last cycle (the matrix of the final structure has no Cholesky factor) are from a double matrix ----------

CHOLESKY = "scitbx Error: normal_equations.h(161): SCITBX_ASSERT(!cholesky.failure) failure in index: 9"


class SingularFinalMatrix:
    """The least-squares object of the final structure, whose normal matrix scitbx cannot factorise."""

    def __init__(self, ls):
        self._ls = ls

    def covariance_matrix(self, *args, **kwargs):
        raise RuntimeError(CHOLESKY)

    def __getattr__(self, name):
        return getattr(self._ls, name)


def singular_final_matrix(monkeypatch):
    original = Refinement.covariance_ls
    monkeypatch.setattr(Refinement, "covariance_ls", lambda self: SingularFinalMatrix(original(self)))


def diagonal(packed):
    return np.array(packed.matrix_packed_u_diagonal())


@needs
@pytest.mark.parametrize("name", ["exti", "swat", "twin1", "exti+twin1", "dw"])
def test_the_su_of_the_last_cycle_are_made_from_a_double_matrix(monkeypatch, name):
    """One cycle, so that both routes start from the same structure: the matrix of the last cycle made again in double is the
    double route's, to the last bit; the matrix of the cycle itself (float) is 1e-7 off.  The path of the rows (EXTI, SWAT,
    twin components, the Debye-Waller correction) is that of the cycle."""
    singular_final_matrix(monkeypatch)
    cod_id, arguments, setup = PATHS[name]
    found = {}
    for double in (True, False, "the matrix of the cycle"):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double is True else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        if double == "the matrix of the cycle":
            monkeypatch.setattr(Refinement, "_last_cycle_in_double", lambda self: self._last_cycle)
        r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
        r.evaluate()
        r.run(1)
        r.evaluate()
        found[double] = diagonal(r.full_covariance())
        assert r.covariance_of_last_cycle and r.single.on is (double is not True)
    used = found[True] > 1e-12 * found[True].max()
    assert used.sum() > 50
    assert np.abs(found[False][used] / found[True][used] - 1).max() < 1e-12
    assert np.abs(found["the matrix of the cycle"][used] / found[True][used] - 1).max() > 1e-8


@needs
@pytest.mark.parametrize("name", ["exti", "swat", "twin1", "exti+twin1", "dw"])
def test_the_state_of_the_refinement_is_the_same_after_the_matrix_of_the_last_cycle_was_made_again(monkeypatch, name):
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    singular_final_matrix(monkeypatch)
    cod_id, arguments, setup = PATHS[name]
    r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
    r.evaluate()
    r.run(3)
    r.evaluate()
    r.build_covariance()

    def state():
        xs = r.model.xray_structure
        return {"scatterers": [(tuple(s.site), tuple(s.u_star), s.u_iso, s.occupancy, str(s.flags.use_u_aniso()))
                               for s in xs.scatterers()],
                "fvar": r.fvar(), "extinction": None if r.extinction is None else r.extinction.value,
                "basf": [c.value for c in r.basf_fractions], "swat": None if r.swat is None else r.swat.values,
                "swat parameters": None if r.swat is None else [id(p) for p in r.swat.parameters],
                "scale": (r.scale, r.cycle_scale, r.ls.scale_factor()), "held": dict(r._held),
                "objects": (id(r.ls), id(r.reparametrisation), id(r._covariance_ls)), "clamp": r.swat and r.swat.clamp,
                "statistics": r._statistics()}
    before = state()
    r.full_covariance()
    r.free_variable_su()
    assert r.covariance_of_last_cycle and r.single.on
    assert state() == before


@needs
@pytest.mark.parametrize("stop_after", [False, True])
def test_the_files_are_the_same_with_the_su_of_the_last_cycle_made_again(tmp_path, monkeypatch, stop_after):
    """The .res, the .fcf and the statistics of the .lst are those of a run whose final matrix could be factorised, and the
    .lst has the warning of the last cycle's matrix; so it is where name.fin stops the run after the first cycle."""
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    deposit = cifref.read_deposit(COD / "2243923.cif")
    texts = {}

    def run(name, singular):
        folder = tmp_path / name
        folder.mkdir()
        (folder / "x.ins").write_text(shelxl.edited(deposit.res_text, drop=DROP, ls_cycles=4, add=["BOND"]), encoding="latin-1")
        (folder / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
        with monkeypatch.context() as patched:
            if singular:
                singular_final_matrix(patched)
            if stop_after:      # name.fin appears while the first cycle runs
                patched.setattr(job, "_name_fin_requests_stop", lambda stop_file: lambda: True)
            assert job.run(str(folder / "x"), threads=2, stream=io.StringIO()) == 0
        texts[name] = {suffix: [line for line in (folder / ("x" + suffix)).read_text(encoding="latin-1").splitlines()
                                if "created by" not in line and "emory" not in line and "x -a" not in line
                                and not re.search(r"\d\d:\d\d:\d\d|elapsed|^\s+\d+\.\d\d: ", line)]
                       for suffix in (".res", ".lst", ".fcf")}
    run("ok", False)
    run("singular", True)
    assert texts["ok"][".res"] == texts["singular"][".res"]
    assert texts["ok"][".fcf"] == texts["singular"][".fcf"]
    statistics = lambda lines: [line for line in lines if re.match(r"\s*(R1 =|wR2 =|GooF|Goodness|Final R|.*Max\. shift)", line)]
    assert statistics(texts["ok"][".lst"]) and statistics(texts["ok"][".lst"]) == statistics(texts["singular"][".lst"])
    assert len([line for line in texts["ok"][".lst"] if "Mean shift" in line]) == (1 if stop_after else 4)
    assert any(job.LAST_CYCLE_COVARIANCE_WARNING in line for line in texts["singular"][".lst"])
    assert not any(job.LAST_CYCLE_COVARIANCE_WARNING in line for line in texts["ok"][".lst"])


@needs
def test_a_column_that_overflows_float32_gives_no_warning_and_the_sums_are_made_again_in_double(monkeypatch, caplog):
    """The columns that the corrections add to the float32 rows in numpy (EXTI, SWAT, BASF) can leave float's range where the
    kernel's rows do not: numpy then warns of an overflow of a number that the build throws away (its sums are not finite, and
    are made again in double): no warning of that."""
    import warnings
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    original = native_rows.Correction.chain

    def chain_with_a_large_column(self, start, end, i, m, design):
        original(self, start, end, i, m, design)
        design[:, 0] += 1e50 * np.ones(len(design))         # beyond float32, a number in double
    monkeypatch.setattr(native_rows.Correction, "chain", chain_with_a_large_column)
    cod_id, arguments, setup = PATHS["exti"]
    r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
    r._setup()
    r._set_weighting()
    with warnings.catch_warnings(), caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        warnings.simplefilter("error")
        r.ls.build_up()
    assert "not finite" in caplog.text and not r.ls.built_single
    assert np.isfinite(np.asarray(r.ls.normal_matrix_packed_u())).all()


@needs
def test_the_columns_after_linear_constraints_are_asked_for_too_and_a_lost_one_makes_the_cycle_double(tmp_path, monkeypatch, caplog):
    """U11 of CO1 is a free variable's (a linear constraint of the U): the matrix of the independent parameters is T^T N T, and
    a column that the constraints leave nothing of is float noise as one that the scale factor leaves nothing of is."""
    from test_linear_constraints import _bounds_refinement
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    original = single.require_identified
    asked = []

    def record(after, before, what):
        asked.append(what)
        original(after, before, what)
    monkeypatch.setattr(single, "require_identified", record)
    r = _bounds_refinement(tmp_path, "31.0", "0.04", limse=15)
    assert r._linear_transform is not None
    r.run(2)
    assert r.single.on and "after the linear constraints" in asked and "after the scale factor was taken out" in asked
    (tmp_path / "b").mkdir()

    def lose(after, before, what):
        if what == "after the linear constraints":
            raise single.LostColumn("%s: a made-up column" % what)
        original(after, before, what)
    monkeypatch.setattr(single, "require_identified", lose)
    r = _bounds_refinement(tmp_path / "b", "31.0", "0.04", limse=15)
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        r.run(2)
    assert len(r.cycles) == 2 and not r.single.on and "after the linear constraints" in r.single.reason
    assert "double precision from now on" in caplog.text


# ---- a column whose derivative is 0 where the terms cancel: the float rows have only their noise in it --------------------

def cancelling_input(name):
    """(.ins, .hkl) of a made-up structure with a column whose derivative is 0 (the data of the whole structure, 3 % noise):
    A: P2(1), the model is the one heavy atom (Fe) of seven, so that the coordinate along the polar axis has no derivative
    (one atom has all the phase along y); B, C: P1, S + 4 C placed centrosymmetrically about a centre that is not the origin,
    without anomalous scattering, so that the coordinates of the S atom at the centre have no derivative.  `_aniso`: ANIS."""
    import random
    import fourier_synth as fs
    from cctbx import sgtbx
    kind, _, adp = name.partition("_")
    if kind == "A":
        sg, cell = sgtbx.space_group_info("P 1 21 1").group(), (8.1, 9.3, 11.2, 90.0, 101.5, 90.0)
        rng = random.Random(11)
        light = [(rng.choice(["C", "N", "O"]), [rng.random() for _ in range(3)], 1.0) for _ in range(6)]
        heavy = ("FE", [0.21, 0.2, 0.31], 1.0)
        model, data = [heavy], [heavy] + light
    else:
        sg, cell = sgtbx.space_group_info("P 1").group(), (7.3, 8.1, 9.4, 90.0, 90.0, 90.0)
        centre = (0.137, 0.261, 0.423)

        def at(v):
            return [round((c + x) % 1.0, 5) for c, x in zip(centre, v)]

        def pair(element, v):
            return [(element, at(v), 1.0), (element, at([-x for x in v]), 1.0)]
        model = data = [("S", at((0.0, 0.0, 0.0)), 1.0)] + pair("C", (0.41, 0.12, 0.05)) + pair("C", (0.33, 0.37, 0.22))
    hkl = fs.hkl_text(fs.ins_text(cell, sg, data, False, ls=0).replace("FMAP 2\nPLAN 20\n", ""), 0.8, 3)
    ins = fs.ins_text(cell, sg, model, False, ls=4).replace("FMAP 2\nPLAN 20\n", "")
    return (ins.replace("L.S. 4", "L.S. 4\nANIS") if adp == "aniso" else ins), hkl


def refinement_of_text(ins, hkl):
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, damping=0.7, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)


@needs
@pytest.mark.parametrize("name", ["A_iso", "A_aniso", "B_iso", "C_aniso"])
def test_a_column_of_float_noise_makes_the_cycle_double_and_the_run_is_the_double_run(monkeypatch, caplog, name):
    """The derivative of the intensity along such a column is 0 where the terms of the rows cancel, and the float rows have the error
    of the terms (1e-7 of them) in it: a diagonal of about 1e-15 of the largest, which is above D-50's floor (eps64 n max diag)
    for the parameters of such a structure.  The refinement from the start of the double run moved a coordinate to y = -6900, and
    wR2 0.76 against 0.086; the rows of a sample of the reflections are made in double too, and the column that has no digit in
    float (a relative error of 1e8 where the others have 5e-7) makes the cycle, and the rest, double."""
    ins, hkl = cancelling_input(name)
    results = {}
    for double in (True, False):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        r = refinement_of_text(ins, hkl)
        r.evaluate()
        with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
            r.run(4)
        sites = [tuple(s.site) + tuple(s.u_star) + (s.u_iso,) for s in r.model.xray_structure.scatterers()]
        results[double] = (sites, r.ls.regularized_columns, r.evaluate().wr2, r.fvar())
    assert not r.single.on and "float rows" in r.single.reason and "cycle 1," in r.single.reason
    assert "double precision from now on" in caplog.text
    (sites_d, columns_d, wr2_d, fvar_d), (sites_s, columns_s, wr2_s, fvar_s) = results[True], results[False]
    assert columns_s == columns_d
    assert np.abs(np.array(sites_s) - np.array(sites_d)).max() < 1e-9
    assert wr2_s == pytest.approx(wr2_d, abs=1e-9) and fvar_s == pytest.approx(fvar_d, abs=1e-9)
    assert all(abs(v) < 5 for site in sites_s for v in site[:3])        # (y = -6900 without the check)


def test_a_column_of_the_float_rows_is_asked_for_its_digits_to_a_relative_error_of_a_thousandth():
    # a column that is 0 in both is exact; errors of 1e-7 and 0.99e-3 (relative, so squared in the sums) pass
    single.require_digits(np.array([0.0, 1e-14, (0.99e-3) ** 2]), np.array([0.0, 1.0, 1.0]), "a test")
    for error, signal in ((1.01e-3 ** 2, 1.0), (4.0, 1.0), (1e-30, 0.0)):       # the last is noise where the double rows are 0
        with pytest.raises(single.LostColumn, match="a test: column 1 of the float rows has a relative error of"):
            single.require_digits(np.array([0.0, error]), np.array([1.0, signal]), "a test")


@needs
def test_the_sample_of_the_rows_is_in_the_data_whatever_its_size():
    for n in (1, 3, 96, 97, 387, 100000):
        for start, end in native_rows.sample_ranges(n):
            assert 0 <= start < end <= n
    assert native_rows.sample_ranges(96) == [(0, 96)] and len(native_rows.sample_ranges(100000)) == 12


@needs
@pytest.mark.parametrize("name", ["exti", "swat", "twin1", "dw"])
def test_no_column_of_an_ordinary_input_goes_double_on_account_of_its_rows(monkeypatch, name):
    """The columns of the float rows of the inputs of the other tests have a relative error of 1e-7 to 1e-6 (the sample is the
    rows of 96 reflections or fewer): 1000 times under what makes a cycle double, and 1e12 under what float noise in a column gives."""
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    seen = []
    original = single.require_digits

    def record(error, signal, what):
        with np.errstate(divide="ignore", invalid="ignore"):
            seen.append(float(np.sqrt(np.max(np.where(signal > 0, error / signal, np.where(error > 0, np.inf, 0.0))))))
        original(error, signal, what)
    monkeypatch.setattr(single, "require_digits", record)
    cod_id, arguments, setup = PATHS[name]
    r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
    r.evaluate()
    r.run(2)
    assert r.single.on and seen and max(seen) < 1e-5


@needs
def test_the_su_made_again_for_the_last_cycle_are_those_of_the_cycle_that_is_last_now(monkeypatch):
    """full_covariance keeps the matrix that it made again: one more cycle makes it another (`Refinement.cycle` forgets it)."""
    singular_final_matrix(monkeypatch)
    cod_id, arguments, setup = PATHS["exti"]
    found = {}
    for double in (True, False):
        monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
        r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
        r.evaluate()
        r.run(1)
        r.evaluate()
        first = diagonal(r.full_covariance())
        assert (r._last_cycle_double is not None) is (not double)
        r.run(1)
        r.evaluate()
        assert r._last_cycle_double is None             # the new cycle's: not made again yet
        found[double] = (first, diagonal(r.full_covariance()))
    used = found[True][1] > 1e-12 * found[True][1].max()
    assert np.abs(found[False][1][used] / found[True][1][used] - 1).max() < 1e-6       # that of the cycle that is last
    assert np.abs(found[False][1][used] / found[False][0][used] - 1).max() > 1e-4       # not the su of the first cycle's matrix
