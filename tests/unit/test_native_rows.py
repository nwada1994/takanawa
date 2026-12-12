"""takanawa's C++ kernel (native/rows.cpp) against smtbx and the route without it.  The structures are those of
tests/data/cod, which are in git; without the library (scripts/build_native.sh) the tests skip themselves, except
where TAKANAWA_REQUIRE_NATIVE is set (GitHub Actions)."""

import io
import os
from pathlib import Path

import numpy as np
import pytest
from cctbx import miller
from cctbx.array_family import flex

from takanawa import fork_blocks, job, lapack, native_rows, reflections
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
DROP = {"ACTA", "EXTI", "TWIN", "BASF"}


def test_the_library_is_there_where_it_must_be():
    if os.environ.get("TAKANAWA_REQUIRE_NATIVE"):
        assert native_rows.LIB is not None


needs = pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")


def refinement(cod_id):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop=DROP)
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)


# a rhombohedral centric group (three centrings), eight operations with translations, C-centred, P1, P-1 with disorder
@needs
@pytest.mark.parametrize("cod_id", ["2243923", "2022948", "2243787", "2244034", "2023249"])
def test_the_rows_are_those_of_smtbx(cod_id):
    r = refinement(cod_id)
    ls = r.ls
    ls.reparametrisation.linearise()
    ls.reparametrisation.store()
    indices = ls.observations.fo_sq.indices()[:300]
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    kernel = native_rows.Kernel(native_rows.Structure(ls.xray_structure, indices), ls.xray_structure, jac)
    design = np.empty((300, jac.n_rows))
    f, intensity = kernel.rows(0, 300, design)
    expected = np.empty_like(design)
    f_expected = np.empty(300, dtype=complex)
    for row, h in enumerate(indices):
        ls.one_h_linearisation.linearise(h)
        f_expected[row] = ls.one_h_linearisation.f_calc
        expected[row] = (jac * ls.one_h_linearisation.grad_observable).as_numpy_array()
    scale = np.maximum(np.abs(expected).max(axis=0), 1e-300)
    assert np.abs(f - f_expected).max() < 1e-12 * np.abs(f_expected).max()
    assert np.abs(intensity - np.abs(f_expected) ** 2).max() < 1e-12 * intensity.max()
    assert (np.abs(design - expected) / scale).max() < 1e-11


@needs
def test_the_equations_are_those_without_the_kernel_and_do_not_depend_on_the_threads(monkeypatch):
    r = refinement("2244034")
    results = {}
    for name, workers in (("smtbx", 1), ("one", 1), ("three", 3), ("eight", 8)):
        monkeypatch.setattr(fork_blocks.SETTINGS, "workers", workers)
        r._setup()
        if name == "smtbx":
            r.ls.native = None
        r.ls.build_up()
        results[name] = (np.array(r.ls.normal_matrix_packed_u()), np.array(r.ls.opposite_of_gradient()),
                         r.ls.scale_factor(), np.array(r.ls.weights))
    for name in ("three", "eight"):
        for a, b in zip(results["one"], results[name]):
            assert np.array_equal(a, b)
    matrix, rhs, k, w = results["smtbx"]
    assert np.abs(results["one"][0] - matrix).max() < 1e-12 * np.abs(matrix).max()
    assert np.abs(results["one"][1] - rhs).max() < 1e-10 * np.abs(rhs).max()
    assert abs(results["one"][2] - k) < 1e-13 * k
    assert np.abs(results["one"][3] / w - 1).max() < 1e-12


@needs
def test_the_structure_factors_are_those_of_cctbx():
    xs = refinement("2022948").model.xray_structure
    ms = miller.build_set(xs.crystal_symmetry(), True, d_min=1.2)
    expected = np.array(ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data())
    assert np.abs(native_rows.structure_factors(xs, ms.indices()) - expected).max() < 1e-12 * np.abs(expected).max()


@needs
@pytest.mark.parametrize("n", [100, 300, 900])
def test_lapack_solves_as_scitbx_does(n):
    rng = np.random.default_rng(n)
    a = rng.normal(size=(n + 50, n))
    a = a.T @ a
    b = rng.normal(size=n)
    factor = lapack.factorise(flex.double(a[np.triu_indices(n)]), n)
    if factor is None:
        pytest.skip("no OpenBLAS with LAPACK in the process")
    assert np.allclose(a @ np.array(factor.solve(flex.double(b))), b, rtol=0, atol=1e-8)
    inverse = np.zeros((n, n))
    inverse[np.triu_indices(n)] = np.array(factor.inverse())
    inverse = np.triu(inverse) + np.triu(inverse, 1).T
    assert np.allclose(inverse @ a, np.eye(n), atol=1e-8)
    a[n // 2] = a[:, n // 2] = 0.0
    assert lapack.factorise(flex.double(a[np.triu_indices(n)]), n) is None


@needs
def test_a_failure_in_a_thread_is_raised_and_leaves_no_thread_waiting():
    def work(block, state):
        if block == 5:
            raise ValueError("block 5")
    with pytest.raises(ValueError, match="block 5"):
        native_rows.run_blocks(work, 50, 4)


@needs
@pytest.mark.parametrize("bad", [0, 9])
def test_a_block_that_fails_stops_the_sums_with_its_error(bad):
    r = refinement("2243923")
    r.ls.reparametrisation.linearise()
    r.ls.reparametrisation.store()
    kernel = native_rows._kernel(r.ls, True)
    fo = r.ls.native["fo"]

    def weigh(start, end, intensity):
        if start == bad * 50:
            raise ValueError("the weights of block %d" % bad)
        return np.ones(end - start)
    with pytest.raises(ValueError, match="the weights of block %d" % bad):
        native_rows.normal_sums(kernel, fo, weigh, 4, 50)


@needs
def test_a_run_writes_the_files_of_the_route_without_the_kernel(tmp_path, monkeypatch):
    deposit = cifref.read_deposit(COD / "2243923.cif")
    texts = {}
    for name in ("kernel", "smtbx"):
        folder = tmp_path / name
        folder.mkdir()
        (folder / "x.ins").write_text(shelxl.edited(deposit.res_text, drop=DROP), encoding="latin-1")
        (folder / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
        if name == "smtbx":
            monkeypatch.setattr(native_rows, "LIB", None)
        assert job.run(str(folder / "x"), threads=2, stream=io.StringIO()) == 0
        texts[name] = (folder / "x.res").read_text(encoding="latin-1")
    assert texts["kernel"] == texts["smtbx"]
