"""takanawa's C++ kernel (native/rows.cpp) against smtbx and the route without it.  The structures are those of
tests/data/cod, which are in git; without the library (scripts/build_native.sh) the tests skip themselves, except
where TAKANAWA_REQUIRE_NATIVE is set (GitHub Actions)."""

import ctypes
import hashlib
import io
import os
import sys
import threading
from pathlib import Path

import numpy as np
import pytest
from cctbx import miller
from cctbx.array_family import flex

from takanawa import blas, fork_blocks, job, lapack, native_rows, reflections
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build

COD = Path(__file__).parents[1] / "data" / "cod"
DROP = {"ACTA", "EXTI", "TWIN", "BASF"}


def test_the_library_is_there_where_it_must_be():
    if os.environ.get("TAKANAWA_REQUIRE_NATIVE"):
        assert native_rows.LIB is not None
        assert blas.dsyrk() is not None and blas.ssyrk() is not None and lapack.functions() is not None


def test_the_library_is_built_from_the_source_beside_it():
    if native_rows.LIB is None:
        pytest.skip("the C++ kernel is not built")
    source = Path(native_rows.__file__).parent / "native" / "rows.cpp"
    assert native_rows.LIB.tk_source().decode() == hashlib.sha256(source.read_bytes()).hexdigest()[:16], (
        "run scripts/build_native.sh")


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
def test_the_equations_are_those_without_the_kernel(monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")      # the double route against the route without the kernel (single.py)
    results = []
    for native in (True, False):
        r = refinement("2244034")
        if not native:
            r.ls.native = None
        r.ls.build_up()
        results.append((np.array(r.ls.normal_matrix_packed_u()), np.array(r.ls.opposite_of_gradient()),
                        r.ls.scale_factor(), np.array(r.ls.weights)))
    (matrix, rhs, k, w), (matrix_0, rhs_0, k_0, w_0) = results
    assert np.abs(matrix - matrix_0).max() < 1e-12 * np.abs(matrix_0).max()
    # (the right-hand side is a sum with cancellation: its difference between the two routes is 1e-10 of its largest element at
    # the weights of one scale factor and 1.05e-10 at those of another, so the bound is 3 times the noise that was seen)
    assert np.abs(rhs - rhs_0).max() < 3e-10 * np.abs(rhs_0).max()
    assert abs(k - k_0) < 1e-13 * k_0
    assert np.abs(w / w_0 - 1).max() < 1e-12


@needs
@pytest.mark.parametrize("float32", [False, True], ids=["double", "single"])
def test_the_sums_have_the_same_bits_with_any_number_of_threads(float32):
    r = refinement("2244034")
    r.ls.reparametrisation.linearise()
    r.ls.reparametrisation.store()
    kernel = native_rows._kernel(r.ls, True)
    fo = r.ls.native["fo"]
    results = []
    for workers in (1, 2, 3, 8, 8):
        with blas.threads(1):
            def make_rows(start, end, design):
                i = kernel.rows(start, end, design)[1]
                return 1 / (1 + i), i
            normal, yo, yc = native_rows.normal_sums(kernel.n_rows, fo, make_rows, workers, 300, float32)
        results.append((normal, yo, yc))
    for result in results[1:]:
        assert all(np.array_equal(a, b) for a, b in zip(result, results[0]))


@needs
def test_the_structure_factors_are_those_of_cctbx():
    xs = refinement("2022948").model.xray_structure
    ms = miller.build_set(xs.crystal_symmetry(), True, d_min=1.2)
    expected = np.array(ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data())
    assert np.abs(native_rows.structure_factors(xs, ms.indices()) - expected).max() < 1e-12 * np.abs(expected).max()


@needs
def test_the_threads_of_the_blas_are_set_and_put_back():
    if blas.dsyrk() is None:
        pytest.skip("no OpenBLAS or MKL in the process")

    def counts():
        return [getattr(library, name)() for library in blas.libraries()
                for name in ("openblas_get_num_threads", "MKL_Get_Max_Threads") if hasattr(library, name)]
    before = counts()
    with blas.threads(1):
        assert counts() == [1] * len(before) != []
    assert counts() == before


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
@pytest.mark.parametrize("chunk", [1, 700, 5000, 10 ** 9])
def test_the_packed_triangle_is_copied_a_piece_at_a_time(monkeypatch, chunk):
    """lapack.unpack_upper and pack_upper copy the triangle in pieces of CHUNK elements (a row at least): whatever the size of the
    piece, the numbers are those of the whole."""
    monkeypatch.setattr(lapack, "CHUNK", chunk)
    n = 150
    a = np.random.default_rng(chunk).normal(size=(n, n))
    pieces = list(lapack._row_chunks(n))
    assert sum(count for _, _, count in pieces) == n * (n + 1) // 2 and pieces[0][0] == 0 and pieces[-1][1] == n
    assert all(end > first for first, end, _ in pieces) and (len(pieces) > 1 or chunk > 10 ** 6)
    dense = np.zeros((n, n))
    lapack.unpack_upper(flex.double(a[np.triu_indices(n)]), n, dense)
    assert np.array_equal(np.triu(dense), np.triu(a))
    assert np.array_equal(np.array(lapack.pack_upper(dense, n)), a[np.triu_indices(n)])


def test_the_threads_are_fewer_where_the_memory_is_small(monkeypatch):
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: 2 ** 30)
    assert native_rows.threads_that_fit(8, 500, 1000) == 8
    assert 1 < native_rows.threads_that_fit(8, 4000, 2048) < 8
    assert native_rows.threads_that_fit(8, 40000, 2048) == 1
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: None)
    assert native_rows.threads_that_fit(8, 40000, 2048) == 8


@needs
def test_the_avx2_library_gives_the_bits_of_the_other(monkeypatch):
    folder = Path(native_rows.__file__).parent
    names = sorted(folder.glob("_rows*" + native_rows.SUFFIXES.get(sys.platform, ".so")))
    if len(names) < 2 or not native_rows.CPU_FEATURES.get("AVX2"):
        pytest.skip("one library only")
    r = refinement("2022948")
    r.ls.reparametrisation.linearise()
    r.ls.reparametrisation.store()
    kernel = native_rows._kernel(r.ls, True)
    results = []
    for features in ({"AVX2": True}, {}):
        monkeypatch.setattr(native_rows, "CPU_FEATURES", features)
        monkeypatch.setattr(native_rows, "LIB", native_rows._load())
        design = np.empty((500, kernel.n_rows))
        rows32 = np.empty((500, kernel.n_rows), dtype=np.float32)       # the float kernel of single.py too
        results.append((*kernel.rows(0, 500, design), design, *kernel.rows(0, 500, rows32), rows32))
    assert all(np.array_equal(a, b) for a, b in zip(*results))


@needs
def test_ctrl_c_ends_the_threads_before_it_is_raised():
    main, ended, waiting = threading.main_thread().ident, [], threading.Event()

    def work(block, state):
        if block == 0:
            ctypes.pythonapi.PyThreadState_SetAsyncExc(ctypes.c_ulong(main), ctypes.py_object(KeyboardInterrupt))
        waiting.wait(0.3)
        ended.append(block)
    with pytest.raises(KeyboardInterrupt):
        native_rows.run_blocks(work, 100, 4, waiting.set)
    assert 0 < len(ended) < 100
    assert not [t for t in threading.enumerate() if t.daemon and t.name.endswith("(loop)")]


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

    def make_rows(start, end, design):
        i = kernel.rows(start, end, design)[1]
        if start == bad * 50:
            raise ValueError("the weights of block %d" % bad)
        return np.ones(end - start), i
    with pytest.raises(ValueError, match="the weights of block %d" % bad):
        native_rows.normal_sums(kernel.n_rows, fo, make_rows, 4, 50)


@needs
def test_a_run_writes_the_files_of_the_route_without_the_kernel(tmp_path, monkeypatch):
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")      # the double route of the kernel: the text of the .res is the same (single.py)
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
        text = (folder / "x.res").read_text(encoding="latin-1")
        texts[name] = [line for line in text.splitlines() if " at " not in line]      # the time of the run
    assert texts["kernel"] == texts["smtbx"]
