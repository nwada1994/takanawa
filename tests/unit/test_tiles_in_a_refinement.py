"""The product of a block made in tiles (src/takanawa/product_tiles.py, D-159) in the places where it is used: a refinement of a
structure (the cycles, the final su), the paths of the rows that add terms (extinction, a twin), the safeguards of single precision
(sums that are not finite, a column that the scale factor leaves nothing of), and the edges of the layout (a tile one column wide, a
BLAS without the matrix product, no block of reflections).  A matrix that is one tile in the program (3072 parameters or fewer) is cut
in small tiles here (`small_tiles`), so that the structures of tests/data/cod, with their 67 to 514 parameters, go through the tiles."""

import logging
import threading
import time
from pathlib import Path

import numpy as np
import pytest

from takanawa import blas, job, native_rows, product_tiles, single
from takanawa.dev import cifref, shelxl
from test_fork_blocks import PATHS, refinement_of, _model_of
from test_product_tiles import needs, reference, rows_of, small_tiles, sums
from test_single_product import refinement, tie_occupancies, values_and_su


@pytest.fixture(autouse=True)
def the_cpu_route(monkeypatch):
    """The CPU's route: TAKANAWA_GPU=always in the environment (the whole suite on the card) must not take the product from it."""
    monkeypatch.delenv("TAKANAWA_GPU", raising=False)


@pytest.fixture
def tiles_seen(monkeypatch):
    """The tiles (i0, i1, j0, j1) of the products that are made, in order."""
    seen = []
    original = product_tiles.product

    def spy(design, i0, i1, j0, j1, out):
        seen.append((i0, i1, j0, j1))
        return original(design, i0, i1, j0, j1, out)
    monkeypatch.setattr(product_tiles, "product", spy)
    return seen


def a_run(cod_id, cycles, tiles, monkeypatch, edit=None):
    """(values and su of the structure, the refinement) after `cycles` cycles; the matrix is cut in tiles of 128 or fewer, or one tile."""
    with monkeypatch.context() as patch:
        if tiles:
            small_tiles(patch, tile=128, whole=200)
        r = refinement(cod_id, edit=edit)
        r.evaluate()
        r.run(cycles)
        return values_and_su(r), r


@needs
@pytest.mark.parametrize("double", [False, True], ids=["single", "double"])
def test_a_structure_of_514_parameters_in_tiles_is_refined_and_gets_its_su_as_in_one_tile(monkeypatch, tiles_seen, double):
    """build, the cycles, the Cholesky factor, the covariance matrix and the su (a fresh build in double at the end): the same
    values and su as the matrix made whole, to the rounding of the product (float's, in a cycle in single precision)."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    whole, _ = a_run("2023249", 2, False, monkeypatch)
    assert set(tiles_seen) == {(0, 514, 0, 514)}        # one tile
    del tiles_seen[:]
    cut, r = a_run("2023249", 2, True, monkeypatch)
    assert r.single.on is not double
    assert len({(i0, j0) for i0, _, j0, _ in tiles_seen}) == 15 and any(i0 != j0 for i0, _, j0, _ in tiles_seen)    # 5 x 6 / 2
    assert cut.keys() == whole.keys()
    keys = [k for k, (_, su) in whole.items() if su > 0]
    assert len(keys) > 300
    assert max(abs(cut[k][0] - whole[k][0]) / whole[k][1] for k in keys) < (1e-3 if not double else 1e-9)
    assert max(abs(cut[k][1] / whole[k][1] - 1) for k in keys) < (1e-4 if not double else 1e-9)


@needs
@pytest.mark.parametrize("name", ["exti", "twin1"])
@pytest.mark.parametrize("double", [False, True], ids=["single", "double"])
def test_the_rows_of_the_extinction_and_of_a_twin_are_summed_in_tiles_as_whole(monkeypatch, tiles_seen, name, double):
    """The normal equations of the paths that add terms to the rows (an extinction correction, the components of a twin) made in
    tiles: the matrix and the gradient of the first cycle are those of the matrix made whole to the rounding of the product."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    cod_id, arguments, setup = PATHS[name]
    results = []
    for tiles in (False, True):
        with monkeypatch.context() as patch:
            if tiles:
                small_tiles(patch, tile=32, whole=40)
            r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
            assert r.ls.built_single is not double
            results.append((np.array(r.ls.normal_matrix_packed_u()), np.array(r.ls.opposite_of_gradient())))
    assert any(i0 != j0 for i0, _, j0, _ in tiles_seen)
    assert len(results[0][0]) == len(results[1][0]) > 1500
    scale = np.abs(results[0][0]).max()
    assert np.abs(results[1][0] - results[0][0]).max() <= (3e-6 if not double else 1e-12) * scale
    assert np.abs(results[1][1] - results[0][1]).max() <= (3e-6 if not double else 1e-12) * np.abs(results[0][1]).max()


@needs
@pytest.mark.parametrize("double", [False, True], ids=["single", "double"])
def test_the_rows_of_hklf5_data_are_summed_in_tiles_as_whole(monkeypatch, tmp_path, tiles_seen, double):
    """HKLF 5 (2023298: two domains, 2745 measurements, 49 parameters, tiles of 16: the last one a column wide)."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1") if double else monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    deposit = cifref.read_deposit(Path(__file__).parents[1] / "data" / "cod" / "hklf5" / "2023298.cif")
    (tmp_path / "x.ins").write_text(shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=0), encoding="latin-1")
    (tmp_path / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
    results = []
    for tiles in (False, True):
        with monkeypatch.context() as patch:
            if tiles:
                small_tiles(patch, tile=16, whole=20)
            r = job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res", strict=True).refinement
            assert r.hklf5 is not None
            r._setup()
            r._set_weighting()
            r.ls.build_up()
            assert r.ls.built_single is not double
            results.append((np.array(r.ls.normal_matrix_packed_u()), np.array(r.ls.opposite_of_gradient())))
    assert any(i0 != j0 for i0, _, j0, _ in tiles_seen) and len({i1 - i0 for i0, i1, _, _ in tiles_seen}) > 1     # tiles, and an edge
    scale = np.abs(results[0][0]).max()
    assert np.abs(results[1][0] - results[0][0]).max() <= (3e-6 if not double else 1e-12) * scale
    assert np.abs(results[1][1] - results[0][1]).max() <= (3e-6 if not double else 1e-12) * np.abs(results[0][1]).max()


@needs
@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_tiles_off_the_diagonal_that_are_not_finite_make_the_build_again_in_double(monkeypatch, caplog, bad):
    """Only the tiles that are not on the diagonal of the matrix (sgemm) give a number that is not finite: the sums are, and the
    build is made again in double, as when the whole product does (test_single_product.py)."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    small_tiles(monkeypatch, tile=32, whole=40)
    reference_run = refinement("2243923")
    reference_run.evaluate()
    reference_run.run(3)
    expected = values_and_su(reference_run)
    monkeypatch.delenv("TAKANAWA_DOUBLE")
    original = product_tiles.product
    broken = []

    def product(design, i0, i1, j0, j1, out):
        original(design, i0, i1, j0, j1, out)
        if design.dtype == np.float32 and i0 != j0:
            out[0, 0] = bad
            broken.append((i0, j0))
    monkeypatch.setattr(product_tiles, "product", product)
    r = refinement("2243923")
    r.evaluate()
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        r.run(3)
    assert broken and r.single.on and len(r.cycles) == 3 and "not finite" in caplog.text
    found = values_and_su(r)
    assert max(abs(found[k][0] - expected[k][0]) / expected[k][1] for k in expected if expected[k][1] > 0) < 1e-9


@needs
def test_a_column_that_the_scale_factor_leaves_nothing_of_is_found_in_the_packed_tiles(monkeypatch, caplog):
    """`single.LostColumn` (`require_identified`, asked of the diagonal of the packed matrix before and after the scale factor is
    taken out) with the matrix in tiles: the cycle is made again in double, FVAR 2 stays at 0.98 (test_single_product.py)."""
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    small_tiles(monkeypatch, tile=32, whole=40)
    r = refinement("2022948", edit=tie_occupancies)
    r.evaluate()
    with caplog.at_level(logging.DEBUG, logger="takanawa.single"):
        r.run(6)
    assert not r.single.on and "scale factor" in r.single.reason and "cycle 1," in r.single.reason
    assert "double precision from now on" in caplog.text
    assert r.ls.regularized_columns and r.fvar()[1] == pytest.approx(0.98, abs=1e-9)


# ---- the edges of the layout and of the sums -------------------------------------------------------------------------------

@needs
@pytest.mark.parametrize("float32", [True, False], ids=["single", "double"])
def test_a_tile_one_column_wide_at_the_edge(monkeypatch, float32):
    small_tiles(monkeypatch, tile=16, whole=20)
    for p in (33, 49):
        edges = product_tiles.layout(p)
        assert np.diff(edges)[-1] == 1 and len(edges) == len(range(0, p, 16)) + 1
        fo, make_rows = rows_of(p, 300)
        expected = reference(p, fo, make_rows, 64, float32)
        with blas.threads(1):
            for threads in (1, 4):
                found = sums(p, fo, make_rows, threads, 64, float32)
                scale = np.abs(expected[0]).max()
                assert np.abs(found[0] - expected[0]).max() <= (3e-6 if float32 else 1e-12) * scale
                assert np.array_equal(found[1], expected[1]) and np.array_equal(found[2], expected[2])


@needs
@pytest.mark.parametrize("missing", ["sgemm", "dgemm", "ssyrk", "dsyrk"])
def test_without_a_function_of_the_blas_the_matrix_is_one_tile(monkeypatch, missing):
    """What the tiles need is the matrix product and the update of a symmetric matrix, in both precisions: with one of the four
    missing the product is made whole (the layout is one tile), whatever the size, and it is what it was."""
    small_tiles(monkeypatch, tile=16, whole=20)
    assert len(product_tiles.layout(60)) > 2
    monkeypatch.setattr(blas, missing, lambda: None)
    assert product_tiles.layout(60) == [0, 60]
    fo, make_rows = rows_of(60, 300)
    for float32 in (True, False):
        if missing == ("ssyrk" if float32 else "dsyrk"):        # (the whole product falls back to numpy's: not the ssyrk of the reference)
            continue
        expected = reference(60, fo, make_rows, 64, float32)
        with blas.threads(1):
            found = sums(60, fo, make_rows, 3, 64, float32)
        assert all(np.array_equal(a, b) for a, b in zip(found, expected))


@needs
@pytest.mark.parametrize("float32", [True, False], ids=["single", "double"])
def test_no_block_of_reflections_gives_a_sum_of_zeros(monkeypatch, float32):
    for tiles in (False, True):
        if tiles:
            small_tiles(monkeypatch, tile=16, whole=20)
        p = 50
        fo, make_rows = rows_of(p, 0)
        before = threading.active_count()
        with blas.threads(1):
            found = sums(p, fo, make_rows, 4, 64, float32)
        assert [len(a) for a in found] == [p * (p + 1) // 2, p, p] and not any(a.any() for a in found)
        assert threading.active_count() == before
        assert product_tiles.plan(p, 0, 4, 64, float32, None)[0] == 1


@needs
@pytest.mark.parametrize("bad", [0, 3, 8])
def test_an_exception_in_the_product_of_a_tile_is_the_one_that_is_raised(monkeypatch, bad):
    """(the failure of a block of rows is in test_product_tiles.py): the threads that wait end, and the error is the first one."""
    small_tiles(monkeypatch)
    p, n, block = 300, 1500, 128
    fo, rows = rows_of(p, n, shaky=0.01)
    original = product_tiles.product
    counted = [0]
    lock = threading.Lock()

    def product(design, i0, i1, j0, j1, out):
        with lock:
            counted[0] += 1
            number = counted[0]
        if number == 1 + bad * 4:
            raise ValueError("the product of tile number %d" % number)
        return original(design, i0, i1, j0, j1, out)
    monkeypatch.setattr(product_tiles, "product", product)
    before = threading.active_count()
    with blas.threads(1), pytest.raises(ValueError, match="the product of tile number"):
        sums(p, fo, rows, 6, block, True)
    deadline = time.time() + 5
    while threading.active_count() > before and time.time() < deadline:
        time.sleep(0.05)
    assert threading.active_count() == before
