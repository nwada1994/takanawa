"""The sums of the normal equations over the blocks of reflections, the product of a block made in tiles
(src/takanawa/product_tiles.py, D-159): the layout of the tiles, the memory that the plan asks for, and that the sums are
what they were (one tile: bit for bit), do not depend on the number of threads or on the order the threads finish in, and stop
with the error of a block.  The rows are random numbers: nothing here needs a structure."""

import random
import threading
import time

import numpy as np
import pytest

from takanawa import blas, native_rows, product_tiles

needs = pytest.mark.skipif(native_rows.LIB is None or None in (blas.ssyrk(), blas.sgemm(), blas.dsyrk(), blas.dgemm()),
                           reason="the C++ kernel or the BLAS functions are not there")


def rows_of(p, n, shaky=0.0):
    """(fo, make_rows): the rows of a block are random numbers made from its first reflection (the same whatever thread makes them);
    `shaky`: the seconds that a block may take at most, so that the threads do not finish in the order they began."""
    fo = np.random.default_rng(0).random(n) * 100

    def make_rows(start, end, design):
        rng = np.random.default_rng(start + 1)
        design[...] = rng.standard_normal(design.shape).astype(design.dtype)
        if shaky:
            time.sleep(np.random.default_rng(start + 7).random() * shaky)
        return 1.0 / (1.0 + rng.random(end - start)), rng.random(end - start) * 10
    return fo, make_rows


def sums(p, fo, make_rows, threads, block, float32, memory=None, **kwargs):
    blocks = (len(fo) + block - 1) // block
    count, designs = product_tiles.plan(p, blocks, threads, block, float32, memory)
    return product_tiles.Sums(native_rows.LIB, p, fo, make_rows, block, float32, count, designs, native_rows.FloatRange,
                              lambda *args: None, native_rows.run_blocks, **kwargs).run()


def reference(p, fo, make_rows, block, float32):
    """The sums as they were made before the tiles: the whole product of every block (ssyrk, dsyrk), its upper triangle widened and
    added to a p x p matrix in the order of the blocks; the upper triangle of the matrix by rows, yo, yc."""
    kind = np.float32 if float32 else float
    normal, yo, yc = np.zeros((p, p)), np.zeros(p), np.zeros(p)
    for start in range(0, len(fo), block):
        end = min(start + block, len(fo))
        design = np.empty((end - start, p), dtype=kind)
        w, c = make_rows(start, end, design)
        a, b = np.zeros(p), np.zeros(p)
        (native_rows.LIB.tk_weigh_float if float32 else native_rows.LIB.tk_weigh)(
            end - start, p, w.ctypes.data, fo[start:end].ctypes.data, c.ctypes.data, design.ctypes.data, a.ctypes.data, b.ctypes.data)
        part = np.zeros((p, p), dtype=kind)
        with blas.threads(1):       # (as in `build`: with more threads the BLAS cuts the sums over the rows in another way)
            (blas.ssyrk() if float32 else blas.dsyrk())(101, 121, 112, p, end - start, 1.0, design.ctypes.data, p, 0.0, part.ctypes.data,
                                                        p)
        normal += np.triu(part).astype(float)
        yo += a
        yc += b
    return normal[np.triu_indices(p)], yo, yc


def small_tiles(monkeypatch, tile=64, whole=100):
    monkeypatch.setattr(product_tiles, "TILE", tile)
    monkeypatch.setattr(product_tiles, "ONE_TILE_UP_TO", whole)


def test_the_layout_cuts_the_matrix_in_equal_tiles_or_not_at_all():
    for p in (1, 515, 2442, product_tiles.ONE_TILE_UP_TO):
        assert product_tiles.layout(p) == [0, p]
    for p in (3073, 4884, 6611, 13500, 40001):
        edges = product_tiles.layout(p)
        widths = np.diff(edges)
        assert edges[0] == 0 and edges[-1] == p and (widths > 0).all()
        assert widths.max() <= product_tiles.TILE and len(widths) == -(-p // product_tiles.TILE)
        assert (widths[:-1] == widths[0]).all() and 0 < widths[-1] <= widths[0] and widths[0] % product_tiles.ALIGN == 0


def test_a_matrix_of_one_tile_has_a_number_of_blocks_that_the_threads_divide():
    def blocks(p, n):
        size = product_tiles.shared_block(p, n, native_rows.block_size(n))
        return -(-n // size), size

    for p in (product_tiles.SHARE_FROM, 2442, product_tiles.ONE_TILE_UP_TO):
        for n in (9000, 30485, 89240, 250001):
            count, size = blocks(p, n)
            assert count % product_tiles.SHARED_BLOCKS == 0 and 256 <= size <= native_rows.block_size(n)
    # few reflections: the blocks are left as they are where there would be fewer than 256 rows in each
    assert blocks(2442, 6000)[1] == native_rows.block_size(6000)
    # small and tiled matrices: as they are
    for p in (1, 515, product_tiles.SHARE_FROM - 1, product_tiles.ONE_TILE_UP_TO + 1, 6611):
        assert product_tiles.shared_block(p, 89240, 2048) == 2048


def test_the_plan_holds_few_designs_and_fits_the_memory():
    # one tile: the threads are the blocks in flight, as they were
    assert product_tiles.plan(2442, 60, 8, 2048, True, None) == (8, 8)
    assert product_tiles.plan(3000, 60, 24, 2048, False, None) == (24, 24)
    # many tiles: the designs are about DESIGN_BYTES, whatever the number of threads
    for float32, item in ((True, 4), (False, 8)):
        held = [product_tiles.plan(6611, 100, threads, 2048, float32, None) for threads in (1, 6, 12, 24, 64)]
        assert [t for t, _ in held] == [1, 6, 12, 24, 64]
        assert [d for _, d in held][:2] == [1, 6 if float32 else 4]
        assert max(d for _, d in held) * 2048 * 6611 * item <= max(product_tiles.DESIGN_BYTES, 3 * 2048 * 6611 * item)
        assert max(d for _, d in held) == held[3][1] == held[4][1]
    # a block has fewer blocks than threads
    assert product_tiles.plan(6611, 2, 8, 2048, True, None)[0] == 2
    # the memory limit: the designs go first (down to the fewest that keep the threads at work), then the threads
    wide, item = 6611, 4
    widest = max(np.diff(product_tiles.layout(wide)))
    count = len(product_tiles.layout(wide)) - 1
    tiles = (24 + product_tiles.spare_tiles(wide, 24, True) + min(24, count * (count + 1) // 2)) * widest * widest * item
    packed, design = 8 * (wide * (wide + 1) // 2), 2048 * wide * item
    assert product_tiles.plan(wide, 60, 24, 2048, True, None) == (24, 9)
    assert product_tiles.plan(wide, 60, 24, 2048, True, packed + 5 * design + tiles) == (24, 5)
    assert product_tiles.plan(wide, 60, 24, 2048, True, packed + 3 * design + tiles) == (24, product_tiles.MIN_DESIGNS)
    fewer = product_tiles.plan(wide, 60, 24, 2048, True, packed + 3 * design + tiles - 8 * widest * widest * item)
    assert fewer[1] == product_tiles.MIN_DESIGNS and 20 <= fewer[0] < 24
    assert product_tiles.plan(13500, 60, 24, 2048, False, 1) == (1, 1)
    assert product_tiles.plan(13500, 60, 24, 2048, False, None)[1] == product_tiles.MIN_DESIGNS


def threads_that_fitted(threads, p, block, float32, limit):
    """The threads that the sums had before the tiles (main's `threads_that_fit`: each its rows and its dense p x p product, and
    the dense sum), under `limit` bytes."""
    row = part = 4 if float32 else 8
    while threads > 1 and p * (8 * p + (threads + 1) * part * p + threads * row * block) > limit:
        threads -= 1
    return threads


@pytest.mark.parametrize("p, float32, limit", [(3000, False, 1), (3000, False, 2), (3000, True, 1), (2442, False, 1),
                                                (3000, False, 4), (3000, True, 2), (1500, False, 1)])
def test_a_matrix_of_one_tile_in_little_memory_keeps_the_blocks_in_flight_that_it_had(p, float32, limit):
    """A matrix that is one tile has one block for every thread (the blocks in flight are the threads that work): with the
    memory short the plan takes threads away, but does not leave them waiting for a design (what it did: (12, 1) for p = 3000,
    24 threads, 1 GB: one block at a time)."""
    limit *= 2 ** 30
    before = threads_that_fitted(24, p, 2048, float32, limit)
    threads, designs = product_tiles.plan(p, 100, 24, 2048, float32, limit)
    assert designs == threads and abs(threads - before) <= 1       # (the spare tiles are counted as they are now)


def test_the_blocks_in_flight_of_many_tiles_are_not_fewer_than_the_threads_that_work_need():
    edges = product_tiles.layout(4884)
    tiles = (len(edges) - 1) * len(edges) // 2
    for threads in (1, 2, 6, 24):
        for limit in (None, 2 ** 31, 2 ** 29, 1):
            count, designs = product_tiles.plan(4884, 100, threads, 2048, False, limit)
            assert 1 <= count <= threads
            assert designs >= min(count, max(-(-count // tiles), product_tiles.MIN_DESIGNS))


@needs
def test_a_tile_is_added_to_the_packed_triangle_as_the_triangle_of_the_whole_is():
    lib, rng = native_rows.LIB, np.random.default_rng(3)
    p = 23
    whole = rng.standard_normal((p, p))
    expected = whole[np.triu_indices(p)].copy()
    packed = np.zeros(p * (p + 1) // 2)
    for (i0, i1), (j0, j1) in (((0, 9), (0, 9)), ((0, 9), (9, 17)), ((0, 9), (17, 23)), ((9, 17), (9, 17)),
                              ((9, 17), (17, 23)), ((17, 23), (17, 23))):
        tile = np.ascontiguousarray(whole[i0:i1, j0:j1])
        lib.tk_add_tile(p, i0, i1, j0, j1, j1 - j0, tile.ctypes.data, packed.ctypes.data)
    assert np.array_equal(packed, expected)
    packed[:] = 0.0
    for (i0, i1), (j0, j1) in (((0, 12), (0, 12)), ((0, 12), (12, 23)), ((12, 23), (12, 23))):
        tile = np.ascontiguousarray(whole[i0:i1, j0:j1].astype(np.float32))
        lib.tk_add_tile_float(p, i0, i1, j0, j1, j1 - j0, tile.ctypes.data, packed.ctypes.data)
    assert np.array_equal(packed, whole.astype(np.float32).astype(float)[np.triu_indices(p)])


@needs
def test_the_scale_factor_is_taken_out_of_a_packed_triangle_in_place():
    """tk_reduce_packed replaces the packed triangle N by (k^2 N + k (yc gk^T + gk yc^T) + yc2 gk gk^T) / norm, element by element."""
    lib, rng = native_rows.LIB, np.random.default_rng(7)
    p = 41
    dense = rng.standard_normal((p, p))
    yc, gk = rng.standard_normal(p), rng.standard_normal(p)
    k, yc2, norm = 1.37, 4.2, 0.83
    expected = ((k * k * dense + k * (np.outer(yc, gk) + np.outer(gk, yc)) + yc2 * np.outer(gk, gk)) / norm)[np.triu_indices(p)]
    packed = dense[np.triu_indices(p)].copy()
    lib.tk_reduce_packed(p, packed.ctypes.data, yc.ctypes.data, gk.ctypes.data, k, yc2, norm)
    assert np.abs(packed - expected).max() <= 1e-13 * np.abs(expected).max()


@needs
@pytest.mark.parametrize("float32", [True, False], ids=["single", "double"])
def test_one_tile_gives_the_sums_of_the_whole_products_bit_for_bit(float32):
    p, n, block = 90, 1000, 128
    fo, make_rows = rows_of(p, n)
    expected = reference(p, fo, make_rows, block, float32)
    with blas.threads(1):
        for threads in (1, 3, 8):
            found = sums(p, fo, make_rows, threads, block, float32)
            assert all(np.array_equal(a, b) for a, b in zip(found, expected))


@needs
@pytest.mark.parametrize("float32", [True, False], ids=["single", "double"])
def test_tiles_give_the_same_sums_with_any_number_of_threads_in_any_order(monkeypatch, float32):
    small_tiles(monkeypatch)
    p, n, block = 300, 1500, 128
    assert len(product_tiles.layout(p)) == 6
    fo, make_rows = rows_of(p, n)
    expected = reference(p, fo, make_rows, block, float32)
    _, shaky = rows_of(p, n, shaky=0.03)
    found = []
    with blas.threads(1):
        for threads in (1, 2, 3, 8, 8):
            found.append(sums(p, fo, shaky, threads, block, float32))
    for result in found[1:]:
        assert all(np.array_equal(a, b) for a, b in zip(result, found[0]))
    # the product of the tiles is the product of the whole to the rounding of float (here and now: not in the last bit everywhere)
    scale = np.abs(expected[0]).max()
    assert np.abs(found[0][0] - expected[0]).max() <= (3e-6 if float32 else 1e-12) * scale
    assert np.array_equal(found[0][1], expected[1]) and np.array_equal(found[0][2], expected[2])


@needs
def test_a_block_beyond_floats_range_is_made_again_in_double_in_tiles(monkeypatch):
    small_tiles(monkeypatch)
    p, n, block = 300, 1000, 128
    fo, make_rows = rows_of(p, n)
    seen = []

    def make(start, end, design):
        w, c = make_rows(start, end, design)
        if start == 2 * block and design.dtype == np.float32:
            seen.append(start)
            raise native_rows.FloatRange(end - start)
        return w, c
    with blas.threads(1):
        found = sums(p, fo, make, 4, block, True)
        in_float = sums(p, fo, make_rows, 4, block, True)
    assert seen == [2 * block]
    scale = np.abs(in_float[0]).max()
    assert 0 < np.abs(found[0] - in_float[0]).max() < 1e-5 * scale
    assert np.array_equal(found[1], in_float[1]) or np.abs(found[1] - in_float[1]).max() < 1e-5 * np.abs(in_float[1]).max()


@needs
@pytest.mark.parametrize("threads", [1, 8])
def test_the_rows_that_are_held_at_once_are_the_designs_of_the_plan(monkeypatch, threads):
    small_tiles(monkeypatch)
    monkeypatch.setattr(product_tiles, "DESIGN_BYTES", 1)       # the fewest: MIN_DESIGNS
    p, n, block = 300, 2000, 128
    fo, rows = rows_of(p, n, shaky=0.02)
    owners, live, most, lock = set(), set(), [0], threading.Lock()

    def make_rows(start, end, design):
        with lock:
            owners.add(id(design.base))
            live.add(start)
            most[0] = max(most[0], len(live))
        return rows(start, end, design)
    with blas.threads(1):
        count, designs = product_tiles.plan(p, -(-n // block), threads, block, True, None)
        assert designs == min(threads, product_tiles.MIN_DESIGNS)
        object = product_tiles.Sums(native_rows.LIB, p, fo, make_rows, block, True, count, designs, native_rows.FloatRange,
                                    lambda *args: None, native_rows.run_blocks)
        object.run()
    assert len(owners) <= designs
    assert len(object.pool) == len(owners) and not object.live and not object.in_flight


@needs
@pytest.mark.parametrize("threads", [2, 8])
def test_the_tiles_that_wait_for_their_turn_are_the_threads_and_the_spare(monkeypatch, threads):
    """The tile buffers that were made: those of the threads, the spare ones, and one more for each thread at most (the tile whose
    turn it is always gets one)."""
    small_tiles(monkeypatch)
    monkeypatch.setattr(product_tiles, "SPARE_BYTES", 3 * 4 * 64 * 64)     # three tiles of 64 x 64 floats
    p, n, block = 300, 3000, 128
    fo, rows = rows_of(p, n, shaky=0.02)
    with blas.threads(1):
        count, designs = product_tiles.plan(p, -(-n // block), threads, block, True, None)
        assert product_tiles.spare_tiles(p, count, True) == min(count, 3 * 4 * 64 * 64 // (60 * 60 * 4))
        object = product_tiles.Sums(native_rows.LIB, p, fo, rows, block, True, count, designs, native_rows.FloatRange,
                                    lambda *args: None, native_rows.run_blocks)
        found = object.run()
    pool = object.pools[np.dtype(np.float32)]
    assert pool.limit == count + product_tiles.spare_tiles(p, count, True)
    assert 1 <= pool.made <= pool.limit + count and len(pool.free) == pool.made
    assert not object.pools[np.dtype(float)].made
    expected = reference(p, fo, rows, block, True)
    assert np.abs(found[0] - expected[0]).max() <= 3e-6 * np.abs(expected[0]).max()


@needs
@pytest.mark.parametrize("bad", [0, 5, 14])
def test_a_block_that_fails_stops_the_tiles_with_its_error(monkeypatch, bad):
    small_tiles(monkeypatch)
    p, n, block = 300, 2000, 128
    fo, rows = rows_of(p, n, shaky=0.01)
    before = threading.active_count()

    def make_rows(start, end, design):
        if start == bad * block:
            raise ValueError("the rows of block %d" % bad)
        return rows(start, end, design)
    with blas.threads(1), pytest.raises(ValueError, match="the rows of block %d" % bad):
        sums(p, fo, make_rows, 6, block, True)
    deadline = time.time() + 5
    while threading.active_count() > before and time.time() < deadline:
        time.sleep(0.05)
    assert threading.active_count() == before


@needs
def test_a_failure_while_a_tile_waits_for_its_turn_ends_the_threads(monkeypatch):
    """The product of a tile that is done before its turn waits; the block before it fails: no thread stays."""
    small_tiles(monkeypatch)
    p, n, block = 300, 1500, 128
    fo, rows = rows_of(p, n)

    def make_rows(start, end, design):
        if start == 0:
            time.sleep(0.3)                     # the other blocks are done with their tiles and wait for block 0's
            raise ValueError("block 0")
        return rows(start, end, design)
    before = threading.active_count()
    with blas.threads(1), pytest.raises(ValueError, match="block 0"):
        sums(p, fo, make_rows, 4, block, True)
    deadline = time.time() + 5
    while threading.active_count() > before and time.time() < deadline:
        time.sleep(0.05)
    assert threading.active_count() == before


@needs
def test_the_random_order_of_the_threads_does_not_change_the_sums_of_one_tile():
    p, n, block = 60, 900, 64
    fo, make_rows = rows_of(p, n)
    random.seed(1)
    _, shaky = rows_of(p, n, shaky=0.02)
    with blas.threads(1):
        first = sums(p, fo, shaky, 6, block, True)
        second = sums(p, fo, shaky, 3, block, True)
    assert all(np.array_equal(a, b) for a, b in zip(first, second))
