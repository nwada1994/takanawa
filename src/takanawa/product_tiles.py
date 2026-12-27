"""The sums of the normal equations over the blocks of reflections, with the product of a block made in tiles (issue #10, D-159).

A block of reflections gives its rows g (n x p, `design`) and the product g^T g, whose upper triangle goes into the sum over the blocks
in the order of the blocks.  Made whole, in every thread, the product of a block needs a p x p matrix of its own and a design of its
own for every thread, so the memory grows with p^2 and with the number of threads.  Here the upper triangle of the matrix is cut into
tiles of at most TILE rows and columns (a matrix of ONE_TILE_UP_TO parameters or fewer is one tile: the product of the block as it
always was), and

* the rows of a block are made once, in a design that is taken from a pool of at most `designs` of them (what the threads share:
  the memory does not grow with their number once the pool has its size);
* the product of a block is made tile by tile, any thread taking the next tile of the first block that has one (a tile is
  `ssyrk`/`dsyrk` on the diagonal and `sgemm`/`dgemm` above it; no thread needs a p x p matrix, a tile is TILE^2 elements at most);
* the tile of a block is added to the sum when the same tile of the block before it has been (a tile that is done before its turn
  waits in a list, and its thread goes on, while there are tiles to spare: the memory of a few more of them), so every element of
  the sum gets the parts of the blocks in the order of the blocks, as before, and what comes out does not depend on the number of
  threads or on who made what.

The sum is a packed upper triangle by rows (`tk_add_tile`): one triangle where the sum used to be a full p x p matrix.  The sum
that the GPU makes (`native_rows.normal_sums_gpu`) is the same form (`gpu.Product.finish` packs it from D in bands of rows).

The tile of a matrix of more than ONE_TILE_UP_TO parameters is made by another call of the BLAS than the whole product was (sgemm
for the tiles above the diagonal, where ssyrk made them), and the BLAS cuts the sum over the rows of the block into panels in another
way there: an element may differ from what `ssyrk` of the whole block gives by the rounding of float (macOS arm64: by up to 4e-7 of
sqrt(d_i d_j) in a block of 1969 rows, in none in a block of 2048; x86-64: in some elements of a block of any size), whatever the
number of threads.  A matrix of ONE_TILE_UP_TO parameters or fewer is one tile: the product of a block is one call of the BLAS
(from SHARE_FROM parameters the blocks have fewer rows than they would, `shared_block`, and the last digits are those of the
blocks).
"""

from __future__ import annotations

import threading

import numpy as np

from . import blas

TILE = 1024                 # the most rows and columns of a tile
ALIGN = 16                  # the width of a tile is a multiple of this (the rows that the kernels of the BLAS make at a time)
ONE_TILE_UP_TO = 3072       # up to this order the product of a block is made whole
DESIGN_BYTES = 2 ** 29      # the rows of the blocks that wait for their tiles: about this much at most (never fewer than 3 blocks)
MIN_DESIGNS = 3             # (with fewer the threads wait for the rows of the next block when a block is done)
SHARED_BLOCKS = 24          # the number of blocks of a matrix of one tile is a multiple of this (2, 3, 4, 6, 8, 12 threads divide it)
SHARE_FROM = 1000           # ... from this order (below it the product is a small part of a cycle, and the blocks are left as they are)
SPARE_BYTES = 2 ** 26       # the tiles that may wait for their turn, besides one for each thread: about this much at most


def layout(p):
    """The edges [0, e1, ..., p] of the tiles of a matrix of order p: equal tiles of TILE or fewer rows and columns (but the last one,
    which is what is left; the width is a multiple of ALIGN, so that the tiles keep the places of the blocks that the BLAS makes the
    product of a whole matrix in), one tile where the product is made whole."""
    if p <= ONE_TILE_UP_TO or None in (blas.ssyrk(), blas.sgemm(), blas.dsyrk(), blas.dgemm()):
        return [0, p]
    count = -(-p // TILE)
    width = -(-p // count // ALIGN) * ALIGN
    return [k * width for k in range(-(-p // width))] + [p]


def shared_block(p, n, block):
    """The rows of a block of the CPU's sum over n reflections, where `block` rows were asked for.  A matrix of one tile gives each
    block to one thread, whose product is a single call of the BLAS: the blocks are the pieces that the threads share, and with a
    number of blocks that the number of threads does not divide, the last ones run while the others wait (44 blocks and 6 threads:
    a twelfth of the time).  So the blocks are made a multiple of SHARED_BLOCKS, by taking fewer rows for each, never fewer than
    256.  The numbers do not depend on the threads (the sum is in the order of the blocks, whose size is the same for all)."""
    if not SHARE_FROM <= p <= ONE_TILE_UP_TO:
        return block
    blocks = -(-n // block)
    shared = -(-n // (-(-blocks // SHARED_BLOCKS) * SHARED_BLOCKS))
    return shared if shared >= 256 else block


def spare_tiles(p, threads, float32):
    """The tiles that may wait for their turn besides those that the threads are making: the number of threads, if their memory
    stays below SPARE_BYTES, else as many as SPARE_BYTES holds (one at least)."""
    edges = layout(p)
    widest = max(b - a for a, b in zip(edges, edges[1:]))
    return max(1, min(threads, SPARE_BYTES // max(widest * widest * (4 if float32 else 8), 1)))


def plan(p, blocks, workers, block, float32, limit):
    """(threads, designs): the threads of the sums and the rows of blocks that may be held at once.  The designs are the most of
    DESIGN_BYTES (and never fewer than MIN_DESIGNS or than the threads need tiles to work on), and as few as the memory that takanawa
    may take (`limit` bytes, or None) asks for: the designs go first, down to the fewest that keep the threads at work (a matrix of
    one tile has one block for each thread: the threads are the blocks in flight), then the threads."""
    threads = max(1, min(workers, blocks))
    edges = layout(p)
    count = len(edges) - 1
    tiles = count * (count + 1) // 2
    item = 4 if float32 else 8
    design = block * p * item
    widest = max(b - a for a, b in zip(edges, edges[1:]))

    def fewest(threads):
        """The designs that a block has tiles enough for the threads that need work (the rows of the next block are made while
        the tiles of one are)."""
        return min(threads, max(-(-threads // tiles), MIN_DESIGNS))

    def needed(threads, designs):
        # the tiles that the threads make, those that wait (spare), and those whose turn it is, which get a buffer when the others
        # are all in use (one for each tile of the matrix that a thread can be at, at most: `acquire`)
        buffers = threads + spare_tiles(p, threads, float32) + min(threads, tiles)
        return 8 * (p * (p + 1) // 2) + designs * design + buffers * widest * widest * item
    designs = max(fewest(threads), min(threads, max(MIN_DESIGNS, DESIGN_BYTES // max(design, 1))))
    while limit is not None and needed(threads, designs) > limit and (designs > fewest(threads) or threads > 1):
        if designs > fewest(threads):
            designs -= 1
        else:
            threads -= 1
            designs = fewest(threads)
    return threads, max(1, min(designs, threads))


class _Block:
    """A block whose rows are made: its design, the sums yo and yc of its rows, and the tiles that wait to be made and added."""

    def __init__(self, number, design, owner, yo, yc, tiles):
        self.number, self.design, self.owner, self.yo, self.yc = number, design, owner, yo, yc
        self.taken = 0                          # tiles taken by threads
        self.products, self.left = tiles, tiles     # tiles whose product is not made, tiles that are not added


class Sums:
    """`run()` is (packed normal matrix, yo, yc): sum over the blocks of the upper triangle of g^T g (by rows, double), w fo g and
    w c g, where `make_rows(start, end, design)` writes the rows g of start:end into `design` and returns (w, c); `float32`: the
    rows and the product of each block are float32, and a block whose rows left float's range (`float_range`, the exception that
    `make_rows` raises) is made again in double."""

    def __init__(self, lib, p, fo, make_rows, block, float32, threads, designs, float_range, log, run_blocks):
        self.lib, self.p, self.fo, self.make_rows, self.block = lib, p, fo, make_rows, block
        self.float32, self.float_range, self.log, self.run_blocks = float32, float_range, log, run_blocks
        self.n = len(fo)
        self.blocks = (self.n + block - 1) // block
        self.threads, self.designs = threads, designs
        self.edges = layout(p)
        count = len(self.edges) - 1
        self.tiles = [(i, j) for i in range(count) for j in range(i, count)]
        self.widest = max(b - a for a, b in zip(self.edges, self.edges[1:]))
        self.turn = [0] * len(self.tiles)            # the block whose tile t is added next
        self.pending = [dict() for _ in self.tiles]  # the tiles that are made and wait for their turn: block number -> (block, tile)
        self.adding = [False] * len(self.tiles)      # a thread is adding the tiles of t that are due
        spare = spare_tiles(p, threads, float32)
        # the tiles of a block's product: float32 ones, and double ones where the block was made again in double (or all are double)
        self.pools = {np.dtype(np.float32): _Pool(threads + spare), np.dtype(float): _Pool(threads + spare)}
        self.packed, self.yo, self.yc = np.zeros(p * (p + 1) // 2), np.zeros(p), np.zeros(p)
        self.kind = np.float32 if float32 else np.dtype(float)
        self.pool = []                               # designs that are free
        self.in_flight = 0                           # blocks whose design is held: its rows are made, or its tiles not all made
        self.next_block = 0
        self.not_added = self.blocks                 # blocks that are not in the sum yet
        self.live = {}                               # block number -> _Block, of the blocks whose tiles are not all taken
        self.stopped = False
        self.condition = threading.Condition()

    def run(self):
        self.run_blocks(lambda k, state: self.loop(state), self.threads, self.threads, self.stop)
        return self.packed, self.yo, self.yc

    def stop(self):
        """A block failed: the threads that wait end."""
        with self.condition:
            self.stopped = True
            self.condition.notify_all()

    # -- what a thread does next: the rows of the next block when there is room for them, else the next tile -----------------

    def take(self):
        """("rows", b), ("tile", block, t), or None (to wait); called with the lock."""
        if self.next_block < self.blocks and self.in_flight < self.designs:
            self.next_block += 1
            self.in_flight += 1
            return "rows", self.next_block - 1
        for number in sorted(self.live):
            block = self.live[number]
            block.taken += 1
            if block.taken == len(self.tiles):
                del self.live[number]
            return "tile", block, block.taken - 1
        return None

    def finished(self):
        return not self.not_added

    def loop(self, state):
        while True:
            with self.condition:
                task = None
                while not self.stopped:
                    task = self.take()
                    if task is not None or self.finished():
                        break
                    self.condition.wait()
                if task is None:
                    return
            if task[0] == "rows":
                self.rows(task[1])
            else:
                self.tile(task[1], task[2])

    # -- the rows of a block -------------------------------------------------------------------------------------------------

    def rows(self, number):
        p, start = self.p, number * self.block
        end = min(start + self.block, self.n)
        with self.condition:
            owner = self.pool.pop() if self.pool else None
        if owner is None:
            owner = np.empty((self.block, p), dtype=self.kind)
        design = owner[:end - start]
        yo, yc = np.zeros(p), np.zeros(p)
        try:
            # (the columns of EXTI, SWAT and BASF that overflow float32 are inf, and the sums of the build are made again in double
            # then, `native_rows.build`: no warning of the numbers that this build throws away)
            with np.errstate(over="ignore", invalid="ignore") if self.float32 else _nothing():
                w, c = self.make_rows(start, end, design)
        except self.float_range:
            self.log("the rows of %d reflections left float's range: this block again in double", end - start)
            with self.condition:
                self.pool.append(owner)
            owner, design = None, np.zeros((end - start, p))
            w, c = self.make_rows(start, end, design)
        fo = self.fo[start:end]
        weigh = self.lib.tk_weigh_float if design.dtype == np.float32 else self.lib.tk_weigh
        weigh(end - start, p, _address(w), _address(fo), _address(c), design.ctypes.data, yo.ctypes.data, yc.ctypes.data)
        with self.condition:
            self.live[number] = _Block(number, design, owner, yo, yc, len(self.tiles))
            self.condition.notify_all()

    # -- a tile ----------------------------------------------------------------------------------------------------------------

    def tile(self, block, t):
        i, j = self.tiles[t]
        i0, i1, j0, j1 = self.edges[i], self.edges[i + 1], self.edges[j], self.edges[j + 1]
        design = block.design
        buffer = self.acquire(design.dtype, t, block.number)
        part = buffer[:(i1 - i0) * (j1 - j0)].reshape(i1 - i0, j1 - j0)
        product(design, i0, i1, j0, j1, part)
        with self.condition:
            block.products -= 1
            if not block.products:              # (the rows are not needed any more: the next block's can be made)
                self.in_flight -= 1
                if block.owner is not None:
                    self.pool.append(block.owner)
                block.design = block.owner = None
                self.condition.notify_all()
            self.pending[t][block.number] = (block, buffer)
            if self.adding[t]:                  # (the thread that is adding the tiles of t that are due takes this one too)
                return
            self.adding[t] = True
        while True:
            with self.condition:
                due = self.pending[t].pop(self.turn[t], None)
                if due is None:
                    self.adding[t] = False
                    return
            self.add(t, *due)
            with self.condition:
                due[0].left -= 1
                if not due[0].left:
                    self.not_added -= 1
                self.turn[t] += 1
                self.pools[due[1].dtype].held -= 1
                self.pools[due[1].dtype].free.append(due[1])
                self.condition.notify_all()

    def acquire(self, dtype, t, number):
        """A buffer for a tile of t of block `number`, from the pool of its type: while the buffers of the threads and the spare
        ones are all in use (made and waiting, or being made) the thread waits, except for the tile whose turn it is: that gets one
        (there are as many of those as there are threads, at most)."""
        pool = self.pools[dtype]
        with self.condition:
            while pool.held >= pool.limit and self.turn[t] != number and not self.stopped:
                self.condition.wait()
            if self.stopped:
                raise RuntimeError("another block of reflections failed")
            pool.held += 1
            if pool.free:
                return pool.free.pop()
            pool.made += 1
        return np.empty(self.widest * self.widest, dtype=dtype)

    def add(self, t, block, buffer):
        i, j = self.tiles[t]
        i0, i1, j0, j1 = self.edges[i], self.edges[i + 1], self.edges[j], self.edges[j + 1]
        add = self.lib.tk_add_tile_float if buffer.dtype == np.float32 else self.lib.tk_add_tile
        add(self.p, i0, i1, j0, j1, j1 - j0, buffer.ctypes.data, self.packed.ctypes.data)
        if t == 0:                              # (the first tile is added in the order of the blocks, so are these)
            np.add(self.yo, block.yo, out=self.yo)
            np.add(self.yc, block.yc, out=self.yc)


class _Pool:
    """The tile buffers of one type: the free ones, how many were made, how many are in use, and how many may be in use (`limit`)."""

    def __init__(self, limit):
        self.free, self.made, self.held, self.limit = [], 0, 0, limit


def product(design, i0, i1, j0, j1, out):
    """`out` (i1 - i0 by j1 - j0, row-major) = the rows i0:i1 of design^T design, in the columns j0:j1: ssyrk/dsyrk (the upper
    triangle only is written) where the tile is on the diagonal, sgemm/dgemm above it.  A design of one tile is the whole product."""
    if not out.size:            # (no parameter but OSF: the BLAS refuses a product of order 0 with a line of its own)
        return
    n, p = design.shape
    size = design.itemsize
    single = design.dtype == np.float32
    base = design.ctypes.data
    if i0 == j0 and i1 == j1:
        syrk = blas.ssyrk() if single else blas.dsyrk()
        if syrk is None:
            np.matmul(design[:, j0:j1].T, design[:, j0:j1], out=out)
        else:
            syrk(101, 121, 112, j1 - j0, n, 1.0, base + j0 * size, p, 0.0, out.ctypes.data, j1 - j0)
    else:
        (blas.sgemm() if single else blas.dgemm())(101, 112, 111, i1 - i0, j1 - j0, n, 1.0, base + i0 * size, p,
                                                   base + j0 * size, p, 0.0, out.ctypes.data, j1 - j0)


class _nothing:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _address(a):
    return None if a is None else a.ctypes.data
