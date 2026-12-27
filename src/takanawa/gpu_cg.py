"""The conjugate gradients of CGLS on an NVIDIA GPU (cg.py, native/cg.cu; `takanawa --gpu`): the card makes the rows of the
reflections (gpu_rows.py), keeps them as 16-bit integers and multiplies the data's matrix with a vector from them, so that
only the vectors cross the bus in an iteration.  The cross term of that matrix is made from the same 16-bit rows (cg.py).  The
restraints, the preconditioner and the iterations are the host's (cg.py).

What does not fit in the card's memory is made again on the card in every product.  A card that fails is given up (gpu.failed)
and the host goes on: the rows are then made on the CPU for the rest of the cycle."""

from __future__ import annotations

import ctypes
import logging
import time

import numpy as np

from . import blas, cg, gpu, gpu_rows, native_rows

LOG = logging.getLogger("takanawa.gpu_cg")

PTX = gpu.PTX.with_name("cg.ptx")
FUNCTIONS = (b"tk_cg_columns", b"tk_cg_pack", b"tk_cg_dot", b"tk_cg_axpy", b"tk_cg_weight")
THREADS, GROUP = 256, 32
SAMPLE = 40000          # reflections whose rows the blocks of the preconditioner are made from, about
SAMPLE_BYTES = 2 ** 29  # and at most this many bytes of them (float32, on the host)

_int, _pointer = ctypes.c_int, ctypes.c_uint64


def attach(device):
    """Load cg.ptx onto the card that was just opened (gpu.Device calls it): `device.cg_kernels` is None when that fails, and CGLS is
    solved on the CPU then."""
    device.cg_kernels = device.load_kernels(PTX, FUNCTIONS, "conjugate gradients", b"tk_cg_config", (THREADS, GROUP))


def detach(device):
    """Give the module back (gpu.Device.close)."""
    kernels = getattr(device, "cg_kernels", None)
    if kernels:
        device.give_back(device.drv.cuModuleUnload, kernels[0])
    device.cg_kernels = None


class _Holder:
    """What gpu_rows.begin takes of a gpu.Product: the device (the rows are made without the product of the full matrix)."""

    def __init__(self, device):
        self.device = device


def begin(device, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales=None, refined=()):
    """The gpu_rows.Rows of this cycle on `device`, or None where the card does not make them (or lacks the kernels): see
    gpu_rows.begin."""
    if device.cg_kernels is None:
        LOG.debug("the kernels of the conjugate gradients are not on this card")
        return None
    holder = getattr(device, "cg_holder", None)
    if holder is None:
        holder = device.cg_holder = _Holder(device)
    return gpu_rows.begin(holder, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales, refined)


class Store:
    """The packed rows on the card: one allocation for each block that there was room for (`keep`), the scratch of a block
    that there was no room for, and the vectors.  Kept on the Device (and given back with `release_extras`) from cycle to cycle."""

    def __init__(self, device, p, n, block):
        self.device, self.p, self.n, self.block = device, p, n, block
        self.blocks = -(-n // block)
        self.pointers = []
        self.kept = []          # (packed rows, scale) of the blocks 0 .. len(kept) - 1
        self.closed = False
        device.extras.add(self)
        try:
            self.v = self._alloc(4 * p)
            self.y = self._alloc(8 * p)
            self.squares = self._alloc(8 * p)
            self.cross = self._alloc(8 * p)         # sum (sqrt(w) fc) g~ of the packed rows
            self.t = self._alloc(4 * block)
            self.scratch = self._alloc(2 * block * p), self._alloc(4 * p)        # (a block that is not kept)
        except BaseException:
            self.close()
            raise

    def _alloc(self, nbytes):
        pointer = self.device.alloc(nbytes)
        self.pointers.append(pointer)
        return pointer

    def room(self, rows):
        """Allocations for as many blocks as the free memory of the card holds, at most all of them (kept: none is allocated
        twice)."""
        each = 2 * rows * self.p + 4 * self.p
        while len(self.kept) < self.blocks:
            free, _total = self.device.memory()
            if free < each + gpu.HEADROOM:
                return
            try:
                self.kept.append((self._alloc(2 * rows * self.p), self._alloc(4 * self.p)))
            except gpu.GpuError as e:
                if e.code != gpu.CUDA_ERROR_OUT_OF_MEMORY:
                    raise
                return

    def close(self):
        if self.closed:
            return
        self.closed = True
        for pointer in self.pointers:
            self.device.free(pointer)
        self.pointers, self.kept = [], []

    def forget(self):
        self.closed = True
        self.pointers, self.kept = [], []


def store_of(device, p, n, block):
    kept = getattr(device, "cg_store", None)
    if kept is None or kept.closed or (kept.p, kept.n, kept.block) != (p, n, block):
        if kept is not None:
            kept.close()
        kept = device.cg_store = None
        kept = device.cg_store = Store(device, p, n, block)
    return kept


class CardSystem(cg.System):
    """cg.System whose rows are on the card."""

    card = None         # (gpu_rows.Rows, Store)

    def row_bytes(self):
        """The bytes of the kept rows and their scales, on the card (or, after it failed, on the host)."""
        if self.card is None:
            return super().row_bytes()
        rows, store = self.card
        return len(store.kept) * (2 * min(rows.block, self.n) * self.p + 4 * self.p)

    def data_product(self, v):
        if self.card is None:
            return super().data_product(v)
        try:
            return self._card_product(v)
        except gpu.GpuError as e:
            gpu.failed(e, what="the conjugate gradients")
            self.card = None            # (the rows are made on the host from here on: `stored` is all None)
            self.make_on_the_host()     # (and the cross term from them, as the products)
            return super().data_product(v)

    @gpu._driver_calls
    def _card_product(self, v):
        rows, store = self.card
        d, drv, p = rows.device, rows.device.drv, self.p
        started = time.perf_counter()
        d.bind()
        order = self.layout.order
        host = np.zeros(p, dtype=np.float32)
        host[order] = v
        stream = rows.stream
        drv.check(drv.cuMemcpyHtoDAsync_v2(store.v, host.ctypes.data, 4 * p, stream), "cuMemcpyHtoDAsync")
        drv.check(drv.cuMemsetD32Async(store.y, 0, 2 * p, stream), "cuMemsetD32Async")
        _module, _columns, _pack, dot, axpy, _weight = d.cg_kernels
        block = rows.block
        for b in range(store.blocks):
            start = b * block
            count = min(block, self.n - start)
            if b < len(store.kept):
                packed, scale = store.kept[b]
            else:
                packed, scale = store.scratch
                rows._launch_block(start, count, True)
                self._pack(rows, store, packed, scale, count, stream)
            d.launch(dot, (count, 1, 1), (THREADS, 1, 1),
                     [_pointer(packed), _pointer(scale), _pointer(store.v), _pointer(store.t), _int(p)], stream)
            d.launch(axpy, (-(-p // GROUP), 1, 1), (THREADS, 1, 1),
                     [_pointer(packed), _pointer(scale), _pointer(store.t), _pointer(store.y), _int(count), _int(p)], stream)
        d.synchronize(stream)
        out = np.empty(p)
        drv.check(drv.cuMemcpyDtoH_v2(out.ctypes.data, store.y, 8 * p), "cuMemcpyDtoH")
        rows.timing["wait"] += time.perf_counter() - started
        return out[order]

    def _pack(self, rows, store, packed, scale, count, stream):
        """The kernels that pack the rows that were just made (gpu_rows: rows_sets[0]) into `packed` and `scale`; the squares
        of the columns are added to the card's sum."""
        d, p = rows.device, self.p
        _module, columns, pack, _dot, _axpy, _weight = d.cg_kernels
        made = _pointer(rows.rows_sets[0])
        d.launch(columns, (-(-p // GROUP), 1, 1), (THREADS, 1, 1),
                 [made, _pointer(scale), _pointer(store.squares), _int(count), _int(p)], stream)
        d.launch(pack, (-(-count * p // THREADS), 1, 1), (THREADS, 1, 1),
                 [made, _pointer(scale), _pointer(packed), _int(count), _int(p)], stream)

    def _add_cross(self, rows, store, packed, scale, start, count, stream):
        """Add sum (sqrt(w) fc) g~ of the packed rows start:start + count to the card's sum (the numbers of the reflections are in
        `rows.out`, made with the rows)."""
        d, p, n = rows.device, self.p, self.n
        _module, _columns, _pack, _dot, axpy, weight = d.cg_kernels
        d.launch(weight, (-(-count // THREADS), 1, 1), (THREADS, 1, 1),
                 [_pointer(rows.out), _pointer(store.t), _int(start), _int(count), _int(n)], stream)
        d.launch(axpy, (-(-p // GROUP), 1, 1), (THREADS, 1, 1),
                 [_pointer(packed), _pointer(scale), _pointer(store.t), _pointer(store.cross), _int(count), _int(p)], stream)


@gpu._driver_calls
def collect(rows, solver, layout, p, fo, make_rows, workers, ls):
    """(System, calculated, I, m, weights) of the cycle from the rows that the card makes (`rows`: gpu_rows.Rows, prepared for this
    cycle), or None where a value left float's range.  `make_rows` makes the rows on the host if the card fails later on."""
    d, drv = rows.device, rows.device.drv
    n, block = rows.n, rows.block
    started = time.perf_counter()
    d.bind()
    stream = rows.stream
    store = store_of(d, p, n, block)
    store.room(min(block, n))
    chunk = cg.chunk_rows(n, p)
    system = CardSystem(layout, p, n, chunk, -(-n // chunk), fo, make_rows, workers, solver)   # (beta 0: 16 bits)
    system.kept = cg.kept_chunks(system.chunks, chunk, p)          # (for the host, if the card fails)
    system.card = rows, store
    fresh = solver.blocks is None or len(solver.blocks[1]) != p
    drv.check(drv.cuMemsetD32Async(rows.flag, 0, 1, stream), "cuMemsetD32Async")
    drv.check(drv.cuMemsetD32Async(rows.yo, 0, 4 * p, stream), "cuMemsetD32Async")
    drv.check(drv.cuMemsetD32Async(store.squares, 0, 2 * p, stream), "cuMemsetD32Async")
    drv.check(drv.cuMemsetD32Async(store.cross, 0, 2 * p, stream), "cuMemsetD32Async")
    sums_kernel = d.rows_kernels[4]
    # the blocks of the preconditioner are made on the host from the first rows of some of the card's blocks, evenly spread
    most = max(1, min(SAMPLE, SAMPLE_BYTES // (4 * p)))     # reflections
    step = max(1, store.blocks // max(8, most // block))
    per_block = max(1, most // len(range(0, store.blocks, step)))
    sampled = []
    for b in range(store.blocks):
        start, count = b * block, min(block, n - b * block)
        rows._launch_block(start, count, True)
        d.launch(sums_kernel, (-(-p // gpu_rows.GATHER), 1, 1), (gpu_rows.GATHER, 1, 1), [rows.params], stream)
        if b < len(store.kept):
            packed, scale = store.kept[b]
        else:
            packed, scale = store.scratch
        system._pack(rows, store, packed, scale, count, stream)
        system._add_cross(rows, store, packed, scale, start, count, stream)
        if fresh and b % step == 0:
            d.synchronize(stream)
            made = np.empty((min(count, per_block), p), dtype=np.float32)
            drv.check(drv.cuMemcpyDtoH_v2(made.ctypes.data, rows.rows_sets[0], made.nbytes), "cuMemcpyDtoH")
            sampled.append(made)
    gpu.run_idle()
    d.synchronize(stream)
    rows.fixed.done()
    rows.cycle_data.done()
    flag = ctypes.c_int()
    drv.check(drv.cuMemcpyDtoH_v2(ctypes.addressof(flag), rows.flag, 4), "cuMemcpyDtoH")
    if flag.value:
        return None
    numbers = np.empty((4, n))
    yoyc = np.empty((2, p))
    squares, cross = np.empty(p), np.empty(p)
    drv.check(drv.cuMemcpyDtoH_v2(numbers.ctypes.data, rows.out, 32 * n), "cuMemcpyDtoH")
    drv.check(drv.cuMemcpyDtoH_v2(yoyc.ctypes.data, rows.yo, 16 * p), "cuMemcpyDtoH")
    drv.check(drv.cuMemcpyDtoH_v2(squares.ctypes.data, store.squares, 8 * p), "cuMemcpyDtoH")
    drv.check(drv.cuMemcpyDtoH_v2(cross.ctypes.data, store.cross, 8 * p), "cuMemcpyDtoH")
    system.yo, system.yc = yoyc[0].copy(), yoyc[1].copy()
    order = layout.order
    system.squares, system.cross = squares[order], cross[order]
    if not fresh and cg.lacks_a_column(solver, system.squares):
        solver.blocks = None
        rows.timing["wait"] += time.perf_counter() - started
        return collect(rows, solver, layout, p, fo, make_rows, workers, ls)      # (again, with the blocks from these rows)
    if fresh:
        _blocks_from_sample(system, sampled, workers)
        if system.finite():
            solver.blocks = system.data_blocks, system.squares.copy()
    else:
        cg.reuse_blocks(solver, system)
    rows.timing["wait"] += time.perf_counter() - started
    gpu.USED["cg sums"] += 1
    return system, numbers[0], numbers[1], numbers[2], numbers[3]


def _blocks_from_sample(system, sampled, workers):
    """The blocks of the data's matrix on the clusters from the rows of `sampled` (in the order of the parameters), scaled to
    the column squares of all the rows (cg.scaled_blocks)."""
    layout, p, lib = system.layout, system.p, native_rows.LIB
    edges = layout.edges
    sizes = [z - a for a, z in zip(edges, edges[1:])]
    syrk = blas.ssyrk()
    totals = [np.zeros((size, size)) for size in sizes]
    parts = [np.ascontiguousarray(rows) for rows in sampled]
    order_ = native_rows.InOrder(lambda part: _add(totals, part),
                                 lambda: [np.zeros((size, size), dtype=np.float32) for size in sizes],
                                 max(1, min(workers, len(parts))) + 2)

    def work(b, state):
        blocks = order_.buffer(b)
        rows = np.empty(parts[b].shape, dtype=np.float32)
        lib.tk_cg_order(len(rows), p, parts[b].ctypes.data, layout.order.ctypes.data, rows.ctypes.data)
        for first, size, block in zip(edges, sizes, blocks):
            syrk(101, 121, 112, size, len(rows), 1.0, rows.ctypes.data + first * 4, p, 0.0, block.ctypes.data, size)
        order_.put(b, blocks)
    with blas.threads(1):
        native_rows.run_blocks(work, len(parts), max(1, min(workers, len(parts))), order_.stop)
    system.data_blocks = cg.scaled_blocks(edges, [block + np.triu(block, 1).T for block in totals], system.squares)


def _add(totals, blocks):
    for total, block in zip(totals, blocks):
        total += block
