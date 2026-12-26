"""The solution of the normal equations of a cycle on the card (docs/findings/gpu.md, "The solution on the card"; `takanawa --gpu`).

A cycle of the least squares needs the shift (the solution of the damped normal equations) and the inverse of the matrix (the
standard uncertainties of the parameters, shift/su, the correlations of the table of the cycle).  The CPU makes them with LAPACK's
Cholesky factor in double precision (lapack.py): for 6600 parameters 0.5 s for the factor and 0.8 s for the inverse in each cycle.
Here the card makes the inverse in single precision and the host corrects the shift in double:

1. The host scales the matrix to a unit diagonal and sends it as floats, in the layout of D of product.cu (`Product`: the upper
   triangle in bands of 128 rows; as floats it takes half of the memory of D, which the host has by now: no memory is added).
2. The kernels of solve.cu sweep it block by block (`Solver.invert`): the matrix of the card is then minus the inverse.
3. The shift: x = A^-1 b by the card, then the residual r = b - A x of the host, in double, from the matrix that is on the host, and
   x += A^-1 r by the card, until the residual is small (iterative refinement).  A residual that does not shrink fast gives the matrix
   up (None): the CPU makes the cycle as it did.
4. The inverse comes back as the packed upper triangle in double, as `lapack.Factor.inverse` gives it, at once and inside the same `try`
   as the rest (`on_card`): a card that fails while it comes back is a card that failed in the solution of the cycle, and the CPU solves
   the same matrix.  Its diagonal is looked at (`MAX_VIF`): a residual of the shift sees only the directions that the right-hand side has,
   not an inverse that is wrong in the directions of a strongly correlated pair.

`factorise` gives a `CardFactor` with the interface of `lapack.Factor` (`solve`, `inverse`), or None where the card cannot do it (no
kernel, a matrix that is not positive definite in single precision, a diagonal that is not positive, a shift that does not converge): the
CPU's route then runs on the matrix as it would have.  Only the thread that makes the cycle uses it.
"""

from __future__ import annotations

import ctypes
import logging
import os
import time
from pathlib import Path

import numpy as np
from scitbx.array_family import flex

from . import fork_blocks, gpu, native_rows
from .gpu import GpuError, _c_int, _c_void, _dev_ptr

LOG = logging.getLogger("takanawa.gpu")

PTX = Path(__file__).resolve().parent / "solve.ptx"        # scripts/build_ptx.sh solve
NB = 64                         # rows of a block of the sweep (NB of solve.cu)
GATHER_THREADS, SCALE_THREADS, PIVOT_THREADS = 256, 128, 256
SYMV_ROW_WARPS = 8              # rows of a block of tk_symv_rows
MIN_ORDER = 100                 # (lapack.MIN_ORDER: scitbx keeps what it makes of a matrix of fewer parameters)
# Below some order the CPU's LAPACK is the faster (the card has its launches, the copies and the conversions to pay for).  Measured on the
# GTX 1080 Ti and the Ryzen 5 3500 (6 threads; docs/findings/gpu.md): the two are even at about 400 parameters, and for 3000 the card needs
# 0.32 of the CPU's time (the factor, the shift and the inverse).  For another card and another CPU the time of the card is taken to be
# that of this machine times REF_GFLOPS / gflops (the nominal speed of the card) times rate / REF_RATE (the speed of the CPU, as
# `gpu.cpu_rate` measures it): it is the faster for orders above REFERENCE_ORDER ((1 - REFERENCE_RATIO) / (1 - ratio))^(1/3), and never
# where `ratio` is 1 or more.
REFERENCE_ORDER = 400
REFERENCE_RATIO = 0.32
TOLERANCE = 1e-7                # the shift is done when |b - A x| <= TOLERANCE |b| (both scaled to a unit diagonal)
MAX_STEPS = 3                   # corrections of the shift
CONTRACTION = 0.01              # the residual of a corrected shift must be at most this much of the one before: the factor by which a correction
                                # shrinks the error is that of the inverse (the norm of I - A X: 5e-5 in the structures, 1e-4 in the worst), so
                                # an inverse that is wrong by a percent is not used
MAX_VIF = 1e4                   # the inverse of the card is used up to this largest A_ii (A^-1)_ii (the matrix as it is solved, damped); above it, or where one
                                # is not finite or not positive, the CPU solves the cycle.  In every cycle the two inputs that do not converge have 1.1e3 and
                                # 1.0e3, the other three structures 20 to 5e2 (docs/findings/gpu.md): 1e4 keeps all of them on the card and is 10 times what
                                # the worst of them has.  Only this matrix is looked at, not the diagonal before the scale factor was taken out as for the
                                # final su (single.py, `Refinement.final_diagonal`): the inverse of a cycle is for the table of the cycle and the limit of
                                # the shift, not for a number that is published, and the shift itself is corrected in double
FUNCTIONS = (b"tk_sweep_gather", b"tk_sweep_pivot", b"tk_sweep_scale", b"tk_sweep_update", b"tk_symv_rows", b"tk_symv_columns",
             b"tk_fc_double")
HOST_COPY_LIMIT = 2 ** 30       # the host's triangle is copied whole for the upload and the residuals up to this many bytes (a piece at a time above it)
SOLVE_BYTES = 16                # bytes of the card's scratch for a parameter, besides the blocks X and W (below)


def attach(device):
    """Load solve.ptx onto the card that was just opened (gpu.Device calls it): `device.solve_kernels` is None when that fails, and
    the CPU solves the cycles then (the card does the rows and the product)."""
    device.solve_kernels = None
    if not PTX.exists():
        return
    drv = device.drv
    module = _c_void()
    try:
        info_log, error_log = ctypes.create_string_buffer(8192), ctypes.create_string_buffer(8192)
        options = (_c_int * 4)(gpu.CU_JIT_INFO_LOG_BUFFER, gpu.CU_JIT_INFO_LOG_BUFFER_SIZE_BYTES, gpu.CU_JIT_ERROR_LOG_BUFFER,
                               gpu.CU_JIT_ERROR_LOG_BUFFER_SIZE_BYTES)
        values = (_c_void * 4)(ctypes.addressof(info_log), 8192, ctypes.addressof(error_log), 8192)
        code = drv.cuModuleLoadDataEx(ctypes.byref(module), PTX.read_bytes() + b"\0", 4, options, values)
        if code:
            raise GpuError("%s %s" % (drv.message(code), gpu._one_line(error_log.value.decode(errors="replace"))), code)
        functions = []
        for name in FUNCTIONS:
            function = _c_void()
            drv.check(drv.cuModuleGetFunction(ctypes.byref(function), module, name), "cuModuleGetFunction")
            functions.append(function)
        address, size = _dev_ptr(), gpu._c_size()
        drv.check(drv.cuModuleGetGlobal_v2(ctypes.byref(address), ctypes.byref(size), module, b"tk_solve_config"),
                  "cuModuleGetGlobal")
        config = (_c_int * 4)()
        drv.check(drv.cuMemcpyDtoH_v2(ctypes.addressof(config), address.value, 16), "cuMemcpyDtoH")
        if tuple(config) != (NB, gpu.TILE_ROWS, 64, 256):
            raise GpuError("the kernel has blocks of %d rows, bands of %d and tiles of %d x %d" % tuple(config))
    except gpu.Cancelled:
        if module:
            device.give_back(drv.cuModuleUnload, module)
        raise
    except Exception as e:      # noqa: BLE001 - GpuError, or what is not the driver's answer
        LOG.debug("the kernel of the solution (%s) is not loaded: %s", PTX.name, gpu._one_line(e))
        if module:
            device.give_back(drv.cuModuleUnload, module)
        return
    device.solve_kernels = (module, *functions)


def detach(device):
    """Give the module back (gpu.Device.close)."""
    kernels = getattr(device, "solve_kernels", None)
    if kernels:
        device.give_back(device.drv.cuModuleUnload, kernels[0])
    device.solve_kernels = None


def minimum_order(gflops, rate):
    """The order from which the card solves the matrix of a cycle faster than the CPU's LAPACK, for a card of `gflops` (its nominal FP32)
    and a CPU whose `ssyrk` makes `rate` GFLOPS in a thread (None: that of the machine of the measurements); infinity where it is never."""
    ratio = REFERENCE_RATIO * gpu.REF_GFLOPS / gflops * (gpu.REF_RATE if rate is None else rate) / gpu.REF_RATE
    if ratio >= 1.0:
        return float("inf")
    return max(MIN_ORDER, REFERENCE_ORDER * ((1.0 - REFERENCE_RATIO) / (1.0 - ratio)) ** (1.0 / 3.0))


def wanted_for(device, n):
    """Whether the card is to solve a matrix of order n: it has the kernels, and the order is above the line of this card and this CPU."""
    if getattr(device, "solve_kernels", None) is None or n < MIN_ORDER:
        return False
    workers = fork_blocks.SETTINGS.workers
    line = device.solve_lines.get(workers)
    if line is None:
        line = device.solve_lines[workers] = minimum_order(device.info.gflops, gpu.cpu_rate(max(workers, 1)))
        LOG.debug("the card solves the cycles from the order %s", "inf" if line == float("inf") else "%.0f" % line)
    return n >= line


def scratch_needed(p):
    """The bytes that the solution holds on the card besides D (whose memory the matrix takes): the blocks X and W of the sweep (NB rows
    of p floats each), the vectors and the pivot block, and 4 bytes of flags."""
    return 2 * 4 * NB * p + SOLVE_BYTES * p + 4 * NB * NB + 256


def pad4(p):
    """The length of a row of the float matrix: p rounded up to a multiple of 4 (solve.cu: a thread takes 4 elements at once)."""
    return (p + 3) & ~3


def band_offset(band, p):
    """The elements before the band `band` of the float matrix of order p (gpu.band_elements of the bands before it, for the rows of
    length pad4(p))."""
    ld = pad4(p)
    return gpu.TILE_ROWS * band * ld - (gpu.TILE_ROWS * gpu.TILE_ROWS // 2) * band * (band - 1)


def _start(row, n):
    """The index in the packed upper triangle by rows of the first element of the row `row`."""
    return row * n - row * (row - 1) // 2


class HostMatrix:
    """The packed upper triangle of the host (a flex.double) for the upload and the residuals of the shift: a numpy copy of all of it
    (one pass over it, the fastest) where it is not larger than HOST_COPY_LIMIT, a piece at a time (the rows of a band, copied from the
    flex array when they are asked for) where it is, so that no second triangle is held for a structure of many thousands of parameters
    (D-159)."""

    def __init__(self, packed, n):
        self.packed, self.n = packed, n
        self.whole = packed.as_numpy_array() if 8 * (n * (n + 1) // 2) <= HOST_COPY_LIMIT else None

    def rows(self, first, end):
        """The elements of the packed triangle of the rows first .. end - 1, a numpy array of doubles."""
        start, stop = _start(first, self.n), _start(end, self.n)
        if self.whole is not None:
            return self.whole[start:stop]
        return np.frombuffer(self.packed.slice_to_byte_str(start, stop), dtype=float)

    def bands(self):
        """(first row, end row, the elements of the rows) of the bands of 128 rows."""
        for first in range(0, self.n, gpu.TILE_ROWS):
            end = min(first + gpu.TILE_ROWS, self.n)
            yield first, end, self.rows(first, end)


class Solver:
    """The memory and the kernels of the solution on the card, for the Product of p parameters (made when the first cycle is solved; given
    back with the rows: `Device.release_extras`)."""

    stream = None

    def __init__(self, product):
        self.product, self.device, self.p = product, product.device, product.p
        d, p = self.device, self.p
        ld = pad4(p)
        self.closed = False
        self.timing = {"upload": 0.0, "sweep": 0.0, "vectors": 0.0, "download": 0.0}
        self.matrix = product.d_pointer
        self.x_block = self.w_block = self.pivot = self.flag = self.vector = self.result = 0
        self.stage = self.small = 0
        self.events = [None, None]
        self.busy = [False, False]
        d.extras.add(self)
        try:
            self.x_block = d.alloc(4 * NB * p)
            self.w_block = d.alloc(4 * NB * p)
            self.pivot = d.alloc(4 * NB * NB)
            self.flag = d.alloc(4)
            self.vector = d.alloc(8 * p)
            self.result = d.alloc(8 * p)
            self.stage = d.alloc_host(2 * 4 * gpu.TILE_ROWS * ld)
            self.halves = [np.ctypeslib.as_array((ctypes.c_float * (gpu.TILE_ROWS * ld)).from_address(self.stage + 4 * gpu.TILE_ROWS * ld * k))
                           for k in range(2)]
            self.small = d.alloc_host(16 * p + 8)
            self.small_in = np.ctypeslib.as_array((ctypes.c_double * p).from_address(self.small))
            self.small_out = np.ctypeslib.as_array((ctypes.c_double * p).from_address(self.small + 8 * p))
            self.small_flag = np.ctypeslib.as_array((ctypes.c_int * 1).from_address(self.small + 16 * p))
            self.events = [d.event(), d.event()]
        except BaseException:
            self.close()
            raise

    def close(self):
        """Give back what it holds, after the work that is queued (a card that did not answer is not asked)."""
        if self.closed:
            return
        self.closed = True
        d = self.device
        if d.hung:
            self.forget()
            return
        d.wait_for_the_queues()
        for event in self.events:
            d.destroy_event(event)
        for pointer in (self.x_block, self.w_block, self.pivot, self.flag, self.vector, self.result):
            d.free(pointer)
        d.free_host(self.stage)
        d.free_host(self.small)
        self._cleared()

    def forget(self):
        self.closed = True
        self._cleared()

    def _cleared(self):
        self.x_block = self.w_block = self.pivot = self.flag = self.vector = self.result = self.stage = self.small = 0
        self.events = [None, None]
        self.halves = self.small_in = self.small_out = self.small_flag = None
        if getattr(self.product, "solver", None) is self:
            self.product.solver = None

    # -- the matrix to the card and back, a band of 128 rows at a time

    def _wait_half(self, k):
        if self.busy[k]:
            self.device.wait_event(self.events[k])
            self.busy[k] = False

    def upload(self, host, n, scale):
        """The matrix (a HostMatrix) scaled by `scale` (a numpy array: A_ij scale_i scale_j) to the card, as floats in the bands of D."""
        d, drv = self.device, self.device.drv
        d.bind()
        started = time.perf_counter()
        for band, (first, end, piece) in enumerate(host.bands()):
            rows = end - first
            k = band % 2
            self._wait_half(k)
            native_rows.LIB.tk_band_to_float(n, first, rows, piece.ctypes.data, scale.ctypes.data, self.halves[k].ctypes.data)
            drv.check(drv.cuMemcpyHtoDAsync_v2(self.matrix + 4 * band_offset(band, n), self.halves[k].ctypes.data,
                                               4 * rows * (pad4(n) - first), d.compute_stream), "cuMemcpyHtoDAsync")
            drv.check(drv.cuEventRecord(self.events[k], d.compute_stream), "cuEventRecord")
            self.busy[k] = True
        self.timing["upload"] += time.perf_counter() - started

    def download(self, n, scale):
        """The matrix of the card (minus the inverse of the scaled matrix) as the packed upper triangle of the inverse of the matrix
        itself, a flex.double (the two halves of the page-locked memory take a band each, one is copied while the other is made into
        doubles)."""
        d, drv = self.device, self.device.drv
        d.bind()
        started = time.perf_counter()
        bands = -(-n // gpu.TILE_ROWS)
        packed = flex.double()
        packed.reserve(n * (n + 1) // 2)

        def issue(band):
            first = band * gpu.TILE_ROWS
            rows = min(gpu.TILE_ROWS, n - first)
            k = band % 2
            self._wait_half(k)
            drv.check(drv.cuMemcpyDtoHAsync_v2(self.halves[k].ctypes.data, self.matrix + 4 * band_offset(band, n),
                                               4 * rows * (pad4(n) - first), d.compute_stream), "cuMemcpyDtoHAsync")
            drv.check(drv.cuEventRecord(self.events[k], d.compute_stream), "cuEventRecord")
            self.busy[k] = True
        for band in range(min(2, bands)):
            issue(band)
        for band in range(bands):
            first = band * gpu.TILE_ROWS
            rows = min(gpu.TILE_ROWS, n - first)
            k = band % 2
            d.wait_event(self.events[k])
            self.busy[k] = False
            piece = np.empty(_start(first + rows, n) - _start(first, n))
            native_rows.LIB.tk_band_from_float(n, first, rows, self.halves[k].ctypes.data, scale.ctypes.data, piece.ctypes.data)
            if band + 2 < bands:
                issue(band + 2)
            packed.extend(flex.double(piece))
        self.timing["download"] += time.perf_counter() - started
        return packed

    # -- the sweep

    def invert(self, n):
        """Sweep the matrix that is on the card: it is minus its inverse afterwards.  False when a pivot of the sweep is not positive or not
        finite (the matrix is not positive definite in single precision)."""
        d, drv = self.device, self.device.drv
        d.bind()
        started = time.perf_counter()
        gather, pivot, scale, update = d.solve_kernels[1:5]
        drv.check(drv.cuMemsetD32Async(self.flag, 0, 1, d.compute_stream), "cuMemsetD32Async")
        grid_gather = -(-n // GATHER_THREADS)
        grid_scale = -(-n // SCALE_THREADS)
        grid_update = (-(-n // 64), -(-n // gpu.TILE_ROWS), 1)
        matrix, x, w, p_block, flag = (_dev_ptr(self.matrix), _dev_ptr(self.x_block), _dev_ptr(self.w_block),
                                       _dev_ptr(self.pivot), _dev_ptr(self.flag))
        for k0 in range(0, n, NB):
            nbk = min(NB, n - k0)
            d.launch(gather, (grid_gather, nbk, 1), (GATHER_THREADS, 1, 1), [matrix, x, _c_int(n), _c_int(k0), _c_int(nbk)],
                     d.compute_stream)
            d.launch(pivot, (1, 1, 1), (PIVOT_THREADS, 1, 1), [x, p_block, _c_int(n), _c_int(k0), _c_int(nbk), flag], d.compute_stream)
            d.launch(scale, (grid_scale, 1, 1), (SCALE_THREADS, 1, 1), [p_block, x, w, _c_int(n), _c_int(nbk)], d.compute_stream)
            d.launch(update, grid_update, (256, 1, 1), [matrix, x, w, p_block, _c_int(n), _c_int(k0), _c_int(nbk)], d.compute_stream)
        drv.check(drv.cuMemcpyDtoHAsync_v2(self.small_flag.ctypes.data, self.flag, 4, d.compute_stream), "cuMemcpyDtoHAsync")
        d.synchronize(d.compute_stream)
        self.timing["sweep"] += time.perf_counter() - started
        return int(self.small_flag[0]) == 0

    def multiply(self, v, n):
        """M v for the matrix M of the card (minus the inverse of the scaled matrix), `v` a numpy array of n doubles: a new array."""
        d, drv = self.device, self.device.drv
        d.bind()
        started = time.perf_counter()
        self.small_in[:n] = v
        drv.check(drv.cuMemcpyHtoDAsync_v2(self.vector, self.small_in.ctypes.data, 8 * n, d.compute_stream), "cuMemcpyHtoDAsync")
        rows, columns = d.solve_kernels[5:7]
        d.launch(rows, (-(-n // SYMV_ROW_WARPS), 1, 1), (32 * SYMV_ROW_WARPS, 1, 1),
                 [_dev_ptr(self.matrix), _dev_ptr(self.vector), _dev_ptr(self.result), _c_int(n)], d.compute_stream)
        d.launch(columns, (-(-n // SCALE_THREADS), 1, 1), (SCALE_THREADS, 1, 1),
                 [_dev_ptr(self.matrix), _dev_ptr(self.vector), _dev_ptr(self.result), _c_int(n)], d.compute_stream)
        drv.check(drv.cuMemcpyDtoHAsync_v2(self.small_out.ctypes.data, self.result, 8 * n, d.compute_stream), "cuMemcpyDtoHAsync")
        d.synchronize(d.compute_stream)
        self.timing["vectors"] += time.perf_counter() - started
        return np.array(self.small_out[:n])


def _symv(host, n, x):
    """A x for the symmetric matrix of the HostMatrix, in double (the same order of the additions whatever the pieces are)."""
    y = np.zeros(n)
    for first, end, piece in host.bands():
        native_rows.LIB.tk_symv_rows(n, first, end, piece.ctypes.data, x.ctypes.data, y.ctypes.data)
    return y


class CardFactor:
    """What `lapack.Factor` is for the matrix that the card has inverted: `solve` the shift (corrected by the residual in double),
    `fetch_inverse` the packed inverse in double (brought from the card, once, by `on_card`), `inverse` a copy of it.  The matrix of the
    card stays until the inverse is brought (the next cycle's sum overwrites it)."""

    def __init__(self, solver, host, n, scale, diagonal):
        self.solver, self.host, self.n, self.scale = solver, host, n, scale     # (`host`, the HostMatrix, is dropped by `solve`)
        self.diagonal = diagonal            # A_ii of the matrix as it is solved
        self._inverse = None
        self._taken = False
        self.residuals = ()
        self.vif = None

    def solve(self, right_hand_side):
        """The solution of A x = b for the matrix A and the b given, as a flex.double; ArithmeticError where the corrections do not
        converge."""
        n, scale = self.n, self.scale
        if self.host is None:
            raise ArithmeticError("the matrix is not at hand for a second solution")
        b = np.array(right_hand_side.as_numpy_array(), dtype=float)
        scaled = b * scale
        norm = float(np.linalg.norm(scaled))
        if not np.isfinite(norm):
            raise ArithmeticError("the right-hand side is not finite")
        if norm == 0.0:
            self.residuals = (0.0,)
            return flex.double(n, 0.0)
        y = -self.solver.multiply(scaled, n)
        residuals = []
        for step in range(MAX_STEPS + 1):
            r = (b - _symv(self.host, n, y * scale)) * scale
            relative = float(np.linalg.norm(r)) / norm
            residuals.append(relative)
            self.residuals = tuple(residuals)
            if not np.isfinite(relative):
                raise ArithmeticError("the shift of the card is not finite")
            if relative <= TOLERANCE:
                break
            if step and relative > CONTRACTION * residuals[-2]:
                raise ArithmeticError("the correction of the shift does not converge (residuals %s)" % self.text_of_residuals())
            if step == MAX_STEPS:
                raise ArithmeticError("the shift is not corrected in %d steps (residuals %s)" % (MAX_STEPS, self.text_of_residuals()))
            y = y - self.solver.multiply(r, n)
        self.residuals = tuple(residuals)
        self.host = None            # (the copy of the matrix is not held for the inverse: 4 p^2 bytes less of the host's memory)
        return flex.double(y * scale)

    def text_of_residuals(self):
        return ", ".join("%.2g" % v for v in self.residuals)

    def fetch_inverse(self):
        """Bring the inverse from the card (a GpuError where the card fails) and look at it: ArithmeticError where the largest
        A_ii (A^-1)_ii is above MAX_VIF, or one of them is not finite or not positive (a matrix that is not positive definite has an inverse
        whose diagonal is not).  The residual of the shift sees only the directions of the right-hand side."""
        inverse = self.solver.download(self.n, self.scale)
        factors = self.diagonal * np.array(inverse.matrix_packed_u_diagonal().as_numpy_array(), dtype=float)
        self.vif = worst = float(np.max(factors)) if len(factors) else 1.0
        LOG.debug("the inverse of the cycle on the card: the largest A_ii (A^-1)_ii is %.3g", worst)
        if not (np.all(np.isfinite(factors)) and np.min(factors) > 0.0 and worst <= MAX_VIF):
            raise ArithmeticError("the inverse of the card is not used: A_ii (A^-1)_ii is %s" % (
                "not finite or not positive" if not (np.all(np.isfinite(factors)) and np.min(factors) > 0.0) else "%.3g, above %.3g" % (worst, MAX_VIF)))
        self._inverse = inverse

    @property
    def taken(self):
        """Whether the inverse was handed over (`inverse(take=True)`): this factor has no other."""
        return self._taken

    def inverse(self, take=False):
        """A new flex.double: the packed upper triangle of A^-1 (what `fetch_inverse` brought).  `take` hands over the matrix that was
        brought, without the copy (175 MB for 6600 parameters, which the first touch of the pages costs 0.1 s): for the caller that is the
        last to ask for it (the cycle makes its covariance matrix once, `refine._OnceInverted`); a call after it raises."""
        if self._taken:
            raise RuntimeError("the inverse of the card was handed over")
        if self._inverse is None:
            raise RuntimeError("the inverse of the card was not brought")
        if take:
            self._taken, inverse, self._inverse = True, self._inverse, None
            return inverse
        return self._inverse.deep_copy()


def solver_of(product):
    """The Solver of the Product (made now if it has none)."""
    solver = getattr(product, "solver", None)
    if solver is None or solver.closed:
        product.solver = solver = Solver(product)
    return solver


def factorise(product, packed, n):
    """The CardFactor of the matrix `packed` (the packed upper triangle by rows, a flex.double, damped as it is to be solved) of order n,
    or None: the card has no kernel for it, the diagonal is not positive, or the sweep in single precision finds no positive definite matrix.
    Raises GpuError where the card fails."""
    d = product.device
    if (n != product.p or native_rows.LIB is None or d.hung or d.closed or os.getpid() != d.pid or getattr(product, "no_solver", False)
            or not wanted_for(d, n)):
        return None
    diagonal = np.array(packed.matrix_packed_u_diagonal().as_numpy_array(), dtype=float)
    if not (np.all(np.isfinite(diagonal)) and np.all(diagonal > 0.0)):
        return None
    scale = 1.0 / np.sqrt(diagonal)
    solver = solver_of(product)
    host = HostMatrix(packed, n)           # (a copy of the triangle for the upload and the residuals of the shift, where it is not large)
    solver.upload(host, n, scale)
    if not solver.invert(n):
        gpu.LOG.debug("the matrix of the cycle is not positive definite in single precision: the CPU solves it")
        return None
    return CardFactor(solver, host, n, scale, diagonal)


def on_card(ls, product, n):
    """(CardFactor, shift) for the normal matrix of the cycle in `ls` (damped, as it is to be solved: its packed upper triangle, a
    flex.double), or None where the CPU solves it.  The card was used for the sum of this cycle (`product`).  The shift and the inverse
    both come from the card here (the inverse is brought now, so that every call of the card that the cycle needs is in this `try`).  A
    matrix that single precision cannot invert, a shift that does not converge, an inverse that `CardFactor.fetch_inverse` does not
    trust, or the memory of the card for it (the cycle's sums are the card's all the same) leave the cycle to the CPU, without a word
    (DEBUG); a card that fails, in any call, takes the run to the CPU (`gpu.failed`)."""
    if product.closed or product.device.closed or product.device.hung:
        return None
    packed = ls.normal_matrix_packed_u()
    try:
        factor = factorise(product, packed, n)
        if factor is None:
            return None
        shift = factor.solve(ls.opposite_of_gradient())
        factor.fetch_inverse()
        return factor, shift
    except ArithmeticError as error:
        LOG.debug("the cycle is solved by the CPU: %s", error)
        return None
    except GpuError as error:
        if error.code == gpu.CUDA_ERROR_OUT_OF_MEMORY and getattr(product, "solver", None) is None:
            LOG.debug("the cycle is solved by the CPU: no memory on the card for the solution (%s)", error)
            product.no_solver = True
            return None
        gpu.failed(error, solving=True)
        return None
