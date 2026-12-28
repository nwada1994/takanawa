"""The normal matrix of a cycle that stays on the card (`takanawa --gpu`; docs/findings/gpu.md, "Restraints and damping on the card").

The sum D that the card made (gpu.Product) does not come back to the host, which sends what it adds to the matrix (the restraints, the
origin-fixing rows, DAMP on the diagonal).  The kernels of matrix.cu do each step with the operations of the host's route in their order,
so that the matrix, its float form, the residual of the shift and so the output are the same to the last bit as when D comes back.  The
host has the diagonal of the matrix (in the packed triangle of its least-squares object, where scitbx damps it) and the right-hand side.
What the card cannot do leaves the matrix to the host, where it is the one that the host would have made (`CardMatrix.bring_back`): a
matrix that single precision cannot factorise, a shift whose residual does not shrink, an inverse that is not trusted, no memory for the
places of the restraints.  No memory for the matrix itself leaves it to the host from the start (`_keep`).  A card that fails takes the
matrix with it: the card is given up and the cycle is made again, on the CPU (`CardLost`, refine.Refinement.cycle)."""

from __future__ import annotations

import contextlib
import ctypes
import functools
import logging
import os
from pathlib import Path

import numpy as np
from scitbx.array_family import flex

from . import gpu, gpu_solve
from .gpu import GpuError, _c_int, _dev_ptr

LOG = logging.getLogger("takanawa.gpu")

PTX = Path(__file__).resolve().parent / "matrix.ptx"       # scripts/build_ptx.sh matrix
THREADS = 256
FUNCTIONS = (b"tk_d_finite", b"tk_d_gather", b"tk_d_scatter", b"tk_d_reduce", b"tk_d_rank1", b"tk_d_float", b"tk_d_symv")
FINITE, GATHER, SCATTER, REDUCE, RANK1, FLOAT, SYMV = range(len(FUNCTIONS))


class CardLost(RuntimeError):
    """The card failed while the normal matrix of the cycle was on it: the cycle is made again (Refinement.cycle), on the CPU."""


def _double(value):
    return ctypes.c_double(value)


def attach(device):
    """Load matrix.ptx onto the card that was just opened (gpu.Device calls it): `device.matrix_kernels` is None when that fails, and
    the matrix comes back to the host then."""
    device.matrix_kernels = device.load_kernels(PTX, FUNCTIONS, "matrix on the card", b"tk_matrix_config", (gpu.TILE_ROWS, THREADS))


def detach(device):
    """Give the module back (gpu.Device.close)."""
    kernels = getattr(device, "matrix_kernels", None)
    if kernels:
        device.give_back(device.drv.cuModuleUnload, kernels[0])
    device.matrix_kernels = None


def d_places(rows, columns, p):
    """The places of the elements (rows_k, columns_k), columns_k >= rows_k, in D (`d_index` of matrix.cu)."""
    band = rows // gpu.TILE_ROWS
    first = band * gpu.TILE_ROWS
    return (gpu.TILE_ROWS * band * p - (gpu.TILE_ROWS * gpu.TILE_ROWS // 2) * band * (band - 1) + (rows - first) * (p - first)
            + (columns - first))


def packed_starts(p):
    """The places of the diagonal elements in the packed upper triangle by rows."""
    rows = np.arange(p, dtype=np.int64)
    return rows * p - rows * (rows - 1) // 2


def projected_places(columns, floor, p):
    """(the places in D of the elements of the upper triangle whose row or column is one of `columns`, each once; what goes there:
    `floor` on the diagonal, else 0).  A row of the matrix at a time: BLOC takes out most of the parameters of a large structure."""
    out = np.zeros(p, dtype=bool)
    out[columns] = True
    every = np.arange(p, dtype=np.int64)
    places, values = [], []
    for row in range(p):
        across = every[row:] if out[row] else every[row:][out[row:]]
        places.append(d_places(row, across, p))
        values.append(np.zeros(across.size))
        if out[row]:
            values[-1][0] = floor
    return np.concatenate(places), np.concatenate(values)


def work_bytes(p):
    """The bytes of the card that a Work of p parameters takes: the float matrix, two vectors of p doubles, the places of the
    diagonal and a flag (the places of the restraint elements come later: `CardMatrix.place`)."""
    return 4 * gpu.band_elements(gpu_solve.pad4(p)) + 24 * p + 4


class Work:
    """The memory of the card for the matrix, for the Product of p parameters (kept from a cycle to the next; given back with the rows,
    `Device.release_extras`): the float matrix of the sweep (D stays in double for the residual), vectors, the places of the restraint
    elements (from the pattern of the restraint rows, which does not change from one cycle to the next)."""

    stream = None

    def __init__(self, product):
        self.product, self.device, self.p = product, product.device, product.p
        d, p = self.device, self.p
        self.closed = False
        self.float_matrix = self.one = self.two = self.flag = self.diagonal_places = 0
        self.places = self.values = 0
        self.capacity = 0
        self.pattern = None             # (indptr, cols) of the restraint rows that `at` and `places` are of
        self.at = None                  # the places of the packed triangle that they add to (a flex.size_t; `places` are those of D)
        self.count = 0                  # ... how many
        d.extras.add(self)
        try:
            self.float_matrix = d.alloc(4 * gpu.band_elements(gpu_solve.pad4(p)))
            self.one, self.two = d.alloc(8 * p), d.alloc(8 * p)
            self.flag = d.alloc(4)
            self.diagonal_places = d.alloc(8 * p)
            places = d_places(np.arange(p, dtype=np.int64), np.arange(p, dtype=np.int64), p)
            self.upload(self.diagonal_places, places)
            d.synchronize(d.compute_stream)
        except BaseException:
            self.close()
            raise

    def close(self):
        if self.closed:
            return
        self.closed = True
        d = self.device
        if d.hung:
            self.forget()
            return
        d.wait_for_the_queues()
        for pointer in (self.float_matrix, self.one, self.two, self.flag, self.diagonal_places, self.places, self.values):
            d.free(pointer)
        self._cleared()

    def forget(self):
        self.closed = True
        self._cleared()

    def _cleared(self):
        self.float_matrix = self.one = self.two = self.flag = self.diagonal_places = self.places = self.values = 0
        self.pattern = self.at = None
        if getattr(self.product, "matrix_work", None) is self:
            self.product.matrix_work = None

    # -- copies and kernels, all in the stream of the kernels

    def upload(self, pointer, array):
        """`array` (contiguous; not touched until the next `synchronize`) to the card."""
        d = self.device
        d.drv.check(d.drv.cuMemcpyHtoDAsync_v2(pointer, array.ctypes.data, array.nbytes, d.compute_stream), "cuMemcpyHtoDAsync")

    def download(self, pointer, array):
        d = self.device
        d.drv.check(d.drv.cuMemcpyDtoHAsync_v2(array.ctypes.data, pointer, array.nbytes, d.compute_stream), "cuMemcpyDtoHAsync")
        d.synchronize(d.compute_stream)

    def launch(self, index, grid, arguments):
        d = self.device
        d.launch(d.matrix_kernels[1 + index], (grid, 1, 1), (THREADS, 1, 1), arguments, d.compute_stream)


def work_of(product):
    work = getattr(product, "matrix_work", None)
    if work is None or work.closed:
        product.matrix_work = work = Work(product)
    return work


@contextlib.contextmanager
def card_work():
    """A failure of the card in the work on the matrix: the card is given up (`gpu.failed`) and the cycle is made again (CardLost)."""
    try:
        yield
    except GpuError as error:
        gpu.failed(error, solving=True)
        raise CardLost(str(error)) from error


def _on_card(method):
    """A step of CardMatrix that works on the card: the matrix must still be there, and what fails gives the card up (`card_work`).
    Such a step does not call another one (`gpu._driver_calls` would make a GpuError of the CardLost of the inner one)."""
    driver = gpu._driver_calls(method)

    @functools.wraps(method)
    def call(self, *args):
        with card_work():
            if not self.valid():
                raise GpuError("the normal matrix of the cycle is not on the card any more")
            self.device.bind()
            return driver(self, *args)
    return call


class _OriginTarget:
    """What `origin.OriginRows.add_to` adds to: the diagonal is read from the host's packed triangle (which has it), the row goes to
    the card, and the right-hand side gets what scitbx's add_equation gives it (w b a, with b 0)."""

    def __init__(self, ls, matrix):
        self.ls, self.matrix = ls, matrix

    def normal_matrix_packed_u(self):
        return self.ls.normal_matrix_packed_u()

    def add_equation(self, b, a, w):
        row = np.array(a.as_numpy_array(), dtype=float)
        self.matrix.rank1(row, w)
        self.ls.opposite_of_gradient().__iadd__(flex.double((w * b) * row))


class CardMatrix:
    """The matrix of one cycle on the card: D of its Product, as long as no other sum or solution writes into D (`valid`)."""

    def __init__(self, work, stage):
        self.work, self.product, self.p = work, work.product, work.p
        self.device = work.device
        self.number = self.product.sum_number
        self.stage = stage              # (page-locked memory for bringing D back: that of the rows)
        self.solved = False             # the card has been asked for the solution

    def valid(self):
        return (not self.work.closed and not self.product.closed and not self.device.hung and not self.device.closed
                and self.product.sum_number == self.number)

    # -- the steps of native_rows.reduced_equations

    @_on_card
    def diagonal(self):
        work, p = self.work, self.p
        out = np.empty(p)
        work.launch(GATHER, -(-p // THREADS), [_dev_ptr(self.product.d_pointer), _dev_ptr(work.diagonal_places), _dev_ptr(work.one),
                                               _c_int(p)])
        work.download(work.one, out)
        return out

    @_on_card
    def reduce(self, yc, gradient_of_k, k, yc2, norm):
        work, p = self.work, self.p
        y, g = np.ascontiguousarray(yc, dtype=float), np.ascontiguousarray(gradient_of_k, dtype=float)
        work.upload(work.one, y)
        work.upload(work.two, g)
        work.launch(REDUCE, p, [_dev_ptr(self.product.d_pointer), _dev_ptr(work.one), _dev_ptr(work.two), _double(k * k), _double(k),
                                _double(yc2), _double(norm), _c_int(p)])
        self.device.synchronize(self.device.compute_stream)

    # -- the steps of refine.StableLeastSquares.build_up

    @_on_card
    def place(self, restraint_rows):
        """`work.at`, the places of the packed triangle that the restraint rows add to (each once, whatever their values), and on the
        card the places of the same elements in D; kept for the cycles whose rows have the same form.  The products of the rows are
        made a chunk at a time (sparse_rows.Rows.places).  False where the card has no memory for them (the matrix is not kept on it
        from the next cycle on either)."""
        work, d, p = self.work, self.device, self.p
        rows_with_entries = [rows for rows in restraint_rows if rows.cols is not None and len(rows.cols)]
        pattern = [(rows.indptr, rows.cols) for rows in rows_with_entries]
        if _same_pattern(work.pattern, pattern):
            return True
        work.pattern = None
        at = np.empty(0, dtype=np.int64)
        for rows in rows_with_entries:
            for places in rows.places():
                at = np.union1d(at, places)
        count = len(at)
        if count > work.capacity:
            d.free(work.places)
            d.free(work.values)
            work.places = work.values = work.capacity = 0
            try:
                if d.memory()[0] < 16 * count + gpu.HEADROOM:
                    raise GpuError("not enough memory is free", gpu.CUDA_ERROR_OUT_OF_MEMORY)
                work.places = d.alloc(8 * count)
                work.values = d.alloc(8 * count)
            except GpuError as e:
                if e.code != gpu.CUDA_ERROR_OUT_OF_MEMORY:
                    raise
                LOG.debug("no memory on the card for the %d elements of the restraints: %s", count, e)
                self.product.no_matrix = True
                return False
            work.capacity = count
        if count:
            starts = packed_starts(p)
            rows = np.searchsorted(starts, at, side="right") - 1
            places = np.ascontiguousarray(d_places(rows, at - starts[rows] + rows, p), dtype=np.int64)
            work.upload(work.places, places)
            d.synchronize(d.compute_stream)
        work.at, work.count = flex.size_t(np.ascontiguousarray(at, dtype=np.uint64)), count
        work.pattern = [(indptr.copy(), cols.copy()) for indptr, cols in pattern]
        return True

    def assemble(self, ls, right_hand_side, restraint_rows):
        """What `build_up` does to the matrix of the host after the sums (`place` has been asked): the restraint rows add by their
        own `Rows.add_to` to the elements of D that come to the host's packed triangle and go back; the origin-fixing rows are added
        on the card.  The host's triangle gets the diagonal, which is returned."""
        work = self.work
        host, gradient = ls.normal_matrix_packed_u(), ls.opposite_of_gradient()
        gradient += right_hand_side
        if work.count:
            host.set_selected(work.at, flex.double(self.gather()))
        for rows in restraint_rows:
            rows.add_to(host, gradient, ls.restraint_factor)
        if work.count:
            self.scatter(host.select(work.at).as_numpy_array())
            host.set_selected(work.at, flex.double(work.count, 0.0))        # (the host's triangle has the diagonal only)
        self._diagonal_to_host(ls)
        jacobian = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
        if getattr(ls, "block", None) is not None:
            jacobian = ls.block.mask(jacobian)      # (BLOC: blocked.py)
        ls.origin_fixing_restraint.add_to(_OriginTarget(ls, self), jacobian, ls.reparametrisation.asu_scatterer_parameters)
        return self._diagonal_to_host(ls)

    @_on_card
    def gather(self):
        """D[work.places], in the order of `work.at`."""
        work = self.work
        out = np.empty(work.count)
        work.launch(GATHER, -(-work.count // THREADS), [_dev_ptr(self.product.d_pointer), _dev_ptr(work.places),
                                                        _dev_ptr(work.values), _c_int(work.count)])
        work.download(work.values, out)
        return out

    @_on_card
    def scatter(self, values):
        """D[work.places] = values."""
        work = self.work
        values = np.ascontiguousarray(values, dtype=float)
        work.upload(work.values, values)
        work.launch(SCATTER, -(-work.count // THREADS), [_dev_ptr(self.product.d_pointer), _dev_ptr(work.places),
                                                         _dev_ptr(work.values), _c_int(work.count)])
        self.device.synchronize(self.device.compute_stream)

    def _diagonal_to_host(self, ls):
        diagonal = self.diagonal()
        ls.normal_matrix_packed_u().set_selected(flex.size_t(np.ascontiguousarray(packed_starts(self.p), dtype=np.uint64)),
                                                 flex.double(diagonal))
        return diagonal

    @_on_card
    def rank1(self, row, weight):
        work, p = self.work, self.p
        work.upload(work.one, row)
        work.launch(RANK1, p, [_dev_ptr(self.product.d_pointer), _dev_ptr(work.one), _double(weight), _c_int(p)])
        self.device.synchronize(self.device.compute_stream)

    def project(self, ls, columns, floor):
        """What `refine._regularize_unidentifiable_columns` does (D-50), to the matrix on the card, to the host's diagonal and to the
        right-hand side: the rows and columns `columns` become 0, their diagonal elements `floor`.  Sets
        `ls.regularized_columns`.  False where the card has no memory for the places."""
        if len(columns):
            p = self.p
            columns = np.asarray(columns, dtype=np.int64)
            if not self.put(*projected_places(columns, floor, p)):
                return False
            host, gradient, starts = ls.normal_matrix_packed_u(), ls.opposite_of_gradient(), packed_starts(p)
            for column in columns:
                host[int(starts[column])] = floor
                gradient[int(column)] = 0
        ls.regularized_columns = tuple(int(i) for i in columns)
        return True

    @_on_card
    def put(self, places, values):
        """D[places] = values, for places that are all different.  False where the card has no memory for them."""
        d = self.device
        at = to = 0
        try:
            try:
                at = d.alloc(8 * len(places))
                to = d.alloc(8 * len(places))
            except GpuError as e:
                if e.code != gpu.CUDA_ERROR_OUT_OF_MEMORY:
                    raise
                LOG.debug("no memory on the card for the %d elements of the projection: %s", len(places), e)
                self.product.no_matrix = True
                return False
            self.work.upload(at, places)
            values = np.ascontiguousarray(values, dtype=float)
            self.work.upload(to, values)
            self.work.launch(SCATTER, -(-len(places) // THREADS), [_dev_ptr(self.product.d_pointer), _dev_ptr(at), _dev_ptr(to),
                                                                   _c_int(len(places))])
            d.synchronize(d.compute_stream)
        finally:
            d.free(at)
            d.free(to)
        return True

    # -- the steps of the solution

    @_on_card
    def set_diagonal(self, diagonal):
        work, p = self.work, self.p
        values = np.ascontiguousarray(diagonal, dtype=float)
        work.upload(work.one, values)
        work.launch(SCATTER, -(-p // THREADS), [_dev_ptr(self.product.d_pointer), _dev_ptr(work.diagonal_places), _dev_ptr(work.one),
                                                _c_int(p)])
        self.device.synchronize(self.device.compute_stream)

    @_on_card
    def make_float(self, scale):
        """The float matrix of the sweep, scaled to a unit diagonal, from D."""
        work, p = self.work, self.p
        values = np.ascontiguousarray(scale, dtype=float)
        work.upload(work.one, values)
        work.launch(FLOAT, p, [_dev_ptr(self.product.d_pointer), _dev_ptr(work.float_matrix), _dev_ptr(work.one), _c_int(p)])
        self.device.synchronize(self.device.compute_stream)

    @_on_card
    def times(self, x):
        """A x for the matrix on the card, in double (gpu_solve.CardFactor: the residual of the shift)."""
        work, p = self.work, self.p
        values = np.ascontiguousarray(x, dtype=float)
        work.upload(work.one, values)
        work.launch(SYMV, -(-p // THREADS), [_dev_ptr(self.product.d_pointer), _dev_ptr(work.one), _dev_ptr(work.two), _c_int(p)])
        out = np.empty(p)
        work.download(work.two, out)
        return out

    # -- back to the host

    def bring_back(self, ls):
        """The whole matrix into the host's packed triangle, where it is the one that the host would have made (the diagonal that
        scitbx has damped is on the card since `solve` set it), and the matrix of the cycle is on the host from now on."""
        LOG.debug("the matrix of the cycle comes back to the host")
        n = self.p
        packed = np.empty(n * (n + 1) // 2)
        self.read(packed)
        host = ls.normal_matrix_packed_u()
        host.fill(0.0)
        host += flex.double(packed)
        ls.card_matrix = None
        if self.product.no_matrix:
            self.work.close()       # (the memory is for what the card is asked for next)

    @_on_card
    def read(self, packed):
        self.device.synchronize()
        self.product._packed(packed, self.stage)


def _same_pattern(a, b):
    return (a is not None and len(a) == len(b)
            and all(np.array_equal(i, k) and np.array_equal(j, m) for (i, j), (k, m) in zip(a, b)))


def keeper(ls, product):
    """The function that `gpu_rows.Rows.sums` calls instead of bringing D back, or None where the matrix is the host's from the start:
    the matrix of the final su, linear constraints."""
    if ls.for_final_su or getattr(ls, "linear_transform", None) is not None:
        return None
    return lambda stage: _keep(product, stage)


def _keep(product, stage):
    """The CardMatrix of the sum that the card has made, or None: the card does not solve a matrix of this order, has no kernels or no
    memory for it, or the sum is not finite (the route of the host brings it back and sees that).  The memory is taken only where
    `gpu.HEADROOM` stays free besides: what the rows and the final su ask later is not to fail for it."""
    d, p = product.device, product.p
    d.synchronize()
    if (product.no_matrix or product.no_solver or d.hung or d.closed or os.getpid() != d.pid
            or not gpu_solve.wanted_for(d, p) or getattr(d, "matrix_kernels", None) is None):
        return None
    try:
        if product.matrix_work is None:
            need = work_bytes(p) + (gpu_solve.scratch_needed(p) if product.solver is None else 0) + gpu.HEADROOM
            free = d.memory()[0]
            if free < need:
                LOG.debug("the matrix does not stay on the card: %d MiB of memory are free, %d MiB are wanted", free // 2 ** 20,
                          need // 2 ** 20)
                product.no_matrix = True
                return None
        work = work_of(product)
        gpu_solve.solver_of(product)
    except GpuError as e:
        if e.code != gpu.CUDA_ERROR_OUT_OF_MEMORY:
            raise
        LOG.debug("the matrix does not stay on the card: no memory for it (%s)", e)
        product.no_matrix = True
        if product.matrix_work is not None:
            product.matrix_work.close()
        return None
    d.bind()
    drv = d.drv
    drv.check(drv.cuMemsetD32Async(work.flag, 0, 1, d.compute_stream), "cuMemsetD32Async")
    work.launch(FINITE, p, [_dev_ptr(product.d_pointer), _c_int(p), _dev_ptr(work.flag)])
    flag = np.zeros(1, dtype=np.int32)
    work.download(work.flag, flag)
    if flag[0]:
        return None
    for slot in product.slots:          # (as `Product.finish` leaves them: the sum is made)
        slot.busy = False
    with product.lock:
        product.idle = list(product.slots)
    gpu.USED["sums"] += 1
    LOG.debug("the matrix of the cycle stays on the card")
    return CardMatrix(work, stage)


def solve(ls, matrix, n):
    """(CardFactor, shift) from the matrix on the card, damped as scitbx damped the diagonal of the host's triangle (as
    `gpu_solve.on_card` from the host's), or None: the matrix is then brought back and the CPU solves it."""
    with card_work():
        diagonal = np.array(ls.normal_matrix_packed_u().matrix_packed_u_diagonal().as_numpy_array(), dtype=float)
        matrix.set_diagonal(diagonal)           # (first: it looks that the matrix is there; it is now what the host would have)
        if n != matrix.p or not (np.all(np.isfinite(diagonal)) and np.all(diagonal > 0.0)):
            return None
        product = matrix.product
        scale = 1.0 / np.sqrt(diagonal)
        solver = gpu_solve.solver_of(product)
        matrix.make_float(scale)
        solver.matrix = matrix.work.float_matrix
        try:
            if not solver.invert(n):
                LOG.debug("the matrix of the cycle is not positive definite in single precision: the CPU solves it")
                return None
            factor = gpu_solve.CardFactor(solver, matrix, n, scale, diagonal)
            shift = factor.solve(ls.opposite_of_gradient())
            factor.fetch_inverse()
        except ArithmeticError as error:
            LOG.debug("the cycle is solved by the CPU: %s", error)
            return None
        return factor, shift
