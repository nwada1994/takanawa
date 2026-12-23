"""The rows of the normal equations made on the card (docs/findings/gpu.md, "The rows on the card"; `takanawa --gpu`).

`gpu.py` makes the product of the blocks of rows on the card and sums it there; the rows themselves (F, the derivatives of
|F|^2, the Jacobian, the weights; native/rows.cpp) came from the CPU, about 3 GB for a cycle of a structure of 6600 parameters.
Here the card makes them from the atoms (native/rows.cu, rows.ptx): per cycle only the atoms, the sparse Jacobian and a few
numbers go to the card (about 1 MB), and what comes back is D (the sum of the products), yo, yc (the right-hand side) and one
number per reflection (the calculated intensity, the weight, ...).

For each block of reflections (at most 2048) the kernels of rows.cu make F and the derivatives of |F|^2 with respect to the parameters
of the atoms (`BLOCK` floats for each atom: the derivatives of one reflection are a row of `grad`), the columns of the rows by the
Jacobian (`gather_form`: for each independent parameter the entries of the sparse Jacobian in the order of the full columns, which are
the places in `grad`), the correction of the extinction or of SWAT, the weights, and yo and yc; the product kernel of product.cu then
reads the rows where the gather left them and adds their product to D.  The rows of a block are made in a stream of their own
(`Rows.stream`) while the product of the block before it is made in the stream of the product (two sets of the rows, and an event
for each: `ready`, `done`), so the time of the rows is in the shadow of the product's.

The rows are made as the CPU makes them (`tk_rows_single`): in float, the integer turns of the phase taken off in integers
(fixed-point coordinates of 32 bits, `fixed_point`), the sums over the atoms of a type in double.  What the card does not take (a twin,
HKLF 5, the Debye-Waller correction, a group of more than 24 operations or with a rotation that is not made of integers) goes the way it
went (`unsupported`: the rows on the CPU, the product on the card).  Everything is in the order of the blocks and the order of every sum
is fixed in the kernels (the sums are the same on every card, in every run and with every `-t`).  A block whose values leave float's
range makes the card raise a flag, on which the sum of the cycle is made again the way it was made before.

`native_rows.build` calls `begin` (once per cycle, after `gpu.choose`); `Rows.sample` gives the rows of some reflections for
`check_rows` (the rows that the card made are the ones compared with double ones), `Rows.sums` the sums of the cycle.  Only the thread
that calls `build` uses the card here (the rows need no threads of the CPU), so `-t` does not matter to the sums.
"""

from __future__ import annotations

import ctypes
import logging
import time
from pathlib import Path

import numpy as np

from . import gpu
from .gpu import GpuError, _c_int, _c_void, _dev_ptr

LOG = logging.getLogger("takanawa.gpu")

PTX = Path(__file__).resolve().parent / "rows.ptx"      # scripts/build_ptx.sh rows
SEGMENT = 64                    # rows of a segment of the sums of yo and yc (TK_SEGMENT of rows.cu)
LIGHT = 4                       # entries of the Jacobian that one thread gathers (TK_LIGHT)
GATHER = 128                    # threads of a block of tk_rows_gather
WARPS = 8                       # reflections (warps) of a block of tk_rows_f
ALIGN = 256
HEADROOM = 64 * 2 ** 20
CUDA_ERROR_OUT_OF_MEMORY = 2
MAX_LINES = 32                  # lines of a measurement (TK_MAX_LINES)
MAX_SCALES = 16                 # scales: the domains of a twin (TK_MAX_SCALES)
MAX_FRACTIONS = 8               # refined fractions
MAX_OPS = 16                    # (TK_MAX_OPS: the operations of the group without the inversion and the centring; Fm-3m has 24)


class Params(ctypes.Structure):
    """RowsParams of rows.cu, field by field."""
    _fields_ = ([(name, _dev_ptr) for name in (
        "hkl", "d_star_sq", "f0", "fo", "sigma", "add", "k1", "k2", "k3", "line_start", "line_kind", "label_rel", "line_absent",
        "x", "y", "z", "u", "u_iso", "occ", "weight", "type_start", "fp", "fdp", "c_site", "c_uiso", "c_uaniso", "c_occ", "aniso",
        "rot", "trans")]
                + [("t_inv", ctypes.c_uint32 * 4)]
                + [(name, _dev_ptr) for name in (
                    "j_ptr", "j_col", "j_val", "j_heavy", "heavy_row", "grad", "heavy", "rows", "yo", "yc", "y_part", "info",
                    "calc", "mixed", "mult", "weights", "flag", "frac")]
                + [("scales", ctypes.c_double * 16)]
                + [(name, ctypes.c_double) for name in ("scale", "a", "b", "x_ext")]
                + [(name, _c_int) for name in (
                    "n_atoms", "n_atoms_pad", "n_ops", "n_types", "centric", "n_ltr", "any_iso", "mode", "n_grad", "n_rows",
                    "start", "count", "weigh", "column1", "column2", "n_segments", "n_heavy", "n_scales", "n_frac")]
                + [("frac_k", _c_int * 8), ("frac_col", _c_int * 8), ("pad_", _c_int * 2)])


def attach(device):
    """Load rows.ptx onto the card that was just opened (gpu.Device calls it): `device.rows_kernels` is None when that fails,
    and the rows are then not made on this card (the card does the product of the rows that the CPU makes)."""
    device.rows_kernels = None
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
            raise GpuError("%s %s" % (drv.message(code), error_log.value.decode().strip()), code)
        functions = []
        for name in (b"tk_rows_f", b"tk_rows_heavy", b"tk_rows_gather", b"tk_rows_sums"):
            function = _c_void()
            drv.check(drv.cuModuleGetFunction(ctypes.byref(function), module, name), "cuModuleGetFunction")
            functions.append(function)
    except GpuError as e:
        LOG.debug("the kernel of the rows (%s) is not loaded: %s", PTX.name, e)
        if module:
            drv.cuModuleUnload(module)
        return
    device.rows_kernels = (module, *functions)


def detach(device):
    """Give the module back (gpu.Device.close)."""
    kernels = getattr(device, "rows_kernels", None)
    if kernels:
        device.drv.cuModuleUnload(kernels[0])
    device.rows_kernels = None


def fixed_point(turns):
    """The fractional part of `turns` (float64) as a fixed-point number of 32 bits (2^-32 turns, rounded), modulo 1."""
    turns = np.asarray(turns, dtype=float)
    scaled = np.rint(np.ldexp(turns - np.floor(turns), 32))
    scaled[scaled >= 2.0 ** 32] = 0.0
    return scaled.astype(np.uint32)


BLOCK = 12          # floats of the derivatives of an atom in `grad`: x y z U | occupancy U11 U22 U33 | U12 U13 U23 (rows.cu)


def block_columns(kernel):
    """For each full parameter (a column of the Jacobian) its place in the derivatives of one reflection that the card makes
    (`BLOCK` floats for each atom, in the order of the atoms of the kernel), -1 for a parameter that no atom owns."""
    keep = kernel.keep
    place = np.full(kernel.n_grad, -1, dtype=np.int64)
    base = np.arange(kernel.model.n_atoms, dtype=np.int64) * BLOCK
    for d in range(3):
        ok = keep["c_site"] >= 0
        place[keep["c_site"][ok] + d] = base[ok] + d
    ok = keep["c_uiso"] >= 0
    place[keep["c_uiso"][ok]] = base[ok] + 3
    ok = keep["c_occ"] >= 0
    place[keep["c_occ"][ok]] = base[ok] + 4
    for d in range(6):
        ok = keep["c_uaniso"] >= 0
        place[keep["c_uaniso"][ok] + d] = base[ok] + 5 + d
    return place


def gather_form(kernel):
    """The Jacobian by independent parameter: (pointers, places in the derivatives of a reflection, values) with the entries of a
    row in the order of the full columns (the order in which the CPU adds them)."""
    keep = kernel.keep
    place = block_columns(kernel)
    columns = np.repeat(np.arange(kernel.n_grad, dtype=np.int64), np.diff(keep["jac_start"]))
    rows, values = keep["jac_row"], keep["jac_value"]
    order = np.lexsort((columns, rows))
    rows, columns, values = rows[order], columns[order], values[order]
    owned = place[columns] >= 0
    rows, columns, values = rows[owned], columns[owned], values[owned]
    pointers = np.zeros(kernel.n_rows + 1, dtype=np.int32)
    np.cumsum(np.bincount(rows, minlength=kernel.n_rows), out=pointers[1:])
    return pointers, place[columns].astype(np.int32), values.astype(np.float32)


class Packed:
    """Arrays copied into one buffer of the card (one copy for them all); `at[name]` is the address of each."""

    def __init__(self, device):
        self.device, self.pointer, self.capacity, self.at = device, 0, 0, {}

    def put(self, arrays):
        offsets, total = {}, 0
        for name, array in arrays.items():
            total = -(-total // ALIGN) * ALIGN
            offsets[name] = total
            total += array.nbytes
        total = max(-(-total // ALIGN) * ALIGN, ALIGN)
        d = self.device
        if total > self.capacity:
            d.free(self.pointer)
            self.pointer = 0
            self.pointer = d.alloc(total + total // 8)
            self.capacity = total + total // 8
        host = np.zeros(total, dtype=np.uint8)
        for name, array in arrays.items():
            host[offsets[name]:offsets[name] + array.nbytes] = np.ascontiguousarray(array).view(np.uint8).reshape(-1)
        d.bind()
        d.drv.check(d.drv.cuMemcpyHtoD_v2(self.pointer, host.ctypes.data, total), "cuMemcpyHtoD")
        self.at = {name: self.pointer + offset for name, offset in offsets.items()}

    def free(self):
        self.device.free(self.pointer)
        self.pointer = self.capacity = 0


def unsupported(ls, lines, kernel, structure, scales=None, refined=()):
    """Why the rows of this refinement are not made on the card (None when they are): the data that the kernels of rows.cu do not
    take."""
    if getattr(ls, "dw_correction", None) is not None:
        return "the Debye-Waller correction"
    if not lines.single:
        if np.diff(lines.offsets).max() > MAX_LINES:
            return "a measurement of more than %d lines" % MAX_LINES
        if scales is not None and len(scales) > MAX_SCALES:
            return "more than %d domains" % MAX_SCALES
        if len(refined) > MAX_FRACTIONS:
            return "more than %d refined fractions" % MAX_FRACTIONS
    if kernel.n_rows <= 0 or kernel.n_grad <= 0:
        return "no parameters"
    if len(structure.rot) > MAX_OPS:
        return "a group of more than %d operations" % MAX_OPS
    if not np.array_equal(structure.rot, np.rint(structure.rot)):
        return "a symmetry operation that is not made of integers"
    if len(structure.fp) > 64 or kernel.model.n_atoms == 0:
        return "the number of atoms or of scattering types"
    return None


class Rows:
    """The rows of one refinement on the card: what is the same in every cycle (the reflections, the symmetry), the buffers,
    and the kernels' parameters.  Kept in the refinement's dictionary (native_rows) from cycle to cycle."""

    def __init__(self, product, structure, fo, sigma, add, kernel, block, lines):
        d = self.device = product.device
        self.product = product
        self.p, self.n_grad, self.n, self.block = kernel.n_rows, kernel.n_grad, len(fo), block
        self.structure, self.closed, self.fo = structure, False, fo
        self.fixed, self.cycle_data = Packed(d), Packed(d)
        self.heavy_buffer, self.heavy_capacity = 0, 0
        self.frac_buffer, self.frac_capacity = 0, 0
        self.stream, self.ready, self.done = _c_void(), [], []
        self.host_pointer = 0       # page-locked memory for D (it comes back at 12 GB/s, and a new array of 50 MB takes page faults)
        self.pointers = []          # what is on the card besides the packed arrays
        self.timing = {"upload": 0.0, "queue": 0.0, "wait": 0.0, "download": 0.0}
        d.extras.add(self)
        try:
            s, n = structure, self.n
            ns = len(s.rot)
            self.multi = not lines.single
            self.n_lines = len(s.hkl)
            self.frac_buffer, self.frac_capacity = 0, 0
            arrays = {"hkl": np.ascontiguousarray(s.hkl, dtype=np.int32), "d_star_sq": np.ascontiguousarray(s.d_star_sq),
                      "f0": np.ascontiguousarray(s.f0), "fo": np.ascontiguousarray(fo), "sigma": np.ascontiguousarray(sigma),
                      "rot": np.rint(s.rot).astype(np.int32).reshape(-1), "trans": fixed_point(s.trans).reshape(-1),
                      "add": np.zeros(2, dtype=np.float32) if add is None else
                      np.ascontiguousarray(np.stack([add.real, add.imag], axis=1), dtype=np.float32),
                      "line_start": np.ascontiguousarray(lines.offsets, dtype=np.int32) if self.multi else np.zeros(1, np.int32),
                      "line_kind": np.ascontiguousarray(lines.kind, dtype=np.int32),
                      "label_rel": np.ascontiguousarray(lines.label - lines.offsets[:-1], dtype=np.int32),
                      "line_absent": np.zeros(1, np.uint8) if lines.absent is None else lines.absent.astype(np.uint8)}
            self.has_absent = lines.absent is not None
            self.fixed.put(arrays)
            self.has_add = add is not None
            self.t_inv = fixed_point(s.t_inv)
            self.ns = ns
            blocks_rows = min(block, n)
            self.segments = -(-blocks_rows // SEGMENT)
            self.stride = BLOCK * kernel.model.n_atoms
            self.grad = self._alloc(4 * blocks_rows * self.stride)
            # the rows of a block are made in a stream of their own and read by the product in the stream of the product: two sets of
            # them, so that the card makes the rows of a block while the product of the one before it is made
            self.rows_sets = [self._alloc(4 * blocks_rows * self.p) for _ in range(2)]
            self.rows = self.rows_sets[0]
            self.stream = _c_void()
            d.drv.check(d.drv.cuStreamCreate(ctypes.byref(self.stream), gpu.CU_STREAM_NON_BLOCKING), "cuStreamCreate")
            self.ready = [d.event() for _ in range(2)]      # the rows of a set are made
            self.done = [d.event() for _ in range(2)]       # the product has read them
            self.work = self._alloc(ALIGN + 8 * self.p * (2 + 2 * self.segments))
            self.info = self._alloc(48 * n)
            self.out = self._alloc(32 * n)
            self.host_pointer = d.alloc_host(8 * self.p * self.p)
            self.normal = np.ctypeslib.as_array((ctypes.c_double * (self.p * self.p)).from_address(self.host_pointer)) \
                .reshape(self.p, self.p)
        except BaseException:
            self.close()
            raise
        self.flag = self.work
        self.yo = self.work + ALIGN
        self.yc = self.yo + 8 * self.p
        self.y_part = self.yc + 8 * self.p
        self.params = Params()
        self.profile = None         # a dict {stage: seconds on the card} to fill (probe_gpu_rows.py), else None
        self._events = []

    def _alloc(self, nbytes):
        pointer = self.device.alloc(nbytes)
        self.pointers.append(pointer)
        return pointer

    def close(self):
        if self.closed:
            return
        self.closed = True
        d = self.device
        try:
            d.bind()
            for stream in (d.copy_stream, d.compute_stream, self.stream):
                if stream and not d.hung:
                    d.poll(lambda stream=stream: d.drv.cuStreamQuery(stream), "the work that is queued")
            for event in self.ready + self.done:
                d.destroy_event(event)
            self.ready, self.done = [], []
            if self.stream:
                d.drv.cuStreamDestroy_v2(self.stream)
                self.stream = _c_void()
            self.fixed.free()
            self.cycle_data.free()
            for pointer in self.pointers:
                d.free(pointer)
            d.free_host(self.host_pointer)
            self.host_pointer, self.normal = 0, None
        except Exception:       # noqa: BLE001
            LOG.debug("closing the rows failed", exc_info=True)
        self.pointers = []

    def forget(self):
        """The card did not answer: nothing is returned to it."""
        self.closed = True
        self.pointers, self.ready, self.done = [], [], []
        self.stream = _c_void()
        self.fixed.pointer = self.cycle_data.pointer = 0

    def __del__(self):
        try:
            if not self.closed and not self.device.closed:
                self.close()
        except Exception:       # noqa: BLE001
            pass

    # ---- one cycle

    def prepare(self, kernel, scale, a, b, correction, scales=None, refined=()):
        """Copy what changes from cycle to cycle to the card: the atoms, the Jacobian, the correction's arrays, the numbers."""
        started = time.perf_counter()
        keep, s, d = kernel.keep, self.structure, self.device
        j_ptr, j_col, j_val = gather_form(kernel)
        entries = np.diff(j_ptr)
        heavy_rows = np.flatnonzero(entries > LIGHT).astype(np.int32)
        j_heavy = np.full(self.p, -1, dtype=np.int32)
        j_heavy[heavy_rows] = np.arange(len(heavy_rows), dtype=np.int32)
        arrays = {"x": fixed_point(keep["x"]), "y": fixed_point(keep["y"]), "z": fixed_point(keep["z"]),
                  "u": keep["u"].astype(np.float32), "u_iso": keep["u_iso"].astype(np.float32),
                  "occ": keep["occ"].astype(np.float32), "weight": keep["weight"].astype(np.float32),
                  "type_start": keep["type_start"].astype(np.int32), "fp": keep["fp"], "fdp": keep["fdp"],
                  "c_site": keep["c_site"], "c_uiso": keep["c_uiso"], "c_uaniso": keep["c_uaniso"], "c_occ": keep["c_occ"],
                  "aniso": np.any(keep["u"] != 0, axis=0).astype(np.int32),
                  "j_ptr": j_ptr, "j_col": j_col, "j_val": j_val, "j_heavy": j_heavy,
                  "heavy_row": heavy_rows if len(heavy_rows) else np.zeros(1, dtype=np.int32)}
        mode, column1, column2, x_ext = 0, -1, -1, 0.0
        zero = np.zeros(1)
        k1 = k2 = k3 = zero
        if correction.extinction is not None:
            mode, x_ext, k1 = 1, float(correction.x), np.ascontiguousarray(correction.q, dtype=float)
            column1 = int(correction.extinction.grad_index) if correction.extinction.grad else -1
        elif correction.swat is not None:
            mode = 2
            k1, k2, k3 = (np.ascontiguousarray(v, dtype=float) for v in (correction.a, correction.d_g, correction.d_u))
            column1, column2 = (int(i) for i in correction.swat.grad_indices)
        arrays.update(k1=k1, k2=k2, k3=k3)
        self.cycle_data.put(arrays)
        at, fixed = self.cycle_data.at, self.fixed.at
        p = self.params
        for name in ("hkl", "d_star_sq", "f0", "fo", "sigma", "rot", "trans", "line_kind", "label_rel"):
            setattr(p, name, fixed[name])
        p.add = fixed["add"] if self.has_add else 0
        p.line_start = fixed["line_start"] if self.multi else 0
        p.line_absent = fixed["line_absent"] if self.has_absent else 0
        scales = np.ones(1) if scales is None else np.asarray(scales, dtype=float)
        p.n_scales, p.n_frac = len(scales), len(refined)
        for q, value in enumerate(scales):
            p.scales[q] = float(value)
        for q, (k, column) in enumerate(refined):
            p.frac_k[q], p.frac_col[q] = int(k), int(column)
        need = 8 * self.n * max(p.n_frac, 1)
        if need > self.frac_capacity:
            if self.frac_buffer:
                d.free(self.frac_buffer)
                self.pointers.remove(self.frac_buffer)
            self.frac_buffer, self.frac_capacity = self._alloc(need), need
        p.frac = self.frac_buffer
        for name in ("x", "y", "z", "u", "u_iso", "occ", "weight", "type_start", "fp", "fdp", "c_site", "c_uiso", "c_uaniso",
                     "c_occ", "aniso", "j_ptr", "j_col", "j_val", "j_heavy", "heavy_row", "k1", "k2", "k3"):
            setattr(p, name, at[name])
        for i in range(3):
            p.t_inv[i] = int(self.t_inv[i])
        p.n_heavy = len(heavy_rows)
        need = 4 * min(self.block, self.n) * max(p.n_heavy, 1)
        if need > self.heavy_capacity:
            if self.heavy_buffer:
                d.free(self.heavy_buffer)
                self.pointers.remove(self.heavy_buffer)
            self.heavy_buffer, self.heavy_capacity = self._alloc(need), need
        p.grad, p.heavy, p.rows, p.yo, p.yc, p.y_part, p.info = (self.grad, self.heavy_buffer, self.rows, self.yo, self.yc,
                                                                 self.y_part, self.info)
        p.calc, p.mixed, p.mult, p.weights = (self.out + 8 * self.n * i for i in range(4))
        p.flag = self.flag
        p.scale, p.a, p.b, p.x_ext = scale, a, b, x_ext
        p.n_atoms, p.n_atoms_pad, p.n_ops, p.n_types = kernel.model.n_atoms, kernel.model.n_atoms, self.ns, len(s.fp)
        p.centric, p.n_ltr, p.any_iso, p.mode = s.centric, s.n_ltr, kernel.model.any_iso, mode
        p.n_grad, p.n_rows = self.stride, self.p
        p.column1, p.column2 = column1, column2
        d.bind()
        zero_words = lambda pointer, words: d.drv.check(d.drv.cuMemsetD32Async(pointer, 0, words, self.stream),  # noqa: E731
                                                        "cuMemsetD32Async")
        zero_words(self.flag, 1)
        self.timing["upload"] += time.perf_counter() - started

    def _timed(self, stage, launch, stream=None):
        """launch(), between two events of the stream when the time on the card is asked for (`profile`)."""
        if self.profile is None:
            launch()
            return
        d = self.device
        stream = self.stream if stream is None else stream
        first, last = d.event(timing=True), d.event(timing=True)
        d.drv.cuEventRecord(first, stream)
        launch()
        d.drv.cuEventRecord(last, stream)
        self._events.append((stage, first, last))

    def _profile_end(self):
        d = self.device
        for stage, first, last in self._events:
            milliseconds = ctypes.c_float()
            d.drv.cuEventElapsedTime(ctypes.byref(milliseconds), first, last)
            self.profile[stage] = self.profile.get(stage, 0.0) + milliseconds.value / 1000
            d.destroy_event(first)
            d.destroy_event(last)
        self._events = []

    def _launch_block(self, start, count, weigh, which=0):
        """The kernels that make the rows of the reflections start:start + count (in the stream of the rows, into the set `which`
        of the places of the rows)."""
        d, p = self.device, self.params
        p.start, p.count, p.weigh = start, count, int(weigh)
        p.n_segments = -(-count // SEGMENT)
        p.rows = self.rows_sets[which]
        _, f, heavy, gather, _sums = d.rows_kernels
        self._timed("F and the derivatives", lambda: d.launch(f, (-(-count // WARPS), 1, 1), (32 * WARPS, 1, 1), [p],
                                                              self.stream))
        if p.n_heavy:
            self._timed("heavy columns", lambda: d.launch(heavy, (-(-count * p.n_heavy // 8), 1, 1), (256, 1, 1), [p],
                                                          self.stream))
        self._timed("gather, weigh, yo yc", lambda: d.launch(gather, (-(-self.p // GATHER), p.n_segments, 1), (GATHER, 1, 1),
                                                             [p], self.stream))

    def sample(self, start, end):
        """The rows of the reflections start:end as the card made them, float32 (unweighted: dI/dp of the independent parameters,
        with the correction), or None where a value left float's range."""
        started = time.perf_counter()
        d, count = self.device, end - start
        if not 0 < count <= min(self.block, self.n):
            raise ValueError("the card makes the rows of a block at a time: %d reflections are not 1 to %d" % (
                count, min(self.block, self.n)))
        d.bind()
        d.drv.check(d.drv.cuMemsetD32Async(self.flag, 0, 1, self.stream), "cuMemsetD32Async")
        self._launch_block(start, count, False)
        d.synchronize(self.stream)
        out = np.empty((count, self.p), dtype=np.float32)
        flag = ctypes.c_int()
        d.drv.check(d.drv.cuMemcpyDtoH_v2(out.ctypes.data, self.rows_sets[0], 4 * count * self.p), "cuMemcpyDtoH")
        d.drv.check(d.drv.cuMemcpyDtoH_v2(ctypes.addressof(flag), self.flag, 4), "cuMemcpyDtoH")
        self.timing["wait"] += time.perf_counter() - started
        return None if flag.value else out

    def sums(self):
        """(normal, yo, yc, calculated, I, m, weights): the upper triangle of the sum of w g g^T (p x p float64, in memory that the
        next sum makes again), the sums yo, yc and the numbers of every reflection, or None when a value left float's range (the
        caller makes the sums the other way)."""
        d, drv, product, p = self.device, self.device.drv, self.product, self.params
        normal = self.normal            # (page-locked: the same array in every cycle; native_rows uses it before the next sum)
        started = time.perf_counter()
        d.bind()
        drv.check(drv.cuMemsetD32Async(self.flag, 0, 1, self.stream), "cuMemsetD32Async")
        drv.check(drv.cuMemsetD32Async(self.yo, 0, 4 * self.p, self.stream), "cuMemsetD32Async")
        product.start()
        grid = product.grid
        sums = d.rows_kernels[4]
        for b, start in enumerate(range(0, self.n, self.block)):
            count, which = min(self.block, self.n - start), b % 2
            if b >= 2:              # (the product of the block two before has read the places of the rows that are written now)
                drv.check(drv.cuStreamWaitEvent(self.stream, self.done[which], 0), "cuStreamWaitEvent")
            self._launch_block(start, count, True, which)
            self._timed("sums of the segments", lambda: d.launch(sums, (-(-self.p // GATHER), 1, 1), (GATHER, 1, 1), [p],
                                                                 self.stream))
            drv.check(drv.cuEventRecord(self.ready[which], self.stream), "cuEventRecord")
            drv.check(drv.cuStreamWaitEvent(d.compute_stream, self.ready[which], 0), "cuStreamWaitEvent")
            self._timed("product", lambda: d.launch(d.product, grid, (d.threads, 1, 1),
                                                    [_dev_ptr(self.rows_sets[which]), _dev_ptr(product.d_pointer), _c_int(count),
                                                     _c_int(self.p)], d.compute_stream), d.compute_stream)
            drv.check(drv.cuEventRecord(self.done[which], d.compute_stream), "cuEventRecord")
        gpu.USED["blocks"] += -(-self.n // self.block)
        queued = time.perf_counter()
        self.timing["queue"] += queued - started
        d.synchronize(self.stream)
        product.finish(normal)
        if self.profile is not None:
            self._profile_end()
        waited = time.perf_counter()
        self.timing["wait"] += waited - queued
        flag = ctypes.c_int()
        out2 = np.empty((4, self.n))
        yoyc = np.empty((2, self.p))
        drv.check(drv.cuMemcpyDtoH_v2(ctypes.addressof(flag), self.flag, 4), "cuMemcpyDtoH")
        if flag.value:
            return None
        gpu.USED["rows sums"] += 1
        drv.check(drv.cuMemcpyDtoH_v2(out2.ctypes.data, self.out, 32 * self.n), "cuMemcpyDtoH")
        drv.check(drv.cuMemcpyDtoH_v2(yoyc.ctypes.data, self.yo, 16 * self.p), "cuMemcpyDtoH")
        self.timing["download"] += time.perf_counter() - waited
        return normal, yoyc[0], yoyc[1], out2[0], out2[1], out2[2], out2[3]

    def abandon(self):
        """After an exception: wait for what is queued, so that nothing is freed under a kernel that is running."""
        try:
            self.device.synchronize(self.stream)
        except gpu.GpuError:
            pass


def begin(product, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales=None, refined=()):
    """The Rows to make the rows of this cycle on the card, with the cycle's data copied, or None where they are made the other way
    (the reason is in the DEBUG log of takanawa.gpu).  GpuError is raised when the card fails."""
    device = product.device
    structure = ls.native["structure"]
    reason = unsupported(ls, lines, kernel, structure, scales, refined)
    if reason is None and getattr(device, "rows_kernels", None) is None:
        reason = "the kernel of the rows is not on this card"
    if reason is None and ls.native.get("gpu_rows_refused"):
        reason = ls.native["gpu_rows_refused"]
    if reason is not None:
        LOG.debug("the rows are not made on the card: %s", reason)
        return None
    kept = ls.native.get("gpu_rows")
    if kept is not None and (kept.closed or kept.product is not product or kept.p != kernel.n_rows
                             or kept.n_grad != kernel.n_grad or kept.structure is not structure or kept.block != block
                             or kept.has_add != (add is not None) or kept.multi != (not lines.single)):
        kept.close()
        kept = ls.native["gpu_rows"] = None
    if kept is None:
        need = 4 * min(block, len(fo)) * (BLOCK * kernel.model.n_atoms + kernel.n_rows) + 100 * len(fo) + HEADROOM
        free, _total = device.memory()
        if free < need:
            ls.native["gpu_rows_refused"] = "%d MiB are free on the card, %d MiB more are needed" % (
                free // 2 ** 20, need // 2 ** 20)
            LOG.debug("the rows are not made on the card: %s", ls.native["gpu_rows_refused"])
            return None
        try:
            kept = ls.native["gpu_rows"] = Rows(product, structure, fo, sigma, add, kernel, block, lines)
        except GpuError as e:
            if e.code != CUDA_ERROR_OUT_OF_MEMORY:
                raise
            ls.native["gpu_rows_refused"] = str(e)           # (what was made of the buffers is given back: Rows.close)
            LOG.debug("the rows are not made on the card: %s", e)
            return None
    kept.prepare(kernel, scale, a, b, correction, scales, refined)
    return kept
