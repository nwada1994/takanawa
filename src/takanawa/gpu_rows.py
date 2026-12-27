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
(fixed-point coordinates of 32 bits, `fixed_point`), the sums over the atoms of a type in double.  Plain data, extinction, SWAT, ABIN,
twins and HKLF 5 are made here.  What the card does not take (the Debye-Waller correction, a measurement of more than 32 lines, more
than 16 domains, more than 16 operations of the group besides the inversion and the centring, a rotation that is not made of
integers) goes the way it went (`unsupported`: the rows on the CPU, the product on the card).  Everything is in the order of the blocks
and the order of every sum is fixed in the kernels (the sums are the same on every card, in every run and with every `-t`).  A block
whose values leave float's range makes the card raise a flag, on which the sum of the cycle is made again the way it was made before.

What goes to the card goes in the stream of the rows (`cuMemcpyHtoDAsync`), from memory that stays as it is until the stream has been
waited for: a copy from memory that is not page-locked (`cuMemcpyHtoD`) returns when the bytes are in the driver's staging memory ("the
DMA to final destination may not have completed": Driver API, "API synchronization behavior"), and it is not ordered with a stream that
was made with CU_STREAM_NON_BLOCKING.  D comes back to the host in bands of rows through page-locked memory and is packed as it comes
(the packed upper triangle, as the CPU's route makes it: `Product.finish`): the host holds no p x p matrix, and the page-locked memory is
`STAGE` bytes twice, whatever p is.

`native_rows.build` calls `begin` (once per cycle, after `gpu.choose`); `Rows.sample` gives the rows of some reflections for
`check_rows` (the rows that the card made are the ones compared with double ones), `Rows.sums` the sums of the cycle.  Only the thread
that calls `build` uses the card here (the rows need no threads of the CPU), so `-t` does not matter to the sums.
"""

from __future__ import annotations

import ctypes
import logging
import os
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
STAGE = 2 ** 24                 # bytes of each of the two halves of the page-locked memory that the bands of D go through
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
    and the rows are then not made on this card (the card does the product of the rows that the CPU makes).  Whatever fails here
    (the driver's answer, the file that cannot be read, a log that is not text) leaves the card to the product alone."""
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
            raise GpuError("%s %s" % (drv.message(code), gpu._one_line(error_log.value.decode(errors="replace"))), code)
        functions = []
        for name in (b"tk_rows_f", b"tk_rows_heavy", b"tk_rows_gather", b"tk_rows_sums"):
            function = _c_void()
            drv.check(drv.cuModuleGetFunction(ctypes.byref(function), module, name), "cuModuleGetFunction")
            functions.append(function)
    except gpu.Cancelled:
        if module:
            device.give_back(drv.cuModuleUnload, module)
        raise
    except Exception as e:      # noqa: BLE001 - GpuError, or what is not the driver's answer (an OSError of the file, ...)
        LOG.debug("the kernel of the rows (%s) is not loaded: %s", PTX.name, gpu._one_line(e))
        if module:
            device.give_back(drv.cuModuleUnload, module)
        return
    device.rows_kernels = (module, *functions)


def detach(device):
    """Give the module back (gpu.Device.close)."""
    kernels = getattr(device, "rows_kernels", None)
    if kernels:
        device.give_back(device.drv.cuModuleUnload, kernels[0])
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
    """Arrays copied into one buffer of the card (one copy for them all, in a stream); `at[name]` is the address of each.  The
    bytes that are copied stay in `host` until `done` (the copy is `cuMemcpyHtoDAsync` from memory that is not page-locked: the
    driver stages it in a worker thread, and the source must not change before the stream has been waited for)."""

    def __init__(self, device):
        self.device, self.pointer, self.capacity, self.at, self.host = device, 0, 0, {}, None

    def put(self, arrays, stream):
        offsets, total = {}, 0
        for name, array in arrays.items():
            total = -(-total // ALIGN) * ALIGN
            offsets[name] = total
            total += array.nbytes
        total = max(-(-total // ALIGN) * ALIGN, ALIGN)
        d = self.device
        if self.host is not None:           # (a copy that nobody has waited for: its source and its place are not touched before)
            d.synchronize(stream)
            self.host = None
        if total > self.capacity:
            d.free(self.pointer)
            self.pointer = self.capacity = 0
            self.pointer = d.alloc(total + total // 8)
            self.capacity = total + total // 8
        host = np.zeros(total, dtype=np.uint8)
        for name, array in arrays.items():
            host[offsets[name]:offsets[name] + array.nbytes] = np.ascontiguousarray(array).view(np.uint8).reshape(-1)
        d.bind()
        d.drv.check(d.drv.cuMemcpyHtoDAsync_v2(self.pointer, host.ctypes.data, total, stream), "cuMemcpyHtoDAsync")
        self.host = host
        self.at = {name: self.pointer + offset for name, offset in offsets.items()}

    def done(self):
        """The stream that the copy was queued in has been waited for: the source is not needed any more."""
        self.host = None

    def free(self):
        self.device.free(self.pointer)
        self.pointer = self.capacity = 0
        self.host = None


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
        self.stage_pointer = 0      # page-locked memory that the bands of D go through (two halves of STAGE bytes)
        self.pointers = []          # what is on the card besides the packed arrays
        self.timing = {"upload": 0.0, "queue": 0.0, "wait": 0.0, "download": 0.0}
        d.extras.add(self)
        try:
            s, n = structure, self.n
            ns = len(s.rot)
            self.stream = _c_void()
            d.drv.check(d.drv.cuStreamCreate(ctypes.byref(self.stream), gpu.CU_STREAM_NON_BLOCKING), "cuStreamCreate")
            self.multi = not lines.single
            self.n_lines = len(s.hkl)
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
            self.fixed.put(arrays, self.stream)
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
            self.ready = [d.event() for _ in range(2)]      # the rows of a set are made
            self.done = [d.event() for _ in range(2)]       # the product has read them
            self.work = self._alloc(ALIGN + 8 * self.p * (2 + 2 * self.segments))
            self.info = self._alloc(48 * n)
            self.out = self._alloc(32 * n)
            self.stage_pointer = d.alloc_host(2 * STAGE)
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
        """Give back what the rows hold, after the work that is queued (`Device.close`: an error of the card ends the wait, and each
        buffer is given back by a call of its own whose answer is ignored; a card that does not answer, and a child that was forked
        from the process that opened it, are not asked: `forget`)."""
        if self.closed:
            return
        d = self.device
        if os.getpid() != d.pid or d.hung:
            self.forget()
            return
        self.closed = True
        d.wait_for_the_queues(self.stream)      # (its own stream: `extras` is a weak set, which a `__del__` of the collector may have left)
        if d.hung:
            self.forget()
            return
        for event in self.ready + self.done:
            d.destroy_event(event)
        self.ready, self.done = [], []
        if self.stream:
            d.give_back(d.drv.cuStreamDestroy_v2, self.stream)
            self.stream = _c_void()
        self.fixed.free()
        self.cycle_data.free()
        for pointer in self.pointers:
            d.free(pointer)
        d.free_host(self.stage_pointer)
        self.stage_pointer = 0
        self.pointers = []

    def forget(self):
        """The card did not answer, or this is a child that was forked: nothing is returned to the card."""
        self.closed = True
        self.pointers, self.ready, self.done = [], [], []
        self.stream = _c_void()
        self.stage_pointer = 0
        self.fixed.pointer = self.cycle_data.pointer = 0
        self.fixed.host = self.cycle_data.host = None

    def __del__(self):
        try:
            if not self.closed and not self.device.closed:
                self.close()
        except Exception:       # noqa: BLE001
            pass

    # ---- one cycle

    def prepare(self, kernel, scale, a, b, correction, scales=None, refined=(), form=None):
        """Copy what changes from cycle to cycle to the card (in the stream of the rows): the atoms, the Jacobian (`form`: its
        `gather_form`), the correction's arrays, the numbers."""
        started = time.perf_counter()
        keep, s, d = kernel.keep, self.structure, self.device
        j_ptr, j_col, j_val = gather_form(kernel) if form is None else form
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
        self.cycle_data.put(arrays, self.stream)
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

    @gpu._driver_calls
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
        self.fixed.done()
        self.cycle_data.done()
        out = np.empty((count, self.p), dtype=np.float32)
        flag = ctypes.c_int()
        d.drv.check(d.drv.cuMemcpyDtoH_v2(out.ctypes.data, self.rows_sets[0], 4 * count * self.p), "cuMemcpyDtoH")
        d.drv.check(d.drv.cuMemcpyDtoH_v2(ctypes.addressof(flag), self.flag, 4), "cuMemcpyDtoH")
        self.timing["wait"] += time.perf_counter() - started
        return None if flag.value else out

    @gpu._driver_calls
    def sums(self, exact=False, keeper=None):
        """(normal, yo, yc, calculated, I, m, weights): the upper triangle of the sum of w g g^T (the packed triangle by rows, p (p
        + 1) / 2 float64, a new array), the sums yo, yc and the numbers of every reflection, or None when a value left float's
        range (the caller makes the sums the other way).  `exact`: the product of the matrix of the final su (short chains of
        float additions that keep their rounding errors: product.cu).  `keeper` (gpu_matrix.keeper) may leave the sum on the card:
        `normal` is then what it returns (where it returns None the sum comes back as without it)."""
        d, drv, product, p = self.device, self.device.drv, self.product, self.params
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
            self._timed("product", lambda: d.launch(d.product_exact if exact else d.product, grid, (d.threads, 1, 1),
                                                    [_dev_ptr(self.rows_sets[which]), _dev_ptr(product.d_pointer), _c_int(count),
                                                     _c_int(self.p)], d.compute_stream), d.compute_stream)
            drv.check(drv.cuEventRecord(self.done[which], d.compute_stream), "cuEventRecord")
        gpu.USED["blocks"] += -(-self.n // self.block)
        queued = time.perf_counter()
        self.timing["queue"] += queued - started
        gpu.run_idle()              # (the card has its blocks to make: what the CPU has to write of the last cycle is made meanwhile)
        d.synchronize(self.stream)
        self.fixed.done()
        self.cycle_data.done()
        flag = ctypes.c_int()
        drv.check(drv.cuMemcpyDtoH_v2(ctypes.addressof(flag), self.flag, 4), "cuMemcpyDtoH")
        if flag.value:
            product.abandon()               # (the product of the blocks is waited for: nothing is left under a kernel)
            return None
        normal = None if keeper is None else keeper((self.stage_pointer, 2 * STAGE))
        if normal is None:
            normal = np.empty(self.p * (self.p + 1) // 2)   # (the packed triangle that the CPU's sum is: D comes in bands of rows)
            product.finish(normal, (self.stage_pointer, 2 * STAGE))
        if self.profile is not None:
            self._profile_end()
        waited = time.perf_counter()
        self.timing["wait"] += waited - queued
        gpu.USED["rows sums"] += 1
        out2 = np.empty((4, self.n))
        yoyc = np.empty((2, self.p))
        drv.check(drv.cuMemcpyDtoH_v2(out2.ctypes.data, self.out, 32 * self.n), "cuMemcpyDtoH")
        drv.check(drv.cuMemcpyDtoH_v2(yoyc.ctypes.data, self.yo, 16 * self.p), "cuMemcpyDtoH")
        self.timing["download"] += time.perf_counter() - waited
        return normal, yoyc[0], yoyc[1], out2[0], out2[1], out2[2], out2[3]

    def abandon(self):
        """After an exception: wait for what is queued, so that nothing is freed under a kernel that is running (not for a card
        that did not answer: `hung`)."""
        if self.device.hung:
            return
        try:
            self.device.synchronize(self.stream)
        except Exception:       # noqa: BLE001 - GpuError, or what ctypes raises: the card is not asked more
            LOG.debug("the work of the rows is not waited for", exc_info=True)


def memory_needed(p, n, block, atoms, entries, heavy, lines, types):
    """The bytes that the rows take on the card (docs/findings/gpu.md, "Memory"): the derivatives of the atoms and two sets of the rows of
    a block, the sums of the segments, the numbers of each reflection, what is the same in every cycle (`Rows.__init__`) and what is
    copied in every cycle (`Rows.prepare`: `entries` nonzero entries of the Jacobian, `heavy` of its rows with more than LIGHT of
    them), each packed buffer with an eighth to grow in.  `lines` of the measurements, `types` of atoms."""
    rows, segments = min(block, n), -(-min(block, n) // SEGMENT)
    per_block = 4 * rows * (BLOCK * atoms + 2 * p + heavy) + ALIGN + 8 * p * (2 + 2 * segments)
    per_reflection = 48 + 32 + 8 * 2 * 8        # info, out, the fractions of a twin (at most MAX_FRACTIONS)
    fixed = lines * (33 + 8 * types) + n * 24 + 4 * ALIGN
    cycle = 100 * atoms + 8 * entries + 12 * p + 24 * n + 14 * ALIGN
    return per_block + n * per_reflection + (fixed + cycle) * 9 // 8 + HEADROOM


@gpu._driver_calls
def begin(product, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales=None, refined=()):
    """The Rows to make the rows of this cycle on the card, with the cycle's data copied, or None where they are made the other way
    (the reason is in the DEBUG log of takanawa.gpu: the input is not one that the kernels take, the kernels are not on this card, the
    card has no memory for the rows).  GpuError is raised when the card fails, and when what is not the driver's answer fails here."""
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
    form = gather_form(kernel)
    try:
        if kept is None:
            entries = np.diff(form[0])
            need = memory_needed(kernel.n_rows, len(fo), block, kernel.model.n_atoms, len(form[1]),
                                 int(np.count_nonzero(entries > LIGHT)), len(structure.hkl), len(structure.fp))
            free, _total = device.memory()
            if free < need:
                raise GpuError("%d MiB are free on the card, %d MiB more are needed" % (free // 2 ** 20, need // 2 ** 20),
                               CUDA_ERROR_OUT_OF_MEMORY)
            kept = Rows(product, structure, fo, sigma, add, kernel, block, lines)
            ls.native["gpu_rows"] = kept
        kept.prepare(kernel, scale, a, b, correction, scales, refined, form)
    except GpuError as e:
        if e.code != CUDA_ERROR_OUT_OF_MEMORY:
            raise
        # no memory for the rows (in the buffers that are made once, or in one that grows): the card does the product alone
        # (what was made of the buffers is given back)
        if kept is not None:
            kept.close()
        ls.native["gpu_rows"] = None
        ls.native["gpu_rows_refused"] = str(e)
        LOG.debug("the rows are not made on the card: %s", e)
        return None
    return kept
