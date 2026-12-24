"""The normal equations from takanawa's own C++ kernel (native/rows.cpp), in threads (docs/findings/native-kernel.md).

`build` makes Fc^2, the weights and the sums of the normal equations in one pass over the reflections, where smtbx's
route makes Fc twice (its objective pass, then the rows of normal_eqns).  A measurement is the sum of the intensities of
its lines (`Lines`: one for ordinary data, more for a twin or HKLF 5), and the extinction or SWAT changes the sum
(`Correction`).  The library is optional: without it, and for what `usable` refuses, the caller keeps the other route.

The sums do not depend on the number of threads: the product of each block of reflections is added in the order of the
blocks, and what a block gives does not depend on the thread that makes it.
"""

from __future__ import annotations

import ctypes
import itertools
import os
import sys
import threading
from pathlib import Path

import numpy as np
from cctbx import xray
from cctbx.array_family import flex
from smtbx.refinement import least_squares

from . import blas, fork_blocks, fp32
from . import swat as swat_module

try:
    from numpy._core._multiarray_umath import __cpu_features__ as CPU_FEATURES
except ImportError:
    CPU_FEATURES = {}

VERSION = 5                 # of the interface (tk_version): a library of another version is not used
SUFFIXES = {"darwin": ".dylib", "win32": ".dll"}
SINGLE_PHASE64, SINGLE_SUM32, SINGLE_ROWS = 1, 2, 4     # flags of tk_rows_single
SPARE_BYTES = 2 ** 28       # the parts of the normal matrix that may wait for their turn
P = ctypes.c_void_p
I = ctypes.c_int64


class _Model(ctypes.Structure):
    _fields_ = ([(n, I) for n in ("n_atoms", "n_ops", "n_types", "centric", "n_ltr")]
                + [(n, P) for n in ("x", "y", "z", "u", "u_iso", "occ", "weight", "type_start", "fp", "fdp", "rot",
                                    "trans", "t_inv", "c_site", "c_uiso", "c_uaniso", "c_occ")]
                + [("n_grad", I), ("n_rows", I)]
                + [(n, P) for n in ("jac_start", "jac_row", "jac_value")] + [("any_iso", I)])


def _load():
    """The library beside this file (scripts/build_native.sh), its AVX2 form where the processor has it, or None.  With
    TAKANAWA_REQUIRE_NATIVE (the checks of GitHub Actions) its absence is an error."""
    if os.environ.get("TAKANAWA_NATIVE") == "0":
        return None
    suffix = SUFFIXES.get(sys.platform, ".so")
    folder = Path(__file__).resolve().parent
    names = ["_rows" + suffix]
    if CPU_FEATURES.get("AVX2"):
        names.insert(0, "_rows_avx2" + suffix)
    for name in names:
        try:
            lib = ctypes.CDLL(str(folder / name))
            if lib.tk_version() == VERSION:
                break
        except (OSError, AttributeError):
            continue
    else:
        if os.environ.get("TAKANAWA_REQUIRE_NATIVE"):
            raise ImportError("the C++ kernel is not beside native_rows.py (scripts/build_native.sh)")
        return None
    lib.tk_rows.argtypes = [P, I, P, P, P, P, P, P, P, P, P]
    lib.tk_rows_single.argtypes = [P, I, P, P, P, P, P, P, P, P, P, I]
    lib.tk_rows_single.restype = ctypes.c_int
    lib.tk_weigh_tf32.argtypes = [I, I, P, P, P, P, P, P, P, P, I]
    lib.tk_weigh_tf32.restype = None
    lib.tk_lowprec_exponents.argtypes = [I, I, P, P, P]
    lib.tk_lowprec_split.argtypes = [I, I, P, P, I, P, P, P, P]
    lib.tk_widen_upper_scaled.argtypes = [I, P, P, P]
    lib.tk_lowprec_exponents.restype = lib.tk_lowprec_split.restype = lib.tk_widen_upper_scaled.restype = None
    lib.tk_weigh_float.argtypes = [I, I, P, P, P, P, P, P]
    lib.tk_weigh_float.restype = None
    lib.tk_weigh.argtypes = [I, I, P, P, P, P, P, P]
    lib.tk_reduce.argtypes = [I, P, P, P, ctypes.c_double, ctypes.c_double, ctypes.c_double, P]
    lib.tk_pack.argtypes = lib.tk_unpack.argtypes = lib.tk_add_upper.argtypes = [I, P, P]
    lib.tk_weigh32.argtypes = [I, I, P, P, P, P, P, P, P]
    lib.tk_widen_upper.argtypes = [I, P, P]
    lib.tk_scale_unpack32.argtypes = lib.tk_pack_unscale32.argtypes = lib.tk_pack_unscale64.argtypes = [I, P, P, P]
    lib.tk_scale_unpack64.argtypes = [I, P, P, P, I]
    for function in (lib.tk_weigh, lib.tk_reduce, lib.tk_pack, lib.tk_unpack, lib.tk_add_upper, lib.tk_weigh32,
                     lib.tk_widen_upper, lib.tk_scale_unpack32, lib.tk_scale_unpack64, lib.tk_pack_unscale32,
                     lib.tk_pack_unscale64):
        function.restype = None
    lib.tk_rows.restype = ctypes.c_int
    lib.tk_source.restype = ctypes.c_char_p
    return lib


LIB = _load()


def entries(column):
    """(row, value) of a sparse vector.  Its own iteration ends with a C++ exception, which takes 0.1 ms."""
    return itertools.islice(column, column.non_zeroes)


def dense_matrix(sparse):
    """A scitbx sparse matrix as a numpy array (its as_dense_matrix() takes 0.1 ms per column)."""
    dense = np.zeros((sparse.n_rows, sparse.n_cols))
    for j, column in enumerate(sparse.cols()):
        for i, value in entries(column):
            dense[i, j] = value
    return dense


def _address(a):
    return None if a is None else a.ctypes.data


class Structure:
    """What does not change over the cycles for one set of reflections: the symmetry, the order of the atoms by
    type, the form factors of every reflection."""

    def __init__(self, xs, indices):
        self.indices = indices
        self.hkl = np.ascontiguousarray(indices.as_vec3_double().as_numpy_array().reshape(-1, 3)).astype(np.int32)
        self.d_star_sq = np.array(xs.unit_cell().d_star_sq(indices).as_numpy_array(), dtype=float)
        registry = xs.scattering_type_registry()
        types = np.array(registry.unique_indices(xs.scatterers()), dtype=np.int64)
        dispersion = np.stack([np.array(xs.scatterers().extract_fps().as_numpy_array()),
                               np.array(xs.scatterers().extract_fdps().as_numpy_array())])
        use = np.array([s.flags.use_fp_fdp() for s in xs.scatterers()])
        dispersion = dispersion * use
        keys = sorted({(int(t), a, b) for t, a, b in zip(types, *dispersion)})
        number = {key: i for i, key in enumerate(keys)}
        kind = np.array([number[(int(t), a, b)] for t, a, b in zip(types, *dispersion)])
        self.order = np.argsort(kind, kind="stable")
        self.type_start = np.searchsorted(kind[self.order], np.arange(len(keys) + 1)).astype(np.int64)
        self.fp = np.array([a for _, a, _ in keys])
        self.fdp = np.array([b for _, _, b in keys])
        gaussians = list(registry.unique_gaussians_as_list())
        columns = [np.array(gaussians[t].at_d_star_sq(flex.double(self.d_star_sq)).as_numpy_array()) for t, _, _ in keys]
        self.f0 = np.ascontiguousarray(np.stack(columns, axis=1))
        group = xs.space_group()
        ops = [group(0, 0, i) for i in range(group.n_smx())]        # (centring, inversion, operation)
        self.rot = np.array([op.r().as_double() for op in ops], dtype=float)
        self.trans = np.array([op.t().as_double() for op in ops], dtype=float)
        self.centric = int(group.is_centric())
        self.t_inv = np.array(group(0, 1, 0).t().as_double() if self.centric else (0, 0, 0), dtype=float)
        self.n_ltr = group.n_ltr()
        self.weight = np.array([s.weight_without_occupancy() for s in xs.scatterers()])[self.order]


class Kernel:
    """The kernel for one state of the structure and its Jacobian."""

    def __init__(self, structure, xs, jacobian_transpose):
        self.s = s = structure
        scatterers = xs.scatterers()
        order = s.order
        n = len(order)
        sites = scatterers.extract_sites().as_double().as_numpy_array().reshape(-1, 3)[order]
        aniso = np.array(scatterers.extract_use_u_aniso().as_numpy_array())[order]
        iso = np.array(scatterers.extract_use_u_iso().as_numpy_array())[order]
        u_star = scatterers.extract_u_star().as_double().as_numpy_array().reshape(-1, 6)[order]
        keep = self.keep = {
            "x": sites[:, 0].copy(), "y": sites[:, 1].copy(), "z": sites[:, 2].copy(),
            "u": np.ascontiguousarray(np.where(aniso[:, None], u_star, 0.0).T),
            "u_iso": np.where(iso, scatterers.extract_u_iso().as_numpy_array()[order], 0.0),
            "occ": scatterers.extract_occupancies().as_numpy_array()[order].copy(),
            "weight": s.weight, "type_start": s.type_start, "fp": s.fp, "fdp": s.fdp, "rot": s.rot,
            "trans": s.trans, "t_inv": s.t_inv}
        pm = xs.parameter_map()
        maps = [pm[int(i)] for i in order]
        for name, field in (("c_site", "site"), ("c_uiso", "u_iso"), ("c_uaniso", "u_aniso"), ("c_occ", "occupancy")):
            keep[name] = np.array([getattr(e, field) for e in maps], dtype=np.int32)
        self.n_rows = self.n_grad = 0
        if jacobian_transpose is not None:
            self.n_rows, self.n_grad = jacobian_transpose.n_rows, jacobian_transpose.n_cols
            starts, rows, values = [0], [], []
            for column in jacobian_transpose.cols():
                for row, value in entries(column):
                    rows.append(row)
                    values.append(value)
                starts.append(len(rows))
            keep["jac_start"] = np.array(starts, dtype=np.int64)
            keep["jac_row"] = np.array(rows, dtype=np.int32)
            keep["jac_value"] = np.array(values, dtype=float)
        m = self.model = _Model(n_atoms=n, n_ops=len(s.rot), n_types=len(s.fp), centric=s.centric, n_ltr=s.n_ltr,
                                n_grad=self.n_grad, n_rows=self.n_rows, any_iso=int(iso.any()))
        for name, array in keep.items():
            assert array.flags.c_contiguous, name
            setattr(m, name, array.ctypes.data)

    def add_column(self, design, column, values):
        """Add `values` times the Jacobian's column of the full parameter `column` to the rows."""
        start, end = self.keep["jac_start"][column], self.keep["jac_start"][column + 1]
        for row, value in zip(self.keep["jac_row"][start:end], self.keep["jac_value"][start:end]):
            design[:, row] += value * values

    def rows(self, start, end, design=None, add=None, target=None, factor=None, single=None):
        """(F, I) of the lines start:end, and their rows dI/dp in `design`: line i in row i - start, or, with `target`
        and `factor` (arrays over the lines start:end), factor[i] times it added to row target[i].  `single`: None, or the
        flags of the float kernel (SINGLE_*; fp32.py) for the rows of `design` (a float32 array: rows in float32)."""
        s, n = self.s, end - start
        f = np.empty(n, dtype=complex)
        i = np.empty(n)
        arguments = (ctypes.addressof(self.model), n, _address(s.hkl[start:end]), _address(s.f0[start:end]),
                     _address(s.d_star_sq[start:end]), _address(None if add is None else add[start:end]),
                     f.ctypes.data, i.ctypes.data, _address(design), _address(target), _address(factor))
        if single is not None and design is not None:
            flags = single | (SINGLE_ROWS if design.dtype == np.float32 else 0)
            code = LIB.tk_rows_single(*arguments, flags)
            if code == 2:       # a value left float's range (a very negative U): this block again in double
                fp32.log("float kernel not finite", lines=n)
                wide = np.zeros(design.shape)
                code = LIB.tk_rows(*arguments[:8], wide.ctypes.data, *arguments[9:])
                design[...] = wide
            if code:
                raise MemoryError("no memory for the rows of %d reflections" % n)
        elif LIB.tk_rows(*arguments):
            raise MemoryError("no memory for the rows of %d reflections" % n)
        return f, i


def run_blocks(work, n_blocks, workers, stop=None):
    """`work(block, state)` for every block, in `workers` threads that take the next block when they are free;
    `state` is a dictionary of the thread.  When a block raises, or Ctrl-C comes, no thread takes another block,
    `stop()` is called (it ends what the threads wait for), and the first exception is raised when the threads have
    ended the blocks they were in."""
    if workers <= 1 or n_blocks <= 1:
        state = {}
        for b in range(n_blocks):
            work(b, state)
        return
    lock, following, errors = threading.Lock(), iter(range(n_blocks)), []

    def failed(error):
        errors.append(error)        # before stop(): what the others raise then comes after it
        if stop is not None:
            stop()

    def loop():
        state = {}
        while not errors:
            with lock:
                b = next(following, None)
            if b is None:
                return
            try:
                work(b, state)
            except BaseException as e:      # noqa: BLE001
                failed(e)
    threads = [threading.Thread(target=loop, daemon=True) for _ in range(min(workers, n_blocks))]
    waiting = iter(threads)
    while True:                             # Ctrl-C can come anywhere in this, in this thread only
        try:
            if not errors:
                for t in waiting:
                    t.start()
            for t in threads:
                if t.ident is not None:
                    t.join()
            break
        except BaseException as e:          # noqa: BLE001
            failed(e)
    if errors:
        raise errors[0]


class InOrder:
    """Adds the parts of the blocks to a sum in the order of the blocks, whatever the order they are made in: a part
    that comes before its turn waits in a list, and its thread goes on, while there are free buffers."""

    def __init__(self, add, make, buffers):
        self._add, self._make, self._left = add, make, buffers
        self._free, self._parts, self._turn = [], {}, 0
        self._busy = self._stopped = False
        self._condition = threading.Condition()

    def stop(self):
        """A block failed, so its part will not come: let the threads that wait for a buffer end."""
        with self._condition:
            self._stopped = True
            self._condition.notify_all()

    def buffer(self, block):
        """A buffer for the part of `block`; waits for one (the block whose turn it is always gets one)."""
        with self._condition:
            while not self._free and self._left <= 0 and block != self._turn and not self._stopped:
                self._condition.wait()
            if self._stopped:
                raise RuntimeError("another block of reflections failed")
            if self._free:
                return self._free.pop()
            self._left -= 1
        return self._make()

    def put(self, block, part):
        with self._condition:
            self._parts[block] = part
            if self._busy:
                return
            self._busy = True
        while True:
            with self._condition:
                part = self._parts.pop(self._turn, None)
                if part is None:
                    self._busy = False
                    return
            self._add(part)
            with self._condition:
                self._turn += 1
                self._free.append(part)
                self._condition.notify_all()


def structure_factors(xs, indices, workers=None):
    """F at the miller indices for the structure, or None without the library."""
    if LIB is None:
        return None
    kernel = Kernel(Structure(xs, indices), xs, None)
    return intensities(kernel, len(indices), fork_blocks.SETTINGS.workers if workers is None else workers)[0]


def intensities(kernel, n_reflections, workers, add=None, block=1024):
    """(F, I) of all the reflections."""
    f, i = np.empty(n_reflections, dtype=complex), np.empty(n_reflections)

    def work(b, state):
        start, end = b * block, min((b + 1) * block, n_reflections)
        f[start:end], i[start:end] = kernel.rows(start, end, add=add)
    run_blocks(work, (n_reflections + block - 1) // block, workers)
    return f, i


def threads_that_fit(threads, p, block, single=False):
    """`threads`, or as many as have their rows and their part of the normal matrix in the memory that takanawa may take
    (fork_blocks.memory_limit: half of the physical memory).  `single`: each thread also has float32 rows and product."""
    limit = fork_blocks.memory_limit()
    if limit is not None:
        while threads > 1 and 8 * p * ((threads + 2) * p + threads * block) + (4 * p * threads * (p + block) if single else 0) > limit:
            threads -= 1
    return threads


def normal_sums(p, fo, make_rows, workers, block, single=False, rows_float=False, tf32=0, lowprec=None):
    """(normal, yo_grad, yc_grad): sum w g g^T, sum w fo g and sum w c g over the measurements, where
    `make_rows(start, end, design)` writes the rows g of start:end into `design` and returns (w, c).  `single`: the
    product of each block is made in single precision (the rows are rounded to float32 for `ssyrk`), the sums stay double
    (TAKANAWA_FP32 `P`); `rows_float`: `make_rows` makes them float32 (`J` with `P`); `tf32` 1 or 3: the rows are rounded to TF32
    (T1), or split in a TF32 part and the TF32 part of what is left, with the product HtH + HtL + LtH (T3), for the study
    of the tensor cores' rounding (the sums inside the product are float32 here; a tensor core adds in its own way).
    `lowprec` (F16, F16raw, F16x2, B16, B16x3): the rows are rounded to 16 bits, see `lowprec_product`."""
    n = len(fo)
    normal, yo, yc = np.zeros((p, p)), np.zeros(p), np.zeros(p)
    blocks = (n + block - 1) // block

    def add_part(part):
        LIB.tk_add_upper(p, part[0].ctypes.data, normal.ctypes.data)
        np.add(yo, part[1], out=yo)
        np.add(yc, part[2], out=yc)
    threads = threads_that_fit(max(1, min(workers, blocks)), p, block, single)
    spare = threads if 8 * p * p * threads < SPARE_BYTES else 1
    order = InOrder(add_part, lambda: (np.empty((p, p)), np.empty(p), np.empty(p)), threads + spare)

    def work(b, state):
        start, end = b * block, min((b + 1) * block, n)
        if "design" not in state:
            state["design"] = np.empty((block, p), dtype=np.float32 if rows_float else float)
        design = state["design"][:end - start]
        with fp32.timed("rows (J and the rest of make_rows)"):
            w, c = make_rows(start, end, design)
        part = order.buffer(b)
        part[1].fill(0.0)
        part[2].fill(0.0)
        with fp32.timed("weigh and product (P)"):
            if rows_float:
                LIB.tk_weigh_float(end - start, p, _address(w), _address(fo[start:end]), _address(c),
                                   design.ctypes.data, part[1].ctypes.data, part[2].ctypes.data)
                if "product32" not in state:
                    state["product32"] = np.empty((p, p), dtype=np.float32)
                syrk32(design, state["product32"])
                LIB.tk_widen_upper(p, state["product32"].ctypes.data, part[0].ctypes.data)
            elif lowprec:
                if "design32" not in state:
                    state["design32"] = np.empty((block, p), dtype=np.float32)
                    state["product32"] = np.empty((p, p), dtype=np.float32)
                rows = state["design32"][:end - start]
                LIB.tk_weigh32(end - start, p, _address(w), _address(fo[start:end]), _address(c), design.ctypes.data,
                               part[1].ctypes.data, part[2].ctypes.data, rows.ctypes.data)
                lowprec_product(lowprec, rows, state, part[0])
            elif tf32:
                if "design32" not in state:
                    state["design32"] = np.empty((block, p), dtype=np.float32)
                    state["product32"] = np.empty((p, p), dtype=np.float32)
                if tf32 == 3 and "low32" not in state:
                    state["low32"] = np.empty((block, p), dtype=np.float32)
                high = state["design32"][:end - start]
                low = state["low32"][:end - start] if tf32 == 3 else high
                LIB.tk_weigh_tf32(end - start, p, _address(w), _address(fo[start:end]), _address(c), design.ctypes.data,
                                  part[1].ctypes.data, part[2].ctypes.data, high.ctypes.data, low.ctypes.data,
                                  int(tf32 == 3))
                syrk32(high, state["product32"])
                if tf32 == 3:
                    syr2k32(high, low, state["product32"])
                LIB.tk_widen_upper(p, state["product32"].ctypes.data, part[0].ctypes.data)
            elif single:
                if "design32" not in state:
                    state["design32"] = np.empty((block, p), dtype=np.float32)
                    state["product32"] = np.empty((p, p), dtype=np.float32)
                rows = state["design32"][:end - start]
                LIB.tk_weigh32(end - start, p, _address(w), _address(fo[start:end]), _address(c), design.ctypes.data,
                               part[1].ctypes.data, part[2].ctypes.data, rows.ctypes.data)
                syrk32(rows, state["product32"])
                LIB.tk_widen_upper(p, state["product32"].ctypes.data, part[0].ctypes.data)
            else:
                LIB.tk_weigh(end - start, p, _address(w), _address(fo[start:end]), _address(c), design.ctypes.data,
                             part[1].ctypes.data, part[2].ctypes.data)
                syrk(design, part[0])
        order.put(b, part)
    run_blocks(work, blocks, threads, order.stop)
    return normal, yo, yc


def syrk(design, out):
    """The upper triangle of design^T design into `out`."""
    function = blas.dsyrk()
    if function is None:
        np.matmul(design.T, design, out=out)
        return
    n, p = design.shape
    function(101, 121, 112, p, n, 1.0, design.ctypes.data, p, 0.0, out.ctypes.data, p)      # row-major, upper, A^T A


def syrk32(design, out, beta=0.0):
    """The upper triangle of design^T design (plus `beta` out) into `out`, all float32."""
    function = blas.ssyrk()
    if function is None:
        if beta == 0.0:
            np.matmul(design.T, design, out=out)
        else:
            out += np.triu(design.T @ design)
        return
    n, p = design.shape
    function(101, 121, 112, p, n, 1.0, design.ctypes.data, p, beta, out.ctypes.data, p)


def syr2k32(a, b, out, alpha=1.0):
    """out += alpha (a^T b + b^T a) (the upper triangle), all float32."""
    function = blas.ssyr2k()
    n, p = a.shape
    if function is None:
        out += np.triu(alpha * (a.T @ b + b.T @ a))
        return
    function(101, 121, 112, p, n, alpha, a.ctypes.data, p, b.ctypes.data, p, 1.0, out.ctypes.data, p)


LOWPREC_KINDS = {"F16": 1, "F16raw": 1, "F16x2": 2, "B16": 3, "B16x3": 4}


def lowprec_product(mode, rows, state, out):
    """The upper triangle of rows^T rows into `out` (double), for the float32 `rows` rounded to 16 bits, as a tensor core
    takes them (the study of FP16 and BF16, docs/findings/fp32.md); the products of two 16-bit numbers are exact in float32,
    the sums over the rows are float32 (here by `ssyrk`), the sum over the blocks stays double.
      F16     each column is multiplied by a power of two (the largest |value| of the block into [1, 2)), rounded to FP16
              (subnormals and overflow as they are), and the product is multiplied by the powers back; F16raw: no powers.
      F16x2   H = FP16 of the scaled row, L = FP16 of the rest times 2^11: H^T H + 2^-11 (H^T L + L^T H) in one float32 sum.
      B16     the row rounded to BF16 (the range of float32: no powers).
      B16x3   H, M, L = BF16 of the row, of the rest, of the rest of that: the six products H^T H, H^T M + M^T H, H^T L + L^T H,
              M^T M (the others are below 2^-24) in one float32 sum, the largest first."""
    n, p = rows.shape
    kind = LOWPREC_KINDS[mode]
    if "high" not in state:
        state["high"] = np.empty(state["design32"].shape, dtype=np.float32)
        state["mid"] = state["high"] if kind in (1, 3) else np.empty_like(state["high"])
        state["low"] = np.empty_like(state["high"]) if kind == 4 else state["high"]
        state["maxima"], state["exponents"] = np.empty(p, dtype=np.float32), np.empty(p, dtype=np.int32)
    high, mid, low = state["high"][:n], state["mid"][:n], state["low"][:n]
    scaled = mode in ("F16", "F16x2")
    back = None
    if scaled:
        LIB.tk_lowprec_exponents(n, p, rows.ctypes.data, state["maxima"].ctypes.data, state["exponents"].ctypes.data)
        back = np.ldexp(1.0, state["exponents"])
    counts = np.zeros(4, dtype=np.int64)
    LIB.tk_lowprec_split(n, p, rows.ctypes.data, state["exponents"].ctypes.data if scaled else None, kind, high.ctypes.data,
                         mid.ctypes.data, low.ctypes.data, counts.ctypes.data)
    product = state["product32"]
    syrk32(high, product)
    if mode == "F16x2":
        syr2k32(high, mid, product, alpha=2.0 ** -11)
    elif mode == "B16x3":
        syr2k32(high, mid, product)
        syr2k32(high, low, product)
        syrk32(mid, product, beta=1.0)
    LIB.tk_widen_upper_scaled(p, product.ctypes.data, _address(back), out.ctypes.data)
    fp32.count(mode, counts)


class Lines:
    """The lines whose intensities a measurement is the sum of: the reflection itself; with TWIN also the index that each
    twin law makes of it; with HKLF 5 the lines of its group.  Line l belongs to the measurement `owner[l]` and has the
    scale number `kind[l]`: 0 for the first domain (1 - the sum of the fractions), k for the fraction k."""

    def __init__(self, ls):
        indices = ls.observations.fo_sq.indices()
        hkl = indices.as_vec3_double().as_double().as_numpy_array().reshape(-1, 3).astype(np.int64)
        n = self.n = len(hkl)
        self.single = False
        self.hklf5 = ls.hklf5
        components = ls.observations.merohedral_components
        if self.hklf5 is not None:
            counts = np.diff(self.hklf5.offsets) + 1
            self.offsets = np.concatenate([[0], np.cumsum(counts)]).astype(np.int64)
            first = self.offsets[:-1]
            other = np.ones(self.offsets[-1], dtype=bool)
            other[first] = False
            self.hkl = np.empty((self.offsets[-1], 3), dtype=np.int64)
            self.kind = np.empty(self.offsets[-1], dtype=np.int64)
            self.hkl[first], self.hkl[other] = hkl, self.hklf5.component_hkl
            self.kind[first], self.kind[other] = self.hklf5.scale_index - 1, self.hklf5.component_scale_index - 1
            self.label = first + self.hklf5.label_component + 1      # the line that names the measurement
            self.label_hkl = np.asarray(self.hklf5.labels, dtype=np.int64)
        elif len(components):
            laws = [np.eye(3, dtype=np.int64)]
            laws += [np.array(c.twin_law.num(), dtype=np.int64).reshape(3, 3) for c in components]
            self.hkl = np.stack([hkl @ law for law in laws], axis=1).reshape(-1, 3)
            self.kind = np.tile(np.arange(len(laws)), n)
            self.offsets = np.arange(n + 1, dtype=np.int64) * len(laws)
            self.label, self.label_hkl = self.offsets[:-1], hkl
        else:
            self.hkl, self.kind, self.offsets = hkl, np.zeros(n, dtype=np.int64), np.arange(n + 1, dtype=np.int64)
            self.label, self.label_hkl = self.offsets[:-1], hkl
            self.single = True
        self.owner = np.repeat(np.arange(n, dtype=np.int64), np.diff(self.offsets))

    def scales(self, ls):
        """(the scale of every scale number, [(scale number, column) of the refined fractions])."""
        if self.single:
            return np.ones(1), []
        fractions = (tuple(ls.observations.twin_fractions) if self.hklf5 is not None
                     else tuple(ls.observations.merohedral_components))
        values = [float(f.value) for f in fractions]
        return (np.array([1.0 - sum(values)] + values),
                [(k + 1, f.grad_index) for k, f in enumerate(fractions) if f.grad])

    def sums(self, start, end, intensities, n_scales):
        """The sums of the line intensities (of the lines of start:end) by measurement and scale number."""
        a, b = self.offsets[start], self.offsets[end]
        return np.bincount((self.owner[a:b] - start) * n_scales + self.kind[a:b], weights=intensities,
                           minlength=(end - start) * n_scales).reshape(end - start, n_scales)

    def fraction_columns(self, start, end, intensities, sums, refined):
        """[(column, d/dx_k of the mixed intensity)]: the sum of the lines of the fraction less that of the first domain,
        which is the naming line alone where that is of the first domain (normal_eqns.hklf5_rows)."""
        if not refined:
            return []
        label = self.label[start:end]
        first = np.where(self.kind[label] == 0, intensities[label - self.offsets[start]], sums[:, 0])
        return [(column, sums[:, k] - first) for k, column in refined]


class Correction:
    """What turns the (mixed) intensity I of a measurement into the calculated one, for one state of the parameters:
    nothing, the extinction m I (extinction.py), or SWAT's A^2 I (swat.py)."""

    def __init__(self, ls, lines):
        self.extinction = self.swat = None
        native = ls.native
        extinction = ls.reparametrisation.extinction
        unit_cell = ls.xray_structure.unit_cell()
        if isinstance(extinction, xray.shelx_extinction_correction):
            if "q" not in native:
                indices = flex.miller_index([tuple(h) for h in lines.label_hkl.tolist()])
                sine = unit_cell.sin_two_theta(indices, ls.wavelength).as_numpy_array()
                native["q"] = ls.wavelength ** 3 / (1000.0 * sine)
            self.extinction, self.q, self.x = extinction, native["q"], extinction.value
        elif ls.swat is not None:
            key = "s_sq", bool(ls.swat.clamp)
            if key not in native:
                native[key] = swat_module.s_squared(unit_cell, ls.observations.fo_sq.indices(), ls.swat.clamp)
            self.swat = ls.swat
            self.a, self.d_g, self.d_u = swat_module.multipliers(native[key], ls.swat.g, ls.swat.u)
            if not np.all(np.isfinite(self.a)):
                raise ValueError("SWAT: g = %g, U = %g give a multiplier that is not a number; "
                                 "not verified" % ls.swat.values)

    def apply(self, start, end, i):
        """(calculated intensity, m of the b term of the weights)."""
        if self.extinction is not None:
            with np.errstate(invalid="ignore"):
                m = (1.0 + self.q[start:end] * self.x * i) ** -0.5
            return m * i, m
        if self.swat is not None:
            return self.a[start:end] ** 2 * i, 1.0
        return i, 1.0

    def chain(self, start, end, i, m, design):
        """The chain rule of the correction on the rows dI/dp, and its own columns."""
        if self.extinction is not None:
            design *= ((m + m ** 3) / 2)[:, None]
            if self.extinction.grad:
                design[:, self.extinction.grad_index] -= 0.5 * self.q[start:end] * i * i * m ** 3
        elif self.swat is not None:
            a = self.a[start:end]
            design *= (a * a)[:, None]
            g, u = self.swat.grad_indices
            design[:, g] += 2 * a * self.d_g[start:end] * i
            design[:, u] += 2 * a * self.d_u[start:end] * i


def usable(ls):
    """Whether the kernel has the path of this least-squares object.  What is left out: a mask of F that is not
    takanawa's own, the Debye-Waller correction on the lines of a twin or the lines of HKLF 5 data and ABIN with HKLF 5
    data (refused by the rows of normal_eqns too), a weighting that is not SHELXL's, and extinction corrections of other programs."""
    if LIB is None or ls.native is None or type(ls.weighting_scheme) is not least_squares.mainstream_shelx_weighting:
        return False
    if ls.f_mask is not None and ls.f_mask.size() and ls.f_mask is not getattr(ls, "_dw_f_mask", None):
        return False
    extinction = ls.reparametrisation.extinction
    if extinction is not None and not isinstance(
            extinction, (xray.dummy_extinction_correction, xray.shelx_extinction_correction)):
        return False
    twin = len(ls.observations.merohedral_components) > 0
    if twin and any(c.twin_law.den() != 1 for c in ls.observations.merohedral_components):
        return False
    if bool(len(ls.observations.twin_fractions)) != (ls.hklf5 is not None) or (twin and ls.hklf5 is not None):
        return False
    if ls.hklf5 is not None and ls.abin_f is not None:
        return False
    # (ABIN on the lines of a twin: A + iB of each line's own index, `abin_lines`; the Debye-Waller correction is not)
    return not ((twin or ls.hklf5 is not None) and ls.dw_correction is not None)


def _kernel(ls, derivatives):
    native = ls.native
    if native.get("structure") is None:
        native["lines"] = lines = Lines(ls)
        indices = ls.observations.fo_sq.indices()
        native["structure"] = Structure(ls.xray_structure, indices if lines.single else
                                        flex.miller_index([tuple(h) for h in lines.hkl.tolist()]))
        native["fo"] = np.array(ls.observations.fo_sq.data().as_numpy_array(), dtype=float)
        native["sigma"] = np.array(ls.observations.fo_sq.sigmas().as_numpy_array(), dtype=float)
    jacobian = ls.reparametrisation.jacobian_transpose_matching_grad_fc() if derivatives else None
    return Kernel(native["structure"], ls.xray_structure, jacobian)


def abin_lines(ls, lines):
    """A + iB of ABIN at the index of every line of a twin (the index that the twin law makes of the measurement's: F(-h) of the
    second component of an inversion twin takes A + iB of -h, docs/findings/sponge-combinations.md, B), kept for the
    refinement; None for data without a twin or without ABIN, whose lines have the A + iB of the least squares' own mask."""
    if getattr(ls, "abin", None) is None or lines.single:
        return None
    native = ls.native
    if "abin_lines" not in native:
        native["abin_lines"] = np.asarray(ls.abin.at(lines.hkl), dtype=complex)
    return native["abin_lines"]


def _line_intensities(ls, kernel, add, workers):
    """I of every line, kept while the parameters of the atoms are the same."""
    state = [np.array(kernel.keep[name]) for name in ("x", "y", "z", "u", "u_iso", "occ")] + [add]
    kept = getattr(ls, "_native_intensities", None)
    if kept is None or not all(np.array_equal(a, b) for a, b in zip(kept[0], state)):
        kept = state, intensities(kernel, len(ls.native["lines"].hkl), workers, add)[1]
        ls._native_intensities = kept
    return kept[1]


def build(ls, objective_only):
    """What smtbx's build_up(objective_only=True) and takanawa's corrections of it leave on `ls` (Fc^2, the weights, the
    sums of the residuals, the state of the extinction and of SWAT), and without `objective_only` also the sums of the
    normal equations (ls.native_sums), from one pass over the reflections.  The weights are made with the scale factor of
    the last build, as smtbx makes them."""
    if not ls.finalised:
        ls.reparametrisation.linearise()
        ls.reparametrisation.store()
        scale = ls.initial_scale_factor
    else:
        scale = ls.scale_factor()
    kernel = _kernel(ls, not objective_only)
    final = getattr(ls, "_fp64_final", False)
    names = fp32.parts()
    # TAKANAWA_FP32: J the float kernel for the rows, Js the same by rounding what the double kernel made, Jd Fc^2 of the
    # weights and of the right-hand side from a pass of its own in double, P the product of the blocks in float
    single_rows = None
    if fp32.on("J", final):
        single_rows = (SINGLE_PHASE64 if "Jp" in names else 0) | (SINGLE_SUM32 if "Ja" in names else 0)
    rounded = fp32.on("Js", final)
    separate_fc = fp32.on("Jd", final) and (single_rows is not None or rounded)
    lowprec = next((name for name in fp32.LOWPREC if fp32.on(name, final)), None)
    product_single = fp32.on("P", final) and not (fp32.on("T1", final) or fp32.on("T3", final) or lowprec)
    lines, fo, sigma = ls.native["lines"], ls.native["fo"], ls.native["sigma"]
    workers = fork_blocks.SETTINGS.workers
    n = lines.n
    scales, refined = lines.scales(ls)
    correction = Correction(ls, lines)
    # the complex number added to F: the Debye-Waller correction or A + iB of ABIN (never both); for each line, so that the
    # lines of a twin have A + iB of their own index
    add = abin_lines(ls, lines)
    if add is None:
        add = None if ls.f_mask is None or not ls.f_mask.size() else np.array(ls.f_mask.data().as_numpy_array(), dtype=complex)
    a, b = ls.weighting_scheme.a, ls.weighting_scheme.b

    def mix(start, end, i):
        """(the mixed intensity, the sums by scale number) of start:end from the intensities of their lines."""
        if lines.single:
            return i, None
        sums = lines.sums(start, end, i, len(scales))
        return sums @ scales, sums

    def weigh(start, end, c, m):
        p = (np.maximum(fo[start:end], 0.0) + 2.0 * scale * c) / 3.0
        ap = a * p
        return 1.0 / (sigma[start:end] * sigma[start:end] + ap * ap + b * scale * m * p)
    if scale is None or objective_only:
        mixed = mix(0, n, _line_intensities(ls, kernel, add, workers))[0]
        calculated, m = correction.apply(0, n, mixed)
        if scale is None:
            w = 1.0 / sigma ** 2
            scale = np.sum(w * fo * calculated) / np.sum(w * calculated * calculated)
    ls.native_sums = None
    if objective_only:
        weights = weigh(0, n, calculated, m)
    else:
        mixed, calculated, weights, m = np.empty(n), np.empty(n), np.empty(n), np.ones(n)

        def make_rows(start, end, design):
            l0, l1 = int(lines.offsets[start]), int(lines.offsets[end])
            extra = None
            if ls.dw_correction is not None:
                extra = ls.dw_correction.differences(ls.native["structure"].indices[start:end], derivatives=True)[1]
            with fp32.timed("kernel rows (J)"):
                if lines.single:
                    f, i = kernel.rows(l0, l1, design, add, single=single_rows)
                else:
                    design.fill(0.0)
                    f, i = kernel.rows(l0, l1, design, add, lines.owner[l0:l1] - start, scales[lines.kind[l0:l1]],
                                       single=single_rows)
            if rounded:
                # the study's simulation of float rows: what the double kernel made, rounded to float32
                design[...] = design.astype(np.float32)
                re, im = f.real.astype(np.float32), f.imag.astype(np.float32)
                f, i = re.astype(float) + 1j * im.astype(float), (re * re + im * im).astype(float)
            if separate_fc:
                f, i = kernel.rows(l0, l1, None, add)
            if extra:
                # the derivatives that the correction adds to those of F, in the full parameters
                for column, values in extra.items():
                    kernel.add_column(design, column, 2 * np.real(np.conj(f) * values))
            mixed[start:end], sums = mix(start, end, i)
            for column, values in lines.fraction_columns(start, end, i, sums, refined):
                design[:, column] += values
            calculated[start:end], m[start:end] = correction.apply(start, end, mixed[start:end])
            correction.chain(start, end, mixed[start:end], m[start:end], design)
            weights[start:end] = weigh(start, end, calculated[start:end], m[start:end])
            return weights[start:end], calculated[start:end]
        with blas.threads(1):
            tf32 = 1 if fp32.on("T1", final) else (3 if fp32.on("T3", final) else 0)
            ls.native_sums = normal_sums(kernel.n_rows, fo, make_rows, workers, block_size(n), product_single,
                                         product_single and single_rows is not None, tf32, lowprec)
    if lines.hklf5 is not None and not np.all(np.isfinite(calculated)):
        ls.refuse_not_finite(calculated)
    ls.reset()
    residual = ls.add_residual
    for c, o, v in zip(calculated.tolist(), fo.tolist(), weights.tolist()):
        residual(c, o, v)
    ls.finalise(True)
    ls.fc_sq = ls.observations.fo_sq.array(data=flex.double(calculated), sigmas=None) \
        .set_observation_type_xray_intensity()
    ls.weights = flex.double(weights)
    ls.objective_data_only = ls.objective()
    ls.chi_sq_data_only = ls.chi_sq()
    if correction.extinction is not None:
        ls.extinction_multipliers = np.array(m)
    if correction.swat is not None:
        ls.swat_state = (correction.a, correction.d_g, correction.d_u, np.array(mixed))


def block_size(reflections):
    """The reflections of a block: enough blocks for the threads to share, few enough for dsyrk to run at its speed."""
    return min(2048, max(256, -(-reflections // 16)))


def reduced_equations(ls):
    """(packed matrix, right-hand side) of `ls.native_sums`, as normal_eqns.data_normal_equations gives them."""
    normal, yo, yc = ls.native_sums
    ls.native_sums = None
    p = len(yo)
    if fp32.settings()[1]:
        import hashlib
        fp32.log("sums", normal=hashlib.sha1(np.triu(normal).tobytes()).hexdigest()[:16],
                 right_hand_side=hashlib.sha1(yo.tobytes() + yc.tobytes()).hexdigest()[:16])
    w, c, o = ls.weights.as_numpy_array(), ls.fc_sq.data().as_numpy_array(), ls.native["fo"]
    yc2, yoyc = float(np.sum(w * c * c)), float(np.sum(w * o * c))
    k, norm = ls.scale_factor(), ls.sum_w_yo_sq()
    ls.scale_cross = (k * yc, yc2)
    grad_k = (yo - 2 * k * yc) / yc2
    rhs = k * (yo - k * yc) + grad_k * (yoyc - k * yc2)
    packed = np.empty(p * (p + 1) // 2)
    LIB.tk_reduce(p, normal.ctypes.data, yc.ctypes.data, grad_k.ctypes.data, k, yc2, norm, packed.ctypes.data)
    return flex.double(packed), flex.double(rhs / norm)
