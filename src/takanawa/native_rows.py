"""The normal equations from takanawa's own C++ kernel (native/rows.cpp), in threads (docs/findings/native-kernel.md).

`build` makes Fc^2, the weights and the sums of the normal equations in one pass over the reflections, where smtbx's
route makes Fc twice (its objective pass, then the rows of normal_eqns).  A measurement is the sum of the intensities of
its lines (`Lines`: one for ordinary data, more for a twin or HKLF 5), and the extinction or SWAT changes the sum
(`Correction`).  The library is optional: without it, and for what `usable` refuses, the caller keeps the other route.

The sums do not depend on the number of threads: the product of each block of reflections is added in the order of the
blocks, and what a block gives does not depend on the thread that makes it.
"""

from __future__ import annotations

import collections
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

from . import blas, fork_blocks, gpu, gpu_fc, gpu_rows, product_tiles, single
from . import twin as twin_module
from . import swat as swat_module
from . import extinction as extinction_module

try:
    from numpy._core._multiarray_umath import __cpu_features__ as CPU_FEATURES
except ImportError:
    CPU_FEATURES = {}

VERSION = 13                # of the interface (tk_version): a library of another version is not used
SUFFIXES = {"darwin": ".dylib", "win32": ".dll"}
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
    lib.tk_rows.argtypes = lib.tk_rows_single.argtypes = [P, I, P, P, P, P, P, P, P, P, P]
    lib.tk_weigh.argtypes = lib.tk_weigh_float.argtypes = [I, I, P, P, P, P, P, P]
    lib.tk_reduce_packed.argtypes = [I, P, P, P, ctypes.c_double, ctypes.c_double, ctypes.c_double]
    lib.tk_add_tile.argtypes = lib.tk_add_tile_float.argtypes = [I, I, I, I, I, I, P, P]
    lib.tk_pack_rows.argtypes = lib.tk_unpack_rows.argtypes = [I, I, I, P, P]
    lib.tk_band_to_float.argtypes = lib.tk_band_from_float.argtypes = lib.tk_symv_rows.argtypes = [I, I, I, P, P, P]
    for function in (lib.tk_weigh, lib.tk_weigh_float, lib.tk_reduce_packed, lib.tk_add_tile, lib.tk_add_tile_float,
                     lib.tk_pack_rows, lib.tk_unpack_rows, lib.tk_band_to_float, lib.tk_band_from_float, lib.tk_symv_rows):
        function.restype = None
    lib.tk_rows.restype = lib.tk_rows_single.restype = ctypes.c_int
    lib.tk_source.restype = ctypes.c_char_p
    lib.tk_restraint_pairs.argtypes = [I, I, I, P, P, P, P, P, P]       # restraints.py
    lib.tk_restraint_pairs.restype = I
    lib.tk_cg_order.argtypes = [I, I, P, P, P]                                  # cg.py
    lib.tk_cg_rows.argtypes = [I, I, P, P, I, P, P, P, P, P, P, P, P, P, P, P, P]
    lib.tk_cg_apply8.argtypes = [I, I, I, P, P, P, P]
    lib.tk_cg_order.restype = None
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

    def __init__(self, xs, indices, scalar_indices=None):
        self.indices = indices
        self.hkl = np.ascontiguousarray(indices.as_vec3_double().as_numpy_array().reshape(-1, 3)).astype(np.int32)
        # the form factors and the isotropic Debye-Waller factor of a line of a twin are those of the measured index, not of the
        # index that the twin law makes of it (shelxl's rule: docs/findings/twin.md, 0.4.0), so they are made from `scalar_indices`
        scalar = indices if scalar_indices is None else scalar_indices
        self.d_star_sq = np.array(xs.unit_cell().d_star_sq(scalar).as_numpy_array(), dtype=float)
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


class FloatRange(Exception):
    """The rows of a block do not fit float32 (a very negative U): the caller makes the block again in double."""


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

    def rows(self, start, end, design=None, add=None, target=None, factor=None):
        """(F, I) of the lines start:end, and their rows dI/dp in `design`: line i in row i - start, or, with `target`
        and `factor` (arrays over the lines start:end), factor[i] times it added to row target[i].  A float32 `design` gets
        the rows made in single precision (single.py; F and I are then float values too), or FloatRange is raised when a
        value leaves float's range."""
        s, n = self.s, end - start
        f = np.empty(n, dtype=complex)
        i = np.empty(n)
        arguments = (ctypes.addressof(self.model), n, _address(s.hkl[start:end]), _address(s.f0[start:end]),
                     _address(s.d_star_sq[start:end]), _address(None if add is None else add[start:end]),
                     f.ctypes.data, i.ctypes.data, _address(design), _address(target), _address(factor))
        code = (LIB.tk_rows_single if design is not None and design.dtype == np.float32 else LIB.tk_rows)(*arguments)
        if code == 2:
            raise FloatRange(n)
        if code:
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


def structure_state(xs):
    """What the direct sum of F reads of the structure `xs` besides the indices, as a hashable value: the cell and the space group, the
    scatterers (type, site, U, occupancy, the weight of the site (`Structure` hands the kernel `weight_without_occupancy`: the same site
    taken as special or not has another one), f', f'' and the flags that say which of them are used), and the form factors of the scattering
    types.  The same state gives the same F at an index, bit for bit (the kernel's sum for a reflection reads nothing else)."""
    registry = xs.scattering_type_registry()
    form_factors = tuple(None if g is None else tuple(g.array_of_a()) + tuple(g.array_of_b()) + (g.c(), g.use_c())
                         for g in registry.unique_gaussians_as_list())
    scatterers = tuple((s.scattering_type, s.site, s.u_iso, s.u_star, s.occupancy, s.weight_without_occupancy(), s.fp, s.fdp,
                        s.flags.use_u_iso(), s.flags.use_u_aniso(), s.flags.use_fp_fdp()) for s in xs.scatterers())
    return (tuple(xs.unit_cell().parameters()), xs.space_group().type().hall_symbol(), form_factors, scatterers)


def index_keys(hkl):
    """One integer for each row of the integer array `hkl` (n x 3), the same for the same index."""
    h = np.asarray(hkl, dtype=np.int64)
    return ((h[:, 0] + (1 << 20)) << 42) | ((h[:, 1] + (1 << 20)) << 21) | (h[:, 2] + (1 << 20))


class FactorStore:
    """F at miller indices of the last few states of the structure (`structure_state`), so that an index that is asked for again, by the
    Fourier map, the .fcf, the absolute structure or the last R, is calculated once (docs/findings/gpu.md, "The structure factors of the
    final structure"): the map, the .fcf and the Friedel opposites are made from the same structure, with the same indices or those of
    their opposites.  What is kept is the complex F of the indices that were asked for, 16 bytes each, for three states at most; a state
    that is not one of those kept replaces the oldest."""

    STATES = 3

    def __init__(self):
        self.states = {}                # state -> [keys (sorted), F at those keys]
        self.order = []                 # the states, the oldest first
        self.lock = threading.Lock()

    def find(self, state, keys):
        """(F for the `keys` that are kept, a boolean array of the keys that are)."""
        with self.lock:
            kept = self.states.get(state)
            if kept is None or not len(keys):
                return np.zeros(len(keys), dtype=complex), np.zeros(len(keys), dtype=bool)
            known, values = kept
            position = np.minimum(np.searchsorted(known, keys), len(known) - 1)
            found = known[position] == keys
            return np.where(found, values[position], 0.0), found

    def add(self, state, keys, values):
        """Keep F (`values`) at the `keys` (distinct) of the state."""
        if not len(keys):
            return
        with self.lock:
            kept = self.states.get(state)
            if kept is None:
                if len(self.order) >= self.STATES:
                    del self.states[self.order.pop(0)]
                self.order.append(state)
                known, held = np.zeros(0, dtype=np.int64), np.zeros(0, dtype=complex)
            else:
                known, held = kept
            keys, values = np.concatenate([known, keys]), np.concatenate([held, values])
            order = np.argsort(keys, kind="stable")
            keys, values = keys[order], values[order]
            first = np.concatenate([[True], keys[1:] != keys[:-1]]) if len(keys) else np.zeros(0, dtype=bool)
            self.states[state] = [keys[first], values[first]]

    def clear(self):
        with self.lock:
            self.states, self.order = {}, []


FACTORS = FactorStore()


def structure_factors(xs, indices, workers=None):
    """F at the miller indices for the structure, or None without the library.  What was calculated for the state of the structure before
    (by this function, or by the least squares for the indices of its measurements: `remember_factors`) is not calculated again."""
    if LIB is None:
        return None
    workers = fork_blocks.SETTINGS.workers if workers is None else workers
    hkl = np.rint(indices.as_vec3_double().as_double().as_numpy_array()).astype(np.int64).reshape(-1, 3)
    state = structure_state(xs)
    keys = index_keys(hkl)
    values, found = FACTORS.find(state, keys)
    if not found.all():
        missing, first = np.unique(keys[~found], return_index=True)
        wanted = hkl[~found][first]
        kernel = Kernel(Structure(xs, flex.miller_index(*(flex.int(np.ascontiguousarray(wanted[:, k], dtype=np.int32)) for k in range(3)))),
                        xs, None)
        calculated = intensities(kernel, len(wanted), workers)[0]
        FACTORS.add(state, missing, calculated)
        values, found = FACTORS.find(state, keys)
        assert found.all()
    return values


def stored_intensities(xs, indices):
    """I = |F|^2 at the indices (an integer array n x 3) for the structure `xs`, where F was calculated for all of them before (the kernel makes
    I as fr * fr + fi * fi, which is what is done here to the same F: the same bits), else None."""
    values, found = FACTORS.find(structure_state(xs), index_keys(indices))
    if not len(found) or not found.all():
        return None
    return np.add(np.multiply(values.real, values.real), np.multiply(values.imag, values.imag))


def remember_factors(xs, indices, factors):
    """The least squares has calculated F (`factors`, the complex numbers) at the miller indices `indices` (an integer array n x 3) for the
    structure `xs`, as `structure_factors` would have: the next call for the same indices, or some of them, takes them."""
    keys = index_keys(indices)
    keys, first = np.unique(keys, return_index=True)
    FACTORS.add(structure_state(xs), keys, np.asarray(factors, dtype=complex)[first])


def intensities(kernel, n_reflections, workers, add=None, block=1024):
    """(F, I) of all the reflections.  With `--gpu`, after the cycles of the card, a big enough list of them is the card's (gpu_fc.py: the
    same bits)."""
    made = gpu_fc.factors(kernel, n_reflections, add)
    if made is not None:
        return made
    f, i = np.empty(n_reflections, dtype=complex), np.empty(n_reflections)

    def work(b, state):
        start, end = b * block, min((b + 1) * block, n_reflections)
        f[start:end], i[start:end] = kernel.rows(start, end, add=add)
    run_blocks(work, (n_reflections + block - 1) // block, workers)
    return f, i


def threads_that_fit(threads, p, block, float32=False):
    """`threads`, or as many as have their rows and their part of the normal matrix in the memory that takanawa may take
    (fork_blocks.memory_limit: half of the physical memory).  `float32`: the rows and the parts are float32 (the sum is
    double either way)."""
    limit = fork_blocks.memory_limit()
    if limit is not None:
        row, part = (4, 4) if float32 else (8, 8)
        while threads > 1 and p * (8 * p + (threads + 1) * part * p + threads * row * block) > limit:
            threads -= 1
    return threads


def normal_sums(p, fo, make_rows, workers, block, float32=False, card=True, product=gpu.NOT_CHOSEN):
    """(normal, yo_grad, yc_grad): sum w g g^T, sum w fo g and sum w c g over the measurements, where
    `make_rows(start, end, design)` writes the rows g of start:end into `design` and returns (w, c).  `normal` is the packed upper
    triangle by rows (p (p + 1) / 2 numbers).  `float32`: the rows and the product of each block are float32 (single.py); the sums
    over the blocks are double either way.  With `--gpu` (gpu.py) the product of the float32 blocks and the sum over the blocks are
    made on the GPU (`normal_sums_gpu`) when the card can be used and the structure is not too small for it (`gpu.choose`, or
    `product`: the card that `build` chose, None for the CPU); without it nothing of the GPU is looked at (`card` False: not even
    then, `product` is not looked at).  On the CPU the product of a block is made in tiles that the threads share, and the blocks are
    added in their order (product_tiles.py)."""
    if float32 and card:
        made = gpu.choose(p, len(fo), block, workers) if product is gpu.NOT_CHOSEN else product
        if made is not None:
            sums = normal_sums_gpu(made, p, fo, make_rows, workers, block)
            if sums is not None:
                return sums
    block = product_tiles.shared_block(p, len(fo), block)
    blocks = (len(fo) + block - 1) // block
    threads, designs = product_tiles.plan(p, blocks, workers, block, float32, fork_blocks.memory_limit())
    return product_tiles.Sums(LIB, p, fo, make_rows, block, float32, threads, designs, FloatRange, single.LOG.debug,
                              run_blocks).run()


class GpuPart:
    """What a block of rows leaves for the sum, on the GPU's way: its slot (the rows in page-locked memory), the sums yo and
    yc of the block, and the product made in double by the host when the block's rows left float's range."""

    def __init__(self, slot, p):
        self.slot = slot
        self.n = 0
        self.yo, self.yc = np.empty(p), np.empty(p)
        self.double = None


def normal_sums_gpu(product, p, fo, make_rows, workers, block):
    """`normal_sums` for float32 rows with the product of each block, and the sum over the blocks, made by the GPU (`product`:
    gpu.py, native/product.cu), or None when the card fails (the caller goes on with the CPU).  The threads write the rows of
    their block into page-locked memory (the slots of `gpu.Product`); the blocks are submitted to the card in the order of the
    blocks (`InOrder`): the copy, then the kernel that adds the block's product to the sum D, in double, in that order.  A block
    that was made again in double is added to D as it is.  yo and yc are summed here in double, in the order of the blocks, as
    on the CPU.  The sum is returned as the CPU's is, the packed upper triangle by rows (`Product.finish` takes it from the card in
    bands: the host holds no p x p matrix).  A failure of the driver gives everything back, is told to the user once (`gpu.failed`) and ends in None."""
    n = len(fo)
    blocks = (n + block - 1) // block
    threads = threads_that_fit(max(1, min(workers, blocks)), p, block, True)
    try:
        product.start()
    except gpu.GpuError as e:
        gpu.failed(e)
        return None
    yo, yc = np.zeros(p), np.zeros(p)

    def add_part(part):
        if part.double is None:
            product.add(part.slot, part.n)
        else:
            product.add_double(part.double)
            part.double = None
        np.add(yo, part.yo, out=yo)
        np.add(yc, part.yc, out=yc)
    order = InOrder(add_part, lambda: GpuPart(product.take(), p), threads + 2)

    def work(b, state):
        start, end = b * block, min((b + 1) * block, n)
        product.device.bind()
        part = order.buffer(b)
        product.reuse(part.slot)
        part.n = end - start
        design = part.slot.host[:end - start]
        part.yo.fill(0.0)
        part.yc.fill(0.0)
        try:
            with np.errstate(over="ignore", invalid="ignore"):
                w, c = make_rows(start, end, design)
            LIB.tk_weigh_float(end - start, p, _address(w), _address(fo[start:end]), _address(c), design.ctypes.data,
                               part.yo.ctypes.data, part.yc.ctypes.data)
        except FloatRange:
            single.LOG.debug("the rows of %d reflections left float's range: this block again in double", end - start)
            rows = np.zeros((end - start, p))
            w, c = make_rows(start, end, rows)
            LIB.tk_weigh(end - start, p, _address(w), _address(fo[start:end]), _address(c), rows.ctypes.data,
                         part.yo.ctypes.data, part.yc.ctypes.data)
            part.double = np.empty((p, p))
            syrk(rows, part.double)
        order.put(b, part)
    try:
        run_blocks(work, blocks, threads, order.stop)
        normal = np.empty(p * (p + 1) // 2)         # (the packed triangle that the CPU's sum is: D comes in bands of rows)
        product.finish(normal)
    except gpu.GpuError as e:
        gpu.failed(e)
        return None
    except BaseException:
        product.abandon()
        raise
    gpu.made_on_card(product)
    return normal, yo, yc


def sample_ranges(n, size=8, count=12):
    """The reflections (ranges start:end) whose float rows are compared with double ones: all of them where there are few, else
    `count` ranges of `size` spread over the data (many short ones, so that they do not all lie in one zone of the lattice)."""
    if n <= count * size:
        return [(0, n)]
    starts = [int((i + 0.5) / count * (n - size)) for i in range(count)]
    return [(start, start + size) for start in starts]


def check_rows(make_rows, n, p, float_rows=None, workers=None):
    """single.LostColumn when a column of the rows in float is mostly noise (single.require_digits): the rows of a sample of the
    reflections are made in float and in double, and the sums of squares of the differences and of the double rows are asked
    of.  The sample is a few hundred reflections: its double rows take a thousandth or less of the build.  `float_rows(start, end)`
    makes the float rows (the card's: gpu_rows.Rows.sample; None where they leave float's range), else `make_rows` does.  The ranges
    of the sample are made in `workers` threads (the value of -t without the argument; the card's float rows one after the other, in
    this thread: they share its stream), and added in the order of the ranges: the numbers do not depend on the threads."""
    ranges = sample_ranges(n)
    if workers is None:
        workers = fork_blocks.SETTINGS.workers
    floats, doubles = [None] * len(ranges), [None] * len(ranges)
    if float_rows is not None:
        for b, (start, end) in enumerate(ranges):
            floats[b] = float_rows(start, end)

    def make(b, state):
        start, end = ranges[b]
        if float_rows is None:
            rows32 = np.empty((end - start, p), dtype=np.float32)
            try:
                with np.errstate(over="ignore", invalid="ignore"):
                    make_rows(start, end, rows32)
            except FloatRange:
                return              # the blocks beyond float's range are made again in double one by one (normal_sums)
            floats[b] = rows32
        if floats[b] is None or not np.isfinite(floats[b]).all():
            floats[b] = None
            return                  # and the sums that are not finite (build)
        rows64 = np.empty((end - start, p))
        make_rows(start, end, rows64)
        doubles[b] = rows64
    run_blocks(make, len(ranges), workers)
    error, signal = np.zeros(p), np.zeros(p)
    for rows32, rows64 in zip(floats, doubles):
        if rows64 is None:
            continue
        difference = rows32.astype(float) - rows64
        error += np.einsum("ij,ij->j", difference, difference)
        signal += np.einsum("ij,ij->j", rows64, rows64)
    single.require_digits(error, signal, "the rows of a sample of the reflections")


def syrk(design, out):
    """The upper triangle of design^T design into `out`."""
    function = blas.dsyrk()
    if function is None:
        np.matmul(design.T, design, out=out)
        return
    n, p = design.shape
    function(101, 121, 112, p, n, 1.0, design.ctypes.data, p, 0.0, out.ctypes.data, p)      # row-major, upper, A^T A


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
            # the matrices as the TWIN instruction has them (`ls.twin_laws`: those of the components after the first; the
            # laws of cctbx's components are their transposes); the index of a line is the nearest integer to the matrix's
            # product with the measured index (docs/findings/twin.md, 0.4.0)
            rows = getattr(ls, "twin_laws", None)
            if rows is None:
                rows = [np.array(c.twin_law.num(), dtype=np.int64).reshape(3, 3).T for c in components]
            rows = [np.eye(3, dtype=np.int64)] + [np.asarray(law) for law in rows]
            # (the matrices act on the index that shelxl lists the class under, the largest (l, k, h): the .fcf has the same, and
            # where a matrix does not keep the point group the intensity of the component depends on it)
            from .reflections import representatives
            fo_set = ls.observations.fo_sq
            base = representatives(hkl, fo_set.space_group(), not fo_set.anomalous_flag())
            made = [twin_module.component_indices(base, law) for law in rows]
            self.hkl = np.stack([rounded for rounded, _ in made], axis=1).reshape(-1, 3)
            exact = np.stack([real for _, real in made], axis=1).reshape(-1, 3)
            laws = rows
            self.kind = np.tile(np.arange(len(laws)), n)
            self.offsets = np.arange(n + 1, dtype=np.int64) * len(laws)
            # (the lines are those of the representative; ABIN takes A + iB of the measurement at that index, as F is made there)
            self.label, self.label_hkl = self.offsets[:-1], base
        else:
            self.hkl, self.kind, self.offsets = hkl, np.zeros(n, dtype=np.int64), np.arange(n + 1, dtype=np.int64)
            self.label, self.label_hkl = self.offsets[:-1], hkl
            self.single = True
        self.owner = np.repeat(np.arange(n, dtype=np.int64), np.diff(self.offsets))
        # (the lines of a twin: the index of the measurement for the form factors, and the lines that the centring extinguishes)
        self.scalar = hkl[self.owner] if (len(components) and self.hklf5 is None) else None
        self.absent = None
        if len(components) and self.hklf5 is None:
            # (an index that the symmetry extinguishes, tested on the index before it was rounded: F = 0, as shelxl has it)
            absent = twin_module.absent_real(ls.xray_structure.space_group(), exact)
            self.absent = absent if absent.any() else None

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
                # (HKLF 5 data: A of the label of the measurement, on the mixed intensity)
                indices = (ls.observations.fo_sq.indices() if ls.hklf5 is None
                           else flex.miller_index([tuple(h) for h in lines.label_hkl.tolist()]))
                native[key] = swat_module.s_squared(unit_cell, indices, ls.swat.clamp)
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

    def parts(self, start, end, i, m):
        """What `chain` does to the rows of start:end, as numbers: (the factor of each row or None, [(column, the values that are
        added to it)]), for the pass of the conjugate gradients (tk_cg_rows)."""
        if self.extinction is not None:
            added = []
            if self.extinction.grad:
                added.append((self.extinction.grad_index, -(0.5 * self.q[start:end] * i * i * m ** 3)))
            return (m + m ** 3) / 2, added
        if self.swat is not None:
            a = self.a[start:end]
            g, u = self.swat.grad_indices
            return a * a, [(g, 2 * a * self.d_g[start:end] * i), (u, 2 * a * self.d_u[start:end] * i)]
        return None, []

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
    takanawa's own, the Debye-Waller correction on the lines of a twin or the lines of HKLF 5 data (refused by the rows of
    normal_eqns too), a weighting that is not SHELXL's, and extinction corrections of other programs."""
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
    # (ABIN on the lines of a twin and of HKLF 5 data: A + iB of each line's own index, `abin_lines`; the Debye-Waller
    # correction is not)
    return not ((twin or ls.hklf5 is not None) and ls.dw_correction is not None)


def _kernel(ls, derivatives):
    native = ls.native
    if native.get("structure") is None:
        native["lines"] = lines = Lines(ls)
        indices = ls.observations.fo_sq.indices()
        native["structure"] = Structure(
            ls.xray_structure, indices if lines.single else flex.miller_index([tuple(h) for h in lines.hkl.tolist()]),
            None if lines.scalar is None else flex.miller_index([tuple(h) for h in lines.scalar.tolist()]))
        native["fo"] = np.array(ls.observations.fo_sq.data().as_numpy_array(), dtype=float)
        native["sigma"] = np.array(ls.observations.fo_sq.sigmas().as_numpy_array(), dtype=float)
    jacobian = ls.reparametrisation.jacobian_transpose_matching_grad_fc() if derivatives else None
    block = getattr(ls, "block", None)
    if jacobian is not None and block is not None:
        jacobian = block.mask(jacobian)         # (BLOC: blocked.py)
    return Kernel(native["structure"], ls.xray_structure, jacobian)


def twin_partial(partial, label_hkl, line_hkl, kind, general):
    """A + iB of ABIN of the lines of a twin: `label_hkl` the index of the measurement's first line (the representative the matrices act
    on), `line_hkl` the index of each line, `kind` the number of its component, `general` whether the twin is a general one (not the
    inversion twin).  The first component takes A + iB at the measurement's index.  The inversion twin's second component takes the
    conjugate of A + iB at h (the Friedel law of the part's density: docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 3.2).  A
    component of a general twin takes A + iB at the index of its own line, carried from the class's row of name.fab by the rule of
    the lines of HKLF 5 data (`PartialFactors.at(lines=True)`), the conjugate where the operation that carries it is a product with the
    inversion: the same for the components that are proper rotations of the first, for those that have the inversion in them (a
    negative n, a matrix whose determinant is -1) and for those that make an index of another class; 16 inputs in 8 forms, B different
    from 0 (docs/findings/twin.md, `ABIN and general twins`)."""
    at_h = np.asarray(partial.at(label_hkl), dtype=complex)
    kind = np.asarray(kind)
    if not general:
        return np.where(kind == 0, at_h, np.conj(at_h))
    return np.where(kind == 0, at_h, partial.at(np.asarray(line_hkl), lines=True))


def abin_lines(ls, lines):
    """A + iB of ABIN of every line of a twin or of HKLF 5 data, kept for the refinement; None for data without a twin or
    without ABIN, whose lines have the A + iB of the least squares' own mask.  HKLF 5: the A + iB of the index written on the line.
    HKLF 4 with TWIN: `twin_partial`."""
    if getattr(ls, "abin", None) is None or lines.single:
        return None
    native = ls.native
    if "abin_lines" not in native:
        if lines.hklf5 is not None:
            values = ls.abin.at(lines.hkl, lines=True)
        else:
            values = twin_partial(ls.abin, lines.label_hkl[lines.owner], lines.hkl, lines.kind, getattr(ls, "twin_laws", None) is not None)
        native["abin_lines"] = np.asarray(values, dtype=complex)
    return native["abin_lines"]


def _line_intensities(ls, kernel, add, workers):
    """I of every line, kept while the parameters of the atoms are the same."""
    state = [np.array(kernel.keep[name]) for name in ("x", "y", "z", "u", "u_iso", "occ")] + [add]
    kept = getattr(ls, "_native_intensities", None)
    if kept is None or not all(np.array_equal(a, b) for a, b in zip(kept[0], state)):
        lines = ls.native["lines"]
        single = add is None and lines.single and lines.absent is None
        # F of the measurements of this structure may be known already (another object of the least squares for the same structure: the
        # matrix of the final su made on the card takes the intensities in double again): its I is what the kernel gives, bit for bit
        values = stored_intensities(ls.xray_structure, ls.native["structure"].hkl) if single else None
        if values is None:
            factors, values = intensities(kernel, len(lines.hkl), workers, add)
            if lines.absent is not None:
                values[lines.absent] = 0.0
            elif single:
                # F of the measurements is what `structure_factors` makes for their indices (the map, the .fcf and the Friedel opposites
                # that are made from the last structure ask for the same ones)
                remember_factors(ls.xray_structure, ls.native["structure"].hkl, factors)
        kept = state, values
        ls._native_intensities = kept
    return kept[1]


def build(ls, objective_only):
    """What smtbx's build_up(objective_only=True) and takanawa's corrections of it leave on `ls` (Fc^2, the weights, the
    sums of the residuals, the state of the extinction and of SWAT), and without `objective_only` also the sums of the
    normal equations (ls.native_sums), from one pass over the reflections.  The weights are made with the scale factor of
    the last build, as smtbx makes them."""
    if not (ls.is_finalised() if hasattr(ls, "is_finalised") else ls.finalised):
        ls.reparametrisation.linearise()
        ls.reparametrisation.store()
        scale = ls.initial_scale_factor
    else:
        scale = ls.scale_factor()
    if ls.final_scale is not None:
        scale = ls.final_scale          # (the second build of the matrix of the final su: that of the first)
    kernel = _kernel(ls, not objective_only)
    # CGLS: conjugate gradients on the rows, without the matrix (cg.py); the matrix of the final su is made whole
    cg_solver = None
    if not objective_only and not ls.for_final_su and ls.cg is not None and ls.cg.usable(ls):
        cg_solver = ls.cg
    # the rows and the product in single precision (single.py), except for the matrix of the final su
    float32 = cg_solver is not None or (not objective_only and ls.single is not None and ls.single.on
                                        and not ls.for_final_su and not getattr(ls, "cycle_in_double", False)
                                        and blas.ssyrk() is not None)
    # the matrix of the final su: with `--gpu`, where the cycles were made on the card, the rows are the card's (float) and the product
    # is its `exact` one (short float chains whose errors are kept); the CPU's double otherwise (single.py)
    final = (not objective_only and ls.for_final_su and not ls.final_double and ls.single is not None and ls.single.on
             and gpu.wanted())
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
    extra = getattr(ls, "wght_terms", None)      # WGHT c d e f (extinction.Terms), which the card does not make

    def mix(start, end, i):
        """(the mixed intensity, the sums by scale number) of start:end from the intensities of their lines."""
        if lines.single:
            return i, None
        sums = lines.sums(start, end, i, len(scales))
        return sums @ scales, sums

    def weigh(start, end, c, m):
        if extra is not None:
            return extinction_module.weights(fo[start:end], sigma[start:end], c, m, scale, a, b, extra[start:end])
        p = (np.maximum(fo[start:end], 0.0) + 2.0 * scale * c) / 3.0
        ap = a * p
        return 1.0 / (sigma[start:end] * sigma[start:end] + ap * ap + b * scale * m * p)

    def numbers_in_double():
        """(the mixed intensity, the calculated one, m, the weights) of every reflection from the intensities of the lines in double
        (the objective's formulas, the scale of this build)."""
        i = mix(0, n, _line_intensities(ls, kernel, add, workers))[0]
        c, multiplier = correction.apply(0, n, i)
        return i, c, multiplier, weigh(0, n, c, multiplier)

    def leave(mixed, calculated, m, weights):
        """What the build leaves on `ls`: the sums of the residuals, the objective, Fc^2 and the weights, the state of the extinction and
        of SWAT, from the numbers of the reflections."""
        if getattr(ls, "base_pending", None) is not None:
            ls.ensure_base()
        ls.reset()
        # (one call of the C++ method for each reflection, in the order of the reflections, without the loop of bytecode around it)
        collections.deque(map(ls.add_residual, calculated.tolist(), fo.tolist(), weights.tolist()), maxlen=0)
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
    ls.native.pop("double_numbers", None)       # (those of a build that the elimination did not come to: `LostColumn`)
    card_numbers = False
    if scale is None or objective_only:
        mixed = mix(0, n, _line_intensities(ls, kernel, add, workers))[0]
        calculated, m = correction.apply(0, n, mixed)
        if scale is None:
            w = 1.0 / sigma ** 2
            scale = np.sum(w * fo * calculated) / np.sum(w * calculated * calculated)
    if ls.for_final_su and not objective_only and ls.final_scale is None:
        ls.final_scale = scale
    ls.native_sums = None
    if objective_only:
        weights = weigh(0, n, calculated, m)
    else:
        mixed, calculated, weights, m = np.empty(n), np.empty(n), np.empty(n), np.ones(n)

        def make_rows(start, end, design, deferred=False):
            """The rows dI/dp of the reflections start:end in `design`, and (w, c); `deferred`: the correction of the calculated
            intensity is not applied to them, and (w, c, factor, extras) say what it does (Correction.parts; cg.py)."""
            l0, l1 = int(lines.offsets[start]), int(lines.offsets[end])
            extra = None
            if ls.dw_correction is not None:
                extra = ls.dw_correction.differences(ls.native["structure"].indices[start:end], derivatives=True)[1]
            if lines.single:
                f, i = kernel.rows(l0, l1, design, add)
            else:
                design.fill(0.0)
                factor = scales[lines.kind[l0:l1]]
                absent = None if lines.absent is None else lines.absent[l0:l1]
                if absent is not None:
                    factor = np.where(absent, 0.0, factor)
                f, i = kernel.rows(l0, l1, design, add, lines.owner[l0:l1] - start, factor)
                if absent is not None:
                    f[absent] = 0.0
                    i[absent] = 0.0
            if extra:
                # the derivatives that the correction adds to those of F, in the full parameters
                for column, values in extra.items():
                    kernel.add_column(design, column, 2 * np.real(np.conj(f) * values))
            mixed[start:end], sums = mix(start, end, i)
            for column, values in lines.fraction_columns(start, end, i, sums, refined):
                design[:, column] += values
            calculated[start:end], m[start:end] = correction.apply(start, end, mixed[start:end])
            weights[start:end] = weigh(start, end, calculated[start:end], m[start:end])
            if deferred:
                return (weights[start:end], calculated[start:end]) + correction.parts(start, end, mixed[start:end], m[start:end])
            correction.chain(start, end, mixed[start:end], m[start:end], design)
            return weights[start:end], calculated[start:end]
        if float32:
            ls.built_single = True      # for `Refinement.cycle`, where the check below can make the cycle double
        with blas.threads(1):
            product = card = made = None
            if cg_solver is not None:
                card = _cg_card(ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block_size(n), scales, refined,
                                make_rows, n)
            elif float32:
                # with `--gpu` the card makes the rows too where it can (gpu_rows.py); the sample of reflections that `check_rows`
                # compares with double rows is then the card's
                block = block_size(n)
                product = None if extra is not None else gpu.choose(kernel.n_rows, n, block, workers)
                if product is not None:
                    try:
                        card = gpu_rows.begin(product, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales,
                                              refined)
                    except gpu.GpuError as e:
                        gpu.failed(e)
                        product = None
                try:
                    check_rows(make_rows, n, kernel.n_rows, None if card is None else card.sample)
                except gpu.GpuError as e:
                    gpu.failed(e)
                    product = card = None
                    check_rows(make_rows, n, kernel.n_rows)
            if card is not None and cg_solver is None:
                # (the card has its blocks to make: the base of `ls` and the rows of the restraints, which do not need the sums, are made meanwhile)
                if getattr(ls, "base_pending", None) is not None:
                    gpu.add_idle(lambda: _try_base(ls))
                if hasattr(ls, "try_restraints"):
                    gpu.add_idle(lambda: ls.try_restraints(objective_only))
                from . import gpu_matrix          # (gpu_matrix imports gpu_solve, which imports this module)
                try:
                    made = card.sums(keeper=gpu_matrix.keeper(ls, product))
                except gpu.GpuError as e:
                    gpu.failed(e)
                    product = card = None
                except BaseException:
                    card.abandon()
                    product.abandon()
                    raise
            elif final:
                made = final_sums(ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block_size(n), scales, refined,
                                  make_rows, n, workers)
            if made is not None and final:
                ls.native_sums, made_numbers = made[:3], made[3:]
                made = None
                if _finite(ls.native_sums):
                    ls.final_card = True
                    calculated[:], mixed[:], m[:], weights[:] = made_numbers
                    card_numbers = True
                else:
                    single.LOG.debug("the sums of the GPU for the final su are not finite: made again in double on the CPU")
                    ls.native_sums = None
                    ls.native_sums = normal_sums(kernel.n_rows, fo, make_rows, workers, block_size(n))
            elif made is not None:
                ls.native_sums = made[:3]
                calculated[:], mixed[:], m[:], weights[:] = made[3:]
                made = None
                gpu.made_on_card(product)
                ls.card_product = product       # (the card that made the sum may solve the matrix: refine.py, `solve`)
            elif cg_solver is not None:
                ls.native_sums = _cg_sums(ls, cg_solver, kernel, fo, make_rows, workers, n, card, (calculated, mixed, m, weights))
                if ls.native_sums is None:          # (the rows left float's range: the full matrix, with that block in double)
                    cg_solver = None
                    ls.native_sums = normal_sums(kernel.n_rows, fo, make_rows, workers, block_size(n), float32, card=False)
            else:
                ls.native_sums = normal_sums(kernel.n_rows, fo, make_rows, workers, block_size(n), float32, product=product)
            if cg_solver is None and float32 and gpu.PLAN.on_card and not _finite(ls.native_sums):
                # sums of the card that are not finite: the CPU's of the same rows say whether the card or the rows are the cause
                # (the CPU makes every row, and the numbers of every reflection, again)
                single.LOG.debug("the sums of the GPU are not finite: made again on the CPU in single precision")
                ls.native_sums = None       # (the card's sums go before the CPU's are made: a triangle less held)
                ls.card_product = None
                cpu_sums = normal_sums(kernel.n_rows, fo, make_rows, workers, block_size(n), True, card=False)
                gpu.not_finite(_finite(cpu_sums))
                ls.native_sums = cpu_sums
            if cg_solver is None and float32 and not _finite(ls.native_sums):
                single.LOG.debug("the sums are not finite in single precision: made again in double")
                float32 = False
                ls.card_product = None
                ls.native_sums = None       # (the sums that are not finite go before the new ones are made: a triangle less held)
                ls.native_sums = normal_sums(kernel.n_rows, fo, make_rows, workers, block_size(n))
            if ls.for_final_su:
                # the matrix of the final su is the last use of the rows that the card holds (they were kept after the last cycle for it,
                # and where it is made on the CPU, the card's, the guard's or the rows' choice, they are not wanted any more)
                gpu.release_rows()
    if not objective_only:
        ls.built_single = float32
    if lines.hklf5 is not None and not np.all(np.isfinite(calculated)):
        ls.refuse_not_finite(calculated)
    leave(mixed, calculated, m, weights)
    if card_numbers:
        # the card's (float) numbers are what the sums of the matrix are made of, and what the elimination of the scale factor
        # (`reduced_equations`) has to take: it subtracts what is nearly all of a column that is nearly parallel to the scale factor's,
        # where a relative difference of 1e-9 in the sums that it subtracts is a difference of 1e-9 / (what is left) in the result.  The
        # numbers that the .lst goes on with after the su (the reflections that disagree, the analysis of variance, the absolute
        # structure) are those that the CPU's matrix leaves (the same model, the same scale), put on the object when it is done
        ls.native["double_numbers"] = lambda: leave(*numbers_in_double())


def _cg_card(ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales, refined, make_rows, n):
    """The rows of this cycle of CGLS on the card (gpu_rows.Rows), or None where the CPU makes them; either way the sample of
    `check_rows` is compared."""
    from . import gpu_cg
    card = None
    device = None if getattr(ls, "wght_terms", None) is not None else gpu.choose_cg(kernel.n_rows, n)
    if device is not None:
        try:
            card = gpu_cg.begin(device, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales, refined)
        except gpu.GpuError as e:
            gpu.failed(e, what="the conjugate gradients")
    if card is not None:
        try:
            check_rows(make_rows, n, kernel.n_rows, card.sample)
            return card
        except gpu.GpuError as e:
            gpu.failed(e, what="the conjugate gradients")
        except BaseException:
            card.abandon()
            raise
    if device is not None and card is None:
        gpu.not_used("CGLS is solved on the CPU here")
    check_rows(make_rows, n, kernel.n_rows)
    return None


def _cg_sums(ls, solver, kernel, fo, make_rows, workers, n, card, numbers):
    """The sums and rows of the cycle for the conjugate gradients (cg.System), or None where the full matrix has to be made after
    all (a row or a sum that float does not hold): the cycles after it are solved with the full matrix too, and the base, which was
    to be of order 0 (refine.py), is of the order of the refinement.  `card` (gpu_rows.Rows) makes the rows where it is not None;
    `numbers` are the arrays (calculated, I, m, weights) of the reflections that it fills then."""
    from . import cg, gpu_cg
    system = made = None
    layout = solver.layout(kernel)
    if card is not None:
        try:
            made = gpu_cg.collect(card, solver, layout, kernel.n_rows, fo, make_rows, workers, ls)
        except gpu.GpuError as e:
            gpu.failed(e, what="the conjugate gradients")
            card = None
        except BaseException:
            card.abandon()
            raise
    if card is None:
        system = cg.collect(solver, layout, kernel.n_rows, fo, make_rows, workers)
    elif made is not None:
        system = made[0]
    if system is not None and system.finite():
        if card is not None:
            for target, values in zip(numbers, made[1:]):
                target[:] = values
            gpu.made_on_card_cg(card.device)
        return system
    solver.give_up("the sums of the rows are not finite in single precision")
    if getattr(ls, "base_pending", None) is not None:
        ls.base_pending = ls.reparametrisation.n_independents
    return None


def _try_base(ls):
    """`ls.ensure_base()` for the thread that waits for the card; what goes wrong in it goes wrong again, where it is raised, in `leave`."""
    try:
        ls.ensure_base()
    except Exception:       # noqa: BLE001
        single.LOG.debug("the base of the least-squares object is made later", exc_info=True)


def final_sums(ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales, refined, make_rows, n, workers):
    """The sums of the matrix of the final su made on the card (what `gpu_rows.Rows.sums` gives, with its product `exact`), or None
    where the CPU makes the matrix in double: no card for it (the cycles did not use one, or it failed), rows that the card does not
    make, a column of the float rows that is mostly noise (`check_rows`: the same safeguard as in the cycles, for a run that made no
    cycle too), a value beyond float's range (the flag of the card)."""
    # (the card does not make the weights of WGHT c d e f)
    product = None if getattr(ls, "wght_terms", None) is not None else gpu.choose_final(kernel.n_rows, n, block, workers)
    if product is None:
        return None
    card = None
    try:
        card = gpu_rows.begin(product, ls, lines, kernel, fo, sigma, add, correction, scale, a, b, block, scales, refined)
        if card is None:
            return None
        check_rows(make_rows, n, kernel.n_rows, card.sample)
        return card.sums(exact=True)
    except single.LostColumn as error:
        single.LOG.debug("the matrix of the final su is made in double on the CPU: %s", error)
        card.abandon()
        product.abandon()
        return None
    except gpu.GpuError as e:
        gpu.failed(e, final=True)
        return None
    except BaseException:
        if card is not None:
            card.abandon()
        product.abandon()
        raise


def _finite(sums):
    # (a matrix that stayed on the card was looked at there: gpu_matrix._keep)
    return all(np.isfinite(part).all() for part in sums if isinstance(part, np.ndarray))


def block_size(reflections):
    """The reflections of a block: enough blocks for the threads to share, few enough for dsyrk to run at its speed."""
    return min(2048, max(256, -(-reflections // 16)))


def reduced_equations(ls):
    """(packed matrix, right-hand side) of `ls.native_sums`, as normal_eqns.data_normal_equations gives them.  The sum is a packed
    triangle (`normal_sums`): it is reduced where it is."""
    from . import cg
    if isinstance(ls.native_sums, cg.System):       # CGLS: there is no matrix
        system, ls.native_sums = ls.native_sums, None
        return system, flex.double(system.reduce(ls))
    normal, yo, yc = ls.native_sums
    ls.native_sums = None
    p = len(yo)
    w, c, o = ls.weights.as_numpy_array(), ls.fc_sq.data().as_numpy_array(), ls.native["fo"]
    yc2, yoyc = float(np.sum(w * c * c)), float(np.sum(w * o * c))
    k, norm = ls.scale_factor(), ls.sum_w_yo_sq()
    ls.scale_cross = (k * yc, yc2)
    grad_k = (yo - 2 * k * yc) / yc2
    rhs = k * (yo - k * yc) + grad_k * (yoyc - k * yc2)
    rows = np.arange(p)
    diagonal = rows * p - rows * (rows - 1) // 2
    on_card = not isinstance(normal, np.ndarray)    # (the matrix stayed on the card, gpu_matrix.py: the same operations there)
    if on_card:
        before = normal.diagonal()
        normal.reduce(yc, grad_k, k, yc2, norm)
    else:
        before = normal[diagonal]
        LIB.tk_reduce_packed(p, normal.ctypes.data, yc.ctypes.data, grad_k.ctypes.data, k, yc2, norm)
    if ls.built_single or ls.final_card or ls.for_final_su:
        # the diagonal before the elimination, in the units of the matrix after it (the elimination is k^2 N + ..., all over norm): the
        # noise of a float product is about 1e-7 of it, in every element of its column
        noise = k * k * before / norm
        if ls.for_final_su:
            ls.final_noise = noise      # (the guard of the final su on the card looks at it too: `Refinement.final_diagonal`)
        if ls.built_single or ls.final_card:
            # a column that is (nearly) parallel to the scale factor's (all the occupancies tied to a free variable, ...) is
            # left with the noise of the float product after the elimination, which D-50's floor takes for a value
            single.require_identified(normal.diagonal() if on_card else normal[diagonal], noise, "after the scale factor was taken out")
    double_numbers = ls.native.pop("double_numbers", None)
    if double_numbers is not None:
        double_numbers()        # (the matrix of the final su made on the card: see `build`)
    return normal if on_card else flex.double(normal), flex.double(rhs / norm)
