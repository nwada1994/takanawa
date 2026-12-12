"""The rows of the normal equations from takanawa's own C++ kernel (native/rows.cpp), in threads.

`Kernel.build` makes, in one pass over the reflections, Fc^2, the weights and the sums of the normal equations.
smtbx's route makes Fc twice (its objective pass, then the rows).  The library is optional: without it, and on the
paths that the kernel does not have, the caller keeps the route of normal_eqns.

The sums do not depend on the number of threads: each block's product is added in the order of the blocks.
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

from . import fork_blocks

NAMES = {"darwin": "_rows.dylib", "win32": "_rows.dll"}
SPARE_BYTES = 2 ** 28       # the parts of the normal matrix that may wait for their turn
P = ctypes.c_void_p
I = ctypes.c_int64


class _Model(ctypes.Structure):
    _fields_ = ([(n, I) for n in ("n_atoms", "n_ops", "n_types", "centric", "n_ltr")]
                + [(n, P) for n in ("x", "y", "z", "u", "u_iso", "occ", "weight", "type_start", "fp", "fdp", "rot",
                                    "trans", "t_inv", "ltr", "c_site", "c_uiso", "c_uaniso", "c_occ")]
                + [("n_grad", I), ("n_rows", I)]
                + [(n, P) for n in ("jac_start", "jac_row", "jac_value")] + [("any_iso", I)])


def _load():
    if os.environ.get("TAKANAWA_NATIVE") == "0":
        return None
    path = Path(__file__).resolve().parent / NAMES.get(sys.platform, "_rows.so")
    try:
        lib = ctypes.CDLL(str(path))
    except OSError:
        return None
    lib.tk_rows.argtypes = [P, I, P, P, P, P, P, P, P]
    lib.tk_weigh.argtypes = [I, I, P, P, P, P, P, P]
    lib.tk_reduce.argtypes = [I, P, P, P, ctypes.c_double, ctypes.c_double, ctypes.c_double, P]
    lib.tk_pack.argtypes = lib.tk_unpack.argtypes = lib.tk_add_upper.argtypes = [I, P, P]
    for function in (lib.tk_rows, lib.tk_weigh, lib.tk_reduce, lib.tk_pack, lib.tk_unpack, lib.tk_add_upper):
        function.restype = None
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
        self.ltr = np.array([group(i, 0, 0).t().as_double() for i in range(group.n_ltr())], dtype=float)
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
            "trans": s.trans, "t_inv": s.t_inv, "ltr": s.ltr}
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
        m = self.model = _Model(n_atoms=n, n_ops=len(s.rot), n_types=len(s.fp), centric=s.centric, n_ltr=len(s.ltr),
                                n_grad=self.n_grad, n_rows=self.n_rows, any_iso=int(iso.any()))
        for name, array in keep.items():
            assert array.flags.c_contiguous, name
            setattr(m, name, array.ctypes.data)

    def rows(self, start, end, design=None, add=None):
        """(F, I) of the reflections start:end, and their rows dI/dp in `design`."""
        s, n = self.s, end - start
        f = np.empty(n, dtype=complex)
        i = np.empty(n)
        LIB.tk_rows(ctypes.addressof(self.model), n, _address(s.hkl[start:end]), _address(s.f0[start:end]),
                    _address(s.d_star_sq[start:end]), _address(None if add is None else add[start:end]),
                    f.ctypes.data, i.ctypes.data, _address(design))
        return f, i


def run_blocks(work, n_blocks, workers):
    """`work(block, state)` for every block, in `workers` threads that take the next block when they are free;
    `state` is a dictionary of the thread.  The first exception is raised when the threads have ended."""
    if workers <= 1 or n_blocks <= 1:
        state = {}
        for b in range(n_blocks):
            work(b, state)
        return
    lock, following, errors = threading.Lock(), iter(range(n_blocks)), []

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
                errors.append(e)
    threads = [threading.Thread(target=loop, daemon=True) for _ in range(min(workers, n_blocks))]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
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


def normal_sums(kernel, fo, weigh, workers, block, add=None):
    """(normal, yo_grad, yc_grad, F, I, w): sum w g g^T, sum w fo g and sum w I g over the reflections, g = dI/dp, with
    the weights `weigh(start, end, intensities)`."""
    n, p = len(fo), kernel.n_rows
    normal, yo, yc = np.zeros((p, p)), np.zeros(p), np.zeros(p)
    f, i, w = np.empty(n, dtype=complex), np.empty(n), np.empty(n)
    blocks = (n + block - 1) // block

    def add_part(part):
        LIB.tk_add_upper(p, part[0].ctypes.data, normal.ctypes.data)
        np.add(yo, part[1], out=yo)
        np.add(yc, part[2], out=yc)
    threads = max(1, min(workers, blocks))
    spare = threads if 8 * p * p * threads < SPARE_BYTES else 1
    order = InOrder(add_part, lambda: (np.empty((p, p)), np.empty(p), np.empty(p)), threads + spare)

    def work(b, state):
        try:
            one_block(b, state)
        except BaseException:
            order.stop()
            raise

    def one_block(b, state):
        start, end = b * block, min((b + 1) * block, n)
        if "design" not in state:
            state["design"] = np.empty((block, p))
        design = state["design"][:end - start]
        f[start:end], i[start:end] = kernel.rows(start, end, design, add)
        w[start:end] = weigh(start, end, i[start:end])
        part = order.buffer(b)
        part[1].fill(0.0)
        part[2].fill(0.0)
        LIB.tk_weigh(end - start, p, _address(w[start:end]), _address(fo[start:end]), _address(i[start:end]),
                     design.ctypes.data, part[1].ctypes.data, part[2].ctypes.data)
        syrk(design, part[0])
        order.put(b, part)
    run_blocks(work, blocks, workers)
    return normal, yo, yc, f, i, w


def syrk(design, out):
    """The upper triangle of design^T design into `out`."""
    from . import lapack
    function = lapack.cblas_dsyrk()
    if function is None:
        np.matmul(design.T, design, out=out)
        return
    n, p = design.shape
    function(101, 121, 112, p, n, 1.0, design.ctypes.data, p, 0.0, out.ctypes.data, p)      # row-major, upper, A^T A


def one_blas_thread():
    """Context: OpenBLAS with one thread, as each of our threads calls it for its own block."""
    return _BlasThreads(1)


def usable(ls):
    """Whether the kernel has the path of this least-squares object: the plain one."""
    if LIB is None or ls.native is None:
        return False
    observations = ls.observations
    return (ls.dw_correction is None and ls.abin_f is None and ls.hklf5 is None and ls.swat is None
            and (ls.f_mask is None or ls.f_mask.size() == 0)
            and (ls.reparametrisation.extinction is None
                 or isinstance(ls.reparametrisation.extinction, xray.dummy_extinction_correction))
            and not len(observations.merohedral_components) and not len(observations.twin_fractions)
            and type(ls.weighting_scheme) is least_squares.mainstream_shelx_weighting)


def _kernel(ls, derivatives):
    native = ls.native
    if native.get("structure") is None:
        native["structure"] = Structure(ls.xray_structure, ls.observations.fo_sq.indices())
        native["fo"] = np.array(ls.observations.fo_sq.data().as_numpy_array(), dtype=float)
        native["sigma"] = np.array(ls.observations.fo_sq.sigmas().as_numpy_array(), dtype=float)
    jacobian = ls.reparametrisation.jacobian_transpose_matching_grad_fc() if derivatives else None
    return Kernel(native["structure"], ls.xray_structure, jacobian)


def build(ls, objective_only):
    """What smtbx's build_up(objective_only=True) leaves on `ls` (Fc^2, the weights, the sums of the residuals), and
    without `objective_only` also the sums of the normal equations (ls.native_sums), from one pass over the
    reflections.  The weights are made with the scale factor of the last build, as smtbx makes them."""
    if not ls.finalised:
        ls.reparametrisation.linearise()
        ls.reparametrisation.store()
        scale = ls.initial_scale_factor
    else:
        scale = ls.scale_factor()
    kernel = _kernel(ls, not objective_only)
    fo, sigma = ls.native["fo"], ls.native["sigma"]
    workers = fork_blocks.SETTINGS.workers
    n = len(fo)
    kept = getattr(ls, "_native_intensities", None)
    state = [np.array(kernel.keep[name]) for name in ("x", "y", "z", "u", "u_iso", "occ")]
    intensity = None
    if kept is not None and all(np.array_equal(a, b) for a, b in zip(kept[0], state)):
        intensity = kept[1]
    if scale is None or (objective_only and intensity is None):
        if intensity is None:
            intensity = intensities(kernel, n, workers)[1]
        if scale is None:
            w = 1.0 / sigma ** 2
            scale = np.sum(w * fo * intensity) / np.sum(w * intensity * intensity)
    a, b = ls.weighting_scheme.a, ls.weighting_scheme.b

    def weigh(start, end, i):
        p = (np.maximum(fo[start:end], 0.0) + 2.0 * scale * i) / 3.0
        ap = a * p
        return 1.0 / (sigma[start:end] * sigma[start:end] + ap * ap + b * scale * p)
    ls.native_sums = None
    if objective_only:
        w = weigh(0, n, intensity)
    else:
        with one_blas_thread():
            normal, yo, yc, _, intensity, w = normal_sums(kernel, fo, weigh, workers, block_size(n, kernel.n_rows))
        ls.native_sums = normal, yo, yc
    ls._native_intensities = state, intensity
    ls.reset()
    add = ls.add_residual
    for c, o, v in zip(intensity.tolist(), fo.tolist(), w.tolist()):
        add(c, o, v)
    ls.finalise(True)
    ls.fc_sq = ls.observations.fo_sq.array(data=flex.double(intensity), sigmas=None).set_observation_type_xray_intensity()
    ls.weights = flex.double(w)
    ls.objective_data_only = ls.objective()
    ls.chi_sq_data_only = ls.chi_sq()


def block_size(reflections, parameters):
    """The reflections of a block: enough blocks for the threads to share, few enough for dsyrk to run at its speed."""
    return min(2048, max(256, -(-reflections // 16)))


def reduced_equations(ls):
    """(packed matrix, right-hand side) of `ls.native_sums`, as normal_eqns.data_normal_equations gives them."""
    normal, yo, yc = ls.native_sums
    ls.native_sums = None
    p = len(yo)
    w, c, o = ls.weights.as_numpy_array(), ls.fc_sq.data().as_numpy_array(), ls.native["fo"]
    yc2, yoyc = float(np.sum(w * c * c)), float(np.sum(w * o * c))
    k, norm = ls.scale_factor(), ls.sum_w_yo_sq()
    ls.scale_cross = (k * yc, yc2)
    grad_k = (yo - 2 * k * yc) / yc2
    rhs = k * (yo - k * yc) + grad_k * (yoyc - k * yc2)
    packed = np.empty(p * (p + 1) // 2)
    LIB.tk_reduce(p, normal.ctypes.data, yc.ctypes.data, grad_k.ctypes.data, k, yc2, norm, packed.ctypes.data)
    return flex.double(packed), flex.double(rhs / norm)


class _BlasThreads:
    def __init__(self, n):
        self.n = n

    def __enter__(self):
        self.functions = fork_blocks._find_thread_functions()
        self.before = [get() for _, _, get in self.functions]
        for _, put, _ in self.functions:
            put(self.n)

    def __exit__(self, *exc):
        for (_, put, _), n in zip(self.functions, self.before):
            put(n)
