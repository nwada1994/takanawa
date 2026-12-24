"""The kernels of native/rows.cu on the CPU, for the fake driver of gpu_fake.py (`FakeDriver(rows=True)`): what each launch of a
kernel of the rows does to the memory of the card, from the arguments that the launch has, so that the tests of gpu_rows.py (and of
the way native_rows.build uses it) run on every machine, also on a runner that has no card.  The rows come from the C++ kernel of
the CPU in double (native_rows.LIB.tk_rows) with the arrangement of the card: the derivatives of an atom are 12 floats at
12 * (the number of the atom), and the Jacobian that the card was given (a sparse matrix by independent parameter) makes the rows
from them.  What is the card's own is not here (the series in float, the fixed-point phases, the order of the sums, the PTX):
that is what the tests on a real card and the comparison of the rows with the double rows are for."""

import ctypes

import numpy as np

from takanawa import gpu_rows, native_rows

SEGMENT = gpu_rows.SEGMENT
ROW_INFO = np.dtype([("wo", "f8"), ("wc", "f8"), ("scale", "f8"), ("extra1", "f8"), ("extra2", "f8"), ("root", "f4"), ("pad", "f4")])


def array(address, ctype, count):
    return np.ctypeslib.as_array((ctype * max(count, 1)).from_address(address))[:count]


def unit_fraction(values):
    return np.asarray(values, dtype=np.float64) / 2.0 ** 32


def f_and_derivatives(p):
    """Launch of tk_rows_f: the rows of the reflections start:start + count in the arrangement of the card (`grad`), the numbers
    of the reflections for the least squares (`info`, `calc`, `mixed`, `mult`, `weights`), the flag."""
    na, ns, nt = p.n_atoms, p.n_ops, p.n_types
    start, count, stride = p.start, p.count, p.n_grad
    f32, f64, i32, u32 = ctypes.c_float, ctypes.c_double, ctypes.c_int32, ctypes.c_uint32
    keep = {}
    keep["x"], keep["y"], keep["z"] = (np.ascontiguousarray(unit_fraction(array(a, u32, na))) for a in (p.x, p.y, p.z))
    keep["u"] = np.ascontiguousarray(array(p.u, f32, 6 * na).reshape(6, na).astype(float))
    keep["u_iso"], keep["occ"], keep["weight"] = (np.ascontiguousarray(array(a, f32, na).astype(float))
                                                  for a in (p.u_iso, p.occ, p.weight))
    keep["type_start"] = array(p.type_start, i32, nt + 1).astype(np.int64)
    keep["fp"], keep["fdp"] = array(p.fp, f64, nt).copy(), array(p.fdp, f64, nt).copy()
    keep["rot"] = array(p.rot, i32, 9 * ns).astype(float)
    keep["trans"] = unit_fraction(array(p.trans, u32, 3 * ns))
    keep["t_inv"] = unit_fraction(list(p.t_inv)[:3])
    cards = {name: array(getattr(p, name), i32, na).copy() for name in ("c_site", "c_uiso", "c_uaniso", "c_occ")}
    blocks = 12 * np.arange(na, dtype=np.int32)
    keep["c_site"] = np.where(cards["c_site"] >= 0, blocks, -1).astype(np.int32)
    keep["c_uiso"] = np.where(cards["c_uiso"] >= 0, blocks + 3, -1).astype(np.int32)
    keep["c_occ"] = np.where(cards["c_occ"] >= 0, blocks + 4, -1).astype(np.int32)
    keep["c_uaniso"] = np.where(cards["c_uaniso"] >= 0, blocks + 5, -1).astype(np.int32)
    keep["jac_start"] = np.arange(stride + 1, dtype=np.int64)
    keep["jac_row"] = np.arange(stride, dtype=np.int32)
    keep["jac_value"] = np.ones(stride)
    model = native_rows._Model(n_atoms=na, n_ops=ns, n_types=nt, centric=p.centric, n_ltr=p.n_ltr, n_grad=stride, n_rows=stride,
                               any_iso=p.any_iso)
    for name, value in keep.items():
        assert value.flags.c_contiguous, name
        setattr(model, name, value.ctypes.data)
    # the lines of the measurements (one each, or as many as line_start says)
    if p.line_start:
        line_start = array(p.line_start, i32, start + count + 1).astype(np.int64)
        l0, l1 = int(line_start[start]), int(line_start[start + count])
        lengths = np.diff(line_start[start:start + count + 1])
    else:
        l0, l1, lengths = start, start + count, np.ones(count, dtype=np.int64)
    owner = np.repeat(np.arange(count), lengths)
    hkl = np.ascontiguousarray(array(p.hkl, i32, 3 * l1).reshape(-1, 3)[l0:l1])
    f0 = np.ascontiguousarray(array(p.f0, f64, l1 * nt).reshape(-1, nt)[l0:l1])
    d_star = np.ascontiguousarray(array(p.d_star_sq, f64, l1)[l0:l1])
    add = None
    if p.add:
        add = np.ascontiguousarray(array(p.add, f32, 2 * l1).reshape(-1, 2)[l0:l1].astype(float))
    kind = array(p.line_kind, i32, l1)[l0:l1].astype(np.int64) if p.line_start else np.zeros(l1 - l0, dtype=np.int64)
    absent = array(p.line_absent, ctypes.c_uint8, l1)[l0:l1].astype(bool) if p.line_absent else np.zeros(l1 - l0, dtype=bool)
    scales = np.array(list(p.scales)[:p.n_scales])
    target = factor = None
    if p.line_start:
        target = np.ascontiguousarray(owner, dtype=np.int64)
        factor = np.ascontiguousarray(np.where(absent, 0.0, scales[kind]))
    f, intensity_lines = np.empty(l1 - l0, dtype=complex), np.empty(l1 - l0)
    design = np.zeros((count, stride))
    code = native_rows.LIB.tk_rows(ctypes.addressof(model), l1 - l0, hkl.ctypes.data, f0.ctypes.data, d_star.ctypes.data,
                                   None if add is None else add.ctypes.data, f.ctypes.data, intensity_lines.ctypes.data,
                                   design.ctypes.data, None if target is None else target.ctypes.data,
                                   None if factor is None else factor.ctypes.data)
    assert code == 0
    array(p.grad, f32, count * stride)[:] = design.astype(np.float32).reshape(-1)
    intensity_lines = intensity_lines.astype(np.float32).astype(float)
    intensity_lines[absent] = 0.0
    sums = np.bincount(owner * p.n_scales + kind, weights=intensity_lines, minlength=count * p.n_scales).reshape(count, p.n_scales)
    intensity = sums @ scales
    if p.n_frac:
        starts = np.concatenate([[0], np.cumsum(lengths)])[:-1]
        label = array(p.label_rel, i32, start + count)[start:start + count].astype(np.int64)
        kinds = array(p.line_kind, i32, l1)[l0:l1].astype(np.int64)
        first = np.where(kinds[starts + label] == 0, intensity_lines[starts + label], sums[:, 0])
        values = array(p.frac, f64, (start + count) * p.n_frac).reshape(-1, p.n_frac)
        for q in range(p.n_frac):
            values[start:start + count, q] = sums[:, p.frac_k[q]] - first
    # what the card makes of the intensity (the sum of its lines, double) for the least squares
    fo, sigma = array(p.fo, f64, start + count)[start:start + count], array(p.sigma, f64, start + count)[start:start + count]
    m, scale, extra1, extra2 = np.ones(count), np.ones(count), np.zeros(count), np.zeros(count)
    if p.mode == 1:
        q = array(p.k1, f64, start + count)[start:start + count]
        with np.errstate(all="ignore"):
            m = 1.0 / np.sqrt(1.0 + q * p.x_ext * intensity)
            calc = m * intensity
            scale = (m + m * m * m) / 2.0
            extra1 = -(0.5 * q * intensity * intensity * (m * m * m))
    elif p.mode == 2:
        a = array(p.k1, f64, start + count)[start:start + count]
        d_g, d_u = (array(k, f64, start + count)[start:start + count] for k in (p.k2, p.k3))
        calc, scale = a * a * intensity, a * a
        extra1, extra2 = 2.0 * a * d_g * intensity, 2.0 * a * d_u * intensity
    else:
        calc = intensity
    with np.errstate(all="ignore"):
        pp = (np.maximum(fo, 0.0) + 2.0 * p.scale * calc) / 3.0
        ap = p.a * pp
        w = 1.0 / (sigma * sigma + ap * ap + p.b * p.scale * m * pp)
        root = np.sqrt(w)
    info = array(p.info + ROW_INFO.itemsize * start, ctypes.c_uint8, ROW_INFO.itemsize * count).view(ROW_INFO)
    info["wo"], info["wc"], info["scale"], info["extra1"], info["extra2"] = w * fo, w * calc, scale, extra1, extra2
    info["root"], info["pad"] = root.astype(np.float32), 0.0
    for address, values in ((p.calc, calc), (p.mixed, intensity), (p.mult, m), (p.weights, w)):
        array(address, f64, start + count)[start:start + count] = values
    bad = ~(intensity <= 3.0e38) | ~np.isfinite(w) | ~np.isfinite(calc)
    if bad.any():
        ctypes.c_int.from_address(p.flag).value = 1


def gather(p):
    """Launch of tk_rows_gather (all the segments of the block): the rows of the block from `grad` by the Jacobian, the correction,
    and with `weigh` the weights and the sums of the segments."""
    count, stride, n_rows = p.count, p.n_grad, p.n_rows
    f32, f64, i32 = ctypes.c_float, ctypes.c_double, ctypes.c_int32
    g = array(p.grad, f32, count * stride).reshape(count, stride).astype(float)
    pointers = array(p.j_ptr, i32, n_rows + 1).astype(np.int64)
    columns = array(p.j_col, i32, int(pointers[-1])).astype(np.int64)
    values = array(p.j_val, f32, int(pointers[-1])).astype(float)
    v = np.zeros((count, n_rows))
    for r in range(n_rows):
        entries = slice(pointers[r], pointers[r + 1])
        v[:, r] = g[:, columns[entries]] @ values[entries]
    v = v.astype(np.float32)
    info = array(p.info + ROW_INFO.itemsize * p.start, ctypes.c_uint8, ROW_INFO.itemsize * count).view(ROW_INFO)
    if p.n_frac:        # the columns of the fractions
        values = array(p.frac, f64, (p.start + count) * p.n_frac).reshape(-1, p.n_frac)[p.start:p.start + count]
        d = v.astype(float)
        for q in range(p.n_frac):
            d[:, p.frac_col[q]] += values[:, q]
        v = d.astype(np.float32)
    if p.mode:
        d = v.astype(float) * info["scale"][:, None]
        if p.column1 >= 0:
            d[:, p.column1] += info["extra1"]
        if p.column2 >= 0:
            d[:, p.column2] += info["extra2"]
        v = d.astype(np.float32)
    if p.weigh:
        segments = -(-count // SEGMENT)
        part = array(p.y_part, f64, segments * 2 * n_rows).reshape(segments, 2, n_rows)
        for s in range(segments):
            rows = slice(s * SEGMENT, min((s + 1) * SEGMENT, count))
            part[s, 0] = v[rows].astype(float).T @ info["wo"][rows]
            part[s, 1] = v[rows].astype(float).T @ info["wc"][rows]
        v = v * info["root"][:, None]
    array(p.rows, f32, count * n_rows)[:] = v.reshape(-1)


def sums(p):
    """Launch of tk_rows_sums: yo, yc += the sums of the segments, in the order of the segments."""
    f64, n_rows = ctypes.c_double, p.n_rows
    part = array(p.y_part, f64, p.n_segments * 2 * n_rows).reshape(p.n_segments, 2, n_rows)
    array(p.yo, f64, n_rows)[:] += part[:, 0].sum(axis=0)
    array(p.yc, f64, n_rows)[:] += part[:, 1].sum(axis=0)


def copy_of(params):
    """The arguments of a launch (the pointer of cuLaunchKernel's list), copied as the driver copies them when the kernel is launched:
    `Rows` writes the same Params again for the next launch (the lazy fake driver runs the launch later)."""
    return gpu_rows.Params.from_buffer_copy(gpu_rows.Params.from_address(params[0]))


# the arguments of Params that point into the buffers of the card that a launch reads or writes (a buffer that is freed under queued
# work is a violation of the lazy fake driver: `FakeDriver.violations`)
POINTERS = ("hkl", "x", "j_ptr", "grad", "heavy", "rows", "yo", "yc", "y_part", "info", "calc", "flag", "frac", "k1")


def touches(p):
    """The addresses of the card's memory that the launch touches (the lazy fake driver finds memory that is freed under them)."""
    return tuple(getattr(p, name) for name in POINTERS if getattr(p, name))


def launch(name, p):
    """The launch of kernel `name` with the arguments `p` (a copy: `copy_of`)."""
    {"tk_rows_f": f_and_derivatives, "tk_rows_heavy": lambda p: None, "tk_rows_gather": gather, "tk_rows_sums": sums}[name](p)
