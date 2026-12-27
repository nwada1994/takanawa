"""The kernels of native/cg.cu on the CPU, for the fake driver of gpu_fake.py (`FakeDriver(rows=True, cg=True)`): the rows of a
block packed to 16 bits with a scale for each column, the products with them and the cross term, with numpy (the order of the
sums, and so their last bits, is not the card's)."""

import ctypes

import numpy as np

P64 = ctypes.c_uint64
I32 = ctypes.c_int
ARGUMENTS = {
    "tk_cg_columns": (P64, P64, P64, I32, I32),
    "tk_cg_pack": (P64, P64, P64, I32, I32),
    "tk_cg_dot": (P64, P64, P64, P64, I32),
    "tk_cg_axpy": (P64, P64, P64, P64, I32, I32),
    "tk_cg_weight": (P64, P64, I32, I32, I32),
}


def copy_of(params, function):
    return [kind.from_address(params[i]).value for i, kind in enumerate(ARGUMENTS[function])]


def touches(function, arguments):
    return tuple(a for a, kind in zip(arguments, ARGUMENTS[function]) if kind is P64 and a)


def array(address, kind, count):
    return np.ctypeslib.as_array((kind * count).from_address(address))


def floats(address, count):
    return array(address, ctypes.c_float, count)


def shorts(address, count):
    return array(address, ctypes.c_int16, count)


def doubles(address, count):
    return array(address, ctypes.c_double, count)


def launch(function, grid, arguments):
    if function == "tk_cg_columns":
        rows, scale, squares, count, p = arguments
        g = floats(rows, count * p).reshape(count, p)
        floats(scale, p)[:] = np.abs(g).max(axis=0) / np.float32(32767)
        doubles(squares, p)[:] += (g.astype(float) ** 2).sum(axis=0)
    elif function == "tk_cg_pack":
        rows, scale, out, count, p = arguments
        g, s = floats(rows, count * p).reshape(count, p), floats(scale, p)
        q = np.rint(np.divide(g, s, out=np.zeros_like(g), where=s > 0))
        shorts(out, count * p)[:] = np.clip(q, -32767, 32767).astype(np.int16).reshape(-1)
    elif function == "tk_cg_dot":
        q, scale, v, out, p = arguments
        count = grid
        scaled = floats(scale, p) * floats(v, p)
        floats(out, count)[:] = shorts(q, count * p).reshape(count, p).astype(np.float32) @ scaled
    elif function == "tk_cg_axpy":
        q, scale, t, y, count, p = arguments
        sums = shorts(q, count * p).reshape(count, p).astype(np.float32).T @ floats(t, count)
        doubles(y, p)[:] += (floats(scale, p) * sums).astype(float)
    elif function == "tk_cg_weight":
        numbers, t, start, count, n = arguments
        values = doubles(numbers, 4 * n)
        floats(t, count)[:] = np.sqrt(values[3 * n + start:3 * n + start + count]) * values[start:start + count]
    else:
        raise AssertionError(function)
