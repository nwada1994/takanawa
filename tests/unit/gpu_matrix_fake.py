"""The kernels of native/matrix.cu on the CPU, for the fake driver of gpu_fake.py (`FakeDriver(matrix=True)`): the sum D is the upper
triangle in bands of doubles, and every step of the card is made with numpy (or takanawa's own kernels) with the operations of the host,
so that the fake, like the card, gives the same bits as the host's route."""

import ctypes

import numpy as np

from takanawa import gpu, gpu_solve, native_rows

import gpu_fake
import gpu_solve_fake

P64 = ctypes.c_uint64
I32 = ctypes.c_int
F64 = ctypes.c_double
ARGUMENTS = {
    "tk_d_finite": (P64, I32, P64),
    "tk_d_gather": (P64, P64, P64, I32),
    "tk_d_scatter": (P64, P64, P64, I32),
    "tk_d_reduce": (P64, P64, P64, F64, F64, F64, F64, I32),
    "tk_d_rank1": (P64, P64, F64, I32),
    "tk_d_float": (P64, P64, P64, I32),
    "tk_d_symv": (P64, P64, P64, I32),
}


def copy_of(params, function):
    return [kind.from_address(params[i]).value for i, kind in enumerate(ARGUMENTS[function])]


def touches(function, arguments):
    return tuple(a for a, kind in zip(arguments, ARGUMENTS[function]) if kind is P64 and a)


def doubles(address, count):
    return np.ctypeslib.as_array((ctypes.c_double * count).from_address(address))


def longs(address, count):
    return np.ctypeslib.as_array((ctypes.c_longlong * count).from_address(address))


def finite(d, p, flag):
    _, square = gpu_fake.read_bands(d, p)
    if not np.all(np.isfinite(square[np.triu_indices(p)])):
        np.ctypeslib.as_array((ctypes.c_int * 1).from_address(flag))[0] |= 1


def gather(d, index, out, n):
    places = longs(index, n)
    doubles(out, n)[:] = doubles(d, int(places.max()) + 1)[places]


def scatter(d, index, source, n):
    places = longs(index, n)
    assert len(np.unique(places)) == n, "two values for one place"
    doubles(d, int(places.max()) + 1)[places] = doubles(source, n)


def reduce(d, y, g, kk, k, yc2, norm, p):
    flat, square = gpu_fake.read_bands(d, p)
    y, g = doubles(y, p).copy(), doubles(g, p).copy()
    out = square * kk + k * (np.outer(y, g) + np.outer(g, y))
    out = (out + yc2 * np.outer(g, g)) / norm + 0.0
    gpu_fake.write_bands(flat, np.triu(out), p)


def rank1(d, a, weight, p):
    flat, square = gpu_fake.read_bands(d, p)
    a = doubles(a, p)
    gpu_fake.write_bands(flat, np.triu(square + np.outer(weight * a, a)), p)


def float_matrix(d, out, scale, p):
    _, square = gpu_fake.read_bands(d, p)
    s = doubles(scale, p)
    matrix = np.triu((square * s[:, None]) * s[None, :]).astype(np.float32)
    flat = gpu_solve_fake._floats(out, gpu.band_elements(gpu_solve.pad4(p)))
    flat[:] = 0.0
    gpu_solve_fake.write_matrix(flat, matrix, p)


def symv(d, x, y, p):
    _, square = gpu_fake.read_bands(d, p)
    packed = square[np.triu_indices(p)]
    out = np.zeros(p)
    native_rows.LIB.tk_symv_rows(p, 0, p, packed.ctypes.data, doubles(x, p).ctypes.data, out.ctypes.data)
    doubles(y, p)[:] = out


def launch(function, a):
    {"tk_d_finite": finite, "tk_d_gather": gather, "tk_d_scatter": scatter, "tk_d_reduce": reduce, "tk_d_rank1": rank1,
     "tk_d_float": float_matrix, "tk_d_symv": symv}[function](*a)
