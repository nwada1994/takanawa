"""The C++ kernel's functions for the work outside the cycles (the tables of a cycle, cycle_tables.py; the reading of an HKLF 4
file, reflections.py), declared apart from native_rows.py.

The tables read the covariance matrix as a packed upper triangle by rows (a numpy array of n (n + 1) / 2 doubles), so that the
dense matrix, which takes about n^2 x 8 bytes (350 MB for 6611 parameters) and several passes over it, is not made.  A
kernel built before they were added, or none, gives `available()` False and the caller keeps the dense matrix.
"""

from __future__ import annotations

import ctypes

import numpy as np

from . import native_rows

_P = ctypes.c_void_p
_I = ctypes.c_int64
_D = ctypes.c_double
_declared = None


def _functions():
    """(tk_large_correlations, tk_symmetric_product) with their types declared, or None."""
    global _declared
    if _declared is None:
        lib = native_rows.LIB
        found = None
        if lib is not None:
            large = getattr(lib, "tk_large_correlations", None)
            product = getattr(lib, "tk_symmetric_product", None)
            if large is not None and product is not None:
                large.argtypes = [_I, _P, _D, _P, _P, _D, _I, _I, _P, _P, _P]
                large.restype = _I
                product.argtypes = [_I, _P, _D, _P, _P, _P]
                product.restype = None
                found = (large, product)
        _declared = found or ()
    return _declared or None


def available():
    return _functions() is not None


def diagonal_positions(n):
    """The positions of the diagonal elements in the packed upper triangle by rows."""
    i = np.arange(n, dtype=np.int64)
    return i * n - i * (i - 1) // 2


def _address(array):
    return None if array is None else array.ctypes.data


def _check_lengths(packed, n, vectors):
    """The kernel does not look at the lengths: a wrong one is an error here, as it is in numpy's own product."""
    if packed.size != n * (n + 1) // 2 or any(v is not None and v.size != n for v in vectors):
        raise ValueError("a packed triangle of %d elements and vectors of %s for %d parameters"
                         % (packed.size, [v.size for v in vectors if v is not None], n))


def large_correlations(packed, n, factor, inverse, limit, inclusive, scales=None, capacity=4096):
    """(first, second, value) of the pairs i < j whose correlation ((a_ij factor) inverse_i) inverse_j has |c| > limit (or >= with
    `inclusive`), in the order of the rows: the elements of numpy's `corr` that its mask keeps above the diagonal, in the same
    bits (the same products; with `scales` the matrix is times np.outer(scales, scales) first)."""
    large = _functions()[0]
    packed = np.ascontiguousarray(packed, dtype=float)
    inverse = np.ascontiguousarray(inverse, dtype=float)
    scales = None if scales is None else np.ascontiguousarray(scales, dtype=float)
    _check_lengths(packed, n, (inverse, scales))
    while True:
        first = np.empty(capacity, dtype=np.int32)
        second = np.empty(capacity, dtype=np.int32)
        value = np.empty(capacity, dtype=float)
        count = large(n, packed.ctypes.data, factor, _address(scales), inverse.ctypes.data, limit, int(inclusive), capacity,
                      first.ctypes.data, second.ctypes.data, value.ctypes.data)
        if count <= capacity:
            return first[:count].astype(np.int64), second[:count].astype(np.int64), value[:count]
        capacity = count


def symmetric_product(packed, n, factor, x, scales=None):
    """A x for the symmetric matrix A of the packed triangle, scaled by `factor` (and by np.outer(scales, scales))."""
    product = _functions()[1]
    packed = np.ascontiguousarray(packed, dtype=float)
    x = np.ascontiguousarray(x, dtype=float)
    scales = None if scales is None else np.ascontiguousarray(scales, dtype=float)
    _check_lengths(packed, n, (x, scales))
    y = np.empty(n)
    product(n, packed.ctypes.data, factor, _address(scales), x.ctypes.data, y.ctypes.data)
    return y


# ---- the reading of an HKLF 4 file (tk_read_hklf) -----------------------------------------------------------------

_hklf_reader = None         # (function, use_fma) once calibrated, () where it cannot be used


def _hklf_function():
    lib = native_rows.LIB
    function = getattr(lib, "tk_read_hklf", None) if lib is not None else None
    if function is not None:
        function.argtypes = [ctypes.c_char_p, _I, _I, _P, _P, _P, _I, _I]
        function.restype = _I
    return function


def _read_with(function, raw, use_fma, width=28):
    capacity = len(raw) // (width + 1) + 1
    hkl = np.empty((capacity, 3), dtype=np.int32)
    data, sigma = np.empty(capacity), np.empty(capacity)
    count = function(raw, len(raw), capacity, hkl.ctypes.data, data.ctypes.data, sigma.ctypes.data, int(use_fma), width)
    return None if count <= 0 else (hkl[:count], data[:count], sigma[:count])


def _calibrated():
    """(tk_read_hklf, use_fma): iotbx's C++ may have its sums of digits fused into one multiply-add by the compiler (arm64) or
    not (x86_64), so that its numbers differ in the last bit; the kernel is asked to make the same ones with a text of 500
    lines, which iotbx reads here, and is used only if one of its two forms gives the same bits."""
    global _hklf_reader
    if _hklf_reader is None:
        _hklf_reader = ()
        function = _hklf_function()
        if function is not None:
            import io

            import iotbx.shelx.hklf

            # (a congruential generator: numpy.random takes 20 ms to import)
            state, mantissa = 20261224, []
            for i in range(500):
                state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
                mantissa.append((state >> 33) % 199999999 - 99999999 >> (3 * (i % 7)) if i % 5 else (state >> 40) % 1999 - 999)
            mantissa += [0, 1, -1, 5, -5, 99999999, -9999999, 10, 100, 1000, 12345, -12345, 7]
            lines = ["%4d%4d%4d%8.2f%8.2f" % (i % 11 - 5, i % 7 - 3, i % 5 + 1, m / 100.0, abs(m) / 300.0) for i, m in enumerate(mantissa)]
            lines = [line for line in lines if len(line) == 28]
            text = "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"
            reader = iotbx.shelx.hklf.reader(file_object=io.StringIO(text))
            truth = (reader.data().as_numpy_array(), reader.sigmas().as_numpy_array())
            raw = text.encode("latin-1")
            for use_fma in (False, True):
                read = _read_with(function, raw, use_fma)
                if read is not None and np.array_equal(read[1], truth[0]) and np.array_equal(read[2], truth[1]):
                    _hklf_reader = (function, use_fma)
                    break
    return _hklf_reader or None


def read_hklf4(text):
    """(indices (n x 3 int32), Fo^2, sigma) of the lines of an HKLF 4 text of the form `   1   2   3  123.45   12.34` (exactly 28
    characters, or 32 with a batch number after them) up to the line of 0 0 0, made as iotbx makes them (same bits), or None where
    the kernel does not have the function, does not make iotbx's numbers on this machine, or a line is not of that form: iotbx
    reads those."""
    try:
        raw = text.encode("latin-1")
    except UnicodeEncodeError:
        return None
    width = raw.find(b"\n")
    if width not in (28, 32):
        return None
    calibrated = _calibrated()
    if calibrated is None:
        return None
    return _read_with(calibrated[0], raw, calibrated[1], width)
