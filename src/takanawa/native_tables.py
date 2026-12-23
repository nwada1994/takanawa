"""The C++ kernel's functions for the tables of a cycle (cycle_tables.py), declared apart from native_rows.py.

They read the covariance matrix as a packed upper triangle by rows (a numpy array of n (n + 1) / 2 doubles), so that the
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
                large.argtypes = [_I, _P, _D, _P, _D, _I, _I, _P, _P, _P]
                large.restype = _I
                product.argtypes = [_I, _P, _D, _P, _P]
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


def large_correlations(packed, n, factor, inverse, limit, inclusive, capacity=4096):
    """(first, second, value) of the pairs i < j whose correlation ((a_ij factor) inverse_i) inverse_j has |c| > limit (or >= with
    `inclusive`), in the order of the rows: the elements of numpy's `corr` that its mask keeps above the diagonal, in the same
    bits (the same two products)."""
    large = _functions()[0]
    packed = np.ascontiguousarray(packed, dtype=float)
    inverse = np.ascontiguousarray(inverse, dtype=float)
    while True:
        first = np.empty(capacity, dtype=np.int32)
        second = np.empty(capacity, dtype=np.int32)
        value = np.empty(capacity, dtype=float)
        count = large(n, packed.ctypes.data, factor, inverse.ctypes.data, limit, int(inclusive), capacity,
                      first.ctypes.data, second.ctypes.data, value.ctypes.data)
        if count <= capacity:
            return first[:count].astype(np.int64), second[:count].astype(np.int64), value[:count]
        capacity = count


def symmetric_product(packed, n, factor, x):
    """A x for the symmetric matrix A of the packed triangle, scaled by `factor`."""
    product = _functions()[1]
    packed = np.ascontiguousarray(packed, dtype=float)
    x = np.ascontiguousarray(x, dtype=float)
    y = np.empty(n)
    product(n, packed.ctypes.data, factor, x.ctypes.data, y.ctypes.data)
    return y
