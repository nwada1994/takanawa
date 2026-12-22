"""Cholesky factor, solution and inverse of the normal matrix by LAPACK (blas.py).

scitbx's own C++ does them on a packed triangle without BLAS, in one thread.  Without the C++ kernel or a LAPACK in the
process, `factorise` gives None and the caller keeps scitbx's route.
"""

from __future__ import annotations

import contextlib
import ctypes

import numpy as np
from scitbx.array_family import flex

from . import blas, native_rows

MIN_ORDER = 100         # below this scitbx takes less than 0.1 ms
ONE_THREAD_ORDER = 800  # below this the BLAS is faster with one thread than with more


def functions():
    """(dpotrf, dpotrs, dpotri) or None."""
    found = tuple(blas.function(name + "_", name) for name in ("dpotrf", "dpotrs", "dpotri"))
    return None if None in found else found


def _threads(n):
    return blas.threads(1) if n < ONE_THREAD_ORDER else contextlib.nullcontext()


def _pointer(array):
    return ctypes.c_void_p(array.ctypes.data)


class Factor:
    """The factor of A = U^T U (A a packed upper triangle by rows, a flex.double).  The row-major upper triangle is
    LAPACK's column-major lower one."""

    def __init__(self, dense):
        self.dense, self.n = dense, dense.shape[0]
        self._inverse = None

    def solve(self, right_hand_side):
        x = np.array(right_hand_side.as_numpy_array(), dtype=float)
        n, one, info = ctypes.c_int(self.n), ctypes.c_int(1), ctypes.c_int(0)
        functions()[1](b"L", ctypes.byref(n), ctypes.byref(one), _pointer(self.dense), ctypes.byref(n), _pointer(x),
                       ctypes.byref(n), ctypes.byref(info))
        return flex.double(x)

    def inverse(self):
        """A new flex.double: the packed upper triangle of A^-1 (made once; the factor is overwritten by it)."""
        if self._inverse is None:
            n, info = ctypes.c_int(self.n), ctypes.c_int(0)
            with _threads(self.n):
                functions()[2](b"L", ctypes.byref(n), _pointer(self.dense), ctypes.byref(n), ctypes.byref(info))
            self._inverse = np.empty(self.n * (self.n + 1) // 2)
            native_rows.LIB.tk_pack(self.n, self.dense.ctypes.data, self._inverse.ctypes.data)
            self.dense = None
        return flex.double(self._inverse)


def factorise(packed, n):
    """The Factor of the packed matrix of order n, or None (no library, a small matrix, or one that is not positive
    definite: scitbx then says so itself)."""
    if n < MIN_ORDER or native_rows.LIB is None or functions() is None:
        return None
    source = packed.as_numpy_array()
    dense = np.empty((n, n))
    native_rows.LIB.tk_unpack(n, source.ctypes.data, dense.ctypes.data)
    order, info = ctypes.c_int(n), ctypes.c_int(0)
    with _threads(n):
        functions()[0](b"L", ctypes.byref(order), _pointer(dense), ctypes.byref(order), ctypes.byref(info))
    return Factor(dense) if info.value == 0 else None
