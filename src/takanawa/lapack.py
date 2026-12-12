"""Cholesky factor, solution and inverse of the normal matrix by the LAPACK of the OpenBLAS that numpy has loaded.

scitbx's own C++ does them on a packed triangle without BLAS, in one thread.  The LAPACK functions are taken with
ctypes from the library that is already in the process (scipy.linalg would take 0.1 s to import).  Without the C++
kernel or the library, `factorise` gives None and the caller keeps scitbx's route.
"""

from __future__ import annotations

import contextlib
import ctypes
import os

import numpy as np
from scitbx.array_family import flex

from . import fork_blocks, native_rows

MIN_ORDER = 100         # below this scitbx takes less than 0.1 ms
ONE_THREAD_ORDER = 800  # below this OpenBLAS is faster with one thread than with more
_functions = _syrk = None


def cblas_dsyrk():
    """cblas_dsyrk of the loaded OpenBLAS, or None."""
    global _syrk
    if _syrk is None:
        _syrk = ()
        paths = fork_blocks.openblas_libraries()
        if os.environ.get("TAKANAWA_SYRK") == "accelerate":     # PROTOTYPE: a measurement, not for the product (D-128)
            paths = ["/System/Library/Frameworks/Accelerate.framework/Accelerate"]
        for path in paths:
            try:
                function = ctypes.CDLL(path).cblas_dsyrk
            except (OSError, AttributeError):
                continue
            number, pointer = ctypes.c_int, ctypes.c_void_p
            function.argtypes = [number] * 5 + [ctypes.c_double, pointer, number, ctypes.c_double, pointer, number]
            function.restype = None
            _syrk = function
            break
    return _syrk or None


def _threads(n):
    return native_rows.one_blas_thread() if n < ONE_THREAD_ORDER else contextlib.nullcontext()


def functions():
    """(dpotrf, dpotrs, dpotri) or None."""
    global _functions
    if _functions is None:
        _functions = ()
        for path in fork_blocks.openblas_libraries():
            try:
                lib = ctypes.CDLL(path)
                found = lib.dpotrf_, lib.dpotrs_, lib.dpotri_
            except (OSError, AttributeError):
                continue
            for function in found:
                function.restype = None
            _functions = found
            break
    return _functions or None


class Factor:
    """The factor of A = U^T U (A a packed upper triangle by rows, a flex.double).  The row-major upper triangle is
    LAPACK's column-major lower one."""

    def __init__(self, dense):
        self.dense, self.n = dense, dense.shape[0]
        self._inverse = None

    def solve(self, right_hand_side):
        x = np.array(right_hand_side.as_numpy_array(), dtype=float)
        n, one, info = ctypes.c_int(self.n), ctypes.c_int(1), ctypes.c_int(0)
        functions()[1](b"L", ctypes.byref(n), ctypes.byref(one), ctypes.c_void_p(self.dense.ctypes.data), ctypes.byref(n),
                       ctypes.c_void_p(x.ctypes.data), ctypes.byref(n), ctypes.byref(info))
        return flex.double(x)

    def inverse(self):
        """A new flex.double: the packed upper triangle of A^-1 (made once; the factor is overwritten by it)."""
        if self._inverse is None:
            n, info = ctypes.c_int(self.n), ctypes.c_int(0)
            with _threads(self.n):
                functions()[2](b"L", ctypes.byref(n), ctypes.c_void_p(self.dense.ctypes.data), ctypes.byref(n),
                               ctypes.byref(info))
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
        functions()[0](b"L", ctypes.byref(order), ctypes.c_void_p(dense.ctypes.data), ctypes.byref(order),
                       ctypes.byref(info))
    return Factor(dense) if info.value == 0 else None
