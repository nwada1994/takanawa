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


CHUNK = 1 << 20     # the elements of a packed triangle that are copied at a time (8 MB)


def _row_chunks(n):
    """(first row, end row, elements) of pieces of the packed upper triangle by rows, CHUNK elements or one row."""
    row = 0
    while row < n:
        end, count = row, 0
        while end < n and (not count or count + n - end <= CHUNK):
            count += n - end
            end += 1
        yield row, end, count
        row = end


def unpack_upper(packed, n, dense):
    """The upper triangle of the row-major n x n array `dense` from the packed triangle (a flex.double), a piece at a time: no
    numpy copy of all of it is held besides `dense` (the whole at once needs one)."""
    start = 0
    for first, end, count in _row_chunks(n):
        piece = np.frombuffer(packed.slice_to_byte_str(start, start + count), dtype=float)     # (one copy of the piece)
        native_rows.LIB.tk_unpack_rows(n, first, end, piece.ctypes.data, dense.ctypes.data)
        start += count


def pack_upper(dense, n):
    """The upper triangle of the row-major n x n array `dense` as a packed flex.double by rows, a piece at a time."""
    packed = flex.double()
    packed.reserve(n * (n + 1) // 2)
    for first, end, count in _row_chunks(n):
        piece = np.empty(count)
        native_rows.LIB.tk_pack_rows(n, first, end, dense.ctypes.data, piece.ctypes.data)
        packed.extend(flex.double(piece))
    return packed


class Factor:
    """The factor of A = U^T U (A a packed upper triangle by rows, a flex.double).  The row-major upper triangle is
    LAPACK's column-major lower one."""

    def __init__(self, dense):
        self.dense, self.n = dense, dense.shape[0]
        self._inverse = None
        self._taken = False

    def solve(self, right_hand_side):
        x = np.array(right_hand_side.as_numpy_array(), dtype=float)
        n, one, info = ctypes.c_int(self.n), ctypes.c_int(1), ctypes.c_int(0)
        functions()[1](b"L", ctypes.byref(n), ctypes.byref(one), _pointer(self.dense), ctypes.byref(n), _pointer(x),
                       ctypes.byref(n), ctypes.byref(info))
        return flex.double(x)

    @property
    def taken(self):
        """Whether the inverse was handed over (`inverse(take=True)`): this factor has no other."""
        return self._taken

    def inverse(self, take=False):
        """A new flex.double: the packed upper triangle of A^-1 (made once; the factor is overwritten by it, and given back to
        the system when the inverse is packed).  `take` hands over the matrix that is kept, without the copy (a matrix of 6600
        parameters is 175 MB): for the caller that is the last to ask for it; a call after it raises."""
        if self._taken:
            raise RuntimeError("the inverse of the factor was handed over")
        if self._inverse is None:
            n, info = ctypes.c_int(self.n), ctypes.c_int(0)
            with _threads(self.n):
                functions()[2](b"L", ctypes.byref(n), _pointer(self.dense), ctypes.byref(n), ctypes.byref(info))
            self._inverse = pack_upper(self.dense, self.n)
            self.dense = None
        if take:
            self._taken, inverse, self._inverse = True, self._inverse, None
            return inverse
        return self._inverse.deep_copy()


def factorise(packed, n):
    """The Factor of the packed matrix of order n, or None (no library, a small matrix, or one that is not positive
    definite: scitbx then says so itself)."""
    if n < MIN_ORDER or native_rows.LIB is None or functions() is None:
        return None
    dense = np.empty((n, n))
    unpack_upper(packed, n, dense)
    order, info = ctypes.c_int(n), ctypes.c_int(0)
    with _threads(n):
        functions()[0](b"L", ctypes.byref(order), _pointer(dense), ctypes.byref(order), ctypes.byref(info))
    return Factor(dense) if info.value == 0 else None
