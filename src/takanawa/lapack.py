"""Cholesky factor, solution and inverse of the normal matrix by LAPACK (blas.py).

scitbx's own C++ does them on a packed triangle without BLAS, in one thread.  Without the C++ kernel or a LAPACK in the
process, `factorise` gives None and the caller keeps scitbx's route.
"""

from __future__ import annotations

import contextlib
import ctypes

import numpy as np
from scitbx.array_family import flex

from . import blas, fp32, native_rows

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
        with fp32.timed("solution (C)"):
            return self._solve(right_hand_side)

    def _solve(self, right_hand_side):
        x = np.array(right_hand_side.as_numpy_array(), dtype=float)
        n, one, info = ctypes.c_int(self.n), ctypes.c_int(1), ctypes.c_int(0)
        functions()[1](b"L", ctypes.byref(n), ctypes.byref(one), _pointer(self.dense), ctypes.byref(n), _pointer(x),
                       ctypes.byref(n), ctypes.byref(info))
        return flex.double(x)

    def inverse(self):
        with fp32.timed("inverse (I)"):
            return self._make_inverse()

    def _make_inverse(self):
        """A new flex.double: the packed upper triangle of A^-1 (made once; the factor is overwritten by it)."""
        if self._inverse is None:
            n, info = ctypes.c_int(self.n), ctypes.c_int(0)
            with _threads(self.n):
                functions()[2](b"L", ctypes.byref(n), _pointer(self.dense), ctypes.byref(n), ctypes.byref(info))
            self._inverse = np.empty(self.n * (self.n + 1) // 2)
            native_rows.LIB.tk_pack(self.n, self.dense.ctypes.data, self._inverse.ctypes.data)
            self.dense = None
        return flex.double(self._inverse)


def factorise(packed, n, final=False):
    with fp32.timed("Cholesky factor (C)"):
        return _factorise(packed, n, final)


def _factorise(packed, n, final=False):
    """The Factor of the packed matrix of order n, or None (no library, a small matrix, or one that is not positive
    definite: scitbx then says so itself).  `final`: the matrix of the final su (TAKANAWA_FP32 `final64`)."""
    single = fp32.on("C", final) or fp32.on("I", final)
    if n < (2 if single else MIN_ORDER) or native_rows.LIB is None or functions() is None:     # (a study takes small matrices too)
        return None
    if single:
        mixed = MixedFactor.make(packed, n, fp32.on("C", final), fp32.on("I", final), final)
        if mixed is not None:
            return mixed
    source = packed.as_numpy_array()
    dense = np.empty((n, n))
    native_rows.LIB.tk_unpack(n, source.ctypes.data, dense.ctypes.data)
    order, info = ctypes.c_int(n), ctypes.c_int(0)
    with _threads(n):
        functions()[0](b"L", ctypes.byref(order), _pointer(dense), ctypes.byref(order), ctypes.byref(info))
    return Factor(dense) if info.value == 0 else None


# ---- single precision (docs/findings/fp32.md) ----

MAX_REFINEMENTS = 10
REFINED_TO = 1e-10      # a refined solution that moved by less than this (relative) at its last step is taken as it is
INVERSE_REFINEMENTS = 4
INVERSE_RESIDUAL = 0.5  # a single precision inverse with max |I - S X| above this is not refined: double takes over


def functions32():
    """(spotrf, spotrs, spotri) or None."""
    found = tuple(blas.function(name + "_", name) for name in ("spotrf", "spotrs", "spotri"))
    return None if None in found else found


class MixedFactor:
    """The Cholesky factor and the inverse of a normal matrix in single precision where the switch says so.

    The matrix is scaled to a unit diagonal, D^-1 A D^-1 = S (D the square roots of the diagonal), and S is factorised
    as float32.  The solution (`solve`) and the inverse (`inverse`) are each made from this factor or from the double
    factor of the unscaled matrix (`Factor`, made when it is asked for), as the switch of each says.  With refinement
    the solution is improved by residuals in double (a few steps of x += S^-1 r with the single factor) and the inverse
    by Newton-Schulz steps in double; if the single factor does not carry that, double takes over, and the log says so.
    """

    def __init__(self, packed, n, single_solve, single_inverse, refine_solution, refine_inverse):
        self.n, self.single_solve, self.single_inverse = n, single_solve, single_inverse
        self.refine_solution, self.refine_inverse = refine_solution, refine_inverse
        self.packed = packed.deep_copy()
        self.dinv = None
        self.dense32 = None
        self._double = None             # Factor of the unscaled matrix
        self._inverse = None
        self.diagnose = bool(fp32.settings()[1])

    @classmethod
    def make(cls, packed, n, single_solve, single_inverse, final):
        names = fp32.parts()
        d = np.asarray(packed.matrix_packed_u_diagonal(), dtype=float)
        if not (np.all(np.isfinite(d)) and np.all(d > 0)):
            return None
        self = cls(packed, n, single_solve, single_inverse, "Cr" in names, "Ir" in names)
        self.dinv = 1.0 / np.sqrt(d)
        if not single_solve and self._double_factor() is None:
            return None             # the solution is the double one, which says what it always said
        return self if self._single_factor() else None      # None: the caller takes the double factor

    def _single_factor(self):
        """spotrf of the scaled matrix; False (and a line of the log) when it is not positive definite in float32."""
        n = self.n
        dense = np.empty((n, n), dtype=np.float32)
        native_rows.LIB.tk_scale_unpack32(n, self.packed.as_numpy_array().ctypes.data, self.dinv.ctypes.data,
                                          dense.ctypes.data)
        order, info = ctypes.c_int(n), ctypes.c_int(0)
        with _threads(n):
            functions32()[0](b"L", ctypes.byref(order), _pointer(dense), ctypes.byref(order), ctypes.byref(info))
        if info.value != 0:
            fp32.log("spotrf failed", n=n, info=info.value)
            return False
        self.dense32 = dense
        return True

    def _double_factor(self):
        """The Factor of the unscaled matrix in double (made when it is first asked for), or None."""
        if self._double is None:
            n = self.n
            dense = np.empty((n, n))
            native_rows.LIB.tk_unpack(n, self.packed.as_numpy_array().ctypes.data, dense.ctypes.data)
            order, info = ctypes.c_int(n), ctypes.c_int(0)
            with _threads(n):
                functions()[0](b"L", ctypes.byref(order), _pointer(dense), ctypes.byref(order), ctypes.byref(info))
            if info.value != 0:
                return None
            self._double = Factor(dense)
        return self._double

    def _need_double(self):
        factor = self._double_factor()
        if factor is None:
            # single precision took the matrix and double does not: the failure that scitbx's own factorisation raises
            raise RuntimeError("cholesky.failure: the matrix is not positive definite in double precision")
        return factor

    # the solution

    def _solve32(self, b):
        """S^-1 D^-1 b scaled back, from the float32 factor: x = D^-1 S^-1 (D^-1 b)."""
        y = np.ascontiguousarray(b * self.dinv, dtype=np.float32)
        n, one, info = ctypes.c_int(self.n), ctypes.c_int(1), ctypes.c_int(0)
        functions32()[1](b"L", ctypes.byref(n), ctypes.byref(one), _pointer(self.dense32), ctypes.byref(n),
                         _pointer(y), ctypes.byref(n), ctypes.byref(info))
        return y.astype(float) * self.dinv

    def _multiply(self, x):
        """A x in double from the packed matrix."""
        y = np.empty(self.n)
        blas.dspmv()(101, 121, self.n, 1.0, self.packed.as_numpy_array().ctypes.data, x.ctypes.data, 1, 0.0,
                     y.ctypes.data, 1)
        return y

    def solve(self, right_hand_side):
        with fp32.timed("solution (C)"):
            return self._solve(right_hand_side)

    def _solve(self, right_hand_side):
        if not self.single_solve:
            return self._need_double()._solve(right_hand_side)
        b = np.array(right_hand_side.as_numpy_array(), dtype=float)
        x = self._solve32(b)
        if not self.refine_solution:
            if self.diagnose:
                self._log_solution(b, [x], None)
            return flex.double(x)
        steps, history = [x.copy()], []
        previous = np.inf
        for _ in range(MAX_REFINEMENTS):
            d = self._solve32(b - self._multiply(x))
            x = x + d
            size = float(np.max(np.abs(x)))
            moved = float(np.max(np.abs(d))) / size if size > 0 else 0.0
            history.append(moved)
            steps.append(x.copy())
            if moved <= 4e-16 or (len(history) > 1 and moved > 0.5 * previous):
                break
            previous = moved
        if history[-1] > REFINED_TO:
            self._log_solution(b, steps, history, fallback=True)
            return self._need_double()._solve(right_hand_side)
        self._log_solution(b, steps, history)
        return flex.double(x)

    def _log_solution(self, b, steps, history, fallback=False):
        if not fp32.settings()[1]:
            return
        reference = None
        if self.diagnose and self._double_factor() is not None:
            reference = np.array(self._double_factor()._solve(flex.double(b)).as_numpy_array())
        top = float(np.max(np.abs(reference))) if reference is not None else None
        fp32.log("solution", n=self.n, refinement=history, fallback=fallback,
                 against_double=None if reference is None else
                 [float(np.max(np.abs(x - reference))) / top for x in steps])

    # the inverse

    def inverse(self):
        with fp32.timed("inverse (I)"):
            return self._make_inverse()

    def _make_inverse(self):
        """A new flex.double: the packed upper triangle of A^-1."""
        if not self.single_inverse:
            return self._need_double()._make_inverse()
        if self._inverse is None:
            n, info = ctypes.c_int(self.n), ctypes.c_int(0)
            dense = self.dense32.copy() if self.diagnose else self.dense32
            with _threads(self.n):
                functions32()[2](b"L", ctypes.byref(n), _pointer(dense), ctypes.byref(n), ctypes.byref(info))
            self._inverse = None
            if info.value == 0:
                self._inverse = self._finish_inverse(dense)
            if self._inverse is None:
                if info.value != 0:
                    fp32.log("spotri failed", n=self.n, info=info.value)
                return self._need_double()._make_inverse()
            self.dense32 = None
        return flex.double(self._inverse)

    def _finish_inverse(self, dense):
        """The packed inverse from spotri's float32 result `dense` (scaled), refined in double if asked, or None."""
        n = self.n
        packed = np.empty(n * (n + 1) // 2)
        if not self.refine_inverse:
            native_rows.LIB.tk_pack_unscale32(n, dense.ctypes.data, self.dinv.ctypes.data, packed.ctypes.data)
            return packed
        scaled = np.empty((n, n))
        native_rows.LIB.tk_scale_unpack64(n, self.packed.as_numpy_array().ctypes.data, self.dinv.ctypes.data,
                                          scaled.ctypes.data, 1)
        x = np.triu(dense).astype(float)
        x = x + np.triu(x, 1).T
        history = []
        for _ in range(INVERSE_REFINEMENTS):
            residual = np.eye(n) - scaled @ x
            size = float(np.max(np.abs(residual)))
            history.append(size)
            if size > INVERSE_RESIDUAL or (len(history) > 1 and size > 0.5 * history[-2]):
                break
            x = x + x @ residual
            x = 0.5 * (x + x.T)
        else:
            history.append(float(np.max(np.abs(np.eye(n) - scaled @ x))))
        fp32.log("inverse", n=n, residuals=history)
        if history[0] > INVERSE_RESIDUAL or history[-1] > 1e-9:
            return None
        native_rows.LIB.tk_pack_unscale64(n, np.ascontiguousarray(x).ctypes.data, self.dinv.ctypes.data,
                                          packed.ctypes.data)
        return packed
