"""Speed of the dense kernels of a cycle with the BLAS the environment has and with Apple's Accelerate
(step P-0 speed survey).

    env/bin/python scripts/dev/probe_speed_blas.py THREADS [P] [BLOCK]

THREADS sets OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and VECLIB_MAXIMUM_THREADS before anything is loaded.
For a block of BLOCK reflections (default 2048) and P parameters (default 2442; 2506278 has 2442) it times

  - `design.T @ design` in numpy (the product's kernel; numpy calls dsyrk for it);
  - the same product with cblas_dsyrk of Accelerate, through ctypes (macOS only);
  - the Cholesky factorisation and the inverse of a P x P positive definite matrix with scipy's LAPACK
    (the environment's), with Accelerate's LAPACK through ctypes, and scitbx's packed
    `u_transpose_u_cholesky_decomposition_in_place` and `inverse_of_u_transpose_u` (the routines of the
    product's solve and su) for reference.

Prints seconds and GFlop/s (dsyrk makes the P (P + 1) / 2 elements of one triangle, each of R multiply-adds, so R P (P + 1) flops).
"""

from __future__ import annotations

import ctypes
import os
import sys
import time


def best(fn, repeats=3):
    times = []
    for _ in range(repeats):
        started = time.perf_counter()
        fn()
        times.append(time.perf_counter() - started)
    return min(times)


def main(argv):
    threads = int(argv[0])
    p = int(argv[1]) if len(argv) > 1 else 2442
    block = int(argv[2]) if len(argv) > 2 else 2048
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = str(threads)
    import numpy as np
    from scipy.linalg import lapack

    rng = np.random.default_rng(1)
    design = rng.standard_normal((block, p))
    flops = 1.0 * block * p * (p + 1)
    print("threads %d, block %d x P %d (dsyrk %.2f GFlop)" % (threads, block, p, flops / 1e9))
    t = best(lambda: design.T @ design)
    print("numpy design.T @ design (the environment's BLAS)   %.4f s  %6.1f GFlop/s" % (t, flops / t / 1e9))
    reference = design.T @ design

    accelerate = None
    if sys.platform == "darwin":
        try:
            accelerate = ctypes.CDLL("/System/Library/Frameworks/Accelerate.framework/Accelerate")
        except OSError:
            accelerate = None
    if accelerate is not None:
        c_double_p = ctypes.POINTER(ctypes.c_double)
        # void cblas_dsyrk(Order, Uplo, Trans, N, K, alpha, A, lda, beta, C, ldc)
        accelerate.cblas_dsyrk.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                           ctypes.c_double, c_double_p, ctypes.c_int, ctypes.c_double,
                                           c_double_p, ctypes.c_int]
        out = np.zeros((p, p))

        def syrk():
            out[:] = 0.0
            accelerate.cblas_dsyrk(101, 121, 112, p, block, 1.0,
                                   design.ctypes.data_as(c_double_p), p, 1.0,
                                   out.ctypes.data_as(c_double_p), p)
        t = best(syrk)
        upper = np.triu_indices(p)
        diff = np.max(np.abs(out[upper] - reference[upper])) / np.max(np.abs(reference))
        print("Accelerate cblas_dsyrk (AMX)                        %.4f s  %6.1f GFlop/s  (max rel. diff to numpy %.2g)" % (
            t, flops / t / 1e9, diff))

    # a positive definite matrix of the size of the normal matrix
    spd = reference[:p, :p] + np.eye(p) * 1e-3 * np.trace(reference) / p
    n3 = p ** 3
    t = best(lambda: lapack.dpotrf(spd.copy(), lower=0), 2)
    print("scipy dpotrf (Cholesky, %.1f GFlop)                  %.3f s  %6.1f GFlop/s" % (n3 / 3e9, t, n3 / 3 / t / 1e9))
    c, _ = lapack.dpotrf(spd.copy(), lower=0)
    t = best(lambda: lapack.dpotri(c.copy(), lower=0), 2)
    print("scipy dpotri (inverse from the factor, %.1f GFlop)    %.3f s  %6.1f GFlop/s" % (2 * n3 / 3e9, t, 2 * n3 / 3 / t / 1e9))

    if accelerate is not None:
        c_double_p = ctypes.POINTER(ctypes.c_double)
        c_int_p = ctypes.POINTER(ctypes.c_int)
        char = ctypes.c_char_p(b"U")
        n = ctypes.c_int(p)
        info = ctypes.c_int(0)
        f = np.asfortranarray(spd.copy())

        def potrf():
            work = f.copy(order="F")
            accelerate.dpotrf_(char, ctypes.byref(n), work.ctypes.data_as(c_double_p), ctypes.byref(n), ctypes.byref(info))
            return work
        t = best(potrf, 2)
        print("Accelerate dpotrf_                                  %.3f s  %6.1f GFlop/s (info %d)" % (t, n3 / 3 / t / 1e9, info.value))
        factor = potrf()

        def potri():
            work = factor.copy(order="F")
            accelerate.dpotri_(char, ctypes.byref(n), work.ctypes.data_as(c_double_p), ctypes.byref(n), ctypes.byref(info))
            return work
        t = best(potri, 2)
        print("Accelerate dpotri_                                  %.3f s  %6.1f GFlop/s (info %d)" % (t, 2 * n3 / 3 / t / 1e9, info.value))
        inverse = potri()
        ours = lapack.dpotri(c.copy(), lower=0)[0]
        iu = np.triu_indices(p)
        # Fortran order: the upper triangle of `inverse` (column-major) is the upper triangle of the matrix
        print("  inverse, Accelerate against scipy: max rel. diff %.2g" % (
            np.max(np.abs(np.asarray(inverse)[iu] - ours[iu])) / np.max(np.abs(ours))))

    try:
        from scitbx import linalg
        from scitbx.array_family import flex
        packed = flex.double(spd[np.triu_indices(p)])
        work = packed.deep_copy()
        started = time.perf_counter()
        linalg.u_transpose_u_cholesky_decomposition_in_place(work)
        t_chol = time.perf_counter() - started
        print("scitbx packed Cholesky (u_transpose_u_cholesky_decomposition_in_place) %.3f s  %6.1f GFlop/s" % (
            t_chol, n3 / 3 / t_chol / 1e9))
        started = time.perf_counter()
        linalg.inverse_of_u_transpose_u(work)
        t_inv = time.perf_counter() - started
        print("scitbx inverse_of_u_transpose_u                     %.3f s  %6.1f GFlop/s" % (t_inv, 2 * n3 / 3 / t_inv / 1e9))
    except Exception as error:      # noqa: BLE001 - a reference timing only
        print("scitbx Cholesky not timed:", error)


if __name__ == "__main__":
    main(sys.argv[1:])
