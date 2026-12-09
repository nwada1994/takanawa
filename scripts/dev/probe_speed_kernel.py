"""Prototypes of the three heavy kernels of a takanawa cycle (step P-0 speed survey).

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_kernel.py NAME THREADS COMMAND [args]

Run in a folder with NAME.ins and NAME.hkl.  OMP_NUM_THREADS and OPENBLAS_NUM_THREADS are set to THREADS
before numpy is loaded, as `takanawa -tN` does.  The refinement is built once by `job.refine_files`
with L.S. 0 (strict=False), so the model, the reflections and the objective-only pass are those of
the product.  Nothing here is in the product: the variants are copies of the product's
`normal_eqns.data_normal_equations` and of the solve and inversion of scitbx, written to be timed
against it and compared with its result.

Commands
    design      the product's data_normal_equations against a variant that takes the
                yo_grad and yc_grad sums out of the per-reflection Python loop and does them
                for a block in numpy, in the same order of the additions
    gil         linearise(h) of one reflection in 1, 2, 4 and 8 Python threads (does it release the GIL?)
    solve       scitbx's Cholesky solve and inverse of the normal matrix against LAPACK's (scipy)
    fork        data_normal_equations with the blocks shared out over forked processes
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path


def build_refinement(name):
    from takanawa import job
    result = job.refine_files(Path(name + ".ins"), Path(name + ".hkl"), Path(name + ".res"),
                              n_cycles=0, strict=False)
    return result.refinement


def cycle_ls(refinement):
    """A fresh least-squares object with the objective-only pass done, as a cycle's first build."""
    refinement._setup()
    refinement._set_weighting()
    refinement.ls.build_up(objective_only=True)
    return refinement.ls


def design_variant(ls, np, flex, normal_eqns):
    """data_normal_equations with the sums of the right-hand side done for a block in numpy.

    The additions are in the order of the product's loop: the running vector is the first row of an
    accumulate along the rows, so each element is ((acc + r0) + r1) + ...  with the same products."""
    normal_eqns._refuse_unsupported_corrections(ls)
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    indices = ls.observations.fo_sq.indices()
    fo = ls.observations.fo_sq.data().as_numpy_array()
    fc = ls.fc_sq.data().as_numpy_array()
    weights = ls.weights.as_numpy_array()
    n = jac.n_rows
    normal = np.zeros((n, n))
    yo = np.zeros(n)
    yc = np.zeros(n)
    yc2 = yoyc = 0.0
    linearisation = ls.one_h_linearisation
    block_size = normal_eqns.BLOCK_SIZE
    for start in range(0, len(indices), block_size):
        end = min(start + block_size, len(indices))
        design = np.empty((end - start, n))
        for row, index in enumerate(range(start, end)):
            linearisation.linearise(indices[index])
            grad = jac * linearisation.grad_observable
            design[row] = grad.as_numpy_array()
        w = weights[start:end]
        o = fo[start:end]
        c = fc[start:end]
        stacked = np.empty((end - start + 1, n))
        stacked[0] = yo
        np.multiply(design, (w * o)[:, None], out=stacked[1:])
        yo = np.add.accumulate(stacked, axis=0)[-1]
        stacked[0] = yc
        np.multiply(design, (w * c)[:, None], out=stacked[1:])
        yc = np.add.accumulate(stacked, axis=0)[-1]
        for wi, oi, ci in zip(w.tolist(), o.tolist(), c.tolist()):
            yc2 += wi * ci * ci
            yoyc += wi * oi * ci
        sw = np.sqrt(w)
        design *= sw[:, None]
        normal += design.T @ design
    k = ls.scale_factor()
    grad_k = (yo - 2 * k * yc) / yc2
    rhs = k * (yo - k * yc) + grad_k * (yoyc - k * yc2)
    normal *= k * k
    normal += k * (np.outer(yc, grad_k) + np.outer(grad_k, yc))
    normal += yc2 * np.outer(grad_k, grad_k)
    normal /= ls.sum_w_yo_sq()
    rhs /= ls.sum_w_yo_sq()
    return flex.double(normal[np.triu_indices(n)]), flex.double(rhs)


def command_design(ls, np, flex, normal_eqns):
    results = {}
    for label, fn in (("product", normal_eqns.data_normal_equations),
                      ("variant", lambda x: design_variant(x, np, flex, normal_eqns)),
                      ("product", normal_eqns.data_normal_equations),
                      ("variant", lambda x: design_variant(x, np, flex, normal_eqns))):
        started = time.perf_counter()
        packed, rhs = fn(ls)
        seconds = time.perf_counter() - started
        results.setdefault(label, []).append((seconds, packed.as_numpy_array(), rhs.as_numpy_array()))
        print("%-8s %.2f s" % (label, seconds), flush=True)
    a, b = results["product"][0], results["variant"][0]
    print("normal matrix: identical %s, max |diff| %.3g (max |value| %.3g)" % (
        np.array_equal(a[1], b[1]), np.max(np.abs(a[1] - b[1])), np.max(np.abs(a[1]))))
    print("rhs: identical %s, max |diff| %.3g (max |value| %.3g)" % (
        np.array_equal(a[2], b[2]), np.max(np.abs(a[2] - b[2])), np.max(np.abs(a[2]))))


def command_gil(ls, np, flex, normal_eqns):
    import threading
    from smtbx.structure_factors import direct
    indices = ls.observations.fo_sq.indices()
    count = min(len(indices), 6000)

    def work(function, begin, end):
        for i in range(begin, end):
            function.linearise(indices[i])

    for threads in (1, 2, 4, 8):
        functions = [direct.f_calc_modulus_squared(ls.xray_structure) for _ in range(threads)]
        chunk = count // threads
        pool = [threading.Thread(target=work, args=(functions[t], t * chunk, (t + 1) * chunk))
                for t in range(threads)]
        started = time.perf_counter()
        for t in pool:
            t.start()
        for t in pool:
            t.join()
        seconds = time.perf_counter() - started
        print("%d thread(s): %d reflections in %.3f s (%.1f us per reflection of wall time)" % (
            threads, chunk * threads, seconds, 1e6 * seconds / (chunk * threads)), flush=True)


def unpack(packed, n, np):
    dense = np.zeros((n, n))
    dense[np.triu_indices(n)] = packed
    return dense + np.triu(dense, 1).T


def command_solve(ls, np, flex, normal_eqns):
    """The inverse of the damped normal matrix from scitbx's packed routine and from LAPACK's dpotri, made from
    the same Cholesky factor, and the step of scitbx against LAPACK's dpotrs."""
    from scipy.linalg import lapack
    from scitbx import linalg
    ls.build_up()
    n = ls.n_parameters
    print("P = %d" % n, flush=True)
    packed = ls.normal_matrix_packed_u()
    packed.matrix_packed_u_diagonal_add_in_place(0.7 / 1000 * packed.matrix_packed_u_diagonal())
    dense = unpack(packed.as_numpy_array(), n, np)
    rhs = ls.opposite_of_gradient().as_numpy_array()
    started = time.perf_counter()
    ls.solve()
    t_solve = time.perf_counter() - started
    step = ls.step().as_numpy_array()
    factor = ls.step_equations().cholesky_factor_packed_u()
    started = time.perf_counter()
    inverse_scitbx = linalg.inverse_of_u_transpose_u(factor)
    t_inverse = time.perf_counter() - started
    print("scitbx: solve %.2f s, inverse %.2f s" % (t_solve, t_inverse), flush=True)
    iu = np.triu_indices(n)
    u = np.zeros((n, n))
    u[iu] = factor.as_numpy_array()
    started = time.perf_counter()
    inv, info = lapack.dpotri(u, lower=0)
    t_dpotri = time.perf_counter() - started
    print("LAPACK dpotri from the same factor: %.3f s (info %d)" % (t_dpotri, info), flush=True)
    a = inverse_scitbx.as_numpy_array()
    b = inv[iu]
    diag = np.sqrt(np.diag(inv))
    scale = (diag[iu[0]] * diag[iu[1]])
    print("inverse: max |diff| / max |value| = %.3g; max |diff_ij| / sqrt(inv_ii inv_jj) = %.3g; diagonal: max relative diff %.3g" % (
        np.max(np.abs(a - b)) / np.max(np.abs(a)), np.max(np.abs(a - b) / scale),
        np.max(np.abs(np.diag(inv) - a[np.cumsum(np.concatenate(([0], np.arange(n, 1, -1))))]) / np.diag(inv))))
    c, info = lapack.dpotrf(dense, lower=0)
    x, info2 = lapack.dpotrs(c, rhs.reshape(-1, 1), lower=0)
    print("step, LAPACK against scitbx: max |diff| %.3g of max |step| %.3g (relative %.3g)" % (
        np.max(np.abs(x.ravel() - step)), np.max(np.abs(step)), np.max(np.abs(x.ravel() - step)) / np.max(np.abs(step))))


def command_fork(ls, np, flex, normal_eqns, workers):
    import mmap
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    indices = ls.observations.fo_sq.indices()
    fo = ls.observations.fo_sq.data().as_numpy_array()
    fc = ls.fc_sq.data().as_numpy_array()
    weights = ls.weights.as_numpy_array()
    n = jac.n_rows
    block_size = normal_eqns.BLOCK_SIZE
    blocks = list(range(0, len(indices), block_size))
    # contiguous runs of blocks, one run per worker
    runs = [blocks[w * len(blocks) // workers:(w + 1) * len(blocks) // workers] for w in range(workers)]
    size = (n * n + 2 * n + 2) * 8
    maps = [mmap.mmap(-1, size) for _ in range(workers)]
    # the parent has used BLAS (and its OpenMP threads) before it forks
    warm = np.ones((512, 512))
    warm.T @ warm
    started = time.perf_counter()
    pids = []
    for w in range(workers):
        pid = os.fork()
        if pid == 0:
            try:
                try:
                    import ctypes
                    lib = ctypes.CDLL(os.path.join(sys.prefix, "lib", "libopenblas.0.dylib"))
                    lib.openblas_set_num_threads(1)
                except OSError:
                    pass
                part = np.frombuffer(maps[w], dtype=np.float64, count=n * n + 2 * n + 2)
                normal = part[:n * n].reshape(n, n)
                yo, yc = part[n * n:n * n + n], part[n * n + n:n * n + 2 * n]
                sums = part[n * n + 2 * n:]
                linearisation = ls.one_h_linearisation
                yc2 = yoyc = 0.0
                for start in runs[w]:
                    end = min(start + block_size, len(indices))
                    design = np.empty((end - start, n))
                    for row, index in enumerate(range(start, end)):
                        linearisation.linearise(indices[index])
                        design[row] = (jac * linearisation.grad_observable).as_numpy_array()
                    wt, o, c = weights[start:end], fo[start:end], fc[start:end]
                    # the sums of the right-hand side in the order of the product's loop, within the run
                    stacked = np.empty((end - start + 1, n))
                    stacked[0] = yo
                    np.multiply(design, (wt * o)[:, None], out=stacked[1:])
                    yo[:] = np.add.accumulate(stacked, axis=0)[-1]
                    stacked[0] = yc
                    np.multiply(design, (wt * c)[:, None], out=stacked[1:])
                    yc[:] = np.add.accumulate(stacked, axis=0)[-1]
                    for wi, oi, ci in zip(wt.tolist(), o.tolist(), c.tolist()):
                        yc2 += wi * ci * ci
                        yoyc += wi * oi * ci
                    design *= np.sqrt(wt)[:, None]
                    normal += design.T @ design
                sums[0], sums[1] = yc2, yoyc
            finally:
                os._exit(0)
        pids.append(pid)
    for pid in pids:
        os.waitpid(pid, 0)
    t_children = time.perf_counter() - started
    normal = np.zeros((n, n))
    yo = np.zeros(n)
    yc = np.zeros(n)
    yc2 = yoyc = 0.0
    for w in range(workers):
        part = np.frombuffer(maps[w], dtype=np.float64, count=n * n + 2 * n + 2)
        normal += part[:n * n].reshape(n, n)
        yo += part[n * n:n * n + n]
        yc += part[n * n + n:n * n + 2 * n]
        yc2 += part[n * n + 2 * n]
        yoyc += part[n * n + 2 * n + 1]
    t_total = time.perf_counter() - started
    print("fork x%d: children %.2f s, with the sums %.2f s" % (workers, t_children, t_total), flush=True)
    k = ls.scale_factor()
    grad_k = (yo - 2 * k * yc) / yc2
    rhs = k * (yo - k * yc) + grad_k * (yoyc - k * yc2)
    normal *= k * k
    normal += k * (np.outer(yc, grad_k) + np.outer(grad_k, yc))
    normal += yc2 * np.outer(grad_k, grad_k)
    normal /= ls.sum_w_yo_sq()
    rhs /= ls.sum_w_yo_sq()
    reference_packed, reference_rhs = normal_eqns.data_normal_equations(ls)
    a = reference_packed.as_numpy_array()
    b = normal[np.triu_indices(n)]
    print("normal matrix: max |diff| %.3g (max |value| %.3g); rhs max |diff| %.3g (max |value| %.3g)" % (
        np.max(np.abs(a - b)), np.max(np.abs(a)),
        np.max(np.abs(reference_rhs.as_numpy_array() - rhs)), np.max(np.abs(rhs))))


def main(argv):
    name, threads, command = argv[0], int(argv[1]), argv[2]
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[var] = str(threads)
    import numpy as np
    from cctbx.array_family import flex
    from takanawa import normal_eqns
    import smtbx_refinement_least_squares_ext as ext
    ext.build_normal_equations.available_threads = threads
    started = time.perf_counter()
    refinement = build_refinement(name)
    print("refinement built in %.1f s" % (time.perf_counter() - started), flush=True)
    ls = cycle_ls(refinement)
    print("reflections %d, independent parameters %d" % (
        ls.observations.fo_sq.size(), ls.reparametrisation.n_independents), flush=True)
    if command == "design":
        command_design(ls, np, flex, normal_eqns)
    elif command == "gil":
        command_gil(ls, np, flex, normal_eqns)
    elif command == "solve":
        command_solve(ls, np, flex, normal_eqns)
    elif command == "fork":
        command_fork(ls, np, flex, normal_eqns, int(argv[3]) if len(argv) > 3 else threads)
    else:
        raise SystemExit("unknown command " + command)


if __name__ == "__main__":
    main(sys.argv[1:])
