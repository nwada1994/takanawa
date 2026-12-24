"""The matrix of the final su on the GPU (docs/findings/gpu.md, "The matrix of the final su on the card"): the products that the card
can make for it, and the su that come out.

Run on a machine with an NVIDIA GPU, with the project Python and PYTHONPATH=src:

    probe_gpu_su.py product [--ptx FILE] --p 2442 6611 --n 2048        # time and error of the kernels of product.ptx on rows of random numbers
    probe_gpu_su.py cpu --p 2442 6611 --n 2048                          # the CPU's products of a block for the matrix of the final su (not in the product)
    probe_gpu_su.py worker CASE_DIR LS DESTINATION                      # one refinement (the work of `su`); env TK_PROBE_PTX = a PTX file
    probe_gpu_su.py su CASE_DIR... --ls 0 --out DIR [--ptx FILE]        # the su and the values of the card's run against the double run

`product` makes rows with correlated columns (a column that is another column and a little noise: the matrix has a small
eigenvalue, which is where the error of the product is multiplied) and compares each kernel with the double product of the same float
rows: the largest |error| / sqrt(d_i d_j), and the error of the sum a_i - a_j of a pair of columns that differ by 1e-3.  `su` runs each
case twice in a process of its own, with TAKANAWA_DOUBLE=1 (kept in DIR/double: it does not depend on the kernel) and with
TAKANAWA_GPU=always (the card makes the cycles and the matrix of the final su), and compares the su (relative, largest over the
parameters), the values (in su) and the largest D_i (A^-1)_ii of the matrix (D_i: the larger of A_ii and the diagonal before the scale factor was
taken out: `Refinement.final_diagonal`), which is the guard of `single.MAX_FINAL_VIF`.
Nothing of CCDC's data is written out (the tables of a run go to DIR, which is not in git).
"""

from __future__ import annotations

import argparse
import ctypes
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def correlated_rows(n, p, seed=1, noise=1e-3):
    """n x p float32 rows: independent columns, except that column 1 is column 0 plus `noise` of its own size (the pair has a
    correlation of 1 - noise^2 / 2), and the last is the sum of two others plus noise."""
    rng = np.random.default_rng(seed)
    rows = rng.standard_normal((n, p))
    rows[:, 1] = rows[:, 0] + noise * rng.standard_normal(n)
    if p > 4:
        rows[:, -1] = rows[:, 2] + rows[:, 3] + noise * rng.standard_normal(n)
    return rows.astype(np.float32)


def command_product(args):
    from takanawa import gpu
    from probe_gpu_product import reference_product, timed_stream, upper_error      # noqa: E402 (the same folder)
    if args.ptx:
        gpu.PTX = Path(args.ptx)
    dev = gpu.device()
    print("device:", dev.info)
    print("%6s %5s %-8s %9s %8s %10s %10s %12s" % ("p", "n", "kernel", "ms", "TFLOPS", "max err", "pair err", "VRAM MiB"))
    for p in args.p:
        n = args.n
        for kept in list(dev.products):
            kept.close()
        rows = correlated_rows(n, p, noise=args.noise)
        reference = reference_product(rows)
        product = gpu.product(p, n)
        slot = product.take()
        slot.host[:n] = rows
        free0, _ = dev.memory()
        for exact in (False, True):
            slot.host[:n] = rows            # (`finish` brings D back through the memory of a slot: the rows are put there again)
            product.start()
            product.add(slot, n, exact=exact)
            out = np.empty((p, p))
            product.finish(out)
            error = upper_error(out, reference)[1]
            # the combination of the pair of columns 0 and 1 that is small: A00 - 2 A01 + A11, against the exact one
            pair = abs((out[0, 0] - 2 * out[0, 1] + out[1, 1]) / (reference[0, 0] - 2 * reference[0, 1] + reference[1, 1]) - 1)

            def launch(exact=exact):
                d = product.device
                d.launch(d.product_exact if exact else d.product, product.grid, (d.threads, 1, 1),
                         [gpu._dev_ptr(slot.pointer), gpu._dev_ptr(product.d_pointer), gpu._c_int(n), gpu._c_int(p)], d.compute_stream)
            launch(exact)
            dev.synchronize()
            milliseconds = timed_stream(dev, dev.compute_stream, launch, args.reps)
            print("%6d %5d %-8s %9.3f %8.2f %10.2e %10.2e %12.0f" % (
                p, n, "exact" if exact else "cycle", milliseconds, n * p * p / milliseconds / 1e9, error, pair,
                (free0 - dev.memory()[0]) / 2 ** 20), flush=True)
    gpu.release()


def command_cpu(args):
    """The time of the CPU's product of one block of `n` rows (one BLAS thread, as each thread of a run makes one), for the matrix of
    the final su: `dsyrk` of the double rows (what the final su is), `ssyrk` of the float rows as the cycles have it, and `ssyrk` of
    slabs of k float rows, each added to the double sum (the short chains of the card, on the CPU).  Nothing of this is in the product."""
    import time
    from takanawa import blas, native_rows
    lib = native_rows.LIB
    print("%6s %5s %-22s %9s %9s %12s" % ("p", "n", "product", "ms", "x dsyrk", "max err"))
    for p in args.p:
        n = args.n
        rows = correlated_rows(n, p, noise=args.noise)
        rows64 = rows.astype(np.float64)
        reference = np.zeros(p * (p + 1) // 2)
        out64 = np.empty((p, p))

        def dsyrk():
            blas.dsyrk()(101, 121, 112, p, n, 1.0, rows64.ctypes.data, p, 0.0, out64.ctypes.data, p)
        out32 = np.empty((p, p), dtype=np.float32)
        total = np.zeros(p * (p + 1) // 2)

        def add_float(tile):
            lib.tk_add_tile_float(p, 0, p, 0, p, p, tile.ctypes.data, total.ctypes.data)

        def slabs(k):
            total.fill(0.0)
            for start in range(0, n, k):
                count = min(k, n - start)
                blas.ssyrk()(101, 121, 112, p, count, 1.0, rows.ctypes.data + 4 * start * p, p, 0.0, out32.ctypes.data, p)
                add_float(out32)

        def timed(function, reps):
            function()
            started = time.perf_counter()
            for _ in range(reps):
                function()
            return (time.perf_counter() - started) / reps
        with blas.threads(1):
            reps = 3 if p < 3000 else 1
            dsyrk()
            t_double = timed(dsyrk, reps)
            reference_packed = np.concatenate([out64[i, i:] for i in range(p)])
            scale = np.sqrt(np.abs(np.diag(out64)))
            offsets = np.cumsum([0] + [p - i for i in range(p - 1)])
            rows_of = np.repeat(np.arange(p), p - np.arange(p))
            cols_of = np.concatenate([np.arange(i, p) for i in range(p)])
            norm = scale[rows_of] * scale[cols_of]
            print("%6d %5d %-22s %9.1f %9.2f %12s" % (p, n, "dsyrk (double rows)", t_double * 1e3, 1.0, "0"), flush=True)
            for k in args.slabs:
                t = timed(lambda: slabs(k), reps)
                error = float(np.max(np.abs(total - reference_packed) / norm))
                label = "ssyrk, whole block" if k >= n else "ssyrk of %d rows" % k
                print("%6d %5d %-22s %9.1f %9.2f %12.2e" % (p, n, label, t * 1e3, t / t_double, error), flush=True)


def inflation_of(refinement, plain=None):
    """(the largest D_i (A^-1)_ii of the matrix of the final su, which is what the guard of `Refinement._final_matrix_is_reliable`
    looks at, and the same with A_ii alone, which is what the guard looked at before the diagonal before the scale factor was taken
    out was added to it): `plain` is the diagonal of the matrix as the guard saw it, where it ran; else it is made here (before the
    matrix is factorised: scitbx's factor overwrites it)."""
    from takanawa import refine
    ls = refinement.covariance_ls()
    direct = ls.normal_matrix_packed_u().matrix_packed_u_diagonal().as_numpy_array().copy() if plain is None else plain
    inverse = ls.covariance_matrix(normalised_by_goof=False).matrix_packed_u_diagonal().as_numpy_array() * ls.sum_w_yo_sq()
    return refine._inflation(refinement.final_diagonal(ls, direct), inverse), refine._inflation(direct, inverse)


def command_worker(args):
    """One refinement of CASE_DIR with LS cycles (compare_single.worker) and the A_ii (A^-1)_ii of its final matrix, in this process."""
    sys.path.insert(0, str(HERE))
    import compare_single
    from takanawa import gpu, single
    if os.environ.get("TK_PROBE_PTX"):
        gpu.PTX = Path(os.environ["TK_PROBE_PTX"])
    if os.environ.get("TK_PROBE_ANY_DAMP"):
        single.MIN_DAMP = 0.0           # (the matrix of an L.S. 0 with DAMP 0 on the card, to see the error where the condition number is large)
    if os.environ.get("TK_PROBE_NO_GUARD"):
        single.MAX_FINAL_VIF = float("inf")
    from takanawa import job, refine
    # (the card makes the matrix of an L.S. 0 only where the run asks for an su that it gives, a free variable's: the probe looks at the
    # card's matrix of every case, so it asks for it)
    job._final_su_is_asked = lambda refinement: True
    holder = {}
    original = refine.Refinement.build_covariance
    diagonal = refine.Refinement.final_diagonal

    def watch(self, ls, direct):
        holder.setdefault("plain", direct.copy())       # (the diagonal as the guard of the card's matrix saw it)
        return diagonal(self, ls, direct)

    def remember(self):
        original(self)
        holder["vif"], holder["vif_plain"] = inflation_of(self, holder.get("plain"))
        holder["card"] = bool(getattr(self.covariance_ls(), "final_card", False))
    refine.Refinement.build_covariance = remember
    refine.Refinement.final_diagonal = watch
    compare_single.worker(Path(args.case_dir), int(args.ls), int(args.threads), args.destination)
    data = json.loads(Path(args.destination).read_text())
    data["vif"], data["vif plain"], data["final on card"] = holder.get("vif"), holder.get("vif_plain"), holder.get("card")
    Path(args.destination).write_text(json.dumps(data))


def run_case(case_dir, ls, double, threads, out, ptx=None, environment=None):
    destination = out / case_dir.name / ("ls%d" % ls) / ("double.json" if double else "card.json")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.unlink(missing_ok=True)
    env = dict(os.environ, PYTHONPATH=str(HERE.parents[1] / "src"), **(environment or {}))
    for name in ("TAKANAWA_DOUBLE", "TAKANAWA_GPU", "TK_PROBE_PTX"):
        env.pop(name, None)
    if double:
        env["TAKANAWA_DOUBLE"] = "1"
    else:
        env["TAKANAWA_GPU"] = "always"
        if ptx:
            env["TK_PROBE_PTX"] = str(ptx)
        env.update(environment or {})
    done = subprocess.run([sys.executable, __file__, "worker", str(case_dir), str(ls), destination.as_posix(), "--threads", str(threads)],
                          env=env, capture_output=True, text=True)
    if done.returncode:
        return {"error": (done.stderr or done.stdout)[-300:].strip().splitlines()[-1]}
    return json.loads(destination.read_text())


def command_su(args):
    environment = {}
    if args.any_damp:
        environment["TK_PROBE_ANY_DAMP"] = "1"
    if args.no_guard:
        environment["TK_PROBE_NO_GUARD"] = "1"
    print("| case | L.S. | su relative | value / su | D_i (A^-1)_ii (double) | (card) | A_ii (A^-1)_ii (double) | (card) | on the card | seconds |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---|---:|")
    for case in args.case_dir:
        case_dir = Path(case)
        for ls in args.ls:
            reference = Path(args.out) / "double" if not args.reference else Path(args.reference)
            ref = run_case(case_dir, ls, True, args.threads, reference, None, None) \
                if not (reference / case_dir.name / ("ls%d" % ls) / "double.json").exists() \
                else json.loads((reference / case_dir.name / ("ls%d" % ls) / "double.json").read_text())
            card = run_case(case_dir, ls, False, args.threads, Path(args.out), args.ptx, environment)
            if "error" in ref or "error" in card:
                print("| %s | %d | %s |" % (case_dir.name, ls, " ; ".join(r["error"] for r in (ref, card) if "error" in r)))
                continue
            su = max((abs(card["su"][k] / s - 1) for k, s in ref["su"].items() if s and k in card["su"]), default=0.0)
            value = max((abs(card["values"][k] - v) / s for k, v in ref["values"].items()
                         if (s := ref["su"].get(k)) and k in card["values"]), default=0.0)
            print("| %s | %d | %.2e | %.2e | %.3g | %.3g | %.3g | %.3g | %s | %.1f |" % (
                case_dir.name, ls, su, value, ref.get("vif") or float("nan"), card.get("vif") or float("nan"),
                ref.get("vif plain") or float("nan"), card.get("vif plain") or float("nan"),
                "yes" if card.get("final on card") else "no", card["seconds"]), flush=True)


def main():
    sys.path.insert(0, str(HERE))
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    product = sub.add_parser("product")
    product.add_argument("--p", type=int, nargs="+", default=[2442, 6611])
    product.add_argument("--n", type=int, default=2048)
    product.add_argument("--reps", type=int, default=10)
    product.add_argument("--ptx")
    product.add_argument("--noise", type=float, default=1e-3)
    cpu = sub.add_parser("cpu")
    cpu.add_argument("--p", type=int, nargs="+", default=[2442, 6611])
    cpu.add_argument("--n", type=int, default=2048)
    cpu.add_argument("--slabs", type=int, nargs="+", default=[2048, 256, 64, 16, 4])
    cpu.add_argument("--noise", type=float, default=1e-3)
    worker = sub.add_parser("worker")
    worker.add_argument("case_dir")
    worker.add_argument("ls")
    worker.add_argument("destination")
    worker.add_argument("--threads", type=int, default=6)
    su = sub.add_parser("su")
    su.add_argument("case_dir", nargs="+")
    su.add_argument("--ls", type=int, nargs="+", default=[0])
    su.add_argument("--out", required=True)
    su.add_argument("--reference", help="a folder with double.json of the cases (made there where they are not)")
    su.add_argument("--ptx")
    su.add_argument("--threads", type=int, default=6)
    su.add_argument("--any-damp", action="store_true", help="the card makes the cycles and the matrix with DAMP below 0.7 too")
    su.add_argument("--no-guard", action="store_true", help="the guard of the final su (MAX_FINAL_VIF) does not send the matrix to the CPU")
    args = parser.parse_args()
    {"product": command_product, "cpu": command_cpu, "worker": command_worker, "su": command_su}[args.command](args)


if __name__ == "__main__":
    main()
