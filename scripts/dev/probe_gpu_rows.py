"""Measure the rows of the normal equations made on the GPU (docs/findings/gpu.md, "The rows on the card"; native/rows.cu,
gpu_rows.py): accuracy against the CPU's float32 rows and double rows, and the walls of the parts of a run.

Run on a machine with an NVIDIA GPU, with the project Python and PYTHONPATH=src, after scripts/build_native.sh and
`scripts/build_ptx.sh rows`, in a working folder that has NAME.ins and NAME.hkl (the first cycle is the one that is looked at;
the .ins is changed to `L.S. 1`):

    probe_gpu_rows.py compare WORKDIR NAME     # the rows of a sample of reflections (card, CPU float32, double), the sums of the
                                               # first cycle (the matrix, yo, yc, the weights and Fc^2) against the double ones
    probe_gpu_rows.py split WORKDIR NAME [-t6] # a run with `--gpu`: the walls of the parts, the card's own times (kernels)
    probe_gpu_rows.py bench WORKDIR NAME       # the first cycle on the card again and again: the time of each kernel
    probe_gpu_rows.py memory --p 4884          # a random structure of that size: the memory that the card holds, the time of a cycle

The option `--log FILE` (before the command) keeps what takanawa.gpu and takanawa.single say at DEBUG: why the rows went to the CPU
(an input that the card does not take, no memory for the rows) or a cycle went on in double precision (a column lost in float).

The data of CCDC are used in memory only: nothing that is made of them is written out.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np


def relative_columns(rows, reference):
    """(the largest and the median over the columns of the rms of the difference / the rms of the reference, the largest absolute
    difference over the largest absolute value of its column)."""
    difference = rows.astype(float) - reference
    signal = np.einsum("ij,ij->j", reference, reference)
    error = np.einsum("ij,ij->j", difference, difference)
    live = signal > 0
    ratio = np.sqrt(error[live] / signal[live])
    column_max = np.abs(reference).max(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        biggest = np.nanmax(np.where(column_max > 0, np.abs(difference).max(axis=0) / column_max, 0.0))
    return ratio.max(), float(np.median(ratio)), biggest


def command_compare(args):
    from takanawa import cli, gpu, native_rows as nr
    os.chdir(args.workdir)
    text = Path(args.name + ".ins").read_text(encoding="latin-1")
    Path(args.name + ".ins").write_text(re.sub(r"(?im)^L\.S\.\s+\d+", "L.S. 1", text), encoding="latin-1")
    os.environ["TAKANAWA_GPU"] = "always"
    state = {}
    original_check, original_sums = nr.check_rows, None

    def check_rows(make_rows, n, p, float_rows=None):
        state.update(make_rows=make_rows, n=n, p=p, float_rows=float_rows)
        return original_check(make_rows, n, p, float_rows)
    nr.check_rows = check_rows
    from takanawa import gpu_rows
    original_sums = gpu_rows.Rows.sums

    def sums(self):
        started = time.perf_counter()
        made = original_sums(self)
        state["card_seconds"] = time.perf_counter() - started
        state["rows_object"] = self
        state["made"] = made
        if not state.get("done") and made is not None:      # the first cycle only, while the card is open
            state["done"] = True
            try:
                analyse(args, state, made)
            except BaseException:       # noqa: BLE001
                import traceback
                traceback.print_exc()
                raise SystemExit(1)
        return made
    gpu_rows.Rows.sums = sums
    sys.argv = ["takanawa", args.name, "-t6", "--gpu"]
    try:
        cli.main()
    except SystemExit:
        pass
    if not state.get("done"):
        print("the rows were not made on the card: %s" % gpu.USED)


def analyse(args, state, made):
    from takanawa import gpu, native_rows as nr
    make_rows, n, p, card = state["make_rows"], state["n"], state["p"], state["rows_object"]
    args.size = min(args.size, card.block)          # (a block of the card is as long as that)
    print("n = %d, p = %d, card sums %.3f s, USED %s" % (n, p, state["card_seconds"], dict(gpu.USED)))
    # the rows of a sample of reflections
    print("\nrows of %d ranges of %d reflections, against the double rows (largest over columns of the rms difference / rms; "
          "median; largest difference / the column's largest value):" % (args.ranges, args.size))
    print("%-26s %-34s %s" % ("range", "CPU float32", "card"))
    worst = {"cpu": 0.0, "card": 0.0}
    for k in range(args.ranges):
        start = int((k + 0.5) / args.ranges * (n - args.size))
        end = start + args.size
        rows64 = np.empty((args.size, p))
        make_rows(start, end, rows64)
        rows32 = np.empty((args.size, p), dtype=np.float32)
        make_rows(start, end, rows32)
        rows_card = card.sample(start, end)
        a, b, c = relative_columns(rows32, rows64)
        d, e, f = relative_columns(rows_card, rows64)
        worst["cpu"], worst["card"] = max(worst["cpu"], a), max(worst["card"], d)
        print("%-26s %.2e %.2e %.2e      %.2e %.2e %.2e" % ("%d:%d" % (start, end), a, b, c, d, e, f))
    print("largest rms ratio: CPU %.2e, card %.2e (the card / the CPU %.2f)" % (worst["cpu"], worst["card"],
                                                                                 worst["card"] / worst["cpu"]))
    # the sums of the cycle
    normal, yo, yc, calc, mixed, mult, weights = made
    print("\nthe sums of the first cycle, against the double route (the CPU's `normal_sums` with double rows):")
    fo = card.fo
    block = nr.block_size(n)
    started = time.perf_counter()
    double = nr.normal_sums(p, fo, make_rows, 6, block, False)
    t_double = time.perf_counter() - started
    started = time.perf_counter()
    single = nr.normal_sums(p, fo, make_rows, 6, block, True, None)
    t_single = time.perf_counter() - started
    # the weights and Fc^2 of every reflection: the card's against the CPU's float32 and double ones (make_rows makes them for the
    # range that it is asked for)
    weights_cpu, calc_cpu = (np.array(v) for v in make_rows(0, n, np.empty((n, p), dtype=np.float32)))
    weights_dbl, calc_dbl = (np.array(v) for v in make_rows(0, n, np.empty((n, p))))
    iu = np.triu_indices(p)
    diag = np.sqrt(np.abs(np.diagonal(double[0])))
    print("%-30s %-22s %-22s %s" % ("", "Frobenius (rel)", "max |dN| / sqrt(Nii Njj)", "yo, yc (rel to the norm)"))

    def line(name, result):
        d = (result[0] - double[0])[iu]
        scale = (diag[iu[0]] * diag[iu[1]])
        print("%-30s %.2e               %.2e               %.2e %.2e" % (
            name, np.linalg.norm(d) / np.linalg.norm(double[0][iu]), np.max(np.abs(d) / np.where(scale > 0, scale, 1)),
            np.linalg.norm(result[1] - double[1]) / np.linalg.norm(double[1]),
            np.linalg.norm(result[2] - double[2]) / np.linalg.norm(double[2])))
    line("CPU float32 (%.2f s)" % t_single, single)
    line("card", (normal, yo, yc))
    line("card against CPU float32", (normal - single[0] + double[0], yo - single[1] + double[1], yc - single[2] + double[2]))
    print("(the double route took %.2f s)" % t_double)
    floor = 1e-4 * np.mean(calc_dbl)
    for name, w, c in (("CPU float32", weights_cpu, calc_cpu), ("card", weights, calc)):
        relative_c = np.abs(c - calc_dbl) / np.maximum(np.abs(calc_dbl), floor)
        relative_w = np.abs(w - weights_dbl) / weights_dbl
        print("%-12s Fc^2 against double: max %.2e, 99.9%% %.2e, median %.2e (relative, floor 1e-4 of the mean); weights: max %.2e, median %.2e" % (
            name, relative_c.max(), np.quantile(relative_c, 0.999), np.median(relative_c), relative_w.max(), np.median(relative_w)))
    print("card against the CPU float32: Fc^2 max %.2e, weights max %.2e" % (
        np.max(np.abs(calc - calc_cpu) / np.maximum(np.abs(calc_cpu), floor)), np.max(np.abs(weights - weights_cpu) / weights_cpu)))


def command_bench(args):
    """The first cycle of NAME on the card, `--repeat` times: the time of every kernel (events) and the wall of `Rows.sums`.
    PROBE_ROWS_PTX names another PTX than rows.ptx (a variant of rows.cu made with PTX_OUT and PTX_FLAGS, scripts/build_ptx.sh)."""
    from takanawa import cli, gpu, gpu_rows
    if os.environ.get("PROBE_ROWS_PTX"):
        from takanawa import native_rows
        gpu_rows.PTX = Path(os.environ["PROBE_ROWS_PTX"])
        native_rows.check_rows = lambda *a, **k: None       # (a variant that is made for its time may not make the right rows)
    os.chdir(args.workdir)
    text = Path(args.name + ".ins").read_text(encoding="latin-1")
    Path(args.name + ".ins").write_text(re.sub(r"(?im)^L\.S\.\s+\d+", "L.S. 1", text), encoding="latin-1")
    os.environ["TAKANAWA_GPU"] = "always"
    original = gpu_rows.Rows.sums
    state = {}

    def sums(self):
        made = original(self)
        if not state.get("done") and made is not None:
            state["done"] = True
            self.profile = {}
            walls = []
            self.timing = {k: 0.0 for k in self.timing}
            for _ in range(args.repeat):
                started = time.perf_counter()
                original(self)
                walls.append(time.perf_counter() - started)
            print("n = %d, p = %d, n_grad = %d" % (self.n, self.p, self.n_grad))
            print("wall of Rows.sums: median %.1f ms (min %.1f, max %.1f)" % (
                1000 * sorted(walls)[len(walls) // 2], 1000 * min(walls), 1000 * max(walls)))
            for key, value in self.profile.items():
                print("  %-26s %7.2f ms per cycle" % (key, 1000 * value / args.repeat))
            print("  %-26s %7.2f ms per cycle" % ("(sum of the kernels)", 1000 * sum(self.profile.values()) / args.repeat))
            print("  host: %s ms per cycle" % {k: round(1000 * v / args.repeat, 2) for k, v in self.timing.items()})
            self.profile = None
        return made
    gpu_rows.Rows.sums = sums
    sys.argv = ["takanawa", args.name, "-t6", "--gpu"]
    try:
        cli.main()
    except SystemExit:
        pass


def command_memory(args):
    """A random structure of P anisotropic atoms (9 parameters each, one operation, no constraint) and N reflections, made up in memory,
    through gpu_rows.Rows on the card: the memory that the card holds (cuMemGetInfo), the time of a cycle and of its kernels.  The
    numbers mean nothing (the rows are made of random atoms); the sizes are those of a structure with p parameters."""
    from types import SimpleNamespace as NS
    from takanawa import gpu, gpu_rows
    rng = np.random.default_rng(1)
    atoms = args.p // 9
    p, n = 9 * atoms, args.n or 15 * args.p
    types = 4
    n_ops = args.ops
    keep = {"x": rng.random(atoms), "y": rng.random(atoms), "z": rng.random(atoms),
            "u": np.ascontiguousarray(rng.uniform(0.01, 0.05, size=(6, atoms)) * np.array([[1], [1], [1], [0.1], [0.1], [0.1]])),
            "u_iso": np.zeros(atoms), "occ": np.ones(atoms), "weight": np.ones(atoms),
            "type_start": np.linspace(0, atoms, types + 1).astype(np.int64), "fp": np.zeros(types), "fdp": np.full(types, 0.1),
            "c_site": (9 * np.arange(atoms)).astype(np.int32), "c_uiso": np.full(atoms, -1, dtype=np.int32),
            "c_uaniso": (9 * np.arange(atoms) + 3).astype(np.int32), "c_occ": np.full(atoms, -1, dtype=np.int32),
            "jac_start": np.arange(p + 1, dtype=np.int64), "jac_row": np.arange(p, dtype=np.int32), "jac_value": np.ones(p)}
    kernel = NS(n_rows=p, n_grad=p, model=NS(n_atoms=atoms, any_iso=0), keep=keep)
    hkl = rng.integers(-30, 31, size=(n, 3)).astype(np.int32)
    d_star = rng.uniform(0.0, 0.4, size=n)
    structure = NS(hkl=hkl, d_star_sq=d_star, f0=np.ascontiguousarray(np.exp(-10 * d_star)[:, None] * rng.uniform(5, 20, size=types)),
                   rot=np.array([np.eye(3).reshape(-1)] + [np.diag([-1.0, -1.0, 1.0]).reshape(-1)] * (n_ops - 1))[:n_ops],
                   trans=np.zeros((n_ops, 3)), t_inv=np.zeros(3), centric=0, n_ltr=1, fp=keep["fp"], fdp=keep["fdp"])
    fo, sigma = rng.uniform(1, 100, size=n), rng.uniform(1, 3, size=n)
    block = min(2048, max(256, -(-n // 16)))
    dev = gpu.device()
    free_before, total = dev.memory()
    product = gpu.product(p, block)
    free_product, _ = dev.memory()
    lines = NS(single=True, offsets=np.arange(n + 1), kind=np.zeros(n, dtype=np.int64), label=np.arange(n), absent=None)
    rows = gpu_rows.Rows(product, structure, fo, sigma, None, kernel, block, lines)
    rows.profile = {}
    correction = NS(extinction=None, swat=None)
    rows.prepare(kernel, 1.0, 0.1, 0.0, correction)
    free_after, _ = dev.memory()
    print("p = %d (%d atoms, %d operations), n = %d, blocks of %d rows" % (p, atoms, n_ops, n, block))
    print("card: D and the buffers of the product %.0f MiB, the rows %.0f MiB, with the context of 160 MiB or so: %.0f MiB used of %.0f" % (
        (free_before - free_product) / 2 ** 20, (free_product - free_after) / 2 ** 20, (total - free_after) / 2 ** 20, total / 2 ** 20))
    walls = []
    for _ in range(args.repeat):
        started = time.perf_counter()
        rows.sums()
        walls.append(time.perf_counter() - started)
    print("a cycle: median %.1f ms (min %.1f); the card's own times per cycle: %s" % (
        1000 * sorted(walls)[len(walls) // 2], 1000 * min(walls),
        {k: round(1000 * v / args.repeat, 1) for k, v in rows.profile.items()}))
    import subprocess
    smi = subprocess.run(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"], capture_output=True,
                         text=True).stdout.split()
    print("nvidia-smi, with the context, at the end of the cycles: %s MiB; memory_needed of the product alone (D, a band, 8 slots of rows, "
          "without the headroom): %.0f MiB" % (smi[0] if smi else "?", (gpu.memory_needed(p, block, 6) - gpu.HEADROOM) / 2 ** 20))
    rows.close()
    gpu.release()


def command_split(args):
    from takanawa import cli, gpu, gpu_rows, native_rows as nr
    totals, counts, begin = defaultdict(float), defaultdict(int), time.perf_counter()

    def wrap(obj, name, key):
        original = getattr(obj, name)

        def timed(*a, **k):
            t = time.perf_counter()
            try:
                return original(*a, **k)
            finally:
                totals[key] += time.perf_counter() - t
                counts[key] += 1
        setattr(obj, name, timed)
    wrap(nr, "check_rows", "wall: check_rows (card rows of the sample + double rows)")
    wrap(nr, "reduced_equations", "wall: reduced_equations")
    wrap(nr, "normal_sums", "wall: normal_sums (the CPU's rows, if any)")
    wrap(nr, "build", "wall: build")
    wrap(nr.Kernel, "__init__", "wall: Kernel()")
    wrap(gpu_rows, "begin", "wall: gpu_rows.begin (the cycle's data to the card)")
    wrap(gpu_rows.Rows, "sums", "wall: Rows.sums (the cycle on the card, D back)")
    wrap(gpu_rows.Rows, "sample", "wall: Rows.sample")
    profile = {}
    original_prepare = gpu_rows.Rows.prepare

    def prepare(self, *a, **k):
        self.profile = profile          # the times of the kernels on the card, by events (a few microseconds each)
        return original_prepare(self, *a, **k)
    gpu_rows.Rows.prepare = prepare
    wrap(gpu.Device, "__init__", "wall: Device() start-up")
    os.chdir(args.workdir)
    os.environ["TAKANAWA_GPU"] = "always" if args.always else os.environ.get("TAKANAWA_GPU", "")
    sys.argv = ["takanawa", args.name, "-t%d" % args.threads, "--gpu"]
    code = 0
    try:
        code = cli.main()
    except SystemExit as e:
        code = e.code
    print("total since import %.2f s (exit %s)" % (time.perf_counter() - begin, code), file=sys.stderr)
    for key in sorted(totals):
        print("%9.3f s %6d  %s" % (totals[key], counts[key], key), file=sys.stderr)
    rows = [r for r in gpu.device().extras if isinstance(r, gpu_rows.Rows)] if gpu._device is not None else []
    for r in rows:
        print("the rows' own timing (s): %s" % {k: round(v, 3) for k, v in r.timing.items()}, file=sys.stderr)
    print("on the card (events, all the cycles): %s" % {k: round(v, 3) for k, v in profile.items()}, file=sys.stderr)
    print("gpu.USED %s" % dict(gpu.USED), file=sys.stderr)


def keep_logs(path):
    """The DEBUG logs of takanawa.gpu and takanawa.single go to `path` (they are the only place that says why the card was not used for
    the rows, or a cycle went on in double precision)."""
    import logging
    handler = logging.FileHandler(path, mode="w", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(asctime)s %(name)s %(message)s"))
    for name in ("takanawa.gpu", "takanawa.single"):
        logger = logging.getLogger(name)
        logger.setLevel(logging.DEBUG)
        logger.addHandler(handler)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--log", help="keep the DEBUG logs of takanawa.gpu and takanawa.single in this file")
    sub = parser.add_subparsers(dest="command", required=True)
    c = sub.add_parser("compare")
    c.add_argument("workdir")
    c.add_argument("name")
    c.add_argument("--ranges", type=int, default=6)
    c.add_argument("--size", type=int, default=512)
    c.set_defaults(function=command_compare)
    b = sub.add_parser("bench")
    b.add_argument("workdir")
    b.add_argument("name")
    b.add_argument("--repeat", type=int, default=10)
    b.set_defaults(function=command_bench)
    m = sub.add_parser("memory")
    m.add_argument("--p", type=int, required=True)
    m.add_argument("--n", type=int, default=0)
    m.add_argument("--ops", type=int, default=2)
    m.add_argument("--repeat", type=int, default=3)
    m.set_defaults(function=command_memory)
    s = sub.add_parser("split")
    s.add_argument("workdir")
    s.add_argument("name")
    s.add_argument("-t", "--threads", type=int, default=6)
    s.add_argument("--always", action="store_true")
    s.set_defaults(function=command_split)
    args = parser.parse_args()
    if args.log:
        keep_logs(args.log)
    args.function(args)


if __name__ == "__main__":
    main()
