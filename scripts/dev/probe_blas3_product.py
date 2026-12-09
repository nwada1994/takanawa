"""Compare CLI artifacts and measure the product against a separate checkout.

Run with the project Python and PYTHONPATH=src. Results remain under out/.
No SHELXL run is needed: dispersion comes from deposited CIF values.
"""

from __future__ import annotations

import argparse
import ctypes
import difflib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


def worker(args):
    # As in cli.main, configure OpenMP before importing numpy or cctbx.
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = str(args.threads)
    from takanawa import cli, refine

    timings = {}

    def timed(name, fn):
        def run(*a, **kw):
            start = time.perf_counter()
            try:
                return fn(*a, **kw)
            finally:
                timings[name] = timings.get(name, 0) + time.perf_counter() - start
        return run

    factory = refine._stable_least_squares

    def instrument(*a, **kw):
        ls = factory(*a, **kw)
        build = ls.build_up

        def build_up(objective_only=False):
            key = "objective_only" if objective_only else "normal_build"
            return timed(key, build)(objective_only=objective_only)

        ls.build_up = build_up
        ls.solve = timed("solve", ls.solve)
        ls.covariance_matrix = timed("covariance", ls.covariance_matrix)
        return ls

    refine._stable_least_squares = instrument
    refine.Refinement._setup = timed("setup", refine.Refinement._setup)
    refine.Refinement.cycle = timed("cycle", refine.Refinement.cycle)
    if hasattr(refine, "data_normal_equations"):
        refine.data_normal_equations = timed("blas3_data", refine.data_normal_equations)
    before = time.perf_counter()
    status = cli.main([str(args.name), "-t%d" % args.threads])
    elapsed = time.perf_counter() - before
    blas = {}
    # Public OpenBLAS runtime API; optional on other BLAS implementations.
    for library in (Path(sys.prefix) / "lib").glob("libopenblas*.*"):
        try:
            lib = ctypes.CDLL(str(library))
            lib.openblas_get_num_threads.restype = ctypes.c_int
            lib.openblas_get_config.restype = ctypes.c_char_p
            blas = dict(threads=lib.openblas_get_num_threads(),
                        config=lib.openblas_get_config().decode())
            break
        except (OSError, AttributeError):
            pass
    args.output.write_text(json.dumps(dict(status=status, elapsed=elapsed,
        timings=timings, blas=blas,
        rss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss /
            (1024**3 if sys.platform == "darwin" else 1024**2)), indent=2))


def inputs(path, directory, cycles):
    from takanawa.dev import cifref, shelxl
    from takanawa.shelx import policy

    deposit = cifref.read_deposit(path)
    text = shelxl.edited(deposit.res_text,
        drop={"ACTA", *policy.NOT_YET, *policy.OUT_OF_SCOPE}, ls_cycles=cycles)
    text = shelxl.with_disp(text, deposit.reference.dispersion)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "x.ins").write_text(text, encoding="latin-1")
    (directory / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
    return directory / "x"


def execute(source, name, threads, output):
    env = dict(os.environ, PYTHONPATH=str(source.resolve()),
               OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    command = [sys.executable, str(Path(__file__).resolve()), "worker",
               "--name", str(name.resolve()), "--threads", str(threads),
               "--output", str(output.resolve())]
    start = time.perf_counter()
    with name.with_suffix(".stdout").open("w") as stream:
        subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT,
                       check=True)
    result = json.loads(output.read_text())
    result["wall"] = time.perf_counter() - start
    for suffix in (".res", ".fcf"):
        assert name.with_suffix(suffix).stat().st_size > 0, name.with_suffix(".stdout")
    return result


def command_run(source, name, threads):
    """Uninstrumented product command, with this child's own peak RSS."""
    env = dict(os.environ, PYTHONPATH=str(source.resolve()))
    command = [sys.executable, "-m", "takanawa", str(name.resolve()), "-t%d" % threads]
    start = time.perf_counter()
    with name.with_suffix(".command.stdout").open("w") as stream:
        process = subprocess.Popen(command, env=env, stdout=stream, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
        assert process.returncode == 0
    return dict(command_wall=time.perf_counter() - start,
                command_rss_gib=usage.ru_maxrss /
                    (1024**3 if sys.platform == "darwin" else 1024**2))


def stable_lines(path):
    # Only clocks and elapsed seconds are excluded. Numeric crystallographic
    # output, paths/labels, warning lines and input echo are otherwise retained.
    return [line for line in path.read_text(encoding="latin-1").splitlines()
            if " started at " not in line and "finished at " not in line
            and "created by takanawa " not in line]


def compare(args):
    paths = sorted(Path("tests/data/cod").rglob("*.cif")) + [Path("tests/data/2333601.cif")]
    rows = []
    for path in paths:
        item = dict(cif=path.stem, differences={})
        names = []
        for label, source in (("main", args.baseline / "src"), ("blas3", Path("src"))):
            directory = args.output / path.stem / label
            name = inputs(path, directory, args.cycles)
            item[label] = execute(source, name, 1, directory / "timing.json")
            names.append(name)
        for suffix in (".res", ".lst", ".fcf"):
            old, new = (stable_lines(n.with_suffix(suffix)) for n in names)
            changes = list(difflib.unified_diff(old, new, fromfile="main", tofile="blas3"))
            (args.output / path.stem / (suffix[1:] + ".diff")).write_text("\n".join(changes))
            item["differences"][suffix] = changes
        rows.append(item)
        (args.output / "comparison.json").write_text(json.dumps(rows, indent=2))
        print(path.stem, {k: len(v) for k, v in item["differences"].items()}, flush=True)


def bench(args):
    paths = [Path("tests/data/2506278.cif")] + [Path("tests/data/cod") / (c + ".cif")
        for c in ("2022948", "2243994", "2023249")]
    rows = []
    for path in paths:
        for threads in (1, 8):
            for label, source in (("main", args.baseline / "src"), ("blas3", Path("src"))):
                directory = args.output / path.stem / (label + "-t%d" % threads)
                name = inputs(path, directory, 1)
                ps = subprocess.check_output(["ps", "-Ao", "pid,pcpu,rss,comm"], text=True)
                (directory / "ps.txt").write_text(ps)
                result = execute(source, name, threads, directory / "timing.json")
                result.update(command_run(source, name, threads))
                rows.append(dict(cif=path.stem, engine=label, threads=threads, **result))
                (args.output / "benchmark.json").write_text(json.dumps(rows, indent=2))
                print(rows[-1], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("worker", "compare", "bench"))
    parser.add_argument("--baseline", type=Path, default=Path("out/blas3/main"))
    parser.add_argument("--output", type=Path, default=Path("out/blas3/product"))
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--cycles", type=int, default=1)
    parser.add_argument("--name", type=Path)
    args = parser.parse_args()
    if args.mode == "worker":
        worker(args)
    elif args.mode == "compare":
        compare(args)
    else:
        bench(args)


if __name__ == "__main__":
    main()
