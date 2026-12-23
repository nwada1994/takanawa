"""takanawa as it is (single precision rows and product with their safeguards, src/takanawa/single.py) against takanawa with
TAKANAWA_DOUBLE=1 (docs/findings/fp32.md).

    PYTHONPATH=src env/bin/python scripts/dev/compare_single.py CASE_DIR... [--ls 0 1 10] [--threads 8] [--out out/single]

A CASE_DIR holds input.ins and input.hkl (the deposited structure with DISP; out/fp32/<case> of the study has them), and
input.fab where the .ins has ABIN.  Each case is refined for each number of cycles in a process of its own, once with the
environment as it is and once with TAKANAWA_DOUBLE=1; what is compared is the final structure (every x, y, z, occupancy and U in su of the double run, every su
relative to the double run's, from the matrix of the final su), R1, wR2, GooF and the number of the cycles up to a shift
of 1e-3 su.  The table goes to the output as markdown; the results of the runs are kept in <out>/<case>/ls<n>/<mode>.json.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path


def worker(case_dir, cycles, threads, destination):
    """Refine in this process and write the values, su and statistics to `destination` (a path)."""
    import shutil
    import tempfile
    from cctbx import adptbx
    from takanawa import fork_blocks, job
    from takanawa.dev import compare, shelxl
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        text = shelxl.edited((case_dir / "input.ins").read_text(encoding="latin-1"), drop={"ACTA"}, ls_cycles=cycles)
        (folder / "m.ins").write_text(text, encoding="latin-1")
        shutil.copy(case_dir / "input.hkl", folder / "m.hkl")
        if (case_dir / "input.fab").exists():       # ABIN
            shutil.copy(case_dir / "input.fab", folder / "m.fab")
        fork_blocks.configure(threads)
        started = time.perf_counter()
        result = job.refine_files(folder / "m.ins", strict=True)
        seconds = time.perf_counter() - started
        r = result.refinement
        su = compare.takanawa_su(r)
        xs = r.model.xray_structure
        cell = xs.unit_cell()
        values, errors = {}, {}
        for i, sc in enumerate(xs.scatterers()):
            entries = {"x": sc.site[0], "y": sc.site[1], "z": sc.site[2], "occ": sc.occupancy}
            if sc.flags.use_u_iso():
                entries["U"] = sc.u_iso
            if sc.flags.use_u_aniso():
                u = adptbx.u_star_as_u_cif(cell, sc.u_star)
                entries.update(zip(("U11", "U22", "U33", "U23", "U13", "U12"), (u[0], u[1], u[2], u[5], u[4], u[3])))
            for key, value in entries.items():
                values["%d %s %s" % (i, sc.label, key)] = value
                if key in su.get(i, {}):
                    errors["%d %s %s" % (i, sc.label, key)] = su[i][key]
        final = result.final
        out = {"values": values, "su": errors, "seconds": seconds, "single": r.single.on, "reason": r.single.reason,
               "stats": {k: getattr(final, k, None) for k in ("r1_gt", "r1_all", "wr2", "goof")},
               "shifts": [c.max_shift_over_su for c in result.cycles]}
    Path(destination).write_text(json.dumps(out))


def run(case_dir, cycles, double, threads, out):
    destination = out / case_dir.name / ("ls%d" % cycles) / ("double.json" if double else "single.json")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.unlink(missing_ok=True)
    environment = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[2] / "src"))
    environment.pop("TAKANAWA_DOUBLE", None)
    if double:
        environment["TAKANAWA_DOUBLE"] = "1"
    done = subprocess.run([sys.executable, __file__, "worker", str(case_dir), str(cycles), str(threads), str(destination)],
                          env=environment, capture_output=True, text=True)
    if done.returncode:
        return {"error": (done.stderr or done.stdout)[-400:].strip().splitlines()[-1]}
    return json.loads(destination.read_text())


def compare_runs(single, double):
    """(largest value difference in su, largest su difference relative, differences of R1(gt), wR2 and GooF, the cycles to a
    shift of 1e-3 su in both runs)."""
    value = max((abs(single["values"][k] - v) / s for k, v in double["values"].items()
                 if (s := double["su"].get(k)) and k in single["values"]), default=0.0)
    su = max((abs(single["su"][k] / s - 1) for k, s in double["su"].items() if s and k in single["su"]), default=0.0)
    stats = [None if single["stats"][k] is None or double["stats"][k] is None else single["stats"][k] - double["stats"][k]
             for k in ("r1_gt", "wr2", "goof")]

    def cycles(run):
        return next((n + 1 for n, shift in enumerate(run["shifts"]) if shift is not None and shift < 1e-3), None)
    return value, su, stats, (cycles(single), cycles(double))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("command_or_case", nargs="+")
    parser.add_argument("--ls", type=int, nargs="+", default=[0, 1, 10])
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--out", type=Path, default=Path("out/single"))
    args = parser.parse_args(argv)
    if args.command_or_case[0] == "worker":
        case_dir, cycles, threads, destination = args.command_or_case[1:]
        return worker(Path(case_dir), int(cycles), int(threads), destination)
    print("| case | L.S. | value / su | su relative | dR1(gt) | dwR2 | dGooF | cycles to 1e-3 su | single at the end |")
    print("|---|---:|---:|---:|---:|---:|---:|---|---|")
    for case in args.command_or_case:
        case_dir = Path(case)
        for cycles in args.ls:
            runs = [run(case_dir, cycles, double, args.threads, args.out) for double in (False, True)]
            if any("error" in each for each in runs):
                print("| %s | %d | %s |" % (case_dir.name, cycles, " ; ".join(each["error"] for each in runs if "error" in each)))
                continue
            value, su, stats, to = compare_runs(*runs)
            print("| %s | %d | %.2e | %.2e | %s | %s | %s | %s / %s | %s |" % (
                case_dir.name, cycles, value, su, *("%.1e" % s if s is not None else "-" for s in stats), *to,
                "yes" if runs[0]["single"] else "no: " + str(runs[0]["reason"])), flush=True)


if __name__ == "__main__":
    sys.exit(main())
