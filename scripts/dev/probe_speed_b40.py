"""Run takanawa (or a prototype of probe_speed_proto.py) on the 40 saved inputs and compare the runs (step P-3).

    env/bin/python scripts/dev/probe_speed_b40.py run LABEL CONFIG [CASE...]
    env/bin/python scripts/dev/probe_speed_b40.py compare LABEL_A LABEL_B

The inputs are those of probe_listing_format.py (t.ins and t.hkl of the SHELXL folders of out/listing-survey/
and out/l6survey/ of the main checkout; shelxl is not run).  `run` puts each case into out/p3/b40/LABEL/CASE/
and runs `CMD t -tN` there (four cases at a time; the time is not measured).  CONFIG:

    m1, m8       the product, `takanawa t -t1` / `-t8`
    f8, f4       the fork prototype with W = 8 / 4 workers and the same -t
    a1, a8       the Accelerate dsyrk prototype at -t1 / -t8
    fa8          fork 8 and Accelerate
    c1           the prototype's copy of data_normal_equations alone (serial; the check of the copy)
    b1, b8       the product in out/p3/env-accel (idea 3 (b); the environment is made by hand, step P-3)

`compare` lists the cases whose t.res, t.lst, t.fcf or standard output differ between two labels, with the
number of lines and their kinds (probe_speed_diffs.py), and the number of cases that took the fork path
(the prototype copies the plain path only; the others are made by the product's function).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MAIN = Path(str(Path.home()) + "/claude/takanawa")
SOURCES = (MAIN / "out/l6survey", MAIN / "out/listing-survey")
PROTO = str(HERE / "probe_speed_proto.py")
CONFIGS = {
    "m1": ([sys.executable, "-m", "takanawa.cli"], 1),
    "m8": ([sys.executable, "-m", "takanawa.cli"], 8),
    "f8": ([sys.executable, PROTO, "--fork", "8"], 8),
    "f4": ([sys.executable, PROTO, "--fork", "4"], 4),
    "a1": ([sys.executable, PROTO, "--syrk", "accelerate"], 1),
    "a8": ([sys.executable, PROTO, "--syrk", "accelerate"], 8),
    "fa8": ([sys.executable, PROTO, "--fork", "8", "--syrk", "accelerate"], 8),
    "c1": ([sys.executable, PROTO, "--copy"], 1),
    # the product in an environment whose BLAS is Accelerate (conda-forge libblas=*=*newaccelerate), made by hand
    "b1": ([str(ROOT / "out/p3/env-accel/bin/python"), "-m", "takanawa.cli"], 1),
    "b8": ([str(ROOT / "out/p3/env-accel/bin/python"), "-m", "takanawa.cli"], 8),
}
FILES = ("t.lst", "stdout.txt", "t.res", "t.fcf")


def shelxl_dir(case):
    for base in SOURCES:
        d = base / case / "shelxl"
        if (d / "t.ins").exists() and (d / "t.hkl").exists():
            return d
    return None


def all_cases():
    return sorted({p.name for base in SOURCES for p in base.iterdir()
                   if p.is_dir() and shelxl_dir(p.name) is not None})


def run_one(args):
    label, config, case = args
    command, threads = CONFIGS[config]
    src = shelxl_dir(case)
    dest = ROOT / "out/p3/b40" / label / case
    dest.mkdir(parents=True, exist_ok=True)
    for name in ("t.ins", "t.hkl"):
        (dest / name).write_bytes((src / name).read_bytes())
    for name in FILES + ("proto_info.json", "error.txt"):
        (dest / name).unlink(missing_ok=True)
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    started = time.time()
    try:
        with open(dest / "stdout.txt", "w", encoding="latin-1") as out, open(dest / "stderr.txt", "w") as err:
            p = subprocess.run(command + ["t", "-t%d" % threads], cwd=dest, env=env, stdout=out, stderr=err,
                               timeout=1800)
        rc = p.returncode
    except subprocess.TimeoutExpired:
        rc = "timeout"
    return case, rc, time.time() - started


def run(label, config, only):
    cases = [c for c in all_cases() if not only or c in only]
    with ProcessPoolExecutor(4) as pool:
        for case, rc, seconds in pool.map(run_one, [(label, config, c) for c in cases]):
            print("%-16s rc=%s %.0fs" % (case, rc, seconds), flush=True)


def fork_path(label, case):
    path = ROOT / "out/p3/b40" / label / case / "proto_info.json"
    if not path.exists():
        return None
    return json.loads(path.read_text()).get("dne", {})


def compare(label_a, label_b):
    sys.path.insert(0, str(HERE))
    import probe_speed_diffs
    base = ROOT / "out/p3/b40"
    cases = sorted(p.name for p in (base / label_a).iterdir() if p.is_dir() and (base / label_b / p.name).is_dir())
    differing, classes, lines = [], {}, 0
    forked = product = serial = 0
    for case in cases:
        stats = fork_path(label_b, case) or {}
        forked += 1 if stats.get("forked") else 0
        product += 1 if stats.get("product") else 0
        serial += 1 if stats.get("serial_copy") else 0
        result = probe_speed_diffs.diff_folders(base / label_a / case, base / label_b / case, "t")
        n = probe_speed_diffs.total(result)
        if n:
            differing.append(case)
            lines += n
            for filename, (count, pairs) in result.items():
                for klass, la, lb in pairs:
                    classes.setdefault((filename, klass), []).append((case, la, lb))
            print("== %s: %d lines (%s)" % (case, n, ", ".join("%s %d" % (f, c) for f, (c, _) in result.items() if c)))
    print("%s against %s: %d cases compared, %d differ (%d lines)" % (label_b, label_a, len(cases), len(differing), lines))
    if forked or product or serial:
        print("cases through the forked/serial copy (plain path): %d/%d, through the product's function "
              "(not plain): %d" % (forked, serial, product))
    for (filename, klass), items in sorted(classes.items()):
        print("  %-10s %-18s %3d lines in %d cases" % (filename, klass, len(items), len({c for c, _, _ in items})))
    for (filename, klass), items in sorted(classes.items()):
        for case, la, lb in items[:2]:
            print("    [%s %s] %s: %s | %s" % (filename, klass, case, la[:90], lb[:90]))


def main(argv):
    if argv[0] == "run":
        run(argv[1], argv[2], argv[3:])
    elif argv[0] == "compare":
        compare(argv[1], argv[2])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
