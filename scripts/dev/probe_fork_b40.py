"""Run the main checkout's takanawa and the branch's on the 40 saved inputs and compare the runs (steps P-4a, P-4b).

    env/bin/python scripts/dev/probe_fork_b40.py run LABEL CONFIG [CASE...]
    env/bin/python scripts/dev/probe_fork_b40.py compare LABEL_A LABEL_B

The inputs are those of probe_speed_b40.py (t.ins and t.hkl of the SHELXL folders of out/listing-survey/ and
out/l6survey/ of the main checkout; shelxl is not run).  `run` puts each case into out/p4b/b40/LABEL/CASE/ and runs
`CMD t -tN` there (four cases at a time; the time is not measured).  CONFIG:

    m1, m8       the main checkout's takanawa (src of the main checkout), -t1 / -t8
    f1, f8       this branch's takanawa through probe_fork_run.py (it writes fork_info.json), -t1 / -t8

`compare` lists the cases whose t.res, t.lst, t.fcf or standard output differ between two labels, with the number
of lines and their kinds (probe_speed_diffs.py), and, for the second label, how many cases went through the
workers and how many were serial for each reason (fork_info.json: a case counts as forked when any of its builds
went to the workers; otherwise by the reason of its builds).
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
sys.path.insert(0, str(HERE))
import probe_speed_b40 as b40      # noqa: E402

PY = str(MAIN / "env/bin/python")
CONFIGS = {
    "m1": ([PY, "-m", "takanawa.cli"], 1, MAIN / "src"),
    "m8": ([PY, "-m", "takanawa.cli"], 8, MAIN / "src"),
    "f1": ([PY, str(HERE / "probe_fork_run.py")], 1, ROOT / "src"),
    "f8": ([PY, str(HERE / "probe_fork_run.py")], 8, ROOT / "src"),
}
FILES = ("t.lst", "stdout.txt", "t.res", "t.fcf")
BASE = ROOT / "out/p4b/b40"       # (P-4a: out/p4a/b40)


def run_one(args):
    label, config, case = args
    command, threads, src = CONFIGS[config]
    source = b40.shelxl_dir(case)
    dest = BASE / label / case
    dest.mkdir(parents=True, exist_ok=True)
    for name in ("t.ins", "t.hkl"):
        (dest / name).write_bytes((source / name).read_bytes())
    for name in FILES + ("fork_info.json", "stderr.txt"):
        (dest / name).unlink(missing_ok=True)
    env = dict(os.environ, PYTHONPATH=str(src))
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
    cases = [c for c in b40.all_cases() if not only or c in only]
    with ProcessPoolExecutor(4) as pool:
        for case, rc, seconds in pool.map(run_one, [(label, config, c) for c in cases]):
            print("%-16s rc=%s %.0fs" % (case, rc, seconds), flush=True)


def fork_path(label, case):
    path = BASE / label / case / "fork_info.json"
    return json.loads(path.read_text())["counts"] if path.exists() else None


def compare(label_a, label_b):
    import probe_speed_diffs
    cases = sorted(p.name for p in (BASE / label_a).iterdir() if p.is_dir() and (BASE / label_b / p.name).is_dir())
    differing, classes, lines = [], {}, 0
    paths = {}
    stderr_cases = []
    for case in cases:
        counts = fork_path(label_b, case)
        if counts is not None:
            key = "forked" if counts.get("forked") else "serial: " + ", ".join(sorted(counts)) if counts else "no build"
            paths.setdefault(key, []).append(case)
        stderr = BASE / label_b / case / "stderr.txt"
        if stderr.exists() and stderr.read_text().strip():
            stderr_cases.append(case)
        result = probe_speed_diffs.diff_folders(BASE / label_a / case, BASE / label_b / case, "t")
        n = probe_speed_diffs.total(result)
        if n:
            differing.append(case)
            lines += n
            for filename, (count, pairs) in result.items():
                for klass, la, lb in pairs:
                    classes.setdefault((filename, klass), []).append((case, la, lb))
            print("== %s: %d lines (%s)" % (case, n, ", ".join("%s %d" % (f, c) for f, (c, _) in result.items() if c)))
    print("%s against %s: %d cases compared, %d differ (%d lines of the diff, - and +)" % (
        label_b, label_a, len(cases), len(differing), lines))
    for key, names in sorted(paths.items()):
        print("  paths of %s: %s: %d cases" % (label_b, key, len(names)))
    print("  cases with something on the standard error: %s" % (stderr_cases or "none"))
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
