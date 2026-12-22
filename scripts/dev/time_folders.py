"""Time two takanawa executables on the same inputs, one after the other, and check that they give the same output (a tool
for hand use: .github/workflows/build.yml does not run it; the times of docs/findings/ci-build.md, section 13, are from it).

    python scripts/dev/time_folders.py BEFORE AFTER [CIF[@LINE]...] [--list FILE] [--repeat N] [-t N ...] [--work DIR]

Each input is written once for each executable (as compare_binary.py does), and the two executables are started in turn, N times
each (default 5), in the environment of compare_binary.py (no conda env).  The table has the median and the smallest wall
time in seconds of each, and `same` when the .res, .lst, .fcf and the standard output of the last runs are the same except for
the time and memory lines.  The first run of each executable is not counted: it loads the files from disk (the folder of an
executable that was just built may not be in the cache of the system).  The exit code is 1 when an output differs or a run stops.
"""

from __future__ import annotations

import argparse
import statistics
import sys
from pathlib import Path

from compare_binary import REPO, check, compare, executable_environment, figures, run, write_inputs
from takanawa.dev import cifref


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("before")
    parser.add_argument("after")
    parser.add_argument("cif", nargs="*", help="a SHELXL CIF, or CIF@LINE: with the instruction LINE put before HKLF")
    parser.add_argument("--list", help="a file of CIF[@LINE], one per line")
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("-t", "--threads", type=int, action="append", help="the -t of the runs (default 1; may be repeated)")
    parser.add_argument("--work", default="out/time_folders")
    args = parser.parse_args(argv)
    inputs = list(args.cif)
    if args.list:
        for line in Path(args.list).read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                inputs.append(line)
    if not inputs:
        parser.error("no input: give CIF files or --list")
    commands = {"before": [str(Path(args.before).resolve())], "after": [str(Path(args.after).resolve())]}
    env = executable_environment()
    work = Path(args.work).resolve()
    print("| structure | reflections | parameters | -t | before median s | after median s | before min s | after min s | result |")
    print("|---|---|---|---|---|---|---|---|---|")
    problems = 0
    for item in inputs:
        path, _, extra_line = item.partition("@")
        cif = Path(path) if Path(path).exists() else REPO / path
        name = cif.stem
        label = name + ("+" + "_".join(extra_line.split()) if extra_line else "")
        (deposit,) = cifref.read_deposits(cif.resolve())
        for threads in args.threads or [1]:
            folders = {key: work / label / ("t%d" % threads) / key for key in commands}
            for folder in folders.values():
                write_inputs(name, deposit, folder, extra_line or None)
            seconds = {key: [] for key in commands}
            stopped = []
            for turn in range(args.repeat + 1):
                for key in commands:
                    code, taken = run(commands[key], name, folders[key], threads, env)
                    ok, reason = check(folders[key], name)
                    if code != 0 or not ok:
                        stopped.append("%s stopped (exit %d): %s" % (key, code, reason))
                    if turn:
                        seconds[key].append(taken)
            count, shown = (0, []) if stopped else compare(folders["before"], folders["after"], name)
            result = "; ".join(stopped) if stopped else "same" if count == 0 else "%d differing lines" % count
            problems += bool(stopped) or count != 0
            reflections, parameters = figures(folders["before"], name)
            print("| %s | %s | %s | %d | %.2f | %.2f | %.2f | %.2f | %s |" % (
                label, reflections, parameters, threads, statistics.median(seconds["before"]), statistics.median(seconds["after"]),
                min(seconds["before"]), min(seconds["after"]), result))
            for line in shown:
                print("    " + line)
            sys.stdout.flush()
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
