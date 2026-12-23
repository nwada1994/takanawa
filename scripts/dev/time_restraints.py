"""The time that a run of takanawa spends on its restraints, by function (docs/findings/restraint-speed.md).

    PYTHONPATH=src env/bin/python scripts/dev/time_restraints.py NAME [takanawa options]     e.g.  ... NAME -t6

Runs `takanawa NAME ...` in the current folder and wraps the functions that read the restraints (compile_*), make their rows
(evaluate_*, Context) and add them to the normal matrix (Rows.add_to), with a timer; the table goes to the standard error at
the end.  Their sum is "the restraint part" of the run.  The functions that do not exist in a version of takanawa are left out,
so the same script times an older source (PYTHONPATH of a copy of it).
"""
import collections
import resource
import sys
import time

from takanawa import cli, restraints

TIMES = collections.defaultdict(lambda: [0.0, 0])
NAMES = ("compile_distances compile_sadi compile_chiv compile_flat compile_sump compile_delu compile_rigu compile_similar_adp "
         "evaluate_distances evaluate_chiv evaluate_sump evaluate_delu evaluate_rigu evaluate_similar_adp evaluate_flat "
         "evaluate_equivalent_distances").split()


def timed(owner, name, label):
    function = getattr(owner, name, None)
    if function is None:
        return

    def wrapper(*args, **kwargs):
        start = time.perf_counter()
        try:
            return function(*args, **kwargs)
        finally:
            entry = TIMES[label]
            entry[0] += time.perf_counter() - start
            entry[1] += 1
    setattr(owner, name, wrapper)


def main():
    for name in NAMES:
        timed(restraints, name, name)
    timed(restraints.Rows, "add_to", "Rows.add_to")
    if hasattr(restraints, "Context"):
        timed(restraints.Context, "__init__", "Context()")
    start = time.perf_counter()
    status = 0
    try:
        cli.main()
    except SystemExit as stop:
        status = stop.code
    wall = time.perf_counter() - start
    total = 0.0
    for label, (seconds, calls) in sorted(TIMES.items(), key=lambda item: -item[1][0]):
        print("%-34s %8.3f s %6d" % (label, seconds, calls), file=sys.stderr)
        total += seconds
    print("%-34s %8.3f s" % ("RESTRAINT TOTAL", total), file=sys.stderr)
    print("%-34s %8.3f s" % ("WALL (cli.main)", wall), file=sys.stderr)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss       # (bytes on macOS, kilobytes on Linux)
    print("maxrss MB %.0f" % (peak / 1024 ** 2 if sys.platform == "darwin" else peak / 1024), file=sys.stderr)
    return status


if __name__ == "__main__":
    sys.exit(main())
