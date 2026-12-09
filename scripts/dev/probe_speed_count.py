"""Count and time the direct sums of the structure factors and the inverses of the normal matrix of one run
(step P-2 speed work).

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_count.py NAME THREADS

Run in a folder that holds NAME.ins and NAME.hkl (probe_speed_prepare.py makes them).  `job.run` makes
NAME.res, NAME.lst, NAME.fcf as the takanawa command does; the calls of `dwcut.structure_factors` (the
direct sum of cctbx: the Fourier map, the .fcf, the R1 after merging) and of the inverse of the normal
matrix (scitbx's `inverse_of_u_transpose_u`, and LAPACK's dpotri of takanawa.inverse where there is one) are
counted with the seconds they took.  Run with the src of main and of the P-2 branch to see what the step removed.
"""

from __future__ import annotations

import os
import sys
import time


def counted(module, name, record, label, size=None):
    original = getattr(module, name)

    def wrapper(*args, **kwargs):
        started = time.perf_counter()
        try:
            return original(*args, **kwargs)
        finally:
            record.append((label, time.perf_counter() - started, size(*args) if size else None))
    setattr(module, name, wrapper)


def main(argv):
    name, threads = argv[0], int(argv[1])
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[var] = str(threads)
    import scitbx.linalg
    from takanawa import dwcut, job
    record = []
    counted(dwcut, "structure_factors", record, "direct sum", lambda ms, xs, held=None: ms.indices().size())
    counted(scitbx.linalg, "inverse_of_u_transpose_u", record, "inverse (scitbx)", lambda packed: packed.size())
    try:
        from takanawa import inverse
    except ImportError:         # main, before step P-2
        inverse = None
    if inverse is not None:
        counted(inverse, "inverse_of_packed_u", record, "inverse (dpotri)", lambda factor: factor.size)
    started = time.perf_counter()
    with open("stdout.txt", "w", encoding="latin-1") as stream:
        job.run(name, threads=threads, stream=stream, flags={"t": threads})
    print("%s -t%d: job.run %.2f s" % (name, threads, time.perf_counter() - started))
    for label in ("direct sum", "inverse (scitbx)", "inverse (dpotri)"):
        rows = [(seconds, size) for kind, seconds, size in record if kind == label]
        if rows:
            print("%-18s %3d calls, %7.2f s, the sizes %s" % (
                label, len(rows), sum(s for s, _ in rows), sorted({size for _, size in rows})[:6]))


if __name__ == "__main__":
    main(sys.argv[1:])
