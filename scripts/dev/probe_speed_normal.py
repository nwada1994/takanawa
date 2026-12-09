"""The normal matrix and the right-hand side of one build, product against prototypes (step P-3).

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_normal.py NAME THREADS [--save FILE] [--against FILE]

Run in a folder with NAME.ins and NAME.hkl.  The refinement is built once with L.S. 0 and a cycle's
objective-only pass is done (as probe_speed_kernel.py does), then `data_normal_equations` is made by

    m     the product's function (BLAS threads = THREADS)
    m'    the product's function again (is it reproducible?)
    c     the prototype's serial copy (the product's loop, numpy `design.T @ design`)
    cn    the same with the sums of the right-hand side made by numpy for a block (step P-0's form)
    f4    forked, 4 workers          f8    forked, 8 workers
    a     Accelerate's cblas_dsyrk, serial        fa8   forked, 8 workers, Accelerate in the workers

and the packed upper triangle of the normal matrix and the right-hand side of each are compared with m:
the largest absolute difference, the largest value, and the relative difference (the first over the second;
the same measure as step P-0's `2.3e-15` and `1e-10`), and whether the arrays are identical.
`--save FILE` keeps m (an .npz); `--against FILE` compares m with a kept one (the product at another THREADS).
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def report(label, np, ref, other):
    (rp, rr), (op, orr) = ref, other
    out = []
    for what, a, b in (("normal", rp, op), ("rhs", rr, orr)):
        diff = float(np.max(np.abs(a - b)))
        top = float(np.max(np.abs(a)))
        out.append("%s: max|diff| %.3g, max|value| %.3g, relative %.3g%s" % (
            what, diff, top, diff / top, " (identical)" if np.array_equal(a, b) else ""))
    print("%-5s %s" % (label, "; ".join(out)), flush=True)


def main(argv):
    name, threads = argv[0], int(argv[1])
    save = argv[argv.index("--save") + 1] if "--save" in argv else None
    against = argv[argv.index("--against") + 1] if "--against" in argv else None
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[var] = str(threads)
    os.environ["VECLIB_MAXIMUM_THREADS"] = str(threads)
    import numpy as np
    from cctbx.array_family import flex
    from takanawa import normal_eqns
    import smtbx_refinement_least_squares_ext as ext
    ext.build_normal_equations.available_threads = threads
    import probe_speed_kernel as kernel
    import probe_speed_proto as proto
    refinement = kernel.build_refinement(name)
    ls = kernel.cycle_ls(refinement)
    print("%s -t%d: reflections %d, independent parameters %d" % (
        name, threads, ls.observations.fo_sq.size(), ls.reparametrisation.n_independents), flush=True)

    def product(x):
        packed, rhs = normal_eqns.data_normal_equations(x)
        return packed.as_numpy_array(), rhs.as_numpy_array()

    started = time.perf_counter()
    m = product(ls)
    print("m     %.2f s" % (time.perf_counter() - started), flush=True)
    if save:
        np.savez(save, packed=m[0], rhs=m[1])
    if against:
        kept = np.load(against)
        report("m(%s)" % against.split("/")[-1], np, (kept["packed"], kept["rhs"]), m)
    report("m'", np, m, product(ls))
    variants = [("c", "numpy", 1, False), ("cn", "numpy", 1, True), ("f4", "numpy", 4, False),
                ("f8", "numpy", 8, False), ("f8n", "numpy", 8, True)]
    if sys.platform == "darwin":
        variants += [("a", "accelerate", 1, False), ("fa8", "accelerate", 8, False)]
    for label, syrk, workers, numpy_sums in variants:
        info = {}
        function = proto.make_data_normal_equations(np, flex, syrk, workers, info, numpy_sums)
        started = time.perf_counter()
        packed, rhs = function(ls)
        seconds = time.perf_counter() - started
        report(label, np, m, (packed.as_numpy_array(), rhs.as_numpy_array()))
        print("      %.2f s%s" % (seconds, " (workers' BLAS threads %s)" % info["worker_blas_threads"]
                                 if "worker_blas_threads" in info else ""), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
