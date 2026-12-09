"""Time shelxl runs for the step P-0 speed survey; one JSON line per run.

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_shelxl.py INDIR OUTDIR RESULTS NAME:THREADS...

INDIR/NAME/NAME.{ins,hkl} (probe_speed_prepare.py) is copied into OUTDIR/NAME_tN_shelxl/ and
`shelxl NAME -tN` is run there (SHELXL_MEM=2g) with one of the two shelxl lock files held
(takanawa.dev.shelxl.run).  The wall time includes the start of the virtual machine (about 1 s).
Recorded: the wall time, the rows of the `Time profile` and the `Total elapsed time` of NAME.lst,
and the final R1 line.  Only shelxl's output files are read.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import time
from pathlib import Path

from takanawa.dev import shelxl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_speed_run import parse_lst     # noqa: E402


def main(argv):
    indir, outdir, results = Path(argv[0]).resolve(), Path(argv[1]).resolve(), argv[2]
    for job in argv[3:]:
        name, threads = job.split(":")
        threads = int(threads)
        folder = outdir / ("%s_t%d_shelxl" % (name, threads))
        if folder.exists():
            shutil.rmtree(folder)
        folder.mkdir(parents=True)
        for suffix in (".ins", ".hkl"):
            shutil.copy(indir / name / (name + suffix), folder / (name + suffix))
        load = os.getloadavg()[0]
        started = time.perf_counter()
        result = shelxl.run(folder, name, ["-t%d" % threads], mem="2g")
        wall = time.perf_counter() - started
        profile, elapsed, r1 = parse_lst(folder / (name + ".lst"))
        record = {"name": name, "threads": threads, "exit": result.returncode, "wall": round(wall, 3),
                  "load_before": round(load, 2), "profile": profile, "profile_sum": round(sum(profile.values()), 2),
                  "elapsed": elapsed, "r1": r1, "folder": str(folder)}
        with open(results, "a") as f:
            f.write(json.dumps(record) + "\n")
        print("%s t%d: wall %.2f elapsed %s profile_sum %.2f" % (
            name, threads, wall, elapsed, record["profile_sum"]), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
