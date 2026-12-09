"""Step R-2: CCDC 2333601 (ACTA dropped, L.S. 20) against SHELXL with a prototype of the origin-fixing row
(probe_r2_prototype.py), compared row by row as in step R-1 (probe_negative_part_ccdc.full).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r2_ccdc.py VARIANT [WEIGHT]

VARIANT: none | diag | diag+damp | damp.  Writes out/r2/ccdc-VARIANT/.  SHELXL is run through the cache of
the plugin (the R-1 run of this input is in it; a real run is counted in out/r2/shelxl-runs.log).
"""
import json
import sys
from pathlib import Path

import probe_negative_part_ccdc as R1
import probe_r2_prototype as proto
import r2_plugin                      # noqa: F401  (SHELXL through the cache of step R-2)

OUT = Path(__file__).resolve().parents[2] / "out" / "r2"


def main(variant, weight=1.0):
    proto.install(variant, weight)
    R1.OUT = OUT
    R1.CACHE = OUT / "shelxl-cache"
    R1.RUN_LOG = OUT / "shelxl-runs.log"
    R1._installed.append(True)        # keep r2_plugin's shelxl.run; R1.install() must not replace it
    R1.install()
    from takanawa import job
    R1.job.refine_files = R1._capturing
    ins, hkl = R1.ccdc_input()
    wd = OUT / ("ccdc-" + variant + ("" if weight == 1.0 else "-w%g" % weight))
    wd.mkdir(parents=True, exist_ok=True)
    summary = R1.full(ins, hkl, wd)
    keep = {k: summary[k] for k in ("rows", "parameters", "restraints", "max shift/su, last cycle", "R1(Fo>4sig)",
                                    "wR2", "GooF", "Restrained GooF", "undecidable_su")}
    print(json.dumps(keep, indent=1, default=str))


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
