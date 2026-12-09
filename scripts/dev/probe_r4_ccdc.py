"""Step R-4: CCDC 2333601 (ACTA dropped, L.S. 20) against SHELXL with the product's origin rows (src/takanawa/origin.py),
compared row by row as in step R-2 (probe_r2_ccdc.py) and step R-1 (probe_negative_part_ccdc.full).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_ccdc.py [NAME [VARIANT]]

Writes out/r4/ccdc-NAME/ (NAME: product).  VARIANT (probe_r2_prototype.py: diag, diag+damp, smtbx, ...) runs the prototype of
step R-2 instead of the product's rows.  SHELXL is run through r4_plugin.py (the R-1 run of this input is in the cache of
step R-2; a real run is counted in out/r4/shelxl-runs.log).
"""
import json
import sys
from pathlib import Path

import probe_negative_part_ccdc as R1
import r4_plugin                      # noqa: F401  (SHELXL through the cache of step R-4)

OUT = Path(__file__).resolve().parents[2] / "out" / "r4"


def main(name="product", variant=None):
    if variant:
        import probe_r2_prototype as proto
        proto.install(variant)
    R1.OUT = OUT
    R1.CACHE = OUT / "shelxl-cache"
    R1.RUN_LOG = OUT / "shelxl-runs.log"
    R1._installed.append(True)        # keep r4_plugin's shelxl.run; R1.install() must not replace it
    R1.install()
    from takanawa import job
    R1.job.refine_files = R1._capturing
    ins, hkl = R1.ccdc_input()
    wd = OUT / ("ccdc-" + name)
    wd.mkdir(parents=True, exist_ok=True)
    summary = R1.full(ins, hkl, wd)
    keep = {k: summary[k] for k in ("rows", "parameters", "restraints", "max shift/su, last cycle", "R1(Fo>4sig)",
                                    "wR2", "GooF", "Restrained GooF", "undecidable_su")}
    print(json.dumps(keep, indent=1, default=str))


if __name__ == "__main__":
    main(*sys.argv[1:3])
