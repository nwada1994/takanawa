"""Step R-4: the input of docs/findings/linear-constraints.md without restraints and with DAMP 1000 (`basic_damp1000conv` of
probe_linear_compare.py: a U coded with a free variable, 150 cycles, a space group with an inversion centre) against SHELXL, with the
final covariance damped (I-22): FVAR 2 had su 0.00040 (shelxl) and 0.000665 (takanawa without the damping).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_damp.py [CASE ...]

CASE: as in probe_linear_compare.run (default basic_damp1000conv).  SHELXL goes through r4_plugin (a real run is in out/r4/shelxl-runs.log)."""
import sys
import tempfile
from pathlib import Path

import probe_linear_compare as probe
import r4_plugin       # noqa: F401
from takanawa.dev import compare

for case in sys.argv[1:] or ["basic_damp1000conv"]:
    with tempfile.TemporaryDirectory() as root:
        result = probe.run(case, Path(root))
    print("##", case)
    print(compare.format_comparison(result, all_rows=case == "basic_damp1000conv"))
