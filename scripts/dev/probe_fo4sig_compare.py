"""Reproduce the Fo > 4 sigma count of COD 1572657: shelxl against takanawa.

Runs the same comparison as tests/shelxl/test_cod.py (ACTA removed, L.S. 10) on
tests/data/cod/extra/1572657.cif, and prints the summary.  Everything written goes to
out/i1-count/ (not in git).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fo4sig_compare.py [workdir]
"""

import sys
from pathlib import Path

from takanawa.dev import cifref, compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
CIF = ROOT / "tests" / "data" / "cod" / "extra" / "1572657.cif"


def main(argv):
    workdir = Path(argv[1]) if len(argv) > 1 else ROOT / "out" / "i1-count" / "compare"
    workdir.mkdir(parents=True, exist_ok=True)
    d = cifref.read_deposit(CIF)
    ins = shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=10)
    (workdir / "1572657.ins.txt").write_text(ins, encoding="latin-1")
    c = compare.compare(ins, d.hkl_text, workdir, name="1572657", mem="2g")
    print(compare.format_comparison(c, all_rows=True))
    return 0 if not c.failures else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
