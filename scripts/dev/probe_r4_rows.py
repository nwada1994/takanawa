"""Step R-4: the rows outside the criteria of the comparisons that probe_r4_compare.py wrote (out/r4/cmp*/CASE/comparison.md), with the
difference in units of the row's tolerance and, for a su, in A (the cell of the .ins of SHELXL's run).

    PYTHONPATH=src env/bin/python scripts/dev/probe_r4_rows.py [cmp|cmp-main] CASE [CASE ...]"""
import re
import sys
from pathlib import Path

from cctbx import uctbx

OUT = Path(__file__).resolve().parents[2] / "out" / "r4"


def cell_of(case_dir):
    for line in (case_dir / "shelxl" / "cmp.ins").read_text(encoding="latin-1").splitlines():
        if line.startswith("CELL"):
            return uctbx.unit_cell(tuple(float(w) for w in line.split()[2:8]))


def rows(which, case):
    d = OUT / which / case
    cell = cell_of(d)
    out = []
    for line in (d / "comparison.md").read_text().splitlines():
        m = re.match(r"\| ([^|]+?) \| (\S+) \| (\S+) \| (\S+)[^|]*\| \*\*no\*\* \|", line)
        if not m:
            continue
        item, shelxl, takanawa, tolerance = m.groups()
        shelxl, takanawa, tolerance = float(shelxl), float(takanawa), float(tolerance)
        length = None
        words = item.split()
        if words[-1] == "su" and len(words) == 3 and words[1] in "xyz":
            length = cell.parameters()["xyz".index(words[1])]
        out.append((item, shelxl, takanawa, abs(shelxl - takanawa) / tolerance, abs(shelxl - takanawa) * length if length else None))
    return out


if __name__ == "__main__":
    which = sys.argv[1] if sys.argv[1] in ("cmp", "cmp-main") else "cmp"
    for case in sys.argv[1 + (sys.argv[1] in ("cmp", "cmp-main")):]:
        print("##", which, case)
        for item, s, t, e, a in rows(which, case):
            print("  %-12s shelxl %-9g takanawa %-10.4g %5.1f x tolerance %s" % (item, s, t, e, "" if a is None else "%.5f A" % a))
