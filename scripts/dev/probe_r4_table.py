"""Step R-4: the su of the new comparisons (probe_r4_compare.py) of main and the branch next to SHELXL's, for every su that is outside the
criteria in either, with the difference in A along the axis (out/r4/cmp-main and out/r4/cmp).

    PYTHONPATH=src env/bin/python scripts/dev/probe_r4_table.py CASE [CASE ...]"""
import re
import sys
from pathlib import Path

from cctbx import uctbx

OUT = Path(__file__).resolve().parents[2] / "out" / "r4"
ROW = re.compile(r"\| ([^|]+?) \| (\S+) \| (\S+) \| (\S+)[^|]*\| (\*\*no\*\*|yes|-) \|")


def read(which, case):
    d = OUT / which / case
    cell = None
    for line in (d / "shelxl" / "cmp.ins").read_text(encoding="latin-1").splitlines():
        if line.startswith("CELL"):
            cell = uctbx.unit_cell(tuple(float(w) for w in line.split()[2:8]))
    rows = {}
    for line in (d / "comparison.md").read_text().splitlines():
        m = ROW.match(line)
        if m:
            try:
                rows[m.group(1)] = (float(m.group(2)), float(m.group(3)), m.group(5) == "**no**")
            except ValueError:
                pass
    return cell, rows


def main(cases):
    print("%-18s %-10s %9s %9s %9s %9s %9s" % ("case", "item", "shelxl", "main", "branch", "main A", "branch A"))
    for case in cases:
        cell, branch = read("cmp", case)
        _, main_rows = read("cmp-main", case)
        for item, (shelxl, t, bad) in branch.items():
            m = main_rows.get(item)
            if not (bad or (m and m[2])) or not item.endswith(" su"):
                continue
            axis = item.split()[1]
            length = cell.parameters()["xyz".index(axis)] if axis in "xyz" else float("nan")
            print("%-18s %-10s %9.2g %9s %9.2g %9s %9.5f" % (case, item[:-3], shelxl, "%.2g" % m[1] if m else "-", t,
                                                           "%+.5f" % ((m[1] - shelxl) * length) if m else "-", (t - shelxl) * length))


if __name__ == "__main__":
    main(sys.argv[1:])
