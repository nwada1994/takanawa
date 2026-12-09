"""The automatic grid of takanawa against the grids shelxl printed in the listings that earlier
probes left under a directory (step 29, docs/findings/qpeaks-centric.md).  No shelxl run: each
`name.lst` that says `FMAP and GRID set by program` is paired with the `name.res` (or `.ins`) next
to it for the cell and the symmetry, and with its `.fcf` (the resolution of the data) or the
`Max. 2-theta` line of the listing for d_min.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_centric_grids.py DIR [DIR ...] [--json out.json]

Prints the number of distinct (space group, cell, d_min, grid) cases, how many of them takanawa's
automatic grid reproduces, and the cases that differ.
"""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path


def _text(path):
    return Path(path).read_text(encoding="latin-1")


def d_min_of(lst, fcf, wavelength):
    if fcf is not None:
        m = re.search(r"_reflns_d_resolution_high\s+(\S+)", fcf)
        if m:
            return float(m.group(1))
    m = re.search(r"Max\. 2-theta =\s*([\d.]+)", lst)
    if m:
        return wavelength / (2.0 * math.sin(math.radians(float(m.group(1)) / 2.0)))
    return None


def collect(roots):
    from takanawa.dev import fourier_check as fc
    from takanawa.shelx import build, insfile
    seen = {}
    for root in roots:
        for lst_path in sorted(Path(root).rglob("*.lst")):
            try:
                lst = _text(lst_path)
            except OSError:
                continue
            if "SHELXL -  CRYSTAL STRUCTURE REFINEMENT" not in lst[:400]:
                continue                       # takanawa's own listings are not shelxl's grids
            if "FMAP and GRID set by program" not in lst:
                continue
            grid = fc.printed_grid(lst)
            if grid is None:
                continue
            stem = lst_path.with_suffix("")
            src = None
            for ext in (".res", ".ins"):
                if stem.with_suffix(ext).exists():
                    src = stem.with_suffix(ext)
                    break
            if src is None:
                continue
            try:
                ins = insfile.read(_text(src))
                cs = build.crystal_symmetry(ins)
            except Exception:
                continue
            fcf_path = stem.with_suffix(".fcf")
            d_min = d_min_of(lst, _text(fcf_path) if fcf_path.exists() else None,
                             ins.wavelength)
            if d_min is None:
                continue
            group = cs.space_group()
            key = (str(cs.space_group_info()), tuple(round(x, 3) for x in cs.unit_cell().parameters()),
                   round(d_min, 3), grid.printed())
            if key not in seen:
                seen[key] = dict(space_group=key[0], cell=key[1], d_min=d_min, grid=key[3],
                                 xyz=sorted(op.as_xyz() for op in group.all_ops()), path=str(lst_path))
    return list(seen.values())


def takanawa_grid(case):
    from cctbx import sgtbx, uctbx
    from takanawa import grids
    group = sgtbx.space_group()
    for xyz in case["xyz"]:
        group.expand_smx(sgtbx.rt_mx(xyz))
    return grids.automatic_grid(group, uctbx.unit_cell(case["cell"]), case["d_min"])


def main(args):
    roots = [a for a in args if not a.startswith("--") and not a.endswith(".json")]
    cases = collect(roots)
    same = 0
    rows = []
    for c in cases:
        g = takanawa_grid(c)
        c["takanawa"] = g.printed()
        pa, pb = c["grid"], c["takanawa"]
        c["same"] = (pa[0], tuple(pa[3])) == (pb[0], tuple(pb[3])) and all(
            abs(x - y) <= 0.0015 for u, v in ((pa[1], pb[1]), (pa[2], pb[2])) for x, y in zip(u, v))
        same += c["same"]
        rows.append(c)
    print("%d distinct cases, %d the same grid" % (len(cases), same))
    for c in rows:
        if not c["same"]:
            print("DIFF %-12s %s d_min %.3f shelxl %s takanawa %s" % (
                c["space_group"].replace(" ", ""), c["cell"], c["d_min"], c["grid"], c["takanawa"]))
    if "--json" in args:
        Path(args[args.index("--json") + 1]).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
