"""COD 2237875 (Cc): the one Q peak of 20 that does not pair (step 29, docs/findings/qpeaks-near-atoms.md section 3).

One shelxl run is enough (the saved run of probe_qpeaks_centric.py is read again): the list of shelxl, of
takanawa (its own refinement, its own grid, which is shelxl's here), the list of the map made from shelxl's own
.fcf (the grid and the finding of the peaks, without takanawa's refinement) and of the map made from takanawa's
.fcf.  For the peak that does not pair, the height, the nearest peak of the other list and the distances.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_cc.py DIR      # DIR has shelxl/t.* and takanawa/t.*
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def main(directory):
    from takanawa import fourier
    from takanawa.dev import fourier_check as fc
    from takanawa.shelx import build
    base = Path(directory)
    text = lambda *p: base.joinpath(*p).read_text(encoding="latin-1")
    res_s, res_t = text("shelxl", "t.res"), text("takanawa", "t.res")
    xs = fourier.output_structure(build.build(res_s))
    grid = fc.printed_grid(text("shelxl", "t.lst"))
    ops = fc.operators_of(res_s)
    qs, qt = fc.q_lines(res_s), fc.q_lines(res_t)
    lists = {
        "takanawa (its refinement, its grid)": qt,
        "map of shelxl's .fcf on shelxl's grid": fc.FcfMap(text("shelxl", "t.fcf"), xs, grid, ops).peaks(40),
        "map of takanawa's .fcf on shelxl's grid": fc.FcfMap(text("takanawa", "t.fcf"), xs, grid, ops).peaks(40),
    }
    print("grid", grid.printed(), "same as takanawa's:", fc.same_grid(grid, fc.printed_grid(text("takanawa", "t.lst"))))
    for name, other in lists.items():
        r = fc.compare_peak_lists(qs, other, xs, count=20)
        r2 = fc.compare_peak_lists(qs, other, xs, position_tolerance=0.2, count=20)
        print("%-42s %2d/20 paired, largest difference %.3f e/A^3 and %.4f A; at 0.2 A %2d/20, %.4f A" % (
            name, len(r.pairs), r.max_d_height, r.max_d_position, len(r2.pairs), r2.max_d_position))
        for i in r.only_shelxl:
            p = r.shelxl[i]
            near = min(r.takanawa, key=lambda q: float(fourier.image_distances(q.frac, [p.frac], xs.space_group(), xs.unit_cell())[0]))
            d = float(fourier.image_distances(near.frac, [p.frac], xs.space_group(), xs.unit_cell())[0])
            atom = fourier.nearest_atom(p.frac, xs)
            print("   shelxl %s %.2f at %s (%.3f A from %s); the nearest peak of the other list: %s %.2f, %.4f A away" % (
                p.name, p.height, p.frac, atom[0], atom[1], near.name, near.height, d))
    # the maps themselves: size of the difference and the flatness at the peak that does not pair
    ms = fc.FcfMap(text("shelxl", "t.fcf"), xs, grid, ops)
    mt = fc.FcfMap(text("takanawa", "t.fcf"), xs, grid, ops)
    inner = (slice(1, -1),) * 3
    diff = (mt.values - ms.values)[inner]
    print("maps: std %.4f e/A^3; takanawa - shelxl: std %.5f, max %.4f" % (ms.values[inner].std(), diff.std(), np.abs(diff).max()))


if __name__ == "__main__":
    main(sys.argv[1])
