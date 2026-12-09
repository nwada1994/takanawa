"""How well the data fix the 6.5 A limit of SWAT (step 27b, review R5; no shelxl run).

1. The eight LIST 4 runs of probe_swat_formula.py (out/swat/formula): the rms relative error of
   the fit F_swat = A(s) F, with the spacing limited to dmax, for dmax from 6.45 to 6.55 A in steps
   of 0.01, and at 6.4935 A (s = 0.077) and 6.5065 A; the spacings of the reflections nearest to
   6.5 A (the longest at or below it and the shortest above it).
2. The cell and the number of reflections with d > 6.5 A of the deposits of the comparisons.

    PYTHONPATH=src env/bin/python scripts/dev/probe_swat_dmax.py
"""
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import probe_swat_formula as pf                              # noqa: E402
import probe_swat as ps                                       # noqa: E402
from takanawa.dev import cifref                               # noqa: E402
from takanawa.shelx import insfile                            # noqa: E402

DMAXS = [6.45, 6.46, 6.47, 6.48, 6.49, 6.4935, 6.50, 6.5065, 6.51, 6.52, 6.53, 6.54, 6.55]


def fit_row(name, base_name):
    words = pf.CASES[name][0].split()
    g, u = float(words[0]), float(words[1])
    cell = pf.cell_of(name)
    base, sw = pf.load(pf.OUT / base_name / "t.fcf"), pf.load(pf.OUT / name / "t.fcf")
    rms = []
    for dmax in DMAXS:
        err = n = 0
        for h, (fc2, _, _) in base.items():
            if h not in sw or fc2 < 5:
                continue
            s2 = max(pf.inv_d2(cell, h) / 4, 1 / (4 * dmax * dmax))
            a = 1 - g * math.exp(-8 * math.pi ** 2 * u * s2)
            err += ((a * a * fc2 - sw[h][0]) / fc2) ** 2
            n += 1
        rms.append(math.sqrt(err / n))
    spacings = sorted(1 / math.sqrt(pf.inv_d2(cell, h)) for h in base if h != (0, 0, 0))
    below = max(d for d in spacings if d <= 6.5)
    above = min(d for d in spacings if d > 6.5)
    return rms, below, above, sum(d > 6.5 for d in spacings), len(spacings)


def main():
    print("| run | " + " | ".join("%g" % d for d in DMAXS) + " | longest d <= 6.5 | shortest d > 6.5 | n (d > 6.5) |")
    for name in ("g8u5", "g5u2", "g5u12", "g8u5-cu", "g8u5-oblique"):
        base = "base-cu" if name.endswith("-cu") else "g8u5-oblique-base" if "oblique" in name else "base"
        rms, below, above, n_long, n = fit_row(name, base)
        print("| %s | " % name + " | ".join("%.1e" % x for x in rms)
              + " | %.4f | %.4f | %d of %d |" % (below, above, n_long, n))
    print()
    print("| deposit | cell | reflections | d > 6.5 A | longest d | with d between 6.4 and 6.6 A |")
    for number in ("2243923", "2023221", "2244173"):
        path = ps._deposit_path(number)
        d = cifref.read_deposit(path)
        cell = insfile.read(d.res_text).cell
        from cctbx import uctbx
        uc = uctbx.unit_cell(cell)
        ds = []
        for line in d.hkl_text.splitlines():
            try:
                h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            except ValueError:
                continue
            if (h, k, l) == (0, 0, 0):
                continue
            ds.append(uc.d(( h, k, l)))
        print("| COD %s | %s | %d | %d | %.2f | %d |" % (
            number, " ".join("%.3f" % c for c in cell), len(ds), sum(x > 6.5 for x in ds), max(ds),
            sum(6.4 < x < 6.6 for x in ds)))


if __name__ == "__main__":
    main()
