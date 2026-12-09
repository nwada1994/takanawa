"""The two classes where takanawa and shelxl disagree on Fo > 4 sigma (COD 1572657).

1. The scale c between shelxl's LIST 4 .fcf (Fo^2, sigma written to two decimals) and
   takanawa's merged values: c must satisfy |c * takanawa - shelxl| <= 0.005 for every class,
   for Fo^2 and for sigma.  The interval is printed next to 1 / FVAR1^2 (the osf of the .res).
2. Exact ties: classes where Fo^2 - 2 sigma is exactly zero in takanawa's double precision
   (a single measurement read as Fo^2 = 2 sigma).  Their shelxl values, and the outcome of
   the count under a few other arithmetics (amplitude form F > 4 sigma(F), single precision,
   scaled or not).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fo4sig_tie.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_fo4sig_boundary import (TAK_INS, HKL, LIST4,  # noqa: E402
                                   takanawa_merged, read_list4)
from takanawa import reflections  # noqa: E402


def main():
    raw, merged, report, sg = takanawa_merged(TAK_INS.read_text(encoding="latin-1"),
                                              HKL.read_text(encoding="latin-1"))

    def key(h):
        return reflections.representative(tuple(int(v) for v in h), sg, friedel=True)

    tk = {key(h): (float(a), float(s)) for h, a, s in
          zip(merged.indices(), merged.data(), merged.sigmas())}
    raw_by_key = {}
    for h, a, s in zip(raw.indices(), raw.data(), raw.sigmas()):
        raw_by_key.setdefault(key(h), []).append((float(a), float(s)))
    sh = {key(h): (h, v) for h, v in read_list4(LIST4).items()}
    keys = sorted(set(tk) & set(sh))
    fo_t = np.array([tk[k][0] for k in keys])
    sg_t = np.array([tk[k][1] for k in keys])
    fo_s = np.array([sh[k][1][1] for k in keys])
    sg_s = np.array([sh[k][1][2] for k in keys])

    # 1. scale interval: lo <= c <= hi from every class with a positive value
    def interval(x_t, x_s):
        pos = x_t > 0
        lo = (x_s[pos] - 0.005) / x_t[pos]
        hi = (x_s[pos] + 0.005) / x_t[pos]
        return lo.max(), hi.min()

    lo_f, hi_f = interval(fo_t, fo_s)
    lo_s, hi_s = interval(sg_t, sg_s)
    lo, hi = max(lo_f, lo_s), min(hi_f, hi_s)
    print("scale from Fo^2:  [%.6f, %.6f]" % (lo_f, hi_f))
    print("scale from sigma: [%.6f, %.6f]" % (lo_s, hi_s))
    print("common interval:  [%.6f, %.6f] %s" % (lo, hi, "" if lo <= hi else "EMPTY"))
    print("1 / 0.28081^2 = %.6f (FVAR1 printed to 5 decimals: 1/0.280805^2 = %.6f, 1/0.280815^2 = %.6f)"
          % (1 / 0.28081 ** 2, 1 / 0.280805 ** 2, 1 / 0.280815 ** 2))

    # 2. exact ties in takanawa's arithmetic
    margin = fo_t - 2 * sg_t
    ties = [i for i in range(len(keys)) if margin[i] == 0.0]
    near = [i for i in range(len(keys)) if 0 < abs(margin[i]) < 2e-3]
    print("\nexact ties (margin == 0 in double): %d" % len(ties))
    for i in ties:
        k = keys[i]
        print("  key %s shelxl %s  raw %s  fo2_t %.6f sig_t %.6f  shelxl %.2f %.2f"
              % (k, sh[k][0], raw_by_key[k], fo_t[i], sg_t[i], fo_s[i], sg_s[i]))
    print("near ties (0 < |margin| < 2e-3): %d" % len(near))
    for i in near:
        k = keys[i]
        print("  key %s raw %s margin_t %+.6f" % (k, raw_by_key[k], margin[i]))

    # the count under a few arithmetics (scale c = 1/FVAR1^2, as the .fcf is)
    c = 1 / 0.28081 ** 2
    base = int((margin > 1e-9 * np.abs(fo_t)).sum())
    print("\ncount, takanawa rule (double, no scale): %d" % base)
    variants = (("double, unscaled", fo_t, sg_t, np.float64),
                ("double, scaled by c", fo_t * c, sg_t * c, np.float64),
                ("single, unscaled", fo_t, sg_t, np.float32),
                ("single, scaled by c", fo_t * c, sg_t * c, np.float32))
    for name, fo2, s2, dt in variants:
        fo2 = fo2.astype(dt)
        s2 = s2.astype(dt)
        m = fo2 - dt(2) * s2
        print("  algebraic  %-22s %d" % (name, int((m > 1e-9 * np.abs(fo2)).sum())))
    # amplitude form: F > 4 sigma(F) with sigma(F) = sigma(F^2) / (2 F)
    for name, fo2, s2, dt in variants:
        fo2 = fo2.astype(dt)
        s2 = s2.astype(dt)
        with np.errstate(divide="ignore", invalid="ignore"):
            F = np.sqrt(np.maximum(fo2, 0)).astype(dt)
            sF = (s2 / (dt(2) * F)).astype(dt)
            gt = (F > dt(4) * sF) & (fo2 > 0)
        print("  amplitude  %-22s %d" % (name, int(gt.sum())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
