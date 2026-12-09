"""Which classes do not fit one scale c between takanawa's merged values and shelxl's LIST 4.

For each c near the one the .fcf allows (12.68175), count the classes where
|c * takanawa - shelxl| exceeds the 0.005 of the two-decimal print, separately for Fo^2 and
sigma.  Prints the counts at the ends of the sweep, the best c, and the classes with the
largest excess at the best c (the raw measurements of each).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fo4sig_scale.py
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
    best = None
    for c in np.linspace(12.681740, 12.681780, 401):
        ef = np.abs(c * fo_t - fo_s) - 0.005
        es = np.abs(c * sg_t - sg_s) - 0.005
        n_f, n_s = int((ef > 1e-9).sum()), int((es > 1e-9).sum())
        if best is None or n_f + n_s < best[1] + best[2]:
            best = (c, n_f, n_s, ef.max(), es.max())
        if abs(c - 12.681748) < 1e-9 or abs(c - 12.681774) < 1e-9:
            print("c = %.6f: Fo^2 misfits %d (max excess %.5f), sigma misfits %d (max excess %.5f)"
                  % (c, n_f, ef.max(), n_s, es.max()))
    print("best c = %.6f: Fo^2 misfits %d, sigma misfits %d, max excess Fo^2 %.5f sigma %.5f"
          % best)
    c = best[0]
    for name, t, s in (("Fo^2", fo_t * c, fo_s), ("sigma", sg_t * c, sg_s)):
        ex = np.abs(t - s) - 0.005
        for i in np.argsort(-ex)[:5]:
            if ex[i] <= 0:
                break
            k = keys[i]
            raws = raw_by_key.get(k, [])
            print("  %s excess %.5f at %s: takanawa*c %.5f shelxl %.2f; raw %s" % (
                name, ex[i], sh[k][0], t[i], s[i],
                " ".join("(%.2f,%.2f)" % r for r in raws)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
