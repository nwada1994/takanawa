"""Is the outcome at an exact tie (Fo^2 = 2 sigma as read) decided by rounding?

For COD 1572657 the only exact tie is (-12, 4, 3), read as Fo^2 = 1.86, sigma = 0.93.
shelxl's count (2663) needs it counted, takanawa's double-precision rule does not.

This probe asks whether a single-precision outcome is a rule or a rounding accident:
- the scale c (shelxl's .fcf is on a scale c = 12.68175 +- 2e-6 of takanawa's values),
  swept over the interval the .fcf allows;
- several arithmetic paths (algebraic and amplitude F > 4 sigma(F), single or double,
  product rounded in double or in single);
- a set of exact ties of the same kind (x, x/2 as read) with their outcome over c.

    PYTHONPATH=src env/bin/python scripts/dev/probe_fo4sig_rounding.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_fo4sig_boundary import (TAK_INS, HKL, LIST4,  # noqa: E402
                                   takanawa_merged, read_list4)
from takanawa import reflections  # noqa: E402

F32, F64 = np.float32, np.float64


def classes():
    raw, merged, report, sg = takanawa_merged(TAK_INS.read_text(encoding="latin-1"),
                                              HKL.read_text(encoding="latin-1"))

    def key(h):
        return reflections.representative(tuple(int(v) for v in h), sg, friedel=True)

    tk = {key(h): (float(a), float(s)) for h, a, s in
          zip(merged.indices(), merged.data(), merged.sigmas())}
    sh = {key(h): v for h, v in read_list4(LIST4).items()}
    keys = sorted(set(tk) & set(sh))
    return (np.array([tk[k][0] for k in keys]), np.array([tk[k][1] for k in keys]), keys)


def test(path, fo2, s2, c):
    """True where the path counts Fo > 4 sigma (vector)."""
    if path == "alg_double":
        return (fo2 * c - 2 * (s2 * c)) > 1e-9 * np.abs(fo2 * c)
    if path == "alg_single_prod_double":
        a = (fo2 * c).astype(F32)
        s = (s2 * c).astype(F32)
        return (a - F32(2) * s) > 0
    if path == "alg_single_prod_single":
        a = fo2.astype(F32) * F32(c)
        s = s2.astype(F32) * F32(c)
        return (a - F32(2) * s) > 0
    if path == "amp_double":
        a, s = fo2 * c, s2 * c
        with np.errstate(divide="ignore", invalid="ignore"):
            F = np.sqrt(np.maximum(a, 0))
            return (F > 4 * (s / (2 * F))) & (a > 0)
    if path == "amp_single_prod_double":
        a = (fo2 * c).astype(F32)
        s = (s2 * c).astype(F32)
        with np.errstate(divide="ignore", invalid="ignore"):
            F = np.sqrt(np.maximum(a, F32(0))).astype(F32)
            sF = (s / (F32(2) * F)).astype(F32)
        return (F > F32(4) * sF) & (a > 0)
    if path == "amp_single_prod_single":
        a = fo2.astype(F32) * F32(c)
        s = s2.astype(F32) * F32(c)
        with np.errstate(divide="ignore", invalid="ignore"):
            F = np.sqrt(np.maximum(a, F32(0))).astype(F32)
            sF = (s / (F32(2) * F)).astype(F32)
        return (F > F32(4) * sF) & (a > 0)
    raise ValueError(path)


PATHS = ["alg_double", "alg_single_prod_double", "alg_single_prod_single",
         "amp_double", "amp_single_prod_double", "amp_single_prod_single"]


def main():
    fo_t, sg_t, keys = classes()
    tie = [i for i, k in enumerate(keys) if fo_t[i] - 2 * sg_t[i] == 0.0]
    print("classes %d, exact ties %s" % (len(keys), [keys[i] for i in tie]))
    base = test("alg_double", fo_t, sg_t, 1.0)
    print("takanawa count (alg_double, c = 1): %d" % int(base.sum()))

    cs = np.linspace(12.681740, 12.681780, 401)
    print("\nscale c in [%.6f, %.6f], %d values" % (cs[0], cs[-1], len(cs)))
    print("%-26s %10s %12s %s" % ("path", "count=2663", "tie counted", "classes changed vs alg_double (min,max)"))
    for p in PATHS:
        hits, tie_hits, changed = 0, 0, []
        for c in cs:
            g = test(p, fo_t, sg_t, c)
            n = int(g.sum())
            hits += n == 2663
            if tie:
                tie_hits += bool(g[tie[0]])
            changed.append(int((g != base).sum()))
        print("%-26s %10d %12d %s" % (p, hits, tie_hits, (min(changed), max(changed))))

    # without the scale: a few fixed arithmetic paths on the three known exact ties
    # (1572657's (1.86, 0.93) and the two in merging.md: 1.12/0.56, 3.6/1.8, not counted by shelxl)
    print("\nunscaled, exact ties (x, x/2): counted? by path")
    paths_unscaled = {
        "double, sigma as read": lambda x, s: x - 2 * s > 0,
        "double, sigma via sqrt(sigma^2)": lambda x, s: x - 2 * np.sqrt(s * s) > 0,
        "single, sigma via sqrt(sigma^2)": lambda x, s: F32(x) - F32(2) * np.sqrt(F32(s) * F32(s)) > 0,
        "double, Fo via sqrt then squared": lambda x, s: np.sqrt(x) * np.sqrt(x) - 2 * s > 0,
        "single, Fo via sqrt then squared": lambda x, s: np.sqrt(F32(x)) * np.sqrt(F32(x)) - F32(2) * F32(s) > 0,
        "double, amplitude F > 4 sigma(F)": lambda x, s: np.sqrt(x) > 4 * (s / (2 * np.sqrt(x))),
        "single, amplitude F > 4 sigma(F)": lambda x, s: np.sqrt(F32(x)) > F32(4) * (F32(s) / (F32(2) * np.sqrt(F32(x)))),
    }
    for name, fn in paths_unscaled.items():
        flags = [bool(fn(x, s)) for x, s in ((1.86, 0.93), (1.12, 0.56), (3.6, 1.8))]
        print("  %-34s (1.86,0.93) %-5s (1.12,0.56) %-5s (3.6,1.8) %s" % (name, *flags))

    # exact ties of the same kind (x, x/2 as read), their outcome over c, by path
    print("\nexact ties x, sigma = x/2 as read: fraction of c counted (single, scaled, amplitude)")
    for x in (1.12, 3.6, 1.86, 2.25, 0.88, 2.4, 1.5, 0.7, 4.0, 7.8):
        s = x / 2
        fo = np.array([x] * len(cs))
        sg = np.array([s] * len(cs))
        g_amp = np.array([test("amp_single_prod_single", np.array([x]), np.array([s]), c)[0] for c in cs])
        g_alg = np.array([test("alg_single_prod_single", np.array([x]), np.array([s]), c)[0] for c in cs])
        print("  x = %-5s amplitude single %.2f   algebraic single %.2f" % (x, g_amp.mean(), g_alg.mean()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
