"""The weight that shelxl gives to each quotient of Parsons' method, seen from outside (docs/findings/absolute-structure.md).

A made-up structure in P2(1)2(1)2(1) whose only anomalous scatterer is weak (f'' of sulfur set by DISP), the data exactly those of the
model, L.S. 0: every observed quotient (I+ - I-)/(I+ + I-) is that of the model and x is 0.  Then the Fo2 of one member of one pair
is changed.  In a weighted fit of the observed to the calculated quotients the slope 1 - 2x moves by w v dq / sum(w v^2), so the x that
shelxl prints (large, because the v are small) gives the share W = w v^2 / sum(w v^2) of the pair.  The shares of all pairs add up to 1
when the fit is linear and none is rejected.
"""
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from takanawa.dev import shelxl  # noqa: E402
from takanawa.shelx import build  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "out" / "parsons"
OSF = 3.5
ATOMS = [("S1", 4, .1132, .2217, .3318), ("O1", 3, .3341, .1129, .2126), ("N1", 2, .2219, .4327, .1413), ("C1", 1, .4413, .3331, .0521),
         ("C2", 1, .0817, .0523, .1219), ("C3", 1, .3127, .2841, .4427), ("C4", 1, .1921, .3817, .2713), ("C5", 1, .4127, .0619, .3817)]


def ins_text(fdp, wght="0", extra=()):
    lines = ["TITL parsons", "CELL 0.71073 7.1 9.3 11.7 90 90 90", "ZERR 4 0 0 0 0 0 0", "LATT -1", "SYMM 0.5-X, -Y, 0.5+Z",
             "SYMM -X, 0.5+Y, 0.5-Z", "SYMM 0.5+X, 0.5-Y, -Z", "SFAC C N O S", "DISP C 0 0 0", "DISP N 0 0 0", "DISP O 0 0 0",
             "DISP S 0 %g 0" % fdp, "UNIT 20 4 4 4", "L.S. 0", "LIST 4", *extra, "WGHT %s" % wght, "FVAR %g" % OSF]
    lines += ["%-4s %d %.5f %.5f %.5f 11 0.03" % a for a in ATOMS]
    return "\n".join(lines + ["HKLF 4", "END", ""])


def model(fdp, d_min=1.2):
    """(h of each pair, Fc2 of h, Fc2 of -h) of the pairs of the model, absolute scale."""
    from cctbx import miller
    from cctbx.array_family import flex
    xs = build.build(ins_text(fdp)).xray_structure
    ms = xs.build_miller_set(anomalous_flag=False, d_min=d_min)
    h = [tuple(i) for i, c in zip(ms.indices(), ms.centric_flags().data()) if not c]
    f = lambda sign: np.asarray(miller.set(xs.crystal_symmetry(), flex.miller_index([tuple(sign * k for k in i) for i in h]), anomalous_flag=True)
                                .structure_factors_from_scatterers(xs, algorithm="direct").f_calc().norm().data())
    return h, f(1), f(-1)


def hkl_text(h, a, b, s, t):
    """HKLF 4 data of the pairs, h before -h, on the scale of the file."""
    def number(v):              # F8.2, or fewer decimals for a large number
        return ("%8.2f" % v if abs(v) < 99999 else "%8.1f" % v)[:8]

    lines = []
    for k, i in enumerate(h):
        for index, y, e in ((i, a[k], s[k]), (tuple(-q for q in i), b[k], t[k])):
            lines.append("%4d%4d%4d%s%s" % (*index, number(y), number(e)))
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


def run(name, ins, h, a, b, s, t):
    """(x, su, N) and the last lines that mention quotients or the Flack parameter, for data on the scale of the file."""
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "x.ins").write_text(ins)
    (d / "x.hkl").write_text(hkl_text(h, a, b, s, t))
    shelxl.run(d, "x", flags=("-t1",), mem="2g")
    text = (d / "x.lst").read_text(encoding="latin-1")
    m = re.search(r"([-\d.]+)\((\d+)\) from +(\d+) selected", text)
    other = re.findall(r".*(?:uotients|Flack |bsolute structure|Friedel pairs|Possible inversion).*", text)
    if not m:
        return None, [o.strip() for o in other]
    digits = len(m.group(1).split(".")[1])
    return (float(m.group(1)), int(m.group(2)) / 10 ** digits, int(m.group(3))), [o.strip() for o in other]


# ---- inputs with data of a mixture of the two hands ------------------------------------------------------------------------

MIXTURE_FDP = 0.2


def mixture(x, su, seed=None):
    """(h, I(h), I(-h), sigma, sigma) of the crystal with the part x of the other hand, with noise: sigma / I is the same for all, so that
    the su of Parsons' x is about `su`."""
    h, fa, fb = model(MIXTURE_FDP, 1.0)
    v = (fa - fb) / (fa + fb)
    rng = np.random.default_rng(int(x * 1000 + su * 77777) if seed is None else seed)
    a, b = ((1 - x) * fa + x * fb) * OSF ** 2, ((1 - x) * fb + x * fa) * OSF ** 2
    relative = 2 * su * np.sqrt(np.sum(v * v)) * np.sqrt(2)
    s, t = np.maximum(a * relative, .01), np.maximum(b * relative, .01)
    return h, a + rng.normal(0, s), b + rng.normal(0, t), s, t


def strong_pairs(n):
    """The data of the model (x = 0) in which only the n strongest pairs are above 3 sigma."""
    h, fa, fb = model(MIXTURE_FDP, 1.0)
    a, b = np.round(fa * OSF ** 2, 2), np.round(fb * OSF ** 2, 2)
    s, t = .5 * a, .5 * b
    strongest = np.argsort(-a)[:n]
    s[strongest], t[strongest] = .02 * a[strongest], .02 * b[strongest]
    return h, a, b, np.round(s, 2), np.round(t, 2)


def sixty_pairs():
    """Sixty pairs of the model with a weak signal, their sigmas between 0.5 and 16 % of the intensity."""
    h, fa, fb = model(.01)
    keep = [i for i in range(len(h)) if fa[i] * OSF ** 2 > 60][:60]
    a, b = fa[keep] * OSF ** 2, fb[keep] * OSF ** 2
    rng = np.random.default_rng(5)
    return [h[i] for i in keep], a, b, np.round(a * 10 ** rng.uniform(-2.3, -.8, 60), 2), np.round(b * 10 ** rng.uniform(-2.3, -.8, 60), 2)


def main(argv):
    """    probe_parsons_weights.py shares [WGHT]     each of sixty pairs moved by half a sigma: its share in the fit
    probe_parsons_weights.py moved             two of them moved by -40 to 400 sigma
    probe_parsons_weights.py few               0 to 15 pairs above 3 sigma
    probe_parsons_weights.py map               the values and the remarks for x from 0 to 1 and su from 0.01 to 0.66"""
    what = argv[0] if argv else ""
    if what in ("shares", "moved"):
        h, a, b, s, t = sixty_pairs()
        v = (a - b) / (a + b)
        ins = ins_text(.01, argv[1] if len(argv) > 1 else "0")
        moves = [(p, .5) for p in range(60)] if what == "shares" else [
            (p, m) for p in (44, 59) for m in (-40, -20, -10, -6, -4, -3, -2, 2, 3, 4, 6, 10, 20, 40, 100, 400) if a[p] + m * s[p] > 3.3 * s[p]]
        total = 0
        for p, m in moves:
            moved = a.copy()
            moved[p] += m * s[p]
            (x, su, n), _ = run("probe", ins, h, moved, b, s, t)
            share = -2 * x * v[p] / ((moved[p] - b[p]) / (moved[p] + b[p]) - v[p])
            total += share
            print("pair %2d moved by %5.1f sigma: x %.3f su %.3f from %d; share %.5f" % (p, m, x, su, n, share))
        if what == "shares":
            print("sum of the shares %.4f" % total)
    elif what == "few":
        for n in range(16):
            print(n, *run("probe", ins_text(MIXTURE_FDP), *strong_pairs(n)))
    elif what == "map":
        for su in (.01, .03, .06, .1, .15, .2, .3, .45):
            for x in (0, .15, .3, .4, .5, .6, .7, .85, 1.):
                print(x, su, *run("probe", ins_text(MIXTURE_FDP), *mixture(x, su)))
    else:
        print(main.__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
