"""I-1: how the statistics of shelxl's final structure-factor calculation scatter
(docs/findings/i1-final-noise.md, H6).

Data with a known, small misfit: Fo^2 = K Fc^2 (1 + g), Fc^2 being shelxl's own (LIST 4) for the
model, g Gaussian of a chosen size, so that the statistics can be worked out exactly (double
precision) and set against what shelxl prints for the same data.  Each data set is run as
L.S. 0 (the final calculation alone) and as L.S. 1 (the 'before cycle 1' line).

    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_noise.py make   [structure] [n_sets] [misfits]
    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_noise.py report [structure]
    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_noise.py scan   [structure] [f,f,..]  (no misfit, FVAR in steps)
    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_noise.py search [structure]   (single-precision sums)

The environment variable I1_AMPL (default 10) makes S that many times larger in the printed digits
(Fo^2 is written that much larger and a, b scaled so that the weights stay: probe_i1_lib.amplified);
it must keep Fo^2 below 99999.99 in the file.

Files go to out/i1/noise/<structure>/ (not in git).
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_i1_lib as L  # noqa: E402
from takanawa.dev import fcf_check, shelxl  # noqa: E402

AMPL = int(os.environ.get("I1_AMPL", 10))     # S is that many times larger in the printed digits (probe_i1_lib.amplified)
TAG = "" if AMPL == 10 else "_f%d" % AMPL


def base(stem):
    """The merged reflections of the structure, shelxl's own Fc^2 (Fc scale, from LIST 4 at
    L.S. 0), the osf of the input and WGHT a, b."""
    ins, hkl0 = L.inputs(stem)
    hkl = L.merged_hkl(ins, hkl0)
    d = L.OUT / "noise" / (stem + TAG) / "base"
    i4 = shelxl.edited(ins, drop={"LIST"}, add=["LIST 4"], ls_cycles=0)
    L.run_shelxl(d, stem, i4, hkl)
    fcf = fcf_check.read((d / (stem + ".fcf")).read_text())
    rows = {r.hkl: r.values for r in fcf.rows}
    sig = {}
    for line in hkl.splitlines():
        if line.strip() and line[:12].strip() != "0   0   0":
            sig[(int(line[0:4]), int(line[4:8]), int(line[8:12]))] = float(line[20:28])
    keys = [k for k in rows if k in sig]
    fc_c = np.array([rows[k]["fc2"] for k in keys])
    sg = np.array([sig[k] for k in keys])
    from takanawa.shelx import insfile
    parsed = insfile.read(ins)
    osf = float(parsed.fvar[0]) if getattr(parsed, "fvar", None) else 1.0
    wline = [x for x in ins.splitlines() if x.upper().startswith("WGHT")][-1].split()
    a = float(wline[1]); b = float(wline[2]) if len(wline) > 2 else 0.0
    lst = L.read_lst((d / (stem + ".lst")).read_text())
    return dict(ins=ins, keys=keys, fc_c=fc_c, sg=sg, osf=osf, a=a, b=b, n=len(keys),
                p=lst.blocks[-1].p, hkl=hkl)


def exact(fo, sg, fc_c, k_res, a, b, n, p):
    """GooF and wR2 of shelxl's final calculation as worked out in double precision
    (ls0-and-sigma0.md 2.3: K from one pass with the weights at K_res, GooF times K_res/K),
    and GooF with D = Fo^2 - K_res Fc^2."""
    P = (np.maximum(fo, 0) + 2 * k_res * fc_c) / 3
    w = 1 / (sg ** 2 + (a * P) ** 2 + b * k_res * P)
    A = (w * fo * fo).sum(); B = (w * fo * fc_c).sum(); C = (w * fc_c * fc_c).sum()
    K = B / C
    ss = A - B * B / C
    return dict(goof=float(np.sqrt(ss / (n - p)) * k_res / K), wr2=float(np.sqrt(ss / A)),
                goof_kres=float(np.sqrt((w * (fo - k_res * fc_c) ** 2).sum() / (n - p))),
                wr2_sq=float(ss / A), A=float(A), K_ratio=float(k_res / K))


def hkl_lines(keys, fo, sg):
    out = ["%4d%4d%4d%8.2f%8.2f" % (*k, f_, s_) for k, f_, s_ in zip(keys, fo, sg)]
    out.append("   0   0   0    0.00    0.00")
    return "\n".join(out) + "\n"


def make(stem="2022811", n_sets=40, rel_sigma=(0.002, 0.005, 0.02, 0.05), seed=20261025):
    out = L.OUT / "noise" / (stem + TAG)
    out.mkdir(parents=True, exist_ok=True)
    bs = base(stem)
    ins_f, _ = L.amplified(bs["ins"], bs["hkl"], AMPL)
    rng = np.random.default_rng(seed)
    k_res = bs["osf"] ** 2 * AMPL
    a, b = bs["a"] / AMPL, bs["b"] / AMPL ** 2
    sets = []
    for s in rel_sigma:
        for i in range(n_sets):
            g = rng.normal(0, s, bs["n"])
            fo = np.round(k_res * bs["fc_c"] * (1 + g), 2)
            data = hkl_lines(bs["keys"], fo, bs["sg"])
            r0 = L.run_shelxl(out / "run", stem, shelxl.edited(ins_f, ls_cycles=0), data)
            r1 = L.run_shelxl(out / "run", stem, shelxl.edited(ins_f, ls_cycles=1), data)
            ex = exact(fo, bs["sg"], bs["fc_c"], k_res, a, b, bs["n"], bs["p"])
            sets.append(dict(rel_sigma=s, index=i, fo=fo.tolist(),
                             ls0=dict(goof=r0.final_goof, wr2=r0.final_wr2),
                             ls1=dict(goof=r1.blocks[0].goof, wr2=r1.blocks[0].wr2), exact=ex))
            print("%s s=%.3f #%02d exact GooF %.4f wR2 %.5f | LS0 final %s %s | LS1 cycle1 %s %s" % (
                stem, s, i, ex["goof"], ex["wr2"], r0.final_goof, r0.final_wr2,
                r1.blocks[0].goof, r1.blocks[0].wr2), flush=True)
    meta = dict(stem=stem, keys=[list(k) for k in bs["keys"]], fc_c=bs["fc_c"].tolist(), sg=bs["sg"].tolist(),
                k_res=k_res, a=a, b=b, n=bs["n"], p=bs["p"], ampl=AMPL)
    (out / "noise.json").write_text(json.dumps(dict(meta=meta, sets=sets)))


def report(stem="2022811"):
    """The printed statistics against the exact ones, in units of the spacing of single-precision
    numbers at A = sum w Fo^4 (ulp = 2**(floor(log2 A) - 23)): ss = sum w D^2 = GooF^2 (n - p)
    (times (K/K_res)^2 for the final calculation, which prints GooF * K_res / K).

    The lattice.  A printed GooF g stands for any value in g +- 0.0005, so the ss it gives is known to +-h ulp(A),
    h = 2 g 0.0005 (n - p) fac / ulp.  A sample can say something about a lattice of spacing ulp(A) only if 2h
    is well below 1; it is `resolvable` if 2h <= 0.5, and `on` the lattice if the interval ss +- h contains an
    integer multiple of ulp(A).  A random ss is on the lattice with probability 2h, summed over the resolvable
    samples in `chance`."""
    data = json.loads((L.OUT / "noise" / (stem + TAG) / "noise.json").read_text())
    m = data["meta"]
    n, p, k_res, a, b = m["n"], m["p"], m["k_res"], m["a"], m["b"]
    fc_c, sg = np.array(m["fc_c"]), np.array(m["sg"])
    table = {}
    for s in data["sets"]:
        fo = np.array(s["fo"])
        P = (np.maximum(fo, 0) + 2 * k_res * fc_c) / 3
        w = 1 / (sg ** 2 + (a * P) ** 2 + b * k_res * P)
        A = (w * fo * fo).sum(); B = (w * fo * fc_c).sum(); C = (w * fc_c * fc_c).sum()
        K = B / C
        ulp = 2.0 ** (int(np.floor(np.log2(A))) - 23)
        ss_final = A - B * B / C
        ss_cycle = (w * (fo - k_res * fc_c) ** 2).sum()
        for label, ex, g, fac in (("final", ss_final, s["ls0"]["goof"], (K / k_res) ** 2),
                                  ("cycle", ss_cycle, s["ls1"]["goof"], 1.0)):
            if g is None:
                continue
            obs = g * g * (n - p) * fac
            h = 2 * g * 0.0005 * (n - p) * fac / ulp
            x = obs / ulp
            on = bool(np.floor(x + h) >= np.ceil(x - h))
            table.setdefault((s["rel_sigma"], label), []).append(((obs - ex) / ulp, ss_final / A, ulp, h, on))
    print("%s (n - p = %d): printed ss minus exact ss, in units of ulp(A); ulp(A) %s" % (
        stem, n - p, sorted({r[2] for rows in table.values() for r in rows})))
    print("rel.misfit  wR2^2     calc   sets  rms(ulp)  mean(ulp)  median half width h(ulp)  resolvable  on the lattice  chance")
    for (rs, label), rows in sorted(table.items()):
        d = np.array([r[0] for r in rows]); h = np.array([r[3] for r in rows]); on = np.array([r[4] for r in rows])
        res = 2 * h <= 0.5
        print("%.3f      %.2e  %-6s %3d   %6.1f    %+6.1f     %8.2f                %3d         %3d             %.1f" % (
            rs, np.mean([r[1] for r in rows]), label, len(rows), np.sqrt((d ** 2).mean()), d.mean(), np.median(h),
            res.sum(), (on & res).sum(), (2 * h[res]).sum()))


def rounding_bound(bs, fo, f=1.0):
    """What the rounding of the data written for a zero-misfit control leaves in ss = sum w D^2 (double
    precision, weighted): Fo^2 and sigma are written to 0.01 and Fc^2 (LIST 4) is read to 0.005, so D =
    Fo^2 - K Fc^2 (Fc^2 shelxl's internal one, within 0.005 of the printed one) is not 0.  Returns (expected,
    upper bound, ulp(A)) with the real Fo rounding of `fo` (the file's, at f times the scale), the Fc^2
    rounding uniform in +-0.005 (expected) or at its maximum (bound); the weights are those of the data."""
    k0 = bs["osf"] ** 2 * f
    a, b = bs["a"], bs["b"]
    sg = np.round(bs["sg"] * f, 2)
    P = (np.maximum(fo, 0) + 2 * k0 * bs["fc_c"]) / 3
    w = 1 / (sg ** 2 + (a * P) ** 2 + b * k0 * P)
    d_fo = np.abs(fo - k0 * bs["fc_c"])
    ee = (w * (d_fo ** 2 + (k0 * 0.005) ** 2 / 3)).sum()
    ub = (w * (d_fo + k0 * 0.005) ** 2).sum()
    A = (w * fo * fo).sum()
    return float(ee), float(ub), 2.0 ** (int(np.floor(np.log2(A))) - 23), float(A)


def scan(stem="2022811", steps=8, f=1):
    """Data with no misfit at all (Fo^2 = K Fc^2, Fc^2 from shelxl's LIST 4): the GooF shelxl prints at
    L.S. 0 (and at 'before cycle 1' of L.S. 1) for FVAR going up in steps of 1e-5.  In exact arithmetic ss is
    the rounding of the data only (rounding_bound), a few tenths of an ulp(A) for f = 1; f makes Fo^2 and
    sigma f times larger (probe_i1_lib.rescaled), which takes the rounding of Fo^2 and sigma down by f^2 at the same ss, A, GooF."""
    bs = base(stem)
    out = L.OUT / "noise" / (stem + "_scan" + ("" if f == 1 else "_f%d" % f))
    k0 = bs["osf"] ** 2 * f
    fo = np.round(k0 * bs["fc_c"], 2)
    assert abs(fo).max() < 99999, fo.max()
    sg = np.round(bs["sg"] * f, 2)
    data = hkl_lines(bs["keys"], fo, sg)
    ee, ub, ulp, A = rounding_bound(bs, fo, f)
    n, p = bs["n"], bs["p"]
    print("f = %g: rounding left in ss (double precision, weighted): expected %.2g = %.3g ulp(A), at most %.2g = %.3g ulp "
          "(GooF %.4f / %.4f); ulp(A) = %.3g, n - p = %d" % (f, ee, ee / ulp, ub, ub / ulp, np.sqrt(ee / (n - p)),
                                                           np.sqrt(ub / (n - p)), ulp, n - p))
    print("  osf          L.S. 0: final GooF [ss/ulp]  groups (Fc/Fc(max))  | L.S. 1: cycle 1 GooF [ss/ulp]")
    ss0, ss1 = [], []
    for i in range(steps):
        osf = (bs["osf"] + (i - 3) * 1e-5) * f ** 0.5
        ins = re.sub(r"(?m)^FVAR.*$", "FVAR %.5f" % osf, L.rescaled(bs["ins"], f))
        r0 = L.run_shelxl(out / "run", stem, shelxl.edited(ins, ls_cycles=0), data)
        r1 = L.run_shelxl(out / "run", stem, shelxl.edited(ins, ls_cycles=1), data)
        g0, g1 = r0.final_goof, r1.blocks[0].goof
        ss0.append(g0 ** 2 * (n - p) / ulp); ss1.append(g1 ** 2 * (n - p) / ulp)
        grp = L.read_groups(r0.text).get("fc")
        gb = np.sqrt(np.sum(np.array(grp[0]) * np.array(grp[1]) ** 2) / np.sum(grp[0])) if grp else float("nan")
        print("  %.5f    %-6s [%5.1f]  %.4f (max group %.3f)  | %-6s [%5.1f]" % (
            osf, g0, ss0[-1], gb, max(grp[1]) if grp else float("nan"), g1, ss1[-1]), flush=True)
    print("  ss/ulp(A): final max %.1f (rounding bound %.2g), cycle max %.1f; printed GooF 0.0 in %d of %d final, "
          "%d of %d cycle" % (max(ss0), ub / ulp, max(ss1), sum(x == 0 for x in ss0), steps, sum(x == 0 for x in ss1), steps))


def search(stem="2022811", rel_sigma_max=0.005):
    """Can a plain single-precision sum reproduce the 'before cycle 1' ss that shelxl prints?
    Terms (w Fo^2 Fo^2, w Fo^2 Fc^2, w Fc^2 Fc^2) in single or double precision, on the Fo or the Fc
    scale, reflections in the fcf order or sorted on h k l, summed in 1-16 interleaved lanes within
    blocks of 16-n reflections, the blocks added in single or double precision, ss = A - 2B + C in single or
    double precision (D = O - F, O and F being Fo^2 and K_res Fc^2 on one scale).  Prints the rms difference from what shelxl printed, in ulp(A);
    the difference of shelxl's own value from the double-precision ss is the number to beat."""
    import itertools
    data = json.loads((L.OUT / "noise" / (stem + TAG) / "noise.json").read_text())
    m = data["meta"]
    n, p, k_res, a, b = m["n"], m["p"], m["k_res"], m["a"], m["b"]
    fc_c, sg, keys = np.array(m["fc_c"]), np.array(m["sg"]), np.array(m["keys"])
    f32 = np.float32
    sets = [s for s in data["sets"] if s["rel_sigma"] <= rel_sigma_max and s["ls1"]["goof"] is not None]
    fos = [np.array(s["fo"]) for s in sets]
    obs = np.array([s["ls1"]["goof"] ** 2 * (n - p) for s in sets])
    exact_ss = []
    for fo in fos:
        P = (np.maximum(fo, 0) + 2 * k_res * fc_c) / 3
        w = 1 / (sg ** 2 + (a * P) ** 2 + b * k_res * P)
        exact_ss.append(((w * (fo - k_res * fc_c) ** 2).sum(), (w * fo * fo).sum()))
    ulp = 2.0 ** (int(np.floor(np.log2(exact_ss[0][1]))) - 23)
    baseline = np.sqrt((((np.array([e[0] for e in exact_ss]) - obs) / ulp) ** 2).mean())

    def accumulate(t, lanes, block, combine):
        parts = []
        for s0 in range(0, len(t), block):
            x = t[s0:s0 + block]
            x = np.concatenate([x, np.zeros((-len(x)) % lanes, dtype=f32)]).reshape(-1, lanes)
            tot = f32(0)
            for v in np.cumsum(x, axis=0, dtype=f32)[-1]:
                tot = f32(tot + v)
            parts.append(tot)
        if combine == "f64":
            return float(np.sum(np.array(parts, dtype=np.float64)))
        tot = f32(0)
        for v in parts:
            tot = f32(tot + v)
        return float(tot)

    def terms(fo, scale, tprec, order):
        fo, s_, fc = fo[order], sg[order], fc_c[order]
        # both scales put Fo^2 and K_res Fc^2 on one scale, so that D = O - F and ss = A - 2 B + C; the
        # weight is the same: sigma^2 + (a P)^2 + b P, b on the scale of Fc^2 (b K_res P if P is on that of Fo^2)
        if scale == "fo":
            O, S, F, bb = fo, s_, k_res * fc, b * k_res
        else:
            O, S, F, bb = fo / k_res, s_ / k_res, fc, b
        if tprec == 32:
            O, S, F = O.astype(f32), S.astype(f32), F.astype(f32)
            P = (np.maximum(O, f32(0)) + f32(2) * F) / f32(3)
            w = (f32(1) / (S * S + (f32(a) * P) ** 2 + f32(bb) * P)).astype(f32)
        else:
            P = (np.maximum(O, 0) + 2 * F) / 3
            w = 1 / (S * S + (a * P) ** 2 + bb * P)
        return (w * O * O).astype(f32), (w * O * F).astype(f32), (w * F * F).astype(f32)

    # check of the formula: with the terms and the sums in double precision on either scale, A - 2B + C is the
    # double-precision ss (to rounding of the double-precision sums, far below an ulp of single precision)
    for scale in ("fo", "fc"):
        chk = []
        for fo, (ss_ex, _) in zip(fos, exact_ss):
            if scale == "fo":
                O, S, F, bb = fo, sg, k_res * fc_c, b * k_res
            else:
                O, S, F, bb = fo / k_res, sg / k_res, fc_c, b
            P = (np.maximum(O, 0) + 2 * F) / 3
            w = 1 / (S * S + (a * P) ** 2 + bb * P)
            chk.append(((w * O * O).sum() - 2 * (w * O * F).sum() + (w * F * F).sum() - ss_ex) / ulp)
        print("check, %s scale, everything in double precision: A - 2B + C - ss = %.2g ulp (rms over %d sets)" % (
            scale, np.sqrt(np.mean(np.square(chk))), len(chk)))

    results = []
    orders = {"fcf": np.arange(n), "hkl": np.lexsort((keys[:, 2], keys[:, 1], keys[:, 0]))}
    for oname, order in orders.items():
        for scale, tprec in itertools.product(("fo", "fc"), (32, 64)):
            T = [terms(fo, scale, tprec, order) for fo in fos]
            for lanes, block, combine, arith in itertools.product(
                    (1, 2, 4, 8, 16), (n, 624, 312, 128, 64, 32, 16), ("f32", "f64"), ("f32", "f64")):
                pred = []
                for ta, tb, tc in T:
                    A, B, C = (accumulate(x, lanes, block, combine) for x in (ta, tb, tc))
                    if arith == "f32":
                        pred.append(float(f32(f32(A) - f32(2) * f32(B)) + f32(C)))
                    else:
                        pred.append(A - 2 * B + C)
                d = (np.array(pred) - obs) / ulp
                results.append((float(np.sqrt((d ** 2).mean())), oname, scale, tprec, lanes, block, combine, arith))
    results.sort()
    print("%d sets, %d structures of the sum; shelxl's own distance from the double-precision ss: %.1f ulp" % (
        len(sets), len(results), baseline))
    for r in results[:5]:
        print("rms %.2f ulp: order %s scale %s terms %d lanes %d block %d blocks-added %s arithmetic %s" % r)
    r = np.array([x[0] for x in results])
    print("worst: rms %.1f ulp; median %.1f; %d of %d below shelxl's own distance %.1f; a reproduction would be "
          "far below it" % (
              r[-1], np.median(r), (r < baseline).sum(), len(r), baseline))


if __name__ == "__main__":
    cmd = sys.argv[1]
    stem = sys.argv[2] if len(sys.argv) > 2 else "2022811"
    if cmd == "make":
        sizes = tuple(float(x) for x in sys.argv[4].split(",")) if len(sys.argv) > 4 else (0.002, 0.005, 0.02, 0.05)
        make(stem, int(sys.argv[3]) if len(sys.argv) > 3 else 15, rel_sigma=sizes)
    elif cmd == "scan":
        for f in ((1, 10, 100) if len(sys.argv) <= 3 else [float(x) for x in sys.argv[3].split(",")]):
            scan(stem, f=f)
    elif cmd == "search":
        search(stem)
    else:
        report(stem)
