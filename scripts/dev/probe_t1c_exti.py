"""Runs of shelxl and takanawa on synthetic HKLF 5 inputs with EXTI (step T-1c, issue takanawa_private#12).  Each `exp_*` function
writes its inputs under out/t1c/exp/<name>/, runs both programs and prints what differs; run one with
`PYTHONPATH=src env/bin/python scripts/dev/probe_t1c_exti.py exp_name [args]`.  The findings are in
docs/findings/hklf5-abin-twst.md (`T-1c`)."""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
import hklf5_synth as hs            # noqa: E402

from takanawa import job            # noqa: E402
from takanawa.dev import compare, fcf_check, listing_check   # noqa: E402

ROOT = Path(__file__).resolve().parents[2] / "out" / "t1c" / "exp"
CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)
LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
LAW4 = (0, 0, -1, 0, 1, 0, 1, 0, 0)


def osf_of(ins, lines, workdir):
    """sqrt of the least-squares scale of takanawa for these data, to six decimals (the scale of the input for L.S. 0)."""
    d = Path(workdir) / "osf"
    d.mkdir(parents=True, exist_ok=True)
    (d / "a.ins").write_text(ins.replace("FVAR 1.0", "FVAR 1.0001"))
    (d / "a.hkl").write_text("\n".join(lines) + "\n")
    result = job.refine_files(d / "a.ins", d / "a.hkl", d / "a.res", strict=True)
    return "%.6f" % (result.refinement.ls.scale_factor() ** 0.5)


def synth(symbol="P 1 21/c 1", seed=7, d_min=1.3, anomalous=False, cell=CELL):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=anomalous)


def make(s, laws, fractions, x_exti, ls, basf=True, exti_start=None, noise=1.0, seed=1, extra=(), **kw):
    """(ins, lines) of the data of `laws` and `fractions` with an extinction of x_exti; the .ins has EXTI (exti_start, or x_exti)
    and BASF (the true values) unless basf is False."""
    lines, rows = hs.hklf5(s, laws, fractions, noise=noise, seed=seed, extinction=x_exti, **kw)
    start = x_exti if exti_start is None else exti_start
    ins = hs.ins_for(s, ls=ls, basf=list(fractions) if basf else None, extra_lines=("EXTI %g" % start,) + tuple(extra))
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + osf_of(ins, lines, ROOT / "osf"))
    return ins, lines


def show(c, limit=40):
    bad = list(c.failures)
    out = ["%d items, %d failing" % (len(c.rows), len(bad))]
    for r in bad[:limit]:
        out.append("  %s: shelxl %s takanawa %s" % (r.item, r.shelxl, r.takanawa))
    return "\n".join(out)


def run(name, ins, lines, mem="2g"):
    """(the compare.Comparison, run_both's outputs): both programs on the input, in out/t1c/exp/<name>/."""
    d = ROOT / name
    d.mkdir(parents=True, exist_ok=True)
    c = compare.compare(ins, "\n".join(lines) + "\n", d / "compare", name="cmp", mem=mem)
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", d / "check", "cmp", mem=mem)
    return c, out


KEYS = re.compile(r"R1 = |wR2 = 0|EXTI|BASF  ?\d|Mean shift|GooF = S|^\s+\d+ +\d+\.\d+ +\d+\.\d+ +-?\d+\.\d+ +(EXTI|BASF)|Flack|Highest peak|Deepest hole")


def lst_lines(out, who, pattern=KEYS):
    return [l for l in out[who][1].splitlines() if pattern.search(l)]


def report(c, out, fcf=True):
    print(show(c))
    for who in ("shelxl", "takanawa"):
        print("--", who)
        for l in lst_lines(out, who)[-12:]:
            print("   ", l)
    if fcf:
        r = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
        print(fcf_check.format_report(r)[:1500])


def exp_smoke(ls="0", noise="0", symbol="P 1 21/c 1"):
    """Two domains, EXTI 0.05 (the true one), noise-free or noisy, L.S. ls."""
    s = synth(symbol)
    ins, lines = make(s, [LAW2], [0.3], 0.05, int(ls), noise=float(noise))
    ins = ins.replace("LIST 4", "LIST 4\nFMAP 2\nPLAN 5")
    c, out = run("smoke_%s_%s_%s" % (ls, noise, symbol[:6].replace(" ", "")), ins, lines)
    report(c, out)




def exp_p21(ls="0", domains="2", exti="1"):
    """P2(1) with f'', EXTI or not: R1 after merging at full precision, and from shelxl's own LIST 6."""
    import numpy as np
    s = synth("P 1 21 1", anomalous=True, d_min=1.0)
    laws, fractions = ([LAW2], [0.3]) if domains == "2" else ([LAW2, LAW3], [0.3, 0.2])
    x = 0.05 if exti == "1" else 0.0
    lines, _ = hs.hklf5(s, laws, fractions, noise=1.0, seed=3, extinction=x or None)
    ins = hs.ins_for(s, ls=int(ls), basf=fractions, lists=("LIST 6", "FMAP 2", "PLAN 5"),
                     extra_lines=(("EXTI %g" % (0.03 if int(ls) else x),) if exti == "1" else ()))
    if not int(ls):
        ins = ins.replace("FVAR 1.0", "FVAR " + osf_of(ins, lines, ROOT / "osf"))
    c, out = run("p21_%s_%s_%s" % (ls, domains, exti), ins, lines)
    for who in ("shelxl", "takanawa"):
        print(who, [l for l in lst_lines(out, who, re.compile("after merging"))])
    d = ROOT / ("p21_%s_%s_%s" % (ls, domains, exti)) / "check" / "takanawa"
    r = job.refine_files(d / "cmp.ins", d / "cmp.hkl", d / "cmp.res", strict=True)
    print("takanawa R1 after merging", r.refinement.r1_after_friedel_merging())
    # R1 from shelxl's own .fcf (LIST 6)
    f = fcf_check.read(out["shelxl_fcf"])
    fo = np.array([row.values["fo2"] for row in f.rows]); fc = np.array([row.values["fc"] for row in f.rows])
    print("shelxl's own LIST 6: R1 =", np.sum(np.abs(np.sqrt(np.maximum(fo, 0)) - fc)) / np.sum(np.sqrt(np.maximum(fo, 0))), "n", len(fo))




def exp_p21_weight(ls="0", domains="2"):
    """R1 after merging of the P2(1) EXTI input with the weights of the merging scaled by m (the weight of Fo'^2/sigma'^2)."""
    import numpy as np
    from takanawa import fourier_data
    d = ROOT / ("p21_%s_%s_1" % (ls, domains)) / "check" / "takanawa"
    original = fourier_data.build

    def build(indices, symmetry, fo_sq, sigmas, fc_sq, f0, k, extinction_multipliers=None, skip_unusable=False):
        m = np.ones(len(fo_sq)) if extinction_multipliers is None else np.asarray(extinction_multipliers, dtype=float)
        # the same data with Fo^2 and sigma divided by m: the weights of the merge are those of Fo^2/(K m), sigma/(K m)
        return original(indices, symmetry, np.asarray(fo_sq) / m, np.asarray(sigmas) / m, fc_sq, f0, k,
                        extinction_multipliers=None, skip_unusable=skip_unusable)
    for label, fn in (("as now", original), ("weights of Fo^2/m, sigma/m", build)):
        fourier_data.build = fn
        import takanawa.fourier as fr
        fr.fourier_data.build = fn
        r = job.refine_files(d / "cmp.ins", d / "cmp.hkl", d / "cmp.res", strict=True)
        print(label, r.refinement.r1_after_friedel_merging())


def exp_weight_fcf(x="0.5", ls="0", symbol="P 1 21/c 1", anomalous="0"):
    """LIST 6 of shelxl against takanawa's with the weights of the merging as now and with those of Fo^2/m, sigma/m, for a strong
    extinction: which of the two is shelxl's (a class has lines of other mixtures, so of other m)."""
    import numpy as np
    from takanawa import fourier_data, fcf as fcf_module
    s = synth(symbol, anomalous=anomalous == "1", d_min=1.0)
    laws, fractions = [LAW2], [0.3]
    lines, _ = hs.hklf5(s, laws, fractions, noise=1.0, seed=3, extinction=float(x))
    ins = hs.ins_for(s, ls=int(ls), basf=fractions, lists=("LIST 6",), extra_lines=("EXTI %g" % (float(x) * (0.6 if int(ls) else 1)),))
    if not int(ls):
        ins = ins.replace("FVAR 1.0", "FVAR " + osf_of(ins, lines, ROOT / "osf"))
    name = "wfcf_%s_%s_%s" % (x, ls, symbol[:6].replace(" ", ""))
    c, out = run(name, ins, lines)
    d = ROOT / name / "check" / "takanawa"
    original = fourier_data.build

    def build(indices, symmetry, fo_sq, sigmas, fc_sq, f0, k, extinction_multipliers=None, skip_unusable=False):
        m = np.ones(len(fo_sq)) if extinction_multipliers is None else np.asarray(extinction_multipliers, dtype=float)
        weights_only = original(indices, symmetry, np.asarray(fo_sq) / m, np.asarray(sigmas) / m, fc_sq, f0, k,
                                extinction_multipliers=None, skip_unusable=skip_unusable)
        return weights_only
    for label, fn in (("as now", original), ("weights of Fo^2/m, sigma/m", build)):
        fourier_data.build = fn
        import takanawa.fourier as fr
        r = job.refine_files(d / "cmp.ins", d / "cmp.hkl", d / "cmp.res", strict=True)
        text = fcf_module.write(fcf_module.document(r.refinement, r.refinement.model.ins, "cmp", 6))
        rep = fcf_check.compare(out["shelxl_fcf"], text, label)
        print(label, "R1 after merging", r.refinement.r1_after_friedel_merging(), "Fo2 max (sigma) %.4f rows out %s, sigma max %.4f"
              % (rep.fo2_beyond_max, getattr(rep, "fo2_rows_out", "?"), rep.sigma_beyond_max))
    print("shelxl", pick(d.parent.parent, "check/shelxl", "after merging") if False else "")


def exp_weight_fcf_hklf4(x="0.5", ls="0", symbol="P 1 21 1"):
    """The same question for HKLF 4 data (a non-centrosymmetric group with f'', MERG 2: the Friedel opposites are one class of
    LIST 6 and have other intensities, so other m): is shelxl's merge of LIST 6 weighted with Fo^2/m, sigma/m there too?
    (Only a look: HKLF 4 output is not changed by T-1c.)"""
    import numpy as np
    from takanawa import fourier_data, fcf as fcf_module
    s = synth(symbol, anomalous=True, d_min=1.0)
    lines, _ = hs.hklf5(s, [], [], noise=1.0, seed=3, extinction=float(x))
    lines = [l[:28] for l in lines]
    ins = hs.ins_for(s, ls=int(ls), hklf="HKLF 4", lists=("LIST 6",), extra_lines=("EXTI %g" % (float(x) * (0.6 if int(ls) else 1)),))
    if not int(ls):
        ins = ins.replace("FVAR 1.0", "FVAR " + osf_of(ins, lines, ROOT / "osf"))
    name = "w4fcf_%s_%s_%s" % (x, ls, symbol[:6].replace(" ", ""))
    c, out = run(name, ins, lines)
    d = ROOT / name / "check" / "takanawa"
    original = fourier_data.build

    def build(indices, symmetry, fo_sq, sigmas, fc_sq, f0, k, extinction_multipliers=None, skip_unusable=False):
        m = np.ones(len(fo_sq)) if extinction_multipliers is None else np.asarray(extinction_multipliers, dtype=float)
        return original(indices, symmetry, np.asarray(fo_sq) / m, np.asarray(sigmas) / m, fc_sq, f0, k,
                        extinction_multipliers=None, skip_unusable=skip_unusable)
    for label, fn in (("as now", original), ("weights of Fo^2/m, sigma/m", build)):
        fourier_data.build = fn
        r = job.refine_files(d / "cmp.ins", d / "cmp.hkl", d / "cmp.res", strict=True)
        text = fcf_module.write(fcf_module.document(r.refinement, r.refinement.model.ins, "cmp", 6))
        rep = fcf_check.compare(out["shelxl_fcf"], text, label)
        print(label, "R1 after merging", r.refinement.r1_after_friedel_merging(), "Fo2 max (sigma) %.4f, sigma max %.4f"
              % (rep.fo2_beyond_max, rep.sigma_beyond_max))
    print("shelxl", lst_lines(out, "shelxl", re.compile("after merging")))


def exp_p21_minus1(exti="0", seed="1", ls="15", d_min="0.9"):
    """P2(1) with f'' and the groups of COD 2022814 (65 % of component -1 with observation 2, the rest singles of batch 1 and 2):
    the BASF of shelxl and takanawa, with and without EXTI (the BASF of 2022814 differs by 0.08 su in both)."""
    import random
    s = synth("P 1 21 1", seed=7, anomalous=True, d_min=float(d_min))
    x = [0.115]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    rng = random.Random(int(seed))
    groups = []
    for h in s.indices:
        r = rng.random()
        groups.append([(h, -1), (hs.apply_law(LAW2, h), 2)] if r < 0.65 else [(hs.apply_law(LAW2, h), 2)] if r < 0.83 else [(h, 1)])
    if exti == "1":
        uc = s.xs.unit_cell()

        def transform(g, fsq):
            intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
            return intensity * hs.exti_multiplier(0.05, intensity, uc.d(g[-1][0]))
        lines = hs.raw_lines(s, groups, scale_of, noise=1.0, seed=int(seed), transform=transform)
    else:
        lines = hs.raw_lines(s, groups, scale_of, noise=1.0, seed=int(seed))
    ins = hs.ins_for(s, ls=int(ls), basf=[0.2], lists=("LIST 4",), extra_lines=(("EXTI 0.03",) if exti == "1" else ()))
    c, out = run("p21m1_%s_%s_%s" % (exti, seed, d_min), ins, lines)
    for r in c.rows:
        if r.item in ("BASF", "EXTI", "BASF su", "EXTI su", "wR2", "R1(Fo>4sig)"):
            print(r.item, r.shelxl, r.takanawa, r.tolerance, r.ok)
    print(show(c, 6))


def exp_negative_nan(x_exti="0.3"):
    """BASF 0.8 and 0.7 (a negative first scale) and an EXTI whose 1 + 0.001 x I lambda^3 / sin 2 theta is negative for some group:
    what shelxl and takanawa do (the data are made without extinction)."""
    s = synth(d_min=1.2)
    x = [0.8, 0.7]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in s.indices[:200]]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    ins = hs.ins_for(s, ls=0, basf=x, lists=("LIST 4",), extra_lines=("EXTI %s" % x_exti,))
    ins = ins.replace("FVAR 1.0", "FVAR " + osf_of(hs.ins_for(s, ls=0, basf=x, lists=("LIST 4",)), lines, ROOT / "osf"))
    d = ROOT / "negnan"
    import io
    from takanawa.dev import shelxl
    for who in ("shelxl", "takanawa"):
        (d / who).mkdir(parents=True, exist_ok=True)
        (d / who / "cmp.ins").write_text(ins); (d / who / "cmp.hkl").write_text("\n".join(lines) + "\n")
    proc = shelxl.run(d / "shelxl", "cmp", flags=("-t1",), mem="2g")
    print("shelxl rc", proc.returncode, [l for l in proc.stdout.splitlines() if re.search(r"\*\*|R1 =|wR2 =", l)][:8])
    buf = io.StringIO()
    try:
        job.run(str(d / "takanawa" / "cmp"), threads=1, stream=buf)
    except BaseException as e:
        print("takanawa raised", type(e).__name__, str(e)[:300])
    print("takanawa", [l for l in buf.getvalue().splitlines() if re.search(r"\*\*|R1 =|wR2 =|rror", l)][:8])


def exp_time_cod(name="2022814"):
    """The time of one cycle of COD `name` (HKLF 5 with EXTI): shelxl -t1, takanawa -t1 and -t8, from L.S. 0 and L.S. 15 (one cycle:
    (t15 - t0) / 15); FMAP, PLAN, LIST and ACTA dropped, the .hkl cut at the batch number (2022814)."""
    import io
    import time
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
    import test_hklf5_exti as te
    from takanawa.dev import shelxl
    d = ROOT.parent / ("time_" + name)
    results = {}
    for ls in (0, 15):
        ins, lines = te.cod_input(name, ls)
        ins = shelxl.edited(ins, drop={"LIST", "FMAP", "PLAN", "GRID", "ACTA"})
        for who, threads in (("shelxl", 1), ("takanawa -t1", 1), ("takanawa -t8", 8)):
            w = d / ("%s_%d_%d" % (who.split()[0], threads, ls))
            w.mkdir(parents=True, exist_ok=True)
            (w / "a.ins").write_text(ins)
            (w / "a.hkl").write_text("\n".join(lines) + "\n")
            started = time.perf_counter()
            if who == "shelxl":
                shelxl.run(w, "a", flags=("-t1",), mem="2g")
            else:
                job.run(str(w / "a"), threads=threads, stream=io.StringIO())
            results[(who, ls)] = time.perf_counter() - started
    for who in ("shelxl", "takanawa -t1", "takanawa -t8"):
        t0, t15 = results[(who, 0)], results[(who, 15)]
        print("%-14s L.S. 0 %.2f s  L.S. 15 %.2f s  one cycle %.3f s" % (who, t0, t15, (t15 - t0) / 15))




if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
