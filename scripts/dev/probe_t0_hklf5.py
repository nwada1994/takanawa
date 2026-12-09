"""Runs of shelxl on synthetic HKLF 5 inputs (step T-0, issue takanawa_private#9).  Each `exp_*` function writes its
inputs under out/t0/exp/<group>/, runs shelxl and returns text; run one with
`PYTHONPATH=src env/bin/python scripts/dev/probe_t0_hklf5.py exp_name`.  The findings are in
docs/findings/hklf5-abin-twst.md."""

import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hklf5_synth as hs            # noqa: E402
import t0_run                       # noqa: E402

CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)
LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)         # a 180 degree rotation about a*: the law of a twin by reticular pseudo-merohedry


def base(d_min=0.9, seed=7, symbol="P 1 21/c 1", cell=CELL, anomalous=False):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=anomalous)


LINE = re.compile(r"\*\*|Reflections read|Systematic absence|Data suppressed|R\(int\)|R\(sigma\)|wR2 = |R1 = |"
                  r"unique reflections|Unique reflections|statistics|Data:|BASF|Inconsistent|before cycle|TWIN|"
                  r"Warning|rejected|Flack|Friedel|OMIT|SHEL|EXTI|SWAT|Rint|merging|MERG")


def show(d, pattern=LINE, suffix=".lst"):
    return "\n".join(l for l in t0_run.text(d, suffix).splitlines() if pattern.search(l))


def exp_component_values():
    """Do the values on the lines of the components matter?"""
    s = base()
    out = []
    for kind in ("composite", "own", "zero"):
        lines, _ = hs.hklf5(s, [LAW2], [0.3], component_values=kind)
        d = t0_run.run("component_values", kind, hs.ins_for(s, basf=[0.3]), lines)
        out.append("== component lines carry: %s\n%s" % (kind, show(d, re.compile(r"R1 =|wR2 = 0|Reflections read"))))
    return "\n".join(out)


def _groups(s, laws, batches, n=300, seed=3):
    """n groups of the reflections of s: for each, the domain-1 index with batch 1 and the indices of the other domains."""
    import random
    rng = random.Random(seed)
    chosen = rng.sample(s.indices, n)
    return [chosen, [[(hs.apply_law(law, h), b) for law, b in zip(laws, batches)] for h in chosen]]


def exp_batches():
    """How batch numbers are read: the sign, the positive line, the order, batch -1, batches beyond BASF."""
    s = base()
    idx = s.indices[:300]
    res = []

    def scale_of(x):
        def f(b):
            b = abs(b)
            return 0.0 if b == 0 else ((1 - sum(x)) if b == 1 else x[b - 2])
        return f

    def go(name, groups, basf, x, extra=(), hklf="HKLF 5"):
        lines = hs.raw_lines(s, groups, scale_of(x))
        d = t0_run.run("batches", name, hs.ins_for(s, hklf=hklf, basf=basf, extra_lines=extra), lines)
        res.append("== %s\n%s" % (name, show(d, re.compile(r"R1 =|wR2 = 0|Reflections read|\*\*|BASF|before cycle|TWST"))))
        return d

    # the standard form: components negative first, the observation last with batch 1
    g_std = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    go("std", g_std, [0.3], [0.3])
    # the observation is domain 2 (batch 2), the component domain 1 with batch -1
    g_rev = [[(h, -1), (hs.apply_law(LAW2, h), 2)] for h in idx]
    go("rev_batch_minus1", g_rev, [0.3], [0.3])
    # the order of lines: observation first, the component after
    g_order = [[(h, 1), (hs.apply_law(LAW2, h), -2)] for h in idx]
    go("order_obs_first", g_order, [0.3], [0.3])
    # positive batch on the component: two lines with positive batches (two separate observations)
    g_pos = [[(hs.apply_law(LAW2, h), 2), (h, 1)] for h in idx]
    go("both_positive", g_pos, [0.3], [0.3])
    # three domains: -3, -2, 1 with two BASF
    law3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
    g3 = [[(hs.apply_law(law3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    go("three_domains", g3, [0.3, 0.2], [0.3, 0.2])
    go("three_domains_one_basf", g3, [0.3], [0.3, 0.2])
    go("three_domains_no_basf", g3, None, [0.3, 0.2])
    # a batch beyond the BASF count
    g_hi = [[(hs.apply_law(LAW2, h), -4), (h, 1)] for h in idx]
    go("batch4_one_basf", g_hi, [0.3], [0.3, 0, 0.2])
    # batch 0 and blank
    g_zero = [[(hs.apply_law(LAW2, h), 0), (h, 1)] for h in idx]
    go("batch0_component", g_zero, [0.3], [0.3])
    return "\n".join(res)

def exp_batches2():
    """The default BASF of HKLF 5 with three domains; the number in `REFLECTION n HAS WRONG FORMAT`."""
    s = base()
    idx = s.indices[:300]
    law3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
    g3 = [[(hs.apply_law(law3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    res = []

    def scale_of(x):
        return lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    lines = hs.raw_lines(s, g3, scale_of([0.3, 0.2]))
    for name, basf in [("none", None), ("third", [1 / 3, 1 / 3]), ("half_half", [0.5, 0.5]), ("half_zero", [0.5, 0.0]),
                       ("zero_half", [0.0, 0.5]), ("one_zero", [1.0, 0.0])]:
        d = t0_run.run("batches2", name, hs.ins_for(s, basf=basf), lines)
        res.append("== %s\n%s" % (name, show(d, re.compile(r"wR2 = 0|R1 = 0|BASF|\*\*"))))
    # the number of the reflection of the error: a bad batch (0) in the 5th group, line 13
    g_bad = [list(g) for g in g3[:10]]
    g_bad[4][1] = (g_bad[4][1][0], 0)
    lines = hs.raw_lines(s, g_bad, scale_of([0.3, 0.2]))
    d = t0_run.run("batches2", "bad5th", hs.ins_for(s, basf=[0.3, 0.2]), lines)
    res.append("== bad batch in the 2nd line of the 5th group (line 14)\n%s" % show(d, re.compile(r"\*\*")))
    return "\n".join(res)

def exp_merg():
    """MERG with HKLF 5; duplicate and equivalent reflections; systematic absences."""
    s = base()
    idx = s.indices[:300]
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    g = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    lines = hs.raw_lines(s, g, scale_of, noise=1.0)
    res = []
    pat = re.compile(r"\*\*|Reflections read|Systematic|Data suppressed|R\(int\)|R\(sigma\)|wR2 = 0|R1 = |unique reflections|Unique reflections|Inconsistent|Rint|statistics|MERG|before cycle|rejected|equivalents|merging")
    for merg in (None, 0, 1, 2, 3, 4):
        extra = [] if merg is None else ["MERG %d" % merg]
        d = t0_run.run("merg", "merg_%s" % merg, hs.ins_for(s, basf=[0.3], extra_lines=extra), lines)
        res.append("== MERG %s\n%s" % (merg, show(d, pat)))
    # the same with HKLF 4 and TWIN / BASF
    ins4 = hs.ins_for(s, hklf="HKLF 4", basf=[0.3], twin="TWIN %s 2" % " ".join(map(str, LAW2)))
    hkl4 = [l[:28] for l in lines]
    d = t0_run.run("merg", "hklf4_twin", ins4, [l for l in hkl4 if l.strip()] )
    res.append("== HKLF 4 + TWIN + BASF (the lines of the HKLF 5 file without batch numbers)\n%s" % show(d, pat))
    # duplicates and equivalents: reflection i repeated three times, as batch 1 lines (not composite)
    sing = [[(h, 1)] for h in idx[:100]]
    eq = []
    for h in idx[:100]:
        e = (-h[0], h[1], -h[2])        # an equivalent of P2_1/c (b unique)
        eq.append([(h, 1)])
        eq.append([(e, 1)])
        eq.append([(h, 1)])
    lines_eq = hs.raw_lines(s, eq, scale_of, noise=1.0)
    for merg in (None, 2):
        extra = [] if merg is None else ["MERG %d" % merg]
        d = t0_run.run("merg", "dup_%s" % merg, hs.ins_for(s, basf=[0.3], extra_lines=extra), lines_eq)
        res.append("== duplicates and equivalents (300 lines, 100 classes), MERG %s\n%s" % (merg, show(d, pat)))
        n = len([l for l in t0_run.text(d, ".fcf").splitlines() if re.match(r"\s+-?\d+\s+-?\d+\s+-?\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+\S", l)])
        res.append("   .fcf reflections: %d" % n)
    # absences
    absent = []
    for h in idx[:60]:
        a = (h[0], 0, 2 * (h[2] // 2) + 1)           # h0l with l odd: absent in P2_1/c
        absent.append([(a, 1)])
    mixed = [[(hs.apply_law(LAW2, h), -2), ((h[0], 0, 2 * (h[2] // 2) + 1), 1)] for h in idx[:30]]   # the observation absent, the component present
    mixed2 = [[((h[0], 0, 2 * (h[2] // 2) + 1), -2), (h, 1)] for h in idx[:30]]                      # a component absent, the observation present
    lines_abs = hs.raw_lines(s, [[(h, 1)] for h in idx[:200]] + absent + mixed + mixed2, scale_of, noise=1.0)
    d = t0_run.run("merg", "absences", hs.ins_for(s, basf=[0.3]), lines_abs)
    res.append("== absences: 200 ordinary, 60 absent singles, 30 absent observation + present component, 30 present observation + absent component\n%s" % show(d, pat))
    n = len([l for l in t0_run.text(d, ".fcf").splitlines() if re.match(r"\s+-?\d+\s+-?\d+\s+-?\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+\S", l)])
    res.append("   .fcf reflections: %d" % n)
    return "\n".join(res)

def _fcf_count(d):
    return len([l for l in t0_run.text(d, ".fcf").splitlines()
                if re.match(r"\s+-?\d+\s+-?\d+\s+-?\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+\S", l)])


PAT = re.compile(r"\*\*|Reflections read|Systematic|Data suppressed|R\(int\)|R\(sigma\)|wR2 = 0|R1 = |unique reflections|"
                 r"Unique reflections|Inconsistent|statistics|MERG|before cycle|rejected|OMIT|SHEL|Max. 2-theta|=< h =<")


def exp_filters():
    """Absences with strong intensities, OMIT h k l, OMIT s, OMIT 2-theta, SHEL, HKLF s and matrix with HKLF 5."""
    s = base()
    idx = s.indices[:300]
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    res = []
    absent = lambda h: (h[0], 0, 2 * (h[2] // 2) + 1)        # h0l, l odd
    # strong absent reflections: observation = the intensity of a present reflection (no relation to the model)
    strong = []
    for h in idx[:40]:
        strong.append([(absent(h), 1)])
    lines = hs.raw_lines(s, [[(h, 1)] for h in idx[:100]], scale_of, noise=1.0)
    # replace the last 40 absent lines by lines that carry strong intensities: write them by hand
    strong_lines = [hs.hklf_line(absent(h), 500.0 + 10 * k, 5.0, 1) for k, h in enumerate(idx[:40])]
    both_absent = []
    for h in idx[:20]:
        a = absent(h)
        b = (a[0], 0, a[2] + 2)
        both_absent += [hs.hklf_line(b, 400.0, 5.0, -2), hs.hklf_line(a, 400.0, 5.0, 1)]
    obs_absent_comp_present = []
    for h in idx[20:40]:
        a = absent(h)
        obs_absent_comp_present += [hs.hklf_line(h, 400.0, 5.0, -2), hs.hklf_line(a, 400.0, 5.0, 1)]
    allines = lines[:-1] + strong_lines + both_absent + obs_absent_comp_present + [lines[-1]]
    d = t0_run.run("filters", "strong_absences", hs.ins_for(s, basf=[0.3]), allines)
    res.append("== 100 ordinary + 40 strong absent singles + 20 groups with both lines absent (strong) + 20 groups (obs absent strong, component present)\n%s\n   .fcf reflections: %d" % (show(d, PAT), _fcf_count(d)))
    res.append("   lst absence table lines:\n" + "\n".join(t0_run.grep(d, [r"Systematic absence", r"violat"], context=0)))
    # OMIT h k l
    base_lines = hs.raw_lines(s, [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:100]], scale_of, noise=1.0)
    h0 = idx[5]; h1 = idx[6]; g0 = hs.apply_law(LAW2, idx[7])
    eqv = (-idx[8][0], idx[8][1], -idx[8][2])
    for name, extra in [("omit_obs", ["OMIT %d %d %d" % h0]), ("omit_equiv_of_obs", ["OMIT %d %d %d" % eqv]),
                        ("omit_component", ["OMIT %d %d %d" % g0])]:
        d = t0_run.run("filters", name, hs.ins_for(s, basf=[0.3], extra_lines=extra), base_lines)
        res.append("== %s: %s\n%s\n   .fcf reflections: %d" % (name, extra, show(d, PAT), _fcf_count(d)))
    # OMIT s and 2-theta
    for name, extra in [("omit_s_5", ["OMIT 5 180"]), ("omit_neg", ["OMIT -2"]), ("omit_tt", ["OMIT 0 30"]), ("shel", ["SHEL 5 1.5"])]:
        d = t0_run.run("filters", name, hs.ins_for(s, basf=[0.3], extra_lines=extra), base_lines)
        res.append("== %s: %s\n%s\n   .fcf reflections: %d" % (name, extra, show(d, PAT), _fcf_count(d)))
    # HKLF s and sm, matrix
    for name, hk in [("hklf5_s2", "HKLF 5 2"), ("hklf5_s2_sm", "HKLF 5 2 1 0 0 0 1 0 0 0 1 3"), ("hklf5_matrix", "HKLF 5 1 0 -1 0 0 1 0 1 0 1")]:
        d = t0_run.run("filters", name, hs.ins_for(s, hklf=hk, basf=[0.3]), base_lines)
        res.append("== %s\n%s\n   .fcf reflections: %d" % (name, show(d, PAT), _fcf_count(d)))
    return "\n".join(res)

def exp_filters2():
    """OMIT h k l by the exact index or the representative; SHEL and OMIT 2-theta per type of group; the HKLF matrix on the components."""
    s = base()
    res = []
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    idx = s.indices[:200]
    # strong absent reflections in HKLF 4, for the count of violations
    absent = lambda h: (h[0], 0, 2 * (h[2] // 2) + 1)
    lines4 = hs.raw_lines(s, [[(h, 1)] for h in idx[:100]], scale_of, noise=1.0)
    strong = [hs.hklf_line(absent(h), 500.0 + 10 * k, 5.0, None) for k, h in enumerate(idx[:40])]
    d = t0_run.run("filters2", "hklf4_strong_absences", hs.ins_for(s, hklf="HKLF 4"), [l[:28] for l in lines4[:-1]] + strong + ["   0   0   0    0.00    0.00"])
    res.append("== HKLF 4, 100 ordinary + 40 strong absent\n%s" % show(d, re.compile(r"Reflections read|Systematic|rejected")))
    d = t0_run.run("filters2", "hklf5_strong_absences", hs.ins_for(s, basf=[0.3]), lines4[:-1] + [hs.hklf_line(absent(h), 500.0 + 10 * k, 5.0, 1) for k, h in enumerate(idx[:40])] + [lines4[-1]])
    res.append("== HKLF 5, the same\n%s" % show(d, re.compile(r"Reflections read|Systematic|rejected")))
    # OMIT h k l: a line whose index is not the representative of its class
    def rep(h):
        return hs.apply_law((1, 0, 0, 0, 1, 0, 0, 0, 1), h)
    from takanawa import reflections
    sg = s.xs.space_group()
    nonrep = None
    for h in idx:
        eq = (-h[0], h[1], -h[2])
        if reflections.representative(eq, sg, False) != eq:
            nonrep = (eq, reflections.representative(eq, sg, False))
            break
    h, r = nonrep
    groups = [[(hh, 1)] for hh in idx[:100]]
    groups[10] = [(h, 1)]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    for name, om in [("omit_nonrep_exact", h), ("omit_nonrep_representative", r)]:
        d = t0_run.run("filters2", name, hs.ins_for(s, basf=[0.3], extra_lines=["OMIT %d %d %d" % om]), lines)
        res.append("== line index %s (representative %s), OMIT %s\n%s" % (h, r, om, show(d, re.compile(r"Reflections read|rejected|OMIT"))))
    # SHEL by group type: choose indices by d
    uc = s.xs.unit_cell()
    dsp = lambda h: uc.d(tuple(h))
    far = [h for h in s.indices if dsp(h) < 1.1]
    near = [h for h in s.indices if dsp(h) > 1.6]
    types = {"in_in": (near, near), "in_out": (near, far), "out_in": (far, near), "out_out": (far, far)}
    groups = []
    import random
    rng = random.Random(5)
    for name, (obs, comp) in types.items():
        for _ in range(30):
            # the observation index o and the component index c: the component's own index is arbitrary here
            o = rng.choice(obs)
            c = rng.choice(comp)
            groups.append([(c, -2), (o, 1)])
    lines = hs.raw_lines(s, groups, scale_of)
    for name, extra in [("shel_1p1_none", []), ("shel_1p1", ["SHEL 20 1.1"]), ("shel_1p6", ["SHEL 1.6 0.7"]), ("omit_tt_in", ["OMIT 0 55"])]:
        d = t0_run.run("filters2", name, hs.ins_for(s, basf=[0.3], extra_lines=extra), lines)
        res.append("== SHEL by type (30 groups each: in_in, in_out, out_in, out_out; in: d > 1.6, out: d < 1.1), %s\n%s" % (extra, show(d, re.compile(r"Reflections read|rejected|wR2 = 0|R1 = 0|outside"))))
    # the HKLF matrix: the file holds h_file with M h_file = h_true for every line
    M = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
    Minv = np.rint(np.linalg.inv(M)).astype(int)
    idx2 = s.indices[:150]
    groups_true = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx2]
    lines_true = hs.raw_lines(s, groups_true, scale_of)
    groups_file = [[(tuple(int(v) for v in Minv @ np.array(h)), b) for h, b in g] for g in groups_true]
    lines_file = hs.raw_lines(s, groups_true, scale_of)
    # rewrite the indices of the lines with the transformed ones
    out = []
    k = 0
    for g in groups_file:
        for (h, b) in g:
            old = lines_file[k]
            out.append(hs.hklf_line(h, float(old[12:20]), float(old[20:28]), b))
            k += 1
    out.append(lines_file[-1])
    for name, hk in [("matrix_file_indices", "HKLF 5 1 0 0 1 0 1 0 -1 0 0"), ("matrix_identity", "HKLF 5 1 1 0 0 0 1 0 0 0 1")]:
        d = t0_run.run("filters2", name, hs.ins_for(s, hklf=hk, basf=[0.3]), out)
        res.append("== %s (indices in the file are M^-1 h for every line)\n%s" % (name, show(d, re.compile(r"Reflections read|rejected|wR2 = 0|R1 = 0|\*\*"))))
    return "\n".join(res)

def exp_twin_with_hklf5():
    """TWIN together with HKLF 5, in a non-centrosymmetric group with an anomalous scatterer; EXTI and SWAT with HKLF 5."""
    s = hs.structure("P 1 21 1", seed=11, d_min=0.9, cell=(7.9, 6.4, 10.9, 90, 97.5, 90), anomalous=True)
    res = []
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    idx = s.indices[:300]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    lines = hs.raw_lines(s, groups, scale_of, noise=0.0)
    pat = re.compile(r"\*\*|Reflections read|wR2 = 0|R1 = |BASF|Unique reflections found|statistics|before cycle|Flack|TWIN|Warning")
    for name, kw in [("plain", {}), ("twin_matrix", {"twin": "TWIN 1 0 0 0 -1 0 0 0 -1 2"}), ("twin_inv", {"twin": "TWIN"}),
                     ("twin_inv_explicit", {"twin": "TWIN -1 0 0 0 -1 0 0 0 -1"}), ("twin_n3", {"twin": "TWIN 1 0 0 0 -1 0 0 0 -1 3"})]:
        ins = hs.ins_for(s, basf=[0.3], **kw)
        d = t0_run.run("twin_hklf5", name, ins, lines)
        res.append("== %s %s\n%s" % (name, kw, show(d, pat)))
    return "\n".join(res)

def exp_exti_swat():
    """EXTI and SWAT with HKLF 5: on the mixed intensity or on each component, with the index of which line."""
    import math
    s = base()
    res = []
    x = [0.3]
    k = 0.99
    lam = 0.71073
    uc = s.xs.unit_cell()
    idx = [h for h in s.indices if uc.d(h) < 6.0][:300]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]

    def m_exti(e, i, h):
        d = uc.d(h)
        sin_t = lam / (2 * d)
        sin_2t = 2 * sin_t * math.sqrt(1 - sin_t ** 2)
        return (1 + 0.001 * e * i * lam ** 3 / sin_2t) ** -0.5

    def a_swat(g, u, h):
        s2 = (1 / (2 * uc.d(h))) ** 2
        return 1 - g * math.exp(-8 * math.pi ** 2 * u * s2)

    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|EXTI|SWAT|BASF")
    e = 0.05
    hyp = {
        "mixed_obs_theta": lambda g, f: (lambda im: m_exti(e, im, g[-1][0]) * im)(sum(scale_of(b) * f[tuple(h)] for h, b in g)),
        "component_own_theta": lambda g, f: sum(scale_of(b) * m_exti(e, f[tuple(h)], h) * f[tuple(h)] for h, b in g),
        "component_obs_theta": lambda g, f: sum(scale_of(b) * m_exti(e, f[tuple(h)], g[-1][0]) * f[tuple(h)] for h, b in g),
    }
    for name, tr in hyp.items():
        lines = hs.raw_lines(s, groups, scale_of, absolute=k * k, transform=tr)
        ins = hs.ins_for(s, basf=[0.3], extra_lines=["EXTI %g" % e]).replace("FVAR 1.0", "FVAR %g" % k)
        d = t0_run.run("exti_swat", "exti_" + name, ins, lines)
        res.append("== data made as EXTI %s: %s\n%s" % (e, name, show(d, pat)))
    g_, u_ = 0.8, 0.5
    hyp = {
        "own_s_of_each_component": lambda g, f: sum(scale_of(b) * a_swat(g_, u_, h) ** 2 * f[tuple(h)] for h, b in g),
        "s_of_observation": lambda g, f: a_swat(g_, u_, g[-1][0]) ** 2 * sum(scale_of(b) * f[tuple(h)] for h, b in g),
    }
    for name, tr in hyp.items():
        lines = hs.raw_lines(s, groups, scale_of, absolute=k * k, transform=tr)
        ins = hs.ins_for(s, basf=[0.3], extra_lines=["SWAT %g %g" % (g_, u_)]).replace("FVAR 1.0", "FVAR %g" % k)
        d = t0_run.run("exti_swat", "swat_" + name, ins, lines)
        res.append("== data made as SWAT %g %g: %s\n%s" % (g_, u_, name, show(d, pat)))
    return "\n".join(res)

def exp_abin_basics():
    """What ABIN reads and how A + iB enters Fc: the layout, the scale, ABIN n1 n2, a missing file."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    idx = s.indices
    f_keep, f_omit = hs.partial_factors(s, keep, idx)
    k = 0.99
    res = []
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|ABIN|\.fab|Reflections read|before cycle")

    def data(kind):
        if kind == "H1":      # Fc^2 = k^2 |F + (A + iB)|^2
            v = k * k * np.abs(f_keep + f_omit) ** 2
        elif kind == "H2":    # Fc^2 = |k F + (A + iB)|^2
            v = np.abs(k * f_keep + f_omit) ** 2
        elif kind == "none":  # the complete structure, no fab
            v = k * k * np.abs(f_keep + f_omit) ** 2
        return ["%s" % hs.hklf_line(h, float(x), 0.03 * abs(float(x)) + 2.0) for h, x in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    fab = hs.fab_text(idx, f_omit, "3I5-2F10.2")
    ins = lambda extra: hs.subset_ins(s, keep, extra_lines=extra, fvar="%g" % k)
    for kind in ("H1", "H2"):
        d = t0_run.run("abin", "scale_%s" % kind, ins(["ABIN"]), data(kind), fab=fab)
        res.append("== data made as %s, ABIN, .fab 3I5,2F10.2\n%s" % (kind, show(d, pat)))
    # ABIN n1 n2
    for extra in (["ABIN 1"], ["ABIN 2"], ["ABIN 0"], ["ABIN 1 1"], ["ABIN 2 5"], ["ABIN -1"], ["ABIN 3"]):
        d = t0_run.run("abin", "n_%s" % extra[0].replace(" ", "_"), ins(extra), data("H1"), fab=fab)
        res.append("== data H1, %s\n%s" % (extra, show(d, pat)))
    # layouts
    for layout in ("3I4-2F8.2", "3I4-2F10.4", "free"):
        d = t0_run.run("abin", "layout_%s" % layout, ins(["ABIN"]), data("H1"), fab=hs.fab_text(idx, f_omit, layout))
        res.append("== .fab layout %s\n%s" % (layout, show(d, pat)))
    # no .fab file, and a .fab without ABIN
    d = t0_run.run("abin", "no_fab_file", ins(["ABIN"]), data("H1"))
    res.append("== ABIN without name.fab\n%s" % show(d, pat))
    d = t0_run.run("abin", "fab_without_abin", ins([]), data("H1"), fab=fab)
    res.append("== name.fab without ABIN\n%s" % show(d, pat))
    return "\n".join(res)

def exp_abin_fvar():
    """The free variable of ABIN n1 n2: what multiplies A and B, whether it is refined, the values of n2."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    idx = s.indices
    f_keep, f_omit = hs.partial_factors(s, keep, idx)
    k, s2, s3 = 0.99, 0.5, 0.8
    res = []
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|ABIN|before cycle|BASF|FVAR|Total number of l.s.")
    fab = hs.fab_text(idx, f_omit, "3I4-2F10.4")

    def data(v):
        return [hs.hklf_line(h, float(x), 0.03 * abs(float(x)) + 2.0) for h, x in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    ins = lambda extra, fvar, ls=0: hs.subset_ins(s, keep, extra_lines=extra, fvar=fvar, ls=ls)
    hyp = {
        "k2|F+s2(A+iB)|2": k * k * np.abs(f_keep + s2 * f_omit) ** 2,
        "|kF+s2(A+iB)|2": np.abs(k * f_keep + s2 * f_omit) ** 2,
        "k2|F+s2A+i s3B|2": k * k * np.abs(f_keep + s2 * f_omit.real + 1j * s3 * f_omit.imag) ** 2,
        "k2|F+s2A+i s2B|2 and s3 elsewhere": k * k * np.abs(f_keep + s2 * f_omit) ** 2,
    }
    for abin in (["ABIN 2"], ["ABIN 2 3"], ["ABIN 3 2"], ["ABIN 1 2"], ["ABIN 2 1"]):
        for name, v in list(hyp.items())[:3]:
            d = t0_run.run("abin_fvar", "%s_%s" % (abin[0].replace(" ", "_"), name[:6].replace("|", "").replace("(", "")), ins(abin, "%g %g %g" % (k, s2, s3)), data(v), fab=fab)
            res.append("== %s with FVAR %g %g %g, data %s\n%s" % (abin, k, s2, s3, name, show(d, pat)))
    # refinement: is FVAR 2 refined?
    v = hyp["k2|F+s2(A+iB)|2"]
    d = t0_run.run("abin_fvar", "refine_fvar2", ins(["ABIN 2"], "%g %g" % (k, 0.9), ls=8), data(v), fab=fab)
    res.append("== ABIN 2, FVAR %g 0.9 (true 0.5), L.S. 8\n%s" % (k, show(d, pat)))
    res.append("\n".join(t0_run.grep(d, [r"^\s+\d+\s+[-\d.]+\s+[-\d.]+\s+(OSF|FVAR|BASF|EXTI)"])))
    res.append("\n".join(t0_run.grep(d, [r"FVAR"], suffix=".res")))
    res.append("\n".join(t0_run.grep(d, [r"OSF", r"Parameter", r"esd"], context=0)[:12]))
    return "\n".join(res)

def exp_abin_n2():
    """What the second number of ABIN n1 n2 does: wR2 before each cycle of a refinement."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    idx = s.indices
    f_keep, f_omit = hs.partial_factors(s, keep, idx)
    k = 0.99
    fab = hs.fab_text(idx, f_omit, "3I4-2F10.4")
    v = k * k * np.abs(f_keep + f_omit) ** 2
    dat = [hs.hklf_line(h, float(x), 0.03 * abs(float(x)) + 2.0) for h, x in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    res = []
    for n2 in (None, 0, 1, 2, 3, 5, 9):
        extra = ["ABIN 1" + ("" if n2 is None else " %d" % n2)]
        d = t0_run.run("abin_n2", "n2_%s" % n2, hs.subset_ins(s, keep, extra_lines=extra, fvar="%g" % k, ls=6), dat, fab=fab)
        lines = t0_run.grep(d, [r"wR2 =\s+[\d.]+ before cycle"])
        fin = t0_run.grep(d, [r"R1 = .* for all", r"^ wR2 = .*all data"])
        res.append("== %s\n%s\n%s" % (extra, "\n".join(l.strip()[:60] for l in lines), "\n".join(fin)))
    return "\n".join(res)

def exp_abin_coverage():
    """Which indices of the .fab are looked up: the representative, any equivalent, the data's index; missing and extra lines;
    negative n1 and n2; n1 or n2 beyond the FVARs."""
    from takanawa import reflections
    s = base()
    keep = [0, 1, 2, 3, 4]
    sg = s.xs.space_group()
    S = s.indices
    k = 0.99
    res = []
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|Reflections read|Unique reflections,")
    # all the equivalents of the classes (P2_1/c, Friedel merged), as data lines
    classes = {}
    for h in S:
        members = {tuple(int(v) for v in e.h()) for e in __import__("cctbx").miller.sym_equiv_indices(sg, tuple(h)).indices()}
        members |= {tuple(-v for v in m) for m in members}
        classes[tuple(h)] = sorted(members)
    allidx = sorted({m for ms in classes.values() for m in ms})
    f_keep_all, f_omit_all = hs.partial_factors(s, keep, allidx)
    pos = {h: i for i, h in enumerate(allidx)}
    v = {h: k * k * abs(f_keep_all[pos[h]] + f_omit_all[pos[h]]) ** 2 for h in allidx}
    dat = []
    for h in S:
        for m in classes[tuple(h)][:4]:
            dat.append(hs.hklf_line(m, float(v[m]), 0.03 * float(v[m]) + 2.0))
    dat.append("   0   0   0    0.00    0.00")
    ins = hs.subset_ins(s, keep, extra_lines=["ABIN"], fvar="%g" % k)
    rep = lambda h: reflections.representative(h, sg, True)

    def fab_for(chooser, drop=0.0, extra=0):
        import random
        rng = random.Random(3)
        idx = []
        for h in S:
            if rng.random() < drop:
                continue
            idx += chooser(h)
        sel = [pos[i] for i in idx]
        return hs.fab_text(idx, f_omit_all[sel], "3I4-2F10.4")
    variants = {
        "cctbx_unique": lambda h: [tuple(h)],
        "shelxl_representative": lambda h: [rep(h)],
        "all_equivalents": lambda h: classes[tuple(h)],
        "one_other_equivalent": lambda h: [classes[tuple(h)][-1]],
    }
    for name, ch in variants.items():
        d = t0_run.run("abin_cov", name, ins, dat, fab=fab_for(ch))
        res.append("== data: all equivalents of each class; .fab: %s\n%s" % (name, show(d, pat)))
    d = t0_run.run("abin_cov", "drop20", ins, dat, fab=fab_for(variants["all_equivalents"], drop=0.2))
    res.append("== .fab with 20%% of the classes missing\n%s" % show(d, pat))
    # a .fab with an index that is not in the data
    fab = fab_for(variants["all_equivalents"]) + "   9   9   9    1.00    1.00\n"
    d = t0_run.run("abin_cov", "extra", ins, dat, fab=fab)
    res.append("== .fab with an extra line (9 9 9)\n%s" % show(d, pat))
    # duplicate lines in the .fab (the same index twice, the second different)
    lines = fab_for(variants["all_equivalents"]).splitlines()
    dup = lines[:5] + ["%s" % lines[0][:12] + "  100.0000  100.0000"] + lines[5:]
    d = t0_run.run("abin_cov", "duplicate", ins, dat, fab="\n".join(dup) + "\n")
    res.append("== .fab with the first index repeated (different value)\n%s" % show(d, pat))
    # n1, n2 negative or beyond
    idx = [tuple(h) for h in S]
    f_keep, f_omit = hs.partial_factors(s, keep, idx)
    dat1 = [hs.hklf_line(h, float(k * k * abs(a + b) ** 2), 0.03 * float(k * k * abs(a + b) ** 2) + 2.0) for h, a, b in zip(idx, f_keep, f_omit)] + ["   0   0   0    0.00    0.00"]
    fab1 = hs.fab_text(idx, f_omit, "3I4-2F10.4")
    for extra, fvar in [("ABIN -2", "0.99 0.3"), ("ABIN 2", "0.99 0.3"), ("ABIN 1 -2", "0.99 0.3"), ("ABIN 1 2", "0.99 0.3"), ("ABIN 2 2", "0.99 0.3"),
                        ("ABIN 3", "0.99 0.3"), ("ABIN 1 3", "0.99 0.3"), ("ABIN 0 2", "0.99 0.3"), ("ABIN 1.5", "0.99 0.3")]:
        ins2 = hs.subset_ins(s, keep, extra_lines=[extra], fvar=fvar, ls=0)
        d = t0_run.run("abin_cov", "n_%s_%s" % (extra.replace(" ", "_"), fvar.replace(" ", "_")), ins2, dat1, fab=fab1)
        fc = t0_run.text(d, ".fcf")
        res.append("== %s, FVAR %s (data made with A, B x1)\n%s" % (extra, fvar, show(d, pat)))
    return "\n".join(res)

def _noncentro():
    return hs.structure("P 1 21 1", seed=11, d_min=0.9, cell=(7.9, 6.4, 10.9, 90, 97.5, 90), anomalous=True)


def exp_abin_friedel():
    """A non-centrosymmetric structure with an anomalous atom in the part that is omitted: is F(-h) taken as the
    conjugate of A + iB of h, or is a line of its own needed; HKLF 4 with MERG 2 and MERG 3."""
    s = _noncentro()
    names = [a[0] for a in s.atoms]
    keep = [k for k, a in enumerate(s.atoms) if a[0] != "S" and k not in (5, 6)]
    omit = sorted(set(range(len(s.atoms))) - set(keep))
    res = ["atoms %s keep %s omit %s" % (names, keep, omit)]
    k = 0.99
    S = [tuple(h) for h in s.indices]                   # Friedel opposites apart
    Sm = [tuple(-v for v in h) for h in S]
    allidx = S
    f_keep, f_omit = hs.partial_factors(s, keep, allidx)
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|Reflections read|Unique reflections,|Friedel|Flack|Parsons")
    v = k * k * np.abs(f_keep + f_omit) ** 2
    dat = [hs.hklf_line(h, float(x), 0.03 * float(x) + 2.0) for h, x in zip(allidx, v)] + ["   0   0   0    0.00    0.00"]
    # the unique half with the index h only (the Friedel opposite (-h) is not in the .fab)
    seen, half = set(), []
    for i, h in enumerate(S):
        if tuple(-v for v in h) in seen:
            continue
        seen.add(h)
        half.append(i)
    fab_half = hs.fab_text([S[i] for i in half], f_omit[half], "3I4-2F10.4")
    fab_all = hs.fab_text(S, f_omit, "3I4-2F10.4")
    # a .fab that has the conjugate for the Friedel opposite (a wrong one: -h with conj(A+iB) as if there were no anomalous part)
    for merg in (2, 3):
        ins = hs.subset_ins(s, keep, extra_lines=["ABIN", "MERG %d" % merg], fvar="%g" % k)
        for name, fab in [("both_h_and_minus_h", fab_all), ("only_one_of_the_pair", fab_half)]:
            d = t0_run.run("abin_friedel", "m%d_%s" % (merg, name), ins, dat, fab=fab)
            res.append("== MERG %d, .fab: %s\n%s" % (merg, name, show(d, pat)))
    return "\n".join(res)

def exp_abin_friedel2():
    """Which line of a Friedel pair the .fab is read from: poison one of the pair."""
    s = _noncentro()
    keep = [1, 2, 3, 4]
    k = 0.99
    S = [tuple(h) for h in s.indices]
    f_keep, f_omit = hs.partial_factors(s, keep, S)
    res = []
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*")
    v = k * k * np.abs(f_keep + f_omit) ** 2
    dat = [hs.hklf_line(h, float(x), 0.03 * float(x) + 2.0) for h, x in zip(S, v)] + ["   0   0   0    0.00    0.00"]
    pairs = {}
    for i, h in enumerate(S):
        pairs.setdefault(tuple(sorted([h, tuple(-v for v in h)])), []).append(i)
    pos_first = {tuple(-v for v in h) for h in S if (h[2], h[1], h[0]) < (-h[2], -h[1], -h[0])}
    for name, which in [("minus_poisoned", lambda h: (h[2], h[1], h[0]) < (-h[2], -h[1], -h[0])), ("plus_poisoned", lambda h: (h[2], h[1], h[0]) >= (-h[2], -h[1], -h[0]))]:
        fab = np.array(f_omit, dtype=complex)
        for i, h in enumerate(S):
            if which(h):
                fab[i] = 300 + 300j
        ins = hs.subset_ins(s, keep, extra_lines=["ABIN"], fvar="%g" % k)
        d = t0_run.run("abin_friedel2", name, ins, dat, fab=hs.fab_text(S, fab, "3I4-2F10.4"))
        res.append("== %s (the lines of the half with (l,k,h) smaller than that of -h are set to 300+300i... %s)\n%s" % (name, name, show(d, pat)))
    return "\n".join(res)

def exp_abin_hklf5():
    """ABIN with HKLF 5: are A and B taken at the index of each component or at that of the observation."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    k = 0.99
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    idx = s.indices[:300]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    allidx = sorted({tuple(h) for g in groups for h, _ in g})
    f_keep, f_omit = hs.partial_factors(s, keep, allidx)
    pos = {h: i for i, h in enumerate(allidx)}
    res = []
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|Reflections read|TERMINATED")
    fab = hs.fab_text(allidx, f_omit, "3I4-2F10.4")
    tr = {
        "component_index": lambda g, f: sum(scale_of(b) * abs(f_keep[pos[tuple(h)]] + f_omit[pos[tuple(h)]]) ** 2 for h, b in g),
        "observation_index_for_all": lambda g, f: sum(scale_of(b) * abs(f_keep[pos[tuple(h)]] + f_omit[pos[tuple(g[-1][0])]]) ** 2 for h, b in g),
    }
    for name, t in tr.items():
        lines = hs.raw_lines(s, groups, scale_of, absolute=k * k, transform=lambda g, f, t=t: t(g, f))
        ins = hs.subset_ins(s, keep, extra_lines=["ABIN", "BASF 0.3"], fvar="%g" % k, hklf="HKLF 5")
        d = t0_run.run("abin_hklf5", name, ins, lines, fab=fab)
        res.append("== data made with A, B at the %s\n%s" % (name, show(d, pat)))
    # a .fab with only the indices of the observations (the components' indices are missing)
    obs_idx = [tuple(h) for h in idx]
    fab_obs = hs.fab_text(obs_idx, f_omit[[pos[h] for h in obs_idx]], "3I4-2F10.4")
    lines = hs.raw_lines(s, groups, scale_of, absolute=k * k, transform=lambda g, f: tr["component_index"](g, f))
    d = t0_run.run("abin_hklf5", "fab_observation_indices_only", ins, lines, fab=fab_obs)
    res.append("== the .fab has only the indices of the observations\n%s" % show(d, pat))
    return "\n".join(res)

def exp_fcf_hklf5():
    """.fcf for LIST 4, 6, 8 (and 3, 5, 7?) with HKLF 5, and the HKLF 4 TWIN for comparison."""
    s = base()
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    idx = s.indices
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] if i % 3 else [(h, 1)] for i, h in enumerate(idx)]
    groups += [[(hs.apply_law(LAW2, h), 2)] for h in idx[::7]]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    res = []
    for lst in (3, 4, 5, 6, 7, 8):
        ins = hs.ins_for(s, basf=[0.3], lists=("LIST %d" % lst,))
        d = t0_run.run("fcf5", "list%d" % lst, ins, lines)
        t = t0_run.text(d, ".fcf")
        head = [l for l in t.splitlines() if l.startswith("_shelx") or l.startswith(" _refln") or l.startswith("_reflns")]
        n = len([l for l in t.splitlines() if re.match(r"\s+-?\d+\s+-?\d+\s+-?\d+\s+", l)])
        res.append("== HKLF 5, LIST %d: .fcf %d bytes, %d reflection lines\n%s\n%s\n%s" % (lst, len(t), n, "\n".join(head), "\n".join(t.splitlines()[-3:]), show(d, re.compile(r"\*\*|LIST|Warning"))))
    # HKLF 4 TWIN inversion-like law (2 fold), L.S. 0, for LIST 4, 6, 8
    for lst in (4, 6, 8):
        ins = hs.ins_for(s, hklf="HKLF 4", basf=[0.3], twin="TWIN 1 0 0 0 -1 0 0 0 -1 2", lists=("LIST %d" % lst,))
        hk = [hs.hklf_line(h, 10.0 + (i % 50), 2.0) for i, h in enumerate(idx)] + ["   0   0   0    0.00    0.00"]
        d = t0_run.run("fcf5", "hklf4_twin_list%d" % lst, ins, hk)
        t = t0_run.text(d, ".fcf")
        head = [l for l in t.splitlines() if l.startswith("_shelx") or l.startswith(" _refln") or l.startswith("_reflns")]
        n = len([l for l in t.splitlines() if re.match(r"\s+-?\d+\s+-?\d+\s+-?\d+\s+", l)])
        res.append("== HKLF 4 + TWIN, LIST %d: .fcf %d bytes, %d reflection lines\n%s\n%s" % (lst, len(t), n, "\n".join(head), show(d, re.compile(r"\*\*|LIST|Warning"))))
    return "\n".join(res)

def _fcf_rows(text):
    """{(h,k,l): numbers} of the reflection rows of a .fcf (any LIST)."""
    rows = {}
    for l in text.splitlines():
        w = l.split()
        if len(w) >= 5 and re.fullmatch(r"-?\d+", w[0]) and re.fullmatch(r"-?\d+", w[1]) and re.fullmatch(r"-?\d+", w[2]):
            try:
                rows.setdefault(tuple(int(v) for v in w[:3]), []).append([float(v) for v in w[3:] if re.fullmatch(r"[-\d.]+", v)])
            except ValueError:
                pass
    return rows


def exp_fcf_list6():
    """LIST 6 Fo^2 of HKLF 5 for the three kinds of measured lines: a single, a composite, a reflection of domain 2 alone;
    each class once.  Compared with the raw Fo^2 and the components' structure factors."""
    s = hs.structure("P 1 21 1", seed=11, d_min=0.9, cell=(7.9, 6.4, 10.9, 90, 97.5, 90), anomalous=True)
    x = [0.3]
    k = 0.99
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    S = [tuple(h) for h in s.indices]
    # classes in the Laue group 2/m, Friedel merged: take the unique reflections up to Friedel
    seen, uniq = set(), []
    for h in S:
        if tuple(-v for v in h) in seen:
            continue
        seen.add(h)
        uniq.append(h)
    A, B, C = uniq[0::3], uniq[1::3], uniq[2::3]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in A] + [[(h, 1)] for h in B] + [[(hs.apply_law(LAW2, h), 2)] for h in C]
    lines = hs.raw_lines(s, groups, scale_of, absolute=k * k)
    ins = hs.ins_for(s, basf=[0.3], lists=("LIST 6",)).replace("FVAR 1.0", "FVAR %g" % k)
    d = t0_run.run("fcf_list6", "list6", ins, lines)
    ins4 = hs.ins_for(s, basf=[0.3], lists=("LIST 4",)).replace("FVAR 1.0", "FVAR %g" % k)
    d4 = t0_run.run("fcf_list6", "list4", ins4, lines)
    r6 = _fcf_rows(t0_run.text(d, ".fcf"))
    r4 = _fcf_rows(t0_run.text(d4, ".fcf"))
    # the structure model (complete) F and F0
    from takanawa import fourier_data
    xs = s.xs
    def fs(h):
        f, f0 = fourier_data.structure_factors([tuple(h)], xs.crystal_symmetry(), xs)
        return abs(f[0]) ** 2, abs(f0[0]) ** 2
    out = ["LIST 6 and LIST 4 rows: %d and %d (measured lines %d)" % (len(r6), len(r4), len(lines) - 1)]
    out.append("kind  h  raw_Fo2/k2(list4 meas)  list4 Fc2  list6 Fo2' sigma Fc phase | |F|2 |F0|2 of obs index, of components")
    for kind, grp in (("single", B[:4]), ("composite", A[:4]), ("domain2", C[:4])):
        for h in grp:
            idxh = h if kind != "domain2" else hs.apply_law(LAW2, h)
            row4 = r4.get(tuple(idxh)) or r4.get(tuple(-v for v in idxh))
            row6 = r6.get(tuple(idxh)) or r6.get(tuple(-v for v in idxh))
            out.append("%-9s %s  list4 %s  list6 %s  F2,F02 obs %s comp %s" % (kind, idxh, row4, row6, tuple(round(v, 3) for v in fs(idxh)), tuple(round(v, 3) for v in fs(hs.apply_law(LAW2, h)))))
    return "\n".join(out)

def exp_fourier_hklf5():
    """The difference map with HKLF 5: the atom 6 is left out of the model; Q peaks of HKLF 5 data against those of the same structure's HKLF 4 data."""
    s = base()
    keep = [0, 1, 2, 3, 4, 6]
    x = [0.3]
    k = 0.99
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    S = s.indices
    A, B, C = S[0::3], S[1::3], S[2::3]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in A + B] + [[(h, 1)] for h in C]
    groups += [[(hs.apply_law(LAW2, h), 2)] for h in C[::2]]
    lines5 = hs.raw_lines(s, groups, scale_of, absolute=k * k)
    all4 = [[(h, 1)] for h in S]
    lines4 = [l[:28] for l in hs.raw_lines(s, all4, lambda b: 1.0, absolute=k * k)]
    pk = re.compile(r"^Q\d+|Highest peak|Deepest hole|REM")
    out = []
    for name, hklf, lines, basf in (("hklf4_untwinned", "HKLF 4", lines4, None), ("hklf5", "HKLF 5", lines5, [0.3])):
        ins = hs.subset_ins(s, keep, extra_lines=(["BASF 0.3"] if basf else []) + ["FMAP 2", "PLAN 5"], fvar="%g" % k, hklf=hklf, lists=("LIST 4",))
        d = t0_run.run("fourier5", name, ins, lines)
        res = t0_run.text(d, ".res")
        out.append("== %s\n%s" % (name, "\n".join(l for l in res.splitlines() if re.match(r"Q\d+", l) or "peak" in l.lower() or "hole" in l.lower())))
        lst = t0_run.text(d, ".lst")
        i = lst.find("Highest peak")
        out.append("\n".join(l for l in lst.splitlines() if "Highest peak" in l or "Deepest hole" in l or "R1 =" in l or "Fourier" in l))
    out.append("atom 6 (omitted): %s" % (s.atoms[5],))
    return "\n".join(out)

def _stat_block(d):
    t = t0_run.text(d, ".lst").splitlines()
    out = []
    for i, l in enumerate(t):
        if "Reflection statistics for" in l:
            out += [x for x in t[i:i + 12] if x.strip()]
            break
    return "\n".join(out)


def exp_twst():
    """TWST with HKLF 5 and with HKLF 4 TWIN: the heading and counts of the reflection statistics, R values, .fcf rows, Q peaks."""
    s = hs.structure("P 1 21 1", seed=11, d_min=0.9, cell=(7.9, 6.4, 10.9, 90, 97.5, 90), anomalous=True)
    x = [0.3]
    k = 0.99
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    S = [tuple(h) for h in s.indices]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] if i % 2 else [(h, 1)] for i, h in enumerate(S)]
    lines5 = hs.raw_lines(s, groups, scale_of, absolute=k * k, noise=1.0)
    lines4 = [hs.hklf_line(h, 5.0 + (i % 40), 2.0) for i, h in enumerate(S)] + ["   0   0   0    0.00    0.00"]
    out = []
    cases = []
    for twst in (None, 0, 1, 2, 3, -1):
        for kind in ("hklf5_basf", "hklf5_nobasf", "hklf4_twin_basf", "hklf4_twin_nobasf", "hklf4_notwin"):
            cases.append((twst, kind))
    for twst, kind in cases:
        extra = [] if twst is None else ["TWST %d" % twst]
        if kind.startswith("hklf5"):
            ins = hs.ins_for(s, hklf="HKLF 5", basf=[0.3] if kind.endswith("_basf") else None, extra_lines=extra, lists=("LIST 6",))
            lines = lines5
        elif kind.startswith("hklf4_twin"):
            ins = hs.ins_for(s, hklf="HKLF 4", basf=[0.3] if kind.endswith("_basf") else None, twin="TWIN 1 0 0 0 -1 0 0 0 -1 2", extra_lines=extra, lists=("LIST 6",))
            lines = lines4
        else:
            ins = hs.ins_for(s, hklf="HKLF 4", extra_lines=extra, lists=("LIST 6",))
            lines = lines4
        ins = ins.replace("FVAR 1.0", "FVAR %g" % k)
        d = t0_run.run("twst", "%s_twst%s" % (kind, "none" if twst is None else twst), ins, lines)
        lst = t0_run.text(d, ".lst")
        r1 = [l.strip() for l in lst.splitlines() if re.search(r"^ R1 = |wR2 = 0|\*\*|after merging for Fourier", l)]
        rows = len(_fcf_rows(t0_run.text(d, ".fcf")))
        out.append("== %s TWST %s: .fcf rows %d\n%s\n%s" % (kind, twst, rows, _stat_block(d), "\n".join(r1)))
    return "\n".join(out)

def synth_refine_case(noise=1.0, seed=3, nbasf=1, ls=15):
    """A noisy two-domain HKLF 5 data set of the monoclinic structure (composites, singles, domain-2-only lines)."""
    s = base()
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    S = s.indices
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] if i % 3 else [(h, 1)] for i, h in enumerate(S)]
    groups += [[(hs.apply_law(LAW2, h), 2)] for h in S[::5]]
    lines = hs.raw_lines(s, groups, scale_of, noise=noise, seed=seed)
    return s, lines, groups


def exp_refine5():
    """L.S. 15 with HKLF 5: BASF refined from 0.2, its su; the parameter table."""
    s, lines, groups = synth_refine_case()
    ins = hs.ins_for(s, basf=[0.2], ls=15).replace("U", "U")
    # a refinable model: the atoms are given an anisotropic-free start; keep as is (isotropic U 0.03)
    d = t0_run.run("refine5", "ls15", ins, lines)
    lst = t0_run.text(d, ".lst")
    out = [l for l in lst.splitlines() if re.search(r"BASF|wR2 =|R1 =|Mean shift|GooF|Flack|before cycle", l)]
    return "\n".join(out[-40:]) + "\n" + "\n".join(t0_run.grep(d, [r"^BASF"], suffix=".res"))

def exp_lst_diff():
    """The .lst of HKLF 5 against the .lst of HKLF 4 for the same measured lines (the sections that differ)."""
    s, lines, groups = synth_refine_case()
    ins5 = hs.ins_for(s, basf=[0.3], ls=2)
    d5 = t0_run.run("lstdiff", "h5", ins5, lines)
    pos = [l[:28] for l in lines[:-1] if int(l[28:32]) > 0] + ["   0   0   0    0.00    0.00"]
    # HKLF 4 merges the equivalent lines: give it the same lines (MERG 0 so that nothing is merged)
    ins4 = hs.ins_for(s, hklf="HKLF 4", ls=2, extra_lines=["MERG 0"])
    d4 = t0_run.run("lstdiff", "h4", ins4, pos)
    import difflib
    a = [l.rstrip() for l in t0_run.text(d4, ".lst").splitlines()]
    b = [l.rstrip() for l in t0_run.text(d5, ".lst").splitlines()]
    skip = re.compile(r"started at|finished at|Time profile|^\s+\d+\.\d\d:|Total elapsed|h[45]\s|Running|Command line")
    a = [l for l in a if not skip.search(l)]
    b = [l for l in b if not skip.search(l)]
    diff = [l for l in difflib.unified_diff(a, b, "HKLF4_MERG0", "HKLF5", lineterm="", n=0) if not l.startswith("@@")]
    return "\n".join(diff[:140])

def exp_negative_fc():
    """BASF values that make the scale of batch 1 negative (1 - sum < 0): Fc^2 of the composites goes negative."""
    s = base()
    x = [0.3, 0.2]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    law3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
    idx = s.indices[:300]
    groups = [[(hs.apply_law(law3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    out = []
    for name, basf in (("neg_prime", [0.8, 0.7]), ("sum_one", [0.5, 0.5]), ("neg_basf", [-0.2, 0.4])):
        d = t0_run.run("negfc", name, hs.ins_for(s, basf=basf, ls=0), lines)
        lst = t0_run.text(d, ".lst")
        i = lst.find("Most Disagreeable")
        tbl = lst[i:i + 1800].splitlines()[6:14]
        out.append("== BASF %s\n%s\n%s" % (basf, show(d, re.compile(r"\*\*|R1 = |wR2 = 0\.|before cycle|BASF")), "\n".join(tbl)))
    return "\n".join(out)

def exp_shel_component():
    """SHEL with a component outside the limits: is it dropped from Fc (Fo made with the component's contribution
    or without it)?"""
    s = base()
    x = [0.3]
    uc = s.xs.unit_cell()
    idx = [h for h in s.indices if uc.d(h) > 1.6][:40]
    far = [h for h in s.indices if uc.d(h) < 1.1][:40]
    out = []
    for name, with_comp in (("fo_with_component", True), ("fo_without_component", False)):
        scale_of = (lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]) if with_comp else (lambda b: (1 - sum(x)) if abs(b) == 1 else 0.0)
        groups = [[(c, -2), (o, 1)] for o, c in zip(idx, far)]
        lines = hs.raw_lines(s, groups, scale_of)
        d = t0_run.run("shelcomp", name, hs.ins_for(s, basf=[0.3], extra_lines=["SHEL 20 1.1"]), lines)
        out.append("== SHEL 20 1.1, observations inside, components outside; Fo %s\n%s" % (name, show(d, re.compile(r"wR2 = 0\.|R1 = 0|Reflections read|outside|rejected"))))
    return "\n".join(out)

def exp_abin_twin4():
    """ABIN with HKLF 4 + TWIN: A and B at the index of each component (h and the law applied to h), or at the data index only."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    k = 0.99
    x = 0.3
    idx = s.indices
    comp = [hs.apply_law(LAW2, h) for h in idx]
    allidx = sorted({tuple(h) for h in idx} | {tuple(h) for h in comp})
    f_keep, f_omit = hs.partial_factors(s, keep, allidx)
    pos = {h: i for i, h in enumerate(allidx)}
    res = []
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|Reflections read|TERMINATED|Unique reflections,")
    fab = hs.fab_text(allidx, f_omit, "3I4-2F10.4")
    for name, fn in (("fab_at_each_component", lambda h, c: (1 - x) * abs(f_keep[pos[tuple(h)]] + f_omit[pos[tuple(h)]]) ** 2 + x * abs(f_keep[pos[tuple(c)]] + f_omit[pos[tuple(c)]]) ** 2),
                     ("fab_at_data_index_for_both", lambda h, c: (1 - x) * abs(f_keep[pos[tuple(h)]] + f_omit[pos[tuple(h)]]) ** 2 + x * abs(f_keep[pos[tuple(c)]] + f_omit[pos[tuple(h)]]) ** 2)):
        v = [k * k * fn(h, c) for h, c in zip(idx, comp)]
        sc = 3000.0 / max(v)
        dat = [hs.hklf_line(h, float(a), 0.03 * float(a) + 2.0) for h, a in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
        ins = hs.subset_ins(s, keep, extra_lines=["ABIN", "TWIN %s 2" % " ".join(map(str, LAW2)), "BASF 0.3"], fvar="%g" % k)
        d = t0_run.run("abin_twin4", name, ins, dat, fab=fab)
        res.append("== data with A, B %s\n%s" % (name, show(d, pat)))
    return "\n".join(res)

def exp_abin_twin4_baseline():
    """The same without ABIN and without omitted atoms: does HKLF 4 + TWIN reproduce the mixture exactly?"""
    s = base()
    k, x = 0.99, 0.3
    idx = s.indices
    comp = [hs.apply_law(LAW2, h) for h in idx]
    allidx = sorted({tuple(h) for h in idx} | {tuple(h) for h in comp})
    f = hs.intensities(s, allidx)
    pos = {h: i for i, h in enumerate(allidx)}
    v = [k * k * ((1 - x) * f[pos[tuple(h)]] + x * f[pos[tuple(c)]]) for h, c in zip(idx, comp)]
    dat = [hs.hklf_line(h, float(a), 0.03 * float(a) + 2.0) for h, a in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|Reflections read|Unique reflections,")
    out = []
    for merg in (2, 3):
        ins = hs.ins_for(s, hklf="HKLF 4", basf=[0.3], twin="TWIN %s 2" % " ".join(map(str, LAW2)), extra_lines=["MERG %d" % merg]).replace("FVAR 1.0", "FVAR %g" % k)
        d = t0_run.run("abin_twin4", "baseline_merg%d" % merg, ins, dat)
        out.append("== TWIN, no ABIN, MERG %d\n%s" % (merg, show(d, pat)))
    return "\n".join(out)

def exp_abin_twin4_metric():
    """HKLF 4 + TWIN with a law that keeps the metric (P2_1 2_1 2_1, a = b, law 0 1 0 1 0 0 0 0 -1): baseline, then ABIN."""
    s = hs.structure("P 21 21 21", seed=5, d_min=0.9, cell=(7.9, 7.9, 10.9, 90, 90, 90))
    law = (0, 1, 0, 1, 0, 0, 0, 0, -1)
    keep = [0, 1, 2, 3, 4]
    k, x = 0.99, 0.3
    idx = s.indices
    comp = [hs.apply_law(law, h) for h in idx]
    allidx = sorted({tuple(h) for h in idx} | {tuple(h) for h in comp})
    pos = {h: i for i, h in enumerate(allidx)}
    f_keep, f_omit = hs.partial_factors(s, keep, allidx)
    full = np.abs(f_keep + f_omit) ** 2
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|Reflections read|TERMINATED")
    out = []
    v = [k * k * ((1 - x) * full[pos[tuple(h)]] + x * full[pos[tuple(c)]]) for h, c in zip(idx, comp)]
    dat = [hs.hklf_line(h, float(a), 0.03 * float(a) + 2.0) for h, a in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    ins = hs.ins_for(s, hklf="HKLF 4", basf=[x], twin="TWIN %s 2" % " ".join(map(str, law))).replace("FVAR 1.0", "FVAR %g" % k)
    d = t0_run.run("abin_twin4", "metric_baseline", ins, dat)
    out.append("== no ABIN, complete model, TWIN with a metric-keeping law\n%s" % show(d, pat))
    fab = hs.fab_text(allidx, f_omit, "3I4-2F10.4")
    for name, fn in (("fab_at_each_component", lambda h, c: (1 - x) * full[pos[tuple(h)]] + x * full[pos[tuple(c)]]),
                     ("fab_of_data_index_for_both", lambda h, c: (1 - x) * full[pos[tuple(h)]] + x * abs(f_keep[pos[tuple(c)]] + f_omit[pos[tuple(h)]]) ** 2)):
        v = [k * k * fn(h, c) for h, c in zip(idx, comp)]
        dat = [hs.hklf_line(h, float(a), 0.03 * float(a) + 2.0) for h, a in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
        ins = hs.subset_ins(s, keep, extra_lines=["ABIN", "TWIN %s 2" % " ".join(map(str, law)), "BASF %g" % x], fvar="%g" % k)
        d = t0_run.run("abin_twin4", "metric_" + name, ins, dat, fab=fab)
        out.append("== ABIN, data made with A, B %s\n%s" % (name, show(d, pat)))
    return "\n".join(out)

def exp_abin_fab_end():
    """The end of a .fab: without a 0 0 0 line, an extra index before it, real lines after it."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    k = 0.99
    idx = s.indices
    f_keep, f_omit = hs.partial_factors(s, keep, idx)
    v = k * k * np.abs(f_keep + f_omit) ** 2
    dat = [hs.hklf_line(h, float(x), 0.03 * float(x) + 2.0) for h, x in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    ins = hs.subset_ins(s, keep, extra_lines=["ABIN"], fvar="%g" % k)
    body = hs.fab_text(idx, f_omit, "3I4-2F10.4").splitlines()[:-1]        # without the terminating line
    pat = re.compile(r"R1 = 0|wR2 = 0\.|\*\*|TERMINATED")
    out = []
    variants = {
        "no_terminator": body,
        "extra_before_terminator": body + ["   9   9   9    1.00    1.00", "   0   0   0    0.00    0.00"],
        "terminator_then_extra": body + ["   0   0   0    0.00    0.00", "   9   9   9    1.00    1.00"],
        "terminator_in_the_middle": body[:400] + ["   0   0   0    0.00    0.00"] + body[400:],
        "blank_lines_and_tabs": [l for pair in zip(body, [""] * len(body)) for l in pair],
    }
    for name, lines in variants.items():
        d = t0_run.run("abin_end", name, ins, dat, fab="\n".join(lines) + "\n")
        out.append("== .fab %s\n%s" % (name, show(d, pat)))
    return "\n".join(out)

def exp_abin_outputs():
    """What ABIN does to LIST 6 (Fc, phase) and to the difference map (the omitted atoms should not show as peaks)."""
    s = base()
    keep = [0, 1, 2, 3, 4]
    k = 0.99
    idx = s.indices
    f_keep, f_omit = hs.partial_factors(s, keep, idx)
    v = k * k * np.abs(f_keep + f_omit) ** 2
    dat = [hs.hklf_line(h, float(x), 0.03 * float(x) + 2.0) for h, x in zip(idx, v)] + ["   0   0   0    0.00    0.00"]
    fab = hs.fab_text(idx, f_omit, "3I4-2F10.4")
    out = []
    for name, extra in (("abin", ["ABIN"]), ("no_abin", [])):
        ins = hs.subset_ins(s, keep, extra_lines=extra + ["FMAP 2", "PLAN 6"], fvar="%g" % k, lists=("LIST 6",))
        d = t0_run.run("abin_out", name, ins, dat, fab=fab if extra else None)
        rows = _fcf_rows(t0_run.text(d, ".fcf"))
        h = (2, 0, 0) if (2, 0, 0) in rows else sorted(rows)[5]
        i = idx.index(h) if h in idx else None
        res = t0_run.text(d, ".res")
        qs = [l for l in res.splitlines() if re.match(r"Q\d+", l)]
        lst = t0_run.text(d, ".lst")
        out.append("== %s\n%s\nLIST 6 row %s: %s ; |F_keep| %.3f |F_keep+F_omit| %.3f\n%s\n%s" % (
            name, show(d, re.compile(r"\*\*|wR2 = 0\.|R1 = 0")), h, rows.get(h), abs(f_keep[i]) if i is not None else float("nan"),
            abs(f_keep[i] + f_omit[i]) if i is not None else float("nan"), "\n".join(qs[:4]),
            "\n".join(l for l in lst.splitlines() if "Highest peak" in l or "Deepest hole" in l)))
    return "\n".join(out)

def exp_fcf_list6_noisy():
    """The Fo' of LIST 6 with noisy data: which of the formulas holds (centrosymmetric, one measurement per class)."""
    s = base()
    x = [0.3]
    k = 0.99
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    S = s.indices
    seen, uniq = set(), []
    for h in S:
        if tuple(-v for v in h) in seen:
            continue
        seen.add(h)
        uniq.append(h)
    A, B, C = uniq[0::3], uniq[1::3], uniq[2::3]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in A] + [[(h, 1)] for h in B] + [[(hs.apply_law(LAW2, h), 2)] for h in C]
    lines = hs.raw_lines(s, groups, scale_of, absolute=k * k, noise=1.0, seed=4)
    ins = hs.ins_for(s, basf=[0.3], lists=("LIST 6",)).replace("FVAR 1.0", "FVAR %g" % k)
    d = t0_run.run("fcf_list6n", "list6", ins, lines)
    r6 = _fcf_rows(t0_run.text(d, ".fcf"))
    # the raw observations by index (the observation lines are the ones with a positive batch)
    obs = {}
    for g, line in zip([None] * 0, []):
        pass
    k_ = 0
    fo_raw = []
    for g in groups:
        for h, b in g:
            line = lines[k_]
            k_ += 1
            if b > 0:
                fo_raw.append((tuple(h), b, float(line[12:20]), float(line[20:28]), g))
    rep = {}
    out = ["rows %d, measured lines %d" % (len(r6), len(fo_raw)), "kind  index  Fo2_raw  list6 Fo2'  H1 (Fo2/k2*F2obs/Imix)  H2 (Fo2/k2/s_obs)  H3 (F2obs)"]
    cache = {}
    def f2(h):
        if h not in cache:
            cache[h] = float(hs.intensities(s, [h])[0])
        return cache[h]
    n = 0
    stats = {"H1": 0.0, "H2": 0.0, "H3": 0.0}
    from takanawa import reflections
    sgrp = s.xs.space_group()
    from collections import Counter
    count = Counter(reflections.representative(h, sgrp, True) for h, *_ in fo_raw)
    for h, b, fo, sg, g in fo_raw:
        if count[reflections.representative(h, sgrp, True)] != 1:
            continue                        # classes with two or more measurements are merged in LIST 6
        row = r6.get(h) or r6.get(tuple(-v for v in h))
        if row is None:
            continue
        mix = sum(scale_of(bb) * f2(tuple(hh)) for hh, bb in g)
        h1 = fo / (k * k) * f2(h) / mix
        h2 = fo / (k * k) / scale_of(b)
        h3 = f2(h)
        v = row[0][0]
        kind = "composite" if len(g) > 1 else ("single" if b == 1 else "domain2")
        if n < 14 and (n % 4 == 0 or kind != "single"):
            out.append("%-9s %-14s %9.2f %9.2f   %9.2f   %9.2f   %9.2f" % (kind, h, fo, v, h1, h2, h3))
        n += 1
        for name, val in (("H1", h1), ("H2", h2), ("H3", h3)):
            stats[name] += abs(val - v) / max(abs(v), 1.0)
    out.append("mean relative difference over the %d lines of single-measurement classes: %s" % (n, {a: round(v / n, 4) for a, v in stats.items()}))
    return "\n".join(out)

def exp_twst2_count():
    """TWST 2 with HKLF 5: which lines make up 'twin component 2 only' (the lines with |batch| = 2, either sign?)."""
    s = base()
    lines, rows = hs.hklf5(s, [LAW2], [0.3], overlap=0.6, noise=0.0)
    n_comp = sum(1 for l in lines[:-1] if l[28:32].strip() == "-2")
    n_pos2 = sum(1 for l in lines[:-1] if l[28:32].strip() == "2")
    n_pos1 = sum(1 for l in lines[:-1] if l[28:32].strip() == "1")
    idx2 = {tuple(int(l[i:i + 4]) for i in (0, 4, 8)) for l in lines[:-1] if l[28:32].strip() in ("-2", "2")}
    out = ["lines with batch 1: %d, batch -2: %d, batch 2: %d, distinct indices among |batch| = 2: %d" % (n_pos1, n_comp, n_pos2, len(idx2))]
    for twst in (1, 2):
        d = t0_run.run("twst2", "twst%d" % twst, hs.ins_for(s, basf=[0.3], extra_lines=["TWST %d" % twst]), lines)
        out.append("== TWST %d\n%s" % (twst, _stat_block(d)))
    return "\n".join(out)

def exp_sump_hklf5():
    """SUMP with the BASF of HKLF 5 (three domains), and a free variable shared with the BASF numbering."""
    s = base()
    x = [0.3, 0.2]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    law3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
    idx = s.indices[:300]
    groups = [[(hs.apply_law(law3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx]
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0)
    out = []
    for name, extra in (("sump_basf_sum", ["SUMP 0.5 0.01 1 2 1 3"]), ("sump_basf1_only", ["SUMP 0.3 0.01 1 2"])):
        d = t0_run.run("sump5", name, hs.ins_for(s, basf=[0.2, 0.2], extra_lines=extra, ls=4), lines)
        out.append("== %s\n%s" % (name, show(d, re.compile(r"\*\*|restraints|R1 = |wR2 = 0\.|SUMP|BASF  "))))
    return "\n".join(out)

def exp_flack_hklf5():
    """The Flack x of HKLF 5 data of an inversion-twinned crystal with two domains: does shelxl recover the inversion fraction?"""
    from takanawa.shelx import build as _build
    s = hs.structure("P 1 21 1", seed=11, d_min=0.9, cell=(7.9, 6.4, 10.9, 90, 97.5, 90), anomalous=True)
    s.ins = s.ins.replace("DISP $S 0.3 0.8 0", "DISP $S 0.3 5.0 0")
    s.xs = _build.build(s.ins).xray_structure
    xf, xd = 0.3, 0.25
    k = 0.99
    scale_of = lambda b: (1 - xd) if abs(b) == 1 else xd
    S = [tuple(h) for h in s.indices]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] if i % 2 else [(h, 1)] for i, h in enumerate(S)]
    cache = {}
    def i_f(h):
        if h not in cache:
            a, b = hs.intensities(s, [h, tuple(-v for v in h)])
            cache[h] = (1 - xf) * a + xf * b
        return cache[h]
    lines = hs.raw_lines(s, groups, scale_of, absolute=k * k, noise=1.0, seed=6,
                         transform=lambda g, f: sum(scale_of(b) * i_f(tuple(h)) for h, b in g))
    out = []
    for name, basf in (("basf_0.25", [0.25]),):
        ins = hs.ins_for(s, basf=basf, lists=("LIST 6",)).replace("FVAR 1.0", "FVAR %g" % k).replace("DISP $S 0.3 0.8 0", "DISP $S 0.3 5.0 0")
        d = t0_run.run("flack5", name, ins, lines)
        lst = t0_run.text(d, ".lst")
        out.append("== data: inversion fraction %.2f, domain fraction %.2f\n%s" % (xf, xd, "\n".join(l for l in lst.splitlines() if "Flack" in l or "Parsons" in l or "quotients" in l or "Friedel pairs" in l or "R1 = " in l)))
    # the control: every line a single of batch 1 (no composite, no second domain), the same inversion fraction
    groups1 = [[(h, 1)] for h in S]
    lines1 = hs.raw_lines(s, groups1, lambda b: 1.0, absolute=k * k, noise=1.0, seed=6, transform=lambda g, f: i_f(tuple(g[0][0])))
    ins = hs.ins_for(s, basf=[0.25], lists=("LIST 6",)).replace("FVAR 1.0", "FVAR %g" % k).replace("DISP $S 0.3 0.8 0", "DISP $S 0.3 5.0 0")
    d = t0_run.run("flack5", "control_singles", ins, lines1)
    lst = t0_run.text(d, ".lst")
    out.append("== control: singles only (BASF 0.25 given, unused), inversion fraction %.2f\n%s" % (xf, "\n".join(l for l in lst.splitlines() if "Flack" in l or "Parsons" in l or "quotients" in l)))
    # the same data as HKLF 4 (no twin), for the plain Flack of this inversion fraction
    ins4 = hs.ins_for(s, hklf="HKLF 4", lists=("LIST 6",)).replace("FVAR 1.0", "FVAR %g" % k).replace("DISP $S 0.3 0.8 0", "DISP $S 0.3 5.0 0")
    d = t0_run.run("flack5", "control_hklf4", ins4, [l[:28] for l in lines1[:-1]] + ["   0   0   0    0.00    0.00"])
    lst = t0_run.text(d, ".lst")
    out.append("== control: the same singles as HKLF 4 (MERG 2)\n%s" % "\n".join(l for l in lst.splitlines() if "Flack" in l or "Parsons" in l or "quotients" in l))
    return "\n".join(out)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        print("#" * 10, name)
        print(globals()[name]())
