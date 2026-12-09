"""Runs of shelxl on synthetic HKLF 5 inputs for the .fcf (LIST 4 and 6), the difference map and the Q peaks (step T-1b, issue
takanawa_private#11).  Each `exp_*` writes its inputs under out/t1b/exp/<group>/, runs shelxl and prints what it found; run one with
`PYTHONPATH=src env/bin/python scripts/dev/probe_t1b_fcf.py exp_name`.  The findings are in docs/findings/hklf5-abin-twst.md
(`T-1b`)."""

from __future__ import annotations

import random
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hklf5_synth as hs            # noqa: E402
import t0_run                       # noqa: E402

t0_run.ROOT = Path(__file__).resolve().parents[2] / "out" / "t1b" / "exp"

CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)
LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)


def base(d_min=1.0, seed=7, symbol="P 1 21/c 1", cell=CELL, anomalous=False):
    return hs.structure(symbol, seed=seed, d_min=d_min, cell=cell, anomalous=anomalous)


def fcf_rows(text):
    """The reflection rows of a .fcf (LIST 4: h k l fc2 fo2 sigma status; LIST 6: h k l fo2 sigma fc phase) as
    (index, [numbers]) in the order of the file."""
    rows, inside = [], False
    for line in text.splitlines():
        if line.strip().startswith("_refln_") or line.strip() == "loop_":
            inside = line.strip().startswith("_refln_") or inside
            continue
        w = line.split()
        if inside and len(w) >= 6 and all(re.fullmatch(r"-?\d+", v) for v in w[:3]):
            rows.append((tuple(int(v) for v in w[:3]), [float(v) for v in w[3:] if re.fullmatch(r"-?[\d.]+(e[-+]?\d+)?", v)]))
    return rows


def header(text):
    return {m.group(1): m.group(2) for m in re.finditer(r"^(_\w+)\s+(\S+)", text, re.M) if m.group(1).startswith(("_shelx_F", "_shelx_refln", "_exptl", "_reflns"))}


def exp_list4_order():
    """The rows of a LIST 4 .fcf: their order and their indices against the lines of the file."""
    s = base()
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    rng = random.Random(3)
    idx = list(s.indices)
    rng.shuffle(idx)
    uc = s.xs.unit_cell()
    groups = []
    for i, h in enumerate(idx[:120]):
        groups.append([(hs.apply_law(LAW2, h), -2), (h, 1)] if i % 3 else [(h, 1)])
    # an observation written as a symmetry equivalent of an index that is also in the file
    h0 = idx[200]
    groups.append([(h0, 1)])
    groups.append([(tuple(-v for v in h0), 1)])                      # Friedel opposite (the same class in P2(1)/c)
    groups.append([((-h0[0], h0[1], -h0[2]), 1)])                    # the two-fold
    groups.append([(h0, 1)])                                         # the same line again
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0, seed=2)
    ins = hs.ins_for(s, basf=[0.3], lists=("LIST 4",)).replace("FVAR 1.0", "FVAR 0.55")
    d = t0_run.run("list4_order", "a", ins, lines)
    fcf = t0_run.text(d, ".fcf")
    rows = fcf_rows(fcf)
    obs = [(tuple(int(l[i:i + 4]) for i in (0, 4, 8)), int(l[28:32])) for l in lines[:-1]]
    obs = [o for o, b in obs if b > 0]
    print("rows", len(rows), "observations", len(obs))
    print("same order as the observation lines:", [r[0] for r in rows] == obs)
    print(header(fcf))
    for k, (r, o) in enumerate(zip(rows, obs)):
        if r[0] != o:
            print("differs at", k, r, o)
            break
    for r in rows[-6:]:
        print(r)
    print(obs[-6:])


def _tests():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests" / "shelxl"))
    import test_hklf5
    return test_hklf5


def exp_list4_dropped():
    """What the rows of LIST 4 are for the groups that have an absent observation, a component that is the measurement, OMITs, SHEL."""
    t = _tests()
    s = base(d_min=0.9)
    spec = [["p-", "p+"], ["p-", "a+"], ["a-", "p+"], ["a+"], ["p-", "p+!"], ["p-", "f+"], ["p-p-", "a+"] if False else ["p-", "p-", "a+"],
            ["p-!", "p+"], ["f-", "p+"], ["p-", "z+"], ["p+"]]
    lines, omits = t.stream_input(s, spec, seed=3)
    ins = hs.ins_for(s, basf=[0.3], extra_lines=omits + ["SHEL 20 1.0"], lists=("LIST 4",)).replace("FVAR 1.0", "FVAR 0.55")
    d = t0_run.run("list4_dropped", "a", ins, lines)
    fcf = t0_run.text(d, ".fcf")
    rows = fcf_rows(fcf)
    print(omits)
    print("lines (first 24):")
    for l in lines[:24]:
        print("  ", l)
    print("rows (first 12):")
    for r in rows[:12]:
        print("  ", r)
    print(len(rows), "rows;", header(fcf))
    print(t0_run.grep(d, [r"Reflections read", r"absence", r"suppressed"]))


def _classes_input(s, n_classes=150, seed=5, max_members=4, scale=3000.0):
    """HKLF 5 lines of single measurements (batch 1) whose classes (the symmetry equivalents, Friedel opposites in
    a centrosymmetric group) have 1 to `max_members` lines at random equivalents, each with its own Fo^2 and sigma
    (sigma 0.5 to 12, Fo^2 within 10 sigma of the model's): returns (lines, groups) with groups a list of
    (class index, [(written index, fo, sigma)])."""
    from takanawa import reflections
    rng = random.Random(seed)
    sg = s.xs.space_group()
    friedel = True
    uniq = {}
    for h in s.indices:
        uniq.setdefault(reflections.representative(h, sg, friedel), h)
    classes = list(uniq)
    rng.shuffle(classes)
    classes = classes[:n_classes]
    fsq = dict(zip(classes, hs.intensities(s, classes)))
    top = max(fsq.values())
    lines, groups = [], []
    fsq_of = lambda h: float(hs.intensities(s, [h])[0])
    for c in classes:
        members = {tuple(int(v) for v in e.h()) for e in __import__("cctbx").miller.sym_equiv_indices(sg, c).indices()}
        members |= {tuple(-v for v in m) for m in members}
        members = sorted(members)
        m = rng.randint(1, max_members)
        picked = [rng.choice(members) for _ in range(m)]
        entry = []
        for h in picked:
            truth = 0.7 * fsq_of(h) * scale / top
            sigma = rng.uniform(0.5, 12.0)
            fo = truth + rng.gauss(0, 1.5 * sigma)
            entry.append((h, fo, sigma))
            lines.append(hs.hklf_line(h, fo, sigma, 1))
        groups.append((c, entry))
    rng.shuffle(lines)
    lines.append(hs.hklf_line((0, 0, 0), 0.0, 0.0, 0))
    return lines, groups


def exp_list6_weights():
    """How a class of two or more lines is merged in LIST 6 (centrosymmetric P2(1)/c, singles of batch 1)."""
    s = base()
    lines, groups = _classes_input(s)
    ins = lambda lst: hs.ins_for(s, basf=[0.3], lists=("LIST %d" % lst,)).replace("FVAR 1.0", "FVAR 0.55")
    d6 = t0_run.run("list6_weights", "l6", ins(6), lines)
    d4 = t0_run.run("list6_weights", "l4", ins(4), lines)
    r6 = {r[0]: r[1] for r in fcf_rows(t0_run.text(d6, ".fcf"))}
    r4 = fcf_rows(t0_run.text(d4, ".fcf"))
    raw = [(tuple(int(l[i:i + 4]) for i in (0, 4, 8)), float(l[12:20]), float(l[20:28])) for l in lines[:-1]]
    k = np.median([a[1] / b[1][1] for a, b in zip(raw, r4) if abs(b[1][1]) > 50])
    print("rows", len(r6), "classes", len(groups), "K", k, "K spread", np.std([a[1] / b[1][1] for a, b in zip(raw, r4) if abs(b[1][1]) > 50]))
    print(header(t0_run.text(d6, ".fcf")), header(t0_run.text(d4, ".fcf")))
    cands = {}
    worst = {}
    for c, entry in groups:
        row = r6.get(c)
        if row is None:
            print("class missing", c)
            continue
        sg_ = np.array([e[2] for e in entry])
        fo = np.maximum(np.array([e[1] for e in entry]), -sg_)          # OMIT -2: Fo^2 below -sigma is -sigma
        f_sq = float(hs.intensities(s, [c])[0])
        i_mix = 0.7 * f_sq
        fop = fo / k * f_sq / i_mix
        sp = sg_ / k * f_sq / i_mix
        n = len(fo)
        w_shelx = np.where(fo > 3 * sg_, fo / sg_ ** 2, 3 / sg_)
        w_inv = 1 / sg_ ** 2
        out = {}
        for wname, w in (("shelx", w_shelx), ("inv", w_inv), ("equal", np.ones(n))):
            out["mean/" + wname] = float((w * fop).sum() / w.sum())
        ext = float(np.sqrt(1 / (1 / sp ** 2).sum()))
        mean = out["mean/shelx"]
        sint = float(np.abs(fop - mean).sum() / (n * np.sqrt(n - 1))) if n > 1 else 0.0
        sig = {"ext": ext, "max(int,ext)": max(ext, sint), "ext_unscaled": float(np.sqrt(1 / (1 / (sg_ / k) ** 2).sum()))}
        for key, v in out.items():
            e = abs(max(v, 0) - row[0])
            worst.setdefault(key, []).append((e, n, c))
        for key, v in sig.items():
            e = abs(v - row[1])
            worst.setdefault("sigma/" + key, []).append((e, n, c))
    for key, lst in worst.items():
        lst.sort(reverse=True)
        multi = [x for x in lst if x[1] > 1]
        print("%-20s max err %.3f (n=%d %s); multi-line max %.3f; single max %.3f" % (key, lst[0][0], lst[0][1], lst[0][2], multi[0][0] if multi else 0, max([x[0] for x in lst if x[1] == 1], default=0)))


def exp_nolist():
    """Does shelxl write a .fcf for HKLF 5 with no LIST, with LIST 1, 2, 3 and 6 (HKLF 4 for comparison)?"""
    s = base()
    lines = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=1)[0]
    lines4 = [l[:28] for l in lines]
    for name, hklf, lst, hk in (("hklf5_none", "HKLF 5", (), lines), ("hklf5_list2", "HKLF 5", ("LIST 2",), lines),
                                ("hklf5_list1", "HKLF 5", ("LIST 1",), lines), ("hklf5_list6", "HKLF 5", ("LIST 6",), lines),
                                ("hklf4_none", "HKLF 4", (), lines4), ("hklf4_list2", "HKLF 4", ("LIST 2",), lines4)):
        ins = hs.ins_for(s, hklf=hklf, basf=[0.3] if hklf == "HKLF 5" else None, lists=lst).replace("FVAR 1.0", "FVAR 0.55")
        d = t0_run.run("nolist", name, ins, hk)
        f = d / (name + ".fcf")
        text = f.read_text() if f.exists() else None
        print(name, "fcf:", None if text is None else (len(text), len(fcf_rows(text)), header(text).get("_shelx_refln_list_code")))


def both(group, name, ins, lines, show=True):
    """shelxl and takanawa on the input; compares the .fcf (fcf_check) and returns (report, out)."""
    from takanawa.dev import fcf_check, listing_check
    d = t0_run.ROOT / group / name
    out = listing_check.run_both(ins, "\n".join(lines) + "\n", d, name, mem="2g")
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
    if show:
        print(fcf_check.format_report(rep))
        a, b = fcf_check.read(out["shelxl_fcf"]), fcf_check.read(out["takanawa_fcf"])
        print("rows %d / %d; F_calc_max %s / %s; d_high %s / %s" % (len(a.rows), len(b.rows), a.f_calc_max, b.f_calc_max, a.d_high, b.d_high))
    return rep, out


def exp_cmp_basic():
    s = base()
    lines = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=1)[0]
    for lst in (4, 6):
        ins = hs.ins_for(s, basf=[0.3], lists=("LIST %d" % lst,)).replace("FVAR 1.0", "FVAR 0.55")
        print("== LIST", lst)
        both("cmp_basic", "l%d" % lst, ins, lines)


def verdict(rep):
    return "OK" if rep.ok else "FAIL " + "; ".join(
        ([("same reflections" if not rep.same_reflections else "")] if not rep.same_reflections else [])
        + rep.header + ["fc2 over %d (max %.3f)" % (rep.fc2_over, rep.fc2_beyond_max)] * bool(rep.fc2_over)
        + ["phase over %d (max %s)" % (rep.phase_over, rep.phase_max)] * bool(rep.phase_over)
        + ["fo2 over %d (max %.3f)" % (rep.fo2_over, rep.fo2_beyond_max)] * bool(rep.fo2_over)
        + ["sigma over %d (max %.3f)" % (rep.sigma_over, rep.sigma_beyond_max)] * bool(rep.sigma_over))


def _suite_cases():
    """(name, structure, ins factory arguments, lines) of the inputs of the .fcf comparison."""
    t = _tests()
    cases = {}
    s = base()
    cases["centro 2 domains"] = (s, dict(basf=[0.3]), hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=1)[0])
    sa = base(symbol="P 1 21 1", seed=11, d_min=0.9, anomalous=True)
    cases["P21 f'' 2 domains"] = (sa, dict(basf=[0.3]), hs.hklf5(sa, [LAW2], [0.3], noise=1.0, seed=2)[0])
    cases["centro 3 domains"] = (s, dict(basf=[0.3, 0.2]), hs.hklf5(s, [LAW2, LAW3], [0.3, 0.2], noise=1.0, seed=3)[0])
    cases["P21 f'' 3 domains"] = (sa, dict(basf=[0.3, 0.2]), hs.hklf5(sa, [LAW2, LAW3], [0.3, 0.2], noise=1.0, seed=3)[0])
    cases["centro no basf"] = (s, dict(), hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=1)[0])
    lines, _ = _classes_input(s)
    cases["centro classes of lines"] = (s, dict(), lines)
    linesa, _ = _classes_input(sa, seed=6)
    cases["P21 f'' classes of lines"] = (sa, dict(), linesa)
    return cases


def _stream_cases():
    t = _tests()
    s = base(d_min=0.9)
    cases = {}
    lines, extra = t.more_input(s)
    cases["stream more_input"] = (s, dict(basf=[0.3], extra_lines=extra), lines)
    N = ["p-", "p+"]
    forms = {
        "shel": ([N, ["p-", "f+"], ["a+"], N], True),
        "used once": ([N, ["p-", "p+!"], ["a+"], ["a+"], N], False),
        "two before": ([N, ["p-", "p+!"], ["p-", "p+!"], ["a+"], ["a+"], N], False),
        "absent group first": ([["a-", "a+"], ["p-", "a+!"], N, N], False),
        "start": ([["a+"], ["p-", "p+!"], ["a+"], N], False),
        "absent component": ([N, ["a-", "p+!"], ["a+"], N], False),
        "outside component": ([N, ["f-", "p+!"], ["a+"], N], True),
        "absent and omitted": ([N, ["p-", "p+!"], ["a+!"], N], False),
        "absent group with components": ([N, ["p-", "p+!"], ["a-", "a-", "a+"], N], False),
        "omitted component": ([["p-!", "a+"], N, N], False),
        "absent observation": ([N, ["p-", "a+"], N, ["p-", "p-", "a+"], N], False),
    }
    for name, (spec, shel) in forms.items():
        lines, omits = t.stream_input(s, spec, seed=3)
        cases["stream " + name] = (s, dict(basf=[0.3], extra_lines=omits + (["SHEL 20 1.0"] if shel else [])), lines)
    return cases


LAW4 = (0, 0, -1, 0, 1, 0, 1, 0, 0)


def _other_cases():
    cases = {}
    s = base()
    x = [0.8, 0.7]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in s.indices[:200]]
    cases["negative Fc2"] = (s, dict(basf=[0.8, 0.7]), hs.raw_lines(s, groups, scale_of, noise=1.0))
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(hs.apply_law(LAW2, h), -1), (h, 1)] if i % 3 else [(h, 1)] for i, h in enumerate(s.indices[:150])]
    cases["one domain with components"] = (s, dict(), hs.raw_lines(s, groups, lambda b: 1.0, noise=1.0, seed=4))
    groups = [[(h, -1), (hs.apply_law(LAW2, h), 2)] if i % 2 else [(hs.apply_law(LAW2, h), -2), (h, 1)]
              for i, h in enumerate(s.indices[:150])]
    cases["component -1 observation 2"] = (s, dict(basf=[0.3]), hs.raw_lines(s, groups, scale_of, noise=1.0))
    cases["4 domains"] = (s, dict(basf=[0.3, 0.2, 0.1]), hs.hklf5(s, [LAW2, LAW3, LAW4], [0.3, 0.2, 0.1], noise=1.0, seed=3)[0])
    lines = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=1)[0]
    cases["OMIT -3"] = (s, dict(basf=[0.3], extra_lines=["OMIT -3"]), lines)
    cases["OMIT 0 55"] = (s, dict(basf=[0.3], extra_lines=["OMIT 0 55"]), lines)
    cases["HKLF 5 2"] = (s, dict(basf=[0.3], hklf="HKLF 5 2"), lines)
    cases["HKLF 5 2 sm 3"] = (s, dict(basf=[0.3], hklf="HKLF 5 2 1 0 0 0 1 0 0 0 1 3"), lines)
    for merg in (0, 1, 3, 4):
        cases["MERG %d" % merg] = (s, dict(basf=[0.3], extra_lines=["MERG %d" % merg]), lines)
    sp = base(symbol="P -1", seed=5, d_min=1.0, cell=(7.9, 6.4, 10.8, 88.0, 97.5, 91.0))
    cases["P-1"] = (sp, dict(basf=[0.3]), hs.hklf5(sp, [LAW2], [0.3], noise=1.0, seed=2)[0])
    so = base(symbol="P 21 21 21", seed=6, d_min=1.0, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0))
    cases["P212121"] = (so, dict(basf=[0.3]), hs.hklf5(so, [LAW2], [0.3], noise=1.0, seed=2)[0])
    return cases


def exp_cmp_other(ls=0):
    return exp_cmp_suite(ls, cases=_other_cases())


def exp_cmp_stream(ls=0):
    return exp_cmp_suite(ls, cases=_stream_cases())


def exp_cmp_suite(ls=0, only=None, cases=None):
    out = []
    for name, (s, kw, lines) in (cases or _suite_cases()).items():
        if only and name not in only:
            continue
        for lst in (4, 6):
            ins = hs.ins_for(s, ls=ls, lists=("LIST %d" % lst,), **kw)
            if not ls:
                ins = ins.replace("FVAR 1.0", "FVAR " + _tests().osf_of(ins, lines, t0_run.ROOT / "osf"))
            rep, o = both("suite%d" % ls, "%s_l%d" % (name.replace(" ", "_").replace("'", ""), lst), ins, lines, show=False)
            out.append("%-28s LIST %d: %s" % (name, lst, verdict(rep)))
            print(out[-1])


def diff_rows(group, name, limit=12):
    """The rows of shelxl's .fcf and takanawa's that differ beyond the printed unit (a run of `both` must be there)."""
    from takanawa.dev import fcf_check
    d = t0_run.ROOT / group / name
    a = fcf_check.read((d / "shelxl" / (name + ".fcf")).read_text())
    b = fcf_check.read((d / "takanawa" / (name + ".fcf")).read_text())
    shown = 0
    for r, u in zip(a.rows, b.rows):
        bad = {k: (r.values[k], u.values[k]) for k in r.values if abs(r.values[k] - u.values[k]) > 0.0151 + 0.0 * abs(r.values[k])}
        if bad and shown < limit:
            print(r.hkl, u.hkl, bad)
            shown += 1


def q_compare(group, name, ins, lines, peaks=20, show=True):
    """shelxl and takanawa on the input with FMAP 2 and PLAN `peaks`: the lines Highest peak and Deepest hole
    (fourier_check.run), the map from shelxl's own .fcf against shelxl's lines, the Q peaks of the .res files, the REM line.
    Returns (rows, own rows, list result, rem problems, out)."""
    from takanawa.dev import fourier_check as fc
    d = t0_run.ROOT / group / name
    rows, xs, out = fc.run(ins, "\n".join(lines) + "\n", d, name)
    own, _ = fc.shelxl_own_rows(out)
    res_t = (d / "takanawa" / (name + ".res")).read_text(encoding="latin-1")
    a, b = fc.q_lines(out["shelxl_res"]), fc.q_lines(res_t)
    result = fc.compare_peak_lists(a, b, xs, count=peaks)
    rem = fc.compare_rem(out["shelxl_res"], res_t)
    if show:
        print(fc.format_rows(name, rows))
        if own is not None:
            print(fc.format_rows(name + ", shelxl's own .fcf", own))
        print(fc.format_list(name, result))
        print("REM problems:", rem)
        want = fc.printed_grid(out["shelxl"][1])
        got = fc.printed_grid(out["takanawa"][1])
        print("grid:", "same" if want is not None and got is not None and fc.same_grid(want, got) else (want, got))
    return rows, own, result, rem, out


def exp_q_basic(ls=0, seed=7):
    s = base(d_min=0.9)
    keep = [0, 1, 2, 3, 4, 6]
    lines = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=seed)[0]
    ins = hs.subset_ins(s, keep, ls=ls, hklf="HKLF 5", extra_lines=["BASF 0.3", "FMAP 2", "PLAN 20"], fvar="1.0", lists=("LIST 6",))
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + _tests().osf_of(ins, lines, t0_run.ROOT / "osf"))
    return q_compare("q_basic", "ls%d" % ls, ins, lines)


def _q_cases():
    cases = {}
    s = base(d_min=0.9)
    sa = base(symbol="P 1 21 1", seed=11, d_min=0.9, anomalous=True)
    s3 = base(d_min=0.8, seed=9)
    cases["centro 2 domains"] = (s, dict(basf=[0.3]), hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=2)[0])
    cases["P21 f'' 2 domains"] = (sa, dict(basf=[0.3]), hs.hklf5(sa, [LAW2], [0.3], noise=1.0, seed=3)[0])
    cases["centro 3 domains"] = (s3, dict(basf=[0.3, 0.2]), hs.hklf5(s3, [LAW2, LAW3], [0.3, 0.2], noise=1.0, seed=4)[0])
    cases["P21 f'' 3 domains"] = (sa, dict(basf=[0.3, 0.2]), hs.hklf5(sa, [LAW2, LAW3], [0.3, 0.2], noise=1.0, seed=5)[0])
    cases["centro no basf"] = (s, dict(), hs.hklf5(s, [LAW2], [0.5], noise=1.0, seed=6)[0])
    lines, _ = _classes_input(s, seed=8)
    cases["centro classes of lines"] = (s, dict(), lines)
    # P2(1)2(1)2(1) with f'': no polar axis (the origin along the axis of P2(1) moves, I-9, D-132 (e))
    so = base(symbol="P 21 21 21", seed=6, d_min=0.9, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0), anomalous=True)
    cases["P212121 f'' 2 domains"] = (so, dict(basf=[0.3]), hs.hklf5(so, [LAW2], [0.3], noise=1.0, seed=3)[0])
    cases["P212121 f'' 3 domains"] = (so, dict(basf=[0.3, 0.2]), hs.hklf5(so, [LAW2, LAW3], [0.3, 0.2], noise=1.0, seed=5)[0])
    linesa, _ = _classes_input(so, n_classes=400, seed=9)
    cases["P212121 f'' classes of lines"] = (so, dict(), linesa)
    return cases


def exp_q_suite(ls=0, cases=None, keep=(0, 1, 2, 3, 4, 6)):
    for name, (s, kw, lines) in (cases or _q_cases()).items():
        extra = list(kw.get("extra_lines", [])) + (["BASF " + " ".join("%g" % b for b in kw["basf"])] if kw.get("basf") else []) + ["FMAP 2", "PLAN 20"]
        ins = hs.subset_ins(s, list(keep), ls=ls, hklf="HKLF 5", extra_lines=extra, fvar="1.0", lists=("LIST 6",))
        if not ls:
            ins = ins.replace("FVAR 1.0", "FVAR " + _tests().osf_of(ins, lines, t0_run.ROOT / "osf"))
        rows, own, result, rem, out = q_compare("q%d" % ls, name.replace(" ", "_").replace("'", ""), ins, lines, show=False)
        bad = [r for r in rows if not r.ok]
        print("%-26s lines: %s | own: %s | Q: %d/%d paired, only shelxl %d, only takanawa %d, misordered %d, dh %.3f dpos %.3f | REM %s" % (
            name, "OK" if not bad else [(r.kind, r.note if hasattr(r, "note") else "") for r in bad],
            "-" if own is None else ("OK" if all(r.ok for r in own) else "FAIL"),
            len(result.pairs), result.n_shelxl, len(result.only_shelxl), len(result.only_takanawa), len(result.misordered),
            result.max_d_height, result.max_d_position, rem or "ok"))


COD = Path(__file__).resolve().parents[2] / "tests" / "data" / "cod" / "hklf5"
COD_ADJUSTMENT = ["2023298", "2023216", "2023092", "2023413", "2023253", "2023283"]
COD_CHECK = ["2023215", "2023222", "2022754", "2022786"]
COD_RESTRAINED = ["2023091", "2023094"]


def exp_cod(names=None, ls=0, lists=(4, 6), group=None):
    """.fcf (LIST 4 and 6), the Q peaks, the lines Highest peak and Deepest hole and the REM line of COD structures against shelxl.
    Where takanawa's grid is not shelxl's (the grid rule of grids.py is a fit), takanawa is run again on shelxl's grid."""
    from takanawa.dev import cifref, fcf_check, fourier_check as fc, listing_check, shelxl
    import time
    for name in names or COD_ADJUSTMENT + COD_CHECK + COD_RESTRAINED:
        dep = cifref.read_deposit(COD / (name + ".cif"))
        hkl = dep.hkl_text
        for lst in lists:
            ins = shelxl.edited(dep.res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID"}, ls_cycles=ls,
                                add=["LIST %d" % lst, "FMAP 2", "PLAN 20"])
            started = time.time()
            d = t0_run.ROOT / (group or "cod%d" % ls) / ("%s_l%d" % (name, lst))
            try:
                if lst == 6:
                    rows, xs, out = fc.run(ins, hkl, d, name)
                else:
                    out = listing_check.run_both(ins, hkl, d, name, mem="2g")
                    for program in ("shelxl", "takanawa"):
                        out[program + "_res"] = (d / program / (name + ".res")).read_text(encoding="latin-1")
                    out["shelxl_res"] = out["shelxl_res"]
                    rows, xs = [], None
            except Exception as e:      # noqa: BLE001
                print("%s LIST %d ls %d: %s: %s" % (name, lst, ls, type(e).__name__, str(e)[:300]))
                continue
            res_t = (d / "takanawa" / (name + ".res")).read_text(encoding="latin-1")
            rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
            text = "%s LIST %d ls %d (%.0f s): fcf %s" % (name, lst, ls, time.time() - started, verdict(rep))
            if lst == 6:
                a, b = fc.q_lines(out["shelxl_res"]), fc.q_lines(res_t)
                result = fc.compare_peak_lists(a, b, xs, count=20)
                rem = fc.compare_rem(out["shelxl_res"], res_t)
                bad = [r for r in rows if not r.ok]
                want, got = fc.printed_grid(out["shelxl"][1]), fc.printed_grid(out["takanawa"][1])
                same_grid = want is not None and got is not None and fc.same_grid(want, got)
                text += " | lines %s | Q %d/%d (only s %d, only t %d, misordered %d, dh %.3f, dpos %.3f) | REM %s | grid %s" % (
                    "OK" if not bad else [r.kind for r in bad], len(result.pairs), result.n_shelxl, len(result.only_shelxl),
                    len(result.only_takanawa), len(result.misordered), result.max_d_height, result.max_d_position, rem or "ok",
                    "same" if same_grid else "differs")
                if not same_grid and want is not None:
                    inst = fc.grid_instructions(out["shelxl"][1])
                    # (the .ins that both programs were given: run_both put the DISP lines it learned from shelxl in it)
                    used = (d / "shelxl" / (name + ".ins")).read_text(encoding="latin-1")
                    on = fc.run_takanawa(fc.with_grid(used, inst), hkl, d / "on_grid", name)
                    b2 = fc.q_lines(on["takanawa_res"])
                    r2 = fc.compare_peak_lists(a, b2, xs, count=20)
                    rem2 = fc.compare_rem(out["shelxl_res"], on["takanawa_res"])
                    text += " | ON SHELXL'S GRID: Q %d/%d (only s %d, only t %d, misordered %d, dh %.3f, dpos %.3f) REM %s" % (
                        len(r2.pairs), r2.n_shelxl, len(r2.only_shelxl), len(r2.only_takanawa), len(r2.misordered),
                        r2.max_d_height, r2.max_d_position, rem2 or "ok")
            print(text)
            sys.stdout.flush()


def exp_time_2023253(ls=0):
    """The time of the .fcf, the line of the Fourier merging and the difference map of COD 2023253 (63949 measurements, 234
    parameters) with one thread: refine_files with FMAP 2 and PLAN 20 (its 'Fourier summations' is the map), then the document of
    LIST 4 and of LIST 6, their text, and the merged R1."""
    import time
    from takanawa import fcf, fork_blocks, job
    from takanawa.dev import cifref, shelxl
    fork_blocks.configure(1)
    dep = cifref.read_deposit(COD / "2023253.cif")
    d = t0_run.ROOT / "time2023253"
    d.mkdir(parents=True, exist_ok=True)
    for label, extra in (("without FMAP", ["LIST 6"]), ("with FMAP 2, PLAN 20", ["LIST 6", "FMAP 2", "PLAN 20"])):
        ins = shelxl.edited(dep.res_text, drop={"ACTA", "LIST", "FMAP", "PLAN", "GRID"}, ls_cycles=ls, add=extra)
        (d / "a.ins").write_text(ins)
        (d / "a.hkl").write_text(dep.hkl_text)
        started = time.perf_counter()
        result = job.refine_files(d / "a.ins", d / "a.hkl", d / "a.res", strict=True)
        total = time.perf_counter() - started
        ref = result.refinement
        print("%s: refine_files %.2f s, of which Fourier summations %.2f s" % (label, total, result.timing.get("Fourier summations", 0.0)))
        for code in (4, 6):
            started = time.perf_counter()
            text = fcf.write(fcf.document(ref, ref.model.ins, "a", code))
            print("   .fcf LIST %d: document and text %.2f s (%d bytes)" % (code, time.perf_counter() - started, len(text)))
        started = time.perf_counter()
        ref.r1_after_friedel_merging()
        print("   R1 after merging: %.2f s" % (time.perf_counter() - started))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        print("=====", name)
        globals()[name]()
