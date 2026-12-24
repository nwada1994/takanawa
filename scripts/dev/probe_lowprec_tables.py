"""Tables of the FP16 / BF16 study (docs/findings/fp32.md) from the results of probe_fp32.py run (out/fp32/<case>/ls<n>/v_<variant>),
with the same judgement as probe_fp32.py summary: the largest differences from the double run, the new failures against shelxl, the stops.

    python scripts/dev/probe_lowprec_tables.py OUTDIR summary "T1|F16|B16" [0,1,3,10,30]   # by group of inputs
    python scripts/dev/probe_lowprec_tables.py OUTDIR worst   "T1|F16|B16"                 # where the largest differences are
    python scripts/dev/probe_lowprec_tables.py OUTDIR perturb "|T1|B16"                    # cycles to converge, values at the end (L.S. 30)
    python scripts/dev/probe_lowprec_tables.py OUTDIR cond    "P|T1|B16" 0                 # by condition number (su of L.S. 0)
    python scripts/dev/probe_lowprec_tables.py OUTDIR limits  "P|T1|B16" 0                 # the condition number where a variant leaves 1e-3, 1e-2, 0.1 or stops
    python scripts/dev/probe_lowprec_tables.py OUTDIR cases CASE "T1|B16"                  # one input, every L.S.
    python scripts/dev/probe_lowprec_tables.py OUTDIR repro CASES "T1"                     # a rerun against the copy v_<variant>.mac of an older run
    python scripts/dev/probe_lowprec_tables.py OUTDIR counts "F16"                         # the FP16 roundings that gave zero, a subnormal or infinity
"""
import json, re, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_fp32 as pf

OUT = Path(sys.argv[1])
pf.OUT = OUT
cmd = sys.argv[2]

GROUPS = [("CCDC の 2 件", r"^ccdc\d+$"), ("COD の deposit", r"^cod\d+$"),
          ("COD に restraint 等を足した入力", r"_(restr|exti|swat|strong|cgls|twin|free)$"),
          ("SWAT の模型", r"^swat-"), ("動かした出発点（L.S. 30）", r"_perturb$"),
          ("5000 パラメータ（shelxl の極小から）", r"^synth-big555_conv$"),
          ("5000 パラメータ（出発点が遠い）", r"^synth-big555$"),
          ("条件数の列（DAMP は既定）", r"^synth-(?!.*damp0)(?!big).*_raw$"),
          ("条件数の列（DAMP 0）", r"damp0_raw$")]

def vdir(case, n, v):
    return OUT / case / ("ls%d" % n) / ("v_" + (v.replace(",", "-") or "double"))

def load(case, n, v):
    f = vdir(case, n, v) / "result.json"
    return json.loads(f.read_text()) if f.exists() else None

def failed(case, n, v):
    return (vdir(case, n, v) / "failed.txt").exists()

def cases():
    return sorted(p.name for p in OUT.iterdir() if (p / "input.ins").exists())

def runs(case, lss=(0, 1, 3, 10, 30)):
    return [n for n in lss if load(case, n, "") is not None]

def cell(v, members, lss=(0, 1, 3, 10, 30), only=None):
    worst_v, worst_s, new, stops, found = (0.0, ""), (0.0, ""), [], [], 0
    for c in members:
        for n in runs(c, lss):
            if only is not None and n not in only:
                continue
            double = load(c, n, "")
            res = load(c, n, v)
            if res is None:
                if failed(c, n, v):
                    stops.append("%s L.S.%d" % (c, n))
                continue
            found += 1
            d = pf.versus_double(double, res)
            worst_v = max(worst_v, (d["value_su"][0], "%s L.S.%d" % (c, n)))
            worst_s = max(worst_s, (d["su_rel"][0], "%s L.S.%d" % (c, n)))
            if pf.new_failures(double, res):
                new.append("%s L.S.%d" % (c, n))
    return found, worst_v, worst_s, new, stops

def fmt(x):
    found, wv, ws, new, stops = x
    if not found and not stops:
        return "-"
    s = "%.1e/%.1e" % (wv[0], ws[0]) if found else "-"
    if new: s += " 新%d" % len(new)
    if stops: s += " 止%d" % len(stops)
    return s

if cmd == "summary":
    variants = sys.argv[3].split("|")
    lss = tuple(int(x) for x in sys.argv[4].split(",")) if len(sys.argv) > 4 else (0, 1, 3, 10, 30)
    names = cases()
    print("| 入力の組（件数、比べた回数） | " + " | ".join(v or "double" for v in variants) + " |")
    print("|---|" + "---:|" * len(variants))
    for label, pattern in GROUPS:
        members = [c for c in names if re.search(pattern, c)]
        members = [c for c in members if runs(c, lss)]
        if not members:
            continue
        total = sum(len(runs(c, lss)) for c in members)
        print("| %s (%d, %d) | %s |" % (label, len(members), total, " | ".join(fmt(cell(v, members, lss)) for v in variants)))
elif cmd == "worst":
    # where the worst values are: group, variant
    variants = sys.argv[3].split("|")
    names = cases()
    for label, pattern in GROUPS:
        members = [c for c in names if re.search(pattern, c) and runs(c)]
        for v in variants:
            f, wv, ws, new, stops = cell(v, members)
            if f or stops:
                print("%s | %s | value %.2e at %s | su %.2e at %s | new %s | stops %s" % (
                    label, v, wv[0], wv[1], ws[0], ws[1], new[:4], stops[:4]))
elif cmd == "perturb":
    variants = sys.argv[3].split("|")
    print("| 入力 | " + " | ".join(v or "double" for v in variants) + " |")
    print("|---|" + "---:|" * len(variants))
    for c in cases():
        if not re.search(r"_perturb$", c) or load(c, 30, "") is None:
            continue
        d = load(c, 30, "")
        row = ["%s/%.0e" % (pf.cycles_to(d), d["cycles"][-1]["max_shift_over_su"] or 0)]
        for v in variants[1:]:
            r = load(c, 30, v)
            if r is None:
                row.append("止" if failed(c, 30, v) else "-")
                continue
            cmpv = pf.versus_double(d, r)
            row.append("%s/%.0e %.0e/%.0e" % (pf.cycles_to(r), r["cycles"][-1]["max_shift_over_su"] or 0, cmpv["value_su"][0], cmpv["su_rel"][0]))
        print("| %s | %s |" % (c, " | ".join(row)))
elif cmd == "cond":
    variants = sys.argv[3].split("|")
    lsn = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    rows = []
    for c in cases():
        if not (re.search(r"^synth-(pair|pairocc|shell)[0-9.]+(_damp0)?_raw$", c)):
            continue
        d = load(c, lsn, "")
        if d is None:
            continue
        cells = []
        for v in variants:
            r = load(c, lsn, v)
            if r is None:
                cells.append("止" if failed(c, lsn, v) else "-")
                continue
            x = pf.versus_double(d, r)
            cells.append("%.0e/%.0e%s" % (x["su_rel"][0], x["value_su"][0], " 新" if pf.new_failures(d, r) else ""))
        rows.append((d.get("condition") or 0.0, c, d.get("max_correlation"), cells))
    print("| 入力 | 条件数 | " + " | ".join(variants) + " |")
    print("|---|---:|" + "---:|" * len(variants))
    for cond, c, corr, cells in sorted(rows):
        print("| %s | %.2g | %s |" % (c, cond, " | ".join(cells)))
elif cmd == "limits":
    # for each variant the smallest condition number at which the su differs by more than a limit, or stops (L.S. 0)
    variants = sys.argv[3].split("|")
    lsn = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    series = []
    for c in cases():
        if re.search(r"^synth-(pair|shell)[0-9.]+_damp0_raw$", c):
            d = load(c, lsn, "")
            if d is not None and d.get("condition"):
                series.append((d["condition"], c, d))
    series.sort(key=lambda x: x[0])
    print("| 変種 | su 1e-3 を超える最小の条件数 | 1e-2 | 0.1 | 止まる最小の条件数 | 通った最大の条件数（最後まで）|")
    print("|---|---:|---:|---:|---:|---:|")
    for v in variants:
        found = {1e-3: None, 1e-2: None, 1e-1: None}
        stop = None
        passed = None
        for cond, c, d in series:
            r = load(c, lsn, v)
            if r is None:
                if failed(c, lsn, v) and stop is None:
                    stop = (cond, c)
                continue
            x = pf.versus_double(d, r)["su_rel"][0]
            passed = cond if passed is None or cond > passed else passed
            for lim in found:
                if x > lim and found[lim] is None:
                    found[lim] = (cond, c)
        f = lambda t: "%.2g (%s)" % (t[0], t[1].replace("synth-", "").replace("_damp0_raw", "")) if t else "-"
        print("| %s | %s | %s | %s | %s | %s |" % (v, f(found[1e-3]), f(found[1e-2]), f(found[1e-1]), f(stop), "%.2g" % passed if passed else "-"))
elif cmd == "repro":
    # old result (v_<v>.mac) against the new one
    for c in sys.argv[3].split(","):
        for n in (0, 1, 3, 10, 30):
            for v in sys.argv[4].split("|"):
                old = OUT / c / ("ls%d" % n) / ("v_" + v.replace(",", "-") + ".mac") / "result.json"
                new = vdir(c, n, v) / "result.json"
                if old.exists() and new.exists():
                    a, b = json.loads(old.read_text()), json.loads(new.read_text())
                    d = pf.versus_double(a, b)
                    dd = load(c, n, "")
                    ra, rb = pf.versus_double(dd, a), pf.versus_double(dd, b)
                    print("%s L.S.%d %s: new vs old value %.2e su, su %.2e | vs double: old %.2e/%.2e new %.2e/%.2e | new fails old %s new %s" % (
                        c, n, v, d["value_su"][0], d["su_rel"][0], ra["value_su"][0], ra["su_rel"][0], rb["value_su"][0], rb["su_rel"][0],
                        len(pf.new_failures(dd, a)), len(pf.new_failures(dd, b))))
elif cmd == "cases":
    # one case, all variants, all ls
    c = sys.argv[3]
    for n in runs(c):
        d = load(c, n, "")
        print("L.S.", n)
        for v in sys.argv[4].split("|"):
            r = load(c, n, v)
            if r is None:
                print("  %-14s %s" % (v, "STOP: " + (vdir(c, n, v) / "failed.txt").read_text()[-200:].replace("\n", " ") if failed(c, n, v) else "-"))
                continue
            x = pf.versus_double(d, r)
            print("  %-14s value %.2e su  su %.2e  R1 %s wR2 %s GooF %s  new fails %s cycles %s" % (
                v, x["value_su"][0], x["su_rel"][0], x["stats"]["r1_gt"], x["stats"]["wr2"], x["stats"]["goof"], pf.new_failures(d, r)[:3], x["cycles"]))
elif cmd == "counts":
    # the counts of FP16 underflow and overflow in the logs
    variants = sys.argv[3].split("|")
    for c in cases():
        for n in runs(c):
            for v in variants:
                log = vdir(c, n, v) / "log.jsonl"
                if log.exists():
                    for line in log.read_text().splitlines():
                        j = json.loads(line)
                        if j["event"] == "lowprec":
                            for mode, k in j["counts"].items():
                                print(c, n, v, mode, k)
