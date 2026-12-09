"""Step R-2: the tables of docs/findings/su-2333601.md sections 4, 5 and 6 from the recounts (nothing runs).

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_r2_tables.py groups|families|skipped|heavy|reduce|synth|all

The recounts are made by `probe_r2_survey.py recount`, `probe_r2_reduce.py recount` and `probe_r2_synth.py recount CASE ...`.  The counts
are of the su outside the criteria of compare.py (1% of SHELXL's su and half a unit of the 5th decimal), with no lower limit on
SHELXL's su (probe_r2_lib.outside); "first" is the first version of these probes (SHELXL's su of 5e-4 or more, no su of isotropic U).
A family is compared when takanawa's U su over SHELXL's, in the median, is within 1% of 1 (the two matrices are at the same point and scale).
"""
from __future__ import annotations

import json
import re
import sys

import numpy as np

import probe_r2_lib as L

OUT = L.OUT
VARIANTS = ("current", "diag+damp")


def pretty_group(g):
    return {"P 1": "P1", "P 1 2 1": "P2", "P 1 21 1": "P2₁", "P 1 c 1": "Pc", "P 1 m 1": "Pm", "P 1 n 1": "Pn", "P 3": "P3",
            "P 4 b m": "P4bm", "P 4 n c": "P4nc", "P c a 21": "Pca2₁", "P n a 21": "Pna2₁"}.get(g, g)


def comparable(e):
    u = e["result"]["current"]["u_ratio"]
    return u is not None and abs(u - 1) < 0.01


def load_survey():
    return json.loads((OUT / "survey_recount.json").read_text())


def short(tag):
    return tag.replace("_shelxl", "").replace("-100_t", "").replace("_t", "")[:46]


def groups():
    entries = load_survey()
    rows = {}
    for e in entries:
        if not comparable(e):
            continue
        g = pretty_group(e["group"])
        key = g if g in ("P2₁", "P1", "Pna2₁", "Pca2₁") else "other"
        r = rows.setdefault(key, dict(n=0, cur=0, new=0, judged=0, first_cur=0, first_new=0, first_judged=0, first_n=0, names=[]))
        r["n"] += 1
        r["names"].append(g)
        for k, res in (("", "result"), ("first_", "result_first")):
            if k == "first_" and e["result_first"]["current"]["u_ratio"] is None:
                continue
            if k == "first_" and abs(e["result_first"]["current"]["u_ratio"] - 1) >= 0.01:
                continue
            r[k + "cur"] += e[res]["current"]["all"][0]
            r[k + "new"] += e[res]["diag+damp"]["all"][0]
            r[k + "judged"] += e[res]["current"]["all"][1]
            if k == "first_":
                r["first_n"] += 1
    print("| group | families | outside, now (row) | outside, prototype (row + DAMP) | judged | first version: families, outside now / prototype, judged |")
    print("|---|---|---|---|---|---|")
    tot = dict(n=0, cur=0, new=0, judged=0, first_cur=0, first_new=0, first_judged=0, first_n=0)
    for key in ("P2₁", "P1", "Pna2₁", "Pca2₁", "other"):
        r = rows[key]
        label = key if key != "other" else ", ".join("%s (%d)" % (g, r["names"].count(g)) for g in sorted(set(r["names"])))
        print("| %s | %d | %d | %d | %d | %d, %d / %d, %d |" % (label, r["n"], r["cur"], r["new"], r["judged"], r["first_n"], r["first_cur"], r["first_new"], r["first_judged"]))
        for k in tot:
            tot[k] += r[k]
    print("| total | %d | %d | %d | %d | %d, %d / %d, %d |" % (tot["n"], tot["cur"], tot["new"], tot["judged"], tot["first_n"], tot["first_cur"], tot["first_new"], tot["first_judged"]))
    better = sum(e["result"]["diag+damp"]["all"][0] < e["result"]["current"]["all"][0] for e in entries if comparable(e))
    same = sum(e["result"]["diag+damp"]["all"][0] == e["result"]["current"]["all"][0] for e in entries if comparable(e))
    worse = [short(e["tag"]) + " %d -> %d" % (e["result"]["current"]["all"][0], e["result"]["diag+damp"]["all"][0])
             for e in entries if comparable(e) and e["result"]["diag+damp"]["all"][0] > e["result"]["current"]["all"][0]]
    print("\nfamilies: better %d, the same %d, worse %d %s" % (better, same, len(worse), worse))
    first = [e for e in entries if e["result_first"]["current"]["u_ratio"] is not None and abs(e["result_first"]["current"]["u_ratio"] - 1) < 0.01]
    fb = sum(e["result_first"]["diag+damp"]["all"][0] < e["result_first"]["current"]["all"][0] for e in first)
    fs = sum(e["result_first"]["diag+damp"]["all"][0] == e["result_first"]["current"]["all"][0] for e in first)
    fw = sum(e["result_first"]["diag+damp"]["all"][0] > e["result_first"]["current"]["all"][0] for e in first)
    print("first version (%d families): better %d, the same %d, worse %d" % (len(first), fb, fs, fw))
    cd = sum(e["result"]["current+damp"]["all"][0] for e in entries if comparable(e))
    print("DAMP alone (the current row with DAMP on every final covariance): %d outside of %d" % (cd, tot["judged"]))


ELEMENT = {17: "Cl", 26: "Fe", 27: "Co", 29: "Cu", 30: "Zn", 35: "Br", 53: "I", 77: "Ir"}


def ratio_text(heavy, key="su"):
    """The ratio of takanawa's su to SHELXL's; a dagger when SHELXL printed 0.00002 (at most: the printed floor)."""
    r = [h[key] / h["shelxl"] for h in heavy]
    mark = "†" if any(abs(h["shelxl"] - L.SU_FLOOR) < 1e-12 for h in heavy) else ""
    return ("%.2f" % r[0] if len(r) == 1 else "%.2f–%.2f" % (min(r), max(r))) + mark


def twin_note(tag):
    text = (OUT / "scan" / tag / "t.res").read_text(encoding="latin-1")
    basf = [l.split()[1] for l in text.splitlines() if l.upper().startswith("BASF")]
    return "TWIN, BASF %s" % basf[0] if any(l.upper().startswith("TWIN") for l in text.splitlines()) and basf else ""


def families():
    print("| family (the output of a former step) | group | restraints | outside: now / prototype | judged | heavy atoms: shelxl su (Å) | now / shelxl | prototype / shelxl | note |")
    print("|---|---|---|---|---|---|---|---|---|")
    for e in load_survey():
        if not comparable(e):
            continue
        r = e["result"]
        hv = r["current"]["heavy_polar"]
        hd = r["diag+damp"]["heavy_polar"]
        if hv:
            a = [h["shelxl_A"] for h in hv]
            span = "%.4f" % a[0] if len(a) == 1 else "%.4f–%.4f" % (min(a), max(a))
            els = ",".join(sorted({ELEMENT.get(h["Z"], str(h["Z"])) for h in hv}))
            cols = "%s (%s, %d) | %s | %s" % (span, els, len(hv), ratio_text(hv), ratio_text(hd))
        else:
            cols = "— | — | —"
        print("| %s | %s | %d | %d / %d | %d | %s | %s |" % (short(e["tag"]), pretty_group(e["group"]), e["restraints"], r["current"]["all"][0],
                                                       r["diag+damp"]["all"][0], r["current"]["all"][1], cols, twin_note(e["tag"])))


def skipped():
    for e in load_survey():
        if comparable(e):
            continue
        r = e["result"]
        u = r["current"]["u_ratio"]
        text = (OUT / "scan" / e["tag"] / "t.res").read_text(encoding="latin-1")
        lines = [l.split()[0].upper() for l in text.splitlines() if l.strip()]
        flags = ",".join(k for k in ("EXTI", "SWAT", "TWIN", "BASF") if k in lines)
        print("%-52s %-9s u_ratio %s | outside now %d / prototype %d / %d | lines: %s | parameters: dump %d, SHELXL %s" % (
            short(e["tag"]), pretty_group(e["group"]), "—" if u is None else "%.3f" % u, r["current"]["all"][0], r["diag+damp"]["all"][0],
            r["current"]["all"][1], flags or "-", e["n_ind"], re.findall(r"Total number of l\.s\. parameters =\s*(\d+)",
            (OUT / "scan" / e["tag"] / "t.lst").read_text(encoding="latin-1"))[0]))


def heavy():
    print("| family | atom | polar su shelxl | now | prototype | in Å: shelxl | now | prototype |")
    print("|---|---|---|---|---|---|---|---|")
    extra = [("Cc + Ir (inv_cc-seed21-untwinned)", "inv_cc-seed21-untwinned")]
    import probe_r2_survey as V
    rows = []
    for e in load_survey():
        if comparable(e) and e["result"]["current"]["heavy_polar"]:
            rows.append((short(e["tag"]), e["result"]["current"]["heavy_polar"], e["result"]["diag+damp"]["heavy_polar"]))
    for label, tag in extra:
        S, shx = V.recount_state("scan_" + tag, OUT / "scan" / tag / "t.lst")
        res = V.evaluate(S, shx)
        rows.append((label, res["current"]["heavy_polar"], res["diag+damp"]["heavy_polar"]))
    for label, hv, hd in rows:
        for h, d in zip(hv, hd):
            print("| %s | %s %s | %s%.5f | %.5f | %.5f | %.5f | %.5f | %.5f |" % (label, h["atom"], h["axis"], "≤" if abs(h["shelxl"] - L.SU_FLOOR) < 1e-12 else "",
                                                                          h["shelxl"], h["su"], d["su"], h["shelxl_A"], h["su_A"], d["su_A"]))


def reduce():
    names = ["full", "no-restraints", "no-geometry-restraints", "no-adp-restraints", "fixed-occupancies", "no-hydrogens", "one-iodine-component"]
    print("| input | now: x / y / z / U / FVAR, total | prototype (row only) | prototype (row + DAMP) | now + DAMP | U su over shelxl: now / prototype | first version: now / row only / row + DAMP / now + DAMP |")
    print("|---|---|---|---|---|---|---|")
    for n in names:
        r = json.loads((OUT / "reduce" / n / "summary_recount.json").read_text())
        now, first = r["now"], r["first"]
        parts = ", ".join("%d/%d" % tuple(now["current"][k]) for k in ("x", "y", "z", "U", "FVAR") if k in now["current"])
        tot = lambda d, v: "%d/%d" % tuple(d[v]["all"])
        print("| %s | %s, **%s** | %s | %s | %s | %.4f / %.4f | %s / %s / %s / %s |" % (
            n, parts, tot(now, "current"), tot(now, "diag"), tot(now, "diag+damp"), tot(now, "current+damp"),
            now["current"]["u_ratio"], now["diag+damp"]["u_ratio"], tot(first, "current"), tot(first, "diag"), tot(first, "diag+damp"), tot(first, "current+damp")))
    print("\nheavy atoms (Zn, I), polar su in Å: shelxl range, ratio to shelxl (now, prototype with DAMP)")
    for n in ("full", "one-iodine-component", "no-restraints"):
        r = json.loads((OUT / "reduce" / n / "summary_recount.json").read_text())["now"]
        els = {}
        for h, d in zip(r["current"]["heavy_polar"], r["diag+damp"]["heavy_polar"]):
            els.setdefault(h["atom"][:2].rstrip("0123456789"), []).append((h["shelxl_A"], h["su_A"], d["su_A"]))
        for el, v in els.items():
            a = np.array(v)
            print("  %-22s %-2s %2d  shelxl %.4f–%.4f Å; now %.3f–%.3f; prototype %.3f–%.3f" % (
                n, el, len(v), a[:, 0].min(), a[:, 0].max(), (a[:, 1] / a[:, 0]).min(), (a[:, 1] / a[:, 0]).max(), (a[:, 2] / a[:, 0]).min(), (a[:, 2] / a[:, 0]).max()))


def synth():
    print("| input | group | outside: now / prototype (row) / prototype (row + DAMP) / now + DAMP / judged | first version | I polar su, shelxl (Å) | now / shelxl | prototype / shelxl |")
    print("|---|---|---|---|---|---|---|")
    for case in ("c2-i12-dr", "c2-i4", "p21c-i12-dr"):
        r = json.loads((OUT / "synth" / case / "summary_recount.json").read_text())
        now, first = r["now"], r["first"]
        det = r["iodine_polar_su_A"]
        a = lambda key: np.array([d[key] for d in det.values()])
        if det:
            cur_h = [h["su"] / h["shelxl"] for h in now["current"]["heavy_polar"]]
            new_h = [h["su"] / h["shelxl"] for h in now["diag+damp"]["heavy_polar"]]
            iod = "%.4f–%.4f | %.3f–%.3f | %.3f–%.3f" % (a("shelxl").min(), a("shelxl").max(), min(cur_h), max(cur_h), min(new_h), max(new_h))
        else:
            iod = "— | — | —"
        tot = lambda d: " / ".join("%d" % d[v]["all"][0] for v in ("current", "diag", "diag+damp", "current+damp")) + " / %d" % now["current"]["all"][1]
        print("| %s | %s | %s | %s | %s |" % (case, r["group"], tot(now), " / ".join("%d" % first[v]["all"][0] for v in ("current", "diag", "diag+damp", "current+damp")) + " / %d" % first["current"]["all"][1], iod))


if __name__ == "__main__":
    for what in (sys.argv[1:] or ["all"]):
        for name in (["groups", "families", "skipped", "heavy", "reduce", "synth"] if what == "all" else [what]):
            print("\n## %s\n" % name)
            globals()[name]()
