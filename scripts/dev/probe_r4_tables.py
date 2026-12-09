"""Step R-4: the tables of docs/findings/origin-rows.md from out/r4/survey.json (probe_r4_survey.py; nothing runs).

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_r4_tables.py

Families that can be compared are those whose U su, over SHELXL's, has the median within 1% of 1 (the two matrices are at the same
point and the same scale).  The numbers of su outside the criteria of compare.py are those of smtbx's row as it was
("smtbx", numpy), the prototype of step R-2 ("diag+damp", numpy) and the product ("product": its own su).  The 12 families that were not
used to find or to choose the row in step R-2 are those of probe_r2_fit.roles_table ("no use for the fit")."""
import json
from pathlib import Path

import probe_r2_fit as F

OUT = Path(__file__).resolve().parents[2] / "out" / "r4"
VARIANTS = ("main", "smtbx", "diag+damp", "product")


def comparable(e):
    u = e["result"]["product"]["u_ratio"]
    return u is not None and abs(u - 1) < 0.01


def main():
    entries = json.loads((OUT / "survey.json").read_text())
    main_entries = {e["tag"]: e for e in json.loads((OUT / "survey-main.json").read_text())}
    for e in entries:       # main's product (run with main's src), as a fourth variant
        e["result"]["main"] = main_entries[e["tag"]]["result"]["product"]
    small = set(F.small_light_inputs())
    roles = {}
    for e in entries:
        tag = e["tag"]
        if not comparable(e):
            roles[tag] = "not compared"
        elif tag in F.COD_FAMILIES:
            roles[tag] = "COD of the fit"
        elif tag in small:
            roles[tag] = "small light of the fit"
        elif "2506278" in tag:
            roles[tag] = "CCDC 2506278"
        else:
            roles[tag] = "no use for the fit"
    print("%-26s %5s %7s %7s %7s %7s %7s %s" % ("", "n", "judged", *VARIANTS, "product vs main"))
    summary = {}
    for label, pick in (("all compared", lambda r: r != "not compared"),
                        ("no use for the fit", lambda r: r == "no use for the fit"),
                        ("COD of the fit", lambda r: r == "COD of the fit"),
                        ("small light of the fit", lambda r: r == "small light of the fit"),
                        ("CCDC 2506278", lambda r: r == "CCDC 2506278")):
        es = [e for e in entries if pick(roles[e["tag"]])]
        counts = {v: sum(e["result"][v]["all"][0] for e in es) for v in VARIANTS}
        judged = sum(e["result"]["product"]["all"][1] for e in es)
        worse = [e["tag"] for e in es if e["result"]["product"]["all"][0] > e["result"]["main"]["all"][0]]
        better = sum(e["result"]["product"]["all"][0] < e["result"]["main"]["all"][0] for e in es)
        same = sum(e["result"]["product"]["all"][0] == e["result"]["main"]["all"][0] for e in es)
        print("%-26s %5d %7d %7d %7d %7d %7d %s" % (label, len(es), judged, *(counts[v] for v in VARIANTS),
                                                   "better %d same %d worse %d %s" % (better, same, len(worse), worse)))
        summary[label] = dict(families=len(es), judged=judged, **counts, better=better, same=same, worse=worse)
    print("\nlargest difference of the product's su from the prototype's (numpy):",
          max((e["result"]["product_vs_diag+damp"] or 0) for e in entries if roles[e["tag"]] != "not compared"))
    print("\nby group (compared families):")
    groups = {}
    for e in entries:
        if roles[e["tag"]] == "not compared":
            continue
        g = e["group"]
        r = groups.setdefault(g, dict(n=0, judged=0, **{v: 0 for v in VARIANTS}))
        r["n"] += 1
        r["judged"] += e["result"]["product"]["all"][1]
        for v in VARIANTS:
            r[v] += e["result"][v]["all"][0]
    for g, r in sorted(groups.items()):
        print("%-12s n %2d judged %5d  main %4d  smtbx(numpy) %4d  diag+damp(numpy) %4d  product %4d" % (g, r["n"], r["judged"], r["main"], r["smtbx"], r["diag+damp"], r["product"]))
    print("\nnot compared:", ", ".join(t for t, r in roles.items() if r == "not compared"))
    print("\nfamilies where the product is outside:")
    for e in entries:
        if roles[e["tag"]] != "not compared" and e["result"]["product"]["all"][0]:
            items = e["result"]["product"]["outside_items"]
            print("  %-60s %2d  %s" % (e["tag"][:60], e["result"]["product"]["all"][0],
                                      "; ".join("%s %.2g/%.2g" % (n, s, t) for n, s, t in items[:6])))
    print("\nheavy polar su (product / SHELXL), families with Z >= 17:")
    for e in entries:
        hv = e["result"]["product"]["heavy_polar"]
        if roles[e["tag"]] != "not compared" and hv:
            ratios = [h["su"] / h["shelxl"] for h in hv]
            print("  %-56s n %2d ratio %.2f-%.2f  su(A) shelxl %.5f-%.5f" % (e["tag"][:56], len(hv), min(ratios), max(ratios),
                  min(h["shelxl_A"] for h in hv), max(h["shelxl_A"] for h in hv)))
    (OUT / "tables.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
