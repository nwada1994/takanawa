"""Step R-4: the su of the product's origin rows against SHELXL's, for the 43 families of SHELXL outputs that step R-2 listed
(out/r2/scan.json, probe_r2_scan.py), and next to the numbers of the prototype of step R-2.  Only takanawa runs; SHELXL's su are
read from its .lst, as in probe_r2_survey.py.

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_survey.py [NAME_FILTER]
    R4_SURVEY=-main PYTHONPATH=/path/of/main/src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_survey.py   # main's product

For each family the normal matrix is made at SHELXL's final .res (probe_r2_cov.dump, in out/r4/survey/): N0 (data and restraints,
no origin row, no damping), and the su that the product itself gives for the structure (`su_takanawa.npy`: the origin rows of
origin.py, the final covariance damped).  The counts of the su outside the criteria of compare.py (no lower limit on SHELXL's su;
probe_r2_lib.outside) are made for four things: the product's own su ("product"), smtbx's row as it was ("smtbx", numpy, DAMP
with restraints only), the prototype row of step R-2 with the damping of every input ("diag+damp", numpy), and the largest
difference between the product's su and the prototype's ("product vs diag+damp").  Writes out/r4/survey.json and prints a table.
"""
import json
import os
import shutil
import sys
import traceback
from pathlib import Path

import numpy as np

import probe_r2_cov as C
import probe_r2_lib as L
import probe_r2_survey as S2

R2 = Path(__file__).resolve().parents[2] / "out" / "r2"
OUT = Path(__file__).resolve().parents[2] / "out" / "r4"
TAG = os.environ.get("R4_SURVEY", "")      # "-main": states and result of a run with the src of main (PYTHONPATH), not of the branch
STATES = OUT / ("survey" + TAG)
C.OUT = L.OUT = S2.OUT = STATES


def counts_of(S, shx, su, floor=None):
    K = L.kinds(S)
    counts, listed = {}, []
    for kind in ("x", "y", "z", "U", "FVAR"):
        n_out, n = L.outside(su, shx, K[kind], coordinate=kind in ("x", "y", "z"), floor=floor, items=listed)
        if n:
            counts[kind] = [n_out, n]
    counts["all"] = [sum(v[0] for v in counts.values()), sum(v[1] for v in counts.values())]
    counts["heavy_polar"] = L.heavy_polar(S, shx, su)
    counts["outside_items"] = [[S["names"][i], s, t] for i, s, t in listed]
    return counts


def evaluate(S, shx):
    """Counts for the product (its own su), and the numpy variants of probe_r2_survey.evaluate."""
    product = L.to_cif_units(S, np.load(STATES / S["state"] / "su_takanawa.npy"))
    numeric = S2.evaluate(S, shx)
    result = {"product": counts_of(S, shx, product), "smtbx": numeric["current"],
              "diag+damp": numeric["diag+damp"]}
    u = [i for i in L.kinds(S)["U"] if shx[i] == shx[i] and shx[i] >= 5e-4]
    result["product"]["u_ratio"] = float(np.median(product[u] / shx[u])) if u else None
    prototype = L.to_cif_units(S, L.su_of(S, S["N0"] + S2.diag_rows(S).T @ S2.diag_rows(S), damp=S["c"]["damping"]))
    good = np.isfinite(product) & (prototype > 0)
    result["product_vs_diag+damp"] = float(np.max(np.abs(product[good] / prototype[good] - 1))) if good.any() else None
    return result


def main(name_filter=""):
    STATES.mkdir(parents=True, exist_ok=True)
    entries = json.loads((R2 / "scan.json").read_text())
    results = []
    for e in entries:
        tag = (e["dir"].replace(str(Path.home()) + "/claude/takanawa/out/", "").replace("/", "_") + "_" + e["name"])
        if name_filter and name_filter not in tag:
            continue
        d = STATES / "scan" / tag
        d.mkdir(parents=True, exist_ok=True)
        src = Path(e["dir"])
        for suffix in (".res", ".hkl", ".lst"):
            if not (d / ("t" + suffix)).exists():
                shutil.copy(src / (e["name"] + suffix), d / ("t" + suffix))
        try:
            state = "scan_" + tag
            if not (STATES / state / "su_takanawa.npy").exists():
                C.dump(state, "scan/%s/t.res" % tag, "scan/%s/t.hkl" % tag)
            S = L.load(state)
            shx = L.shelxl_su(S, (d / "t.lst").read_text(encoding="latin-1"))
            res = evaluate(S, shx)
            results.append(dict(tag=tag, group=e["group"], restraints=e["restraints"], cycles=e["cycles"],
                                n_ind=S["c"]["n_ind"], damp_applied=S["c"]["damp_applied"], result=res))
            print("%-70s %-10s U ratio %s | %s | vs prototype %.1e" % (
                tag[:70], e["group"], res["product"]["u_ratio"],
                " | ".join("%s %d/%d" % (k, res[k]["all"][0], res[k]["all"][1]) for k in ("smtbx", "diag+damp", "product")),
                res["product_vs_diag+damp"] or 0), flush=True)
        except Exception as error:
            print("FAILED", tag, type(error).__name__, str(error)[:100], flush=True)
            traceback.print_exc(limit=2)
        (OUT / ("survey%s%s.json" % (TAG, "-" + name_filter if name_filter else ""))).write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
