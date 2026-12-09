"""Step R-2: the su of takanawa's origin-fixing row and of the diagonal row (probe_r2_prototype.py), against SHELXL's,
for the SHELXL outputs that scan.json (probe_r2_scan.py) lists.  Only takanawa runs; SHELXL's su are read from its .lst.

    PYTHONPATH=src env/bin/python scripts/dev/probe_r2_survey.py [NAME_FILTER]
    PYTHONPATH=src env/bin/python scripts/dev/probe_r2_survey.py recount [NAME_FILTER]

For each family: the state is dumped (probe_r2_cov.dump, at SHELXL's final .res), and the su of the variants
are compared as compare.py does (outside: more than 1% and half a unit of the printed digit; no lower limit on
SHELXL's su; probe_r2_lib.outside).  Writes out/r2/survey.json and prints a table.  The first version of this
script judged only su of 5e-4 or more (and read no su of isotropic U); `recount` counts the dumped states again with
three rules (nothing runs; writes out/r2/survey_recount.json).
"""
import json
import shutil
import sys
import traceback
from pathlib import Path

import numpy as np

import probe_r2_cov as C
import probe_r2_lib as L

OUT = C.OUT


def diag_rows(S):
    K = L.kinds(S)
    d = np.diag(S["N0"])
    axes = ["xyz"[int(np.argmax(np.abs(v)))] for v in S["c"]["directions"]]
    rows = []
    for a in axes:
        r = np.zeros(len(d))
        for i in K[a]:
            r[i] = d[i]
        rows.append(r / np.sqrt(r.sum()))
    return np.array(rows)


def evaluate(S, shx, floor=None):
    """Counts of the su outside the criteria of compare.py (probe_r2_lib.outside) for four ways of making the
    covariance: takanawa's row as it is ("current"), the row made from the diagonal ("diag"), the diagonal row with
    DAMP on the final covariance whatever the restraints ("diag+damp"), and takanawa's row with that DAMP
    ("current+damp").  `floor` is the lower limit on SHELXL's su: None for the criteria of compare.py (no limit);
    5e-4 for the first version of these probes.  Also for each variant: the median of takanawa's U su over SHELXL's
    ("u_ratio", from the U su of 5e-4 or more: it says whether the two matrices are at the same point and the same
    scale) and the polar su of the heavy atoms (probe_r2_lib.heavy_polar), and the su outside (name, SHELXL's, takanawa's)."""
    c = S["c"]
    K = L.kinds(S)
    N0 = S["N0"]
    old = S["rows"].T @ S["rows"]
    dr = diag_rows(S)
    new = dr.T @ dr
    damp_always = c["damping"]
    variants = {
        "current": (N0 + old, None),
        "diag": (N0 + new, None),
        "diag+damp": (N0 + new, damp_always),
        "current+damp": (N0 + old, damp_always),
    }
    result = {}
    for name, (N, damp) in variants.items():
        su = L.to_cif_units(S, L.su_of(S, N, damp=damp))
        counts = {}
        listed = []
        for kind in ("x", "y", "z", "U", "FVAR"):
            n_out, n = L.outside(su, shx, K[kind], coordinate=kind in ("x", "y", "z"), floor=floor, items=listed)
            if n:
                counts[kind] = [n_out, n]
        counts["all"] = [sum(v[0] for v in counts.values()), sum(v[1] for v in counts.values())]
        u = [i for i in K["U"] if shx[i] == shx[i] and shx[i] >= 5e-4]
        counts["u_ratio"] = float(np.median(su[u] / shx[u])) if u else None
        counts["heavy_polar"] = L.heavy_polar(S, shx, su)
        counts["outside_items"] = [[S["names"][i], s, t] for i, s, t in listed]
        result[name] = counts
    return result


def recount_state(state, lst_path, iso=True):
    """evaluate() for a state dumped earlier (out/r2/STATE) against the .lst of the SHELXL run it was dumped for."""
    S = L.load(state)
    shx = L.shelxl_su(S, Path(lst_path).read_text(encoding="latin-1"), iso=iso)
    return S, shx


def recount(name_filter=""):
    """The counts of every family of scan.json again from the states already dumped (nothing runs: no takanawa,
    no SHELXL).  Three counts per family and variant:
      result         the criteria of compare.py (no lower limit on SHELXL's su), su of isotropic U read
      result_floor   the same without the su of isotropic U (only the floor removed from the first version)
      result_first   the first version: only SHELXL's su of 5e-4 or more, no su of isotropic U
    Writes out/r2/survey_recount.json."""
    entries = json.loads((OUT / "scan.json").read_text())
    results = []
    for e in entries:
        tag = (e["dir"].replace(str(Path.home()) + "/claude/takanawa/out/", "").replace("/", "_") + "_" + e["name"])
        if name_filter and name_filter not in tag:
            continue
        lst = OUT / "scan" / tag / "t.lst"
        S, shx = recount_state("scan_" + tag, lst)
        _, shx_no_iso = recount_state("scan_" + tag, lst, iso=False)
        results.append(dict(tag=tag, group=e["group"], restraints=e["restraints"], cycles=e["cycles"],
                            n_ind=S["c"]["n_ind"], damp_applied=S["c"]["damp_applied"],
                            result=evaluate(S, shx), result_floor=evaluate(S, shx_no_iso),
                            result_first=evaluate(S, shx_no_iso, floor=5e-4)))
        print(tag, flush=True)
    (OUT / "survey_recount.json").write_text(json.dumps(results, indent=1))
    return results


def main(name_filter=""):
    entries = json.loads((OUT / "scan.json").read_text())
    results = []
    for e in entries:
        tag = (e["dir"].replace(str(Path.home()) + "/claude/takanawa/out/", "").replace("/", "_") + "_" + e["name"])
        if name_filter and name_filter not in tag:
            continue
        d = OUT / "scan" / tag
        d.mkdir(parents=True, exist_ok=True)
        src = Path(e["dir"])
        for suffix in (".res", ".hkl", ".lst"):
            shutil.copy(src / (e["name"] + suffix), d / ("t" + suffix))
        try:
            C.dump("scan_" + tag, "scan/%s/t.res" % tag, "scan/%s/t.hkl" % tag)
            S = L.load("scan_" + tag)
            shx = L.shelxl_su(S, (d / "t.lst").read_text(encoding="latin-1"))
            res = evaluate(S, shx)
            entry = dict(tag=tag, group=e["group"], restraints=e["restraints"], cycles=e["cycles"],
                         n_ind=S["c"]["n_ind"], damp_applied=S["c"]["damp_applied"], result=res)
            results.append(entry)
            line = "U ratio %s | " % res["current"]["u_ratio"] + " | ".join(
                "%s %d/%d" % (k, v["all"][0], v["all"][1]) for k, v in res.items())
            print("%-70s %-10s %s" % (tag[:70], e["group"], line), flush=True)
        except Exception as error:
            print("FAILED", tag, type(error).__name__, str(error)[:100], flush=True)
            traceback.print_exc(limit=2)
        (OUT / ("survey%s.json" % ("-" + name_filter if name_filter else ""))).write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    if sys.argv[1:2] == ["recount"]:
        recount(sys.argv[2] if len(sys.argv) > 2 else "")
    else:
        main(sys.argv[1] if len(sys.argv) > 1 else "")
