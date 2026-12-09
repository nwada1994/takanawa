"""Step R-2: the scans behind the numbers of docs/findings/su-2333601.md sections 3.1, 3.2 and 8: how the su of the
origin-fixing row's strength, its weights and the diagonal row (probe_r2_prototype.py) compare with SHELXL's.  Only numpy
on states dumped earlier (probe_r2_cov.dump); nothing runs, neither takanawa nor SHELXL.

    PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_r2_fit.py lambda|forms|ranges|b1|fp|roles|inputs|all

lambda   3.1: the su of 2333601 with takanawa's row (weights Z^2, as smtbx) times a factor lambda, DAMP 0.7 on the final covariance
forms    3.2 a1: other weights (Z^2, Z^2 occupancy^2, Z, one) with the strength fitted: rms of ln(su / SHELXL's su) of the y su
ranges   3.2 a2 and a4: for each structure with a polar axis, the interval of lambda (smtbx row) and of f (the diagonal row, f r r^T / T)
         in which at most 2 more of the su along the polar axes are outside the criteria than at the best strength, and what they share
b1       3.2 b1: the su of the free variables 2 to 8 of 2333601 (takanawa's row, the diagonal row, SHELXL)
fp       8: the number of su outside the criteria (compare.py; probe_r2_lib.outside) for the diagonal row f r r^T / T, r_k = N_kk^p
roles    the compared families of the survey by the use made of them: the fit of the row (3.2, 8) or none
inputs   the inputs each scan uses, and the inputs it does not use

The inputs are named below; the inputs that were made with a wrong scale of the data (OSF) or with sigma times 10 are not among them
(`assert_usable`).  SHELXL's su are read from the .lst of the run each state was dumped for.  Writes out/r2/fit.json.
"""
from __future__ import annotations

import json
import sys

import numpy as np

import probe_r2_lib as L
import probe_r2_survey as V

OUT = L.OUT
DAMP = 0.7                       # SHELXL's default, always on its final covariance
COUNT_SLACK = 2                  # an interval of strengths: at most this many more su outside than at the best strength

CCDC = ("s1", OUT / "s_t.lst")                                   # 2333601 at SHELXL's converged structure
COD = {c: ("c" + c, OUT / ("in_%s/t.lst" % c)) for c in ("2244034", "2243994", "2022948", "1571068", "2243787")}
# the inputs of which SHELXL's su carry enough digits (heavy atoms su of 1e-4 and more, or many light atoms)
PRECISE = {"2333601 without PART 2 of I": ("reduce_one-iodine-component", OUT / "reduce/one-iodine-component/t.lst"),
           "synthetic C2, I 4": ("synth_c2-i4", OUT / "synth/c2-i4/t.lst"),
           "synthetic C2, I 12, disorder, restraints": ("synth_c2-i12-dr", OUT / "synth/c2-i12-dr/t.lst")}

# states that exist in out/r2 and were not used for any number: the first batch of synthetic inputs (OSF = 1.0 at the start,
# the data made with another scale) and the inputs with sigma times 10 (the su did not grow, see section 8)
UNUSABLE = ({"synth_" + n for n in ("c2-i1", "c2-i12", "c2-i12-d", "c2-i24-dr", "p21-i4", "p21-i12-dr", "c2-i0-dr")}
            | {"scaled_" + n for n in ("fe2022948", "br2243787", "cu2243994", "cl2244034", "ir-cc", "p21-light")})


def assert_usable(state):
    """The state is not one of the unusable ones; a synthetic input carries the corrected scale (its OSF is not the 1.0 the
    first batch started SHELXL with)."""
    assert state not in UNUSABLE, state
    assert not state.startswith("scaled_"), state
    if state.startswith("synth_"):
        assert json.loads((OUT / state / "consts.json").read_text())["osf"] != 1.0, state


def load(spec):
    state, lst = spec
    assert_usable(state)
    return V.recount_state(state, lst)


def polar_su_indices(S, shx):
    axes = sorted({"xyz"[int(np.argmax(np.abs(v)))] for v in S["c"]["directions"]})
    K = L.kinds(S)
    return [i for a in axes for i in K[a] if shx[i] == shx[i] and shx[i] > 0]


def su_with(S, N):
    return L.to_cif_units(S, L.su_of(S, N, damp=DAMP))


def rms_ln(su, shx, idx):
    return float(np.sqrt(np.mean(np.log(su[idx] / shx[idx]) ** 2)))


def smtbx_row_factor(S, lam):
    return lam * (S["rows"].T @ S["rows"])


def diagonal_rows(S, p=1.0):
    """The rows of the prototype (probe_r2_prototype.DiagonalOrigin): r_k = N_kk^p on the coordinates along each polar axis, divided by
    the square root of their sum (so that r r^T is r r^T / T with T = sum r_k, the translation having 1 at every coordinate)."""
    K = L.kinds(S)
    d = np.diag(S["N0"])
    rows = []
    for v in S["c"]["directions"]:
        a = "xyz"[int(np.argmax(np.abs(v)))]
        r = np.zeros(len(d))
        for i in K[a]:
            r[i] = d[i] ** p
        rows.append(r / np.sqrt(r.sum()))
    return np.array(rows)


def count_outside(S, shx, N):
    su = su_with(S, N)
    K = L.kinds(S)
    return sum(L.outside(su, shx, K[k], coordinate=k in "xyz")[0] for k in ("x", "y", "z", "U", "FVAR"))


def lambda_table():
    """3.1"""
    S, shx = load(CCDC)
    names = S["names"]
    sel = ["y C1", "y C35^a", "y I18^b", "y N1", "x C1", "U22 I2^a"] + ["FVAR %d" % k for k in range(2, 9)]
    idx = [names.index(n) for n in sel]
    rows = [("SHELXL", shx[idx])]
    for lam in (1.0, 1e-2, 1e-3, 1e-4, 1e-6, 0.0):
        su = su_with(S, S["N0"] + smtbx_row_factor(S, lam))
        rows.append(("lambda = %g" % lam, su[idx]))
    print("%-14s" % "" + " ".join("%10s" % n for n in sel))
    for label, v in rows:
        print("%-14s" % label + " ".join("%10.5f" % x for x in v))
    return {label: [float(x) for x in v] for label, v in rows}


def forms_table():
    """3.2 a1"""
    S, shx = load(CCDC)
    iy = polar_su_indices(S, shx)
    forms = {"Z^2": S["Z"] ** 2, "Z^2 occupancy^2": S["Z"] ** 2 * S["occ"] ** 2, "Z": S["Z"], "one": np.ones_like(S["Z"])}
    out = {}
    print("y su of 2333601: %d; rms of ln(su / SHELXL's su) at the best strength" % len(iy))
    for name, a in forms.items():
        r = L.rows_for(S, a)
        best = None
        for lg in np.arange(-16, 2.01, 0.5):
            v = rms_ln(su_with(S, S["N0"] + 10.0 ** lg * r.T @ r), shx, iy)
            if best is None or v < best[0]:
                best = (v, lg)
        for lg in np.linspace(best[1] - 0.5, best[1] + 0.5, 21):
            v = rms_ln(su_with(S, S["N0"] + 10.0 ** lg * r.T @ r), shx, iy)
            if v < best[0]:
                best = (v, lg)
        out[name] = dict(rms=best[0], strength=10.0 ** best[1])
        print("  weights %-16s rms %.4f at the strength %.2g (weights as the row's, times this)" % (name, best[0], 10.0 ** best[1]))
    return out


def interval(xs, counts, slack=COUNT_SLACK):
    """The strengths (log10) at which at most `slack` more su are outside than at the best strength of the scan."""
    least = min(counts)
    ok = [x for x, c in zip(xs, counts) if c <= least + slack]
    return (min(ok), max(ok), least) if ok else None


def ranges_table():
    """3.2 a2 and a4: for each structure the su along the polar axes (x, y, z of every atom along the axes of its origin-fixing
    directions) outside the criteria of compare.py, as the strength of the row is varied."""
    out = {}
    lg_lam = np.arange(-10.0, 1.001, 0.25)
    lg_f = np.arange(-1.5, 2.001, 0.1)
    print("%-10s %-14s %7s  %-30s %-30s %s" % ("structure", "group", "polar", "lambda interval (least outside)", "f interval (least outside)", "outside at f = 1 / rms of ln"))
    for name, spec in [("2333601", CCDC)] + list(COD.items()):
        S, shx = load(spec)
        ip = polar_su_indices(S, shx)
        r_old = S["rows"].T @ S["rows"]
        dr = diagonal_rows(S)
        r_new = dr.T @ dr
        c_lam = [L.outside(su_with(S, S["N0"] + 10.0 ** g * r_old), shx, ip, coordinate=True)[0] for g in lg_lam]
        c_f = [L.outside(su_with(S, S["N0"] + 10.0 ** g * r_new), shx, ip, coordinate=True)[0] for g in lg_f]
        i_lam, i_f = interval(lg_lam, c_lam), interval(lg_f, c_f)
        su1 = su_with(S, S["N0"] + r_new)
        out[name] = dict(group=S["c"]["space_group"], n_polar_su=len(ip),
                         lambda_interval=[10.0 ** i_lam[0], 10.0 ** i_lam[1]], lambda_least_outside=i_lam[2],
                         f_interval=[10.0 ** i_f[0], 10.0 ** i_f[1]], f_least_outside=i_f[2],
                         outside_at_f1=L.outside(su1, shx, ip, coordinate=True)[0], rms_ln_at_f1=rms_ln(su1, shx, ip),
                         smtbx_row_outside=L.outside(su_with(S, S["N0"] + r_old), shx, ip, coordinate=True)[0])
        fmt = lambda i: "%.2g - %.2g (%d)" % (10.0 ** i[0], 10.0 ** i[1], i[2])
        print("%-10s %-14s %7d  %-30s %-30s %d / %.4f" % (name, S["c"]["space_group"], len(ip), fmt(i_lam), fmt(i_f),
                                                         out[name]["outside_at_f1"], out[name]["rms_ln_at_f1"]))
    lo_lam = max(v["lambda_interval"][0] for v in out.values())
    hi_lam = min(v["lambda_interval"][1] for v in out.values())
    lo_f = max(v["f_interval"][0] for v in out.values())
    hi_f = min(v["f_interval"][1] for v in out.values())
    cod = {k: v for k, v in out.items() if k != "2333601"}
    lo_c = max(v["lambda_interval"][0] for v in cod.values())
    hi_c = min(v["lambda_interval"][1] for v in cod.values())
    print("interval = strengths with at most %d more su outside than at the best strength of the scan" % COUNT_SLACK)
    print("lambda shared by the five COD structures: %.2g - %.2g; 2333601: %.2g - %.2g; shared by all six: %s" % (
        lo_c, hi_c, out["2333601"]["lambda_interval"][0], out["2333601"]["lambda_interval"][1],
        "none" if lo_lam > hi_lam else "%.2g - %.2g" % (lo_lam, hi_lam)))
    print("f shared by all six: %.2g - %.2g (%s 1)" % (lo_f, hi_f, "contains" if lo_f <= 1 <= hi_f else "does not contain"))
    out["_shared"] = dict(lambda_cod=[lo_c, hi_c], lambda_all=None if lo_lam > hi_lam else [lo_lam, hi_lam], f_all=[lo_f, hi_f])
    return out


def b1_table():
    """3.2 b1"""
    S, shx = load(CCDC)
    K = L.kinds(S)
    names = S["names"]
    idx = [names.index("FVAR %d" % k) for k in range(2, 9)]
    dr = diagonal_rows(S)
    cur = su_with(S, S["N0"] + S["rows"].T @ S["rows"])
    new = su_with(S, S["N0"] + dr.T @ dr)
    print("%-14s" % "" + " ".join("%8s" % names[i].replace("FVAR ", "FVAR") for i in idx))
    for label, v in (("SHELXL", shx), ("takanawa row", cur), ("diagonal row", new)):
        print("%-14s" % label + " ".join("%8.5f" % v[i] for i in idx))
    print("largest relative difference of the diagonal row: %.4f" % max(abs(new[i] / shx[i] - 1) for i in idx))
    return {label: [float(v[i]) for i in idx] for label, v in (("shelxl", shx), ("takanawa", cur), ("diagonal", new))}


def small_light_inputs():
    """The families of probe_r2_survey (survey_recount.json) that can be compared (U su within 1% of SHELXL's), with at most 12
    scatterers and no atom of Z >= 17 (the small inputs of the earlier steps: P1, P2, P2_1, Pm, Pc, Pna2_1, ...)."""
    entries = json.loads((OUT / "survey_recount.json").read_text())
    names = []
    for e in entries:
        u = e["result"]["current"]["u_ratio"]
        if u is None or abs(u - 1) >= 0.01:
            continue
        S = L.load("scan_" + e["tag"])
        if len(S["Z"]) <= 12 and S["Z"].max() < L.HEAVY_Z:
            names.append(e["tag"])
    return {t: ("scan_" + t, OUT / "scan" / t / "t.lst") for t in names}


def fp_table():
    """8"""
    groups = {"precise inputs (3)": PRECISE, "COD structures (5, print of 5 decimals)": {"COD " + k: v for k, v in COD.items()},
              "small light-atom families": small_light_inputs()}
    f_values = (0.7, 1.0, 1.3, 1.7, 2.2)
    p_values = (0.9, 1.0, 1.1, 1.2, 1.3)
    out = {}
    for group, inputs in groups.items():
        data = {n: load(spec) for n, spec in inputs.items()}
        cells = {}
        for p in p_values:
            rows = {n: diagonal_rows(S, p) for n, (S, shx) in data.items()}
            for f in f_values:
                cells[(p, f)] = {n: count_outside(S, shx, S["N0"] + f * rows[n].T @ rows[n]) for n, (S, shx) in data.items()}
        total_judged = sum(sum(L.outside(su_with(S, S["N0"]), shx, L.kinds(S)[k], coordinate=k in "xyz")[1] for k in ("x", "y", "z", "U", "FVAR"))
                           for S, shx in data.values())
        print("\n%s: %d inputs, %d su judged; su outside, summed over the inputs" % (group, len(data), total_judged))
        print("%6s" % "p \\ f" + " ".join("%6g" % f for f in f_values))
        for p in p_values:
            print("%6g" % p + " ".join("%6d" % sum(cells[(p, f)].values()) for f in f_values))
        print("at p = 1: f = 1 per input: " + ", ".join("%s %d" % (n[:28], c) for n, c in cells[(1.0, 1.0)].items()))
        out[group] = dict(inputs=list(data), judged=total_judged,
                          table={"p=%g" % p: {"f=%g" % f: sum(cells[(p, f)].values()) for f in f_values} for p in p_values},
                          at_p1_f1=cells[(1.0, 1.0)])
    return out


COD_FAMILIES = {"p0_shelxl_2244034_t8_shelxl_2244034": "2244034", "qpeaks-2_pt-compare_22439940_shelxl_2243994": "2243994",
                "p0_shelxl_2022948_t1_shelxl_2022948": "2022948", "qpeaks-2_pt-compare_15710680_shelxl_1571068": "1571068"}


def roles_table():
    """Which inputs were looked at to find or to choose the row (the fit), and which were not: the 34 compared families of
    probe_r2_survey (survey_recount.json) with the number of su outside, as in section 6.  The family of CCDC 2506278 was not in
    a scan here, but the first version of the findings listed it among the inputs the form was found from: it is counted apart."""
    entries = json.loads((OUT / "survey_recount.json").read_text())
    small = set(small_light_inputs())
    groups = {"COD structures of the fit (4 of the 5 are also families of the survey)": [], "small light-atom families of the f and p scan": [],
              "CCDC 2506278 (used or not: the records disagree)": [], "no use for the fit": []}
    for e in entries:
        u = e["result"]["current"]["u_ratio"]
        if u is None or abs(u - 1) >= 0.01:
            continue
        if e["tag"] in COD_FAMILIES:
            groups["COD structures of the fit (4 of the 5 are also families of the survey)"].append(e)
        elif e["tag"] in small:
            groups["small light-atom families of the f and p scan"].append(e)
        elif "2506278" in e["tag"]:
            groups["CCDC 2506278 (used or not: the records disagree)"].append(e)
        else:
            groups["no use for the fit"].append(e)
    out = {}
    print("%-72s %8s %6s %6s %7s %6s" % ("", "families", "now", "proto", "judged", "worse"))
    for g, es in groups.items():
        r = dict(families=len(es), now=sum(e["result"]["current"]["all"][0] for e in es), proto=sum(e["result"]["diag+damp"]["all"][0] for e in es),
                 judged=sum(e["result"]["current"]["all"][1] for e in es),
                 worse=[e["tag"] for e in es if e["result"]["diag+damp"]["all"][0] > e["result"]["current"]["all"][0]],
                 tags=[e["tag"] for e in es])
        out[g] = r
        print("%-72s %8d %6d %6d %7d %6d" % (g, r["families"], r["now"], r["proto"], r["judged"], len(r["worse"])))
    print("no use for the fit:", ", ".join(out["no use for the fit"]["tags"]))
    return out


def inputs_list():
    print("2333601 (3.1, 3.2 a1, a2, a4, b1): state s1, SHELXL's .lst of the converged run (out/r2/s_t.lst)")
    print("COD (3.2 a2, a4, 8): " + ", ".join(COD))
    print("precise inputs (8): " + "; ".join(PRECISE))
    print("small light-atom families (8):")
    for t in small_light_inputs():
        print("   " + t)
    print("not used: " + ", ".join(sorted(UNUSABLE)))


def main(what):
    result = {}
    if what in ("lambda", "all"):
        result["lambda"] = lambda_table()
    if what in ("forms", "all"):
        result["forms"] = forms_table()
    if what in ("ranges", "all"):
        result["ranges"] = ranges_table()
    if what in ("b1", "all"):
        result["b1"] = b1_table()
    if what in ("fp", "all"):
        result["fp"] = fp_table()
    if what in ("roles", "all"):
        result["roles"] = roles_table()
    if what in ("inputs", "all"):
        inputs_list()
    if result:
        (OUT / ("fit-%s.json" % what)).write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
