"""I-1: the final GooF/wR2 of shelxl against takanawa on the COD structures, in units of the spacing of
single-precision numbers (docs/findings/i1-final-noise.md).

    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_cod.py [stem ...]

For each structure (ACTA out, L.S. 10, as tests/shelxl/test_cod.py): shelxl's header GooF and wR2 of
the final calculation, the GooF its 'Analysis of variance' groups imply, takanawa's.  ss = GooF^2
(n - p) = sum w D^2 and A = ss / wR2^2 = sum w Fo^4 (takanawa's); ulp = 2**(floor(log2 A) - 23).

Rounding.  A printed GooF g stands for any S in [g - d, g + d], d = 0.0005, so ss = S^2 (n - p) lies in
[(g - d)^2, (g + d)^2] (n - p): the half widths are (2 g d -+ d^2)(n - p).  For the printed wR2 w it is
[(w - d)^2, (w + d)^2] A with d = 0.00005.  takanawa's value is 'equal in the printed digit' when its ss is
in that interval; `excess` is the distance of takanawa's ss from the interval (0 inside), signed like
`hdr-tk`, in ulp.

The groups.  The reflection-weighted mean of the squares of the group GooF is the overall GooF^2 (the
groups' counts add up to n), each group GooF being printed to 0.0005.  Taking every group at its lowest
and highest value (no assumption that the roundings are independent) gives a lower and an upper limit of
the overall ss from each of the two tables (Fc/Fc(max), resolution); `in` says whether takanawa's ss lies
in them.  Output goes to stdout and out/i1/cod/<stem>/.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_i1_lib as L  # noqa: E402
from takanawa.dev import shelxl  # noqa: E402

D_GOOF = 0.0005
D_WR2 = 0.00005


def interval_goof(g, n, p, d=D_GOOF):
    """ss interval of a printed GooF g: (centre, lowest, highest)."""
    return g * g * (n - p), max(g - d, 0.0) ** 2 * (n - p), (g + d) ** 2 * (n - p)


def interval_wr2(w, A, d=D_WR2):
    return w * w * A, max(w - d, 0.0) ** 2 * A, (w + d) ** 2 * A


def excess(ss_tk, lo, hi):
    """takanawa's ss against an interval: 0 inside, else the signed distance of the interval from takanawa
    (positive when the interval is above takanawa), the sign of hdr - tk."""
    if ss_tk < lo:
        return lo - ss_tk
    if ss_tk > hi:
        return hi - ss_tk
    return 0.0


def _inputs(stem):
    if stem == "probe":                     # the synthetic structure of tests/shelxl/probe.py
        sys.path.insert(0, str(L.ROOT / "tests" / "shelxl"))
        import probe
        ins = probe.ins_text(ls_cycles=10)
        return ins, probe.hkl_text(ins)
    return L.inputs(stem)


def one(stem):
    ins, hkl = _inputs(stem)
    out = L.OUT / "cod" / stem
    r = L.run_shelxl(out / "shelxl", stem, shelxl.edited(ins, ls_cycles=10), hkl)
    if r is None or r.final_goof is None:
        return None
    tk = L.run_takanawa(out / "takanawa", stem, shelxl.edited(ins, ls_cycles=10), hkl)
    s = tk.final
    n, p = s.n_all, s.n_parameters
    ss_tk = s.goof ** 2 * (n - p)
    A = ss_tk / s.wr2 ** 2
    ulp = 2.0 ** (math.floor(math.log2(A)) - 23)
    d = dict(stem=stem, n=n, p=p, wr2=s.wr2, wr2_sh=r.final_wr2, goof_tk=s.goof, goof_hdr=r.final_goof,
             goof_cycle=r.blocks[-2].goof if len(r.blocks) > 1 else None, ulp=ulp, ss_tk=ss_tk, A=A)
    mid, lo, hi = interval_goof(r.final_goof, n, p)
    d.update(dev_hdr=(mid - ss_tk) / ulp, hw_hdr=(hi - lo) / 2 / ulp, ex_hdr=excess(ss_tk, lo, hi) / ulp)
    mid, lo, hi = interval_wr2(r.final_wr2, A)
    d.update(dev_wr2=(mid - ss_tk) / ulp, hw_wr2=(hi - lo) / 2 / ulp, ex_wr2=excess(ss_tk, lo, hi) / ulp)
    groups = L.read_groups(r.text)
    d["tables"] = sorted(groups)
    d["count_sum"] = {k: sum(v[0]) for k, v in groups.items()}
    lo_all, hi_all = 0.0, float("inf")
    for k, (counts, goofs, _) in groups.items():
        mid, lo, hi = L.groups_ss_interval(counts, goofs, n, p)
        c_, g_ = np.array(counts, float), np.array(goofs, float)
        # if the ten roundings were independent and uniform in +-0.0005: the sd of the overall ss, in ulp
        sd = math.sqrt((((c_ / c_.sum()) * 2 * g_ * D_GOOF * (n - p)) ** 2 / 3).sum()) / ulp
        d[k] = dict(dev=(mid - ss_tk) / ulp, lo=lo, hi=hi, inside=lo <= ss_tk <= hi,
                    ex=excess(ss_tk, lo, hi) / ulp, sd_indep=sd)
        lo_all, hi_all = max(lo_all, lo), min(hi_all, hi)
    d["both"] = None if not groups else dict(lo=lo_all, hi=hi_all, inside=lo_all <= ss_tk <= hi_all,
                                             empty=lo_all > hi_all)
    return d


def main(stems):
    if not stems:
        stems = (sorted(p.stem for p in (L.COD.glob("*.cif"))) + sorted(p.stem for p in (L.COD / "extra").glob("*.cif"))
                 + ["probe"])
    rows = []
    print("A. header against takanawa; ulp = ulp(A); hw = half width of the printed digit (ss); excess = distance of")
    print("   takanawa from the printed digit's interval (0 = equal in the printed digit)")
    print("%-8s %5s %4s %7s | %-6s %-6s %-6s | GooF: %-8s %6s %7s | wR2: %-8s %6s %7s" % (
        "COD", "n", "p", "wR2", "hdr", "cycle", "takan", "hdr-tk", "hw", "excess", "hdr-tk", "hw", "excess"))
    for stem in stems:
        try:
            d = one(stem)
        except Exception as e:      # noqa: BLE001 - a structure takanawa does not take
            print("%-8s skipped: %s: %s" % (stem, type(e).__name__, str(e)[:60]), flush=True)
            continue
        if d is None:
            print("%-8s shelxl did not finish" % stem, flush=True)
            continue
        rows.append(d)
        print("%-8s %5d %4d %7.4f | %-6.3f %-6s %-6.4f |       %+8.1f %6.1f %+7.1f |      %+8.1f %6.1f %+7.1f" % (
            d["stem"], d["n"], d["p"], d["wr2"], d["goof_hdr"], d["goof_cycle"], d["goof_tk"],
            d["dev_hdr"], d["hw_hdr"], d["ex_hdr"], d["dev_wr2"], d["hw_wr2"], d["ex_wr2"]), flush=True)
    if not rows:
        return
    dh = np.array([r["dev_hdr"] for r in rows])
    dw = np.array([r["dev_wr2"] for r in rows])
    exh = np.array([r["ex_hdr"] for r in rows])
    exw = np.array([r["ex_wr2"] for r in rows])
    print("%d structures; rms hdr-tk: GooF %.1f ulp, wR2 %.1f ulp; max |hdr-tk| %.1f / %.1f" % (
        len(rows), np.sqrt((dh ** 2).mean()), np.sqrt((dw ** 2).mean()), np.abs(dh).max(), np.abs(dw).max()))
    print("equal in the printed digit (excess 0): GooF %d, wR2 %d; both %d; max excess GooF %.1f, wR2 %.1f ulp" % (
        (exh == 0).sum(), (exw == 0).sum(), ((exh == 0) & (exw == 0)).sum(), np.abs(exh).max(), np.abs(exw).max()))
    # dev = noise + (rounding of the printed digit, uniform within +-hw).  A noise of rms s0 (the synthetic
    # inputs of probe_i1_noise.py give 18-39 ulp for the final calculation) predicts E dev^2 = s0^2 + hw^2/3 and
    # a number of structures whose printed digit does not hold takanawa's value (P(|noise + u| > hw)).
    rng = np.random.default_rng(1)
    print("noise rms s0 against the %d structures: mean of dev^2/(s0^2 + hw^2/3) (1 if consistent) and the number "
          "outside the printed digit expected / observed" % len(rows))
    for s0 in (0, 15, 20, 30, 40):
        txt = []
        for label, dev, hw, obs in (("GooF", dh, np.array([r["hw_hdr"] for r in rows]), (exh != 0).sum()),
                                    ("wR2", dw, np.array([r["hw_wr2"] for r in rows]), (exw != 0).sum())):
            u = rng.uniform(-1, 1, (4000, len(hw))) * hw
            nz = rng.normal(0, s0, (4000, len(hw))) if s0 else 0.0
            exp = (np.abs(u + nz) > hw).mean(axis=0).sum()
            txt.append("%s %.2f, %.1f / %d" % (label, np.mean(dev ** 2 / (s0 ** 2 + hw ** 2 / 3)), exp, obs))
        print("  s0 = %2d ulp: %s" % (s0, "; ".join(txt)))
    nz = sorted([(abs(r["ex_hdr"]), r["stem"], "GooF", r["ex_hdr"]) for r in rows if r["ex_hdr"] != 0]
                + [(abs(r["ex_wr2"]), r["stem"], "wR2", r["ex_wr2"]) for r in rows if r["ex_wr2"] != 0], reverse=True)
    print("outside the printed digit:", ", ".join("%s %s %+.0f" % (s, w, e) for _, s, w, e in nz))

    print()
    print("B. the groups of the final calculation: sum of the group counts against n; the ss limits (every group GooF at")
    print("   its lowest / highest value) of each table and of both, relative to takanawa (ulp); in = takanawa inside")
    print("%-8s %5s | %-5s %-5s | %-17s %-3s %-6s | %-17s %-3s %-6s | %-9s %-3s | S limits %-13s %-6s" % (
        "COD", "n", "N_fc", "N_res", "Fc/Fc(max) lo..hi", "in", "centre", "resolution lo..hi", "in", "centre", "both width", "in",
        "(both)", "S_tk"))
    for r in rows:
        if not r["tables"]:
            print("%-8s %5d | no table" % (r["stem"], r["n"]))
            continue
        f, g, b = r.get("fc"), r.get("res"), r["both"]
        ulp, ss_tk, n, p = r["ulp"], r["ss_tk"], r["n"], r["p"]

        def rel(t):
            return "%+8.1f..%+8.1f" % ((t["lo"] - ss_tk) / ulp, (t["hi"] - ss_tk) / ulp) if t else "-"
        print("%-8s %5d | %-5s %-5s | %-17s %-3s %+6.1f | %-17s %-3s %+6.1f | %9.1f %-3s | %.4f..%.4f %.4f" % (
            r["stem"], n, r["count_sum"].get("fc"), r["count_sum"].get("res"),
            rel(f), "yes" if f and f["inside"] else "NO", f["dev"], rel(g), "yes" if g and g["inside"] else "NO", g["dev"],
            (b["hi"] - b["lo"]) / ulp, "yes" if b["inside"] else "NO",
            math.sqrt(b["lo"] / (n - p)), math.sqrt(b["hi"] / (n - p)), r["goof_tk"]))
    have = [r for r in rows if r["tables"]]
    for k, name in (("fc", "Fc/Fc(max)"), ("res", "resolution")):
        dev = np.array([r[k]["dev"] for r in have]); sd = np.array([r[k]["sd_indep"] for r in have])
        hwid = np.array([(r[k]["hi"] - r[k]["lo"]) / 2 / r["ulp"] for r in have])
        print("%s table, centre - takanawa: rms %.1f ulp, max %.1f; half width of the worst case median %.0f ulp; if the roundings "
              "were independent the sd would be %.1f ulp (median %.1f) and mean(dev^2/sd^2) = %.2f" % (
                  name, np.sqrt((dev ** 2).mean()), np.abs(dev).max(), np.median(hwid),
                  np.sqrt((sd ** 2).mean()), np.median(sd), np.mean(dev ** 2 / sd ** 2)))
        sel = sd < 15
        print("   the %d structures whose independent-rounding sd is below 15 ulp: rms centre - takanawa %.1f ulp, rms sd %.1f, "
              "max |centre - takanawa| %.1f" % (sel.sum(), np.sqrt((dev[sel] ** 2).mean()), np.sqrt((sd[sel] ** 2).mean()),
                                                  np.abs(dev[sel]).max()))
    print("tables: %d of %d structures; counts add up to n in all tables: %s" % (
        len(have), len(rows), all(v == r["n"] for r in have for v in r["count_sum"].values())))
    print("takanawa inside the limits of: Fc/Fc(max) %d, resolution %d, both %d (of %d); width of the interval of both, "
          "median %.1f ulp, in GooF median %.5f" % (
              sum(1 for r in have if r["fc"]["inside"]), sum(1 for r in have if r["res"]["inside"]),
              sum(1 for r in have if r["both"]["inside"]), len(have),
              np.median([(r["both"]["hi"] - r["both"]["lo"]) / r["ulp"] for r in have]),
              np.median([math.sqrt(r["both"]["hi"] / (r["n"] - r["p"])) - math.sqrt(r["both"]["lo"] / (r["n"] - r["p"]))
                         for r in have])))


if __name__ == "__main__":
    main(sys.argv[1:])
