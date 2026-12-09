"""I-1: how far the 'Analysis of variance' tables of shelxl's final calculation can stand in for the header
statistics (docs/findings/i1-final-noise.md, the choice 3).

    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_groups.py ls0       [stem ...]
    PYTHONPATH=src env/bin/python scripts/dev/probe_i1_groups.py restraint [stem]

ls0: the final calculation alone (L.S. 0) at an osf that is not the least-squares one, which is where
GooF is multiplied by K_res / K (ls0-and-sigma0.md 2.3): does the table exist, do the counts add up to n,
does the overall GooF of the groups need the factor, and is takanawa's (with the factor) inside the limits
of the groups (every group GooF at its lowest / highest printed value).

restraint: a small input with a DFIX (stage 2, not implemented in takanawa): the header's Restrained GooF
against the groups and against the restraint's own contribution worked out from the coordinates.

Outputs under out/i1/groups/ (not in git).
"""

from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_i1_lib as L  # noqa: E402
from takanawa.dev import shelxl  # noqa: E402


def with_osf(ins, factor):
    m = re.search(r"(?m)^FVAR\s+(\S+)", ins)
    osf = float(m.group(1)) * factor
    return re.sub(r"(?m)^(FVAR\s+)\S+", lambda mm: "%s%.5f" % (mm.group(1), osf), ins, count=1), osf


def ls0(stems):
    stems = stems or ["2022811", "2023085", "1569783", "2243923"]
    print("%-8s %6s %8s | %-6s %-6s | %-13s %-13s | tk GooF (x K_res/K) K_res/K  tk without | groups need the factor? "
          "limits (both tables) in | takanawa at osf^2 = K: GooF in the limits" % ("COD", "FVAR x", "osf", "hdr", "wR2", "S fc table", "S res table"))
    for stem in stems:
        ins0, hkl = L.inputs(stem)
        for f in (1.0, 1.03, 0.95):
            ins, osf = with_osf(ins0, f)
            ins = shelxl.edited(ins, ls_cycles=0)
            out = L.OUT / "groups" / stem / ("f%g" % f)
            r = L.run_shelxl(out / "shelxl", stem, ins, hkl)
            tk = L.run_takanawa(out / "takanawa", stem, ins, hkl)
            s = tk.final
            n, p = s.n_all, s.n_parameters
            groups = L.read_groups(r.text)
            if not groups:
                print("%-8s %6g %8.5f | no table (header GooF %s)" % (stem, f, osf, r.final_goof))
                continue
            kratio = osf ** 2 / s.scale
            lo, hi = 0.0, float("inf")
            g = {}
            for k, (counts, goofs, _) in groups.items():
                mid, l, h = L.groups_ss_interval(counts, goofs, n, p)
                g[k] = math.sqrt(mid / (n - p))
                lo, hi = max(lo, l), min(hi, h)
            ss_tk = s.goof ** 2 * (n - p)
            ss_nofac = ss_tk / kratio ** 2
            # the statistics at the scale the least squares finds (weights at K itself): does that follow the groups?
            alt = tk.refinement.statistics_at_osf(s.scale)
            ss_alt = alt.goof ** 2 * (n - p)
            # which one the groups follow: takanawa's with the factor or without
            print("%-8s %6g %8.5f | %-6.3f %-6.4f | %-6.4f (N=%d) %-6.4f (N=%d) | %.4f %8.5f %.4f | %s  [%.4f, %.4f] %s" % (
                stem, f, osf, r.final_goof, r.final_wr2, g["fc"], sum(groups["fc"][0]), g["res"], sum(groups["res"][0]),
                s.goof, kratio, s.goof / kratio,
                "with" if lo <= ss_tk <= hi else ("without" if lo <= ss_nofac <= hi else "neither"),
                math.sqrt(lo / (n - p)), math.sqrt(hi / (n - p)), "yes" if lo <= ss_tk <= hi else "NO"), end="")
            print(" | %.4f %s" % (alt.goof, "yes" if lo <= ss_alt <= hi else "NO"), flush=True)


_SUMMARY = re.compile(r"Number\s+(.*)")


def _restraint_ss(text):
    """The restraint part of the sum of squares, worked out from the summary printed for the final calculation
    (the last 'Summary of restraints'): Number x (rms deviation / rms sigma)^2 per type.  Exact when the sigma is
    the same within a type; the rms deviation is printed to 0.0001."""
    lines = text.splitlines()
    idx = max(i for i, l in enumerate(lines) if "Summary of restraints applied" in l)
    head = lines[idx + 2].split()
    num = rms_s = rms_d = None
    for l in lines[idx + 2: idx + 12]:
        t = l.split()
        if l.strip().startswith("Number"):
            num = [int(x) for x in t[1:]]
        elif l.strip().startswith("rms sigma"):
            rms_s = [float(x) for x in t[2:]]
        elif l.strip().startswith("rms deviation"):
            rms_d = [float(x) for x in t[2:]]
    ss, half = 0.0, 0.0
    for nn, s_, d_ in zip(num, rms_s, rms_d):
        if nn and s_:
            ss += nn * (d_ / s_) ** 2
            half += nn * 2 * (d_ / s_) * (0.00005 / s_)
    return ss, half, sum(num)


def auto_dfix(ins, k=3, offsets=(0.06, -0.05, 0.04), sigma=0.02):
    """k DFIX lines on bonded (1.3-1.7 A, no symmetry) non-H pairs, each target off by an offset."""
    import itertools
    from takanawa.shelx import build
    xs = build.build(ins).xray_structure
    sc = xs.scatterers()
    uc = xs.unit_cell()
    lines = []
    for i, j in itertools.combinations(range(len(sc)), 2):
        if sc[i].scattering_type.startswith("H") or sc[j].scattering_type.startswith("H"):
            continue
        d = uc.distance(sc[i].site, sc[j].site)
        if 1.3 < d < 1.7 and len(lines) < k:
            lines.append("DFIX %.4f %.3f %s %s" % (d + offsets[len(lines)], sigma, sc[i].label, sc[j].label))
    return lines


def restraint(*stems):
    """GooF and Restrained GooF of the header against the groups plus the restraints' own part."""
    stems = stems or ("2022811", "2023085", "2243923", "1573263")
    print("The reflection part of the sums of squares in the header, against the groups' (centre), in ulp(A) with the rounding half "
          "width of the printed digit in brackets; ss_restr from the summary of restraints (rms deviation / rms sigma)")
    print("%-8s %2s | %-6s %-6s | %-9s | %-9s | %-17s %-17s | pred. Rg (groups + ss_restr) | printed Rg" % (
        "COD", "r", "GooF", "Rg", "ss_restr", "groups S", "GooF part - groups", "Rg part - groups"))
    rows = []
    for stem in stems:
        ins0, hkl = L.inputs(stem)
        sets = {"3 DFIX": auto_dfix(ins0)}
        if stem == "2022811":
            sets["1 DFIX"] = ["DFIX 1.55 0.01 C1 C2"]
        for label, lines in sets.items():
            ins = re.sub(r"(?m)^(L\.S\.)", "\n".join(lines) + "\n\\1", ins0, count=1)
            out = L.OUT / "groups" / stem / ("restr%d" % len(lines))
            r = L.run_shelxl(out, stem, shelxl.edited(ins, ls_cycles=10), hkl)
            b = r.blocks[-1]
            n, p, rr = b.n, b.p, b.n_restraints
            ss_r, half_r, _ = _restraint_ss(r.text)
            groups = L.read_groups(r.text)
            lo, hi = 0.0, float("inf")
            for k, (counts, goofs, _) in groups.items():
                mid, l, h = L.groups_ss_interval(counts, goofs, n, p)
                lo, hi = max(lo, l), min(hi, h)
            g_mid = (lo + hi) / 2
            A = g_mid / r.final_wr2 ** 2
            ulp = 2.0 ** (math.floor(math.log2(A)) - 23)
            d = n + rr - p
            goof_part = r.final_goof ** 2 * (n - p)
            goof_half = 2 * r.final_goof * 0.0005 * (n - p)
            rg_part = r.final_restrained ** 2 * d - ss_r
            rg_half = 2 * r.final_restrained * 0.0005 * d + half_r
            pred = (math.sqrt((lo + ss_r - half_r) / d), math.sqrt((hi + ss_r + half_r) / d))
            print("%-8s %2d | %-6.3f %-6.3f | %9.2f | %.4f..%.4f | %+7.1f (+-%5.1f)   %+7.1f (+-%5.1f)  | %.4f..%.4f | %.3f %s" % (
                stem, rr, r.final_goof, r.final_restrained, ss_r, math.sqrt(lo / (n - p)), math.sqrt(hi / (n - p)),
                (goof_part - g_mid) / ulp, goof_half / ulp, (rg_part - g_mid) / ulp, rg_half / ulp, pred[0], pred[1],
                r.final_restrained,
                "in" if pred[0] - 0.0005 <= r.final_restrained <= pred[1] + 0.0005 else "OUT"), flush=True)
            rows.append(((goof_part - g_mid) / ulp, goof_half / ulp, (rg_part - g_mid) / ulp, rg_half / ulp))
    return rows


def tables(*names):
    """Does the final calculation print the tables for the restrained, larger inputs of tests/data (L.S. 0)?
    Restraints (SAME, DFIX, SIMU, RIGU, ISOR), OMIT h k l, free variables; the counts against the header's n."""
    names = names or ("2333601", "2506278")
    for name in names:
        res = (L.ROOT / "tests" / "data" / (name + ".res")).read_text(encoding="latin-1")
        hkl = (L.ROOT / "tests" / "data" / (name + ".hkl")).read_text(encoding="latin-1")
        ins = shelxl.edited(res, drop={"ACTA"}, ls_cycles=0)
        r = L.run_shelxl(L.OUT / "groups" / name, name, ins, hkl, mem="4g")
        if r is None:
            print("%s: shelxl did not finish" % name)
            continue
        b = r.blocks[-1]
        groups = L.read_groups(r.text)
        print("%s: n = %d, p = %d, %d restraints; header GooF %s, Restrained GooF %s; tables %s, counts %s" % (
            name, b.n, b.p, b.n_restraints, r.final_goof, r.final_restrained, sorted(groups),
            {k: sum(v[0]) for k, v in groups.items()}), flush=True)


def few(stem="1569783", sizes=(5, 9, 12, 20)):
    """Does the final calculation print the tables when there are very few reflections (the first `size` of the file)?"""
    ins0, hkl = L.inputs(stem)
    lines = [l for l in hkl.splitlines() if l.strip() and l[:12].split() != ["0", "0", "0"]]
    for size in sizes:
        data = "\n".join(lines[:size]) + "\n   0   0   0    0.00    0.00\n"
        r = L.run_shelxl(L.OUT / "groups" / (stem + "_few"), stem, shelxl.edited(ins0, ls_cycles=0), data)
        if r is None or r.final_goof is None:
            print("%s, %d reflections: shelxl gave no final statistics" % (stem, size))
            continue
        b = r.blocks[-1]
        groups = L.read_groups(r.text)
        print("%s, %d reflections: n = %d, p = %d, GooF %s; tables %s, counts %s" % (
            stem, size, b.n, b.p, r.final_goof, sorted(groups), {k: sum(v[0]) for k, v in groups.items()}), flush=True)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "ls0":
        ls0(sys.argv[2:])
    elif cmd == "few":
        few(*sys.argv[2:3])
    elif cmd == "tables":
        tables(*sys.argv[2:])
    else:
        restraint(*sys.argv[2:])
