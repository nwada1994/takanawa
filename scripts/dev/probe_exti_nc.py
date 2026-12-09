"""Non-centrosymmetric EXTI and L.S. 0 with EXTI against SHELXL (step 27a, additions).

One case = one input run through SHELXL and takanawa with LIST 6 + FMAP 2 + PLAN 20 (parameters,
su, R1, wR2, GooF, the .lst lines and the Most Disagreeable table, the LIST 6 .fcf with its Friedel
rows, the Q peaks of the .res), a LIST 4 run for the .fcf, and, with `control`, the same input
without EXTI (compare.compare only).  Everything goes below out/exti/nc/<name>.

    PYTHONPATH=src env/bin/python scripts/dev/probe_exti_nc.py NAME [NAME ...] [--control] [--no-list4]

NAME is a key of CASES (synthetic) or `cod:<number>` / `cod:<number>:ls0` (a deposit of
tests/data/cod/stage4, tests/data/cod or the path in $EXTI_COD_DIR).
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import probe_restraints_survey as survey                     # noqa: E402
from takanawa import job                                      # noqa: E402
from takanawa.dev import cifref, compare, fcf_check, fourier_check, listing_check, shelxl  # noqa: E402
from takanawa.shelx import build, insfile                     # noqa: E402

# the cell of survey.micro() is 14 x 15 x 16 A, orthorhombic; these are its settings
SETTINGS = {
    "p-1": ("1", ""),
    "p2m": ("1", "SYMM -X,Y,-Z"),
    "p1": ("-1", ""),
    "p21": ("-1", "SYMM -X,0.5+Y,-Z"),
    "c2": ("-7", "SYMM -X,Y,-Z"),
    "p212121": ("-1", "SYMM 0.5-X,-Y,0.5+Z\nSYMM -X,0.5+Y,0.5-Z\nSYMM 0.5+X,0.5-Y,-Z"),
    "pna21": ("-1", "SYMM -X,-Y,0.5+Z\nSYMM 0.5+X,0.5-Y,Z\nSYMM 0.5-X,0.5+Y,0.5+Z"),
}
POLAR_AXES = {"p1": "xyz", "p21": "y", "c2": "y", "pna21": "z"}
CELL = {"x": 14.0, "y": 15.0, "z": 16.0}

# stage: tuning (the inputs the implementation was looked at on) or holdout (chosen before looking,
# docs/findings/exti.md "held-out inputs").  kind, seed, c (the extinction put into the data:
# I -> I / sqrt(1 + c I / sin 2theta)), extra instructions, WGHT, EXTI start, L.S., OSF
CASES = {
    # tuning
    "t-p212121-79": dict(kind="p212121", seed=79, c=1e-5),
    "t-p21-73": dict(kind="p21", seed=73, c=1e-5),
    "t-p1-14": dict(kind="p1", seed=14, c=1e-5),
    "t-p212121-79-merg3": dict(kind="p212121", seed=79, c=1e-5, extra="MERG 3\n"),
    # hold-out, EXTI refined
    "h-p212121-83": dict(kind="p212121", seed=83, c=1e-5),
    "h-pna21-89": dict(kind="pna21", seed=89, c=2e-5, extra="DAMP 5 10\n"),
    "h-p21-97": dict(kind="p21", seed=97, c=5e-6, extra="DFIX 1.45 .02 C1 C2\n"),
    "h-c2-101": dict(kind="c2", seed=101, c=1e-5, extra="DAMP 5 10\nDFIX 1.45 .02 C1 C2\n"),
    # hold-out, L.S. 0 with EXTI
    "h-ls0-p-1-109": dict(kind="p-1", seed=109, c=1e-5, ls=0, exti=".03", osf="1.3"),
    "h-ls0-pna21-113": dict(kind="pna21", seed=113, c=1e-5, ls=0, exti=".05", osf=".8"),
    # L.S. 0 tuning
    "t-ls0-p-1-14": dict(kind="p-1", seed=14, c=1e-5, ls=0, exti=".1", osf=".8"),
    "t-ls0-p212121-79": dict(kind="p212121", seed=79, c=1e-5, ls=0, exti=".05", osf=".8"),
    "t-ls0-p-1-14-osf1": dict(kind="p-1", seed=14, c=1e-5, ls=0, exti=".1", osf="1.0"),
}


def synthetic(spec):
    latt, symm = SETTINGS[spec["kind"]]
    base = survey.micro().replace("L.S. 1", "L.S. %d" % spec.get("ls", 80))
    if spec["kind"] != "p-1":
        base = base.replace("LATT 1\n", "LATT %s\n%s\n" % (latt, symm) if symm else "LATT %s\n" % latt)
        base = base.replace("SFAC C\nDISP C 0 0 0\nUNIT 12",
                            "SFAC C S\nDISP C 0 0 0\nDISP S .3 .8 0\nUNIT 5 1").replace("C1 1 ", "C1 2 ")
    else:
        base = base.replace("LATT 1\n", "LATT 1\n%s\n" % symm if symm else "LATT 1\n")
    base = base.replace("WGHT .03 .5", "WGHT " + spec.get("wght", ".03 .5"))
    if "osf" in spec:
        base = base.replace("FVAR .8", "FVAR " + spec["osf"])
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=spec["seed"])
    c = spec["c"]
    rows = []
    for line in hkl.splitlines():
        try:
            h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        s = .71073 * math.sqrt((h / 14) ** 2 + (k / 15) ** 2 + (l / 16) ** 2) / 2
        sin2 = 2 * s * math.sqrt(max(0, 1 - s * s))
        if sin2:
            intensity /= math.sqrt(1 + c * max(intensity, 0) / sin2)
        rows.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, intensity, sigma))
    hkl = "\n".join(rows) + "\n"
    exti = spec.get("exti", ".02")
    ins = base.replace("FVAR", spec.get("extra", "") + "EXTI %s\nFVAR" % exti, 1)
    return ins, hkl, spec["kind"]


def cod(number, ls0):
    for root in (os.environ.get("EXTI_COD_DIR"), "tests/data/cod/stage4", "tests/data/cod"):
        if root and (Path(root) / (number + ".cif")).exists():
            path = Path(root) / (number + ".cif")
            break
    else:
        raise FileNotFoundError(number)
    d = cifref.read_deposit(path)
    ins = shelxl.with_disp(shelxl.edited(d.res_text, drop={"ACTA"}, ls_cycles=0 if ls0 else 100),
                           d.reference.dispersion)
    return ins, d.hkl_text, None


def case(name):
    if name.startswith("cod:"):
        parts = name.split(":")
        return cod(parts[1], len(parts) > 2 and parts[2] == "ls0")
    return synthetic(CASES[name])


def with_outputs(ins, list_code):
    """The input with LIST n, FMAP 2 and PLAN 20 (those the input has dropped)."""
    ins = shelxl.edited(ins, drop={"LIST", "FMAP", "PLAN"})
    add = ["LIST %d" % list_code]
    if list_code == 6:
        add += ["FMAP 2", "PLAN 20"]
    return shelxl.edited(ins, add=add)


def without_exti(ins):
    return shelxl.edited(ins, drop={"EXTI"})


def flack_lines(stdout):
    return [line.strip() for line in stdout.splitlines()
            if "Flack" in line or "from " in line and "selected quotients" in line]


def polar_summary(result, axes):
    """Largest difference (A) and su difference (%) of the coordinates along the polar axes."""
    out = {}
    for axis in axes:
        d_max = su_max = 0.0
        d_su = None
        for row in result.rows:
            m = re.fullmatch(r"(\S+) %s( su)?" % axis, row.item)
            if m is None or row.shelxl is None or row.takanawa is None:
                continue
            if m.group(2):
                if row.shelxl:
                    pct = 100 * (row.takanawa - row.shelxl) / row.shelxl
                    if abs(pct) > abs(su_max):
                        su_max = pct
            else:
                d = abs(row.shelxl - row.takanawa) * CELL[axis]
                if d > d_max:
                    d_max = d
        out[axis] = (d_max, su_max)
    return out


def summarize(result):
    n_rows = sum(r.ok is not None for r in result.rows)
    return dict(compared=n_rows, outside=len(result.failures),
                failures=[r.item for r in result.failures])


def run_main(ins, hkl, wd, kind, control):
    """compare.compare-equivalent on the LIST 6 / FMAP 2 input, plus the listing, .fcf and Q peaks."""
    name = "t"
    summary = {}
    ins6 = with_outputs(ins, 6)
    out = listing_check.run_both(ins6, hkl, wd, name, mem="2g")
    sdir, tdir = wd / "shelxl", wd / "takanawa"
    lst = shelxl.read_listing((sdir / (name + ".lst")).read_text(encoding="latin-1"))
    res_s = (sdir / (name + ".res")).read_text(encoding="latin-1")
    result = compare.Comparison(name)
    result.shelxl_errors = list(lst.errors)
    tk = job.refine_files(tdir / (name + ".ins"), strict=True)
    res_t = (tdir / (name + ".res")).read_text(encoding="latin-1")
    compare._statistics(result, lst, tk)
    compare._parameters(result, lst, insfile.read(res_s, apply_shared=False),
                        insfile.read(res_t, apply_shared=False), tk)
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    summary["parameters"] = summarize(result)
    if kind in POLAR_AXES:
        summary["polar"] = {a: v for a, v in polar_summary(result, POLAR_AXES[kind]).items()}
    summary["flack_shelxl"] = flack_lines(out["shelxl"][0])
    # the listing lines and the Most Disagreeable table
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0],
                                 out["takanawa"][1], name, symmetry=out["symmetry"],
                                 ties=out["ties"])
    (wd / "listing.md").write_text(listing_check.format_report(report))
    summary["listing"] = dict(failures=len(report.failures), kinds=[p.kind for p in report.failures],
                              lines=[[p.kind, p.shelxl, p.takanawa] for p in report.failures],
                              table_rows=len(report.table),
                              table_failures=len(report.table_failures),
                              missing=list(report.missing))
    # .fcf LIST 6
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name + "-list6")
    (wd / "fcf6.md").write_text(fcf_check.format_report(rep))
    summary["fcf6"] = dict(rows=rep.n_rows, same_reflections=rep.same_reflections,
                           header=rep.header, fc2_over=rep.fc2_over, phase_over=rep.phase_over,
                           fo2_over=rep.fo2_over, sigma_over=rep.sigma_over,
                           fc2_beyond_max=rep.fc2_beyond_max, phase_max=rep.phase_max)
    friedel = friedel_pairs(out["shelxl_fcf"])
    summary["fcf6"]["friedel_pairs_in_shelxl_fcf"] = friedel
    # Q peaks
    xs = build.build(res_s if res_s.strip() else ins).xray_structure
    q_s, q_t = fourier_check.q_lines(res_s), fourier_check.q_lines(res_t)
    peaks = fourier_check.compare_peak_lists(q_s, q_t, xs, count=20)
    (wd / "qpeaks.md").write_text(fourier_check.format_list(name, peaks))
    summary["qpeaks"] = dict(shelxl=peaks.n_shelxl, takanawa=peaks.n_takanawa,
                             paired=len(peaks.pairs), only_shelxl=len(peaks.only_shelxl),
                             only_takanawa=len(peaks.only_takanawa),
                             misordered=len(peaks.misordered),
                             max_d_height=peaks.max_d_height, max_d_position=peaks.max_d_position)
    return summary


def friedel_pairs(fcf_text):
    rows = fcf_check.read(fcf_text).rows
    seen = {r.hkl for r in rows}
    return sum(1 for h in seen if (-h[0], -h[1], -h[2]) in seen and h > (-h[0], -h[1], -h[2]))


def run_list4(ins, hkl, wd):
    name = "t"
    ins4 = with_outputs(ins, 4)
    for who in ("shelxl", "takanawa"):
        d = wd / who
        d.mkdir(parents=True, exist_ok=True)
        for suffix in (".res", ".lst", ".fcf"):
            (d / (name + suffix)).unlink(missing_ok=True)
        (d / (name + ".ins")).write_text(ins4, encoding="latin-1")
        (d / (name + ".hkl")).write_text(hkl, encoding="latin-1")
    shelxl.run(wd / "shelxl", name, flags=("-t1",), mem="2g")
    tk = job.refine_files(wd / "takanawa" / (name + ".ins"), strict=True)
    text = job._fcf_text(tk, name)
    rep = fcf_check.compare((wd / "shelxl" / (name + ".fcf")).read_text(encoding="latin-1"), text,
                            name + "-list4")
    (wd / "fcf4.md").write_text(fcf_check.format_report(rep))
    shelxl_fcf = (wd / "shelxl" / (name + ".fcf")).read_text(encoding="latin-1")
    return dict(rows=rep.n_rows, same_reflections=rep.same_reflections, header=rep.header,
                fc2_over=rep.fc2_over, fo2_over=rep.fo2_over, sigma_over=rep.sigma_over,
                fo2_max=rep.fo2_max, fc2_max=rep.fc2_max,
                friedel_pairs_in_shelxl_fcf=friedel_pairs(shelxl_fcf),
                friedel_pairs_in_takanawa_fcf=friedel_pairs(text))


def run_control(ins, hkl, wd):
    result = compare.compare(without_exti(ins), hkl, wd, name="t", mem="2g")
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    return result


def main(argv):
    names = [a for a in argv if not a.startswith("--")]
    control = "--control" in argv
    control_full = "--control-full" in argv     # the control with the listing, .fcf and Q peaks
    list4 = "--no-list4" not in argv
    root = Path("out/exti/nc")
    root.mkdir(parents=True, exist_ok=True)
    for name in names:
        ins, hkl, kind = case(name)
        tag = name.replace(":", "_")
        results = {}
        wd = (root / tag).resolve()
        print("START", name, flush=True)
        if control_full:
            ins = without_exti(ins)
            tag += "-controlfull"
            wd = (root / tag).resolve()
            results["main"] = run_main(ins, hkl, wd / "main", kind, False)
            if list4:
                results["list4"] = run_list4(ins, hkl, wd / "list4")
        elif control:
            cwd = wd.parent / (tag + "-control")
            cres = run_control(ins, hkl, cwd)
            results["control"] = summarize(cres)
            if kind in POLAR_AXES:
                results["control"]["polar"] = polar_summary(cres, POLAR_AXES[kind])
        else:
            results["main"] = run_main(ins, hkl, wd / "main", kind, False)
            if list4:
                results["list4"] = run_list4(ins, hkl, wd / "list4")
        print("RESULT", name, json.dumps(results, default=str), flush=True)
        (root / ("%s%s.json" % (tag, "-control" if control else ""))).write_text(
            json.dumps(results, indent=1, default=str))


if __name__ == "__main__":
    main(sys.argv[1:])
