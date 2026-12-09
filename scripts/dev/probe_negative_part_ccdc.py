"""Step R-1: CCDC 2333601 (ACTA dropped) and made-up inputs with a fixed occupancy other than 1 and 0.5
on a negative PART atom near a symmetry element, against SHELXL (docs/findings/negative-part.md,
"R-1").

    PYTHONPATH=src env/bin/python scripts/dev/probe_negative_part_ccdc.py diag
    PYTHONPATH=src env/bin/python scripts/dev/probe_negative_part_ccdc.py ccdc [--bypass]
    PYTHONPATH=src env/bin/python scripts/dev/probe_negative_part_ccdc.py case NAME [NAME ...] [--bypass]

diag   builds 2333601 and lists the negative PART atoms near a symmetry element and the checks that stop.
ccdc   one SHELXL run and one takanawa run on 2333601 without ACTA (L.S. 20 as in the deposit), compared
       row by row (parameters, su, R1, wR2, GooF), the listing (listing_check, listing basics), LIST 4
       .fcf and the Q peaks.  --bypass removes the check of the occupancy (a diagnostic; the product
       refuses without it; after R-1 it has no effect, see REFUSED).
       The f' and f'' that SHELXL uses for 2333601 are read from the .ins that an
       earlier comparison left (--disp-from, default: the main checkout's out/compare/ccdc2333601), or
       learned with one more SHELXL run.
case   one of CASES (synthetic: nothing of CCDC's coordinates, cell or reflections is used), the
       comparison as in tests/shelxl/test_negative_part.py's EXTI and SWAT forms: parameters with su,
       the listing, LIST 6 and the Q peaks (probe_swat.run_main).

Every SHELXL run goes through a cache (out/r1/shelxl-cache, keyed by the input and the flags), so that
the same input is not run twice, and is counted in out/r1/shelxl-runs.log.  Nothing here reads
SHELXL's binary; the outputs are not in git.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))

import probe_swat as ps                                          # noqa: E402
from probe_negative_part_occupancy import CASES                 # noqa: E402
from takanawa import job                                         # noqa: E402
from takanawa.dev import (cifref, compare, fcf_check, fourier_check,         # noqa: E402
                          listing_atoms_check as lac, listing_basics_check as lbc, listing_check,
                          listing_diagnostics_check as ldc, listing_format_check as lfc,
                          listing_geometry_check as lgc, listing_reflections_check as lrc, shelxl)
from takanawa.shelx import build, insfile                        # noqa: E402

OUT = ROOT / "out" / "r1"
CACHE = OUT / "shelxl-cache"
RUN_LOG = OUT / "shelxl-runs.log"
DATA = ROOT / "tests" / "data"
MAIN_DISP = Path(str(Path.home()) + "/claude/takanawa/out/compare/ccdc2333601/shelxl/ccdc2333601.ins")
SUFFIXES = (".res", ".lst", ".fcf", ".cif")


# ---------------------------------------------------------------- SHELXL through a cache

_real_run = shelxl.run
_installed = []


def cached_run(directory, name, flags=(), mem=None, timeout=None):
    """shelxl.run, but an input that was run before (same .ins, .hkl and flags) gets its outputs back
    from the cache, and every real run is written to RUN_LOG."""
    d = Path(directory)
    h = hashlib.sha1()
    for suffix in (".ins", ".hkl"):
        h.update((d / (name + suffix)).read_bytes())
    h.update(" ".join(flags).encode())
    key = h.hexdigest()[:16]
    entry = CACHE / key
    if (entry / "stdout.txt").exists():
        for suffix in SUFFIXES:
            (d / (name + suffix)).unlink(missing_ok=True)
            if (entry / ("out" + suffix)).exists():
                shutil.copy(entry / ("out" + suffix), d / (name + suffix))
        return subprocess.CompletedProcess([], 0, (entry / "stdout.txt").read_text(encoding="latin-1"), "")
    started = time.time()
    proc = _real_run(directory, name, flags=flags, mem=mem, timeout=timeout)
    entry.mkdir(parents=True, exist_ok=True)
    for suffix in SUFFIXES:
        if (d / (name + suffix)).exists():
            shutil.copy(d / (name + suffix), entry / ("out" + suffix))
    (entry / "stdout.txt").write_text(proc.stdout, encoding="latin-1")
    OUT.mkdir(parents=True, exist_ok=True)
    with RUN_LOG.open("a") as log:
        log.write("%s key=%s dir=%s name=%s %.0fs\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), key, d, name,
                                                         time.time() - started))
    return proc





# ---------------------------------------------------------------- takanawa with a check left out

# The refusal before R-1 ("non-unit fixed occupancy"). After R-1 the product says "does not support the
# fixed occupancy ... (outside 0 < sof <= 1)", which this does not match, so --bypass does nothing to the
# product any more; it was for the comparison made before R-1.
REFUSED = ("non-unit fixed occupancy",)
_real_build = build.build


def bypass_occupancy():
    """A diagnostic (before R-1 only): build.build without the refusal of a fixed occupancy other than 1
    and 0.5 on a negative PART atom near a symmetry element. After R-1 the product no longer has this
    message (see REFUSED), so this does nothing."""
    def diagnostic(*args, **kwargs):
        model = _real_build(*args, **kwargs)
        model.unsupported = [m for m in model.unsupported if not any(r in m for r in REFUSED)]
        return model
    build.build = diagnostic


_captured = []
_real_refine = job.refine_files


def _capturing(*args, **kwargs):
    result = _real_refine(*args, **kwargs)
    _captured.append(result)
    return result


def install():
    """Run SHELXL through the cache and keep the result of every takanawa refinement (for `full`).
    Only the scripts do this, not the tests that import the cases."""
    if not _installed:
        shelxl.run = cached_run
        job.refine_files = _capturing
        _installed.append(True)


# ---------------------------------------------------------------- 2333601

def ccdc_input(disp_from=MAIN_DISP, drop=("ACTA",), ls=None):
    """(.ins, .hkl) of 2333601 without ACTA and with the f', f'' SHELXL uses for it."""
    d = cifref.read_deposit(DATA / "2333601.cif")
    ins = shelxl.edited(d.res_text, drop=set(drop), ls_cycles=ls)
    if disp_from and Path(disp_from).exists():
        disp = {}
        for line in Path(disp_from).read_text(encoding="latin-1").splitlines():
            words = line.split()
            if words[:1] == ["DISP"]:
                disp[words[1].lstrip("$")] = (float(words[2]), float(words[3]))
        ins = shelxl.with_disp(ins, disp)
    return ins, d.hkl_text


def diag():
    ins, hkl = ccdc_input()
    model = build.build(ins)
    print("unsupported:")
    for message in model.unsupported:
        print("  ", message)
    from cctbx import crystal
    xs = model.xray_structure
    near_settings = crystal.special_position_settings(xs.crystal_symmetry(), min_distance_sym_equiv=0.4)
    uc = xs.unit_cell()
    for atom in model.ins.atoms:
        if atom.part >= 0:
            continue
        sc = xs.scatterers()[atom.index]
        near = near_settings.site_symmetry(site=sc.site)
        if near.is_point_group_1():
            continue
        images = []
        for op in xs.space_group():
            if op.r().is_unit_mx():
                continue
            image = op * sc.site
            images.append(min(uc.distance(sc.site, [image[i] + t[i] for i in range(3)])
                              for t in __import__("itertools").product(range(-2, 3), repeat=3)))
        print("%-6s part %d sof %s %s near %s (%s): nearest own image %.3f A (the axis: %.3f A)"
              % (atom.label, atom.part, atom.sof.written, "iso" if atom.is_isotropic else "aniso",
                 near.point_group_type(), ", ".join(str(m) for m in near.matrices()), min(images),
                 min(images) / 2))


def full(ins, hkl, wd, name="t", list_code=None, q_count=50, strict_done=True):
    """One SHELXL run and one takanawa run on (ins, hkl), compared in every way the tests of step 22b
    use: rows (parameters with su, R1, wR2, GooF), the listing (listing_check and the listing basics),
    the .fcf and the Q peaks.  Returns a dict of counts and the names of what is outside."""
    wd = Path(wd)
    _captured.clear()
    out = listing_check.run_both(ins, hkl, wd, name, mem="2g")
    tk = _captured[-1]
    sdir, tdir = wd / "shelxl", wd / "takanawa"
    lst = shelxl.read_listing((sdir / (name + ".lst")).read_text(encoding="latin-1"))
    res_s = (sdir / (name + ".res")).read_text(encoding="latin-1")
    res_t = (tdir / (name + ".res")).read_text(encoding="latin-1")
    result = compare.Comparison(name)
    result.shelxl_errors = list(lst.errors)
    compare._statistics(result, lst, tk)
    compare._parameters(result, lst, insfile.read(res_s, apply_shared=False),
                        insfile.read(res_t, apply_shared=False), tk)
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    summary = {"rows": ps.summarize(result)}
    rows = {r.item: r for r in result.rows}
    for item in ("parameters", "restraints", "max shift/su, last cycle", "R1(Fo>4sig)", "wR2", "GooF",
                 "Restrained GooF"):
        if item in rows:
            summary[item] = [rows[item].shelxl, rows[item].takanawa]
    summary["undecidable_su"] = sum(r.ok is None for r in result.rows)
    report = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1],
                                 name, symmetry=out["symmetry"], ties=out["ties"])
    (wd / "listing.md").write_text(listing_check.format_report(report))
    summary["listing"] = dict(failures=len(report.failures), kinds=[p.kind for p in report.failures],
                              lines=[[p.kind, p.shelxl, p.takanawa] for p in report.failures],
                              table_rows=len(report.table), table_failures=len(report.table_failures),
                              missing=list(report.missing))
    basics = lbc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], name)
    (wd / "basics.md").write_text(lbc.format_report(basics))
    summary["basics"] = dict(pairs=len(basics.pairs), failures=[
        [p.kind, p.shelxl, p.takanawa] for p in basics.failures])
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name + "-fcf")
    (wd / "fcf.md").write_text(fcf_check.format_report(rep))
    summary["fcf"] = dict(rows=rep.n_rows, same_reflections=rep.same_reflections, header=rep.header,
                          fc2_over=rep.fc2_over, phase_over=rep.phase_over, fo2_over=rep.fo2_over,
                          sigma_over=rep.sigma_over)
    xs = build.build(res_s if res_s.strip() else ins).xray_structure
    q_s, q_t = fourier_check.q_lines(res_s), fourier_check.q_lines(res_t)
    peaks = fourier_check.compare_peak_lists(q_s, q_t, xs, count=q_count)
    (wd / "qpeaks.md").write_text(fourier_check.format_list(name, peaks))
    summary["qpeaks"] = dict(shelxl=peaks.n_shelxl, takanawa=peaks.n_takanawa, paired=len(peaks.pairs),
                             only_shelxl=len(peaks.only_shelxl), only_takanawa=len(peaks.only_takanawa),
                             misordered=len(peaks.misordered), max_d_height=peaks.max_d_height,
                             max_d_position=peaks.max_d_position)
    for program in ("shelxl", "takanawa"):
        (wd / program / "stdout.txt").write_text(out[program][0], encoding="latin-1")
    summary["sections"] = sections(out, name)
    (wd / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    return summary


def sections(out, name):
    """The checks of the other sections of name.lst (steps L-6a to L-6e): the number of differences each
    finds, with the first few."""
    s_out, s_lst = out["shelxl"]
    t_out, t_lst = out["takanawa"]
    found = {}
    report = lfc.check(s_out, s_lst, t_out, t_lst, name)
    found["format"] = [[p.kind, p.shelxl[:80], p.takanawa[:80]] for p in report.failures]
    sa, ta = lac.read_atom_table(s_lst), lac.read_atom_table(t_lst)
    differences, counts = lac.atom_differences(sa, ta)
    found["atoms"] = dict(differences=len(differences), first=[list(map(str, d)) for d in differences[:4]],
                          counts={k: v for k, v in counts.items() if isinstance(v, int)})
    sp, tp = lac.read_parameter_tables(s_lst), lac.read_parameter_tables(t_lst)
    differences, counts = lac.parameter_differences(sp, tp)
    found["parameters"] = dict(tables=[len(sp), len(tp)], differences=len(differences),
                               first=[list(map(str, d)) for d in differences[:4]])
    differences, counts = lac.correlation_differences(lac.read_correlations(s_lst), lac.read_correlations(t_lst))
    found["correlations"] = dict(differences=len(differences), first=[list(map(str, d)) for d in differences[:4]])
    differences, counts = lgc.differences(s_lst, t_lst)
    found["geometry"] = dict(differences=len(differences), first=[list(map(str, d)) for d in differences[:4]],
                             tables=counts.get("tables"))
    differences = lrc.differences(s_lst, t_lst)
    found["reflections"] = dict(differences=len(differences), first=differences[:6])
    differences, counts = ldc.differences(s_lst, t_lst)
    found["diagnostics"] = dict(differences=len(differences), first=[list(map(str, d)) for d in differences[:4]])
    return found


def ccdc(bypass, workdir):
    if bypass:
        bypass_occupancy()
    ins, hkl = ccdc_input()
    summary = full(ins, hkl, workdir)
    print(json.dumps(summary, indent=1, default=str))


# ---------------------------------------------------------------- made-up inputs (CASES)

def run_case(name, bypass=False):
    if bypass:
        bypass_occupancy()
    stage, make = CASES[name]
    ins, hkl = make()
    wd = (OUT / "cases" / name).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    summary = ps.run_main(ins, hkl, wd, None, False)
    print("RESULT", name, stage, json.dumps(summary, default=str), flush=True)
    (wd / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    return summary


def main(argv):
    install()
    flags = {a for a in argv if a.startswith("--")}
    words = [a for a in argv if not a.startswith("--")]
    mode = words[0] if words else "diag"
    bypass = "--bypass" in flags
    if mode == "diag":
        diag()
    elif mode == "ccdc":
        ccdc(bypass, OUT / "s1" / ("bypass" if bypass else "plain"))
    elif mode == "case":
        for name in words[1:]:
            run_case(name, bypass=bypass)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
