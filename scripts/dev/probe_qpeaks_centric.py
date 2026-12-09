"""Q peak lists of centrosymmetric inputs against shelxl (step 29, docs/findings/qpeaks-centric.md).

For a run directory that holds `shelxl/t.ins`, `t.hkl`, `t.res`, `t.lst`, `t.fcf` (a shelxl run
of an input with FMAP 2, PLAN 20 and LIST 6; the control runs of out/swat/cmp are such), this
copies the shelxl side to out/qpeaks-centric/<name>/shelxl, runs takanawa on the same input
(out/qpeaks-centric/<name>/takanawa) and reports

- the Q lists of shelxl and takanawa (paired at the 0.02 A of spec §2 and at a coarser 0.2 A),
- the map made here from shelxl's own .fcf on the grid shelxl printed, against shelxl's list
  (no refinement of takanawa enters: it separates the map and the search for peaks from the
  refinement),
- the map made from takanawa's .fcf on the same grid, against takanawa's list and shelxl's,
- the size of the map (its standard deviation over the interior nodes) against the difference
  of the two maps.

    PYTHONPATH=src env/bin/python scripts/dev/probe_qpeaks_centric.py NAME=DIR [NAME=DIR ...]

`DIR` is the run directory (the one that holds `shelxl/`); with a bare path the name is the
directory's name.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path("out/qpeaks-centric")


def _read(path):
    return Path(path).read_text(encoding="latin-1")


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))


def generate(name, spec):
    """Run shelxl and takanawa on a made input (the control of an earlier probe: the same
    intensities, the correction left out) below ROOT/name.  `spec` is
    `neg:<exti|swat>:<case>` (probe_correction_negative_part) or `exti13:<number>`
    (probe_exti_hfix13, the HFIX 13 form of a deposit, its extinction put into the data)."""
    import probe_swat as ps
    wd = (ROOT / name).resolve()
    kind, _, rest = spec.partition(":")
    if kind == "neg":
        import probe_correction_negative_part as pc
        correction, case = rest.split(":")
        _, hkl, without = pc.corrected(correction, pc.CASES[case])
    elif kind == "exti13":
        import probe_exti_hfix13 as pe
        from probe_exti_afix83 import with_extinction
        from takanawa.dev import shelxl
        from takanawa.shelx import insfile
        number, variant, x = pe.CASES["x13-%s-hfix13" % rest]
        ins, hkl, _ = ps.cod_input(number, variant)
        without = shelxl.edited(ins, drop={"FMAP", "PLAN", "LIST"})
        parsed = insfile.read(without)
        osf = parsed.fvar[0] if parsed.fvar else 1.0
        hkl = with_extinction(hkl, parsed.cell, parsed.wavelength, osf ** 2, x)
    else:
        raise ValueError(spec)
    ps.run_main(without, hkl, wd, None, False)
    return wd


def tie_input(kind, cell, d_min, seed=1):
    """A synthetic `probe_swat` input of the space group `kind` in the orthogonal cell `cell` (A) with
    data to `d_min`: the .ins (L.S. 0, LIST 6, FMAP 2, PLAN 20) and the .hkl text.  Used for two layer
    axes that have the same number of layers (docs/findings/qpeaks-centric.md)."""
    import probe_swat as ps
    import probe_restraints_survey as survey
    latt, symm = ps.SETTINGS[kind]
    base = survey.micro().replace("L.S. 1", "L.S. 0").replace(
        "CELL .71073 14 15 16 90 90 90", "CELL .71073 %g %g %g 90 90 90" % tuple(cell))
    if kind != "p-1":
        base = base.replace("LATT 1\n", "LATT %s\n%s\n" % (latt, symm) if symm else "LATT %s\n" % latt)
        base = base.replace("SFAC C\nDISP C 0 0 0\nUNIT 12",
                            "SFAC C S\nDISP C 0 0 0\nDISP S .3 .8 0\nUNIT 5 1").replace("C1 1 ", "C1 2 ")
    hkl = survey.probe.hkl_text(base, d_min=d_min, seed=seed)
    return ps.with_outputs(base, 6), hkl


def hold_out_inputs(spec):
    """(the .ins, the .hkl text) of a hold-out input: `cod:<path to the CIF>` (the deposit as
    fourier_check.prepared makes it: FMAP 2, PLAN 20, L.S. 10) or `syn:<kind>:<seed>` (a synthetic
    input of probe_swat.synthetic without SWAT, LIST 6, FMAP 2, PLAN 20)."""
    import probe_swat as ps
    from takanawa.dev import cifref, fourier_check, shelxl
    kind, _, rest = spec.partition(":")
    if kind == "cod":
        d = cifref.read_deposit(rest)
        ins = shelxl.with_disp(fourier_check.prepared(d.res_text), d.reference.dispersion)
        return shelxl.edited(ins, drop={"LIST"}, add=["LIST 6"]), d.hkl_text
    if kind == "syn":
        k, seed = rest.split(":")
        ins, hkl, _ = ps.synthetic(dict(kind=k, seed=int(seed), g=0.0, u=1.0, start=""))
        return ps.with_outputs(ps.without_swat(ins), 6), hkl
    raise ValueError(spec)


def shelxl_only(name, spec):
    """shelxl once on a hold-out input, below ROOT/name/shelxl."""
    from takanawa.dev import shelxl
    ins, hkl = hold_out_inputs(spec)
    d = ROOT / name / "shelxl"
    d.mkdir(parents=True, exist_ok=True)
    for suffix in (".res", ".lst", ".fcf"):
        (d / ("t" + suffix)).unlink(missing_ok=True)
    (d / "t.ins").write_text(ins, encoding="latin-1")
    (d / "t.hkl").write_text(hkl, encoding="latin-1")
    shelxl.run(d, "t", flags=("-t1",), mem="2g")
    return ROOT / name


def prepare(name, source, run=True):
    """Copy the shelxl side of `source` below ROOT/name and run takanawa on its input."""
    from takanawa.dev import fourier_check
    base = ROOT / name
    (base / "shelxl").mkdir(parents=True, exist_ok=True)
    if Path(source).resolve() != base.resolve():
        for f in ("t.ins", "t.hkl", "t.res", "t.lst", "t.fcf"):
            shutil.copy(Path(source) / "shelxl" / f, base / "shelxl" / f)
    if run:
        out = fourier_check.run_takanawa(_read(base / "shelxl" / "t.ins"),
                                         _read(base / "shelxl" / "t.hkl"),
                                         (base / "takanawa").resolve(), "t")
        if not out["takanawa_res"]:
            raise RuntimeError("takanawa wrote no .res for " + name)
    return base


def run_with_shelxl_grid(base):
    """takanawa on the same input with the FMAP and GRID lines shelxl printed (the whole
    refinement and the Q list as usual, only the grid is shelxl's): writes
    base/takanawa-grid/t.*"""
    from takanawa.dev import fourier_check
    ins = _read(base / "shelxl" / "t.ins")
    instr = fourier_check.grid_instructions(_read(base / "shelxl" / "t.lst"))
    ins = fourier_check.with_grid(ins, instr)
    out = fourier_check.run_takanawa(ins, _read(base / "shelxl" / "t.hkl"),
                                     (base / "takanawa-grid").resolve(), "t")
    return out


def space_group_of(res_text):
    from takanawa.shelx import build
    return str(build.build(res_text).xray_structure.space_group_info())


def maps(base):
    """(xs, grid, shelxl FcfMap, takanawa FcfMap) on the grid shelxl printed."""
    from takanawa import fourier
    from takanawa.dev import fourier_check as fc
    from takanawa.shelx import build
    res_s = _read(base / "shelxl" / "t.res")
    xs = fourier.output_structure(build.build(res_s))
    grid = fc.printed_grid(_read(base / "shelxl" / "t.lst"))
    ops = fc.operators_of(res_s)
    ms = fc.FcfMap(_read(base / "shelxl" / "t.fcf"), xs, grid, ops)
    mt = fc.FcfMap(_read(base / "takanawa" / "t.fcf"), xs, grid, ops)
    return xs, grid, ms, mt


def summary(result):
    return dict(shelxl=result.n_shelxl, takanawa=result.n_takanawa, paired=len(result.pairs),
                same_place=result.at_same_place,
                max_d_height=round(result.max_d_height, 3),
                max_d_position=round(result.max_d_position, 4),
                max_d_height_same_place=round(result.max_d_height_same_place, 3))


def analyse(name, base=None):
    from takanawa.dev import fourier_check as fc
    base = base or ROOT / name
    res_s = _read(base / "shelxl" / "t.res")
    res_t = _read(base / "takanawa" / "t.res")
    xs, grid, ms, mt = maps(base)
    q_s, q_t = fc.q_lines(res_s), fc.q_lines(res_t)
    grid_t = fc.printed_grid(_read(base / "takanawa" / "t.lst"))
    out = dict(name=name, space_group=space_group_of(res_s),
               cell=[round(x, 3) for x in xs.unit_cell().parameters()],
               grid=grid.printed(), grid_takanawa=grid_t.printed() if grid_t else None,
               same_grid=bool(grid_t is not None and fc.same_grid(grid, grid_t)))
    out["main"] = summary(fc.compare_peak_lists(q_s, q_t, xs, count=20))
    if (base / "takanawa-grid" / "t.res").exists():
        q_g = fc.q_lines(_read(base / "takanawa-grid" / "t.res"))
        out["shelxl_grid"] = summary(fc.compare_peak_lists(q_s, q_g, xs, count=20))
    out["main_0.2"] = summary(fc.compare_peak_lists(q_s, q_t, xs, position_tolerance=0.2, count=20))
    out["heights_shelxl"] = [q_s[0].height, q_s[-1].height] if q_s else []
    out["own_shelxl"] = summary(fc.compare_peak_lists(q_s, ms.peaks(20), xs, count=20))
    out["own_takanawa"] = summary(fc.compare_peak_lists(q_t, mt.peaks(20), xs, count=20))
    out["own_cross"] = summary(fc.compare_peak_lists(q_s, mt.peaks(20), xs, count=20))
    inner = (slice(1, -1),) * 3
    vs, vt = ms.values[inner], mt.values[inner]
    out["map_std"] = float(vs.std())
    out["map_diff_std"] = float((vt - vs).std())
    out["map_diff_max"] = float(np.abs(vt - vs).max())
    return out


def line(r):
    m, o, c = r["main"], r["own_shelxl"], r["own_cross"]
    sgrid = r.get("shelxl_grid")
    return ("%-28s %-9s grid %s main %2d/%2d (%2d at 0.2 A) | with shelxl's grid %s | shelxl .fcf map %2d/%2d | takanawa .fcf map "
            "vs shelxl %2d/%2d | map std %.4f, diff std %.5f, diff max %.4f | Q %.2f..%.2f"
            % (r["name"], r["space_group"].replace(" ", ""),
               "same" if r["same_grid"] else "DIFF", m["paired"], m["shelxl"],
               r["main_0.2"]["paired"],
               "%2d/%2d" % (sgrid["paired"], sgrid["shelxl"]) if sgrid else "-",
               o["paired"], o["shelxl"], c["paired"], c["shelxl"],
               r["map_std"], r["map_diff_std"], r["map_diff_max"],
               *(r["heights_shelxl"] or [0, 0])))


def main(args):
    ROOT.mkdir(parents=True, exist_ok=True)
    for arg in args:
        if arg.startswith("--"):
            continue
        name, _, source = arg.partition("=")
        if source.startswith(("neg:", "exti13:")):
            source = str(generate(name, source))
        elif source.startswith(("cod:", "syn:")):
            done = ROOT / name / "shelxl" / "t.fcf"
            source = str(ROOT / name) if done.exists() else str(shelxl_only(name, source))
        if not source:
            source, name = name, Path(name).resolve().parent.name if Path(name).name == "main" \
                else Path(name).name
        base = prepare(name, source, run="--no-run" not in args)
        if "--shelxl-grid" in args:
            run_with_shelxl_grid(base)
        result = analyse(name, base)
        (base / "result.json").write_text(json.dumps(result, indent=1))
        print(line(result), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
