"""EXTI and SWAT with a negative PART against SHELXL (step 27b, second round of fixes,
docs/findings/exti.md and swat.md "negative PART").

The inputs are the negative PART forms that step 22b compared (docs/findings/negative-part.md):
synthetic isotropic atoms 0.075 or 0.09 A from a twofold axis, a mirror or a centre (seeds 3 and
11), a fixed occupancy 10.5 there, a riding parent and a riding hydrogen near the axis, a DFIX
that names the atom; atoms 1 A from the element (isotropic and anisotropic: a negative PART on a
general position); and the COD deposit 2022795 (Pnma, waters with PART -1).  COD 2020000 has SAME
and free variables, 2022833 an AFIX 3 and 1569883 a riding hydrogen near a mirror that step 22b
refuses, so they are not usable with EXTI or SWAT.  The intensities carry a synthetic extinction
(I -> I / sqrt(1 + c (I/K) / sin 2 theta), c = 0.001 x lambda^3, K the scale of the data) for
EXTI, or the multiplier A^2 of a true g and U for SWAT.  Each case runs with the correction
(parameters with su, the listing, the Most Disagreeable table, LIST 6, the Q peaks) and as the
control without it (compare.compare).

    PYTHONPATH=src env/bin/python scripts/dev/probe_correction_negative_part.py NAME [NAME ...] [--control-full]

(--control-full runs only the same intensities without the correction, with the listing, LIST 6
and the Q peaks, for the cases whose Q peaks differ.)

NAME is `exti:<case>` or `swat:<case>` (a key of CASES).  (Before the comparison, build.py refused
SWAT with a negative PART; the script removed that check for the comparison.)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import probe_negative_part_compare as npc                          # noqa: E402
import probe_negative_part_riding as npr                           # noqa: E402
import probe_swat as ps                                            # noqa: E402
from probe_exti_afix83 import with_extinction                      # noqa: E402
from takanawa.dev import compare, shelxl                           # noqa: E402
from takanawa.shelx import build, insfile                          # noqa: E402

ROOT = Path("out/negpart")

# synthetic: (kind, seed, distance, occupancy, extra instruction); riding: hydrogen_near
CASES = {
    "axis3": dict(src="syn", kind="axis", seed=3, distance=.075),
    "mirror3": dict(src="syn", kind="mirror", seed=3, distance=.075),
    "centre3": dict(src="syn", kind="centre", seed=3, distance=.075),
    "axis11": dict(src="syn", kind="axis", seed=11, distance=.09),
    "mirror11": dict(src="syn", kind="mirror", seed=11, distance=.09),
    "centre11": dict(src="syn", kind="centre", seed=11, distance=.09),
    "axis3-occ": dict(src="syn", kind="axis", seed=3, distance=.075, occupancy=.5),
    "axis3-dfix": dict(src="syn", kind="axis", seed=3, distance=.075, dfix=True),
    # not near a symmetry element (1 A from the axis): a negative PART atom on a general position,
    # isotropic and anisotropic (the anisotropic form near an element is refused since step 22b)
    "axis3-far-iso": dict(src="syn", kind="axis", seed=3, distance=1.0),
    "axis3-far-aniso": dict(src="syn", kind="axis", seed=3, distance=1.0, aniso=True),
    "mirror3-far-aniso": dict(src="syn", kind="mirror", seed=3, distance=1.0, aniso=True),
    "riding-parent": dict(src="riding", hydrogen_near=False),
    "riding-hydrogen": dict(src="riding", hydrogen_near=True),
    # deposits with a negative PART (ls: the number of cycles; variant: probe_swat.cod_input)
    "cod2020000": dict(src="cod", number="2020000", variant="no13", ls=20),
    "cod2022795": dict(src="cod", number="2022795", variant="", ls=20),
    # refused by step 22b's guards (AFIX 137 and a riding U on a negative PART atom near a mirror),
    # EXTI or SWAT or not: kept here for the record
    "cod1569883": dict(src="cod", number="1569883", variant="", ls=20),
}
# the true value of the correction put into the data and the start of its line
EXTI_X = 0.03
SWAT_G, SWAT_U, SWAT_START = 0.45, 2.5, "0.3 2"


def base_case(spec):
    """(the .ins without EXTI or SWAT, the .hkl text)."""
    if spec["src"] == "syn":
        ins, hkl = npc.case(spec["kind"], spec["seed"], spec.get("aniso", False),
                            distance=spec["distance"],
                            occupancy=spec.get("occupancy"))
        if spec.get("dfix"):
            ins = ins.replace("FVAR ", "DFIX 1.5 100 C2 C3\nFVAR ", 1)
        return ins, hkl
    if spec["src"] == "riding":
        return npr.case(hydrogen_near=spec["hydrogen_near"])
    ps.CODS.setdefault(spec["number"], dict(g=.45, u=2.2, start="0.35 2.5", ls=spec["ls"]))
    ins, hkl, _ = ps.cod_input(spec["number"], spec["variant"])
    return ins, hkl


def scale_of(ins):
    """The K of the made-up data: eadp_synth.hkl scales Fc^2 so that its largest is 3000, whatever
    FVAR says."""
    from cctbx.array_family import flex
    xs = build.build(ins).xray_structure
    fc = xs.structure_factors(d_min=0.95, algorithm="direct").f_calc().as_intensity_array()
    return 3000.0 / flex.max(fc.data())


def corrected(kind, spec):
    """(the .ins with the correction line, the .hkl with the correction put in, the .ins without)."""
    ins, hkl = base_case(spec)
    ins = shelxl.edited(ins, drop={"FMAP", "PLAN", "LIST", "ACTA", "EXTI", "SWAT"})
    parsed = insfile.read(ins)
    if kind == "exti":
        k = parsed.fvar[0] ** 2 if spec["src"] == "cod" else scale_of(ins)
        hkl = with_extinction(hkl, parsed.cell, parsed.wavelength, k, EXTI_X)
        return shelxl.edited(ins, add=["EXTI .02"]), hkl, ins
    hkl = ps.with_solvent_cell(hkl, parsed.cell, SWAT_G, SWAT_U)
    return shelxl.edited(ins, add=["SWAT %s" % SWAT_START]), hkl, ins


def run_case(name, root=ROOT, control_full=False):
    """One case `exti:<case>` or `swat:<case>`: the summaries of the comparison with SHELXL."""
    kind, case = name.split(":")
    with_correction, hkl, without = corrected(kind, CASES[case])
    wd = (Path(root) / (kind + "-" + case)).resolve()
    if control_full:
        # the same intensities without the correction, with the listing, LIST 6 and Q peaks
        return {"controlfull": ps.run_main(without, hkl, wd / "controlfull", None, False)}
    out = {"main": ps.run_main(with_correction, hkl, wd / "main", None, False)}
    text = (wd / "main" / "comparison.md").read_text()
    out["main"]["rows"] = [line for line in text.splitlines()
                           if line.startswith("| EXTI") or line.startswith("| SWAT")
                           or line.startswith("| max shift")]
    result = compare.compare(without, hkl, wd / "control", name="t", mem="2g")
    (wd / "control" / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    out["control"] = dict(compared=sum(r.ok is not None for r in result.rows),
                          outside=[r.item for r in result.failures])
    return out


def main(names, control_full=False):
    ROOT.mkdir(parents=True, exist_ok=True)
    for name in names:
        kind, case = name.split(":")
        out = run_case(name, ROOT, control_full)
        print("RESULT", name, json.dumps(out, default=str), flush=True)
        (ROOT / ("%s-%s%s.json" % (kind, case, "-controlfull" if control_full else ""))
         ).write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main([a for a in sys.argv[1:] if not a.startswith("--")], "--control-full" in sys.argv)
