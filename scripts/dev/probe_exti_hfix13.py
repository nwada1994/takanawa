"""EXTI with HFIX 13 (and AFIX 13) against SHELXL (step 27b, second round of fixes,
docs/findings/exti.md "EXTI and HFIX 13").

The inputs are COD deposits with AFIX 13 groups (a CH group with one hydrogen atom): either as
they are ("afix13", the groups with their coordinates) or with those groups written as HFIX 13
("to-hfix13": the AFIX line and its hydrogen atoms go, HFIX 13 <parent> comes before the first
atom).  Their intensities carry a synthetic extinction, I -> I / sqrt(1 + c (I/K) / sin 2 theta)
with c = 0.001 x lambda^3 (SHELXL's Fc* = Fc [1 + 0.001 x Fc^2 lambda^3 / sin 2 theta]^-1/4),
K the osf^2 of the deposit.  Each case runs with EXTI (parameters with su, the listing, the Most
Disagreeable table, LIST 6, the Q peaks) and, as the control, without it (compare.compare).

    PYTHONPATH=src env/bin/python scripts/dev/probe_exti_hfix13.py NAME [NAME ...] [--no-control] [--control-full]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import probe_swat as ps                                          # noqa: E402
from probe_exti_afix83 import with_extinction                      # noqa: E402
from takanawa.dev import compare, shelxl                           # noqa: E402
from takanawa.shelx import insfile                                 # noqa: E402

# name: (deposit, variant of probe_swat.cod_input, EXTI put into the data)
CASES = {
    # AFIX 13 as the deposit has it, with a strong extinction (the earlier comparison, COD 2023085,
    # had EXTI near 0.00004)
    "x13-1569406-afix13": ("1569406", "", 0.03),
    "x13-1569406-hfix13": ("1569406", "to-hfix13", 0.03),
    "x13-2244206-hfix13": ("2244206", "to-hfix13", 0.02),
    "x13-1569852-hfix13": ("1569852", "to-hfix13", 0.04),
    "x13-2022851-hfix13": ("2022851", "to-hfix13", 0.03),
    "x13-2023085-hfix13": ("2023085", "to-hfix13", 0.03),
}
for _number in ("2244206", "1569852", "2022851", "2023085"):
    ps.CODS.setdefault(_number, dict(g=.45, u=2.2, start="0.35 2.5"))


def run_case(name, root=Path("out/exti13"), control=True, control_full=False):
    """One case of CASES: the summaries of the comparison with SHELXL."""
    root = Path(root)
    number, variant, x = CASES[name]
    ins, hkl, _ = ps.cod_input(number, variant)
    ins = shelxl.edited(ins, drop={"FMAP", "PLAN", "LIST"})
    parsed = insfile.read(ins)
    osf = parsed.fvar[0] if parsed.fvar else 1.0
    hkl = with_extinction(hkl, parsed.cell, parsed.wavelength, osf ** 2, x)
    out = {}
    out["exti"] = ps.run_main(shelxl.edited(ins, add=["EXTI .02"]), hkl,
                              (root / name / "exti").resolve(), None, False)
    res = (root / name / "exti" / "comparison.md").read_text()
    out["exti"]["exti_rows"] = [line for line in res.splitlines() if line.startswith("| EXTI")]
    if control_full:
        # the same intensities, EXTI left out, with the listing, LIST 6 and the Q peaks
        out["controlfull"] = ps.run_main(ins, hkl, (root / name / "controlfull").resolve(),
                                         None, False)
    if control:
        result = compare.compare(ins, hkl, (root / name / "control").resolve(), name="t", mem="2g")
        (root / name / "control" / "comparison.md").write_text(
            compare.format_comparison(result, all_rows=True))
        out["control"] = dict(compared=sum(r.ok is not None for r in result.rows),
                              outside=[r.item for r in result.failures])
    return out


def main(names, control=True, control_full=False):
    root = Path("out/exti13")
    root.mkdir(parents=True, exist_ok=True)
    for name in names:
        out = run_case(name, root, control, control_full)
        print("RESULT", name, json.dumps(out, default=str), flush=True)
        (root / (name + ".json")).write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main([a for a in sys.argv[1:] if not a.startswith("--")], "--no-control" not in sys.argv,
         "--control-full" in sys.argv)
