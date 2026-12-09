"""EXTI with AFIX 83 and HFIX 83 against SHELXL (step 27b, docs/findings/exti.md "EXTI and AFIX 83").

The inputs are COD deposits with hydroxyl groups (their AFIX 147 groups, with coordinates, become
AFIX 83, which keeps the torsion angle of those coordinates; or only those groups become HFIX 83)
whose intensities carry a synthetic extinction, I -> I / sqrt(1 + c (I/K) / sin 2 theta) with
c = 0.001 x lambda^3 for an EXTI of x (SHELXL's Fc* = Fc [1 + 0.001 x Fc^2 lambda^3 / sin 2 theta]^-1/4),
K the osf^2 of the deposit.  Each case is run with EXTI and, for what is outside, without it
(the control: the same intensities).  The positions of the hydrogen atoms of a HFIX 83 are not
compared with SHELXL's (spec D-46); they are in the comparison here as a check.

    PYTHONPATH=src env/bin/python scripts/dev/probe_exti_afix83.py NAME [NAME ...]
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import probe_swat as ps                                          # noqa: E402
from cctbx import uctbx                                            # noqa: E402
from takanawa.dev import compare, shelxl                           # noqa: E402
from takanawa.shelx import insfile                                 # noqa: E402

# name: (deposit, variant of probe_swat.cod_input, EXTI put into the data)
CASES = {
    "x-2244034-afix83": ("2244034", "no13,afix83", 0.02),
    "x-2244034-hfix83": ("2244034", "no13,to-hfix83", 0.03),
    "x-2243994-afix83": ("2243994", "no13,afix83", 0.04),
}


def with_extinction(hkl, cell, wavelength, k, x):
    unit_cell = uctbx.unit_cell(cell)
    c = 0.001 * x * wavelength ** 3
    rows = []
    for line in hkl.splitlines():
        try:
            h, kk, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        if (h, kk, l) == (0, 0, 0):
            rows.append(line)
            continue
        sin_theta = wavelength / (2 * unit_cell.d((h, kk, l)))
        sin2 = 2 * sin_theta * math.sqrt(max(0.0, 1 - sin_theta ** 2))
        if sin2 > 0:
            intensity /= math.sqrt(1 + c * max(intensity / k, 0.0) / sin2)
        rows.append("%4d%4d%4d%8.2f%8.2f%s" % (h, kk, l, intensity, sigma, line[28:]))
    return "\n".join(rows) + "\n"


def main(names):
    root = Path("out/exti83")
    root.mkdir(parents=True, exist_ok=True)
    for name in names:
        number, variant, x = CASES[name]
        ins, hkl, _ = ps.cod_input(number, variant)
        ins = shelxl.edited(ins, drop={"FMAP", "PLAN", "LIST"})
        parsed = insfile.read(ins)
        osf = parsed.fvar[0] if parsed.fvar else 1.0
        hkl = with_extinction(hkl, parsed.cell, parsed.wavelength, osf ** 2, x)
        out = {}
        for tag, text in (("exti", shelxl.edited(ins, add=["EXTI .02"])), ("control", ins)):
            result = compare.compare(text, hkl, (root / name / tag).resolve(), name="t", mem="2g")
            (root / name / tag / "comparison.md").write_text(
                compare.format_comparison(result, all_rows=True))
            out[tag] = dict(compared=sum(r.ok is not None for r in result.rows),
                            outside=[r.item for r in result.failures],
                            exti=[(r.item, r.shelxl, r.takanawa) for r in result.rows
                                  if r.item.startswith("EXTI")])
        print("RESULT", name, json.dumps(out, default=str), flush=True)
        (root / (name + ".json")).write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main(sys.argv[1:])
