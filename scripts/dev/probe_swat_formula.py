"""SWAT formula study (step 27b): the Fc^2 of an L.S. 0 / LIST 4 run with and without SWAT.

Each case is one SHELXL run of the 14 x 15 x 16 A micro model (probe_restraints_survey.micro) with
LIST 4 and L.S. 0, the SWAT line given, and (optionally) a different wavelength or cell.  The
analysis fits F_swat = A(s) F with A = 1 - g exp(-8 pi^2 U s^2) and s = max(sin(theta)/lambda,
1/(2 dmax)) on the Fc^2 of the .fcf, for a grid of dmax.

    PYTHONPATH=src env/bin/python scripts/dev/probe_swat_formula.py run NAME [NAME ...]
    PYTHONPATH=src env/bin/python scripts/dev/probe_swat_formula.py fit NAME [NAME ...]
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tests" / "shelxl"))

import probe_restraints_survey as survey                     # noqa: E402
from takanawa.dev import shelxl                               # noqa: E402

OUT = Path("out/swat/formula")

# name: (SWAT words, extra replacements)
CASES = {
    "base": ("", {}),
    "g8u5": ("0.8 5", {}),
    "g5u2": ("0.5 2", {}),
    "g5u12": ("0.5 12", {}),
    "g8u5-cu": ("0.8 5", {"CELL .71073": "CELL 1.54184"}),
    "g8u5-oblique": ("0.8 5", {"CELL .71073 14 15 16 90 90 90": "CELL .71073 11 12.5 17 90 103 90"}),
    "g8u5-oblique-base": ("", {"CELL .71073 14 15 16 90 90 90": "CELL .71073 11 12.5 17 90 103 90"}),
    "base-cu": ("", {"CELL .71073": "CELL 1.54184"}),
}


def make(name):
    swat, repl = CASES[name]
    ins = survey.micro().replace("L.S. 1", "L.S. 0\nLIST 4")
    for old, new in repl.items():
        ins = ins.replace(old, new)
    ins_base = ins
    if swat:
        ins = ins.replace("FVAR .8", "SWAT %s\nFVAR .8" % swat)
    return ins, ins_base


def hkl_for(name):
    _, repl = CASES[name]
    ins = survey.micro()
    for old, new in repl.items():
        ins = ins.replace(old, new)
    return survey.probe.hkl_text(ins, d_min=1.0, seed=14)


def run(name):
    ins, _ = make(name)
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "t.ins").write_text(ins, encoding="latin-1")
    (d / "t.hkl").write_text(hkl_for(name), encoding="latin-1")
    for suffix in (".res", ".lst", ".fcf"):
        (d / ("t" + suffix)).unlink(missing_ok=True)
    r = shelxl.run(d, "t", flags=("-t1",), mem="2g", timeout=300)
    (d / "stdout.txt").write_text(r.stdout + r.stderr)
    print(name, r.returncode, flush=True)


def load(path):
    rows = {}
    for line in Path(path).read_text(encoding="latin-1").splitlines():
        w = line.split()
        if len(w) == 7 and w[6] in ("o", "<"):
            try:
                rows[tuple(int(x) for x in w[:3])] = (float(w[3]), float(w[4]), float(w[5]))
            except ValueError:
                pass
    return rows


def cell_of(name):
    ins, _ = make(name)
    for line in ins.splitlines():
        if line.startswith("CELL"):
            return [float(x) for x in line.split()[1:]]


def inv_d2(cell, h):
    from cctbx import uctbx
    uc = uctbx.unit_cell(cell[1:])
    return uc.d_star_sq(h)


def fit(name, base_name):
    swat_words = CASES[name][0].split()
    g, u = float(swat_words[0]), float(swat_words[1])
    cell = cell_of(name)
    base = load(OUT / base_name / "t.fcf")
    sw = load(OUT / name / "t.fcf")
    best = None
    for dmax in (5.0, 5.5, 6.0, 6.25, 6.4, 6.5, 6.6, 6.75, 7.0, 7.5, 8.0, 1e9):
        err = n = 0
        worst = 0.0
        for h, (fc2, _, _) in base.items():
            if h not in sw or fc2 < 5:
                continue
            s2 = inv_d2(cell, h) / 4
            if dmax < 1e8:
                s2 = max(s2, 1 / (4 * dmax * dmax))
            a = 1 - g * math.exp(-8 * math.pi ** 2 * u * s2)
            e = abs(a * a * fc2 - sw[h][0]) / fc2
            err += e * e
            n += 1
            worst = max(worst, e)
        rms = math.sqrt(err / n)
        print("%-18s dmax %-6s rms %.2e max %.2e (n=%d)" % (name, dmax if dmax < 1e8 else "none", rms, worst, n))
        if best is None or rms < best[0]:
            best = (rms, dmax)
    print("BEST", name, best)


if __name__ == "__main__":
    mode, names = sys.argv[1], sys.argv[2:]
    for n in names:
        if mode == "run":
            run(n)
        else:
            base = "base-cu" if n.endswith("-cu") else "g8u5-oblique-base" if "oblique" in n else "base"
            fit(n, base)
