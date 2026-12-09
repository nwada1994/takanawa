"""Step R-4: made-up polar structures with heavy atoms against SHELXL (tests/shelxl/origin_synth.py): one SHELXL run and one takanawa run
each, compared row by row (compare.compare, spec 2).  SHELXL goes through r4_plugin.py (a real run is counted in out/r4/shelxl-runs.log).

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python scripts/dev/probe_r4_compare.py CASE [CASE ...]

CASE (conv-CASE: started from SHELXL's converged structure): r3 (R3, rhombohedral axes: the direction (1, 1, 1) and an atom on the 3-fold axis), r3m (R3m, atoms on the mirror), p3m1 (P3m1,
atoms on the mirror: coordinates with the coefficient 1/2), ring (P2_1, AFIX 66 group), twin-p21-35, twin-p21-45, twin-cc-40 (inversion
twins with Br: BASF 0.35, 0.45, 0.40), basf-damp (see below).  Prints the rows outside the criteria and writes out/r4/cmp/CASE/comparison.md."""
import os
import sys
from pathlib import Path

import origin_synth as o
import r4_plugin       # noqa: F401  (SHELXL through the cache of step R-4)
from takanawa.dev import compare

# R4_CMP_TAG=-main with main's src in PYTHONPATH: the same inputs and SHELXL's outputs (cache), takanawa of main, in out/r4/cmp-main
OUT = Path(__file__).resolve().parents[2] / "out" / "r4" / ("cmp" + os.environ.get("R4_CMP_TAG", ""))

CASES = {
    "r3": lambda: o.case("R 3 :R", 1, heavy=2),
    "r3m": lambda: o.case("R 3 m :R", 1, heavy=1, n_general=3, scale=1.0),
    "p3m1": lambda: o.case("P 3 m 1", 1, heavy=1, n_general=3, scale=0.9),
    "ring": lambda: o.ring_case(1),
    "twin-p21-35": lambda: o.twin_case("P 1 21 1", 1, 0.35),
    "twin-p21-45": lambda: o.twin_case("P 1 21 1", 2, 0.45),
    "twin-cc-40": lambda: o.twin_case("C 1 c 1", 3, 0.40),
}


P0 = Path(str(Path.home()) + "/claude/takanawa/out/p0/in")        # the saved inputs of step P-0 (CCDC 2506278, COD, ...)


def run(name):
    """name: a case; with the prefix conv-, from SHELXL's converged structure of that case (one more SHELXL run).  cod-NNN: a deposit of tests/data/cod (ACTA dropped, its own L.S.); p0-NNN: the saved
    input NNN of step P-0 (out/p0/in/NNN/NNN.ins and .hkl), as it is."""
    if name.startswith("cod-"):        # a deposit of tests/data/cod (stage4/ for the later ones), as tests/shelxl/test_convergence.py takes it
        from takanawa.dev import cifref, shelxl
        n = name[4:]
        root = Path(__file__).resolve().parents[2] / "tests" / "data" / "cod"
        cif = next(root.glob("**/%s.cif" % n))
        d = cifref.read_deposit(cif)
        ins, hkl = shelxl.edited(d.res_text, drop={"ACTA"}), d.hkl_text
    elif name.startswith("p0-"):
        n = name[3:]
        ins, hkl = (P0 / n / (n + ".ins")).read_text(encoding="latin-1"), (P0 / n / (n + ".hkl")).read_text(encoding="latin-1")
    else:
        ins, hkl = CASES[name.removeprefix("conv-")]()
    wd = OUT / name
    wd.mkdir(parents=True, exist_ok=True)
    if name.startswith("conv-"):
        ins = o.converged(ins, hkl, wd / "pre")
    result = compare.compare(ins, hkl, wd, name="cmp", mem="2g")
    (wd / "comparison.md").write_text(compare.format_comparison(result, all_rows=True))
    print("##", name)
    print(compare.format_comparison(result))
    return result


if __name__ == "__main__":
    for case in sys.argv[1:]:
        run(case)
