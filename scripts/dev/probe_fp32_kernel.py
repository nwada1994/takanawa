"""The float kernel against the double one, reflection by reflection (docs/findings/fp32.md, part J).

    PYTHONPATH=src env/bin/python scripts/dev/probe_fp32_kernel.py COD_ID_OR_CIF [more] [--n 4000]

For the first n reflections of each structure the rows of the double kernel (native_rows.Kernel.rows) and of the float one
with the phase all in float, with the integer turns taken off in double (Jp), and with the sums over the atoms of a type in
float (Jp + Ja) are made, and the differences are printed: F relative to the largest |F|, |F|^2 relative (the median and
the largest), the rows relative to the largest value of their column (the largest), and the same for the strongest
reflections and for the highest resolution.  The structure is read from a deposit (tests/data/cod or a CIF path).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "unit"))


def kernel_of(path, n):
    from takanawa import native_rows, reflections
    from takanawa.dev import cifref, shelxl
    from takanawa.refine import Refinement
    from takanawa.shelx import build
    deposit = cifref.read_deposit(Path(path))
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    r = Refinement(model, fo, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False)
    ls = r.ls
    ls.reparametrisation.linearise()
    ls.reparametrisation.store()
    indices = ls.observations.fo_sq.indices()[:n]
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    return native_rows.Kernel(native_rows.Structure(ls.xray_structure, indices), ls.xray_structure, jac), len(indices), jac.n_rows


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("paths", nargs="+")
    parser.add_argument("--n", type=int, default=4000)
    args = parser.parse_args(argv)
    from takanawa import native_rows
    print("| structure | rows | variant | F (of max) | I median | I max | rows (of column max) | rows, 5% strongest | rows, highest d |")
    print("|---|---:|---|---:|---:|---:|---:|---:|---:|")
    for arg in args.paths:
        path = Path(arg) if arg.endswith(".cif") else next(
            p for p in [ROOT / "tests" / "data" / "cod", ROOT / "tests" / "data"] for p in [*p.rglob(arg + ".cif")])
        kernel, n, p = kernel_of(path, args.n)
        exact = np.empty((n, p))
        f0, i0 = kernel.rows(0, n, exact)
        scale = np.maximum(np.abs(exact).max(axis=0), 1e-300)
        order = np.argsort(-i0)
        strong = order[:max(1, n // 20)]
        high = np.argsort(kernel.s.d_star_sq)[-max(1, n // 20):]
        for label, flags in (("float (phase in float)", 0), ("Jp (phase turns in double)", native_rows.SINGLE_PHASE64),
                             ("Jp + Ja (float sums)", native_rows.SINGLE_PHASE64 | native_rows.SINGLE_SUM32)):
            design = np.empty((n, p))
            f, i = kernel.rows(0, n, design, single=flags)
            rel = np.abs(design - exact) / scale
            print("| %s | %d | %s | %.1e | %.1e | %.1e | %.1e | %.1e | %.1e |" % (
                path.stem, p, label, np.abs(f - f0).max() / np.abs(f0).max(), np.median(np.abs(i - i0) / i0),
                (np.abs(i - i0) / np.maximum(i0, 1e-300)).max(), rel.max(), rel[strong].max(), rel[high].max()))


if __name__ == "__main__":
    main()
