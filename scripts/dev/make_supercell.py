"""A refinement of any size from a small P1 or P-1 structure: its atoms (no hydrogen atoms) repeated in a supercell of N1 x N2 x N3
cells with every copy moved a little (so that the reflections between those of the small cell are not zero), made into data and an
.ins to refine them from (issue #10, D-159: the memory and the time of structures with 10 000 parameters and more, of which
nobody has deposited the data to try on).

    PYTHONPATH=src python scripts/dev/make_supercell.py BASE.ins N1 N2 N3 OUTPUT_NAME [--d-min 0.84] [--shake 0.10] [--start 0.02]
                                                          [--seed 1] [--cycles 3]

BASE.ins is read as takanawa reads it (a .res as shelxl writes it will do); the atoms keep their anisotropic displacement parameters
(in the new cell).  OUTPUT_NAME.ins and OUTPUT_NAME.hkl are written beside OUTPUT_NAME: the intensities are |F|^2 of the moved
atoms from takanawa's own kernel, with an error of 3 % and a sigma of that and 1 % of the mean (the numbers are random: --seed), in
HKLF 4; the atoms of the .ins are those moved again by --start Angstrom, so that the cycles have something to do.  The parameters are
9 for each atom and the scale factor.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
from cctbx import adptbx, crystal, miller, uctbx, xray
from cctbx.array_family import flex

from takanawa import native_rows
from takanawa.shelx import build


DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def atom_name(element, k):
    """A name of at most 4 characters, the element's own symbol and then (after a digit, for a one-letter element, so that
    the second character is not read as part of the element) base 36 numbers: C000 ... C9ZZ, Cl00 ... ClZZ."""
    pair = DIGITS[(k % 1296) // 36] + DIGITS[k % 36]
    return element + (str(k // 1296) + pair if len(element) == 1 else pair)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("base")
    parser.add_argument("n", type=int, nargs=3)
    parser.add_argument("output")
    parser.add_argument("--d-min", type=float, default=0.84)
    parser.add_argument("--shake", type=float, default=0.10, help="Angstrom, of every copy of an atom")
    parser.add_argument("--start", type=float, default=0.02, help="Angstrom, between the model that made the data and the .ins")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--cycles", type=int, default=3)
    arguments = parser.parse_args()
    rng = np.random.default_rng(arguments.seed)

    model = build.build(Path(arguments.base).read_text(encoding="latin-1"))
    xs = model.xray_structure.expand_to_p1()
    old = xs.unit_cell()
    n1, n2, n3 = arguments.n
    parameters = list(old.parameters())
    cell = uctbx.unit_cell((parameters[0] * n1, parameters[1] * n2, parameters[2] * n3, *parameters[3:]))
    symmetry = crystal.symmetry(unit_cell=cell, space_group_symbol="P 1")
    kept = [i for i, s in enumerate(xs.scatterers()) if s.element_symbol().strip().upper() not in ("H", "D")]
    scatterers = flex.xray_scatterer()
    labels, seen = [], {}
    for i1 in range(n1):
        for i2 in range(n2):
            for i3 in range(n3):
                for i in kept:
                    s = xs.scatterers()[i]
                    x, y, z = s.site
                    new = cell.fractionalize(old.orthogonalize(((x + i1), (y + i2), (z + i3))))
                    new = tuple(a + b for a, b in zip(new, cell.fractionalize(tuple(rng.normal(0, arguments.shake / math.sqrt(3), 3)))))
                    element = s.element_symbol().strip().capitalize()
                    seen[element] = seen.get(element, 0) + 1
                    copy = xray.scatterer(label=atom_name(element, seen[element]), scattering_type=s.scattering_type,
                                          site=new, occupancy=1.0)
                    if s.flags.use_u_aniso():
                        u_cart = adptbx.u_star_as_u_cart(old, s.u_star)
                        copy.u_star = adptbx.u_cart_as_u_star(cell, u_cart)
                        copy.flags.set_use_u_aniso(True)
                        copy.flags.set_use_u_iso(False)
                    else:
                        copy.u_iso = s.u_iso
                        copy.flags.set_use_u_iso(True)
                    scatterers.append(copy)
                    labels.append(copy.label)
    truth = xray.structure(crystal_symmetry=symmetry, scatterers=scatterers)
    truth.scattering_type_registry(table="it1992")
    indices = miller.build_set(symmetry, anomalous_flag=False, d_min=arguments.d_min).indices()
    f = native_rows.structure_factors(truth, indices)
    if f is None:
        sys.exit("the C++ kernel is not built (scripts/build_native.sh)")
    intensity = np.abs(f) ** 2
    scale = 8.0e4 / intensity.max()
    intensity *= scale
    sigma = 0.03 * intensity + 0.01 * intensity.mean() + 0.05
    observed = intensity + rng.normal(0, 1, len(intensity)) * sigma
    out = Path(arguments.output)
    hkl = np.array(list(indices))
    with open(out.with_suffix(".hkl"), "w") as f_hkl:
        for (h, k, l), i, s in zip(hkl, observed, sigma):
            f_hkl.write("%4d%4d%4d%8.2f%8.2f\n" % (h, k, l, i, s))
        f_hkl.write("   0   0   0    0.00    0.00\n")
    elements = []
    for s in truth.scatterers():
        e = s.scattering_type.strip().upper()
        if e not in elements:
            elements.append(e)
    counts = [sum(1 for s in truth.scatterers() if s.scattering_type.strip().upper() == e) for e in elements]
    lines = ["TITL supercell %dx%dx%d of %s" % (n1, n2, n3, Path(arguments.base).stem),
             "CELL %.5f %s" % (model.wavelength, " ".join("%.4f" % v for v in cell.parameters())),
             "ZERR 1 0.001 0.001 0.001 0.01 0.01 0.01", "LATT -1", "SFAC " + " ".join(elements),
             "UNIT " + " ".join(str(c) for c in counts), "L.S. %d" % arguments.cycles, "PLAN 5", "BOND", "WGHT 0.1",
             "FVAR %.6f" % math.sqrt(scale)]
    start = rng.normal(0, arguments.start / math.sqrt(3), (len(truth.scatterers()), 3))
    for s, shift in zip(truth.scatterers(), start):
        x, y, z = (a + b for a, b in zip(s.site, cell.fractionalize(tuple(shift))))
        sfac = elements.index(s.scattering_type.strip().upper()) + 1
        u = adptbx.u_star_as_u_cif(cell, s.u_star)
        lines.append("%-6s %d %.6f %.6f %.6f 11.00000 %.5f %.5f =" % (s.label, sfac, x, y, z, u[0], u[1]))
        lines.append("   %.5f %.5f %.5f %.5f" % (u[2], u[5], u[4], u[3]))
    lines += ["HKLF 4", "END"]
    out.with_suffix(".ins").write_text("\n".join(lines) + "\n")
    print("%s: %d atoms, %d parameters, %d reflections, cell %s" % (
        out.name, len(truth.scatterers()), 9 * len(truth.scatterers()) + 1, len(indices), cell.parameters()))


if __name__ == "__main__":
    main()
