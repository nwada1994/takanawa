"""A methyl or hydroxyl group at a known torsion angle, with noise-free data, for the tests of
the torsion angle that SHELXL finds from the difference density (HFIX 137, 147;
docs/findings/hfix.md section 6).

The structure is C1 (the parent, CH3, or O1 for OH) bonded to C2, which has the substituents C3
(1.51 A, the nearest, the reference of the torsion angle) and C4, in a P1 cell of 11 x 12 x 13 A.
The data are the F^2 of the structure with its hydrogen atoms, at 0.85 A, without noise, so the
torsion angle that maximises the difference density is the one that was put in.
"""

import math

import numpy as np
from cctbx import crystal, miller, xray
from cctbx.array_family import flex
from scitbx.matrix import col

from takanawa.shelx import hgeom

CELL = (11.0, 12.0, 13.0)
TETRAHEDRAL = math.radians(109.5)
# the torsion angle of H1 when it is the hydrogen atom of the window [-112.5, 7.5) degrees
H1_WINDOW = hgeom.H1_FROM


def fragment(parent="C"):
    """{name: (element, Cartesian position)} of the heavy atoms."""
    c1 = col((5.0, 6.0, 6.5))
    axis = col((0.3, 0.2, 0.93)).normalize()          # C1 -> C2
    c2 = c1 + (1.52 if parent == "C" else 1.43) * axis
    e1 = axis.cross(col((1.0, 0.0, 0.0))).normalize()
    e2 = axis.cross(e1)

    def substituent(degrees, distance):
        phi = math.radians(degrees)
        direction = (math.cos(math.pi - TETRAHEDRAL) * axis
                     + math.sin(math.pi - TETRAHEDRAL) * (math.cos(phi) * e1 + math.sin(phi) * e2))
        return c2 + distance * direction

    return {parent + "1": (parent, c1), "C2": ("C", c2),
            "C3": ("C", substituent(0.0, 1.51)), "C4": ("C", substituent(120.0, 1.54))}


def _hydrogen(atoms, parent, degrees):
    """The hydrogen atom of the parent at the torsion angle `degrees` (H-parent-C2-C3)."""
    c1, c2, c3 = (atoms[n][1] for n in (parent + "1", "C2", "C3"))
    axis = (c2 - c1).normalize()
    reference = c3 - c2
    reference = (reference - reference.dot(axis) * axis).normalize()
    other = axis.cross(reference)
    distance = 0.96 if parent == "C" else 0.82
    t = math.radians(degrees)
    for sign in (1.0, -1.0):
        direction = (math.cos(TETRAHEDRAL) * axis
                     + math.sin(TETRAHEDRAL) * (math.cos(t) * reference + sign * math.sin(t) * other))
        site = c1 + distance * direction
        got = hgeom.dihedral(site, c1, c2, c3)
        if abs(hgeom.wrap(got - degrees)) < 1e-6:
            return site
    raise AssertionError("no hydrogen atom at the torsion angle")


def expected_h1(degrees, parent="C"):
    """The torsion angle that SHELXL gives H1 for the group whose hydrogen atoms are at
    `degrees` (+ 120 k): the one in the window.  An OH group has one hydrogen atom."""
    if parent == "O":
        return hgeom.wrap(degrees)
    return (degrees - H1_WINDOW) % 120.0 + H1_WINDOW


def case(degrees, parent="C", hfix=None, ls=0):
    """(ins text, hkl text, expected {hydrogen name: Cartesian site}) for a group whose
    hydrogen atoms are at the torsion angle `degrees` (and +120, +240 for CH3)."""
    atoms = fragment(parent)
    count = 3 if parent == "C" else 1
    sites = [_hydrogen(atoms, parent, degrees + 120.0 * k) for k in range(count)]
    cs = crystal.symmetry(CELL + (90, 90, 90), "P1")
    unit_cell = cs.unit_cell()

    def fractional(p):
        return unit_cell.fractionalize(tuple(p))

    scatterers = [xray.scatterer(label=n, scattering_type=e, site=fractional(p), u=0.04)
                  for n, (e, p) in atoms.items()]
    scatterers += [xray.scatterer(label="H%d" % i, scattering_type="H", site=fractional(p), u=0.06)
                   for i, p in enumerate(sites)]
    structure = xray.structure(crystal_symmetry=cs, scatterers=flex.xray_scatterer(scatterers))
    indices = miller.build_set(cs, anomalous_flag=False, d_min=0.85)
    f_sq = abs(indices.structure_factors_from_scatterers(
        structure, algorithm="direct").f_calc()).f_as_f_sq()
    intensity = np.array(f_sq.data())
    sigma = np.maximum(0.02 * intensity, 0.5)
    rows = ["%4d%4d%4d%8.2f%8.2f%4d" % (h, k, l, i, s, 1)
            for (h, k, l), i, s in zip(indices.indices(), intensity, sigma)]
    rows.append("   0   0   0    0.00    0.00   0")
    hfix = hfix or ("137" if parent == "C" else "147")
    elements = ["C", "H"] + (["O"] if parent == "O" else [])
    disp = {"C": "0.0033 0.0016 0", "H": "0 0 0", "O": "0.0106 0.0060 0"}
    counts = {"C": 3 + (parent == "C"), "H": count, "O": int(parent == "O")}
    lines = ["TITL torsion", "CELL 0.71073 %g %g %g 90 90 90" % CELL, "ZERR 1 0 0 0 0 0 0",
             "LATT -1", "SFAC " + " ".join(elements)]
    lines += ["DISP $%s %s" % (e, disp[e]) for e in elements]
    lines += ["UNIT " + " ".join(str(counts[e]) for e in elements), "L.S. %d" % ls,
              "WGHT 0.1", "FVAR 1.0", "HFIX %s %s1" % (hfix, parent)]
    for name, (element, p) in atoms.items():
        lines.append("%-4s %d %.6f %.6f %.6f 11.0 0.04" % (
            name, elements.index(element) + 1, *fractional(p)))
    lines += ["HKLF 4", "END", ""]
    first = expected_h1(degrees, parent)
    expected = ({"H1%s" % "ABC"[k]: _hydrogen(atoms, parent, first + step)
                 for k, step in enumerate((0.0, -120.0, 120.0))}
                if parent == "C" else {"H1": sites[0]})
    return "\n".join(lines), "\n".join(rows) + "\n", expected
