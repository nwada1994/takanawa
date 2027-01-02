"""A planar molecule on the mirror of P m with synthetic data, and one atom off the mirror (for the hydrogen atoms that takanawa
places on a special position: docs/findings/move-omit-atoms.md)."""

import math
import random

from cctbx import uctbx
from cctbx.array_family import flex

from takanawa.shelx import build

CELL = (9.0, 8.0, 11.0, 90.0, 100.0, 90.0)

# HFIX 43 C4 (H in the plane), 23 C5 (two H across it), 93 C6 (two H in the plane), 33 C1 (one H in the plane, two across it)
HFIX = ("HFIX 33 C1", "HFIX 43 C4", "HFIX 23 C5", "HFIX 93 C6")


def _atoms():
    """(x, z) in Angstrom in the mirror plane y = 0."""
    def at(p, length, degrees):
        return (p[0] + length * math.cos(math.radians(degrees)), p[1] + length * math.sin(math.radians(degrees)))
    c2 = (2.0, 2.0)
    c3 = at(c2, 1.39, -30)
    c4 = (c2[0], c2[1] + 1.39)
    c5 = (c4[0] - 1.40, c4[1] + 0.60)
    return dict(C1=at(c2, 1.50, 210), C2=c2, C3=c3, C4=c4, N1=(c3[0], c3[1] - 1.38), O1=at(c3, 1.25, 30), C5=c5,
                C6=(c5[0] - 0.40, c5[1] + 1.45))


def ins_text(hfix=HFIX, cycles=4):
    uc = uctbx.unit_cell(CELL)
    element = {"C": 1, "N": 3, "O": 4, "S": 5}
    lines = ["TITL planar molecule on the mirror of Pm",
             "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % CELL,
             "ZERR 2 0.001 0.001 0.001 0 0.01 0", "LATT -1", "SYMM X,-Y,Z", "SFAC C H N O S",
             "DISP $C 0.0033 0.0016 0", "DISP $H 0 0 0", "DISP $N 0.0061 0.0033 0", "DISP $O 0.0106 0.0060 0",
             "DISP $S 0.125 0.123 0", "UNIT 12 20 2 2 2", "L.S. %d" % cycles, "BOND $H", "ACTA", "LIST 4", "WGHT 0.05",
             *hfix, "FVAR 1.0"]
    for name, (x, z) in _atoms().items():
        p = uc.fractionalize((x, 0.0, z))
        lines += ["%s %d %.5f 0.00000 %.5f 10.5 0.04 0.03 =" % (name, element[name[0]], p[0], p[2]),
                  "   0.035 0.0 0.005 0.0"]
    p = uc.fractionalize((5.5, 2.6, 7.0))          # off the plane
    lines += ["S1 5 %.5f %.5f %.5f 11.0 0.03 0.035 =" % p, "   0.032 0.001 0.004 0.002", "HKLF 4", "END"]
    return "\n".join(lines) + "\n"


def hkl_text(d_min=0.8, seed=2):
    xs = build.build(ins_text(hfix=(), cycles=0)).xray_structure
    i = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc().as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    rows = []
    for h, v in zip(i.indices(), i.data()):
        v *= k
        s = 0.03 * v + 2
        rows.append("%4d%4d%4d%8.2f%8.2f" % (h + (v + rng.gauss(0, s), s)))
    return "\n".join(rows + ["%4d%4d%4d%8.2f%8.2f" % (0, 0, 0, 0, 0)]) + "\n"


def cif_hydrogens(text):
    """{label: (occupancy, site symmetry order)} of the H atoms of a CIF."""
    out = {}
    for line in text.splitlines():
        w = line.split()
        if len(w) > 10 and w[1] == "H" and w[6] == "Uiso":
            out[w[0]] = (w[7], w[8])
    return out


# the in-plane H atoms are on the mirror (occupancy 1, order 2), the others are general (0.5, 1), as SHELXL writes them
# (test_cif_mirror_hydrogen_shelxl.py)
EXPECTED = {"H1A": ("1", "2"), "H1B": ("0.5", "1"), "H1C": ("0.5", "1"), "H4": ("1", "2"), "H5A": ("0.5", "1"),
            "H5B": ("0.5", "1"), "H6A": ("1", "2"), "H6B": ("1", "2")}
