"""A parent bonded to its own symmetry equivalent (X is the equivalent of P): ethane about an inversion centre and hydrogen peroxide about a
two-fold axis, with an HFIX on the parent and no hydrogen atom in the data (docs/findings/cif-inputs.md, 2.1.4)."""
import numpy as np


def own_image_ins(kind, hfix):
    """The .ins of ethane (kind "ethane": C1 and C1_$1 across the inversion centre, 1.54 A) or hydrogen peroxide (kind "peroxide": O1 and O1_$1 across
    the two-fold axis along b, 1.45 A), with the HFIX line `hfix` (its atom is C1 or O1)."""
    if kind == "ethane":
        d = np.array([0.5, 0.6, 0.62]) / np.linalg.norm([0.5, 0.6, 0.62]) * 0.77
        head = ["TITL e", "CELL 0.71073 10 11 12 90 90 90", "ZERR 1 0 0 0 0 0 0", "LATT 1", "SFAC C H", "DISP $C 0.0033 0.0016 0", "DISP $H 0 0 0", "UNIT 2 6"]
        atom, site = "C1", d / np.array([10.0, 11.0, 12.0])
    else:
        r = 1.45 / 2
        head = ["TITL e", "CELL 0.71073 10 11 12 90 90 90", "ZERR 1 0 0 0 0 0 0", "LATT -1", "SYMM -X, Y, -Z", "SFAC O H", "DISP $O 0.0106 0.0060 0",
                "DISP $H 0 0 0", "UNIT 2 2"]
        atom, site = "O1", np.array([0.6 * r / 10.0, 0.31, 0.8 * r / 12.0])
    return "\n".join(head + ["L.S. 0", "WGHT 0.1", "FVAR 1.0", hfix, "%s 1 %.6f %.6f %.6f 11.0 0.05" % (atom, *site), "HKLF 4", "END", ""])
