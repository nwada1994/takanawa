"""Made-up structures for the difference map, in sixteen space groups (docs/findings/fourier.md
section 2.9).

Each is seven atoms of C, N, O or S at random positions (and, in a group with special
positions, an eighth, S, on one), with the data of the complete structure at 0.8 A and
the noise of 3 % and 2 counts; the model given to the programs lacks one general atom, so
that the difference map has a strong peak (3-23 e/A^3) where it was.  Everything comes
from a seed, so the same input can be made again; none of it was used to fit the rules
of the grid or the weights, and the groups are the ones of the deposited structures
and more (tetragonal, hexagonal, cubic).

The numbers of `case(k)` with the seed 1 are the v100 ... v115 of the findings.
"""

from __future__ import annotations

import random

from cctbx import sgtbx, uctbx
from cctbx.array_family import flex

from takanawa.shelx import build

# (space group, crystal system, whether to put an atom on a special position)
CASES = [
    ("P 1 21/c 1", "mono", False), ("P -1", "tri", False), ("C 1 2/c 1", "mono", True),
    ("P b c a", "orth", False), ("P n a 21", "orth", False), ("P 21 21 21", "orth", False),
    ("P 41 21 2", "tet", True), ("I 4/m", "tet", True), ("P 4 n c", "tet", True),
    ("R -3 :H", "rhomb", True), ("P 63/m m c", "hex", True), ("P a -3", "cub", True),
    ("F m -3 m", "cub", True), ("P n n m", "orth", True), ("C 1 2/m 1", "mono", True),
    ("P 3", "hex", True),
]
# shelxl 2025/1 stops on the space group of index 12 (192 operators: ** MORE THAN 69 $n
# SYMMETRY CODES USED **), so it has no result to compare with
NO_SHELXL = {12}
LATT = {"P": 1, "I": 2, "R": 3, "F": 4, "A": 5, "B": 6, "C": 7}


def name(k, seed0=1):
    return "v%d" % (seed0 * 100 + k)


def _cell(system, rng):
    def edge():
        return round(rng.uniform(5.0, 26.0), 3)
    if system == "tri":
        return (edge(), edge(), edge(), round(rng.uniform(75, 105), 2),
                round(rng.uniform(75, 105), 2), round(rng.uniform(75, 105), 2))
    if system == "mono":
        return (edge(), edge(), edge(), 90, round(rng.uniform(92, 118), 2), 90)
    if system == "orth":
        return (edge(), edge(), edge(), 90, 90, 90)
    if system == "tet":
        a = edge()
        return (a, a, edge(), 90, 90, 90)
    if system == "hex":
        a = edge()
        return (a, a, edge(), 90, 90, 120)
    if system == "rhomb":
        a = edge()
        return (a, a, round(rng.uniform(1.2, 3.0) * a, 3), 90, 90, 120)
    a = edge()
    return (a, a, a, 90, 90, 90)


def make(symbol, system, special, seed):
    """(cell, space group, [(element, xyz, sof)]) of the structure of `seed`."""
    rng = random.Random(seed)
    cell = _cell(system, rng)
    # small enough for a quick run
    cell = tuple(min(c, 14.0) if i < 3 else c for i, c in enumerate(cell))
    sg = sgtbx.space_group_info(symbol).group()
    uc = uctbx.unit_cell(cell)
    atoms = []
    for _ in range(7):
        atoms.append((rng.choice(["C", "N", "O", "S"]), [rng.random() for _ in range(3)], 1.0))
    if special:
        for _ in range(50):
            p = tuple(rng.random() for _ in range(3))
            ss = sgtbx.site_symmetry(uc, sg, p, 1.5)
            if ss.multiplicity() < sg.order_z():
                atoms.append(("S", list(tuple(ss.exact_site())), ss.multiplicity() / sg.order_z()))
                break
    return cell, sg, atoms


def ins_text(cell, sg, atoms, omit_last_general, ls=6):
    latt = LATT[sg.conventional_centring_type_symbol()]
    if not sg.is_centric():
        latt = -latt
    lines = ["TITL v", "CELL 0.71073 %s" % " ".join(str(c) for c in cell), "ZERR 1 0 0 0 0 0 0",
             "LATT %d" % latt]
    for op in sg.smx():
        xyz = op.as_xyz().upper().replace(" ", "")
        if xyz != "X,Y,Z":
            lines.append("SYMM " + xyz)
    elements = sorted({a[0] for a in atoms})
    lines.append("SFAC " + " ".join(elements))
    for e in elements:
        lines.append("DISP $%s 0 0 0" % e)
    lines.append("UNIT " + " ".join("4" for _ in elements))
    lines += ["L.S. %d" % ls, "FMAP 2", "PLAN 20", "FVAR 1.0"]
    for k, (e, xyz, sof) in enumerate(atoms):
        if omit_last_general and k == 6:
            continue
        s = 11.0 if sof == 1.0 else 10.0 + sof
        lines.append("%s%d %d %.5f %.5f %.5f %.5f 0.03" % (e, k + 1, elements.index(e) + 1,
                                                          xyz[0], xyz[1], xyz[2], s))
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines)


def hkl_text(ins, d_min, seed):
    """Fo^2 with sigma = 0.03 Fo^2 + 2 and Gaussian noise of that size."""
    xs = build.build(ins).xray_structure
    fc = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
    i = fc.as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    out = []
    for h, v in zip(i.indices(), i.data()):
        value = v * k
        sigma = 0.03 * abs(value) + 2.0
        out.append("%4d%4d%4d%8.2f%8.2f%4d" % (h[0], h[1], h[2], value + rng.gauss(0, sigma), sigma, 1))
    out.append("   0   0   0    0.00    0.00   0")
    return "\n".join(out) + "\n"


def case(k, seed0=1):
    """(name, .ins, .hkl) of case `k`: the model lacks its seventh atom."""
    symbol, system, special = CASES[k]
    seed = seed0 * 100 + k
    cell, sg, atoms = make(symbol, system, special, seed)
    complete = ins_text(cell, sg, atoms, False, ls=0)
    hkl = hkl_text(complete.replace("FMAP 2\nPLAN 20\n", ""), 0.8, seed)
    return name(k, seed0), ins_text(cell, sg, atoms, True), hkl
