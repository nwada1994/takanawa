"""Riding hydrogen atoms with the connectivity table that CONN, BIND and FREE edit, against shelxl (docs/findings/cif-inputs.md, 2.7).

The inputs are made up (a few atoms, the data of the model with noise).  Each edit changes the bonds of a parent (or of X) from those
the distances give; the positions of the hydrogen atoms (L.S. 0), the texts of the inputs that stop, and all of spec section 2 after
10 cycles are compared.  The first test of each kind runs by default; the others are `slow`."""

import math
import random
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import uctbx
from cctbx.array_family import flex

from takanawa.dev import compare, shelxl
from takanawa.shelx import build

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_hfix import groups, same_groups                           # noqa: E402
from test_stop_read import run_both                                 # noqa: E402

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

CELL = (14.0, 14.0, 14.0, 90.0, 90.0, 90.0)
UC = uctbx.unit_cell(CELL)
CENTRE = np.array([7.0, 7.0, 7.0])
SFAC = {"C": 1, "H": 2, "O": 3, "Cu": 4, "F": 5}


def unit(*v):
    return np.array(v, float) / np.linalg.norm(v)


T = [unit(1, 1, 1), unit(1, -1, -1), unit(-1, 1, -1), unit(-1, -1, 1)]


def atom(name, position, u=0.05):
    element = "Cu" if name.startswith("CU") else name[0]
    return "%-4s %d %.6f %.6f %.6f 11.0 %.4f" % (name, SFAC[element], *UC.fractionalize(tuple(position)), u)


def group(mn, names, coordinates=None):
    where = ["0 0 0"] * len(names) if coordinates is None else ["%.6f %.6f %.6f" % tuple(x) for x in coordinates]
    return ["AFIX %d" % mn] + ["%-4s 2 %s 11.0 -1.2" % (n, w) for n, w in zip(names, where)] + ["AFIX 0"]


def text(atoms, controls=(), latt=-1, cycles=0, symm=(), disp=()):
    return "\n".join(["TITL controls", "CELL 0.71073 %g %g %g %g %g %g" % CELL, "ZERR 1 0.001 0.001 0.001 0 0 0", "LATT %d" % latt,
                      *symm, "SFAC C H O CU F", *disp, "UNIT 20 20 8 8 8", *controls, "L.S. %d" % cycles, "WGHT 0.1", "FVAR 1.0", *atoms,
                      "HKLF 4", "END", ""])


# (with DISP given, compare.compare does not ask SHELXL for them with ACTA, whose CIF cannot be read where no bond is left)
DISP = ["DISP $%s %s %s 0" % t for t in (("C", "0.0033", "0.0016"), ("H", "0", "0"), ("O", "0.0106", "0.006"),
                                         ("CU", "0.3201", "1.2651"), ("F", "0.0171", "0.0103"))]


def data(ins, d_min=0.85, seed=1, noise=0.02):
    """The data of the model of `ins` (with its hydrogen atoms where takanawa puts them), with noise."""
    xs = build.build(ins).xray_structure
    i = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc().as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    lines = []
    for (h, kk, l), value in zip(i.indices(), i.data()):
        s = noise * k * value + 2.0
        lines.append("%4d%4d%4d%8.2f%8.2f" % (h, kk, l, k * value + rng.gauss(0.0, s), s))
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


def heavy_only(atoms):
    """`atoms` without the AFIX lines and the hydrogen atoms (data for an input that stops)."""
    return [line for line in atoms if not (line.startswith("AFIX") or line[0] == "H")]


def messages(result, program):
    return [s for s in result[program]["stars"] if s.startswith("** BAD") or "NOT BONDED" in s or "TERMINATING" in s]


def both(tmp_path, atoms, controls=(), latt=-1):
    return run_both(tmp_path, text(atoms, controls, latt), data(text(heavy_only(atoms), latt=latt)))


def placed_alike(tmp_path, atoms, controls, latt=-1):
    r = both(tmp_path, atoms, controls, latt)
    assert not messages(r, "shelxl") and not messages(r, "takanawa"), (r["shelxl"]["stars"], r["takanawa"]["stars"])
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"], cell=CELL)


def stopped_alike(tmp_path, atoms, controls, latt=-1):
    r = both(tmp_path, atoms, controls, latt)
    assert messages(r, "shelxl") and messages(r, "shelxl") == messages(r, "takanawa")


# ------------------------------------------------------------------ made-up fragments

# (the distances differ, so that the order of the bonds of C1 does not rest on a tie)
C2, C3 = CENTRE + 1.48 * T[0], CENTRE + 1.52 * T[1]
C4 = C2 + 1.5 * unit(1, -1, 0)
CH2 = [atom("C1", CENTRE), *group(23, ["H1A", "H1B"]), atom("C2", C2), atom("C3", C3), atom("C4", C4)]
CH = [atom("C1", CENTRE), *group(13, ["H1"]), atom("C2", C2), atom("C3", C3), atom("C5", CENTRE + 1.5 * T[2])]


def on_x(mn, names):
    """C1 with a group on the side of X = C2, which has a carbon atom and a nearer oxygen atom."""
    return [atom("C1", CENTRE), *group(mn, names), atom("C2", C2), atom("C4", C2 + 1.55 * unit(1, -1, 0)),
            atom("O1", C2 + 1.3 * unit(1, 0, -1))]


def rotating():
    """AFIX 7: hydrogen atoms turning about the bond from C1 to its nearest atom, with a Cu atom to take away."""
    hs = [CENTRE + 0.96 * (math.cos(math.radians(109.5)) * T[0] + math.sin(math.radians(109.5)) *
                           (math.cos(a) * unit(1, -1, 0) + math.sin(a) * unit(1, 1, -2)))
          for a in (0.3, 0.3 + 2 * math.pi / 3, 0.3 + 4 * math.pi / 3)]
    return [atom("C2", C2), atom("C3", C2 + 1.5 * unit(1, -1, 0)), atom("C1", CENTRE),
            *group(7, ["H1A", "H1B", "H1C"], [UC.fractionalize(tuple(p)) for p in hs]),
            atom("CU1", CENTRE + 2.2 * unit(-1, 0.3, 0.1))]


PLACED = [
    ("free", CH2 + [atom("CU1", CENTRE + 1.7 * T[2])], ["FREE C1 CU1"], -1),
    ("bind", [atom("C1", CENTRE), *group(23, ["H1A", "H1B"]), atom("C2", C2), atom("CU1", CENTRE + 3.2 * T[1])], ["BIND C1 CU1"], -1),
    ("conn", CH + [atom("CU1", CENTRE + 1.7 * T[3])], ["CONN 3 C1"], -1),
    ("x-row-ch3", on_x(33, ["H1A", "H1B", "H1C"]), ["FREE C2 O1"], -1),
    ("x-row-ch2", on_x(93, ["H1A", "H1B"]), ["FREE C2 O1"], -1),
    ("rotating", rotating(), ["FREE C1 CU1"], -1),
    ("bind-idealised", [atom("C1", CENTRE), *group(163, ["H1"]), atom("CU1", CENTRE + 2.9 * T[0])], ["BIND C1 CU1"], -1),
    ("conn-radius", CH2 + [atom("CU1", CENTRE + 1.7 * T[2])], ["CONN 8 0.4 CU1"], -1),
]


@pytest.mark.parametrize("name, atoms, controls, latt", [pytest.param(*c, id=c[0], marks=[] if k == 0 else [pytest.mark.slow])
                                                         for k, c in enumerate(PLACED)])
def test_the_hydrogen_atoms_are_placed_with_the_edited_table(tmp_path, name, atoms, controls, latt):
    placed_alike(tmp_path, atoms, controls, latt)


INVERSION = ["EQIV $1 -x, -y, -z"]
NEAR_ORIGIN = np.array([0.7, 0.0, 0.0])


def beside_its_image():
    """C2 bonded to its image through the origin, and to C1; C1 has a CH2 and C3."""
    c1 = NEAR_ORIGIN + 1.5 * unit(1, 1, 0)
    return [atom("C1", c1), *group(23, ["H1A", "H1B"]), atom("C2", NEAR_ORIGIN), atom("C3", c1 + 1.5 * unit(1, -1, 1))]


@pytest.mark.parametrize("control", [["FREE C1 C2_$1"], pytest.param(["FREE C2_$1 C1"], marks=pytest.mark.slow),
                                     pytest.param(["CONN 1 C2"], marks=pytest.mark.slow)])
def test_an_edit_of_one_row_against_shelxl(tmp_path, control):
    placed_alike(tmp_path, beside_its_image(), INVERSION + control, latt=1)


STOPS = [
    ("no-bond", [atom("C1", CENTRE), *group(33, ["H1A", "H1B", "H1C"]), atom("C2", C2), atom("C4", C4)], ["CONN 0 C1"]),
    ("no-bond-with-coordinates", [atom("C1", CENTRE), *group(137, ["H1A", "H1B", "H1C"], [(0.45, 0.52, 0.5)] * 3),
                                  atom("C2", C2), atom("C4", C4)], ["CONN 0 C1"]),
    ("too-many", CH2 + [atom("CU1", CENTRE + 1.7 * T[2])], ["BIND C1 C4"]),
    ("too-many-for-ch3", [atom("C1", CENTRE), *group(33, ["H1A", "H1B", "H1C"]), atom("C2", C2), atom("C4", C4),
                          atom("CU1", CENTRE + 2.8 * T[2])], ["BIND C1 CU1"]),
    ("one-left", CH2, ["FREE C1 C3"]),
]


@pytest.mark.parametrize("name, atoms, controls", [pytest.param(*c, id=c[0], marks=[] if k == 0 else [pytest.mark.slow])
                                                   for k, c in enumerate(STOPS)])
def test_an_edit_that_leaves_no_group_stops_with_the_words_of_shelxl(tmp_path, name, atoms, controls):
    stopped_alike(tmp_path, atoms, controls)


def test_ten_cycles_with_edits_of_every_group_agree_with_shelxl(tmp_path):
    """CH2 (FREE), CH (CONN), CH3 (FREE on X) and =CH (BIND) in one structure, 10 cycles: spec section 2."""
    rng = random.Random(5)
    lines, controls = [], ["FREE C1 CU1", "CONN 3 C5", "FREE C10 O1", "BIND C12 CU3"]

    def move(p, amount=0.02):
        return np.array(p) + [rng.gauss(0.0, amount) for _ in range(3)]

    def put(name, p, **kwargs):
        lines.append(atom(name, move(p), **kwargs))

    def fragment(origin):
        p = np.array(origin)
        return p, p + 1.5 * unit(1, 0, 0), p + 1.5 * unit(-0.37, 0.93, 0)

    p, n1, n2 = fragment((1.5, 2.0, 2.5))
    put("C1", p)
    lines += group(23, ["H1A", "H1B"])
    put("C2", n1), put("C3", n2), put("C4", n1 + 1.5 * unit(0.4, -0.4, 0.8))
    put("CU1", p + 2.05 * unit(-0.3, -0.4, 0.9))
    p, n1, n2 = fragment((8.0, 2.5, 3.0))
    put("C5", p)
    lines += group(13, ["H5"])
    put("C6", n1), put("C7", n2), put("C8", p + 1.52 * unit(-0.3, -0.4, 0.9))
    put("CU2", p + 2.1 * unit(-0.3, -0.4, -0.9))
    p, n1, n2 = fragment((2.0, 9.0, 3.0))
    put("C9", p)
    lines += group(33, ["H9A", "H9B", "H9C"])
    put("C10", n1), put("C11", n1 + 1.55 * unit(0.4, -0.4, 0.8)), put("O1", n1 + 1.3 * unit(0.4, -0.3, -0.9))
    p, n1, n2 = fragment((9.0, 9.5, 8.0))
    put("C12", p)
    lines += group(43, ["H12"])
    put("C13", n1), put("CU3", p + 2.7 * (n2 - p) / 1.5), put("C14", n1 + 1.5 * unit(0.5, -0.8, 0.2))
    hkl = data(text(lines, controls), noise=0.02)
    result = compare.compare(text(lines, controls, cycles=10), hkl, tmp_path, name="x", mem="2g")
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 80


# ------------------------------------------------------------------ the bonds that another group does not count
# SHELXL's table has a row for each atom: that the group of one atom does not count a bond (the further bond of a CH) leaves the row of
# the atom at its other end as it is (smtbx's table was pruned in both directions: takanawa stopped, or took another substituent of X)

FURTHER = 1.83      # A: further than the three bonds of the CH on C1 by more than 0.3


def ch_on_c1():
    """C1 with a CH and three carbon atoms."""
    return [atom("C1", CENTRE), *group(13, ["H1"]), atom("C2", CENTRE + 1.50 * T[0]), atom("C3", CENTRE + 1.51 * T[2]),
            atom("C5", CENTRE + 1.50 * T[3])]


def on_the_far_atom(mn, names):
    """The group on C9, X = C6, which the CH of C1 does not count."""
    x = CENTRE + FURTHER * T[1]
    return ch_on_c1() + [atom("C6", x), atom("C9", x + (1.70 if mn == 93 else 1.80) * unit(0.9, -0.1, 0.43)), *group(mn, names)]


def substituents_of_x(distance=1.84):
    """X = C6 with C1 the nearest of three substituents; the other two are not where a tetrahedron has them, so that the CH3 shows which
    is taken."""
    x = CENTRE + distance * T[1]
    back = -T[1]
    p = unit(*np.cross(back, [0.3, 0.2, 0.9]))
    q = np.cross(back, p)

    def at(angle, turn):
        a = math.radians(angle)
        return math.cos(a) * back + math.sin(a) * (math.cos(turn) * p + math.sin(turn) * q)

    return [atom("C6", x), atom("C9", x + 1.87 * at(109.5, 0.7)), *group(33, ["H9A", "H9B", "H9C"]),
            atom("C10", x + 1.86 * at(100.0, 3.14)), atom("C11", x + 1.88 * at(118.0, 4.69))]


def x_with_a_group_of_its_own():
    """X = C2 has an AFIX 163 that takes the bond to C9 only; C4 (1.90 A) is the only substituent of X for the CH3 on C9."""
    c2 = CENTRE
    return [atom("C9", c2 + 1.45 * T[0]), *group(33, ["H9A", "H9B", "H9C"]), atom("C2", c2), *group(163, ["H2"]),
            atom("C4", c2 + 1.90 * unit(-1, 0.6, -0.2))]


ROW_OF_ITS_OWN = [
    ("x-that-a-ch-drops", on_the_far_atom(33, ["H9A", "H9B", "H9C"]), []),
    ("x-of-a-planar-ch2", on_the_far_atom(93, ["H9A", "H9B"]), []),
    ("parent-that-a-ch-drops", ch_on_c1() + [atom("C9", CENTRE + FURTHER * T[1]), *group(33, ["H9A", "H9B", "H9C"])], []),
    ("x-of-its-own-group", x_with_a_group_of_its_own(), []),
    ("substituent-that-a-ch-drops", ch_on_c1() + substituents_of_x(), []),
    ("substituent-that-a-ch2-drops-after-free",
     [atom("C1", CENTRE), *group(23, ["H1A", "H1B"]), atom("C2", CENTRE + 1.50 * T[0]), atom("C3", CENTRE + 1.51 * T[2]),
      *substituents_of_x()], ["FREE C1 C3"]),
    ("x-after-free", [atom("C1", CENTRE), *group(23, ["H1A", "H1B"]), atom("C2", CENTRE + 1.50 * T[0]), atom("C3", CENTRE + 1.51 * T[2]),
                      atom("C6", CENTRE + 1.82 * T[1]), atom("C9", CENTRE + 1.82 * T[1] + 1.80 * unit(0.9, -0.1, 0.43)),
                      *group(33, ["H9A", "H9B", "H9C"])], ["FREE C1 C3"]),
]


@pytest.mark.parametrize("name, atoms, controls", [pytest.param(*c, id=c[0], marks=[] if k == 0 else [pytest.mark.slow])
                                                   for k, c in enumerate(ROW_OF_ITS_OWN)])
def test_a_bond_that_one_group_does_not_count_stays_in_the_other_row(tmp_path, name, atoms, controls):
    placed_alike(tmp_path, atoms, controls)


@pytest.mark.slow
def test_ten_cycles_with_bonds_that_another_group_does_not_count(tmp_path):
    """The X of a CH3 and of a =CH2 that a CH does not count, a CH3 whose parent a CH drops and one whose X drops the substituent with a
    group of its own: 10 cycles (P-1), spec section 2."""
    rng = random.Random(5)
    lines = []

    def move(p, amount=0.008):
        return np.array(p) + [rng.gauss(0.0, amount) for _ in range(3)]

    def put(name, p):
        lines.append(atom(name, move(p)))

    def ch(name, c, far, far_name):
        put(name, c)
        lines.extend(group(13, ["H" + name[1:]]))
        for k, (number, d, i) in enumerate(((2, 1.50, 0), (3, 1.51, 2), (5, 1.50, 3))):
            put("%s%d" % (name[:1], int(name[1:]) + number - 1), c + d * T[i])
        put(far_name, c + far * T[1])

    c = np.array((2.0, 2.0, 2.0))
    ch("C1", c, 1.95, "C40")
    put("C9", c + 1.95 * T[1] + 1.80 * unit(0.9, -0.1, 0.43))
    lines.extend(group(33, ["H9A", "H9B", "H9C"]))
    c = np.array((9.0, 2.5, 3.0))
    ch("C11", c, 1.95, "C19")
    lines.extend(group(33, ["H19A", "H19B", "H19C"]))
    c = np.array((3.0, 9.0, 3.5))
    ch("C21", c, 1.95, "C41")
    put("C29", c + 1.95 * T[1] + 1.70 * unit(0.9, -0.1, 0.43))
    lines.extend(group(93, ["H29A", "H29B"]))
    x = np.array((9.5, 9.5, 8.5))
    put("C31", x + 1.45 * T[0])
    lines.extend(group(33, ["H31A", "H31B", "H31C"]))
    put("C32", x)
    lines.extend(group(163, ["H32"]))
    put("C34", x + 1.90 * unit(-1, 0.6, -0.2))
    hkl = data(text(lines, latt=1), noise=0.02)
    result = compare.compare(text(lines, latt=1, cycles=10), hkl, tmp_path, name="x", mem="2g")
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 80


# ------------------------------------------------------------------ groups that turn about a bond (AFIX 7, 8 and 137)

APART = CENTRE + np.array([-3.6, -2.4, -3.1])        # (not on an inversion centre of P-1)


def turned(centre, x, phase, d=0.96):
    """Three hydrogen atoms tetrahedral on the atom at `centre` bonded to `x`, turned by `phase` about that bond."""
    axis = unit(*(x - centre))
    p = unit(*np.cross(axis, [0.3, 0.2, 0.9]))
    q = np.cross(axis, p)
    c = math.cos(math.radians(109.5))
    s = math.sin(math.radians(109.5))
    return [centre + d * (c * axis + s * (math.cos(a) * p + math.sin(a) * q)) for a in (phase, phase + 2.0944, phase + 4.1888)]


def turning(mn, centre, x, phase, d=0.96, names=("H1A", "H1B", "H1C")):
    return group(mn, list(names), [UC.fractionalize(tuple(p)) for p in turned(centre, x, phase, d)])


def agree(tmp_path, atoms, truth, controls=(), cycles=20, noise=0.01, solver="L.S."):
    """spec section 2 after `cycles`, P-1, with data of `truth` (the atoms turned to another angle)."""
    hkl = data(text(truth, controls, latt=1, disp=DISP), noise=noise)
    ins = text(atoms, controls, latt=1, cycles=cycles, disp=DISP).replace("\nL.S. ", "\n%s " % solver)
    result = compare.compare(ins, hkl, tmp_path, name="x", mem="2g")
    assert not result.failures, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 20


def of_parts(mn, phase):
    """C1 (PART 1) with a group, bonded to C2 (PART 2) by `BIND 1 2` only."""
    c2 = APART + 1.5 * T[0]
    return ["PART 2", atom("C2", c2), atom("C3", c2 + 1.5 * unit(1, -1, 0)), atom("C4", c2 + 1.5 * unit(-0.2, 0.9, 1.0)), "PART 0",
            "PART 1", atom("C1", APART), *turning(mn, APART, c2, phase), "PART 0"]


@pytest.mark.parametrize("mn", [7, pytest.param(8, marks=pytest.mark.slow)])
def test_a_bind_of_parts_gives_the_bond_that_a_group_turns_about(tmp_path, mn):
    agree(tmp_path, of_parts(mn, 0.3), of_parts(mn, 0.31), ["BIND 1 2"])


def lone(mn, phase, x, d=0.96):
    """C1 with a group turning about its bond to C2 (at `x` from C1), and Cu1 (near C1 where C2 is bonded to it, out of reach where not)."""
    cu = 2.2 if np.linalg.norm(x) < 2.0 else 3.2
    return [atom("C2", APART + x), atom("C3", APART + x + 1.5 * unit(1, -1, 0)), atom("C1", APART),
            *turning(mn, APART, APART + x, phase, d), atom("CU1", APART + cu * unit(-1, 0.3, 0.1))]


@pytest.mark.parametrize("mn, x, controls", [
    (7, 1.48 * T[0], ["CONN 0 C1", "MORE 3"]),
    pytest.param(8, 1.48 * T[0], ["CONN 0 C1", "MORE 3"], marks=pytest.mark.slow),
    pytest.param(7, 3.5 * T[0], ["MORE 3"], marks=pytest.mark.slow),       # (no bond without any edit)
    pytest.param(8, 3.5 * T[0], ["MORE 3"], marks=pytest.mark.slow),
])
def test_a_group_on_a_parent_without_a_bond_is_not_turned(tmp_path, mn, x, controls):
    """SHELXL does not turn the group, counts its torsion angle all the same and refines the distance of AFIX 8."""
    atoms, truth = lone(mn, 0.3, x, d=0.93), lone(mn, 0.9, x, d=1.0)
    agree(tmp_path, atoms, truth, controls, cycles=8)


@pytest.mark.slow
def test_a_group_that_is_not_turned_is_refined_with_cgls_as_shelxl_refines_it(tmp_path):
    atoms, truth = lone(8, 0.3, 1.48 * T[0], d=0.93), lone(8, 0.9, 1.48 * T[0], d=1.0)
    agree(tmp_path, atoms, truth, ["CONN 0 C1"], cycles=30, solver="CGLS")


@pytest.mark.slow
def test_the_torsion_angle_that_nothing_moves_is_listed_as_shelxl_lists_it(tmp_path):
    atoms = lone(8, 0.3, 1.48 * T[0])
    controls = ["CONN 0 C1", "MORE 3"]
    r = run_both(tmp_path, text(atoms, controls, latt=1, cycles=6, disp=DISP),
                 data(text(lone(8, 0.9, 1.48 * T[0], d=1.0), controls, latt=1, disp=DISP), noise=0.01))

    def rows(program):
        return [" ".join(line.split()) for line in r[program]["lst"].splitlines() if " tors H1A" in line]

    assert rows("shelxl") == rows("takanawa") == ["14 0.00000 9.99999 0.000 tors H1A"] * 6

    def distances(program):
        """(value, esd) of the row of the distance of AFIX 8 in each cycle."""
        return [(float(w[1]), float(w[2])) for w in (line.split() for line in r[program]["lst"].splitlines())
                if len(w) == 6 and w[-2:] == ["dist", "H1A"]]

    # (the shift of the first cycle is three quarters of takanawa's, for a group that is turned too: SHELXL does so for `dist`)
    a, b = distances("shelxl"), distances("takanawa")
    assert len(a) == len(b) == 6 and a[0][1] == b[0][1]
    assert abs(a[-1][0] - b[-1][0]) <= 2e-4 and abs(a[-1][1] - b[-1][1]) <= 1e-4


def lost_by_the_parent(mn, phase):
    """The CH of C1 does not count C9, the parent of a group that turns about its bond to C1."""
    c9 = APART + 1.83 * T[1]
    return [atom("C1", APART), *group(13, ["H1"]), atom("C2", APART + 1.50 * T[0]), atom("C9", c9),
            *turning(mn, c9, APART, phase, names=("H9A", "H9B", "H9C")), atom("C3", APART + 1.51 * T[2]), atom("C5", APART + 1.50 * T[3])]


@pytest.mark.parametrize("mn", [pytest.param(7, marks=pytest.mark.slow), pytest.param(8, marks=pytest.mark.slow)])
def test_a_turning_group_keeps_the_bond_that_the_group_of_the_other_atom_does_not_count(tmp_path, mn):
    agree(tmp_path, lost_by_the_parent(mn, 0.3), lost_by_the_parent(mn, 0.33))


def lost_further(mn, phase):
    """As `lost_by_the_parent`, with C8 at 1.50 A from C9: the group turns about that bond, and the one lost is further."""
    c9 = APART + 1.83 * T[1]
    c8 = c9 + 1.50 * unit(1, 1, 1)
    return [atom("C1", APART), *group(13, ["H1"]), atom("C2", APART + 1.50 * T[0]), atom("C9", c9),
            *turning(mn, c9, c8, phase, names=("H9A", "H9B", "H9C")), atom("C3", APART + 1.51 * T[2]), atom("C5", APART + 1.50 * T[3]),
            atom("C8", c8), atom("C10", c8 + 1.5 * unit(1, 0, -0.3))]


@pytest.mark.parametrize("mn", [pytest.param(7, marks=pytest.mark.slow), pytest.param(8, marks=pytest.mark.slow)])
def test_a_further_bond_that_the_group_of_the_other_atom_does_not_count_changes_nothing(tmp_path, mn):
    agree(tmp_path, lost_further(mn, 0.3), lost_further(mn, 0.33))


def free_hydrogen(form, phase):
    """C1 with AFIX 7, bonded to a free H atom (its coordinates and U fixed) and to what `form` says."""
    x = APART + 1.50 * T[0]
    h4 = UC.fractionalize(tuple(APART + 1.0 * T[1]))
    atoms = [atom("C1", APART), *turning(7, APART, x, phase), "H4   2 %.6f %.6f %.6f 11.0 10.05" % tuple(v + 10 for v in h4)]
    if form == "C and H":
        return [atom("C2", x), atom("C3", x + 1.5 * unit(1, -1, 0)), *atoms]
    if form == "F and H":
        atoms.append(atom("F1", APART + 1.33 * T[2]))
    return atoms + [atom("C2", APART + 4.0 * T[2]), atom("C3", APART + 4.0 * T[2] + 1.5 * unit(1, -1, 0))]


@pytest.mark.parametrize("form", ["H only", pytest.param("C and H", marks=pytest.mark.slow),
                                  pytest.param("F and H", marks=pytest.mark.slow)])
def test_a_hydrogen_atom_is_never_turned_about(tmp_path, form):
    """SHELXL turns about C1-C2 beside the free H atom, and does not turn where there is no atom but H and F."""
    agree(tmp_path, free_hydrogen(form, 0.3), free_hydrogen(form, 0.33), ["MORE 3"], cycles=8)


# ------------------------------------------------------------------ the bonds of a BH, and two bonds of one length


@pytest.mark.slow
def test_the_five_bonds_of_a_bh_stay_where_another_group_does_not_count_one(tmp_path):
    """(B as a carbon atom: AFIX 153 and five neighbours, one the parent of a CH that does not count the bond.)"""
    c7 = CENTRE + 1.95 * unit(0.1, 0.2, 1.0)
    around = [atom("C%d" % (k + 2), CENTRE + 1.55 * unit(*v)) for k, v in enumerate(
        [(1, 0, 0), (-0.5, 0.87, 0), (-0.5, -0.87, 0), (0.6, 0.2, -0.77)])]
    atoms = [atom("C1", CENTRE), *group(153, ["H1"]), *around, atom("C7", c7), *group(13, ["H7"]),
             atom("C8", c7 + 1.50 * unit(1, 0.2, 0.3)), atom("C9", c7 + 1.51 * unit(-1, 0.3, 0.3)),
             atom("C10", c7 + 1.50 * unit(0.1, -1, 0.5))]
    placed_alike(tmp_path, atoms, [])


# (C2 and C3, and their substituents C4 and C5, are mirror images in the plane y = 1/2: the two bonds of C1 are as long)
TIED = {"C2": "0.5 0.56425 0.57085", "C3": "0.5 0.43575 0.57085", "C4": "0.5 0.61565 0.66531", "C5": "0.5 0.38435 0.66531"}


@pytest.mark.parametrize("order", [("C2", "C3"), pytest.param(("C3", "C2"), marks=pytest.mark.slow)])
def test_a_ch2_between_two_bonds_of_one_length_is_on_one_of_them(tmp_path, order):
    """Which of the two SHELXL takes rests on the last places of its numbers: takanawa's H atoms are SHELXL's or their mirror images."""
    atoms = ["C1 1 0.5 0.5 0.5 11 0.05", "AFIX 93", "H1A 2 0 0 0 11 -1.2", "H1B 2 0 0 0 11 -1.2", "AFIX 0",
             *("%s 1 %s 11 0.05" % (name, TIED[name]) for name in (*order, "C4", "C5"))]
    ins = "\n".join(["TITL tied", "CELL 0.71073 14.63 19.455 10.586 90 90 90", "ZERR 1 0.001 0.001 0.001 0 0 0", "LATT -1",
                     "SFAC C H", "UNIT 20 8", "L.S. 0", "WGHT 0.1", "FVAR 1.0", *atoms, "HKLF 4", "END", ""])
    r = run_both(tmp_path, ins, data("\n".join(line for line in ins.splitlines() if not line.startswith(("AFIX", "H1")))))
    assert not messages(r, "shelxl") and not messages(r, "takanawa"), (r["shelxl"]["stars"], r["takanawa"]["stars"])
    sites = {p: [va[:3] for _, rows in groups(r[p]["res"]) for _, _, va, _ in rows] for p in r}
    assert len(sites["shelxl"]) == len(sites["takanawa"]) == 2

    def alike(a, b):
        return all(min(max(abs(x - y) for x, y in zip(p, q)) for q in b) < 2e-5 for p in a)

    mirrored = [(x, 1.0 - y, z) for x, y, z in sites["shelxl"]]
    assert alike(sites["takanawa"], sites["shelxl"]) or alike(sites["takanawa"], mirrored), sites


def with_two_substituents(mn, coordinates=None):
    """C1 with a CH3 and X = C2, whose substituents are C3 (1.35 A) and O1 (1.5 A), opposite about the C1-C2 bond."""
    c2 = APART + 1.5 * T[0]
    axis = unit(*(APART - c2))
    p = unit(*np.cross(axis, [0.3, 0.2, 0.9]))
    q = np.cross(axis, p)
    c3, o1 = [math.cos(math.radians(109.5)) * axis + math.sin(math.radians(109.5)) * (math.cos(a) * p + math.sin(a) * q)
              for a in (0.2, 0.2 + math.pi)]
    return [atom("C1", APART), *group(mn, ["H1A", "H1B", "H1C"], coordinates), atom("C2", c2), atom("C3", c2 + 1.35 * c3),
            atom("O1", c2 + 1.5 * o1)]


@pytest.mark.slow
def test_the_hydrogen_atom_1_of_a_hfix_137_is_told_from_the_row_of_x(tmp_path):
    """FREE takes C3 from X only: the atom that H1 is measured from is then O1.  (The parent's row is not edited.)"""
    c2 = APART + 1.5 * T[0]
    truth = with_two_substituents(137, [UC.fractionalize(tuple(p)) for p in turned(APART, c2, 1.0)])
    agree(tmp_path, with_two_substituents(137), truth, ["FREE C2 C3"], cycles=10, noise=0.012)


TWOFOLD = ["SYMM -x, y, -z"]
ON_AXIS = np.array([0.0, 3.5, 0.0])
TWOFOLD_EQIV = ["EQIV $1 -x, y, -z"]


def on_a_two_fold_axis():
    """C1 on a two-fold axis: C2 and its image, and Cu1 and its image (1.65 A: it counts)."""
    c2 = ON_AXIS + 1.5 * unit(0.8, 0.55, 0.25)
    return ([atom("C1", ON_AXIS).replace("11.0", "10.5"), "AFIX 23", "H1A  2 0 0 0 10.5 -1.2", "H1B  2 0 0 0 10.5 -1.2", "AFIX 0",
             atom("C2", c2), atom("C3", c2 + 1.5 * unit(0.6, -0.3, 0.7)), atom("CU1", ON_AXIS + 1.65 * unit(0.3, -0.7, -0.64))])


def both_on_the_axis(tmp_path, controls):
    ins = text(on_a_two_fold_axis(), TWOFOLD_EQIV + controls, symm=TWOFOLD)
    return run_both(tmp_path, ins, data(text(heavy_only(on_a_two_fold_axis()), symm=TWOFOLD)))


@pytest.mark.parametrize("controls", [["FREE C1 CU1", "FREE C1 CU1_$1"], pytest.param(["CONN 2 C1"], marks=pytest.mark.slow)])
def test_a_ch2_on_a_special_position_with_free_is_placed_as_shelxl_places_it(tmp_path, controls):
    r = both_on_the_axis(tmp_path, controls)
    assert not messages(r, "shelxl") and not messages(r, "takanawa")
    # (the two bonds to C2 are exactly as long: which H is H1A and which H1B is a tie)
    sites = [np.array([UC.orthogonalize(va[:3]) for _, atoms in groups(r[p]["res"]) for _, _, va, _ in atoms]) for p in r]
    assert all(min(np.linalg.norm(a - b) for b in sites[1]) < 1e-3 for a in sites[0]) and len(sites[0]) == 2


@pytest.mark.slow
def test_a_free_of_one_of_the_two_bonds_of_a_special_position_stops_the_ch2(tmp_path):
    r = both_on_the_axis(tmp_path, ["FREE C1 CU1"])

    def names(program):
        return [sorted(line.split()) for line in messages(r, program)]

    assert names("shelxl") and names("shelxl") == names("takanawa")


def with_fluorine(form, phase):
    """C1 with three H atoms (AFIX 7) or three F atoms (the same), a freed Cu1, and what else `form` says."""
    x = APART + 1.50 * T[0]
    rest = [atom("CU1", APART + 2.2 * unit(-1, 0.3, 0.1))]
    if form == "F of the group":
        f = [atom("F%d" % (k + 1), p) for k, p in enumerate(turned(APART, x, phase, d=1.33))]
        return [atom("C2", x), atom("C3", x + 1.5 * unit(1, -1, 0)), atom("C1", APART), "AFIX 7", *f, "AFIX 0", *rest]
    rest.append(atom("F1", APART + 1.33 * T[1]))
    if form == "F only":
        return [atom("C1", APART), *turning(7, APART, x, phase), *rest, atom("C2", APART + 4.0 * T[2])]
    return [atom("C2", x), atom("C3", x + 1.5 * unit(1, -1, 0)), atom("C1", APART), *turning(7, APART, x, phase), *rest]


@pytest.mark.parametrize("form", ["F nearer", pytest.param("F only", marks=pytest.mark.slow),
                                  pytest.param("F of the group", marks=pytest.mark.slow)])
def test_a_fluorine_atom_is_never_turned_about(tmp_path, form):
    """SHELXL turns about C1-C2 although F is nearer, and does not turn where F is the only atom."""
    agree(tmp_path, with_fluorine(form, 0.3), with_fluorine(form, 0.33), ["FREE C1 CU1", "MORE 3"])


def two_halves(phase):
    """A methyl on C1 in two halves (PART 1 and PART 2), each an AFIX 7 of its own."""
    x = APART + 1.50 * T[0]
    first, second = [[line.replace(" 11.0 -1.2", " 10.5 -1.5") for line in turning(7, APART, x, phase + shift, names=names)]
                     for shift, names in ((0.0, ("H1A", "H1B", "H1C")), (1.05, ("H1D", "H1E", "H1F")))]
    return [atom("C2", x), atom("C3", x + 1.5 * unit(1, -1, 0)), atom("C1", APART), "PART 1", *first, "PART 2", *second, "PART 0"]


def test_the_second_half_of_a_methyl_is_on_the_carbon_of_the_first(tmp_path):
    """All of spec section 2 but the number of parameters, of which SHELXL counts one less for a second AFIX 7 group of one parent
    (docs/findings/cif-inputs.md, 2.1)."""
    hkl = data(text(two_halves(0.33), latt=1, disp=DISP), noise=0.01)
    result = compare.compare(text(two_halves(0.3), latt=1, cycles=8, disp=DISP), hkl, tmp_path, name="x", mem="2g")
    assert [(row.item, row.takanawa - row.shelxl) for row in result.failures] == [("parameters", 1)], compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > 20


def test_a_group_of_f_atoms_beside_a_free_h_atom_is_not_turned(tmp_path):
    """CHF3 written as AFIX 7."""
    x = APART + 0.98 * T[0]
    f = [atom("F%d" % (k + 1), p) for k, p in enumerate(turned(APART, x, 0.3, d=1.33))]
    h4 = "H4   2 %.6f %.6f %.6f 11.0 10.05" % tuple(v + 10 for v in UC.fractionalize(tuple(x)))
    atoms = [atom("C1", APART), "AFIX 7", *f, "AFIX 0", h4, atom("C2", APART + 4.0 * T[2]),
             atom("C3", APART + 4.0 * T[2] + 1.5 * unit(1, -1, 0))]
    agree(tmp_path, atoms, atoms, ["MORE 3"], cycles=8)
