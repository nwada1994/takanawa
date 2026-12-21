"""The forms of two deposited .res files (CCDC 2530724 and 2530726) that takanawa did not take, against shelxl (docs/findings/cif-inputs.md).

The inputs are made up (a few atoms, the data of the model with noise); the deposited data are not used.

A  SHEL with its two limits in either order, and the stop `NO REFLECTION DATA` where SHEL, OMIT or the absences leave no reflection
B  ISOR on atoms at special positions: an isotropic atom (no row) in any PART, an anisotropic atom on a two-fold axis in any PART
C  SWAT with SAME, free variables of the occupancies (PART) and AFIX 13 with AFIX 33
D  riding hydrogen atoms in PART n on a parent in PART 0 that bonds to the atoms of two PARTs: only the bonds to the atoms of PART 0 and
   PART n count, the text of BAD AFIX names all the bonds, and the form that SHELXL takes and takanawa does not check is refused

The first test of each kind runs by default; the others are `slow`.
"""

import math
import random
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import uctbx
from cctbx.array_family import flex

from takanawa.dev import compare, shelxl
from takanawa.shelx import build

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_stop_read as stop                                       # noqa: E402

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

# ------------------------------------------------------------------ made-up inputs

CELL = (10.0, 11.0, 12.0, 90.0, 95.0, 90.0)
UC = uctbx.unit_cell(CELL)
OSF = 1.0315


def nerf(a, b, c, length, angle, torsion):
    """The atom d bonded to c: |cd| = length, angle(b, c, d), torsion(a, b, c, d), in degrees."""
    a, b, c = map(np.array, (a, b, c))
    bc = (c - b) / np.linalg.norm(c - b)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    th, ph = math.radians(180 - angle), math.radians(torsion)
    d = np.array([length * math.cos(th), length * math.sin(th) * math.cos(ph), length * math.sin(th) * math.sin(ph)])
    return c + d[0] * bc + d[1] * m + d[2] * n


def frac(p, uc=UC):
    return uc.fractionalize(tuple(float(x) for x in p))


def aniso(rng, base):
    u = [base * (1 + 0.3 * rng.random()) for _ in range(3)]
    return [u[0], u[1], u[2], 0.003 * (rng.random() - .5), 0.004 * (rng.random() - .5), 0.003 * (rng.random() - .5)]


def atom_line(name, sfac, f, sof, u):
    """A line of an atom with U11 U22 U33 U23 U13 U12 (six numbers) or Uiso (one number)."""
    numbers = " ".join("%.4f" % x for x in u)
    if len(u) == 1:
        return "%-5s %d %9.5f %9.5f %9.5f %s %s" % (name, sfac, *f, sof, numbers)
    return "%-5s %d %9.5f %9.5f %9.5f %s %s =\n    %s" % (name, sfac, *f, sof, "%.4f %.4f" % tuple(u[:2]), " ".join("%.4f" % x for x in u[2:]))


def header(extra=(), cell=CELL, symmetry=("LATT 1",), unit="UNIT 14 20 2 2", cycles=0, fvar="FVAR %.5f 0.6" % OSF):
    return ["TITL cif", "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % cell, "ZERR 2 0.001 0.001 0.001 0 0.01 0", *symmetry,
            "SFAC C H N O", "DISP $C 0.0033 0.0016 0", "DISP $H 0 0 0", "DISP $N 0.0061 0.0033 0", "DISP $O 0.0106 0.0060 0",
            unit, *extra, "L.S. %d" % cycles, "WGHT 0.1 0", fvar]


def hydrogens(names, sof, m=23):
    return ["AFIX %d" % m] + ["%-5s 2 0 0 0 %s -1.2" % (n, sof) for n in names] + ["AFIX 0"]


def model_data(ins, d_min=0.8, seed=1, noise=0.03):
    """The data of the model of `ins` (without hydrogen atoms and instructions that build does not need), with noise."""
    kept = [line for line in ins.split("\n")
            if not re.match(r"(?i)(AFIX|HFIX|SAME|DFIX|DANG|SADI|FLAT|SIMU|ISOR|RIGU|DELU|SWAT|BIND|FREE|CONN|SHEL)\b", line)
            and not re.match(r"H\w*\s+2\s", line)]
    xs = build.build("\n".join(kept)).xray_structure
    i = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc().as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    data, sigmas = flex.double(), flex.double()
    for v in i.data():
        s = noise * k * v + 2.0
        data.append(k * v + rng.gauss(0.0, s))
        sigmas.append(s)
    lines = []
    for (h, kk, l), value, sigma in zip(i.indices(), data, sigmas):
        lines.append("%4d%4d%4d%8.2f%8.2f" % (h, kk, l, value, sigma))
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


def with_solvent(hkl, g=0.5, u=3.0):
    """The data with the solvent term of SWAT: the intensities times A(s)^2."""
    rows = []
    for line in hkl.splitlines():
        h, k, l = (int(line[x:x + 4]) for x in (0, 4, 8))
        if not (h or k or l):
            rows.append(line)
            continue
        a = 1 - g * math.exp(-8 * math.pi ** 2 * u * UC.d_star_sq((h, k, l)) / 4)
        rows.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, float(line[12:20]) * a * a, float(line[20:28])))
    return "\n".join(rows) + "\n"


def chain(variant="two", parts=(1, 2), order="ab", extra=(), cycles=0, swat=None, same=False, methyl=False, d4b=1.52):
    """A chain C0 - C1 - C2 - C3 with the CH2 groups of C1, C2 and C3 (AFIX 23, H without coordinates), C3 in PART 0 and its two
    neighbours C4A (PART a) and C4B (PART b), each followed by a C5.
    `variant`: 'two' H groups of C3 in PART a and PART b; 'one' in PART a only; 'part0' in PART 0 (C3 bonds to atoms of two PARTs);
    'hfix' the same made by HFIX 23; 'bad3' PART a and a third neighbour CX in PART 0 (the group of C3 has three bonds);
    'plain' no PART at all and only the first of the two neighbours.
    `d4b`: the distance C3 - C4B; `swat`: a SWAT line; `same`: SAME of the two C4 C5 pairs; `methyl`: a CH (AFIX 13) at the origin of a separate group with a methyl (AFIX 33)."""
    rng = random.Random(7)
    p1 = np.array([2.0, 3.0, 4.0])
    p2 = p1 + np.array([1.52, 0, 0])
    p3 = p2 + 1.52 * np.array([math.cos(math.radians(68)), math.sin(math.radians(68)), 0])
    c4a, c4b = nerf(p1, p2, p3, 1.52, 112, 180), nerf(p1, p2, p3, d4b, 112, -65)
    c5a, c5b = nerf(p2, p3, c4a, 1.52, 112, 180), nerf(p2, p3, c4b, 1.52, 112, 170)
    c0 = nerf(p3, p2, p1, 1.52, 112, 180)
    lines = header([swat] if swat else [], cycles=cycles)
    if variant == "hfix":
        lines.insert(lines.index("UNIT 14 20 2 2") + 1, "HFIX 23 C3")
    if swat:
        lines.remove(swat)
        lines.insert(lines.index("FVAR %.5f 0.6" % OSF), swat)

    def atom(name, p, sof, base=0.04):
        return atom_line(name, 1, frac(p), sof, aniso(rng, base))

    pa, pb = parts
    sa, sb = ("21.0", "-21.0") if pa and pb else ("11.0", "11.0")
    lines += [atom("C0", c0, "11.0"), atom("C1", p1, "11.0"), *hydrogens(["H1A", "H1B"], "11.0"),
              atom("C2", p2, "11.0"), *hydrogens(["H2A", "H2B"], "11.0"), atom("C3", p3, "11.0")]
    if variant == "two":
        lines += ["PART %d" % pa, *hydrogens(["H3A", "H3B"], sa), "PART %d" % pb, *hydrogens(["H3C", "H3D"], sb), "PART 0"]
    elif variant == "part0":
        lines += hydrogens(["H3A", "H3B"], "11.0")
    elif variant == "bad3":
        lines += ["PART %d" % pa, *hydrogens(["H3A", "H3B"], sa), "PART 0",
                  atom("CX", nerf(p1, p2, p3, 1.52, 112, 60), "11.0")]
    elif variant == "one":
        lines += ["PART %d" % pa, *hydrogens(["H3A", "H3B"], sa), "PART 0"]
    elif variant == "plain":
        lines += hydrogens(["H3A", "H3B"], "11.0")
    first = ["PART %d" % pa, atom("C4A", c4a, sa), *hydrogens(["H4A", "H4B"], sa), atom("C5A", c5a, sa)]
    second = ["PART %d" % pb] + (["SAME 0.02 0.04 C4A C5A"] if same else []) + [
        atom("C4B", c4b, sb), *hydrogens(["H4C", "H4D"], sb), atom("C5B", c5b, sb)]
    if variant == "plain":
        first, second = ["PART 0", atom("C4A", c4a, "11.0"), *hydrogens(["H4A", "H4B"], "11.0"), atom("C5A", c5a, "11.0")], []
    lines += (first + second) if order == "ab" else (second + first)
    lines.append("PART 0")
    if methyl:
        # a CH (AFIX 13) with three carbon neighbours, one of which carries a methyl group (AFIX 33)
        o = np.array([7.0, 3.0, 9.0])
        t = [np.array(v) / math.sqrt(3) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1))]
        ca, cb, cc = (o + 1.53 * v for v in t)
        lines += [atom("C6", o, "11.0"), *hydrogens(["H6"], "11.0", 13), atom("C7", ca, "11.0"), atom("C8", cb, "11.0"),
                  atom("C9", cc, "11.0"), atom("C10", nerf(cb, o, ca, 1.53, 109.5, 60), "11.0"),
                  *hydrogens(["H10A", "H10B", "H10C"], "11.0", 33)]
    lines += [*extra, "HKLF 4", "END", ""]
    return "\n".join(lines)


def chain_with_extra(*lines, **kwargs):
    """`chain` with `lines` before the L.S. line (instructions such as SHEL)."""
    text = chain(**kwargs)
    return text.replace("L.S. %d" % kwargs.get("cycles", 0), "\n".join(lines) + "\nL.S. %d" % kwargs.get("cycles", 0), 1)


# the sites of the atoms at special positions: a two-fold axis along y (C2), a mirror and an inversion centre
SPECIAL_CELL = (12.0, 11.0, 10.0, 90.0, 105.0, 90.0)
CENTRES = ((0, 0, 0), (.5, 0, 0), (0, .5, 0), (0, 0, .5), (.5, .5, 0), (.5, 0, .5), (0, .5, .5), (.5, .5, .5))
SPECIAL = {         # the lines of the symmetry and the site of the k-th atom (with its y)
    "axis": (("LATT -1", "SYMM -X,Y,-Z"), lambda y, k: (0.0, y, 0.0)),
    "mirror": (("LATT -1", "SYMM X,-Y,Z"), lambda y, k: (y, 0.0, 0.5 - y / 2)),
    "centre": (("LATT 1",), lambda y, k: CENTRES[k]),
}
# name: (PART, sof, anisotropic, y)
SPECIAL_ATOMS = {
    "O3W": ("PART 7", "10.25", False, 0.10), "O4W": ("PART 7", "10.25", True, 0.20), "O5W": ("PART 1", "10.25", True, 0.30),
    "O6W": ("PART 0", "10.5", True, 0.42), "O7W": ("PART 0", "10.5", False, 0.52), "O8W": ("PART 1", "10.25", False, 0.62),
    "O9W": ("PART 2", "10.25", False, 0.72), "OAW": ("PART 2", "10.25", True, 0.82), "OBW": ("PART 3", "10.25", True, 0.92),
    "OCW": ("PART 3", "10.25", False, 0.07),
}


def special(kind, isor, atoms, cycles=0):
    """Four atoms of a general position and the `atoms` at special positions (`kind`), with the ISOR lines `isor`."""
    rng = random.Random(3)
    symmetry, site = SPECIAL[kind]
    lines = header(isor, SPECIAL_CELL, symmetry, "UNIT 8 0 2 4", cycles, "FVAR 1.0315 0.6")
    for name, f in (("C1", (0.21, 0.11, 0.25)), ("C2", (0.33, 0.21, 0.31)), ("N1", (0.15, 0.41, 0.44)), ("C3", (0.42, 0.37, 0.12))):
        lines.append(atom_line(name, 3 if name[0] == "N" else 1, f, "11.0", aniso(rng, 0.04)))
    for k, name in enumerate(atoms):
        part, sof, anisotropic, y = SPECIAL_ATOMS[name]
        f = site(y, k)
        lines += [part, atom_line(name, 4, f, sof, [0.045, 0.050, 0.041, 0.0, 0.012, 0.0] if anisotropic else [0.04 + 0.01 * (int(100 * y) % 7)]),
                  "PART 0"]
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines)



# ------------------------------------------------------------------ the comparison

POLAR = re.compile(r"^\S+ [xyz]( su)?$")


def agrees(ins, hkl, tmp_path, polar=0, many=30):
    """The comparison of takanawa with shelxl on the input: nothing out of the criteria of spec section 2 (`polar`: so many items of the
    coordinate along the polar axis and its su, which differ as they do without the option, I-9)."""
    result = compare.compare(ins, hkl, tmp_path, name="x", mem="2g")
    failures = [row for row in result.failures if not (polar and POLAR.match(row.item))]
    assert not failures, compare.format_comparison(result)
    assert len([row for row in result.failures if POLAR.match(row.item)]) <= polar, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > many
    return result


def row(result, item):
    return next(r for r in result.rows if r.item == item)


# ------------------------------------------------------------------ A: SHEL

def test_shel_limits_in_either_order_agree_with_shelxl(tmp_path):
    """`SHEL 0.9 999` is `SHEL 999 0.9` (shelxl takes the larger number as the limit of the low resolution)."""
    ins = chain_with_extra("SHEL 1.0 999")
    result = agrees(ins, model_data(chain()), tmp_path)
    n = row(result, "reflections")
    assert n.shelxl == n.takanawa


@pytest.mark.slow
@pytest.mark.parametrize("line", ["SHEL 999 1.0", "SHEL 3.0 1.5", "SHEL 1.5 3.0"])
def test_other_shel_limits_agree_with_shelxl(line, tmp_path):
    ins = chain_with_extra(line)
    result = agrees(ins, model_data(chain()), tmp_path)
    assert row(result, "reflections").shelxl == row(result, "reflections").takanawa


# the data of a few reflections: SHEL, OMIT and the absences take them all
THREE = "   1   0   0  100.00   5.00   1\n   0   1   0   90.00   5.00   1\n   2   1   0  500.00   9.00   1\n" + stop.ZERO_HKL
NO_REFLECTION = [
    pytest.param("shel-high-first", stop.ins(before="SHEL 0.5 0.4\n"), THREE),
    pytest.param("shel-low-first", stop.ins(before="SHEL 0.4 0.5\n"), THREE, marks=pytest.mark.slow),
    pytest.param("omit-2theta", stop.ins(before="OMIT 0 1\n"), THREE, marks=pytest.mark.slow),
    pytest.param("omit-hkl", stop.ins(before="OMIT 1 0 0\n"), stop.ONE_HKL, marks=pytest.mark.slow),
    pytest.param("absences", stop.ins(head=stop.HEAD.replace("LATT 1", "LATT 2")), THREE.replace("   2   1   0", "   0   0   1"),
                 marks=pytest.mark.slow),
]


@pytest.mark.parametrize("name,text,hkl", NO_REFLECTION)
def test_no_reflection_left_stops_as_shelxl_does(name, text, hkl, tmp_path):
    """Where the limits or OMIT or the absences leave no reflection, the run stops with the line of an empty file, name.fcf as it was."""
    r = stop.run_both(tmp_path, text, hkl)
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"] == ["** NO REFLECTION DATA **"], (program, r[program]["lst"])
        assert r[program]["code"] == 0
        assert r[program]["fcf"] == stop.OLD, program
        assert r[program]["res"] == "", program


@pytest.mark.slow
@pytest.mark.parametrize("before", ["SHEL 0.5 0.4\n", "OMIT 0 1\n", "OMIT 1 0 0\nOMIT 0 1 0\nOMIT 2 1 0\n", "ABSENT"])
def test_no_reflection_left_with_hklf_5_stops_as_shelxl_does(before, tmp_path):
    """HKLF 5: the same line (shelxl says before it that MERG is changed to 0, which takanawa does not write on the terminal there)."""
    text = (stop.ins(head=stop.HEAD.replace("LATT 1", "LATT 2")) if before == "ABSENT" else stop.ins(before=before)).replace("HKLF 4", "HKLF 5")
    r = stop.run_both(tmp_path, text, THREE.replace("   2   1   0", "   0   0   1") if before == "ABSENT" else THREE)
    assert r["shelxl"]["stars"][-1] == r["takanawa"]["stars"][-1] == "** NO REFLECTION DATA **"
    assert r["takanawa"]["fcf"] == stop.OLD and r["takanawa"]["res"] == ""


# ------------------------------------------------------------------ B: ISOR at special positions

ISOR = "ISOR 0.02 0.04 O3W O4W O5W O6W O7W"


@pytest.mark.parametrize("kind,atoms,isor", [
    # an isotropic atom in PART 7 and 0 and an anisotropic atom in PART 7, 1 and 0 on the axis
    ("axis", ("O3W", "O4W", "O5W", "O6W", "O7W"), ISOR),
    pytest.param("axis", ("O8W", "O9W", "OAW", "OBW", "OCW"), "ISOR 0.02 0.04 O8W O9W OAW OBW OCW", marks=pytest.mark.slow),
    # an isotropic atom at a mirror and a centre (no row either), in any PART
    pytest.param("mirror", ("O3W", "O8W", "O9W", "OCW"), "ISOR 0.02 0.04 O3W O8W O9W OCW", marks=pytest.mark.slow),
    pytest.param("centre", ("O3W", "O8W", "O9W", "OCW"), "ISOR 0.02 0.04 O3W O8W O9W OCW", marks=pytest.mark.slow),
])
def test_isor_at_special_positions_agrees_with_shelxl(kind, atoms, isor, tmp_path):
    """L.S. 5: the restraints, the statistics and the parameters.  What differs is the su of the coordinates along the polar axes
    (C2: y, Pm: x and z; I-9, a few items at most)."""
    ins = special(kind, [isor], atoms, cycles=5)
    result = agrees(ins, model_data(ins), tmp_path, polar={"axis": 2, "mirror": 8, "centre": 0}[kind])
    assert row(result, "restraints").ok


# ------------------------------------------------------------------ C: SWAT

SWAT = "SWAT 0.3 2.5"


@pytest.mark.parametrize("name,kwargs", [
    ("with-same-and-fvar", dict(variant="two", same=True)),
    pytest.param("alone", dict(variant="plain"), marks=pytest.mark.slow),
    pytest.param("fvar", dict(variant="two"), marks=pytest.mark.slow),
    pytest.param("afix-13-33", dict(variant="plain", methyl=True), marks=pytest.mark.slow),
    pytest.param("all", dict(variant="two", same=True, methyl=True), marks=pytest.mark.slow),
])
def test_swat_with_same_fvar_and_afix_13_33_agrees_with_shelxl(name, kwargs, tmp_path):
    """The refinement of g and U (L.S. 10) of data that carry the solvent term: g, U and su as every other item."""
    ins = chain(swat=SWAT, cycles=10, **kwargs)
    hkl = with_solvent(model_data(chain(**kwargs)))
    result = agrees(ins, hkl, tmp_path, many=40)
    assert row(result, "SWAT g").ok and row(result, "SWAT U").ok


# ------------------------------------------------------------------ D: riding hydrogen atoms and PARTs

def h_positions(result):
    return [r for r in result.rows if re.match(r"H\w+ [xyz]$", r.item)]


@pytest.mark.parametrize("kwargs", [
    dict(variant="two"),
    pytest.param(dict(variant="two", parts=(1, 3)), marks=pytest.mark.slow),
    pytest.param(dict(variant="two", parts=(-1, -2)), marks=pytest.mark.slow),
    pytest.param(dict(variant="two", order="ba"), marks=pytest.mark.slow),
    pytest.param(dict(variant="one"), marks=pytest.mark.slow),
])
def test_riding_groups_of_two_parts_agree_with_shelxl(kwargs, tmp_path):
    """C3 in PART 0 bonds to C2 (PART 0), C4A (PART a) and C4B (PART b): the H of PART a count C2 and C4A only, those of PART b C2
    and C4B only.  L.S. 0 and 6: the positions of the H atoms and the statistics."""
    result = agrees(chain(cycles=0, **kwargs), model_data(chain(**kwargs)), tmp_path / "ls0")
    assert len(h_positions(result)) >= 12
    agrees(chain(cycles=6, **kwargs), model_data(chain(**kwargs)), tmp_path / "ls6")


@pytest.mark.parametrize("d4b", [1.52, pytest.param(1.40, marks=pytest.mark.slow), pytest.param(1.95, marks=pytest.mark.slow)])
def test_bad_afix_names_all_the_bonds_of_the_parent_as_shelxl_does(d4b, tmp_path):
    """A third neighbour in PART 0 makes three bonds for the CH2 group of PART 1: the text of shelxl names every bond of C3, distance
    ordered, with the PART that the names of the atoms of other PARTs carry; a bond to an atom of PART 2 is named at 1.95 A too, where
    one of PART 0 would be too long to count."""
    ins = chain(variant="bad3", d4b=d4b)
    r = stop.run_both(tmp_path, ins, model_data(chain(variant="two")))
    assert r["shelxl"]["stars"][0].startswith("** BAD AFIX  23  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO ")
    assert "C4B^b" in r["shelxl"]["stars"][0]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]


@pytest.mark.parametrize("variant", ["part0", "hfix"])
def test_hydrogen_atoms_of_part_0_on_a_parent_of_two_parts_are_not_placed_yet(variant, tmp_path):
    """SHELXL takes the bonds to the atoms of PART 0 and of the PART of the lowest number and goes on; takanawa has not checked that
    and says so (not a BAD AFIX)."""
    ins = chain(variant=variant)
    r = stop.run_both(tmp_path, ins, model_data(chain(variant="two")))
    assert not any("BAD AFIX" in line for line in r["shelxl"]["stars"] + r["takanawa"]["stars"]), r
    assert any("has not verified the riding hydrogen atoms of C3" in line for line in r["takanawa"]["stars"]), r["takanawa"]["stars"]
