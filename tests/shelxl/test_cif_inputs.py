"""The forms of two deposited .res files (CCDC 2530724 and 2530726) that takanawa did not take, against shelxl (docs/findings/cif-inputs.md).

The inputs are made up (a few atoms, the data of the model with noise); the deposited data are not used.

A  SHEL with its two limits in either order, and the stop `NO REFLECTION DATA` where SHEL, OMIT or the absences leave no reflection
B  ISOR on atoms at special positions: an isotropic atom (no row) in any PART, an anisotropic atom on a two-fold axis in any PART
C  SWAT with SAME, free variables of the occupancies (PART) and AFIX 13 with AFIX 33
D  riding hydrogen atoms in PART n on a parent in PART 0 that bonds to the atoms of two PARTs: only the bonds to the atoms of PART 0 and
   PART n count, the text of BAD AFIX names all the bonds, and a bond that is 0.3 A longer than the others is not taken from the table
E  every AFIX m = 1, 2, 3, 4, 8, 9, 13, 14, 16 (n = 3) on a parent in PART 0 that bonds to the atoms of two PARTs, in PART n and in PART 0
   (the bonds of PART 0 and of the lowest PART), with HFIX, with the texts of a group with too few bonds, with `BIND m n`, and the
   forms that shelxl takes and takanawa does not (the groups that refine the torsion angle, a BIND that cannot be had) are refused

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
    "OS1": ("PART 7", "10.25", False, 0.10), "OS2": ("PART 7", "10.25", True, 0.20), "OS3": ("PART 1", "10.25", True, 0.30),
    "OS4": ("PART 0", "10.5", True, 0.42), "OS5": ("PART 0", "10.5", False, 0.52), "OS6": ("PART 1", "10.25", False, 0.62),
    "OS7": ("PART 2", "10.25", False, 0.72), "OS8": ("PART 2", "10.25", True, 0.82), "OS9": ("PART 3", "10.25", True, 0.92),
    "OSA": ("PART 3", "10.25", False, 0.07),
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

ISOR = "ISOR 0.02 0.04 OS1 OS2 OS3 OS4 OS5"


@pytest.mark.parametrize("kind,atoms,isor", [
    # an isotropic atom in PART 7 and 0 and an anisotropic atom in PART 7, 1 and 0 on the axis
    ("axis", ("OS1", "OS2", "OS3", "OS4", "OS5"), ISOR),
    pytest.param("axis", ("OS6", "OS7", "OS8", "OS9", "OSA"), "ISOR 0.02 0.04 OS6 OS7 OS8 OS9 OSA", marks=pytest.mark.slow),
    # an isotropic atom at a mirror and a centre (no row either), in any PART
    pytest.param("mirror", ("OS1", "OS6", "OS7", "OSA"), "ISOR 0.02 0.04 OS1 OS6 OS7 OSA", marks=pytest.mark.slow),
    pytest.param("centre", ("OS1", "OS6", "OS7", "OSA"), "ISOR 0.02 0.04 OS1 OS6 OS7 OSA", marks=pytest.mark.slow),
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


@pytest.mark.parametrize("name,extra,fvar", [
    ("dfix-free-variable", ["DFIX 31 0.02 C4A C5A C4B C5B"], "1.50"),
    pytest.param("dang-free-variable", ["DANG 41 0.04 C3 C5A C3 C5B"], "1.50 2.5", marks=pytest.mark.slow),
    pytest.param("unused-free-variable", [], "0.8", marks=pytest.mark.slow),
])
def test_swat_with_restraint_targets_that_are_free_variables_agrees_with_shelxl(name, extra, fvar, tmp_path):
    """SWAT with a DFIX or DANG whose target is a free variable (refined by the restraint alone) and with a free variable that nothing
    uses (not a SUMP term): L.S. 10, g, U and the su as every other item.  (A CHIV target that is a free variable stops without SWAT
    too: `Unverified CHIV free-variable target`.)"""
    ins = chain(swat=SWAT, cycles=10, extra=extra, variant="two").replace("FVAR 1.03150 0.6", "FVAR 1.03150 0.6 " + fvar, 1)
    hkl = with_solvent(model_data(chain(variant="two")))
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
    # a bond 0.3 A longer than the others (it is the bond of the group of PART 2, which `prune` must not take out of the table)
    pytest.param(dict(variant="two", d4b=1.90), marks=pytest.mark.slow),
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


@pytest.mark.parametrize("variant", ["part0", pytest.param("hfix", marks=pytest.mark.slow)])
def test_riding_groups_of_part_0_on_a_parent_of_two_parts_agree_with_shelxl(variant, tmp_path):
    """C3 (PART 0) bonds to C2 (PART 0), C4A (PART 1) and C4B (PART 2): the CH2 group of PART 0 counts C2 and C4A, the PART of the lowest
    number, and not the three bonds (a BAD AFIX); AFIX 23 and HFIX 23 the same.  L.S. 0 and 6."""
    result = agrees(chain(variant=variant), model_data(chain(variant="two")), tmp_path / "ls0")
    assert len(h_positions(result)) >= 12
    agrees(chain(variant=variant, cycles=6), model_data(chain(variant="two")), tmp_path / "ls6")


# ------------------------------------------------------------------ E: every AFIX m on a parent that bonds to the atoms of two PARTs

V = [np.array(v) / math.sqrt(3) for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]   # the vertices of a tetrahedron
P0 = np.array([2.6, 3.1, 4.2])
H_LENGTH = {1: .98, 2: .97, 3: .96, 4: .93, 8: .82, 9: .93, 13: .96, 14: .82, 16: .93}
PART_SOF = {0: "11.0", 1: "21.0", 2: "-21.0", 3: "31.0", -1: "21.0", -2: "-21.0"}
PERT = (0.45, -0.3, 0.2)        # two atoms in nearly one direction (a CH with a disordered third bond)


def rig(neigh, groups, parent="C", hfix=None, extra=()):
    """The parent C3 (O3) of PART 0 with the neighbours `neigh` ((name, PART, vertex or (vertex, push), distance)), each followed by an atom
    <name>S of its PART, and `groups` ({part, m, n, names, coords, x, t0}: the riding hydrogen atoms; with coords they have the torsion
    angle t0 from the follower of the neighbour x).  L.S. 0."""
    rng = random.Random(11)
    top = max([abs(n[1]) for n in neigh] + [abs(g["part"]) for g in groups] + [0])
    lines = header(list(extra), fvar="FVAR %.5f 0.6" % OSF + (" 0.5" if top >= 3 else ""))
    if hfix:
        lines.insert(lines.index("UNIT 14 20 2 2") + 1, hfix)
    pos = {}
    for k, (name, part, vertex, dist) in enumerate(neigh):
        push = np.zeros(3)
        if isinstance(vertex, tuple):
            vertex, push = vertex[0], np.array(vertex[1])
        direction = (V[vertex] + push) / np.linalg.norm(V[vertex] + push)
        pos[name] = P0 + dist * direction
        pos[name + "S"] = nerf(P0 + 1.52 * V[(vertex + 1) % 4], P0, pos[name], 1.52, 112, (180, 60, -60, 150)[k % 4])
    lines.append(atom_line("O3" if parent == "O" else "C3", 4 if parent == "O" else 1, frac(P0), "11.0", aniso(rng, 0.04)))
    for g in groups:
        m, n, part = g["m"], g.get("n", 3), g["part"]
        lines += ["PART %d" % part, "AFIX %d%d" % (m, n)]
        for i, name in enumerate(g["names"]):
            if g.get("coords"):
                site = nerf(pos[g["x"] + "S"], pos[g["x"]], P0, H_LENGTH[m], 109.5, g.get("t0", 60.0) + 120.0 * i)
                lines.append("%-5s 2 %9.5f %9.5f %9.5f %s -1.5" % (name, *frac(site), PART_SOF[part]))
            else:
                lines.append("%-5s 2 0 0 0 %s %s" % (name, PART_SOF[part], "-1.5" if m in (3, 8, 13, 14) else "-1.2"))
        lines += ["AFIX 0", "PART 0"]
    for name, part, vertex, dist in neigh:
        lines += ["PART %d" % part, atom_line(name, 1, frac(pos[name]), PART_SOF[part], aniso(rng, 0.04)),
                  atom_line(name + "S", 1, frac(pos[name + "S"]), PART_SOF[part], aniso(rng, 0.04)), "PART 0"]
    return "\n".join(lines + ["HKLF 4", "END", ""])


def layout(kind, parts=(1, 2), far=False):
    """(neighbours, the group of one PART, parent) of an AFIX: the neighbours of PART `a` and PART `b` (the parts of the groups), and the
    ones of PART 0 that make the count of bonds right for the group of its PART.  `far`: the neighbour of PART a is 0.07 A nearer and
    the one of PART b 0.14 A farther than the common distance (the PART of the lowest number is then not the nearest one)."""
    a, b = parts
    d = {"ch": 1.52, "ch2": 1.52, "ar": 1.40, "ene": 1.45, "me": 1.52, "me3": 1.52, "oh": 1.43, "ac": 1.46}[kind]
    da, db = (d - .07, d + .14) if far else (d, d)
    pair = [("C4A", a, 1, da), ("C4B", b, 2, db)]
    if kind == "ch":
        return [("C2", 0, 0, d), ("C1", 0, 1, d), ("C4A", a, 2, da), ("C4B", b, (2, PERT), db)], dict(m=1, names=["H3"]), "C"
    if kind in ("ch2", "ar"):
        return [("C2", 0, 0, d), *pair], dict(m=2 if kind == "ch2" else 4, names=["H3A", "H3B"] if kind == "ch2" else ["H3"]), "C"
    pair = [("C4A", a, 0, da), ("C4B", b, 1, db)]
    return pair, {"ene": dict(m=9, names=["H3A", "H3B"]), "me": dict(m=3, names=["H3A", "H3B", "H3C"]),
                  "me3": dict(m=13, n=3, names=["H3A", "H3B", "H3C"], coords=True, t0=-40.0),
                  "oh": dict(m=8, names=["H3"], coords=True, t0=100.0), "ac": dict(m=16, names=["H3"])}[kind], "O" if kind == "oh" else "C"


def groups_of_two_parts(kind, parts, far=False):
    neigh, g, parent = layout(kind, parts, far)
    return neigh, [dict(g, part=parts[0], x="C4A"), dict(g, part=parts[1], x="C4B", names=[n.replace("3", "4") for n in g["names"]])], parent


def group_of_part_0(kind, parts, far=False, hfix=False):
    neigh, g, parent = layout(kind, parts, far)
    positive = [p for p in parts if p > 0]
    low = "C4A" if parts[0] == min(positive) else "C4B"     # (the group counts the positive PART of the lowest number)
    return neigh, [] if hfix else [dict(g, part=0, x=low)], parent


KINDS = ["ch2", "ch", "ar", "ene", "me", "me3", "oh", "ac"]
HFIX_OF = {"ch": "HFIX 13 C3", "ch2": "HFIX 23 C3", "ar": "HFIX 43 C3", "ene": "HFIX 93 C3", "me": "HFIX 33 C3", "ac": "HFIX 163 C3"}


def slow_after_first(items):
    """The first of the parameter sets runs by default, the others are `slow`."""
    return [item if k == 0 else pytest.param(*(item if isinstance(item, tuple) else (item,)), marks=pytest.mark.slow)
            for k, item in enumerate(items)]


@pytest.mark.parametrize("kind,parts", slow_after_first([(k, p) for p in ((1, 2), (2, 1)) for k in KINDS]))
def test_riding_groups_of_every_afix_in_two_parts_agree_with_shelxl(kind, parts, tmp_path):
    """The groups of PART a and PART b on a parent of PART 0 that bonds to an atom of each: each counts the bonds of PART 0 and its own
    PART, for AFIX 13, 23, 43, 93, 33, 133, 83 (coordinates given), 143 and 163.  L.S. 0 and 6 (the positions of the H atoms, the
    statistics, the su)."""
    neigh, groups, parent = groups_of_two_parts(kind, parts)
    hkl = model_data(rig(neigh, [], parent), seed=2 if kind == "ch" else 1)    # (R1(all) of the CH at the rounding of the 4th digit, seed 1)
    agrees(rig(neigh, groups, parent), hkl, tmp_path / "ls0")
    agrees(rig(neigh, groups, parent).replace("L.S. 0", "L.S. 6"), hkl, tmp_path / "ls6")


@pytest.mark.slow
@pytest.mark.parametrize("parts", [(1, 2), (2, 1)])
def test_a_methyl_group_and_a_methylene_group_in_two_parts_agree_with_shelxl(parts, tmp_path):
    """CH3 (AFIX 33) in one PART and CH2 (AFIX 23) in the other, in either order of the PART numbers."""
    a, b = parts
    neigh = [("C4A", a, 0, 1.52), ("C4B", b, 1, 1.52), ("C4C", b, 2, 1.52)]
    groups = [dict(part=a, m=3, names=["H3A", "H3B", "H3C"]), dict(part=b, m=2, names=["H3D", "H3E"])]
    agrees(rig(neigh, groups), model_data(rig(neigh, [])), tmp_path)


@pytest.mark.parametrize("kind,parts,far", slow_after_first([(k, p, p == (2, 1)) for p in ((1, 2), (2, 1)) for k in KINDS]))
def test_riding_groups_of_part_0_agree_with_shelxl(kind, parts, far, tmp_path):
    """The group of PART 0 on a parent that bonds to PART a and PART b counts the bonds of PART 0 and of the PART of the lowest number:
    where that is the farther one (`far`, PARTs 2 and 1: the lowest is the second atom) and where it is not.  L.S. 0 and 6."""
    neigh, groups, parent = group_of_part_0(kind, parts, far)
    agrees(rig(neigh, groups, parent), model_data(rig(neigh, [], parent)), tmp_path / "ls0")
    agrees(rig(neigh, groups, parent).replace("L.S. 0", "L.S. 6"), model_data(rig(neigh, [], parent)), tmp_path / "ls6")


@pytest.mark.parametrize("kind,parts", slow_after_first([(k, p) for p in ((-1, 2), (2, -1), (1, -2), (-2, 1)) for k in ("ch2", "ene")]))
def test_riding_groups_of_part_0_with_a_negative_part_agree_with_shelxl(kind, parts, tmp_path):
    """The group of PART 0 counts the bonds of PART 0 and of the positive PART of the lowest number: the atoms of a negative PART are not
    counted when a positive PART is among the bonds (PARTs -1 and 2: PART 2), whatever its number."""
    neigh, groups, parent = group_of_part_0(kind, parts, True)
    agrees(rig(neigh, groups, parent), model_data(rig(neigh, [], parent)), tmp_path)


@pytest.mark.slow
@pytest.mark.parametrize("kind", sorted(HFIX_OF))
def test_hfix_on_a_parent_of_part_0_that_bonds_to_two_parts_agrees_with_shelxl(kind, tmp_path):
    neigh, groups, parent = group_of_part_0(kind, (2, 1), True, hfix=True)
    agrees(rig(neigh, groups, parent, hfix=HFIX_OF[kind]), model_data(rig(neigh, [], parent)), tmp_path)


def listed_stars(r):
    return {program: [line for line in r[program]["stars"] if "EXTI" not in line and "UNIT instruction" not in line]
            for program in ("shelxl", "takanawa")}


# the bonds that count do not fit the AFIX: the text of shelxl (it names every bond for BAD AFIX, the bonds counted for BAD CONNECTIVITY)
TOO_FEW = [
    ("ch2", 1, "BAD AFIX  23", [("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)]),
    ("ch2", 0, "BAD AFIX  23", [("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)]),
    ("ch", 2, "BAD AFIX  13", [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)]),
    ("ar", 0, "BAD AFIX  43", [("C4A", 1, 1, 1.40), ("C4B", 2, 2, 1.40)]),
    ("ac", 0, "BAD AFIX 163", [("C2", 0, 0, 1.46), ("C4A", 1, 1, 1.46), ("C4B", 2, 2, 1.46)]),
    ("me", 1, "BAD CONNECTIVITY OR GEOMETRY FOR AFIX", [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)]),
    ("me", 0, "BAD CONNECTIVITY OR GEOMETRY FOR AFIX", [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)]),
    ("me", 2, "BAD CONNECTIVITY OR GEOMETRY FOR AFIX", [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)]),
    # no PART is positive: every bond counts (the CH2 has three, the CH3 two), and the atoms of a negative PART carry their letter
    ("ch2", 0, "BAD AFIX  23", [("C2", 0, 0, 1.52), ("C4A", -1, 1, 1.52), ("C4B", -2, 2, 1.52)]),
    ("me", 0, "BAD CONNECTIVITY OR GEOMETRY FOR AFIX", [("C4A", -1, 0, 1.52), ("C4B", -2, 1, 1.52)]),
]
NAMES_OF = {"ch2": (2, ["H3A", "H3B"]), "ch": (1, ["H3"]), "ar": (4, ["H3"]), "ac": (16, ["H3"]), "me": (3, ["H3A", "H3B", "H3C"])}


@pytest.mark.parametrize("kind,part,text,neigh", slow_after_first(TOO_FEW))
def test_the_text_of_a_group_with_the_wrong_number_of_bonds_is_that_of_shelxl(kind, part, text, neigh, tmp_path):
    """The group counts the bonds of PART 0 and of its PART (the lowest PART for PART 0), which are too few or too many for its AFIX:
    the same stop and the same bonds named."""
    m, names = NAMES_OF[kind]
    ins = rig(neigh, [dict(part=part, m=m, names=names)])
    r = stop.run_both(tmp_path, ins, model_data(rig(neigh, [])))
    stars = listed_stars(r)
    assert stars["shelxl"][0].startswith("** " + text), stars
    assert stars["takanawa"] == stars["shelxl"]


# ------------------------------------------------------------------ E: BIND m n

BIND_CASES = {      # name: (neighbours, groups, BIND lines)
    "ch2-ab": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"]), dict(part=2, m=2, names=["H3C", "H3D"])], ["BIND 1 2"]),
    "ch-xab": ([("C2", 0, 0, 1.52), ("C4A", 1, 2, 1.52), ("C4B", 2, 3, 1.52)], [dict(part=1, m=1, names=["H3A"]), dict(part=2, m=1, names=["H3B"])], ["BIND 1 2"]),
    "ar-ab": ([("C4A", 1, 0, 1.40), ("C4B", 2, 1, 1.40)], [dict(part=1, m=4, names=["H3A"]), dict(part=2, m=4, names=["H3B"])], ["BIND 1 2"]),
    "ene-ab": ([("C4A", 1, 0, 1.45), ("C4B", 2, 1, 1.45)], [dict(part=1, m=9, names=["H3A", "H3B"]), dict(part=2, m=9, names=["H3C", "H3D"])], ["BIND 1 2"]),
    # PART 3 is not linked to PART 1 through PART 2, and a link to a PART without a bond to the parent changes nothing
    "ch2-not-through": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 2", "BIND 2 3"]),
    "ch2-0-no-bond": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=0, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    "ch2-0-lowest": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52), ("C4C", 3, 3, 1.52)],
                     [dict(part=0, m=2, names=["H3A", "H3B"])], ["BIND 2 3"]),
}
BIND_STOPS = {      # the bonds counted do not fit: both stop with the same text
    "ch2-no-bind": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], []),
    "ch2-x-ab": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    "ch2-1-3": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 3"]),
    "ch2-0-2-3": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=0, m=2, names=["H3A", "H3B"])], ["BIND 2 3"]),
    "ch2-0-ab": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)], [dict(part=0, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    "me-ab": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52)], [dict(part=1, m=3, names=["H3A", "H3B", "H3C"])], ["BIND 1 2"]),
}
BIND_REFUSED = {    # shelxl takes them; takanawa has not compared them and says so
    "partial": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 2"], "not all the PARTs"),
    "negative": ([("C4A", -1, 0, 1.52), ("C4B", -2, 1, 1.52)],
                 [dict(part=-1, m=2, names=["H3A", "H3B"]), dict(part=-2, m=2, names=["H3C", "H3D"])], ["BIND -1 -2"], "negative"),
}


@pytest.mark.parametrize("name", slow_after_first(list(BIND_CASES)))
def test_bind_adds_the_linked_part_to_the_bonds_of_a_group_as_in_shelxl(name, tmp_path):
    """`BIND 1 2` makes a CH2 group on a parent with one bond to PART 1 and one to PART 2 a group of two bonds (a BAD AFIX without it);
    a CH or an aromatic CH counts the linked PART too.  The link is not carried on through a third PART."""
    neigh, groups, binds = BIND_CASES[name]
    agrees(rig(neigh, groups, extra=binds), model_data(rig(neigh, [])), tmp_path)


@pytest.mark.slow
@pytest.mark.parametrize("name", sorted(BIND_STOPS))
def test_bind_with_too_many_or_too_few_bonds_stops_as_shelxl_does(name, tmp_path):
    neigh, groups, binds = BIND_STOPS[name]
    r = stop.run_both(tmp_path, rig(neigh, groups, extra=binds), model_data(rig(neigh, [])))
    stars = listed_stars(r)
    assert stars["shelxl"][0].startswith("** BAD "), stars
    assert stars["takanawa"] == stars["shelxl"]


@pytest.mark.slow
@pytest.mark.parametrize("name", sorted(BIND_REFUSED))
def test_bind_that_takanawa_cannot_match_is_refused_where_shelxl_goes_on(name, tmp_path):
    neigh, groups, binds, word = BIND_REFUSED[name]
    r = stop.run_both(tmp_path, rig(neigh, groups, extra=binds), model_data(rig(neigh, [])))
    stars = listed_stars(r)
    assert not stars["shelxl"], stars
    assert "has not verified the riding hydrogen atoms of C3" in stars["takanawa"][0] and word in stars["takanawa"][0]


@pytest.mark.slow
@pytest.mark.parametrize("m,n,part", [(13, 7, 1), (14, 7, 0), (13, 7, 0)])
def test_the_groups_that_refine_the_torsion_angle_are_refused_on_a_parent_of_two_parts(m, n, part, tmp_path):
    """shelxl takes them (with one torsion parameter for the groups of a parent, and a refinement of the angle that differs from
    takanawa's); takanawa has not matched that."""
    parent = "O" if m == 14 else "C"
    neigh = [("C4A", 1, 0, 1.43 if m == 14 else 1.52), ("C4B", 2, 1, 1.43 if m == 14 else 1.52)]
    names = ["H3"] if m == 14 else ["H3A", "H3B", "H3C"]
    ins = rig(neigh, [dict(part=part, m=m, n=n, names=names, coords=True, x="C4A", t0=-40.0)], parent)
    r = stop.run_both(tmp_path, ins, model_data(rig(neigh, [], parent)))
    stars = listed_stars(r)
    assert not stars["shelxl"], stars
    assert "has not verified the riding hydrogen atoms of %s3 (AFIX %d" % (parent, 10 * m + n) in stars["takanawa"][0]
