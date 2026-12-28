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
F  a bond of the parent that the PARTs leave out: the group counts the bonds of PART 0 only (no atom of its PART), n = 4, 7, 8 as the only
   group of the parent that refines its X-H distance or torsion angle (and refused with two; where two bonds of the parent are equally long,
   the torsion angle is turned about a fixed one of them, with a warning), a bond that is too far to count in any PART with a BIND or PART n and -n among the atoms (taken as it was), groups of
   two PARTs that count different bonds of PART 0 (refused), AFIX 93 and the nearer of the bonds of PART 0 and of the lowest PART
G  the substituent of X that a CH3 is staggered on and a =CH2 is planar with, for a group in PART n: PART 0 and PART n only (and the PARTs
   a BIND links), the nearest of every PART for a group in PART 0; and the texts where there is none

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
from takanawa.shelx import build, insfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_hklf5 as hklf5                                          # noqa: E402
import test_stop_read as stop                                       # noqa: E402
from own_image_synth import own_image_ins                           # noqa: E402  (tests/)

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


def model_data_h(ins, d_min=0.8, seed=1, noise=0.01):
    """The data of the model of `ins` with its hydrogen atoms (the riding groups where the program puts them), with noise."""
    xs = build.build(ins).xray_structure
    i = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc().as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    lines = []
    for (h, kk, l), value in zip(i.indices(), i.data()):
        s = noise * k * value + 2.0
        lines.append("%4d%4d%4d%8.2f%8.2f" % (h, kk, l, k * value + rng.gauss(0.0, s), s))
    return "\n".join(lines) + "\n   0   0   0    0.00    0.00\n"


def scale_of(ins, hkl):
    """The scale factor (FVAR 1) of the data `hkl` for the model of `ins`: sum |Fo||Fc| / sum |Fc|^2."""
    fc = build.build(ins).xray_structure.structure_factors(d_min=0.8, algorithm="direct").f_calc()
    observed = {(int(line[0:4]), int(line[4:8]), int(line[8:12])): float(line[12:20]) for line in hkl.split("\n")[:-2]}
    fo = np.sqrt(np.maximum([observed[h] for h in fc.indices()], 0.0))
    amplitude = np.abs(np.array(fc.data()))
    return float(fo @ amplitude / (amplitude @ amplitude))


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


def agrees(ins, hkl, tmp_path, polar=0, many=30, known=()):
    """The comparison of takanawa with shelxl on the input: nothing out of the criteria of spec section 2 (`polar`: so many items of the
    coordinate along the polar axis and its su, which differ as they do without the option, I-9; `known`: the items that may differ, as
    in test_hklf5.excused)."""
    result = compare.compare(ins, hkl, tmp_path, name="x", mem="2g")
    failures = [row for row in result.failures if not (polar and POLAR.match(row.item)) and not hklf5.excused(row, known)]
    assert not failures, compare.format_comparison(result)
    assert len([row for row in result.failures if POLAR.match(row.item)]) <= polar, compare.format_comparison(result)
    assert sum(row.ok is not None for row in result.rows) > many
    return result


def crashed_before_the_first_cycle(process, directory):
    """shelxl crashed (the exit code of either kind of SHELXL: shelxl.crashed) and wrote no cycle and no statistics: the listing of the Mac is
    empty, the one of the x86_64 SHELXL stops after the header (the Fortran runtime writes what it holds), and name.res is empty."""
    lst = (directory / "x.lst").read_text(encoding="latin-1")
    res = (directory / "x.res").read_text(encoding="latin-1") if (directory / "x.res").exists() else ""
    return shelxl.crashed(process) and not shelxl.finished(lst) and "before cycle" not in lst and not res.strip()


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


def rig(neigh, groups, parent="C", hfix=None, extra=(), parent_part=0):
    """The parent C3 (O3) of PART `parent_part` with the neighbours `neigh` ((name, PART, vertex or (vertex, push), distance)), each followed by an atom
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
    if parent_part:
        lines.append("PART %d" % parent_part)
    lines.append(atom_line("O3" if parent == "O" else "C3", 4 if parent == "O" else 1, frac(P0), PART_SOF[parent_part], aniso(rng, 0.04)))
    if parent_part:
        lines.append("PART 0")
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
    # the group counts two of the three bonds: the PARTs that BIND links are not all those of the parent
    "ch2-partial": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    # the numbers of BIND have their signs: BIND -1 -2 links PART -1 and PART -2, BIND -1 2 PART -1 and PART 2
    "ch2-minus": ([("C4A", -1, 0, 1.52), ("C4B", -2, 1, 1.52)],
                  [dict(part=-1, m=2, names=["H3A", "H3B"]), dict(part=-2, m=2, names=["H3C", "H3D"])], ["BIND -1 -2"]),
    "ch-minus-plus": ([("C2", 0, 0, 1.52), ("C4A", -1, 1, 1.52), ("C4B", 2, 2, 1.52)], [dict(part=2, m=1, names=["H3A"])], ["BIND -1 2"]),
    "ch-plus-minus": ([("C2", 0, 0, 1.52), ("C4A", -1, 1, 1.52), ("C4B", 2, 2, 1.52)], [dict(part=-1, m=1, names=["H3A"])], ["BIND -1 2"]),
}
BIND_STOPS = {      # the bonds counted do not fit: both stop with the same text
    "ch2-no-bind": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], []),
    "ch2-x-ab": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    "ch2-1-3": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND 1 3"]),
    "ch2-0-2-3": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52), ("C4C", 3, 2, 1.52)], [dict(part=0, m=2, names=["H3A", "H3B"])], ["BIND 2 3"]),
    "ch2-0-ab": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52), ("C4B", 2, 2, 1.52)], [dict(part=0, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    "me-ab": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52)], [dict(part=1, m=3, names=["H3A", "H3B", "H3C"])], ["BIND 1 2"]),
    "ch2-minus-not-linked": ([("C4A", -1, 0, 1.52), ("C4B", -2, 1, 1.52)], [dict(part=-1, m=2, names=["H3A", "H3B"])], ["BIND 1 2"]),
    "ch2-plus-not-linked": ([("C4A", 1, 0, 1.52), ("C4B", 2, 1, 1.52)], [dict(part=1, m=2, names=["H3A", "H3B"])], ["BIND -1 2"]),
}
@pytest.mark.parametrize("name", slow_after_first(list(BIND_CASES)))
def test_bind_adds_the_linked_part_to_the_bonds_of_a_group_as_in_shelxl(name, tmp_path):
    """`BIND 1 2` makes a CH2 group on a parent with one bond to PART 1 and one to PART 2 a group of two bonds (a BAD AFIX without it);
    a CH or an aromatic CH counts the linked PART too.  The link is not carried on through a third PART."""
    neigh, groups, binds = BIND_CASES[name]
    # (R1(all) of this input is 0.25065122 in takanawa, 1.2e-6 above the edge of 0.2507: the arm64 SHELXL prints 0.2507, the x86_64 one 0.2506)
    known = {r"^R1\(all\)$": 1.1e-4} if name == "ch2-0-no-bond" and shelxl.x86() else ()
    agrees(rig(neigh, groups, extra=binds), model_data(rig(neigh, [])), tmp_path, known=known)


@pytest.mark.slow
@pytest.mark.parametrize("name", sorted(BIND_STOPS))
def test_bind_with_too_many_or_too_few_bonds_stops_as_shelxl_does(name, tmp_path):
    neigh, groups, binds = BIND_STOPS[name]
    r = stop.run_both(tmp_path, rig(neigh, groups, extra=binds), model_data(rig(neigh, [])))
    stars = listed_stars(r)
    assert stars["shelxl"][0].startswith("** BAD "), stars
    assert stars["takanawa"] == stars["shelxl"]


# ------------------------------------------------------------------ H: a parent that is in a PART itself, and the bonds that BIND makes

B12 = ["BIND 1 2"]
# (neighbours, the group, PART of the parent, BIND lines): the group counts the bonds of the PARTs of its own and of those that BIND links
PART_PARENTS = {
    "ch2": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52)], dict(part=1, m=2, names=["H3A", "H3B"]), 1, B12),
    "ch": ([("C2", 0, 0, 1.52), ("C1", 0, 1, 1.52), ("C4B", 2, 2, 1.52)], dict(part=1, m=1, names=["H3"]), 1, B12),
    "ar": ([("C2", 0, 0, 1.40), ("C4B", 2, 1, 1.40)], dict(part=1, m=4, names=["H3"]), 1, B12),
    "ene": ([("C4B", 2, 1, 1.45)], dict(part=1, m=9, names=["H3A", "H3B"]), 1, B12),
    "me": ([("C4B", 2, 1, 1.52)], dict(part=1, m=3, names=["H3A", "H3B", "H3C"]), 1, B12),
    "me137": ([("C4B", 2, 1, 1.52)], dict(part=1, m=13, n=7, names=["H3A", "H3B", "H3C"], coords=True, x="C4B", t0=-40.0), 1, B12),
    "ch2-part-2": ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.52)], dict(part=2, m=2, names=["H3A", "H3B"]), 2, B12),
    # idealised from no coordinates and then refined freely (n = 0)
    "ene-placed": ([("C4B", 2, 1, 1.45)], dict(part=1, m=9, n=0, names=["H3A", "H3B"]), 1, B12),
    "me-placed": ([("C4B", 2, 1, 1.52)], dict(part=1, m=3, n=0, names=["H3A", "H3B", "H3C"]), 1, B12),
    # a CH3 about a bond to PART -1 or PART 2 (of a positive BIND) that is nearer than the counted one, which the PART leaves out
    "137-near-minus-1": ([("C2", 0, 0, 1.52), ("C4B", -1, 1, 1.40)], dict(part=1, m=13, n=7, names=["H3A", "H3B", "H3C"], coords=True,
                                                                         x="C2", t0=-40.0), 1, []),
    "137-parent-minus-1": ([("C2", 0, 0, 1.52), ("C4B", 1, 1, 1.40)], dict(part=-1, m=13, n=7, names=["H3A", "H3B", "H3C"], coords=True,
                                                                          x="C2", t0=-40.0), -1, []),
    "137-near-minus-2-bind": ([("C2", 0, 0, 1.52), ("C4B", -2, 1, 1.40)], dict(part=1, m=13, n=7, names=["H3A", "H3B", "H3C"],
                                                                             coords=True, x="C2", t0=-40.0), 1, B12),
}
# (neighbours, PART of the parent and of the group, BIND lines) of a CH2 that both programs stop with BAD AFIX, with the same names: a BIND
# with a negative number makes no bond, and a positive one bonds PART -m and -n, which the signed PARTs of the group leave out
PART_PARENT_STOPS = {
    "no-bind": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52)], 1, []),
    "negative-bind": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52)], 1, ["BIND -1 -2"]),
    "bind-mixed": ([("C2", 0, 0, 1.52), ("C4B", -2, 1, 1.52)], 1, ["BIND 1 -2"]),
    "bind-mixed-other": ([("C2", 0, 0, 1.52), ("C4B", 2, 1, 1.52)], 1, ["BIND -1 2"]),
    "part-and-its-negative": ([("C2", 0, 0, 1.52), ("C4B", -1, 1, 1.52)], 1, []),
    "bonded-and-not-counted": ([("C2", 0, 0, 1.52), ("C4B", -2, 1, 1.52)], 1, B12),
}


@pytest.mark.parametrize("name", slow_after_first(list(PART_PARENTS)))
def test_the_bonds_of_a_parent_in_a_part_are_those_of_shelxl(name, tmp_path):
    """A parent in PART n that bonds to another PART through a BIND, or to PART -n (docs/findings/cif-inputs.md, 2.1.7): L.S. 0, and from
    the torsion angle turned by 8 degrees L.S. 30 where the group refines it, L.S. 6 where not."""
    neigh, group, part, binds = PART_PARENTS[name]
    refined = group.get("n") == 7
    hkl = model_data_h(rig(neigh, [group], extra=binds, parent_part=part), seed=2)
    for c in (0, 30 if refined else 6):
        turned = dict(group, t0=group["t0"] + 8.0) if refined and c else group
        agrees(rig(neigh, [turned], extra=binds, parent_part=part).replace("L.S. 0", "L.S. %d" % c), hkl, tmp_path / ("ls%d" % c))


@pytest.mark.parametrize("name", slow_after_first(list(PART_PARENT_STOPS)))
def test_a_parent_in_a_part_without_the_bonds_that_its_group_needs_stops_as_shelxl_does(name, tmp_path):
    neigh, part, binds = PART_PARENT_STOPS[name]
    group = dict(part=part, m=2, names=["H3A", "H3B"])
    r = stop.run_both(tmp_path, rig(neigh, [group], extra=binds, parent_part=part),
                      model_data(rig(neigh, [], extra=binds, parent_part=part)))
    stars = listed_stars(r)
    assert stars["shelxl"][0].startswith("** BAD "), stars
    assert stars["takanawa"] == stars["shelxl"]


def with_atom(ins, part, name, sfac, offset=(0.0, 0.0, 0.0)):
    """`ins` (of `rig`) with an isotropic atom of PART `part` at `offset` (A) from C3."""
    line = "%-5s %d %9.5f %9.5f %9.5f %s 0.0500" % (name, sfac, *frac(P0 + np.array(offset)), PART_SOF[part])
    return ins.replace("HKLF 4", "PART %d\n%s\nPART 0\nHKLF 4" % (part, line))


# (the neighbours and the group of C3, which is in PART 1; the second atom of PART 2: its name, its type and its place seen from C3; the
# AFIX of the group, where it is not the m and n of the group)
NO_BOND_OF_BIND = {
    "one-site-23": ([("C2", 0, 0, 1.52), ("C4", 0, 1, 1.52)], dict(part=1, m=2, names=["H3A", "H3B"]), ("C3B", 1, (0.0, 0.0, 0.0)), None),
    "one-site-137": ([("C2", 0, 0, 1.52)], dict(part=1, m=13, n=7, names=["H3A", "H3B", "H3C"], coords=True, x="C2", t0=-40.0),
                     ("C3B", 1, (0.0, 0.0, 0.0)), None),
    "hydrogen-7": ([("C2", 0, 0, 1.52)], dict(part=1, m=13, n=7, names=["H3A", "H3B", "H3C"], coords=True, x="C2", t0=-40.0),
                   ("H9", 2, tuple(1.2 * V[2])), "AFIX 7"),
}


@pytest.mark.parametrize("name", slow_after_first(list(NO_BOND_OF_BIND)))
def test_a_bind_adds_no_bond_on_one_site_and_none_to_a_hydrogen_atom_as_in_shelxl(name, tmp_path):
    """`BIND 1 2` with an atom of PART 2 on the site of C3, or a hydrogen atom of PART 2 at 1.2 A from C3 (docs/findings/cif-inputs.md,
    2.1.7): C3 has the bonds it has without the atom, for the groups with m = 2, 13 and 0 (AFIX 7)."""
    neigh, group, extra_atom, afix = NO_BOND_OF_BIND[name]

    def ins(cycles):
        text = with_atom(rig(neigh, [group], extra=["BIND 1 2"], parent_part=1), 2, *extra_atom)
        if afix:
            text = text.replace("AFIX 137", afix)
        return text.replace("L.S. 0", "L.S. %d" % cycles)
    agrees(ins(0), model_data_h(ins(0), seed=2), tmp_path)


def with_second_substituent(ins, part, distance=1.45):
    """`ins` with a second atom C5 of PART `part` bonded to C4A, nearer to it than its follower C4AS."""
    atoms = {a.label: a for a in insfile.read(ins, apply_shared=False).atoms}
    site = {name: np.array(UC.orthogonalize(tuple(c.written for c in atoms[name].site))) for name in ("C3", "C4A", "C4AS")}
    position = frac(nerf(site["C4AS"], site["C3"], site["C4A"], distance, 112, 50.0))
    return ins.replace("HKLF 4", "PART %d\nC5   1 %9.5f %9.5f %9.5f %s 0.05\nPART 0\nHKLF 4" % (part, *position, PART_SOF[part]))


@pytest.mark.parametrize("m,part", slow_after_first([(3, 0), (9, 0), (3, 1), (9, 1)]))
def test_a_substituent_of_x_that_bind_bonds_to_it_orients_the_group_as_in_shelxl(m, part, tmp_path):
    """X = C4A of PART 1 with a substituent of PART 2 (nearer than the one of PART 1), bonded to it through `BIND 1 2`: the CH3 is
    staggered on it and the plane of the =CH2 is its own (L.S. 0 and 6)."""
    neigh = [("C4A", 1, 0, 1.45)]
    group = dict(part=part, m=m, names=NAMES_OF_M[m])
    hkl = model_data(with_second_substituent(rig(neigh, [], extra=B12, parent_part=part), 2))
    for c in (0, 6):
        ins = with_second_substituent(rig(neigh, [group], extra=B12, parent_part=part), 2)
        agrees(ins.replace("L.S. 0", "L.S. %d" % c), hkl, tmp_path / ("ls%d" % c))


# ------------------------------------------------------------------ F: a bond of the parent that the PARTs leave out

K0 = {1: 3, 2: 2, 3: 1, 4: 2, 8: 1, 9: 1, 13: 1, 14: 1, 16: 1}      # the bonds of PART 0 that the group needs
NAMES_OF_M = {1: ["H3C"], 2: ["H3C", "H3D"], 3: ["H3C", "H3D", "H3E"], 4: ["H3C"], 8: ["H3C"], 9: ["H3C", "H3D"], 13: ["H3C", "H3D", "H3E"],
              14: ["H3C"], 16: ["H3C"]}
BOND_OF_M = {1: 1.52, 2: 1.52, 3: 1.52, 4: 1.40, 8: 1.43, 9: 1.45, 13: 1.52, 14: 1.43, 16: 1.46}


def left_out(mn, a=1, b=2, with_ch2=False, d4a=1.52, t0=-40.0):
    """(neighbours, groups, parent) of the group AFIX mn in PART b on a parent with the bonds of PART 0 that it needs and one more, to the
    atom C4A of PART a (the group has no atom of PART a to count; `with_ch2`: a CH2 group of PART a that counts C4A and C2).  The groups
    that refine a torsion angle get it from the coordinates (`t0`)."""
    m, n = divmod(mn, 10)
    k0 = 1 if with_ch2 else K0[m]
    neigh = [(name, 0, k, BOND_OF_M[m]) for k, name in enumerate(["C2", "C1", "C0"][:k0])] + [("C4A", a, k0, d4a)]
    group = dict(part=b, m=m, n=n, names=NAMES_OF_M[m])
    if m in (8, 13, 14):
        group.update(coords=True, x="C2", t0=t0)
    groups = [dict(part=a, m=2, names=["H3A", "H3B"])] if with_ch2 else []
    return neigh, groups + [group], "O" if m in (8, 14) else "C"


def agrees_with_h(mn, tmp_path, a=1, b=2, with_ch2=False, d4a=1.52, cycles=(0, 12), offset=8.0):
    """shelxl against takanawa for the group of `left_out`: the data are those of the model with its hydrogen atoms, the refinements start from
    the torsion angle turned by `offset` degrees."""
    neigh, groups, parent = left_out(mn, a, b, with_ch2, d4a)
    hkl = model_data_h(rig(neigh, groups, parent), seed=2 if mn // 10 == 1 else 1)      # (R1(all) of the CH at the rounding of the 4th digit)
    for c in cycles:
        turned = [dict(g, t0=g["t0"] + offset) if g.get("coords") and c else g for g in groups]
        agrees(rig(neigh, turned, parent).replace("L.S. 0", "L.S. %d" % c), hkl, tmp_path / ("ls%d" % c))


@pytest.mark.parametrize("mn,d4a", slow_after_first([(mn, 1.52) for mn in (23, 13, 33, 43, 83, 93, 133, 143, 163)]
                                                    + [(mn, 1.52) for mn in (24, 14, 34, 44, 84, 94, 134, 144, 164)]
                                                    + [(147, 1.52), (148, 1.52), (137, 1.60), (138, 1.60)]))
def test_a_group_with_no_atom_of_its_part_counts_the_bonds_of_part_0_only(mn, d4a, tmp_path):
    """C3 (PART 0) bonds to the atoms of PART 0 that the group in PART 2 needs and to C4A of PART 1, which it does not count (it has no atom
    of its PART): the PART number makes no difference to the count, the group does not count C4A.  AFIX n = 4 (X-H distance refined) is
    taken as the only group of its parent, n = 7, 8 (torsion angle refined) where the one bond it counts is the nearest of the parent."""
    agrees_with_h(mn, tmp_path, d4a=d4a)


@pytest.mark.slow
@pytest.mark.parametrize("mn,parts", [(23, (2, 1)), (13, (2, 1)), (33, (2, 1)), (93, (2, 1)), (147, (2, 1)), (24, (2, 1)), (44, (1, 2))])
def test_a_group_with_no_atom_of_its_part_counts_the_bonds_of_part_0_only_with_the_parts_swapped(mn, parts, tmp_path):
    agrees_with_h(mn, tmp_path, *parts)


@pytest.mark.parametrize("mn,d4a,parts", slow_after_first([(137, 1.60, (1, 2)), (137, 1.60, (2, 1)), (138, 1.60, (1, 2)), (33, 1.52, (1, 2)),
                                                           (33, 1.52, (2, 1)), (133, 1.52, (1, 2)), (34, 1.52, (1, 2))]))
def test_a_methyl_group_in_one_part_and_a_methylene_group_in_the_other_agree_with_shelxl(mn, d4a, parts, tmp_path):
    """The ethyl and methyl of a disorder: CH2 (AFIX 23) in PART a counts C2 and C4A, the CH3 of PART b counts C2 only (AFIX 137 where C4A is
    the farther of the two)."""
    agrees_with_h(mn, tmp_path, *parts, with_ch2=True, d4a=d4a)


@pytest.mark.parametrize("mn,d4a,with_ch2", slow_after_first([(137, 1.40, False), (138, 1.45, False), (137, 1.45, True), (138, 1.45, True),
                                                            (147, 1.38, False), (148, 1.38, False), (87, 1.40, False), (88, 1.40, False),
                                                            # C4A 0.0002 A nearer than C2, and (147: 1.43 A both) 0.0001 A further
                                                            (137, 1.5198, False), (137, 1.5198, True), (147, 1.43, False)]))
def test_a_torsion_angle_where_a_bond_of_another_part_is_nearer_agrees_with_shelxl(mn, d4a, with_ch2, tmp_path):
    """The bond of C3 that the group counts is not the nearest (C4A of the other PART is nearer): SHELXL refines the torsion angle about
    C3-C4A and takanawa does the same (docs/findings/cif-inputs.md, 2.1.5)."""
    agrees_with_h(mn, tmp_path, with_ch2=with_ch2, d4a=d4a, cycles=(0, 30))


def h_distance(tmp_path):
    """The largest distance (A) between the H atoms of the .res files of shelxl and of takanawa in a comparison made in `tmp_path`."""
    sites = []
    for program in ("shelxl", "takanawa"):
        read = insfile.read((tmp_path / program / "x.res").read_text(encoding="latin-1"), apply_shared=False)
        sites.append({a.label: [c.written for c in a.site] for a in read.atoms if a.element == "H"})
    return max(UC.distance(tuple(sites[0][name]), tuple(sites[1][name])) for name in sites[0])


@pytest.mark.parametrize("mn,d4a", slow_after_first([(137, 1.5198), (137, 1.5202), (147, 1.4296), (147, 1.4303)]))
def test_the_axis_of_a_torsion_angle_is_the_nearer_of_two_bonds_that_differ_by_0_0002_a(mn, d4a, tmp_path):
    """C2 (counted) and C4A (PART 1) at about the same distance from C3: three cycles move the H atoms of takanawa to where those of
    shelxl are (with the other bond as the axis they are about 0.1 A apart: docs/findings/cif-inputs.md, 2.1.5).  The atoms agree to
    0.01 A here, as the groups of a CH3 do in their first cycles."""
    neigh, groups, parent = left_out(mn, d4a=d4a)
    hkl = model_data_h(rig(neigh, groups, parent), seed=2)
    turned = [dict(g, t0=g["t0"] + 8.0) for g in groups]
    compare.compare(rig(neigh, turned, parent).replace("L.S. 0", "L.S. 3"), hkl, tmp_path, name="x", mem="2g")
    assert h_distance(tmp_path) < 0.01


@pytest.mark.parametrize("mn,d4a,with_ch2,others", slow_after_first([
    (137, 1.52, False, ()), (137, 1.52, True, ()), (147, 1.43, False, ()),
    # two bonds that are left out, both nearer than C2
    (137, 1.45, False, (("C4B", 3, 2, 1.45),))]))
def test_a_torsion_angle_about_bonds_that_differ_by_a_few_times_0_00001_a_agrees_with_shelxl(mn, d4a, with_ch2, others, tmp_path):
    """The two nearest bonds of C3 (O3) differ by 0.000026 to 0.00011 A, more than the rounding of SHELXL's distances in this cell
    (`torsion_axis.as_near`: 0.000012 A): both programs turn about the nearer one (docs/findings/cif-inputs.md, 2.1.5)."""
    neigh, groups, parent = left_out(mn, with_ch2=with_ch2, d4a=d4a)
    neigh = neigh + list(others)
    assert not build.build(rig(neigh, groups, parent)).axis_warnings
    hkl = model_data_h(rig(neigh, groups, parent), seed=2 if mn // 10 == 1 else 1)
    for c in (0, 30):
        turned = [dict(g, t0=g["t0"] + 8.0) if g.get("coords") and c else g for g in groups]
        agrees(rig(neigh, turned, parent).replace("L.S. 0", "L.S. %d" % c), hkl, tmp_path / ("ls%d" % c))


def mirror_parent(cycles, t0, elevation, turned=0.0):
    """P m with C3 on the mirror y = 0, the counted atom C2 (and its substituent C2S) in the mirror, and C4A of PART 1 outside it at
    1.40 A from C3: C4A and its image are equally near, nearer than C2.  A CH3 (AFIX 137) of PART 2 with the torsion angle `t0`, `turned`
    degrees from it in the input of a refinement; `elevation`: the angle of C3-C4A out of the mirror."""
    rng = random.Random(5)
    centre = np.array([3.0, 0.0, 4.6])

    def in_mirror():
        u = aniso(rng, 0.04)
        return u[:3] + [0.0, u[4], 0.0]

    def unit(v):
        return np.array(v) / np.linalg.norm(v)
    c2 = centre + 1.52 * unit([1.0, 0.0, 0.2])
    c2s = c2 + 1.52 * unit([0.35, 0.0, 0.94])
    out = math.radians(elevation)
    c4a = centre + 1.40 * np.array([-0.5 * math.cos(out), math.sin(out), -0.866 * math.cos(out)])
    c4as = c4a + 1.52 * unit([-0.9, 0.4, 0.17])
    lines = header(symmetry=("LATT -1", "SYMM X, -Y, Z"), unit="UNIT 8 12 2 2", cycles=cycles, fvar="FVAR %.5f" % OSF)
    lines += [atom_line("C3", 1, frac(centre), "10.50000", in_mirror()), "PART 2", "AFIX 137"]
    for i, name in enumerate(NAMES_OF_M[13]):
        site = nerf(c2s, c2, centre, H_LENGTH[13], 109.5, t0 + turned + 120.0 * i)
        lines.append("%-5s 2 %9.5f %9.5f %9.5f 10.50000 -1.5" % (name, *frac(site)))
    lines += ["AFIX 0", "PART 0", atom_line("C2", 1, frac(c2), "10.50000", in_mirror()),
              atom_line("C2S", 1, frac(c2s), "10.50000", in_mirror()), "PART 1",
              atom_line("C4A", 1, frac(c4a), "10.50000", aniso(rng, 0.04)), atom_line("C4AS", 1, frac(c4as), "10.50000", aniso(rng, 0.04)),
              "PART 0"]
    return "\n".join(lines + ["HKLF 4", "END", ""])


@pytest.mark.parametrize("t0,elevation", slow_after_first([(40.0, 50.0), (60.0, 25.0)]))
def test_a_torsion_angle_about_a_bond_or_its_mirror_image_agrees_with_shelxl_but_for_the_names_of_the_h_atoms(t0, elevation, tmp_path):
    """The bonds of C3 to C4A and to the image of C4A are equally long and nearer than C2: takanawa turns about the first and warns
    (docs/findings/cif-inputs.md, 2.1.5).  SHELXL takes one of the two; if it is the image, its H atoms are the mirror images of those of
    takanawa (H3C, H3D, H3E change places), which are the same places of the crystal, each with its image at half occupancy.  All but the
    coordinates of the H atoms, and x and z (the origin floats along them) with their su, agree."""
    ins = mirror_parent(30, t0, elevation, turned=8.0)
    assert len(build.build(ins).axis_warnings) == 1
    result = compare.compare(ins, model_data_h(mirror_parent(0, t0, elevation), seed=2), tmp_path, name="x", mem="2g")
    others = [r for r in result.failures if not POLAR.match(r.item) and not re.match(r"H\w* position", r.item)]
    assert not others, compare.format_comparison(result)
    sites = []
    for program in ("shelxl", "takanawa"):
        read = insfile.read((tmp_path / program / "x.res").read_text(encoding="latin-1"), apply_shared=False)
        sites.append([np.array([c.written for c in a.site]) for a in read.atoms if a.element == "H"])
    for site in sites[0]:
        assert min(UC.distance(tuple(site), tuple(other * np.array([1.0, y, 1.0]))) for other in sites[1] for y in (1.0, -1.0)) < 0.001


@pytest.mark.parametrize("mn", slow_after_first([37, 38]))
def test_a_methyl_group_of_afix_37_with_coordinates_and_a_nearer_bond_agrees_with_shelxl(mn, tmp_path):
    neigh, groups, parent = left_out(mn, d4a=1.40)
    agrees_from_an_offset(neigh, [dict(g, coords=True, x="C2", t0=-40.0) for g in groups], tmp_path, parent)


def moved_to_the_image(ins, names):
    """`ins` with the atoms `names` moved to their images through the centre of inversion (the same structure in P-1)."""
    lines = []
    for line in ins.split("\n"):
        words = line.split()
        if words and words[0] in names:
            line = "%-5s %s %9.5f %9.5f %9.5f %s" % (words[0], words[1], *(1.0 - float(w) for w in words[2:5]), " ".join(words[5:]))
        lines.append(line)
    return "\n".join(lines)


@pytest.mark.slow
@pytest.mark.parametrize("name", ["C4A", "C2"])
def test_a_torsion_angle_about_a_bond_to_a_symmetry_equivalent_agrees_with_shelxl(name, tmp_path):
    neigh, groups, parent = left_out(137, d4a=1.40)
    hkl = model_data_h(rig(neigh, groups, parent))
    for c in (0, 30):
        turned = [dict(g, t0=g["t0"] + 8.0) if c else g for g in groups]
        ins = moved_to_the_image(rig(neigh, turned, parent), (name, name + "S"))
        agrees(ins.replace("L.S. 0", "L.S. %d" % c), hkl, tmp_path / ("ls%d" % c))


def agrees_from_an_offset(neigh, groups, tmp_path, parent="C"):
    """L.S. 0 and, from the torsion angle turned by 8 degrees, L.S. 30 for the groups `groups` (with coordinates) on C3."""
    hkl = model_data_h(rig(neigh, groups, parent))
    for c in (0, 30):
        turned = [dict(g, t0=g["t0"] + 8.0) if c else g for g in groups]
        agrees(rig(neigh, turned, parent).replace("L.S. 0", "L.S. %d" % c), hkl, tmp_path / ("ls%d" % c))


@pytest.mark.parametrize("neigh,part", slow_after_first([
    # two bonds left out, of which the nearest one decides
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.40), ("C4B", 3, 2, 1.45)], 2),
    ([("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.45), ("C4B", 3, 2, 1.40)], 2),
    # a group in PART 0 counts C2 (PART 1, the lowest) and not C4A (PART 2), which is nearer
    ([("C2", 1, 0, 1.52), ("C4A", 2, 1, 1.40)], 0)]))
def test_a_torsion_angle_with_a_nearer_bond_left_out_by_other_parts_agrees_with_shelxl(neigh, part, tmp_path):
    agrees_from_an_offset(neigh, [dict(part=part, m=13, n=7, names=NAMES_OF_M[13], coords=True, x="C2", t0=-40.0)], tmp_path)


def parameters_differ_by(result, count):
    """Everything agrees but the number of parameters, which is `count` more than shelxl's."""
    assert [r.item for r in result.failures] == (["parameters"] if count else []), compare.format_comparison(result)
    numbers = row(result, "parameters")
    assert numbers.takanawa - numbers.shelxl == count, (numbers.shelxl, numbers.takanawa)


@pytest.mark.parametrize("m,n,parent", slow_after_first([(13, 7, "C"), (14, 7, "O"), (2, 4, "C"), (3, 4, "C"), (8, 4, "O"), (9, 3, "C"),
                                                         (13, 8, "C"), (3, 7, "C")]))
def test_two_groups_on_one_parent_agree_with_shelxl_but_for_the_number_of_parameters(m, n, parent, tmp_path):
    """The groups of PART 1 and PART 2 on a parent where a bond is left out: each refines its own distance or torsion angle (the bond of
    the one is nearer than that of the other); SHELXL counts fewer parameters for the second group (docs/findings/cif-inputs.md, 2.1.2)."""
    k = 1 if m in (3, 8, 13, 14) else 2
    d = BOND_OF_M[m]
    neigh = [("C4A", 1, 0, d - 0.02), ("C4B", 2, 1, d + 0.02)] if k == 1 else [("C2", 0, 0, 1.52), ("C4A", 1, 1, 1.50), ("C4B", 2, 2, 1.54)]
    g = dict(m=m, n=n, names=NAMES_OF_M[m], coords=m in (3, 8, 13, 14), t0=-40.0)
    groups = [dict(g, part=1, x="C4A"), dict(g, part=2, x="C4B", names=[x.replace("3", "4") for x in NAMES_OF_M[m]], t0=-10.0)]
    hkl = model_data_h(rig(neigh, groups, parent), noise=0.02)
    for c in (0, 30):
        turned = [dict(x, t0=x["t0"] + 8.0) if x["coords"] and c else x for x in groups]
        ins = rig(neigh, turned, parent).replace("L.S. 0", "L.S. %d" % c)
        parameters_differ_by(compare.compare(ins, hkl, tmp_path / ("ls%d" % c), name="x", mem="2g"), {3: 0, 4: 1, 7: 1, 8: 2}[n])


@pytest.mark.parametrize("a,b", slow_after_first([(1, -1), (-1, 1)]))
@pytest.mark.parametrize("mn", [23, 24])
def test_the_part_and_the_negative_part_of_one_number_are_two_parts_as_in_shelxl(mn, a, b, tmp_path):
    """PART 1 and PART -1 on the neighbours and on the groups: each group counts PART 0 and its own PART with its sign."""
    neigh = [("C2", 0, 0, 1.52), ("C4A", a, 1, 1.52), ("C4B", b, 2, 1.52)]
    m, n = divmod(mn, 10)
    groups = [dict(part=a, m=m, n=n, names=["H3A", "H3B"]), dict(part=b, m=m, n=n, names=["H4A", "H4B"])]
    hkl = model_data_h(rig(neigh, groups), noise=0.02)
    for c in (0, 30):
        ins = rig(neigh, groups).replace("L.S. 0", "L.S. %d" % c)
        parameters_differ_by(compare.compare(ins, hkl, tmp_path / ("ls%d" % c), name="x", mem="2g"), 1 if n == 4 else 0)


@pytest.mark.parametrize("mn", slow_after_first([147, 37, 87]))
def test_hfix_on_a_parent_with_a_nearer_bond_of_another_part_ends_where_shelxl_does(mn, tmp_path):
    """HFIX for a group that turns (no coordinates, PART 0): the bonds to C2 (PART 1, counted) and C4A (PART 2, nearer, a little off the
    direction of a tetrahedron, where no hydrogen atom lies on the line C3-C4A).  The start (the torsion search) differs as for any HFIX
    group; the refined model agrees (L.S. 80).  (SHELXL's angle does not converge for every geometry: docs/findings/cif-inputs.md, 2.1.5.)"""
    m = mn // 10
    parent = "O" if mn in (87, 147) else "C"
    d = BOND_OF_M[m]
    neigh = [("C2", 1, 0, d), ("C4A", 2, (1, (0.35, 0.0, 0.2)), d - (0.05 if parent == "O" else 0.12))]
    group = dict(part=0, m=m, n=mn % 10, names=NAMES_OF_M[m], coords=True, x="C2", t0=-40.0)
    truth = rig(neigh, [group], parent)
    hkl = model_data_h(truth, noise=0.02)
    lines = rig(neigh, [dict(group, coords=False)], parent).split("\n")
    first = next(k for k, line in enumerate(lines) if line.startswith("AFIX %d" % mn))
    last = next(k for k in range(first, len(lines)) if lines[k] == "AFIX 0")
    lines = lines[:first - 1] + lines[last + 2:]        # (the lines of the group and the PART lines around it)
    lines.insert(lines.index("UNIT 14 20 2 2") + 1, "HFIX %d %s3" % (mn, parent))
    # the scale of the data: with a wrong one the difference map of the torsion search is wrong
    ins = "\n".join(lines).replace("FVAR %.5f" % OSF, "FVAR %.5f" % scale_of(truth, hkl)).replace("L.S. 0", "L.S. 80")
    agrees(ins, hkl, tmp_path)


def far_atoms(case):
    """(neighbours, BIND lines) of an AFIX 43 group in PART 0 on C3 with its two bonds of 1.40 A and two atoms 1.95 A away (further than the
    aromatic CH counts: 0.3 A beyond the last of two) in PARTs that make no difference to the groups: SHELXL has 2 bonds for the group."""
    near = [("C2", 0, 0, 1.40), ("C1", 0, 1, 1.40)]
    return {
        "two-parts": (near + [("C4A", 1, 2, 1.95), ("C4B", 2, 3, 1.95)], []),
        "bind": (near + [("C4A", 1, 2, 1.95), ("C4B", 2, 3, 1.95)], ["BIND 1 2"]),
        "bind-partial": (near + [("C4A", 1, 2, 1.95), ("C4B", 3, 3, 1.95)], ["BIND 1 2"]),
        "plus-and-minus": (near + [("C4A", 1, 2, 1.95), ("C4B", -1, 3, 1.95)], []),
        "bind-negative": (near + [("C4A", -1, 2, 1.95), ("C4B", -2, 3, 1.95)], ["BIND -1 -2"]),
    }[case]


@pytest.mark.parametrize("case", slow_after_first(["two-parts", "bind", "bind-partial", "plus-and-minus", "bind-negative"]))
def test_bonds_that_are_too_far_to_count_in_any_part_change_nothing(case, tmp_path):
    """Where the bonds of the other PARTs are 0.55 A longer than the two of an aromatic CH, the count is the same whatever the PARTs and
    the BIND (also those takanawa cannot match where a bond counts: a negative number, a PART that is linked without all the PARTs of the
    parent, the PARTs n and -n of one number): the group is taken as it was."""
    neigh, binds = far_atoms(case)
    groups = [dict(part=0, m=4, names=["H3"])]
    agrees(rig(neigh, groups, extra=binds), model_data(rig(neigh, [])), tmp_path)


@pytest.mark.parametrize("where,groups_in", slow_after_first([(w, g) for g in ("n", "0") for w in ("near", "far")]))
def test_a_methylene_group_takes_the_nearer_of_the_bonds_of_part_0_and_of_the_lowest_part(where, groups_in, tmp_path):
    """AFIX 93 plane: of the bond to C2 (PART 0) and the bonds to C4A (PART 1) and C4B (PART 2) a group in PART 1, in PART 2 or in PART 0
    counts the nearer of PART 0 and of its PART (the lowest for PART 0), not the one of the PART: the nearer one decides, either way.
    L.S. 0 and 6."""
    d0, d1 = {"near": (1.38, 1.45), "far": (1.52, 1.38)}[where]
    neigh = [("C2", 0, 0, d0), ("C4A", 1, 1, d1), ("C4B", 2, 2, d1)]
    groups = [dict(part=1, m=9, names=["H3A", "H3B"]), dict(part=2, m=9, names=["H3C", "H3D"])] if groups_in == "n" else [
        dict(part=0, m=9, names=["H3A", "H3B"])]
    hkl = model_data(rig(neigh, []))
    agrees(rig(neigh, groups), hkl, tmp_path / "ls0")
    agrees(rig(neigh, groups).replace("L.S. 0", "L.S. 6"), hkl, tmp_path / "ls6")


# two groups on C3 in PART 1 and PART 2 that count different bonds of PART 0: the =CH2 of PART 1 has C2 (1.42) nearer than C4A (1.50), the
# one of PART 2 has C4B (1.35) nearer than C2
CH2_PAIR = [dict(part=1, m=9, names=["H3A", "H3B"]), dict(part=2, m=9, names=["H3C", "H3D"])]


@pytest.mark.parametrize("d2,da,db", slow_after_first([(1.42, 1.50, 1.35), (1.42, 1.35, 1.50), (1.50, 1.42, 1.35), (1.35, 1.42, 1.50)]))
def test_groups_of_two_parts_that_count_different_bonds_of_part_0_agree_with_shelxl(d2, da, db, tmp_path):
    """C2 (PART 0), C4A (PART 1) and C4B (PART 2) with a =CH2 in PART 1 and in PART 2: each takes the nearest of the bonds it counts,
    whether or not the other counts it too (L.S. 0 and 6)."""
    neigh = [("C2", 0, 0, d2), ("C4A", 1, 1, da), ("C4B", 2, 2, db)]
    hkl = model_data(rig(neigh, []))
    agrees(rig(neigh, CH2_PAIR), hkl, tmp_path / "ls0")
    agrees(rig(neigh, CH2_PAIR).replace("L.S. 0", "L.S. 6"), hkl, tmp_path / "ls6")


# ------------------------------------------------------------------ G: the substituent of X that a group is oriented by

GHOST_SITES = (np.array([2.6, 3.1, 4.2]), np.array([2.6, 3.1, 4.2]) + 1.52 * np.array([1.0, 0.0, 0.0]),
               np.array([2.6, 3.1, 4.2]) + 1.52 * np.array([-0.35, 0.94, 0.0]))


def chain_site(distance, torsion, angle=112.0):
    """The site of a substituent of X2 in `substituent_chain`."""
    p3, x2, ghost = GHOST_SITES
    return nerf(ghost, p3, x2, distance, angle, torsion)


def substituent_chain(group, a, b, dA, dB, hfix=None, binds=(), z=None, only_b=False, torsions=(170.0, 65.0), angle=112.0, parent="C"):
    """P3 (PART 0, the parent of `group`) bonded to X2 (PART 0), which has the substituents C3A (PART a, distance dA) and C3B (PART b, dB),
    at torsion angles of 170 and 65 degrees about the bond P3-X2 (a group that is oriented by the one or the other has its hydrogen atoms
    turned by 105 degrees); `z`: a third substituent of PART 0 at that distance; `only_b`: no C3A."""
    rng = random.Random(5)
    p3 = np.array([2.6, 3.1, 4.2])
    x2 = p3 + 1.52 * np.array([1.0, 0.0, 0.0])
    ghost = p3 + 1.52 * np.array([-0.35, 0.94, 0.0])
    lines = header(list(binds))
    if hfix:
        lines.insert(lines.index("UNIT 14 20 2 2") + 1, hfix)
    lines.append(atom_line("P3", 4 if parent == "O" else 1, frac(p3), "11.0", aniso(rng, 0.04)))
    lines += group
    lines.append(atom_line("X2", 1, frac(x2), "11.0", aniso(rng, 0.04)))
    if z:
        lines.append(atom_line("X2Z", 1, frac(nerf(ghost, p3, x2, z, 112.0, 185.0)), "11.0", aniso(rng, 0.04)))
    for name, part, distance, torsion in (("C3A", a, dA, torsions[0]), ("C3B", b, dB, torsions[1])):
        if name == "C3A" and only_b:
            continue
        lines += ["PART %d" % part, atom_line(name, 1, frac(nerf(ghost, p3, x2, distance, angle, torsion)), PART_SOF[part], aniso(rng, 0.04)), "PART 0"]
    return "\n".join(lines + ["HKLF 4", "END", ""])


def hydrogens_in(part, m, names, sites=None):
    """The group of AFIX m3 in PART `part`; with `sites` (Cartesian) the hydrogen atoms have their coordinates."""
    if sites is not None:
        return (["PART %d" % part, "AFIX %d3" % m] + ["%-4s 2 %9.5f %9.5f %9.5f %s -1.5" % (n, *frac(site), PART_SOF[part])
                                                       for n, site in zip(names, sites)] + ["AFIX 0", "PART 0"])
    return _hydrogens_in(part, m, names)


def _hydrogens_in(part, m, names):
    return ["PART %d" % part, "AFIX %d3" % m] + ["%-4s 2 0 0 0 %s -1.5" % (n, PART_SOF[part]) for n in names] + ["AFIX 0", "PART 0"]


SUBSTITUENTS = [(1, 2, 1.50, 1.54), (1, 2, 1.54, 1.50), (2, 1, 1.50, 1.54), (2, 1, 1.54, 1.50)]


@pytest.mark.parametrize("m,names,part,a,b,dA,dB", slow_after_first(
    [(m, names, part, *case) for m, names in ((3, ["H3A", "H3B", "H3C"]), (9, ["H3A", "H3B"])) for part in (1, 0) for case in SUBSTITUENTS]))
def test_the_substituent_of_x_that_a_group_in_part_n_is_oriented_by_is_one_of_part_0_and_part_n(m, names, part, a, b, dA, dB, tmp_path):
    """The CH3 (AFIX 33) staggers on, and the =CH2 (AFIX 93) lies in the plane of, the nearest substituent of X of PART 0 and of the PART
    of the group; for a group in PART 0 the nearest of every PART (C3A and C3B are in PARTs 1 and 2, or 2 and 1, at 1.50 and 1.54 A or
    the other way round).  L.S. 0: the positions of the hydrogen atoms."""
    ins = substituent_chain(hydrogens_in(part, m, names), a, b, dA, dB)
    agrees(ins, model_data(ins, seed=2 if m == 9 else 1), tmp_path)        # (R1(all) of the =CH2 at the rounding of the 4th digit)


@pytest.mark.slow
@pytest.mark.parametrize("name,kwargs", [
    ("bind-1-2", dict(a=1, b=2, dA=1.54, dB=1.50, binds=["BIND 1 2"])),                  # BIND adds PART 2 to PART 1: C3B (nearer) counts
    ("bind-1-3", dict(a=1, b=2, dA=1.54, dB=1.50, binds=["BIND 1 3"])),                  # a BIND to a PART that has no atom: no change
    ("negative", dict(a=-1, b=-2, dA=1.54, dB=1.50, part=-1)),                           # PART -1: its own PART and 1, not PART -2
    ("negative-2", dict(a=-2, b=-1, dA=1.50, dB=1.54, part=-1)),
    ("zero-nearer", dict(a=1, b=2, dA=1.50, dB=1.54, z=1.46)),
    ("zero-farther", dict(a=1, b=2, dA=1.54, dB=1.50, z=1.60)),                          # C3A (PART 1) is the nearest of PART 0 and PART 1
])
def test_the_substituent_of_x_with_bind_negative_parts_and_a_substituent_of_part_0(name, kwargs, tmp_path):
    kwargs = dict(kwargs)
    part = kwargs.pop("part", 1)
    ins = substituent_chain(hydrogens_in(part, 3, ["H3A", "H3B", "H3C"]), **kwargs)
    agrees(ins, model_data(ins), tmp_path)


@pytest.mark.parametrize("code", ["HFIX 33 P3", pytest.param("HFIX 93 P3", marks=pytest.mark.slow)])
def test_the_substituent_of_x_for_hfix_is_the_nearest_of_every_part(code, tmp_path):
    """HFIX puts its hydrogen atoms in PART 0 (docs/findings/hfix.md): the nearest substituent of any PART."""
    for a, b, dA, dB in SUBSTITUENTS[:2]:
        ins = substituent_chain([], a, b, dA, dB, hfix=code)
        agrees(ins, model_data(ins), tmp_path / ("%d%d_%s_%s" % (a, b, dA, dB)))


@pytest.mark.parametrize("m,names,part,text", [
    (3, ["H3A", "H3B", "H3C"], 1, "H3A^a NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (9, ["H3A", "H3B"], 1, "BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO X2"),
    (3, ["H3A", "H3B", "H3C"], 0, None),
    (9, ["H3A", "H3B"], 0, None)])
def test_a_group_in_part_n_whose_x_has_a_substituent_in_another_part_only_stops_as_shelxl_does(m, names, part, text, tmp_path):
    """C3B (PART 2) is the only substituent of X: a CH3 or =CH2 in PART 1 has none (the stop of shelxl, with the first hydrogen atom
    named for the CH3), a group in PART 0 has it."""
    ins = substituent_chain(hydrogens_in(part, m, names), 1, 2, 1.50, 1.50, only_b=True)
    r = stop.run_both(tmp_path, ins, model_data(ins))
    stars = listed_stars(r)
    assert stars["takanawa"] == stars["shelxl"], stars
    if text is None:
        assert not stars["shelxl"]
    else:
        assert stars["shelxl"][0].startswith("** " + text), stars
        assert r["takanawa"]["fcf"] == r["shelxl"]["fcf"], (r["takanawa"]["fcf"], r["shelxl"]["fcf"])


@pytest.mark.parametrize("part,a,b,dA,dB", slow_after_first([(part, a, b, dA, dB) for part in (1, 2) for a, b in ((1, 2), (2, 1))
                                                              for dA, dB in ((1.50, 1.54), (1.54, 1.50))]))
def test_a_hydroxyl_group_in_part_n_is_turned_from_a_substituent_of_part_0_or_its_part(part, a, b, dA, dB, tmp_path):
    """AFIX 83 (no coordinates) on O3, bonded to X2 whose two substituents are in the plane of X2 (trans, C3A, and cis, C3B): the torsion
    angle is found from the substituent of the PART of the group, 0 or 180 degrees from it, where the number of substituents that decides
    that the candidates are in the plane counts those of every PART.  L.S. 0 (the data are those of the group at the staggered place)."""
    kwargs = dict(a=a, b=b, dA=dA, dB=dB, torsions=(180.0, 0.0), angle=120.0, parent="O")
    own = chain_site(dA if a == part else dB, 180.0 if a == part else 0.0, 120.0)
    p3, x2, _ = GHOST_SITES
    site = nerf(own, x2, p3, 0.82, 109.5, 180.0)
    true = substituent_chain(hydrogens_in(part, 8, ["H3A"], [site]), **kwargs)
    ins = substituent_chain(hydrogens_in(part, 8, ["H3A"]), **kwargs)
    agrees(ins, model_data_h(true), tmp_path)


# ------------------------------------------------------------------ H: the signs of PART and BIND, atoms too far in PART 1 and -1, an X on an EXYZ site

SIGNED_SUBSTITUENTS = [
    # (kwargs of substituent_chain, the PART of the group): C3A (PART a) is farther than C3B (PART b) in the first four
    ("bind-1-2-does-not-link-minus-1", dict(a=-1, b=2, dA=1.54, dB=1.50, binds=["BIND 1 2"]), -1),
    ("bind-minus-1-2-links-minus-1-and-2", dict(a=-1, b=2, dA=1.54, dB=1.50, binds=["BIND -1 2"]), -1),
    ("bind-minus-1-minus-2", dict(a=-1, b=-2, dA=1.54, dB=1.50, binds=["BIND -1 -2"]), -1),
    ("part-1-does-not-take-minus-1", dict(a=-1, b=1, dA=1.50, dB=1.54), 1),
    ("bind-1-minus-2-links-1-and-minus-2", dict(a=1, b=-2, dA=1.54, dB=1.50, binds=["BIND 1 -2"]), 1),
    ("bind-minus-1-1", dict(a=-1, b=1, dA=1.54, dB=1.50, binds=["BIND -1 1"]), -1),
]


@pytest.mark.parametrize("name,kwargs,part", slow_after_first(SIGNED_SUBSTITUENTS))
def test_the_substituent_of_x_takes_the_signs_of_the_part_and_of_bind_as_written(name, kwargs, part, tmp_path):
    """A CH3 in PART g is staggered on the nearest substituent of X in PART 0, PART g and the PARTs that a BIND links to g with the signs
    it is written with: PART 1 and PART -1 are two PARTs (a group in PART 1 does not take a nearer substituent of PART -1), `BIND 1 2` does
    not link PART -1 and PART 2, `BIND -1 2` does (docs/findings/cif-inputs.md, 2.1.4).  L.S. 0."""
    ins = substituent_chain(hydrogens_in(part, 3, ["H3A", "H3B", "H3C"]), **kwargs)
    agrees(ins, model_data(ins), tmp_path)


@pytest.mark.slow
@pytest.mark.parametrize("name,kwargs,part", [item for item in SIGNED_SUBSTITUENTS if item[0] in ("bind-1-2-does-not-link-minus-1", "part-1-does-not-take-minus-1")])
def test_the_plane_of_a_methylene_group_takes_the_signs_of_the_part_and_of_bind_as_written(name, kwargs, part, tmp_path):
    ins = substituent_chain(hydrogens_in(part, 9, ["H3A", "H3B"]), **kwargs)
    agrees(ins, model_data(ins, seed=2), tmp_path)


@pytest.mark.parametrize("m", [2, pytest.param(1, marks=pytest.mark.slow)])
def test_a_group_in_part_0_with_atoms_of_part_1_and_part_minus_1_too_far_to_count_is_taken_as_it_was(m, tmp_path):
    """AFIX 23 (13) in PART 0 on a parent with the bonds that it needs in PART 0 and two atoms 1.95 A away in PART 1 and PART -1: smtbx
    saw the atom of PART -1 and of PART 1 in the conformer of the group and stopped (InvalidConstraint); the bonds that no group counts
    are out of the table whatever the PART.  L.S. 0."""
    if m == 2:
        neigh = [("C2", 0, 0, 1.52), ("C1", 0, 1, 1.52), ("C4A", 1, 2, 1.95), ("C4B", -1, 3, 1.95)]
        names = ["H3A", "H3B"]
    else:
        neigh = [("C2", 0, 0, 1.52), ("C1", 0, 1, 1.52), ("C0", 0, 2, 1.52), ("C4A", 1, 3, 1.95), ("C4B", -1, (3, PERT), 1.95)]
        names = ["H3"]
    agrees(rig(neigh, [dict(part=0, m=m, names=names)]), model_data(rig(neigh, []), seed=2 if m == 1 else 1), tmp_path)


def mixed_site(group, cycles):
    """P3 (PART 0, with `group`) bonded to X, a site of C1 (PART 1) and N1 (PART 2) that EXYZ ties (EADP shares the U), each with a
    substituent of its PART (C1S at 1.50 A, N1S at 1.54 A at other torsion angles about the bond P3-X)."""
    rng = random.Random(5)
    p3 = np.array([2.6, 3.1, 4.2])
    x2 = p3 + 1.52 * np.array([1.0, 0.0, 0.0])
    ghost = p3 + 1.52 * np.array([-0.35, 0.94, 0.0])
    lines = header(["EXYZ C1 N1", "EADP C1 N1"], cycles=cycles)
    lines.append(atom_line("P3", 1, frac(p3), "11.0", aniso(rng, 0.04)))
    lines += group
    for part, name, sfac, follower, distance, torsion in ((1, "C1", 1, "C1S", 1.50, 170.0), (2, "N1", 3, "N1S", 1.54, 65.0)):
        lines += ["PART %d" % part, atom_line(name, sfac, frac(x2), PART_SOF[part], aniso(rng, 0.04)),
                  atom_line(follower, 1, frac(nerf(ghost, p3, x2, distance, 112.0, torsion)), PART_SOF[part], aniso(rng, 0.04))]
    return "\n".join(lines + ["PART 0", "HKLF 4", "END", ""])


@pytest.mark.parametrize("m,part", slow_after_first([(3, 1), (3, 2), (3, 0), (9, 0), (9, 1), (9, 2)]))
def test_a_group_on_x_that_is_a_site_of_two_parts_takes_the_atom_and_the_substituent_of_the_parts_it_counts(m, part, tmp_path):
    """X is a site of C1 (PART 1) and N1 (PART 2): a CH3 or =CH2 in PART 1 counts C1 and its substituent, in PART 2 N1 and its substituent,
    in PART 0 the atom of the lowest PART (a `ValueError` where two atoms were at X).  EXYZ needs L.S. >= 1 in takanawa: 4 cycles."""
    group = hydrogens_in(part, m, ["H3A", "H3B", "H3C"] if m == 3 else ["H3A", "H3B"])
    ins = mixed_site(group, 4)
    agrees(ins, model_data(ins, seed=2 if m == 9 else 1), tmp_path)


@pytest.mark.parametrize("a,b", [(1, 2)])
def test_a_methyl_group_in_part_n_refined_four_cycles_agrees_with_shelxl(a, b, tmp_path):
    """CH3 (AFIX 33) in PART 1 on a parent whose X has the substituent of PART 2 nearer than that of PART 1: refined (L.S. 4; the U of two
    cycles are not converged enough to be compared), not only L.S. 0."""
    ins = substituent_chain(hydrogens_in(a, 3, ["H3A", "H3B", "H3C"]), a, b, 1.54, 1.50)
    agrees(ins.replace("L.S. 0", "L.S. 4"), model_data(ins), tmp_path)


@pytest.mark.slow
@pytest.mark.parametrize("mn,cycles", [(137, 12), (137, 40), (147, 12), (138, 12), (148, 12)])
def test_the_ordinary_disordered_group_that_refines_its_torsion_angle_agrees_with_shelxl_but_for_the_number_of_parameters(mn, cycles, tmp_path):
    """AFIX 137 (147, 138, 148) in PART 1 and in PART 2 on a parent that is bonded to its X in PART 0 only: no bond of the parent is left out,
    so nothing is refused.  The torsion angles that the two programs refine are the same (the groups do not share one: the angle of PART 2
    ends 16 degrees from where the start put it relative to PART 1), the statistics and the sites agree; shelxl counts one parameter fewer
    (31 / 30 for 137 and 147, two fewer for 138 and 148: the second number is the one of the table), docs/findings/cif-inputs.md, 2.1.2."""
    m, n = divmod(mn, 10)
    parent, x = ("O", 1.43) if m == 14 else ("C", 1.52)
    neigh = [("C2", 0, 0, x)]
    names = (["H3A"], ["H3B"]) if m == 14 else (["H3A", "H3B", "H3C"], ["H3D", "H3E", "H3F"])
    starts = (-40.0, 20.0) if m == 13 else (100.0, -50.0)
    truth = (starts[0], starts[1] + 20.0)
    group = [dict(part=1, m=m, n=n, names=names[0], coords=True, x="C2"), dict(part=2, m=m, n=n, names=names[1], coords=True, x="C2")]
    hkl = model_data_h(rig(neigh, [dict(g, t0=t) for g, t in zip(group, truth)], parent))
    ins = rig(neigh, [dict(g, t0=t + 8.0) for g, t in zip(group, starts)], parent).replace("L.S. 0", "L.S. %d" % cycles)
    result = compare.compare(ins, hkl, tmp_path, name="x", mem="2g")
    assert [r.item for r in result.failures] == ["parameters"], compare.format_comparison(result)
    count = row(result, "parameters")
    assert count.takanawa - count.shelxl == (2 if n == 8 else 1), (count.shelxl, count.takanawa)


# ------------------------------------------------------------------ H: the substituent of X that orients a CH3, =CH2 or OH (2.1.4)

OR_P = np.array([0.8, 0.5, 0.2]) / np.linalg.norm([0.8, 0.5, 0.2])      # from X to P
OR_N = np.cross(OR_P, [0.0, 0.0, 1.0]) / np.linalg.norm(np.cross(OR_P, [0.0, 0.0, 1.0]))
OR_B = np.cross(OR_P, OR_N)
OR_SFAC = {"C": 1, "N": 3, "O": 4}


def in_line(cosine, d, dp=1.5):
    """The angle P-X-Z (degrees) at which the cosine of the angle X-P-Z, with P at `dp` and Z at `d` from X, is `cosine`."""
    f = lambda a: (dp - d * math.cos(a)) / math.sqrt(dp ** 2 + d ** 2 - 2 * dp * d * math.cos(a)) - cosine
    lo, hi = math.radians(90), math.radians(179.99)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return math.degrees(0.5 * (lo + hi))


def orient_ins(subs, m="33", coordinates=False, parent="C", dp=1.5, hfix=None):
    """P (C3, O3 for an OH) bonded to X2 at `dp`, and the substituents of X2 `subs`: (element, angle P-X-Z in degrees, azimuth, distance).
    The group of AFIX m with hydrogen atoms of coordinates 0 0 0 or, with `coordinates`, at the torsion angle 20 degrees."""
    rng = random.Random(3)
    x = np.array(UC.orthogonalize((.3, .2, .3)))
    p = x + dp * OR_P
    lines = header([])
    if hfix:
        lines.insert(lines.index("UNIT 14 20 2 2") + 1, hfix)
    lines.append(atom_line("O3" if parent == "O" else "C3", OR_SFAC[parent], frac(p), "11.0", aniso(rng, 0.04)))
    if not hfix:
        count = {"3": 3, "8": 1, "9": 2, "13": 3, "14": 1}[m[:-1]]
        lines.append("AFIX %s" % m)
        for k in range(count):
            if coordinates:
                t = math.radians(20.0 + 120.0 * k)
                direction = math.cos(math.radians(70.5)) * (-OR_P) + math.sin(math.radians(70.5)) * (math.cos(t) * OR_N + math.sin(t) * OR_B)
                site = p + (0.82 if parent == "O" else 0.96) * direction
                lines.append("H3%s 2 %9.5f %9.5f %9.5f 11.0 -1.5" % ("ABC"[k], *frac(site)))
            else:
                lines.append("H3%s 2 0 0 0 11.0 -1.5" % "ABC"[k])
        lines.append("AFIX 0")
    lines.append(atom_line("X2", 1, frac(x), "11.0", aniso(rng, 0.04)))
    for k, (element, angle, azimuth, distance) in enumerate(subs):
        a, f = math.radians(angle), math.radians(azimuth)
        site = x + distance * (math.cos(a) * OR_P + math.sin(a) * (math.cos(f) * OR_N + math.sin(f) * OR_B))
        lines.append(atom_line("%s%d" % (element, k + 1 + (k >= 2)), OR_SFAC[element], frac(site), "11.0", aniso(rng, 0.04)))      # (not C3: the parent)
    return "\n".join(lines + ["HKLF 4", "END", ""])


def line(element, d, cosine=0.99995):
    return (element, in_line(cosine, d), 0.0, d)


def cis(element, d, azimuth=40.0, angle=110.0):
    return (element, angle, azimuth, d)


# (m, coordinates, the substituents of X, the stop of shelxl or None where it goes on): the hypotheses and the limits are in 2.1.4 (the cosines of
# the angle X-P-Z at P: 0.995 where a CH3 of no coordinates stops, 0.999 for the others, and where the nearest that is not a carbon gives way)
ORIENT = [
    ("33", False, [line("N", 1.30), cis("C", 1.80)], None),                              # in line N, the carbon of the two nearest is the reference
    ("33", False, [line("C", 1.30), cis("N", 1.50)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 C1 N2"),
    ("33", False, [line("N", 1.30, 0.997), cis("C", 1.80)], None),                       # between 0.995 and 0.999: the nearest, and no stop
    ("33", False, [cis("N", 1.30, 0.0), line("C", 1.80, 0.997)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 C2 N1"),
    ("33", False, [line("N", 1.30, 0.997), cis("O", 1.80)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1 O2"),
    ("33", False, [line("N", 1.30)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    ("33", False, [line("N", 1.30), cis("O", 1.45), cis("C", 1.60, 160.0)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1 O2 C4"),
    ("33", False, [cis("N", 1.30, 0.0), cis("O", 1.45), line("C", 1.60)], None),         # only the two nearest count
    ("33", True, [line("C", 1.30), cis("N", 1.50)], None),                               # the first that is not in line
    ("33", True, [line("C", 1.30, 0.997), cis("N", 1.50)], None),
    ("33", True, [line("N", 1.30)], "BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO X2"),
    ("93", False, [line("N", 1.30), cis("C", 1.80)], None),
    ("93", False, [line("N", 1.30, 0.9995), line("C", 1.80)], "BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO X2"),
    ("133", True, [line("N", 1.30)], None),
    ("137", True, [line("N", 1.30), cis("C", 1.80)], None),
    ("83", False, [line("N", 1.30)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"),
    ("83", False, [], "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("83", True, [line("N", 1.30)], None),
    ("147", True, [line("N", 1.30), cis("C", 1.80)], None),
    # a CH3 of n = 7 or 8 with coordinates is a rotating group as AFIX 137 and 138 are: it does not stop, and the H atoms are where AFIX 137 has them
    ("37", True, [line("N", 1.30)], None),
    ("37", True, [], None),
    ("38", True, [line("N", 1.30), cis("C", 1.80)], None),
    ("38", True, [cis("C", 1.80)], None),
]


@pytest.mark.parametrize("m,coordinates,subs,stops", slow_after_first(ORIENT))
def test_the_substituent_of_x_that_orients_a_group_is_that_of_shelxl_and_the_stops_are_its_stops(m, coordinates, subs, stops, tmp_path):
    """A CH3 (AFIX 33, 133, 137), =CH2 (93) and OH (83, 147) on a parent P bonded to X, with the substituents of X in line with P and X or not:
    the same H atoms (L.S. 0; AFIX 83 of no coordinates is not compared, D-46) or the same stop, with the same atoms named and the same
    stage (name.fcf)."""
    parent = "O" if m in ("83", "147") else "C"
    ins = orient_ins(subs, m, coordinates, parent, dp=1.43 if parent == "O" else 1.5)
    hkl = model_data(ins)
    if stops:
        r = stop.run_both(tmp_path, ins, hkl)
        stars = listed_stars(r)
        assert stars["shelxl"][0].startswith("** " + stops), stars
        assert stars["takanawa"] == stars["shelxl"]
        assert r["shelxl"]["fcf"] == r["takanawa"]["fcf"]
    else:
        agrees(ins, hkl, tmp_path)


def image_ins(kind, group_lines, parent="C", hfix=None):
    """P3 (the group on it) bonded to the symmetry equivalent of C2 (an inversion centre, a two-fold axis along y, a mirror plane or a lattice
    translation along a: the `kind`), which has the substituent C3 in the asymmetric unit."""
    rng = random.Random(3)
    op = {"inversion": lambda f: np.array([-f[0], -f[1], -f[2]]), "axis": lambda f: np.array([-f[0], f[1], -f[2]]),
          "mirror": lambda f: np.array([f[0], -f[1], f[2]]), "translation": lambda f: np.array([f[0] + 1.0, f[1], f[2]])}[kind]
    back = (lambda f: np.array([f[0] - 1.0, f[1], f[2]])) if kind == "translation" else op      # takes P3 to its place by C2
    c2 = np.array([0.30, 0.25, 0.20])
    c2_cartesian = np.array(UC.orthogonalize(tuple(c2)))
    x_image = np.array(UC.orthogonalize(tuple(op(c2))))
    away = np.array({"inversion": (-3.0, -2.75, -2.4), "axis": (-1.0, 0.2, -0.8), "mirror": (-1.0, -2.75, -0.8), "translation": (2.0, 1.0, 0.6)}[kind])
    p3 = x_image + 1.52 * away / np.linalg.norm(away)
    p3_image = np.array(UC.orthogonalize(tuple(back(np.array(UC.fractionalize(tuple(p3)))))))
    ghost = p3_image + 1.4 * np.cross(away, [0.0, 0.0, 1.0]) / np.linalg.norm(np.cross(away, [0.0, 0.0, 1.0]))
    c3 = nerf(ghost, p3_image, c2_cartesian, 1.52, 112.0, 60.0)
    symmetry = {"inversion": ("LATT 1",), "axis": ("LATT -1", "SYMM -X, Y, -Z"), "mirror": ("LATT -1", "SYMM X, -Y, Z"), "translation": ("LATT -1",)}[kind]
    lines = header([], symmetry=symmetry)
    if hfix:
        lines.insert(lines.index("UNIT 14 20 2 2") + 1, hfix)
    lines.append(atom_line("P3", OR_SFAC[parent], frac(p3), "11.0", aniso(rng, 0.04)))
    lines += group_lines
    lines.append(atom_line("C2", 1, frac(c2_cartesian), "11.0", aniso(rng, 0.04)))
    lines.append(atom_line("C3", 1, frac(c3), "11.0", aniso(rng, 0.04)))
    return "\n".join(lines + ["HKLF 4", "END", ""])


def image_group(mn, names, coordinates=False):
    lines = ["AFIX %d" % mn]
    for k, name in enumerate(names):
        lines.append("%-4s 2 %.3f 0.600 0.700 11.0 -1.5" % (name, 0.1 + 0.01 * k) if coordinates else "%-4s 2 0 0 0 11.0 -1.5" % name)
    return lines + ["AFIX 0"]


IMAGE = [       # (AFIX or HFIX, the group lines, the first line of shelxl's stop; None: shelxl goes on)
    ("AFIX 33", image_group(33, ["H3A", "H3B", "H3C"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("AFIX 34", image_group(34, ["H3A", "H3B", "H3C"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("AFIX 33 with coordinates", image_group(33, ["H3A", "H3B", "H3C"], True), r"BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1"),
    ("AFIX 93", image_group(93, ["H3A", "H3B"]), r"BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1"),
    ("AFIX 93 with coordinates", image_group(93, ["H3A", "H3B"], True), r"BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1"),
    ("AFIX 83", image_group(83, ["H3A"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 33", None, "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 83", None, "H3 NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 93", None, r"BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_\$1"),
    # the n of the AFIX: SHELXL places the group as n = 3 first and stops as for 33 and 83
    ("AFIX 30", image_group(30, ["H3A", "H3B", "H3C"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("AFIX 37", image_group(37, ["H3A", "H3B", "H3C"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("AFIX 80", image_group(80, ["H3A"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("AFIX 87", image_group(87, ["H3A"]), "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 30", None, "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 37", None, "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 80", None, "H3 NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("HFIX 87", None, "H3 NOT BONDED TO SUITABLE ATOM FOR AFIX"),
]


@pytest.mark.parametrize("kind", ["inversion", pytest.param("axis", marks=pytest.mark.slow)])
@pytest.mark.parametrize("name,lines,text", slow_after_first(IMAGE))
def test_a_group_on_a_parent_bonded_to_a_symmetry_equivalent_of_x_stops_as_shelxl_does(kind, name, lines, text, tmp_path):
    """P3 is bonded to the equivalent of C2 (an inversion centre, or a two-fold axis): SHELXL stops on the CH3, the =CH2 and the OH of no
    coordinates, with the equivalent named `C2_$1` where it names the bonds; the same text, atoms and stage here."""
    hfix = name if name.startswith("HFIX") else None
    ins = image_ins("inversion" if kind == "inversion" else "axis", [] if hfix else lines, "O" if name.split()[1].startswith("8") else "C",
                    hfix=(hfix + " P3") if hfix else None)
    r = stop.run_both(tmp_path, ins, model_data(ins.replace(hfix + " P3\n", "") if hfix else ins))
    stars = listed_stars(r)
    assert re.match(r"\*\* " + text, stars["shelxl"][0]), stars
    assert stars["takanawa"] == stars["shelxl"]
    assert r["shelxl"]["fcf"] == r["takanawa"]["fcf"]


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["mirror", "translation"])
@pytest.mark.parametrize("mn", [133, 137, 143, 147])
def test_hfix_13n_and_14n_on_a_parent_bonded_to_a_mirror_or_translation_equivalent_of_x_crash_shelxl_and_are_refused(kind, mn, tmp_path):
    """The same where X is the equivalent of C2 by a mirror plane or by a lattice translation (and not only an inversion centre or a two-fold
    axis): SHELXL crashes (a segmentation fault before the first cycle: exit code 139 on the Mac, 174 on x86_64 Linux), and takanawa refuses with the same words."""
    from takanawa.shelx import policy
    hfix = "HFIX %d P3" % mn
    ins = image_ins(kind, [], "O" if mn // 10 == 14 else "C", hfix=hfix)
    directory = tmp_path / "shelxl"
    directory.mkdir()
    (directory / "x.ins").write_text(ins, encoding="latin-1")
    (directory / "x.hkl").write_text(model_data(ins.replace(hfix + "\n", "")), encoding="latin-1")
    process = shelxl.run(directory, "x", flags=("-t1",), mem="2g")
    assert crashed_before_the_first_cycle(process, directory)
    with pytest.raises(policy.Refused, match="SHELXL fails"):
        build.build(ins)


@pytest.mark.parametrize("kind,mn", [("ethane", 133), ("ethane", 137), pytest.param("peroxide", 147, marks=pytest.mark.slow)])
def test_hfix_13n_and_14n_where_x_is_the_equivalent_of_the_parent_itself_crash_shelxl_and_are_refused(kind, mn, tmp_path):
    """The parent bonded to its own equivalent (the C-C bond of ethane across an inversion centre: HFIX 133 and 137; the O-O bond of hydrogen
    peroxide on a two-fold axis: HFIX 147): SHELXL 2025/1 crashes (a segmentation fault before the first cycle: exit code 139 on the Mac, 174 on x86_64 Linux) as it does where X is the equivalent of another
    atom, and takanawa says so (docs/findings/cif-inputs.md, 2.1.4)."""
    from takanawa.shelx import policy
    ins = own_image_ins(kind, "HFIX %d %s1" % (mn, "C" if kind == "ethane" else "O"))
    directory = tmp_path / "shelxl"
    directory.mkdir()
    (directory / "x.ins").write_text(ins, encoding="latin-1")
    (directory / "x.hkl").write_text(model_data(ins), encoding="latin-1")
    process = shelxl.run(directory, "x", flags=("-t1",), mem="2g")
    assert crashed_before_the_first_cycle(process, directory)
    with pytest.raises(policy.Refused, match="SHELXL fails"):
        build.build(ins)


N_STOPS = [     # (AFIX mn, the substituents of X, the stop of shelxl): the group of no coordinates stops for every n as it does for n = 3
    (30, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    (37, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    (30, [], "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (37, [], "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (80, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"),
    (87, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"),
    (31, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    (32, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    (38, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: C3 BONDS TO X2 N1"),
    (81, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"),
    (82, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"),
    (88, [line("N", 1.14)], "BAD CONNECTIVITY OR GEOMETRY FOR AFIX: O3 BONDS TO X2 N1"),
    (80, [], "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    (87, [], "H3A NOT BONDED TO SUITABLE ATOM FOR AFIX"),
]


@pytest.mark.parametrize("hfix", [False, True])
@pytest.mark.parametrize("mn,subs,text", slow_after_first(N_STOPS))
def test_a_ch3_and_an_oh_of_no_coordinates_stop_for_every_n_of_the_afix_as_they_do_for_n_3(mn, subs, text, hfix, tmp_path):
    """AFIX and HFIX 30, 31, 32, 37, 38 and 80, 81, 82, 87, 88 (and the n = 3 of the same m) with the substituent of X in line with P and X, or
    with none: SHELXL puts the group as n = 3 first and stops with the same text, atoms and stage (L.S. 0).  (The constraint of takanawa raised
    an InvalidConstraint of smtbx for these before, as the stops were looked at for n = 3 and 4 only.)"""
    parent = "O" if mn // 10 == 8 else "C"
    ins = orient_ins(subs, str(mn), False, parent, dp=1.43 if parent == "O" else 1.5, hfix=("HFIX %d %s3" % (mn, parent)) if hfix else None)
    hkl = model_data(ins.replace("HFIX %d %s3\n" % (mn, parent), "") if hfix else ins)
    if hfix and mn // 10 == 8:
        text = text.replace("H3A NOT", "H3 NOT")
    r = stop.run_both(tmp_path, ins, hkl)
    stars = listed_stars(r)
    assert stars["shelxl"][0].startswith("** " + text), stars
    assert stars["takanawa"] == stars["shelxl"]
    assert r["shelxl"]["fcf"] == r["takanawa"]["fcf"]


@pytest.mark.parametrize("kind", ["inversion", pytest.param("axis", marks=pytest.mark.slow)])
@pytest.mark.parametrize("mn", slow_after_first([130, 131, 132, 133, 134, 137, 138, 140, 141, 142, 143, 144, 147, 148]))
def test_hfix_13n_and_14n_on_a_parent_bonded_to_an_equivalent_of_x_crash_shelxl_and_are_refused(kind, mn, tmp_path):
    """SHELXL 2025/1 crashes (a segmentation fault before the first cycle: exit code 139 on the Mac, 174 on x86_64 Linux) on HFIX 13n and 14n where the parent is bonded to a symmetry equivalent of X (an
    inversion centre or a two-fold axis; all 14 mn were tried on the inversion centre), as it does not on the AFIX of the same mn
    with coordinates; takanawa says so and stops."""
    from takanawa.shelx import policy
    hfix = "HFIX %d P3" % mn
    ins = image_ins(kind, [], "O" if mn // 10 == 14 else "C", hfix=hfix)
    directory = tmp_path / "shelxl"
    directory.mkdir()
    (directory / "x.ins").write_text(ins, encoding="latin-1")
    (directory / "x.hkl").write_text(model_data(ins.replace(hfix + "\n", "")), encoding="latin-1")
    process = shelxl.run(directory, "x", flags=("-t1",), mem="2g")
    assert crashed_before_the_first_cycle(process, directory)
    with pytest.raises(policy.Refused, match="SHELXL fails"):
        build.build(ins)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["inversion", "axis"])
@pytest.mark.parametrize("mn,names,parent", [(133, ["H3A", "H3B", "H3C"], "C"), (137, ["H3A", "H3B", "H3C"], "C"), (143, ["H3A"], "O"), (147, ["H3A"], "O"),
                                             (83, ["H3A"], "O")])
def test_a_group_with_coordinates_that_keeps_its_torsion_angle_agrees_where_the_parent_is_bonded_to_an_equivalent_of_x(kind, mn, names, parent, tmp_path):
    """SHELXL goes on with these (the hydrogen atoms at a torsion angle from the equivalent of C3 about P3-X'), and the H atoms agree."""
    base = image_ins(kind, [], parent)
    # the hydrogen atoms: the torsion angle t0 from the equivalent of C3 about the bond P3 - equivalent of C2
    op = (lambda f: np.array([-f[0], -f[1], -f[2]])) if kind == "inversion" else (lambda f: np.array([-f[0], f[1], -f[2]]))
    atoms = {l.split()[0]: np.array([float(v) for v in l.split()[2:5]]) for l in base.split("\n") if l[:2] in ("P3", "C2", "C3")}
    cart = lambda f: np.array(UC.orthogonalize(tuple(f)))
    zi, xi, pc = cart(op(atoms["C3"])), cart(op(atoms["C2"])), cart(atoms["P3"])
    length = 0.82 if parent == "O" else 0.96
    group = ["AFIX %d" % mn] + ["%-4s 2 %9.5f %9.5f %9.5f 11.0 -1.5" % (n, *frac(nerf(zi, xi, pc, length, 109.5, 20.0 + 120.0 * k))) for k, n in enumerate(names)] + ["AFIX 0"]
    ins = image_ins(kind, group, parent)
    agrees(ins, model_data(ins), tmp_path)


@pytest.mark.parametrize("name,neigh,part,m,names,text", slow_after_first([
    # the group of PART 1 does not count the bond to an atom of PART -1 (nor PART -1 the bond to PART 1): the CH2 and CH have too few bonds
    ("ch2", [("C2", 0, 0, 1.52), ("C4B", -1, 1, 1.52)], 1, 2, ["H3A", "H3B"], "BAD AFIX  23"),
    ("ch2", [("C2", 0, 0, 1.52), ("C4B", 1, 1, 1.52)], -1, 2, ["H3A", "H3B"], "BAD AFIX  23"),
    ("ch", [("C2", 0, 0, 1.52), ("C1", 0, 1, 1.52), ("C4B", -1, 2, 1.52)], 1, 1, ["H3"], "BAD AFIX  13"),
    ("me", [("C4B", -1, 1, 1.52)], 1, 3, ["H3A", "H3B", "H3C"], "C3 NOT BONDED TO SUITABLE ATOM FOR AFIX"),
    ("ene", [("C2", 0, 0, 1.52), ("C4B", -1, 1, 1.45)], 1, 9, ["H3A", "H3B"], None)]))
def test_a_group_of_part_n_does_not_count_the_bond_to_an_atom_of_part_minus_n(name, neigh, part, m, names, text, tmp_path):
    ins = rig(neigh, [dict(part=part, m=m, names=names)])
    hkl = model_data(rig(neigh, []))
    if text is None:
        agrees(ins, hkl, tmp_path)
        return
    r = stop.run_both(tmp_path, ins, hkl)
    stars = listed_stars(r)
    assert stars["shelxl"][0].startswith("** " + text), stars
    assert stars["takanawa"] == stars["shelxl"]


MIRROR_CASES = {        # the equivalent of P on a mirror plane is a substituent of X: Me2O, iPr (SMe2 agrees to 1e-5 in the last digit of some H: not here)
    "me2o": ("O", 1.42, []), "ipr": ("C", 1.52, [("C", 1.56, (-1.0, 0.0, 0.3))])}


@pytest.mark.slow
@pytest.mark.parametrize("name", ["me2o", "ipr"])
@pytest.mark.parametrize("m", ["33", "93"])
def test_the_equivalent_of_the_parent_is_a_substituent_of_x_on_a_mirror_plane(name, m, tmp_path):
    """X on a mirror plane (y = 0): the equivalent P3' of the parent is a substituent of X and counts (Me2O, CH of iPr), as in SHELXL."""
    element, d, others = MIRROR_CASES[name]
    rng = random.Random(3)
    lines = header([], symmetry=("LATT -1", "SYMM X, -Y, Z"))
    k = lines.index("SFAC C H N O")
    lines[k] = "SFAC C H N O S"
    lines[lines.index("UNIT 14 20 2 2")] = "UNIT 14 20 2 2 2"
    x = np.array(UC.orthogonalize((.3, 0.0, .3)))
    direction = np.array([0.5, 0.83, 0.2]) / np.linalg.norm([0.5, 0.83, 0.2])
    sfac = {"C": 1, "O": 4, "S": 5}[element]
    mirror = lambda u: np.array([u[0], 0.0, u[2]])

    def special(name_, s, site, sof):
        u = aniso(rng, 0.04)
        u[3] = u[5] = 0.0
        return atom_line(name_, s, frac(site), sof, u)
    lines.append(atom_line("P3", 1, frac(x + d * direction), "11.0", aniso(rng, 0.04)))
    lines += ["AFIX %s" % m] + ["H3%s 2 0 0 0 11.0 -1.5" % c for c in "ABC"[:3 if m == "33" else 2]] + ["AFIX 0"]
    lines.append(special("X2", sfac, x, "10.5"))
    for e, dist, v in others:
        lines.append(special("C1", 1, x + dist * np.array(v) / np.linalg.norm(v), "10.5"))
    ins = "\n".join(lines + ["HKLF 4", "END", ""])
    agrees(ins, model_data(ins), tmp_path, polar=2)
