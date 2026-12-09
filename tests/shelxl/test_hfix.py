"""HFIX and the hydrogen atoms it makes, as shelxl does them (docs/findings/hfix.md):
the X-H distances (by element, AFIX m and TEMP), the names, U and sof of the atoms, the
AFIX lines, and the stops.  The inputs are synthetic (hinputs.synthetic) and the COD
structures of tests/data/cod without their hydrogen atoms.

Not compared here: the positions of the hydrogen atoms of AFIX 83, 137 and 147, whose torsion
angle shelxl finds from the difference density or from the hydrogen bonds (the synthetic
structures have neither).  They are compared in test_torsion_compare.py and test_hydroxyl_compare.py
(docs/findings/hfix.md §6, §7).
"""

import math
import re

import pytest
from cctbx import uctbx

from takanawa.dev import shelxl
from takanawa.shelx import lexer

import hinputs
import run_helpers
from test_stop_read import OLD, run_both

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

TORSION_M = (8, 13, 14)
# stars that are about the structure, not about HFIX (shelxl gives them for the synthetic data)
NOISE = ("Flack", "Extinction", "Friedel", "Absolute",
         "connectivity equal-distance order not verified",
         "symmetry operator numbering not verified")


def stars(r, program):
    return [s for s in r[program]["stars"] if not any(w in s for w in NOISE)]


def groups(res):
    """[(afix line, [(name, SFAC number, [x y z sof U], element)])] of the hydrogen-bearing AFIX
    groups of a .res (the H atoms of AFIX n groups in order), plus the lone ones under ''.  The
    element is the SFAC label of the number: a hydrogen atom written with another number is another
    atom."""
    out, current, sfac, in_frag = [], None, None, False
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.INSTRUCTION and r.keyword in ("FRAG", "FEND"):
            in_frag = r.keyword == "FRAG"     # FRAG ... FEND holds no atoms (spec §5)
            continue
        if in_frag:
            continue
        if r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac = (sfac or []) + [w.upper() for w in r.words]    # SFAC lines add up
        elif r.kind == lexer.INSTRUCTION and r.keyword == "AFIX":
            text = r.lines[0].rstrip()
            current = None if text == "AFIX   0" else (text, [])
            if current:
                out.append(current)
        elif r.kind == lexer.ATOM and current is not None:
            number = r.words[0]
            current[1].append((r.keyword, number, [float(w) for w in r.words[1:]],
                               sfac[int(number) - 1]))
    return out


def same_groups(a, b, positions=True, explicit=False, searched=None, cell=None, allowed=None):
    """The AFIX groups of two .res are the same: lines, names, elements, sof, U and the positions.

    Positions: to 1e-5 in fractional (0.0003 A in a 30 A cell), except for the groups whose
    hydrogen atoms HFIX or an AFIX with no coordinates put where the torsion angle is found
    (`explicit` False; spec §2, D-45, D-46):
    - AFIX 13 and 14 (137, 147, 133, 143, ...): compared to `searched` A (`cell` needed) if that is
      given, otherwise not compared
    - AFIX 8 (OH, SH): not compared
    `allowed`: {H name: limit in A} replaces `searched` for the named atoms (the known
    differences of D47, each with its own upper bound)
    `explicit`: the groups came with their coordinates, which both programs keep: everything is
    compared to 1e-5."""
    ga, gb = groups(a), groups(b)
    assert [g[0] for g in ga] == [g[0] for g in gb]
    unit_cell = uctbx.unit_cell(cell) if cell is not None else None
    for (line, atoms_a), (_, atoms_b) in zip(ga, gb):
        assert [x[0] for x in atoms_a] == [x[0] for x in atoms_b], line
        assert [x[3] for x in atoms_a] == [x[3] for x in atoms_b], line      # the elements
        m = int(line.split()[1]) // 10
        for (name, _, va, _), (_, _, vb, _) in zip(atoms_a, atoms_b):
            assert va[3:] == vb[3:], (name, va, vb)        # sof and U
            if not positions:
                continue
            if m in TORSION_M and not explicit:
                if m != 8 and searched is not None:
                    d = unit_cell.distance(va[:3], vb[:3])
                    limit = (allowed or {}).get(name, searched)
                    assert d < limit, (name, line, round(d, 4), limit)
            else:
                assert all(abs(x - y) < 1e-5 for x, y in zip(va[:3], vb[:3])), (name, va, vb)


def atoms_of(res):
    """[(name, element, residue number, PART)] of every atom of a .res before END, in order: the
    element is the SFAC label of the atom's number, the residue and the PART those that the RESI and
    PART instructions before it set (0 for none)."""
    sfac, residue, part, out, in_frag = None, 0, 0, [], False
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.INSTRUCTION and r.keyword in ("FRAG", "FEND"):
            in_frag = r.keyword == "FRAG"     # FRAG ... FEND holds no atoms (spec §5)
            continue
        if in_frag:
            continue
        if r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac = (sfac or []) + [w.upper() for w in r.words]    # SFAC lines add up
        elif r.kind == lexer.INSTRUCTION and r.keyword == "RESI":
            numbers = [w for w in r.words[:2] if re.fullmatch(r"-?\d+", w)]
            residue = int(numbers[0]) if numbers else 0
        elif r.kind == lexer.INSTRUCTION and r.keyword == "PART":
            part = int(float(r.words[0])) if r.words else 0
        elif r.kind == lexer.ATOM:
            out.append((r.keyword, sfac[int(r.words[0]) - 1], residue, part))
    return out


def same_atoms(a, b):
    """The two .res list the same atoms, in the same order, with the same names, elements, residues
    and PART.  This covers every atom, the parent of a group and the atoms outside the groups too,
    which same_groups does not see."""
    assert atoms_of(a) == atoms_of(b)


def hydrogen_atoms(res):
    """{name: [x y z sof U]} of the hydrogen atoms (by SFAC) of a .res, with the AFIX line
    in force (None where there is none, as for n = 0)."""
    sfac, afix, out, in_frag = None, None, {}, False
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.INSTRUCTION and r.keyword in ("FRAG", "FEND"):
            in_frag = r.keyword == "FRAG"     # FRAG ... FEND holds no atoms (spec §5)
            continue
        if in_frag:
            continue
        if r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac = (sfac or []) + [w.upper() for w in r.words]    # SFAC lines add up
        elif r.kind == lexer.INSTRUCTION and r.keyword == "AFIX":
            afix = None if r.lines[0].split()[1:] == ["0"] else r.lines[0].rstrip()
        elif r.kind == lexer.ATOM and sfac[int(r.words[0]) - 1] == "H":
            out[r.keyword] = ([float(w) for w in r.words[1:]], afix)
    return out


def distances(res, cell=(30.0, 30.0, 30.0)):
    """{H name: distance to the nearest non-H atom} in a cubic P1 .res."""
    sfac, atoms, in_frag = None, [], False
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "END":
            break
        if r.kind == lexer.INSTRUCTION and r.keyword in ("FRAG", "FEND"):
            in_frag = r.keyword == "FRAG"     # FRAG ... FEND holds no atoms (spec §5)
            continue
        if in_frag:
            continue
        if r.kind == lexer.INSTRUCTION and r.keyword == "SFAC":
            sfac = (sfac or []) + [w.upper() for w in r.words]    # SFAC lines add up
        elif r.kind == lexer.ATOM:
            atoms.append((r.keyword, sfac[int(r.words[0]) - 1], [float(w) * c for w, c in
                                                                 zip(r.words[1:4], cell)]))
    out = {}
    for name, el, p in atoms:
        if el == "H":
            out[name] = min(math.dist(p, q) for n, e, q in atoms if e != "H")
    return out


SYNTHETIC = [g for g in hinputs.GROUPS if g not in hinputs.TORSION_GROUPS]


@pytest.mark.parametrize("temp", [None, -40, -100])
def test_xh_geometry_in_many_environments(tmp_path, temp):
    # X-H distances: 0.93 to 1.20 by element and AFIX m; +0.01 below -20 degrees and +0.02
    # below -70 (not for S-H); the positions to 1e-5, the names, U and AFIX lines
    ins, hkl = hinputs.synthetic(SYNTHETIC, temp=temp)
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl") == []
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"])
    # not trivially: the distances are those of the table
    d = distances(r["shelxl"]["res"])
    shift = 0.0 if temp is None else (0.01 if temp > -70 else 0.02)
    assert d["H1"] == pytest.approx(0.98 + shift, abs=2e-4)          # N-H of AFIX 13
    assert d["H4A"] == pytest.approx(0.89 + shift, abs=2e-4)         # N-H2 of AFIX 23


def test_the_torsion_groups_have_the_same_names_and_lines(tmp_path):
    ins, hkl = hinputs.synthetic(list(hinputs.TORSION_GROUPS))
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl") == []
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"], positions=False)


def test_s_h_has_no_temperature_term(tmp_path):
    # AFIX 83 on S: 1.20 A at -100 degrees, O-H 0.84 (the torsion angle differs, not the length)
    ins, hkl = hinputs.synthetic(["O83", "S83"], temp=-100)
    r = run_both(tmp_path, ins, hkl)
    ds, dt = distances(r["shelxl"]["res"]), distances(r["takanawa"]["res"])
    assert sorted(round(x, 3) for x in ds.values()) == [0.84, 1.2]
    assert sorted(round(x, 3) for x in dt.values()) == [0.84, 1.2]


# ---------------------------------------------------------------- names

PARENTS = {
    "ch2": (["C23"] * 10, ["C1", "C12", "C123", "C12A", "CA", "CA1", "C1A", "CAB1", "CG", "C1B"]),
    "ch": (["C13"] * 10, ["C1", "C12", "C123", "C12A", "CA", "CA1", "C1A", "CAB1", "CG", "C"]),
    "ch3": (["C33"] * 9, ["C1", "C12", "C123", "C12A", "CA", "CA1", "C1A", "CAB1", "CG"]),
    "clashes": (["C13", "N13_CCC", "O83", "S83", "B13", "C23", "N23_CC"],
                ["C1", "N1", "O1", "S1", "B1", "C2", "N2"]),
}


@pytest.mark.parametrize("case", PARENTS)
def test_the_names_of_the_hydrogen_atoms(tmp_path, case):
    # H + the parent's name without its first letter; a name that is taken gets A, B, C...
    # after its first three characters (or 1, 2, 3... if the third is a letter)
    names, parents = PARENTS[case]
    ins, hkl = hinputs.synthetic(names, parent_names=parents)
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"], positions=False)


# ---------------------------------------------------------------- explicit groups, I-21

def test_explicit_groups_whatever_the_order_of_the_atoms(tmp_path):
    # SHELXL gives the hydrogen atoms of AFIX 23, 33 and 93 an order of their own and reads
    # only the first of the three of AFIX 137 from the input (spec I-21)
    ins, hkl = hinputs.synthetic(["C137", "C23", "C33", "C93", "C13", "C37", "O83", "O147", "C163", "N33"])
    r = run_both(tmp_path, ins, hkl)
    made = groups(r["shelxl"]["res"])
    heads = [l for l in ins.split("\n") if l.startswith("HFIX")]
    parents = [l.split()[2] for l in heads]
    for number, order in enumerate((lambda n: list(range(n)), lambda n: list(range(n))[::-1],
                                    lambda n: [(i + 1) % n for i in range(n)],
                                    lambda n: [(i + 2) % n for i in range(n)])):
        explicit = []
        for line in ins.split("\n"):
            if line.startswith("HFIX"):
                continue
            explicit.append(line)
            words = line.split()
            if words and words[0] in parents:
                afix, atoms = made[parents.index(words[0])]
                explicit.append(afix)
                for k, i in enumerate(order(len(atoms))):
                    x, y, z = atoms[i][2][:3]
                    explicit.append("H%d%s %s %.6f %.6f %.6f 11 -1.2" % (
                        parents.index(words[0]) + 1, "ABC"[k], atoms[i][1], x, y, z))
                explicit.append("AFIX 0")
        (tmp_path / str(number)).mkdir()
        rr = run_both(tmp_path / str(number), "\n".join(explicit), hkl)
        assert stars(rr, "takanawa") == stars(rr, "shelxl") == []
        # the coordinates are kept (AFIX 137: the torsion angle of the first atom), also those
        # of the groups whose torsion angle shelxl first found (the review of 61c44e0)
        same_groups(rr["shelxl"]["res"], rr["takanawa"]["res"], explicit=True)


@pytest.mark.parametrize("shift", [(0.0, 0.0, 0.0), (0.01, 0.0, 0.0), (-0.004, 0.008, 0.006)])
def test_an_afix_153_group_with_coordinates_is_constrained_like_the_one_hfix_makes(tmp_path, shift):
    # the review of 61c44e0: the hydrogen atom of AFIX 153 (polyhedral B-H) was left free.  Written
    # with coordinates up to 0.3 A from the place of the group (4 and 5 neighbours), shelxl puts it
    # at 1.10 A on the line from the neighbours' centre; takanawa the same
    ins, hkl = hinputs.synthetic(["B153_4", "B153_5"])
    (tmp_path / "hfix").mkdir()
    r = run_both(tmp_path / "hfix", ins, hkl)
    made = groups(r["shelxl"]["res"])
    parents = [l.split()[2] for l in ins.split("\n") if l.startswith("HFIX")]
    explicit = []
    for line in ins.split("\n"):
        if line.startswith("HFIX"):
            continue
        explicit.append(line)
        words = line.split()
        if words and words[0] in parents:
            afix, atoms = made[parents.index(words[0])]
            (name, _, values, _), = atoms
            x, y, z = (v + d for v, d in zip(values[:3], shift))
            explicit += [afix, "%s 2 %.6f %.6f %.6f 11 -1.2" % (name, x, y, z), "AFIX 0"]
    (tmp_path / "explicit").mkdir()
    rr = run_both(tmp_path / "explicit", "\n".join(explicit), hkl)
    assert stars(rr, "takanawa") == stars(rr, "shelxl") == []
    same_groups(rr["shelxl"]["res"], rr["takanawa"]["res"], explicit=True)
    # and the place is the one HFIX gives
    a, b = (hydrogen_atoms(res) for res in (r["shelxl"]["res"], rr["shelxl"]["res"]))
    for name in a:
        assert all(abs(x - y) < 1e-5 for x, y in zip(a[name][0][:3], b[name][0][:3])), name


# ---------------------------------------------------------------- the forms of HFIX

@pytest.mark.parametrize("names, expected", [
    ("C1 > C99 C3", {"H1", "H2", "H3", "H4", "H5", "H6"}),
    ("C1 > C99 > C3", {"H1", "H2", "H3", "H4", "H5", "H6"}),
    ("C1 > C3 C99 C5", {"H1", "H2", "H3", "H5"}),
    ("C1 > C3 C99", {"H1", "H2", "H3"}),
    ("C1 > C3 C99 C5 > C6", {"H1", "H2", "H3", "H5", "H6"}),
])
def test_an_hfix_range_with_a_missing_middle_name(tmp_path, names, expected):
    # A ring makes every atom eligible for AFIX 43, including atoms beyond the range.
    ins = """TITL range
CELL 0.71073 20 20 20 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C H
UNIT 6 6
L.S. 0
FVAR 0.9
HFIX 43 %s
""" % names
    for k in range(6):
        angle = math.radians(60 * k)
        ins += "C%d 1 %.6f %.6f 0.25 11 0.03\n" % (
            k + 1, 0.25 + 0.07 * math.cos(angle), 0.25 + 0.07 * math.sin(angle))
    ins += "HKLF 4\nEND\n"
    r = run_both(tmp_path, ins, hinputs.SYNTHETIC_HKL)
    assert r["shelxl"]["res"] and r["takanawa"]["res"]
    assert set(hydrogen_atoms(r["shelxl"]["res"])) == expected
    assert stars(r, "takanawa") == stars(r, "shelxl")
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"])


BASE_GROUPS = ["C23", "C13", "C33", "C43"]       # parents C1 C2 C3 C4


def hfix_variant(old, new):
    return lambda ins: ins.replace(old, new, 1)


FORMS = [
    ("u", hfix_variant("HFIX 23 C1", "HFIX 23 0.06 C1")),
    ("u-times", hfix_variant("HFIX 23 C1", "HFIX 23 -1.5 C1")),
    ("u-and-d", hfix_variant("HFIX 23 C1", "HFIX 23 0.06 1.01 C1")),
    ("d-only", hfix_variant("HFIX 23 C1", "HFIX 23 -1.2 1.01 C1")),
    ("several-atoms", hfix_variant("HFIX 43 C4", "HFIX 43 C4 C99 C98")),
    ("switched-off", hfix_variant("HFIX 23 C1", "HFIX 0 C1\nHFIX 23 C1")),
    ("the-first-counts", hfix_variant("HFIX 23 C1", "HFIX 23 C1\nHFIX 13 C1")),
    ("n-3-and-4", hfix_variant("HFIX 23 C1", "HFIX 24 C1")),
    ("no-match", hfix_variant("HFIX 23 C1", "HFIX 23 C1 C99 C98")),
    ("lower-case", hfix_variant("HFIX 23 C1", "hfix 23 c1")),
    ("glued", hfix_variant("HFIX 23 C1", "HFIX23 C1")),
    ("star-range", hfix_variant("HFIX 23 C1", "HFIX 23 C1 > C1")),
    ("residue-number", lambda ins: ins.replace("C1   1", "RESI 3 ABC\nC1   1").replace(
        "HFIX 23 C1", "HFIX_3 23 C1").replace("N2", "N2")),
]
STOPS = [
    ("after-atoms", lambda ins: ins.replace("HKLF 4", "HFIX 23 C1\nHKLF 4"), "HFIX MUST PRECEDE ALL ATOMS IN .INS FILE"),
    ("no-atoms", hfix_variant("HFIX 23 C1", "HFIX 23"), "WRONG NUMBER OF ATOM NAMES"),
    ("no-number", hfix_variant("HFIX 23 C1", "HFIX C1"), "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("m-out-of-range", hfix_variant("HFIX 23 C1", "HFIX 99 C1"), "PARAMETER OUT OF RANGE"),
    ("n-out-of-range", hfix_variant("HFIX 23 C1", "HFIX 26 C1"), "PARAMETER OUT OF RANGE"),
    ("no-h-sfac", lambda ins: re.sub(r"UNIT (\d+) 40", r"UNIT \1", ins.replace("SFAC C H", "SFAC C")),
     "H SFAC REQUIRED FOR HFIX"),
    ("no-h-sfac-hfix-0", lambda ins: re.sub(r"UNIT (\d+) 40", r"UNIT \1", ins.replace(
        "SFAC C H", "SFAC C")).replace("HFIX 23 C1", "HFIX 0 C1", 1),
     "H SFAC REQUIRED FOR HFIX"),
]


@pytest.fixture(scope="module")
def forms_base():
    return hinputs.synthetic(BASE_GROUPS)


@pytest.mark.parametrize("case", FORMS, ids=[c[0] for c in FORMS])
def test_a_form_of_hfix(tmp_path, forms_base, case):
    name, edit = case
    ins, hkl = forms_base
    r = run_both(tmp_path, edit(ins), hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"])


@pytest.mark.parametrize("case", STOPS, ids=[c[0] for c in STOPS])
def test_an_hfix_shelxl_stops_at(tmp_path, forms_base, case):
    name, edit, message = case
    ins, hkl = forms_base
    r = run_both(tmp_path, edit(ins), hkl)
    assert r["shelxl"]["stars"][:1] == ["** %s **" % message]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]
    assert r["takanawa"]["fcf"] == r["shelxl"]["fcf"] == OLD


# ---------------------------------------------------------------- sof, PART and residues

PARENT_FORMS = [
    ("free-variable-sof", lambda i: i.replace("C1   1 0.100000 0.100000 0.100000 11", "C1   1 0.100000 0.100000 0.100000 21").replace("FVAR 0.9", "FVAR 0.9 0.5")),
    ("negative-free-variable-sof", lambda i: i.replace("C1   1 0.100000 0.100000 0.100000 11", "C1   1 0.100000 0.100000 0.100000 -21").replace("FVAR 0.9", "FVAR 0.9 0.5")),
    ("fixed-half", lambda i: i.replace("C1   1 0.100000 0.100000 0.100000 11", "C1   1 0.100000 0.100000 0.100000 10.5")),
    # the digits past the sixth are the parent's too: the hydrogen atoms keep 10.123456 (shelxl
    # prints 10.12346 for both)
    ("sof-to-the-last-digit", lambda i: i.replace("C1   1 0.100000 0.100000 0.100000 11", "C1   1 0.100000 0.100000 0.100000 10.123456")),
    ("free-variable-sof-to-the-last-digit", lambda i: i.replace("C1   1 0.100000 0.100000 0.100000 11", "C1   1 0.100000 0.100000 0.100000 21.123456").replace("FVAR 0.9", "FVAR 0.9 0.5")),
    ("part", lambda i: i.replace("C1   1", "PART 1\nC1   1").replace("Z001", "PART 0\nZ001")),
    ("part-with-sof", lambda i: i.replace("C1   1", "PART 1 21\nC1   1").replace("Z001", "PART 0\nZ001").replace("FVAR 0.9", "FVAR 0.9 0.5")),
    ("part-negative", lambda i: i.replace("C1   1", "PART -1\nC1   1").replace("Z001", "PART 0\nZ001")),
    ("residue-by-number", lambda i: i.replace("C1   1", "RESI 3 ABC\nC1   1").replace("Z001", "RESI 0\nZ001").replace("HFIX 23 C1", "HFIX_3 23 C1")),
    ("residue-by-class", lambda i: i.replace("C1   1", "RESI 3 ABC\nC1   1").replace("Z001", "RESI 0\nZ001").replace("HFIX 23 C1", "HFIX_ABC 23 C1")),
    ("residue-everywhere", lambda i: i.replace("C1   1", "RESI 3 ABC\nC1   1").replace("Z001", "RESI 0\nZ001").replace("HFIX 23 C1", "HFIX_* 23 C1")),
    ("residue-wrong", lambda i: i.replace("C1   1", "RESI 3 ABC\nC1   1").replace("Z001", "RESI 0\nZ001")),
    ("residue-that-is-not", lambda i: i.replace("HFIX 23 C1", "HFIX_1 23 C1")),
    ("anisotropic-parent", lambda i: re.sub(r"^(C1 +1 +\S+ +\S+ +\S+ +11 +)0.0300", r"\g<1>0.03 0.04 0.05 0.001 0.002 0.003", i, flags=re.M)),
]


@pytest.mark.parametrize("case", PARENT_FORMS, ids=[c[0] for c in PARENT_FORMS])
def test_hydrogen_atoms_on_a_parent_with_a_sof_part_or_residue(tmp_path, forms_base, case):
    name, edit = case
    ins, hkl = forms_base
    r = run_both(tmp_path, edit(ins), hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"])


# ---------------------------------------------------------------- every mn of HFIX

MN_GROUPS = {1: "C13", 2: "C23", 3: "C33", 4: "C43", 8: "O83", 9: "C93", 13: "C137",
             14: "O147", 15: "B153_5", 16: "C163"}


def with_mn(group, mn):
    ins, hkl = hinputs.synthetic([group])
    return re.sub(r"HFIX %d " % hinputs.GROUPS[group][0], "HFIX %d " % mn, ins), hkl


@pytest.mark.parametrize("m", sorted(MN_GROUPS))
@pytest.mark.parametrize("n", [3, 4, 7, 8])
def test_hfix_with_n_3_4_7_8(tmp_path, m, n):
    # m = 1, 2 and 15 are riding groups only: n = 7 and 8 are bad AFIX groups (below)
    if m in (1, 2, 15) and n in (7, 8):
        pytest.skip("see test_ch_and_ch2_groups_are_riding_groups_only")
    if m == 4 and n in (7, 8):
        pytest.skip("shelxl puts the H of AFIX 47 and 48 off the plane (docs/findings/hfix.md §4)")
    ins, hkl = with_mn(MN_GROUPS[m], 10 * m + n)
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl") == []
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"], positions=False)
    positions = m not in TORSION_M
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"], positions=positions)


# HFIX m n with n = 0, 1, 2: the hydrogen atoms go where the group with n = 3 has them (the
# H2 and H3 of a CH3 group change places), then they are free (n = 0, 2) or fixed (n = 1).
# Not compared: the place of the OH of m = 8 (D-46); the torsion angle of m = 13, 14 is that
# of the difference density and noisy with the random data of hinputs.synthetic
PLACED_GROUPS = {3: "C33", 8: "O83", 9: "C93", 13: "C137", 14: "O147", 16: "C163"}


@pytest.mark.parametrize("m", sorted(PLACED_GROUPS))
@pytest.mark.parametrize("n", [0, 1, 2])
def test_hfix_with_n_0_1_2_places_the_hydrogen_atoms_as_n_3_does(tmp_path, m, n):
    ins, hkl = with_mn(PLACED_GROUPS[m], 10 * m + n)
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl") == []
    a, b = (hydrogen_atoms(r[p]["res"]) for p in ("shelxl", "takanawa"))
    assert list(a) == list(b)
    for name in a:
        assert a[name][1] == b[name][1], name                # the AFIX line (none for n = 0)
        assert a[name][0][3:] == b[name][0][3:], name        # sof and U
        if m not in TORSION_M:
            assert all(abs(x - y) < 1e-5 for x, y in zip(a[name][0][:3], b[name][0][:3])), name


@pytest.mark.parametrize("m", [1, 2, 15])
@pytest.mark.parametrize("n", [0, 1, 2, 7, 8])
def test_ch_and_ch2_groups_are_riding_groups_only(tmp_path, m, n):
    # shelxl: a CH, CH2 or polyhedral BH group with no coordinates is a bad AFIX group unless
    # n is 3 or 4
    ins, hkl = with_mn(MN_GROUPS[m], 10 * m + n)
    r = run_both(tmp_path, ins, hkl)
    assert r["shelxl"]["stars"][0].startswith("** BAD AFIX %3d  CONNECTIVITY" % (10 * m + n))
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]
    assert r["takanawa"]["fcf"] == r["shelxl"]["fcf"] == ""


# ---------------------------------------------------------------- bonds that count

# group: when a further bond of the parent is an error: "near" (less than 0.3 A longer than
# the last bond the group needs), "always", or "never" (docs/findings/hfix.md §3)
EXTRA_BOND_GROUPS = {"C13": "near", "C23": "near", "C43": "near", "C163": "near", "C93": "never",
                     "C33": "always", "O83": "always", "C137": "always", "O147": "always"}


@pytest.mark.parametrize("group", EXTRA_BOND_GROUPS)
@pytest.mark.parametrize("delta", [0.2, 0.4])
def test_a_further_bond_of_the_parent(tmp_path, group, delta):
    # shelxl counts the bonds the group needs; a CH, CH2, aromatic CH or acetylenic CH takes
    # a further one as a fault if it is less than 0.3 A longer than the last, and ignores it
    # otherwise (a cyclopentadienyl carbon bonded to iron takes AFIX 43); a =CH2 ignores it;
    # a CH3 or OH takes it as a fault (bonds.py)
    key = hinputs.with_extra_neighbour(group, delta)
    ins, hkl = hinputs.synthetic([key])
    r = run_both(tmp_path, ins, hkl)
    rule = EXTRA_BOND_GROUPS[group]
    error = rule == "always" or (rule == "near" and delta < 0.3)
    assert bool(stars(r, "shelxl")) == error, r["shelxl"]["stars"]
    assert stars(r, "takanawa") == stars(r, "shelxl")
    if not error:
        same_groups(r["shelxl"]["res"], r["takanawa"]["res"], positions=False)


@pytest.mark.parametrize("case", ["one-bond-and-no-substituent", "two-bonds-and-no-substituent",
                                  "the-nearer-bond-has-no-substituent",
                                  "the-farther-bond-has-no-substituent"])
def test_the_bonds_of_a_terminal_ch2(tmp_path, case):
    # =CH2 goes with the atom X it is bonded to that has a substituent, whichever is nearer
    planar = hinputs.planar
    bonds = {
        "one-bond-and-no-substituent": [("C", 1.33, (1, 0, 0), [])],
        "two-bonds-and-no-substituent": [("C", 1.52, hinputs.TET[0], []),
                                         ("C", 1.54, hinputs.TET[1], [])],
        "the-nearer-bond-has-no-substituent": [
            ("C", 1.33, (1, 0, 0), []),
            ("C", 1.50, (0, 1, 0), [("C", 1.5, (1, 1, 0.3), [])])],
        "the-farther-bond-has-no-substituent": [
            ("C", 1.33, (1, 0, 0), [("C", 1.45, planar(60), []), ("C", 1.47, planar(-60), [])]),
            ("C", 1.60, (0, 1, 0), [])],
    }[case]
    hinputs.GROUPS["T93_" + case] = (93, "C", bonds)
    ins, hkl = hinputs.synthetic(["T93_" + case])
    r = run_both(tmp_path, ins, hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    assert bool(stars(r, "shelxl")) == case.startswith(("one-bond", "two-bonds"))
    if not stars(r, "shelxl"):
        same_groups(r["shelxl"]["res"], r["takanawa"]["res"], positions=False)


def test_a_riding_group_ignores_the_hydrogen_atoms_that_are_not_in_it(tmp_path):
    # the connectivity table of shelxl has no hydrogen atoms; a hydrogen atom 1.2 A from the
    # parent (a contact through a symmetry operation in a real structure) is not a bond for
    # a CH2 group (smtbx counted it)
    ins, hkl = hinputs.synthetic(["C23"])
    lines = ins.split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("HKLF"))
    lines[i:i] = ["H9 2 0.1405 0.10 0.10 11 0.05"]
    r = run_both(tmp_path, "\n".join(lines), hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl") == []
    same_groups(r["shelxl"]["res"], r["takanawa"]["res"])


# ---------------------------------------------------------------- the names of HFIX

# C3 of 1573263 is the one aromatic CH, C4 and C5 follow it in the file; HFIX 43 on them
# makes hydrogen atoms (the groups are not all right, but shelxl does them: the point is
# which atoms the names stand for).  A range that never ends goes on to the last atom; a
# name that is not there is left out; '>' needs a name found before it
HFIX_NAMES = [
    ("C3", "range-with-itself", "C3 > C3"),
    ("C3", "to-the-next", "C3 > C4"),
    ("C3", "to-the-end", "C3 > C5"),
    ("C3", "chain", "C3 > C4 C5"),
    ("C3", "end-missing", "C3 > C99"),
    ("C3", "end-missing-then-a-name", "C3 > C99 C5"),
    ("C3", "end-missing-then-before-last", "C3 > C99 C4"),
    ("C3", "chain-over-a-missing-name", "C3 > C99 > C3"),
    ("C3", "backwards", "C3 > C2"),
    ("C3", "backwards-further", "C3 > C1"),
    ("C3", "name-missing", "C99 C3"),
    ("C3", "name-missing-before-a-range", "C99 C3 > C3"),
    ("C3", "residue-that-is-not", "C3 C3_2"),
    ("C2", "from-the-quaternary-carbon", "C2 > C3"),
]
HFIX_NAME_STOPS = [
    ("start-missing", "C99 > C3", "BADLY PLACED > ON HFIX INSTRUCTION"),
    ("start-missing-with-another-name", "C99 > C3 C4", "BADLY PLACED > ON HFIX INSTRUCTION"),
    ("start-is-a-residue-that-is-not", "C3_1 > C3_1", "BADLY PLACED > ON HFIX INSTRUCTION"),
    ("element-as-start", "$C > C3", "BADLY PLACED > ON HFIX INSTRUCTION"),
    ("element-as-end", "C3 > $C", "BADLY PLACED $C ON HFIX INSTRUCTION"),
]


@pytest.fixture(scope="module")
def names_base():
    ins, hkl, _ = hinputs.stripped("1573263")
    return ins, hkl


@pytest.mark.parametrize("case", HFIX_NAMES, ids=[c[1] for c in HFIX_NAMES])
def test_the_atoms_an_hfix_names(tmp_path, names_base, case):
    first, _, names = case
    ins, hkl = names_base
    r = run_both(tmp_path, ins.replace("HFIX 43 C3", "HFIX 43 " + names), hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    if r["shelxl"]["res"] and not [s for s in stars(r, "shelxl") if "BAD AFIX" in s]:
        same_groups(r["shelxl"]["res"], r["takanawa"]["res"])
        assert list(hydrogen_atoms(r["shelxl"]["res"])) == list(hydrogen_atoms(r["takanawa"]["res"]))


# the same atoms in two residues: CL1 to C2 in residue 1, C3 to C5 in residue 2.  A name with a
# residue number (C3_2) is the atom of that residue and ends a range there; the end of a range
# that is not found goes on to the last atom; a name with none is the atom of that name in every
# residue that has no class (the residue 0 and `RESI 2`), and in none that has one (`RESI 2 ABC`),
# wherever the HFIX is; a start written with _* names its atom and opens no range.  (The review of
# 61c44e0: the end C3_1 was looked for by its bare name, which no atom has once it stands in a
# residue; and the bare names were taken to be those of the residue the HFIX is in.)
HFIX_RESIDUE_NAMES = [
    "C3_2", "C3_2 > C4_2", "C3_2 > C5_2", "C3_2 > C5_1", "C3_2 > C5_*", "C3_* > C5_2",
    "C3_* > C5_*", "C3_2 > C5", "C3_2 C5_2", "C3 > C5_2", "C3_1", "C2_1 > C3_2", "C2_1 > C5_1",
    "C1_1 > C3_2 C4_2", "C3_2 > C99_2", "C99_2 > C5_2",
    "C3", "C3 C4", "C4 C3_2", "C3 > C5", "C3 > C4 C5", "C3 > C99", "C2 > C3", "C2 C3 > C4",
]
RESIDUE_BASES = {
    "numbers": ("RESI 1", "RESI 2"),
    "classes": ("RESI 1 ABC", "RESI 2 ABC"),
    "first-with-a-class": ("RESI 1 ABC", "RESI 2"),
    "second-with-a-class": ("RESI 1", "RESI 2 ABC"),
}


def residue_input(base, hfix_inside=False):
    ins, hkl, _ = hinputs.stripped("1573263")
    first, second = RESIDUE_BASES[base]
    ins = ins.replace("CL1   3", first + "\nCL1   3", 1).replace("C3    1", second + "\nC3    1", 1)
    if hfix_inside:
        ins = ins.replace("HFIX 43 C3", first + "\nHFIX 43 C3", 1)
    return ins, hkl


@pytest.mark.parametrize("base,names", [(b, n) for b in ("numbers", "classes")
                                        for n in HFIX_RESIDUE_NAMES]
                         + [(b, n) for b in ("first-with-a-class", "second-with-a-class")
                            for n in ("C3", "C3 > C5", "C3_2", "C4 C3_2")])
def test_the_atoms_an_hfix_names_in_residues(tmp_path, base, names):
    ins, hkl = residue_input(base)
    r = run_both(tmp_path, ins.replace("HFIX 43 C3", "HFIX 43 " + names), hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    if r["shelxl"]["res"] and not [s for s in stars(r, "shelxl") if "BAD AFIX" in s]:
        same_groups(r["shelxl"]["res"], r["takanawa"]["res"])


@pytest.mark.parametrize("base", ["numbers", "classes"])
@pytest.mark.parametrize("names", ["C3", "C3_2", "C3 > C5", "C3_* C4_2"])
def test_an_hfix_written_inside_a_residue_names_the_same_atoms(tmp_path, base, names):
    ins, hkl = residue_input(base, hfix_inside=True)
    r = run_both(tmp_path, ins.replace("HFIX 43 C3", "HFIX 43 " + names), hkl)
    assert stars(r, "takanawa") == stars(r, "shelxl")
    if r["shelxl"]["res"] and not [s for s in stars(r, "shelxl") if "BAD AFIX" in s]:
        same_groups(r["shelxl"]["res"], r["takanawa"]["res"])


@pytest.mark.parametrize("hfix", ["HFIX 137 C3_*", "HFIX 33 C3_*", "HFIX 13 C3_*", "HFIX 43 C1_*"])
@pytest.mark.parametrize("base", ["numbers", "classes"])
def test_the_atoms_in_the_messages_of_a_bad_group_carry_their_residue(tmp_path, base, hfix):
    # C3_2 NOT BONDED TO ..., BAD CONNECTIVITY ...: C3_2 BONDS TO C2_1 C4_2, BAD AFIX ...
    ins, hkl = residue_input(base)
    r = run_both(tmp_path, ins.replace("HFIX 43 C3", hfix), hkl)
    assert r["shelxl"]["stars"], "shelxl did not stop"
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]
    assert "_" in " ".join(r["shelxl"]["stars"])


@pytest.mark.parametrize("case", HFIX_NAME_STOPS, ids=[c[0] for c in HFIX_NAME_STOPS])
def test_an_hfix_with_names_shelxl_stops_at(tmp_path, names_base, case):
    _, names, message = case
    ins, hkl = names_base
    r = run_both(tmp_path, ins.replace("HFIX 43 C3", "HFIX 43 " + names), hkl)
    assert r["shelxl"]["stars"] == ["** %s **" % message]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]
    assert r["takanawa"]["fcf"] == r["shelxl"]["fcf"] == OLD


# ---------------------------------------------------------------- AFIX m n written with n = 0, 1, 2

HAND_WRITTEN = {1: "C13", 2: "C23", 3: "C33", 4: "C43", 8: "O83", 9: "C93", 13: "C137",
                14: "O147", 15: "B153_5", 16: "C163"}
HYDROGEN_COUNT = {1: 1, 2: 2, 3: 3, 4: 1, 8: 1, 9: 2, 13: 3, 14: 1, 15: 1, 16: 1}


@pytest.mark.parametrize("m", sorted(HAND_WRITTEN))
@pytest.mark.parametrize("n", [0, 1, 2])
def test_a_group_written_by_hand_with_n_0_1_2_and_no_coordinates(tmp_path, m, n):
    # shelxl: m = 1, 2, 14, 15 are bad AFIX groups (the OH group made by HFIX 14n is not: HFIX
    # puts it in place first); m = 3, 8, 9, 16 get the places of n = 3, m = 13 one from the
    # difference density; m = 4 has places of its own that takanawa does not know and refuses
    ins, hkl = hinputs.synthetic([HAND_WRITTEN[m]])
    parent = next(l.split()[2] for l in ins.split("\n") if l.startswith("HFIX"))
    lines = []
    for line in ins.split("\n"):
        if line.startswith("HFIX"):
            continue
        lines.append(line)
        if line.split() and line.split()[0] == parent:
            lines += ["AFIX %d" % (10 * m + n)]
            lines += ["H1%s 2 0 0 0 11 -1.2" % "ABCDEF"[j] for j in range(HYDROGEN_COUNT[m])]
            lines += ["AFIX 0"]
    r = run_both(tmp_path, "\n".join(lines), hkl)
    if m == 4:
        assert stars(r, "shelxl") == []
        assert "does not place the hydrogen atoms of AFIX %d" % (10 * m + n) in r["takanawa"]["stars"][0]
        return
    assert stars(r, "takanawa") == stars(r, "shelxl")
    if m in (1, 2, 14, 15):
        assert stars(r, "shelxl")[0].startswith("** BAD AFIX %3d" % (10 * m + n))
        return
    a, b = (hydrogen_atoms(r[p]["res"]) for p in ("shelxl", "takanawa"))
    assert list(a) == list(b)
    for name in a:
        assert a[name][1] == b[name][1], name
        assert a[name][0][3:] == b[name][0][3:], name
        if m not in TORSION_M:
            assert all(abs(x - y) < 1e-5 for x, y in zip(a[name][0][:3], b[name][0][:3])), name


def test_a_placed_group_closes_the_preceding_output_constraint(tmp_path):
    ins, hkl = hinputs.synthetic(["C33"])
    ins = "\n".join(line for line in ins.splitlines() if not line.startswith("HFIX"))
    ins = hinputs.with_line(ins, "AFIX 2")
    lines = ins.splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith("C1 "))
    lines[i + 1:i + 1] = ["AFIX 30", "H1A 2 0 0 0 11 -1.5",
                         "H1B 2 0 0 0 11 -1.5", "H1C 2 0 0 0 11 -1.5", "AFIX 0"]
    r = run_both(tmp_path, "\n".join(lines), hkl)
    for program in ("shelxl", "takanawa"):
        assert r[program]["res"] and not stars(r, program)
        records = list(lexer.lex(r[program]["res"]))
        assert [record.words for record in records if record.keyword == "AFIX"] == [["2"], ["0"]]
        names = [record.keyword for record in records if record.kind == lexer.ATOM]
        assert names == ["C1", "H1A", "H1B", "H1C", "Z001", "Z002"]
    again = tmp_path / "again"
    again.mkdir()
    (again / "x.ins").write_text(r["takanawa"]["res"])
    (again / "x.hkl").write_text(hkl)
    proc = shelxl.run(again, "x", flags=("-t1",), mem="2g")
    assert not [line for line in proc.stdout.splitlines()
                if "**" in line and not any(word in line for word in NOISE)], proc.stdout
    written = (again / "x.res").read_text()
    assert "END" in written
    assert [name for name, _ in run_helpers.atoms(written)] == names


@pytest.mark.parametrize("n", [0, 1, 2])
def test_a_placed_acetylenic_hydrogen_ignores_a_long_extra_bond(tmp_path, n):
    key = hinputs.with_extra_neighbour("C163", .4)
    ins, hkl = hinputs.synthetic([key])
    r = run_both(tmp_path, ins.replace("HFIX 163 ", "HFIX %d " % (160 + n)), hkl)
    for program in ("shelxl", "takanawa"):
        assert r[program]["res"] and not stars(r, program)
    a, b = (hydrogen_atoms(r[program]["res"]) for program in ("shelxl", "takanawa"))
    assert set(a) == set(b) == {"H1"}
    assert a["H1"][0] == pytest.approx(b["H1"][0], abs=1e-5)
