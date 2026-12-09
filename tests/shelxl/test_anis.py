"""ANIS as shelxl applies it (docs/findings/anis.md): which atoms become anisotropic, the
Uij they get, and the warnings.  The input is the structure 1573263 (CL1 CL2 CL3 O1 N1 C1
C2 C3 [H3] C4 C5) with every atom isotropic, L.S. 0; the Uij of an isotropic atom are
those of a round atom in a cell with angles other than 90 degrees.
"""

import pytest

from takanawa.dev import shelxl

import hinputs
import run_helpers
from takanawa.shelx import lexer
from test_stop_read import run_both

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# (name, [(line, before the atom number)])  ->  which atoms are anisotropic
ACCEPTED = [
    ("all", [("ANIS", 0)]),
    ("n", [("ANIS 3", 0)]),
    ("negative-n", [("ANIS -3", 0)]),
    ("too-many", [("ANIS 99", 0)]),
    ("zero", [("ANIS 0", 0)]),
    ("names", [("ANIS C1 C2", 0)]),
    ("element", [("ANIS $Cl", 0)]),
    ("lower-case", [("anis c1", 0)]),
    ("in-the-middle", [("ANIS", 4)]),
    ("n-in-the-middle", [("ANIS 3", 4)]),
    ("names-after-atoms", [("ANIS C1", 8)]),
    ("n-then-n", [("ANIS 3", 0), ("ANIS 2", 0)]),
    ("n-then-bigger-n", [("ANIS 2", 0), ("ANIS 3", 0)]),
    ("all-then-n", [("ANIS", 0), ("ANIS 2", 0)]),
    ("names-then-n", [("ANIS C1", 0), ("ANIS 2", 0)]),
    ("n-then-names", [("ANIS 2", 0), ("ANIS CL2", 0)]),
    ("named-atom-uses-up-the-count", [("ANIS CL2", 0), ("ANIS 2", 0)]),
    ("n-then-n-later", [("ANIS 3", 0), ("ANIS 2", 4)]),
    ("n-and-name", [("ANIS 2 C3", 4)]),
    ("name-and-n", [("ANIS C3 2", 4)]),
    ("range", [("ANIS C1 > C5", 0)]),
    ("range-across-hydrogen", [("ANIS C2 > C5", 0)]),
    ("range-backwards", [("ANIS C5 > C2", 0)]),
    ("range-chain", [("ANIS O1 > N1 C4 > C5", 0)]),
    ("range-chain-of-three", [("ANIS N1 > C1 > C4", 0)]),
    ("range-then-name", [("ANIS C1 C3 > C4 CL1", 0)]),
    ("range-of-halogens", [("ANIS CL1 > CL3", 0)]),
    ("name-with-no-match", [("ANIS C99 C1", 0)]),
    ("hydrogen-name", [("ANIS H3 C1", 0)]),
    ("residue-name", [("ANIS_1 C1", 0)]),
    # a name that finds no atom is left out; '>' joins the last name found to the next found
    ("chain-over-a-missing-end", [("ANIS C1 > C99 > C3", 0)]),
    ("chain-over-a-missing-name", [("ANIS C1 C99 > C98 C3", 0)]),
    ("missing-name-before-the-range", [("ANIS C99 C1 > C3", 0)]),
    ("chain-goes-on", [("ANIS C1 > C3 C5", 0)]),
    ("chain-goes-on-over-a-missing-name", [("ANIS C1 > C3 > C99 C5", 0)]),
    ("chain-with-a-backward-link", [("ANIS C2 C1 > C3", 0)]),
    ("backward-then-forward", [("ANIS C3 > C1 C5", 0)]),
    ("backward-twice", [("ANIS C5 > C2 C3 C4", 0)]),
    ("backward-over-a-missing-name", [("ANIS C3 > C99 > C1", 0)]),
    ("ranges-and-missing-names", [("ANIS C99 C1 > C2 C98 > C4", 0)]),
    ("range-and-count", [("ANIS C1 > C2 2", 0)]),
]

STOPS = [
    ("less-than", "ANIS C5 < C2", "< NOT ALLOWED HERE"),
    ("greater-first", "ANIS > C1", "MISPLACED < OR >"),
    ("greater-last", "ANIS C1 >", "MISPLACED < OR >"),
    ("greater-alone", "ANIS >", "MISPLACED < OR >"),
    ("glued", "ANIS C1>C3", "SPACE NEEDED BEFORE AND AFTER < OR >"),
    ("no-start", "ANIS C99 > C3", "BADLY PLACED > ON ANIS INSTRUCTION"),
    ("no-start-and-another-name", "ANIS C99 > C3 C4", "BADLY PLACED > ON ANIS INSTRUCTION"),
    ("a-count-is-no-start", "ANIS 2 C99 > C3", "BADLY PLACED > ON ANIS INSTRUCTION"),
    ("element-as-start", "ANIS $Cl > C1", "BADLY PLACED > ON ANIS INSTRUCTION"),
    ("element-after-a-start", "ANIS $Cl $C > C5", "BADLY PLACED > ON ANIS INSTRUCTION"),
    ("element-as-end", "ANIS C1 > $Cl", "BADLY PLACED $CL ON ANIS INSTRUCTION"),
]


@pytest.fixture(scope="module")
def base():
    ins, hkl, _ = hinputs.stripped("1573263")
    return hinputs.isotropic(ins), hkl


def anisotropic(res):
    return [(name, len(values) >= 9) for name, values in run_helpers.atoms(res)]


@pytest.mark.parametrize("sfac", ["1.0", "1D0"])
def test_anis_element_selection_reads_real_sfac_numbers(tmp_path, sfac):
    ins, hkl = hinputs.synthetic(["C13"])
    ins = "\n".join(line for line in ins.splitlines() if not line.startswith("HFIX"))
    ins = ins.replace("C1   1 ", "C1   %s " % sfac)
    r = run_both(tmp_path, hinputs.with_line(ins, "ANIS $C"), hkl)
    assert r["shelxl"]["res"]
    assert all(anis for _, anis in anisotropic(r["shelxl"]["res"]))
    if sfac == "1D0":
        assert not r["takanawa"]["res"]
        assert "1D0" in r["takanawa"]["stars"][0]
    else:
        assert anisotropic(r["takanawa"]["res"]) == anisotropic(r["shelxl"]["res"])


@pytest.mark.parametrize("case", ACCEPTED, ids=[c[0] for c in ACCEPTED])
def test_the_atoms_anis_makes_anisotropic(tmp_path, base, case):
    name, lines = case
    ins, hkl = base
    for line, before in lines:
        ins = hinputs.with_line(ins, line, before_atom=before)
    r = run_both(tmp_path, ins, hkl)
    expected = [s for s in r["shelxl"]["stars"] if "Extinction" not in s]
    assert [s for s in r["takanawa"]["stars"]] == expected
    assert anisotropic(r["takanawa"]["res"]) == anisotropic(r["shelxl"]["res"])
    # the Uij of the new anisotropic atoms
    s_atoms = run_helpers.atoms(r["shelxl"]["res"])
    t_atoms = run_helpers.atoms(r["takanawa"]["res"])
    for (n1, v1), (n2, v2) in zip(s_atoms, t_atoms):
        assert n1 == n2 and len(v1) == len(v2)
        assert all(abs(a - b) < 2e-5 for a, b in zip(v1[4:], v2[4:])), n1


@pytest.mark.parametrize("case", STOPS, ids=[c[0] for c in STOPS])
def test_an_anis_shelxl_stops_at(tmp_path, base, case):
    name, line, message = case
    ins, hkl = base
    r = run_both(tmp_path, hinputs.with_line(ins, line), hkl)
    assert r["shelxl"]["stars"] == ["** %s **" % message]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]
    assert r["takanawa"]["fcf"] == r["shelxl"]["fcf"]           # while reading: the old one


def last(res, name):
    """The numbers of the last atom of this name in a .res (x y z sof, then U, or U11 U22 U33 U23
    U13 U12): the atom after any FRAG block before it."""
    return [values for n, values in run_helpers.atoms(res) if n == name][-1]


def test_a_name_in_a_fragment_is_not_an_atom_for_anis(tmp_path, base):
    # the coordinates of a FRAG ... FEND are not atoms (spec §5): ANIS C1 names the C1 after the
    # FEND, which shelxl makes anisotropic (the review of stage1/hfix: takanawa took the C1 of the
    # fragment for it and left the real one isotropic)
    ins, hkl = base
    ins = hinputs.with_line(ins, "ANIS C1")
    ins = hinputs.with_line(ins, "FRAG 17\nC1 1 0 0 0\nFEND", before_atom=5)
    r = run_both(tmp_path, ins, hkl)
    assert r["takanawa"]["stars"] == [s for s in r["shelxl"]["stars"] if "Extinction" not in s]
    shelxl_c1, takanawa_c1 = last(r["shelxl"]["res"], "C1"), last(r["takanawa"]["res"], "C1")
    assert len(shelxl_c1) == len(takanawa_c1) == 10        # x y z sof and six Uij
    assert all(abs(a - b) < 2e-5 for a, b in zip(shelxl_c1, takanawa_c1))


def test_a_name_only_in_a_fragment_is_no_match_for_anis(tmp_path, base):
    ins, hkl = base
    ins = hinputs.with_line(ins, "ANIS C9")
    ins = hinputs.with_line(ins, "FRAG 17\nC9 1 0 0 0\nFEND", before_atom=5)
    r = run_both(tmp_path, ins, hkl)
    assert "** Warning: no match for 1 atoms in ANIS **" in r["shelxl"]["stars"]
    assert r["takanawa"]["stars"] == [s for s in r["shelxl"]["stars"] if "Extinction" not in s]


@pytest.mark.parametrize("cod", ["2244034", "2022948", "1569783", "2022811", "2243923"])
def test_the_uij_of_round_atoms_in_other_cells_and_on_special_positions(tmp_path, cod):
    # triclinic (angles that are not 90), tetragonal with atoms on the 4-fold axis, cubic,
    # monoclinic with atoms on the mirror, hexagonal axes with atoms on the 3-fold axis
    ins, hkl, _ = hinputs.stripped(cod)
    ins = hinputs.with_line(hinputs.isotropic(ins), "ANIS")
    r = run_both(tmp_path, ins, hkl)
    s_atoms = run_helpers.atoms(r["shelxl"]["res"])
    t_atoms = run_helpers.atoms(r["takanawa"]["res"])
    assert [n for n, _ in s_atoms] == [n for n, _ in t_atoms]
    for (name, v1), (_, v2) in zip(s_atoms, t_atoms):
        assert len(v1) == len(v2), name
        assert all(abs(a - b) < 2e-5 for a, b in zip(v1[3:], v2[3:])), (name, v1, v2)


# ---------------------------------------------------------------- residues

def residue_base():
    """Two residues of three isotropic carbon atoms each (C1 C2 C3 in both), P1, L.S. 0."""
    lines = ["TITL residues", "CELL 0.71073 30 30 30 90 90 90", "ZERR 1 0 0 0 0 0 0", "LATT -1",
             "SFAC C", "UNIT 6", "L.S. 0", "WGHT 0.1", "FVAR 0.9"]
    for resi in (1, 2):
        lines.append("RESI %d" % resi)
        for k in range(1, 4):
            x = 0.1 * (k + 3 * (resi - 1))
            lines.append("C%d 1 %.4f 0.2000 0.3000 11 0.03" % (k, x))
    lines += ["HKLF 4", "END", ""]
    return "\n".join(lines), hinputs.SYNTHETIC_HKL


RESIDUE_CASES = [
    # (line, where): the line goes before RESI 1, inside RESI 1, inside RESI 2 or after the atoms
    ("ANIS C1_1 > C3_1", "start"),
    ("ANIS C2_1 > C3_1", "start"),
    ("ANIS C1_2 > C3_2", "start"),
    ("ANIS C3_1 > C2_2", "start"),
    ("ANIS C1_1 > C3_2", "start"),
    ("ANIS C1_* > C3_*", "start"),
    ("ANIS C1_1 > C3_3", "start"),
    ("ANIS C1_3 > C3_1", "start"),
    ("ANIS C1_2 > C99_2", "start"),
    ("ANIS C3_2 > C1_2", "start"),
    ("ANIS C1_1 > C3_1", "end"),
    ("ANIS C1_2 > C3_2", "end"),
    ("ANIS C2", "start"),
    ("ANIS C2", "resi1"),
    ("ANIS C2", "resi2"),
    ("ANIS C2", "end"),
    ("ANIS C1 > C3", "start"),
    ("ANIS C1 > C3", "resi2"),
    ("ANIS C2 > C1", "resi1"),
    ("ANIS C1 C3_2", "start"),
    ("ANIS_2 C1 > C3", "start"),
    ("ANIS_1 C2", "resi2"),
    ("ANIS_* C2", "resi2"),
    ("ANIS $C", "resi2"),
    ("ANIS 4", "resi2"),
]


def with_residue_line(text, line, where):
    records = text.split("\n")
    if where == "start":
        records.insert(records.index("RESI 1"), line)
    elif where == "resi1":
        records.insert(records.index("RESI 1") + 1, line)
    elif where == "resi2":
        records.insert(records.index("RESI 2") + 1, line)
    else:
        records.insert(records.index("HKLF 4"), line)
    return "\n".join(records)


def labelled(res):
    """['C1_1', ...] of the anisotropic atoms of a .res."""
    out, resi = [], 0
    for r in lexer.lex(res):
        if r.kind == lexer.INSTRUCTION and r.keyword == "RESI":
            resi = int(r.words[0])
        elif r.kind == lexer.ATOM and len(r.words) >= 9:
            out.append("%s_%d" % (r.keyword, resi))
    return out


@pytest.mark.parametrize("case", RESIDUE_CASES, ids=["%s %s" % c for c in RESIDUE_CASES])
def test_anis_names_with_residues(tmp_path, case):
    # a name with a residue number (C3_1) ends a range in that residue; a name without one
    # names the atom in every residue, wherever the instruction stands (not so for HFIX)
    line, where = case
    ins, hkl = residue_base()
    r = run_both(tmp_path, with_residue_line(ins, line, where), hkl)
    assert r["takanawa"]["stars"] == [s for s in r["shelxl"]["stars"] if "Extinction" not in s
                                      and "Friedel" not in s and "Absolute" not in s]
    assert labelled(r["takanawa"]["res"]) == labelled(r["shelxl"]["res"])


CLASS_VARIANTS = {"both": lambda i: i.replace("RESI 1", "RESI 1 ABC").replace("RESI 2", "RESI 2 ABC"),
                  "first": lambda i: i.replace("RESI 1", "RESI 1 ABC"),
                  "second": lambda i: i.replace("RESI 2", "RESI 2 ABC")}
CLASS_CASES = [("ANIS C2", "start"), ("ANIS C2", "resi2"), ("ANIS C1 > C3", "start"),
               ("ANIS C1 > C3", "resi2"), ("ANIS C1 C3_2", "start"), ("ANIS_ABC C2", "start"),
               ("ANIS_2 C2", "start"), ("ANIS $C", "resi2"), ("ANIS C2", "end"),
               ("ANIS C3_1 > C2_2", "start")]


@pytest.mark.parametrize("variant", list(CLASS_VARIANTS))
@pytest.mark.parametrize("case", CLASS_CASES, ids=["%s %s" % c for c in CLASS_CASES])
def test_anis_names_in_residues_with_classes(tmp_path, variant, case):
    # unlike HFIX (a name with no residue finds only the residues with no class), ANIS finds the
    # first atom of the name in the file whatever the class (docs/findings/anis.md §1a)
    line, where = case
    ins, hkl = residue_base()
    text = CLASS_VARIANTS[variant](with_residue_line(ins, line, where))
    r = run_both(tmp_path, text, hkl)
    assert r["takanawa"]["stars"] == [s for s in r["shelxl"]["stars"] if "Extinction" not in s
                                      and "Friedel" not in s and "Absolute" not in s]
    assert labelled(r["takanawa"]["res"]) == labelled(r["shelxl"]["res"])
