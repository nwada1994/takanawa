"""What shelxl and takanawa leave behind when they stop: the ' ** ' lines, name.fcf and
name.res (docs/findings/command-line.md, docs/findings/unit.md).  name.fcf is emptied
once the reading is done, and the set-up of the model comes after that: a stop while
reading leaves the old name.fcf, a stop in the set-up leaves it empty.  The inputs are
made up (P -1, carbons, and the data of test_fcf_compare.centring_hkl).  Runs shelxl
only where it is installed.  The cases marked xfail are where takanawa's text or stage
still differs (docs/findings/command-line.md).
"""

import io

import pytest

from takanawa import job
from takanawa.dev import shelxl

import test_fcf_compare as t

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

OLD = "old map coefficients\n"
HEAD = """TITL stop
CELL 0.71073 8.0 9.0 10.0 90 100 90
ZERR 1 0.001 0.001 0.001 0 0.01 0
LATT 1
SFAC C H
DISP $C 0.0033 0.0016 0
UNIT 6 1
L.S. 0
WGHT 0.1 0
"""
C1 = "C1 1 0.13 0.21 0.37 11.0 0.05\n"
C2 = "C2 1 0.45 0.35 0.60 11.0 0.05\n"
C3 = "C3 1 0.25 0.55 0.10 11.0 0.05\n"
BAD = "C9 5 0.1 0.1 0.1 11.0 0.05\n"
TAIL = "HKLF 4\nEND\n"
ZERO_HKL = "   0   0   0    0.00    0.00   0\n"
ONE_HKL = "   1   0   0  100.00   5.00   1\n" + ZERO_HKL


def ins(head=HEAD, before="", atoms=(C1, C2, C3), after=""):
    """A .ins with the given lines before the atoms and after the last one."""
    return head + before + "".join(atoms) + after + TAIL


def run_both(tmp_path, text, hkl=None):
    """shelxl and takanawa (one thread) on the same .ins, with the same .hkl (None: no
    file) and an old name.fcf and name.res; returns what each wrote and printed."""
    for program in ("shelxl", "takanawa"):
        (tmp_path / program).mkdir()
        (tmp_path / program / "x.ins").write_text(text, encoding="latin-1")
        if hkl is not None:
            (tmp_path / program / "x.hkl").write_text(hkl, encoding="latin-1")
        (tmp_path / program / "x.fcf").write_text(OLD, encoding="latin-1")
        (tmp_path / program / "x.res").write_text("old\n", encoding="latin-1")
    proc = shelxl.run(tmp_path / "shelxl", "x", flags=("-t1",), mem="2g")
    buf = io.StringIO()
    code = job.run(str(tmp_path / "takanawa" / "x"), threads=1, stream=buf)
    out = {"shelxl": (proc.stdout, proc.returncode), "takanawa": (buf.getvalue(), code)}
    result = {}
    for program, (stdout, rc) in out.items():
        d = tmp_path / program
        result[program] = {
            "stars": [line.strip() for line in stdout.splitlines()
                      if line.strip().startswith("**") and not any(
                          text in line for text in (
                              "correction advice condition not verified",
                              "excessive weight parameters warning condition and values not verified",
                              "classical absolute-structure x and su are not verified for this model",
                              "Parsons x, su and quotient selection are not verified",
                              "absolute structure reliability, Friedel pair sufficiency and method selection warnings are not verified",
                              # the statistics of the reflections near the limits that SHELXL counts
                              # otherwise (the synthetic cells have integer edges, so a reflection with
                              # d = 5/6 A is in most of them; docs/findings/listing-reflections.md, section 4)
                              "unique reflection(s) have d within a relative",
                              "of the unique reflections possible for all the data are not in the data",
                              # SHELXL's definition of the first column of the esds under the atoms is not
                              # known (docs/findings/listing-atoms.md); takanawa names its estimate
                              "the first column of the esds in the table of the atoms",
                              # takanawa names the atoms whose esds it does not verify (AFIX n = 1 or 2, placed
                              # atoms) and the switch to the last cycle's matrix, which SHELXL always takes
                              "of an AFIX n = 1 or 2 group and of the placed atoms in the table of the atoms",
                              "are those of the last cycle: the normal matrix of the final structure is singular",
                              # takanawa names the forms it has not checked against SHELXL
                              # (docs/findings/listing-atoms.md, section 6): the dist row of an AFIX n = 4 group,
                              # and a MORE that is not an integer from -2 up
                              "the dist rows of the riding groups with AFIX n = 4",
                              "the parameter table and the correlation matrix for MORE",
                              # takanawa names the forms of the diagnostic sections that it has not checked
                              # against SHELXL (docs/findings/listing-diagnostics.md, section 6)
                              # (each is the start of the sentence of a warning, not of the report of an exception
                              # such as "Idealized hydrogen atom generation: KeyError: ...", which must show)
                              "Analysis of variance: the boundaries of the groups",
                              "Analysis of variance: with EXTI the K of the groups",
                              "Fourier peaks: the marks ^a",
                              "Fourier peaks: the nearest atoms of a peak on a special position",
                              "Shortest distances between peaks: ",
                              "Summary of restraints: the lines of the pairs",
                              "Summary of restraints: the lower limits of the negative DFIX",
                              "Summary of restraints: the targets given by a free variable",
                              "Idealized hydrogen atom generation: the atoms that determine the conformation",
                              "Idealized hydrogen atom generation: the atoms of an AFIX",
                              "Idealized hydrogen atom generation: the shift of",
                              "Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint",
                              "Floating origin restraints: with MORE 0",
                              # step L-6r: the notes of the input are takanawa's own lines, a warning each (SHELXL has
                              # none: the f' and f'' taken for an element without DISP, what is not applied or read)
                              "Warning: no DISP for ", "coordinates tied to free variables are refined freely",
                              "geometry is not re-idealised", " is not applied (first at line",
                              "include file at line", "OMIT of atoms at line", "after HKLF is ignored",
                              "FRAG/FEND fragments are read but not fitted",
                              "U on AFIX not applied to an anisotropic atom", "Warning: CONN atom selector",
                              "no WGHT suggested (", "CHIV centre",
                              # and the lines of the same step that name what takanawa writes of its own
                              "free variables after the last cycle", "L.S. 0 keeps the overall scale factor",
                              "the rule by which SHELXL writes a row or no row was not found",
                              "the rule by which SHELXL writes a row or no row was seen for a C donor",
                              "CGLS with MORE"))],
            "code": rc,
            "fcf": (d / "x.fcf").read_text(encoding="latin-1"),
            "res": (d / "x.res").read_text(encoding="latin-1"),
            "lst": (d / "x.lst").read_text(encoding="latin-1"),
        }
    return result


# the stops while reading: shelxl's ' ** ' line, and name.fcf is left as it was
READING_STOPS = [
    ("unit-missing", ins(head=HEAD.replace("UNIT 6 1\n", "")), ONE_HKL,
     ["** UNIT MISSING **"]),
    ("unit-repeated", ins(head=HEAD.replace("UNIT 6 1\n", "UNIT 6 1\nUNIT 6 1\n")), ONE_HKL,
     ["** REPEATED UNIT   INSTRUCTION **"]),
    ("unit-wrong-count", ins(head=HEAD.replace("UNIT 6 1", "UNIT 6")), ONE_HKL,
     ["** WRONG NUMBER OF NUMERICAL PARAMETERS **"]),
    ("unit-missing-before-bad-atom", ins(head=HEAD.replace("UNIT 6 1\n", ""), atoms=(C1, BAD)),
     ONE_HKL, ["** UNIT MISSING **"]),
    ("unit-missing-after-an-atom", ins(head=HEAD.replace("UNIT 6 1\n", ""),
                                       after="UNIT 6 1\n"), ONE_HKL,
     ["** UNIT MISSING **"]),
    ("cgls-before-unit", ins(head=HEAD.replace("UNIT 6 1\nL.S. 0\n", "CGLS 0\nUNIT 6 1\n")),
     ONE_HKL, ["** UNIT MISSING **"]),
    ("disp-two-numbers", ins(head=HEAD.replace("DISP $C 0.0033 0.0016 0",
                                               "DISP $C 0.0033 0.0016")), ONE_HKL,
     ["** WRONG NUMBER OF NUMERICAL PARAMETERS **"]),
    ("sfac-undefined", ins(atoms=(C1, BAD)), ONE_HKL, ["** BAD ATOM OR UNKNOWN INSTRUCTION **"]),
    ("incomplete-riding-group", ins(atoms=(C1, "AFIX 23\n")), ONE_HKL,
     ["** INCOMPLETE AFIX   GROUP **"]),
    ("no-reflections", ins(), ZERO_HKL, ["** NO REFLECTION DATA **"]),
]


@pytest.mark.parametrize("case", READING_STOPS, ids=[c[0] for c in READING_STOPS])
def test_a_stop_while_reading_matches_shelxl_and_keeps_the_old_fcf(tmp_path, case):
    name, text, hkl, stars = case
    r = run_both(tmp_path, text, hkl)
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"] == stars, (program, r[program]["lst"])
        assert r[program]["code"] == 0
        assert r[program]["fcf"] == OLD, program
        assert r[program]["res"] == "", program


def test_no_hkl_file_stops_with_the_terminal_line_only(tmp_path):
    # shelxl writes CANNOT OPEN to the terminal, not to name.lst (docs/findings/command-line.md)
    r = run_both(tmp_path, ins(), hkl=None)
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"] == ["** CANNOT OPEN FILE x.hkl **"]
        assert r[program]["fcf"] == OLD
        assert "CANNOT OPEN" not in r[program]["lst"], program


def test_an_undefined_dfix_atom_keeps_the_old_fcf(tmp_path):
    # the names of the restraints are read before the reflections (shelxl's text differs)
    r = run_both(tmp_path, ins(before="DFIX 1.5 C1 C9\n"), ONE_HKL)
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"], program
        assert r[program]["fcf"] == OLD, program


# the stops in the set-up of the model: name.fcf is empty when shelxl stops there
SET_UP_STOPS = [
    # a riding H on C1, which has no partner to ride on
    ("afix-23-no-partner", ins(atoms=(C1, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n",
                                      "AFIX 0\n", C2, C3)),
     ["** UNSUITABLE AFIX HYDROGENS FOLLOW C1",
      "** TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS **"]),
    ("afix-43-no-connectivity", ins(atoms=(C1, C2, C3, "AFIX 43\n", "H2 2 0 0 0 11 -1.2\n",
                                           "AFIX 0\n")),
     ["** BAD AFIX  43  CONNECTIVITY OR PART NUMBERS: C3 BONDS TO NO ATOMS",
      "** TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS **"]),
]


@pytest.mark.parametrize("case", SET_UP_STOPS, ids=[c[0] for c in SET_UP_STOPS])
def test_a_stop_in_the_set_up_leaves_the_fcf_empty(tmp_path, case):
    name, text, shelxl_stars = case
    r = run_both(tmp_path, text, ONE_HKL)
    assert r["shelxl"]["stars"] == shelxl_stars
    for program in ("shelxl", "takanawa"):
        assert r[program]["fcf"] == "", program
        assert r[program]["res"] == "", program
        assert any(line.startswith("**") for line in r[program]["stars"]), program


def test_the_text_of_an_afix_set_up_error_is_shelxls(tmp_path):
    text = ins(atoms=(C1, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n", "AFIX 0\n", C2, C3))
    r = run_both(tmp_path, text, ONE_HKL)
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]


def test_a_riding_group_on_a_bonded_carbon_keeps_the_old_fcf(tmp_path):
    # C2 is bonded to C1 at 1.5 A, so only the riding model is wrong (shelxl: at the reading)
    text = ins(atoms=("C1 1 0.2 0.2 0.2 11.0 0.05\n", "AFIX 13\n",
                      "C2 1 0.3875 0.2 0.2 11.0 0.05\n", "AFIX 0\n"))
    r = run_both(tmp_path, text, ONE_HKL)
    assert r["shelxl"]["fcf"] == OLD
    assert r["takanawa"]["fcf"] == OLD


def test_unqualified_dfix_looks_in_residue_zero_even_inside_resi(tmp_path):
    # This is residue scope, not lookup timing: no C1/C2 exists in residue zero.
    r = run_both(tmp_path, ins(before="RESI 1\nDFIX 1.5 C1 C2\n"), t.centring_hkl(2))
    for program in ("shelxl", "takanawa"):
        assert any('No match for C1' in s for s in r[program]["stars"])
        assert r[program]["res"] == ""
        assert r[program]["fcf"] == OLD


RIDING_NON_H = (C2, "AFIX 13\n", C3, "AFIX 0\n")
NEG_UEQ = ("C1 1 0.13 0.21 0.37 11.0 -0.03\n", "H1 2 0.2 0.2 0.2 11 -1.2\n")
AFTER_THE_READING = [
    # a riding group that holds a carbon atom stops shelxl after it has read the text of the
    # input, opened the .hkl and read the reflections, and after the Ueq dependence
    ("no-hkl-file", ins(atoms=RIDING_NON_H), None, "** CANNOT OPEN FILE x.hkl **"),
    ("no-reflection", ins(atoms=RIDING_NON_H), ZERO_HKL, "** NO REFLECTION DATA **"),
    ("unknown-atom-after", ins(atoms=RIDING_NON_H + (BAD,)), ONE_HKL,
     "** BAD ATOM OR UNKNOWN INSTRUCTION **"),
    ("bad-ueq", ins(atoms=RIDING_NON_H + NEG_UEQ), ONE_HKL, "** BAD Ueq DEPENDENCE FOR H1 **"),
    ("bad-ueq-and-no-reflection", ins(atoms=NEG_UEQ + (C2, C3)), ZERO_HKL,
     "** NO REFLECTION DATA **"),
    ("alone", ins(atoms=RIDING_NON_H), ONE_HKL,
     "** Riding model unsuitable for C3 - use DFIX, SADI or rigid group instead **"),
]


@pytest.mark.parametrize("case", AFTER_THE_READING, ids=[c[0] for c in AFTER_THE_READING])
def test_the_riding_model_error_comes_after_the_reflections(tmp_path, case):
    _, text, hkl, expected = case
    r = run_both(tmp_path, text, hkl)
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"] == [expected], program
        assert r[program]["fcf"] == OLD, program


def test_a_closed_group_with_no_atoms_is_no_stop(tmp_path):
    # AFIX 13 closed by AFIX 0 with no atom, and AFIX 2 open at HKLF: shelxl refines
    text = ins(before="AFIX 13\nAFIX 0\n", atoms=(C1, C2, C3), after="AFIX 2\n")
    r = run_both(tmp_path, text, t.centring_hkl(2))
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"] == [], program
        assert r[program]["fcf"] != OLD, program


# the names in the messages of the AFIX stops: _2 for an atom of the residue 2 and ^a for PART 1,
# for the pivot as well as the atoms it is bonded to; MISSING AFIX 0 gives the bare name
NAME_VARIANTS = {
    "plain": ("", ""),
    "residue": ("RESI 2\n", ""),
    "part": ("PART 1\n", "PART 0\n"),
    "residue-and-part": ("RESI 2\nPART 1\n", "PART 0\n"),
}


@pytest.mark.parametrize("variant", list(NAME_VARIANTS))
@pytest.mark.parametrize("kind", ["unsuitable", "riding", "missing"])
def test_the_atom_names_in_the_afix_messages(tmp_path, kind, variant):
    before, after = NAME_VARIANTS[variant]
    atoms = {
        "unsuitable": (before + C1, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n", "AFIX 0\n",
                       after + C2, C3),
        "riding": (before + C2, "AFIX 13\n", C3, "AFIX 0\n", after),
        "missing": (before + C1, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n",
                    "H2 2 0.5 0.5 0.6 11 -1.2\n", "H3 2 0.5 0.5 0.7 11 -1.2\n", "AFIX 0\n",
                    after + C2, C3),
    }[kind]
    r = run_both(tmp_path, ins(atoms=atoms), ONE_HKL)
    assert r["shelxl"]["stars"]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]


# the checks on an atom line come in an order: a word that is not a number first, then a riding
# group that has all its atoms (MISSING AFIX 0), then the SFAC number and the count of values
ATOM_LINES = [
    "C9 X", "C9 X 0.1 0.1", "C9 1 0.1 abc", "C9 5 0.1 abc 0.1 0.1", "C9 1 0.1 0.1 abc",
    "C9 1 0.1 0.1 0.1 11 0.05 abc", "C9 5 0.1 0.1 0.1 11.0 0.05", "C9 0 0.1 0.1 0.1",
    "C9 5 0.1", "C9 1 0.1 0.1", "C9", "C9 1.5 0.1 0.1 0.1",
    "C9 1.0 0.1 0.1 0.1", "C9 1. 0.1 0.1 0.1", "C9 +1 0.1 0.1 0.1", "C9 01 0.1 0.1 0.1",
    "C1 1 0.1 0.1 0.1 11 0.05", "C9 1 0.1 0.1 0.1 11 0.05",
]


@pytest.mark.parametrize("group, line", [(g, l) for l in ATOM_LINES for g in ("free", "full")]
                         + [("half", l) for l in ("C9 5 0.1", "C9 5 0.1 0.1 0.1 11.0 0.05", "C9")])
def test_the_order_of_the_checks_on_an_atom_line(tmp_path, group, line):
    first = {"free": (C1,),
             "full": (C1, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n", "H2 2 0.5 0.5 0.6 11 -1.2\n"),
             "half": (C1, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n")}[group]
    r = run_both(tmp_path, ins(atoms=first + (line + "\n", "AFIX 0\n", C2, C3)), ONE_HKL)
    assert r["takanawa"]["stars"][:1] == r["shelxl"]["stars"][:1]
    if group == "full" and line in ("C9", "C9 5 0.1 0.1 0.1 11.0 0.05"):
        # Missing or undefined SFAC is checked after a full riding group, while reading.
        for result in r.values():
            assert result["stars"] == ["** MISSING AFIX 0 (OR OTHER AFIX) BEFORE ATOM C9     **"]
            assert result["fcf"] == OLD
            assert result["res"] == ""
            assert result["code"] == 0


@pytest.mark.parametrize("exponent", ["1D-2", "1E-2"])
def test_exponent_in_atom_coordinate_stops_both(tmp_path, exponent):
    text = ins(atoms=(f"C1 1 {exponent} 0.21 0.37 11 0.05 0.05 0.05 0 0 0\n", C2, C3))
    r = run_both(tmp_path, text, ONE_HKL)
    for result in r.values():
        assert result["stars"]
        assert result["fcf"] == OLD
        assert result["res"] == ""
    assert exponent in r["takanawa"]["stars"][0]
