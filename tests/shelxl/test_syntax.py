"""How shelxl reads a line (docs/findings/syntax.md): an instruction is known by its first
four letters, a '(' after a character other than a blank starts a new number and ')' is a
separator, so a su in brackets (Olex2 writes TEMP -173.15(10)) is one more number, and
every instruction that takes only numbers counts them.  The input is the structure 1573263
with its hydrogen atom made by HFIX (the X-H distance depends on TEMP), L.S. 0.
"""

import re

import pytest

from takanawa.dev import shelxl

import hinputs
from test_stop_read import run_both

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

COD = "1573263"


def replaced(ins, key, line):
    """The .ins with its first `key` line replaced by `line`, or `line` put before FVAR."""
    lines = ins.split("\n")
    for i, text in enumerate(lines):
        if text.upper().startswith(key):
            lines[i] = line
            return "\n".join(lines)
    i = next(i for i, text in enumerate(lines) if text.startswith("FVAR"))
    lines.insert(i, line)
    return "\n".join(lines)


def hydrogen_lines(res):
    return [l for l in res.splitlines() if l.startswith("H")]


# (case, key, line); both programs must give the same ' ** ' lines, and the same H atoms
ACCEPTED = [
    ("temp", "TEMP", "TEMP -100"),
    ("temp-su", "TEMP", "TEMP -173.15(10)"),
    ("temp-glued", "TEMP", "TEMP-100"),
    ("temp-su-glued", "TEMP", "TEMP-100(2)"),
    ("temp-su-first", "TEMP", "TEMP 20(-100)"),
    ("temp-more", "TEMP", "TEMP -100 5"),
    ("temp-bracket-closed", "TEMP", "TEMP -100)"),
    ("temp-none", "TEMP", "TEMP"),
    ("fvar-su", "FVAR", "FVAR 0.60537(3)"),
    ("fvar-glued", "FVAR", "FVAR0.60537"),
    ("ls-glued", "L.S.", "L.S.0"),
    ("hklf-glued", "HKLF", "HKLF4"),
    ("hklf-su", "HKLF", "HKLF 4(1)"),
    ("latt-su", "LATT", "LATT 1(2)"),
    ("latt-glued", "LATT", "LATT1"),
    ("cell-glued", "CELL", "CELL0.56086 6.1616 22.3074 5.0396 90.000 99.356 90.000"),
    ("unit-glued", "UNIT", "UNIT20 8 12 4 4"),
    ("sfac-glued", "SFAC", "SFAC C  H  Cl N  O"),
]

STOPS = [
    ("temp-su-after-a-blank", "TEMP", "TEMP -100 (2)", "ATOM NAMES NOT ALLOWED"),
    ("temp-two-su", "TEMP", "TEMP -100.0(2)(3)", "ATOM NAMES NOT ALLOWED"),
    ("temp-empty-su", "TEMP", "TEMP -100()", "ATOM NAMES NOT ALLOWED"),
    ("temp-word", "TEMP", "TEMP abc", "ATOM NAMES NOT ALLOWED"),
    ("cell-su", "CELL", "CELL 0.56086(2) 6.1616 22.3074 5.0396 90.000 99.356 90.000",
     "BAD CELL"),
    ("zerr-su", "ZERR", "ZERR 4(1) 0.0003 0.0010 0.0002 0.000 0.001 0.000",
     "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("unit-su", "UNIT", "UNIT 20(1) 8 12 4 4", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("disp-su", "DISP", "DISP $C 0.0033(2) 0.0016 0", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("shel-su", "SHEL", "SHEL 10(1) 0.8", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("shel-one", "SHEL", "SHEL 10", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("size-su", "SIZE", "SIZE 0.2(1) 0.2 0.2", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("size-four", "SIZE", "SIZE 1 2 3 4", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("damp-su", "DAMP", "DAMP 0(1) 0", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("merg-su", "MERG", "MERG 2(1)", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("wght-seven", "WGHT", "WGHT 0.1 0 0 0 0 0 0", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("part-three", "PART", "PART 0 1 2", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("ls-four", "L.S.", "L.S. 0 0 0 0", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("omit-four", "OMIT", "OMIT 1 2 3 4", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("omit-none", "OMIT", "OMIT", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("latt-none", "LATT", "LATT", "PARAMETER OUT OF RANGE"),
]


@pytest.fixture(scope="module")
def base():
    ins, hkl, _ = hinputs.stripped(COD)
    return ins, hkl


@pytest.mark.parametrize("case", ACCEPTED, ids=[c[0] for c in ACCEPTED])
def test_a_line_shelxl_accepts(tmp_path, base, case):
    name, key, line = case
    ins, hkl = base
    r = run_both(tmp_path, replaced(ins, key, line), hkl)
    assert r["shelxl"]["stars"] == [], r["shelxl"]["lst"]
    assert r["takanawa"]["stars"] == []
    # the same hydrogen atom to 1e-5 (the last digit is a rounding)
    for a, b in zip(hydrogen_lines(r["shelxl"]["res"]), hydrogen_lines(r["takanawa"]["res"])):
        fa, fb = a.split(), b.split()
        assert fa[0] == fb[0]
        assert all(abs(float(x) - float(y)) < 2e-6 for x, y in zip(fa[2:5], fb[2:5]))


@pytest.mark.parametrize("case", STOPS, ids=[c[0] for c in STOPS])
def test_a_line_shelxl_stops_at(tmp_path, base, case):
    name, key, line, message = case
    ins, hkl = base
    r = run_both(tmp_path, replaced(ins, key, line), hkl)
    assert r["shelxl"]["stars"] == ["** %s **" % message]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]


def test_a_su_in_brackets_is_not_the_temperature(tmp_path, base):
    # TEMP 20(-100) is 20 degrees and one more number: the H atom is where TEMP 20 puts it,
    # not where TEMP -100 puts it
    ins, hkl = base
    results = []
    for name, line in (("a", "TEMP 20(-100)"), ("b", "TEMP 20")):
        (tmp_path / name).mkdir()
        results.append(run_both(tmp_path / name, replaced(ins, "TEMP", line), hkl))
    for program in ("shelxl", "takanawa"):
        assert hydrogen_lines(results[0][program]["res"]) == hydrogen_lines(
            results[1][program]["res"])


def test_a_su_in_brackets_in_an_atom_line(tmp_path, base):
    ins, hkl = base
    lines = ins.split("\n")
    i = next(i for i, l in enumerate(lines) if l.startswith("C1 "))
    words = lines[i].split()
    lines[i] = " ".join([words[0], words[1], words[2] + "(5)"] + words[3:])
    r = run_both(tmp_path, "\n".join(lines), hkl)
    assert r["shelxl"]["stars"] == ["** BAD ATOM OR UNKNOWN INSTRUCTION **"]
    assert r["takanawa"]["stars"] == r["shelxl"]["stars"]
