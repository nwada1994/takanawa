"""The layout of takanawa's .res against shelxl's (spec §9.1, D-27, D-33;
docs/findings/res-layout.md): the TITL lines, the blank lines, the WGHT and FVAR
lines and the AFIX 0 lines, on made-up input.  The first word of each line is
compared, not the numbers (the osf of L.S. 0 differs, I-25).  And shelxl reads the
.res takanawa writes.  Runs shelxl only where it is installed.
"""

import io
import re

import pytest

from takanawa import job
from takanawa.dev import shelxl

import test_fcf_compare as t  # centring_hkl: the made-up data

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

ATOMS = ["C1 1 0.13 0.21 0.37 11.0 0.05", "C2 1 0.45 0.35 0.60 11.0 0.05",
         "C3 1 0.25 0.55 0.10 11.0 0.05"]
CREATED = re.compile(r"^    created by (SHELXL-\d+/\d|takanawa \S+) at \d\d:\d\d:\d\d "
                     r"on \d\d-[A-Z][a-z]{2}-\d{4}$")


def ins(title=("TITL layout",), before=("WGHT 0.1 0",), c1_c2=(), c2_c3=(), tail=()):
    """A P -1 .ins with three carbons; the lists are the lines in the slots (title:
    under TITL, before: after L.S. and before C1, c1_c2 and c2_c3 between the atoms,
    tail: after C3 and before HKLF)."""
    lines = (list(title) + ["CELL 0.71073 8.0 9.0 10.0 90 100 90",
                            "ZERR 1 0.001 0.001 0.001 0 0.01 0", "LATT 1", "SFAC C",
                            "DISP $C 0.0033 0.0016 0", "UNIT 6", "L.S. 0"]
             + list(before) + [ATOMS[0]] + list(c1_c2) + [ATOMS[1]] + list(c2_c3)
             + [ATOMS[2]] + list(tail) + ["HKLF 4", "END"])
    return "\n".join(lines) + "\n"


CASES = {
    "titl-blank-lines": ins(title=("TITL layout", "    an indented comment", "   ", "")),
    "titl-res-lines": ins(title=("TITL layout", "    layout.res",
                                 "    created by SHELXL-2025/1 at 10:00:00 on 01-Oct-2026",
                                 "   ")),
    "runs-between-atoms": ins(c1_c2=("",), c2_c3=("   ", "")),
    "run-after-l-s-and-wght": ins(before=("", "WGHT 0.1 0", "")),
    "part-and-rem-end-runs": ins(c1_c2=("", "PART 0", "", "REM between")),
    "indented-notes-end-no-run": ins(c1_c2=("   ", "   note", "   ")),
    "afix-0": ins(c1_c2=("", "AFIX 0", ""), c2_c3=("AFIX 2",), tail=("AFIX 0", "AFIX 0")),
    "blank-before-hklf": ins(tail=("", "   ")),
    # WGHT and FVAR go before the first RESI, PART or AFIX that is before the first atom
    "resi-before-first-atom": ins(before=("WGHT 0.1 0", "RESI 1")),
    "part-before-first-atom": ins(before=("WGHT 0.1 0", "PART 1")),
    "rem-after-resi-before-first-atom": ins(before=("WGHT 0.1 0", "RESI 1", "REM note")),
    # A group left open at HKLF gets AFIX 0 immediately before HKLF.
    "afix-and-part-before-first-atom": ins(before=("WGHT 0.1 0", "PART 1", "AFIX 2"),
                                           tail=("AFIX 0",)),
    "afix-left-open": ins(c2_c3=("AFIX 2",)),
    "afix-left-open-with-blank": ins(c2_c3=("AFIX 2",), tail=("", "   ")),
    "afix-0-comment": ins(c2_c3=("AFIX 2",), tail=("AFIX 0 ! close",)),
    "afix-0-decimal": ins(c2_c3=("AFIX 2",), tail=("AFIX 0.0",)),
    "rigid-afix-left-open": ins(c1_c2=("AFIX 6",)),
    "resumed-afix-left-open": ins(before=("AFIX 6",), c1_c2=("AFIX 3",),
                                  c2_c3=("AFIX 5",)),
    "fvar-after-resi-before-first-atom": ins(before=("RESI 1", "FVAR 0.5")),
    # WGHT and FVAR are written just before the first atom (or RESI, PART, AFIX), whatever the
    # input has between its FVAR and there (docs/findings/eadp-exyz.md)
    "fvar-then-rem": ins(before=("WGHT 0.1 0", "FVAR 0.5", "REM note")),
    "fvar-then-dfix": ins(before=("WGHT 0.1 0", "FVAR 0.5", "DFIX 1.5 C1 C2")),
    "fvar-then-eadp": ins(before=("WGHT 0.1 0", "FVAR 0.5", "EADP C1 C2")),
    "eadp-before-fvar": ins(before=("EADP C1 C2", "WGHT 0.1 0", "FVAR 0.5")),
    "eadp-between-and-after-atoms": ins(c1_c2=("EADP C1 C2",), tail=("EADP C2 C3",)),
    # the FVAR and a REM, a blank line or a group before the first atom (the review of step 21)
    "fvar-rem-resi-before-first-atom": ins(before=("WGHT 0.1 0", "FVAR 0.5", "REM x", "RESI 1 ABC")),
    "fvar-blank-before-first-atom": ins(before=("WGHT 0.1", "FVAR 0.5", "")),
    "fvar-rem-part-before-first-atom": ins(before=("WGHT 0.1 0", "FVAR 0.5", "REM x", "PART 1")),
    "fvar-rem-afix-before-first-atom": ins(before=("WGHT 0.1 0", "FVAR 0.5", "REM x", "AFIX 2"),
                                           tail=("AFIX 0",)),
}


def run_both(tmp_path, text):
    """shelxl and takanawa (one thread) on the same .ins and .hkl; returns the .res of
    each as text."""
    hkl = t.centring_hkl(2)
    for program in ("shelxl", "takanawa"):
        (tmp_path / program).mkdir()
        (tmp_path / program / "x.ins").write_text(text, encoding="latin-1")
        (tmp_path / program / "x.hkl").write_text(hkl, encoding="latin-1")
    proc = shelxl.run(tmp_path / "shelxl", "x", flags=("-t1",), mem="2g")
    assert not [line for line in proc.stdout.splitlines() if "**" in line], proc.stdout
    job.run(str(tmp_path / "takanawa" / "x"), threads=1, stream=io.StringIO())
    return ((tmp_path / "shelxl" / "x.res").read_text(encoding="latin-1"),
            (tmp_path / "takanawa" / "x.res").read_text(encoding="latin-1"))


def layout(res_text):
    """The first word of each line from TITL to HKLF (an empty line is '')."""
    lines = res_text.split("\n")
    t0 = next(i for i, line in enumerate(lines) if line.startswith("TITL"))
    k = next(i for i, line in enumerate(lines) if line.startswith("HKLF"))
    return ["" if not line.strip() else line.split()[0] for line in lines[t0:k + 1]]


@pytest.mark.parametrize("name", sorted(CASES))
def test_res_layout_agrees_with_shelxl(tmp_path, name):
    shelxl_res, takanawa_res = run_both(tmp_path, CASES[name])
    assert layout(takanawa_res) == layout(shelxl_res), (
        "shelxl:\n" + shelxl_res + "\ntakanawa:\n" + takanawa_res)
    # First-word comparisons cannot catch the spacing of a closing AFIX.
    def closing_afix_lines(text):
        return [line for line in text.splitlines()
                if line.split()[:2] == ["AFIX", "0"]]
    assert closing_afix_lines(takanawa_res) == closing_afix_lines(shelxl_res)
    # the two lines under TITL: the name of the .res, and who created it
    for res_text in (shelxl_res, takanawa_res):
        lines = res_text.split("\n")
        assert lines[1] == "    x.res", lines[:3]
        assert CREATED.match(lines[2]), lines[:3]


@pytest.mark.parametrize("name", ["runs-between-atoms", "afix-left-open",
                                  "afix-0-comment", "resumed-afix-left-open"])
def test_shelxl_reads_the_res_takanawa_writes(tmp_path, name):
    _, takanawa_res = run_both(tmp_path, CASES[name])
    again = tmp_path / "again"
    again.mkdir()
    (again / "x.ins").write_text(takanawa_res, encoding="latin-1")
    (again / "x.hkl").write_text(t.centring_hkl(2), encoding="latin-1")
    proc = shelxl.run(again, "x", flags=("-t1",), mem="2g")
    assert not [line for line in proc.stdout.splitlines() if "**" in line], proc.stdout
    assert "END" in (again / "x.res").read_text(encoding="latin-1")
