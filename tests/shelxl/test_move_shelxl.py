"""MOVE against shelxl (docs/findings/move-omit-atoms.md).

The synthetic structure of probe.py (P2(1)/c, a methyl group and two PARTs tied to a free variable) with MOVE in front of its atoms, refined
4 cycles: the equivalent structures (an inversion, half shifts of the origin, fixed 10 + p coordinates) agree with shelxl as a structure
typed in that place does.  The COD structures without their H atoms, with HFIX: shelxl does not move the atoms that HFIX makes, and MOVE
in front of the atoms leaves their places those of the moved parents.  Where shelxl stops, takanawa stops with the same words."""
import pytest

from takanawa.dev import compare, shelxl

import hinputs
import probe
from test_hfix_cod import check

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def put(text, before, line):
    """`text` with `line` in front of the first line that starts with the word `before`."""
    lines = text.splitlines()
    k = next(k for k, v in enumerate(lines) if v.split()[:1] == [before])
    return "\n".join(lines[:k] + [line] + lines[k:]) + "\n"


def fixed_c1(text):
    """C1 of the probe with three fixed coordinates."""
    return "\n".join("C1 1 10.10000 10.20000 10.12000 " + line.split(None, 5)[5] if line.startswith("C1 ") else line
                     for line in text.splitlines()) + "\n"


PROBE = probe.ins_text(4).replace("L.S. 4", "L.S. 4\nBOND $H\nCONF\nLIST 4")
CASES = {
    "inversion": put(PROBE.replace("L.S. 4", "L.S. 4\nACTA"), "CO1", "MOVE 0.5 0.5 0.5 -1"),
    "shift": put(PROBE, "CO1", "MOVE 1.5 0.5 0"),
    "two_moves": put(put(PROBE, "CO1", "MOVE 0.5 0.5 0.5"), "C2", "MOVE 0.5 0.5 0.5 1"),
    "fixed": put(fixed_c1(PROBE), "CO1", "MOVE 0.5 0.5 0.5 -1"),
    "five_numbers": put(PROBE, "CO1", "MOVE 0.5 0.5 0.5 1 5 6 7"),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_an_equivalent_structure_made_by_move(case, tmp_path):
    ins = CASES[case]
    c = compare.compare(ins, probe.hkl_text(probe.ins_text(4)), tmp_path, name="m", mem="2g")
    assert not c.failures, compare.format_comparison(c)
    res = (tmp_path / "takanawa" / "m.res").read_text()
    assert "MOVE" not in res and "MOVE" not in (tmp_path / "shelxl" / "m.res").read_text()


# COD structures with H groups; Pbca, Pbcn and P-1 take the half shift and the inversion as the same structure
@pytest.mark.parametrize("cod", ["2023085", "2023204", "2023249"])
@pytest.mark.parametrize("move", ["MOVE 0.5 0.5 0.5", "MOVE 0.5 0.5 0.5 -1"])
def test_hfix_atoms_are_not_moved(tmp_path, cod, move):
    def edit(ins):
        lines = ins.splitlines()
        # after the HFIX lines, which hinputs.stripped puts in front of the first atom
        k = max(k for k, v in enumerate(lines) if v.startswith("HFIX")) + 1
        return "\n".join(lines[:k] + [move] + lines[k:]) + "\n"
    r, _ = check(tmp_path, cod, edit=edit)
    assert "MOVE" not in r["takanawa"]["res"]


@pytest.mark.parametrize("line, words", [
    ("MOVE 0.5", "FREE VARIABLE REFERENCE PREVENTS MOVE"),
    ("MOVE 0 0 0 2", "PARAMETER OUT OF RANGE"),
    ("MOVE 0 0 0 0.9", "PARAMETER OUT OF RANGE"),
])
def test_move_stops_both(line, words, tmp_path):
    ins = probe.ins_text(0).replace("C1 1 0.10000 0.20000 0.12000", "C1 1 0.10000 21.00000 0.12000")
    (tmp_path / "m.ins").write_text(put(ins, "CO1", line))
    (tmp_path / "m.hkl").write_text(probe.hkl_text(probe.ins_text(0)))
    shelxl.run(tmp_path, "m", flags=("-t1",), mem="2g")
    assert words in (tmp_path / "m.lst").read_text()
    from takanawa.shelx import insfile
    with pytest.raises(insfile.ShelxError, match=words):
        insfile.read((tmp_path / "m.ins").read_text())
