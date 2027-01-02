"""MOVE (manual; docs/findings/move-omit-atoms.md): the coordinates of the atoms that follow are x' = dx + sign x."""
import probe
import pytest

from takanawa import job
from takanawa.shelx import insfile, policy

HEAD = """TITL move
CELL 0.71073 10 11 12 90 100 90
ZERR 4 0.001 0.001 0.001 0 0.01 0
LATT 1
SYMM -X,0.5+Y,0.5-Z
SFAC C H
UNIT 16 16
L.S. 0
FVAR 1.0 0.6
"""


def read(body):
    return insfile.read(HEAD + body + "HKLF 4\nEND\n")


def sites(ins):
    return [tuple(c.written for c in atom.site) for atom in ins.atoms]


def test_the_move_acts_on_the_atoms_that_follow_until_the_next():
    ins = read("C1 1 0.1 0.2 0.3\nMOVE 0.5 0.1 0.2 -1\nC2 1 0.1 0.2 0.25\nC3 1 0.5 0 0\n"
               "MOVE 0 0.25\nC4 1 0.1 0.2 0.3\nMOVE\nC5 1 0.1 0.2 0.3\n")
    assert sites(ins) == [(0.1, 0.2, 0.3), (0.4, -0.1, -0.05), (0.0, 0.1, 0.2), (0.1, 0.45, 0.3), (0.1, 0.2, 0.3)]


def test_a_fixed_coordinate_stays_fixed_and_a_large_free_one_becomes_fixed():
    ins = read("MOVE 0.5 0 0 -1\nC1 1 10.1 0.2 10.25\nMOVE 6 0 0\nC2 1 0.1 0.2 0.3\n")
    c1, c2 = ins.atoms
    assert sites(ins) == [(10.4, -0.2, 9.75), (6.1, 0.2, 0.3)]
    assert [c.kind for c in c1.site] == ["fixed", "free", "fixed"]
    assert c1.site[0].p == pytest.approx(0.4) and c1.site[2].p == pytest.approx(-0.25)
    assert c2.site[0].kind == "fixed" and c2.site[0].p == pytest.approx(-3.9)


@pytest.mark.parametrize("move, moved", [
    ("MOVE 0.00003 0.00003 0.00003", False), ("MOVE 0.000099", False), ("MOVE 0.0001", True),
    ("MOVE 0.00004 0.00004 0.00004", True), ("MOVE 0 0 0 1", False), ("MOVE 0 0 0 -1", True),
    ("MOVE 0.5 0.5 0 1 5 6 7", True),
])
def test_a_small_move_of_sign_1_is_none(move, moved):
    ins = read(move + "\nC1 1 0.1 21.0 0.3\n") if not moved else read(move + "\nC1 1 0.1 0.2 0.3\n")
    assert (sites(ins)[0] != (0.1, 0.2, 0.3) and sites(ins)[0] != (0.1, 21.0, 0.3)) == moved


@pytest.mark.parametrize("body, message", [
    ("MOVE 0 0 0 2\nC1 1 0.1 0.2 0.3\n", "PARAMETER OUT OF RANGE"),
    ("MOVE 0 0 0 0\nC1 1 0.1 0.2 0.3\n", "PARAMETER OUT OF RANGE"),
    ("MOVE 0 0 0 1.001\nC1 1 0.1 0.2 0.3\n", "PARAMETER OUT OF RANGE"),
    ("MOVE 0.1 X\nC1 1 0.1 0.2 0.3\n", "ATOM NAMES NOT ALLOWED"),
    ("MOVE 0.5\nC1 1 0.1 21.0 0.3\n", "FREE VARIABLE REFERENCE PREVENTS MOVE"),
    ("MOVE 0.5\nC1 1 0.1 0.2 -21.0\n", "FREE VARIABLE REFERENCE PREVENTS MOVE"),
])
def test_the_errors_of_shelxl(body, message):
    with pytest.raises(insfile.ShelxError, match=message):
        read(body)


def test_the_free_variables_of_the_sof_and_of_u_are_moved_with_the_atom():
    ins = read("MOVE 0.5\nC1 1 0.1 0.2 0.3 21.0 -21.0\n")
    assert sites(ins) == [(0.6, 0.2, 0.3)]
    assert ins.atoms[0].sof.written == 21.0 and ins.atoms[0].u[0].written == -21.0


def test_the_atoms_of_hfix_are_not_moved():
    ins = read("HFIX 23 C2\nMOVE 0.5 0.5 0.5\nC1 1 0.1 0.2 0.3\nC2 1 0.2 0.2 0.3\nC3 1 0.3 0.2 0.3\n")
    assert [a.name.upper()[0] for a in ins.atoms] == ["C", "C", "H", "H", "C"]
    assert sites(ins) == [(0.6, 0.7, 0.8), (0.7, 0.7, 0.8), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.8, 0.7, 0.8)]


def test_a_suffix_is_refused():
    ins = read("RESI 2 ABC\nRESI 0\nMOVE_2 0.5\nC1 1 0.1 0.2 0.3\n")
    assert any("MOVE with a residue suffix" in e for e in policy.check(ins).errors)


def _run(tmp_path, ins_text, hkl, name="m"):
    tmp_path.mkdir()
    (tmp_path / (name + ".ins")).write_text(ins_text)
    (tmp_path / (name + ".hkl")).write_text(hkl)
    job.refine_files(tmp_path / (name + ".ins"))
    return (tmp_path / (name + ".res")).read_text()


def test_the_res_has_the_moved_atoms_and_no_move(tmp_path):
    ins = probe.ins_text(2)
    hkl = probe.hkl_text(ins)
    lines = ins.splitlines()
    first = next(k for k, line in enumerate(lines) if line.startswith("CO1 "))
    moved = "\n".join(lines[:first] + ["MOVE 0.5 0.5 0.5 -1"] + lines[first:]) + "\n"
    typed = []
    for line in lines:
        w = line.split()
        if len(w) >= 5 and w[0][0].isalpha() and w[0] in {"CO1", "O1", "N1", "C1", "C2", "C3", "H3A", "H3B", "H3C",
                                                            "O2A", "O2B"}:
            w[2:5] = ["%.5f" % (0.5 - float(x)) for x in w[2:5]]
            line = " ".join(w)
        typed.append(line)
    res = _run(tmp_path / "moved", moved, hkl)
    assert "MOVE" not in res
    body = lambda text: text[text.index("FVAR"):text.index("HKLF")]
    assert body(res) == body(_run(tmp_path / "typed", "\n".join(typed) + "\n", hkl))
