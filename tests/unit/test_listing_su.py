"""One decision whether name.lst writes the su (step L-6r, docs/findings/output-review.md, section 4): after at least
one cycle that solved the full matrix; not at L.S. 0 and not with CGLS, whose conjugate gradients give SHELXL no
covariance (no esd under the atoms, none in the BOND, CONF, RTAB, HTAB and MPLA tables, and takanawa's `Free
variables` block has none; a run of step L-6r on the probe: out/l6r/cgls)."""

import io
import os
import re

import pytest

import probe
from takanawa import job, listing_values
from takanawa.shelx import insfile

SU = re.compile(r"\( *\d")      # a number with its su in brackets: 1.5166 (0.0021), 113.08 ( 0.15)


def decision(text, cycles):
    return listing_values.su_written(insfile.read(text), cycles)


@pytest.mark.parametrize("solver, cycles, expected", [
    ("L.S. 3", 3, True), ("L.S. 3", 1, True), ("L.S. 0", 0, False), ("CGLS 3", 3, False), ("CGLS 0", 0, False),
    ("CGLS 2\nL.S. 3", 3, True), ("L.S. 2\nCGLS 3", 3, False)])
def test_su_are_written_after_a_full_matrix_cycle_only(solver, cycles, expected):
    text = probe.ins_text(ls_cycles=3).replace("L.S. 3", solver)
    assert decision(text, cycles) is expected


def test_the_free_variable_block_follows_the_solver_not_the_cycles():
    # the block is takanawa's own line (D119 turns it into a warning in the second half of step L-6r): its su stay
    # at L.S. 0 and go with CGLS
    assert listing_values.esds_solved(insfile.read(probe.ins_text(ls_cycles=0)))
    assert not listing_values.esds_solved(insfile.read(probe.ins_text(ls_cycles=2).replace("L.S. 2", "CGLS 2")))


def run(tmp_path, solver, extra):
    base = probe.ins_text(ls_cycles=2)
    ins = base.replace("L.S. 2", solver).replace("FVAR", "\n".join(extra) + "\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    return (tmp_path / "t.lst").read_text().splitlines()


TABLES = ["BOND $H", "RTAB DIST C1 C2", "RTAB ANGL C1 C2 C3", "RTAB TORS C1 C2 C3 O1", "MPLA C1 C2 C3 O1"]


def _free_variables(lst):
    """The warning that gives the free variables (a line of takanawa's own, step L-6r): ' ** Warning: free variables
    after the last cycle (a line SHELXL does not write; value[ and su]): FVAR 2 v [su]; ... **'."""
    line = next(line for line in lst if line.startswith(" ** Warning: free variables after the last cycle"))
    assert line.endswith(" **")
    return line[: -len(" **")]


def lines_after(lst, heading):
    k = next(i for i, line in enumerate(lst) if line.startswith(heading))
    return lst[k:]


def test_cgls_writes_no_su_in_the_geometry_tables_and_the_free_variables(tmp_path):
    (tmp_path / "ls").mkdir()
    (tmp_path / "cg").mkdir()
    ls, cg = run(tmp_path / "ls", "L.S. 2", TABLES), run(tmp_path / "cg", "CGLS 2", TABLES)
    # L.S. 2: su in every table and in the free variables
    for heading in (" Bond lengths and angles", " Distance DIST", " Angle ANGL", " Dihedral angle TORS"):
        assert any(SU.search(line) for line in lines_after(ls, heading)[:12]), heading
    assert "(a line SHELXL does not write; value and su): FVAR 2 " in _free_variables(ls)
    assert len(_free_variables(ls).split("FVAR 2 ")[1].split()) == 2      # the value and the su
    # CGLS: the form of L.S. 0, the free variables without su
    for heading in (" Bond lengths and angles", " Distance DIST", " Angle ANGL", " Dihedral angle TORS"):
        block = lines_after(cg, heading)[:12]
        assert not any(SU.search(line) for line in block), heading
    assert "(a line SHELXL does not write; value): FVAR 2 " in _free_variables(cg)
    assert len(_free_variables(cg).split("FVAR 2 ")[1].split()) == 1      # the value only
    # no parameter table and no correlation table either
    assert not any("shift/esd  parameter" in line or "Largest correlation matrix" in line for line in cg)
    assert "the esds of the atoms, of the BOND tables and of the free variables are those of the last cycle" not in "\n".join(cg)


def test_ls_0_keeps_the_su_of_the_free_variables_and_writes_none_in_the_tables(tmp_path):
    lst = run(tmp_path, "L.S. 0", TABLES)
    assert "(a line SHELXL does not write; value and su): FVAR 2 " in _free_variables(lst)
    assert not any(SU.search(line) for line in lines_after(lst, " Bond lengths and angles")[:12])
