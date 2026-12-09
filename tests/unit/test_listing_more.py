"""The one reading of MORE that the sections of name.lst follow (step L-6r, docs/findings/output-review.md,
section 2): `listing_values.level_of` is the integer part of |MORE| (1 for a MORE that is no number), and every
section that depends on MORE reads it.  The sections that SHELXL wrote for MORE -1 and -2 are those of MORE 1 and
2 (saved listings of the survey of step L-2 and a run of step L-6r: out/listing-basics/probe_more_minus{1,2}, out/l6r/shelxl-A)."""

import io
import os

import pytest

import probe
from takanawa import cycle_tables, job, listing_values
from takanawa.shelx import insfile


@pytest.mark.parametrize("more, level", [
    (-2.0, 2), (-1.0, 1), (0.0, 0), (0.5, 0), (1.0, 1), (1.5, 1), (2.5, 2), (-2.5, 2), (3.0, 3), (3.5, 3), (4.0, 4),
    (-3.0, 3), (float("nan"), 1), (float("inf"), 1), (float("-inf"), 1)])
def test_the_level_is_the_integer_part_of_the_absolute_value(more, level):
    assert listing_values.level_of(more) == level


def test_the_level_of_an_ins_is_that_of_the_last_more_before_hklf():
    base = probe.ins_text(ls_cycles=0)

    def level(text):
        return listing_values.listing_level(insfile.read(text))
    assert level(base) == 1
    assert level(base.replace("HKLF 4", "MORE 0\nHKLF 4")) == 0
    assert level(base.replace("HKLF 4", "MORE 3\nMORE -2\nHKLF 4")) == 2
    assert level(base.replace("HKLF 4", "MORE -1\nHKLF 4")) == 1
    assert level(base.replace("HKLF 4", "MORE 2.5\nHKLF 4")) == 2
    assert level(base.replace("END", "MORE 3\nEND")) == 1            # after HKLF: not read
    assert level(base.replace("HKLF 4", "MORE\nHKLF 4")) == 0         # no number: MORE 0 (named by the policy)
    assert level(base.replace("HKLF 4", "MORE abc\nHKLF 4")) == 1     # not a number: written as MORE 1
    assert listing_values.listing_level(None) == 1


@pytest.mark.parametrize("more, expected", [
    (3.0, (3, False)), (4.0, (3, False)), (3.5, (3, False)), (2.0, (1, False)), (2.5, (1, False)), (1.0, (1, False)),
    (-1.0, (1, False)), (-2.0, (1, False)), (0.0, (0, False)), (1.5, (1, False)),
    # a value that was not compared lists every row and is named
    (0.5, (3, True)), (-3.0, (3, True)), (6.0, (3, True)), (float("nan"), (3, True))])
def test_the_tables_of_the_restraints_read_the_same_number(more, expected):
    assert listing_values.restraint_table_level(more) == expected


def test_the_tables_of_the_cycles_take_the_level_of_the_same_function():
    for more in (-2.0, -1.0, 0.0, 1.0, 2.5, 3.0, -3.0, float("nan")):
        level = listing_values.level_of(more)
        assert (cycle_tables.correlation_rule(more) is None) == (level == 0)
        assert (cycle_tables.row_threshold(more, True) is None) == (level >= 3)


CYCLES = 2
RESTRAINT = "DFIX 1.52 0.02 C2 C3"


def run(tmp_path, more):
    base = probe.ins_text(ls_cycles=CYCLES)
    lines = [RESTRAINT] if more is None else ["MORE %s" % more, RESTRAINT]
    ins = base.replace("FVAR", "\n".join(lines) + "\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    stream = io.StringIO()
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=stream, flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    return (tmp_path / "t.lst").read_text().splitlines()


def count(lst, prefix):
    return sum(line.startswith(prefix) for line in lst)


# (the tables of the idealized hydrogen atoms, the contents of the cell, the largest correlation matrix elements,
# the first Summary of restraints) that a run writes for each MORE: the rows of the saved listings of SHELXL 2025/1
# (MORE -2 and -1 of the survey of step L-2 and the run of step L-6r)
SECTIONS = {
    "-2": (CYCLES + 1, 1, CYCLES, 1),
    "-1": (1, 0, 1, 0),
    "0": (0, 0, 0, 0),
    "1": (1, 0, 1, 0),
    "2": (CYCLES + 1, 1, CYCLES, 1),
    "2.5": (CYCLES + 1, 1, CYCLES, 1),
    "3": (CYCLES + 1, 1, CYCLES, 1),
}


@pytest.mark.parametrize("more", sorted(SECTIONS))
def test_the_sections_that_depend_on_more_follow_its_level(tmp_path, more):
    lst = run(tmp_path, more)
    hydrogens, contents, correlations, summary = SECTIONS[more]
    assert count(lst, " Idealized hydrogen atom generation before cycle") == hydrogens
    assert count(lst, " Unit-cell contents") == contents
    assert count(lst, " Largest correlation matrix elements") == correlations
    assert count(lst, " Summary of restraints for") == summary


HEADINGS = (" Idealized hydrogen atom generation", " Unit-cell contents", " Least-squares cycle",
            " Largest correlation matrix elements", " Summary of restraints for", " Final Structure Factor")


def test_a_negative_more_writes_the_headings_of_the_positive_one_in_the_same_order(tmp_path):
    (tmp_path / "plus").mkdir()
    (tmp_path / "minus").mkdir()
    plus, minus = run(tmp_path / "plus", "2"), run(tmp_path / "minus", "-2")

    def headings(lst):
        return [line[:40] for line in lst if line.startswith(HEADINGS)]      # the memory figures are measured
    assert headings(plus) == headings(minus)


def test_the_contents_of_the_cell_at_a_negative_more_are_named_where_shelxl_was_not_seen_to_write_them(tmp_path):
    # a UNIT that does not match the atoms writes the contents of the cell and a warning before them: seen for MORE 1
    # and -1 (a run of step L-6r: out/l6r/shelxl-C); for MORE -2 the contents are written whatever the UNIT, and a
    # mismatch with it was not seen
    base = probe.ins_text(ls_cycles=1)
    for more, named in (("-1", False), ("1", False), ("-2", True)):
        path = tmp_path / ("more" + more.replace("-", "m"))
        path.mkdir()
        text = base.replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 5").replace("FVAR", "MORE %s\nFVAR" % more, 1)
        (path / "t.ins").write_text(text)
        (path / "t.hkl").write_text(probe.hkl_text(base))
        old = os.getcwd()
        os.chdir(path)
        try:
            assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
        finally:
            os.chdir(old)
        lst = (path / "t.lst").read_text().splitlines()
        assert count(lst, " Unit-cell contents") == 1, more
        assert any("do not agree" in line for line in lst), more
        assert any("Unit-cell contents written for MORE %s " % more in line for line in lst) == named, more
