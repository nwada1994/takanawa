"""The line ` Floating origin restraints generated` of name.lst against shelxl's (step L-6e, the direction of the
review fixes; docs/findings/listing-diagnostics.md, section 13): written after the connectivity table and the first
Summary of restraints, in front of the reflection data (one more blank line after it), in a polar space group when the
refinement has a cycle and solves the full matrix and no atom has all three coordinates fixed.  And the origin-fixing
restraints themselves (step L-6o, section 14): shelxl generates none with CGLS and none with an atom that has all three
coordinates fixed, and counts none then; takanawa's numbers, coordinates and esds agree.  Runs shelxl only where it is
installed."""

import re

import pytest

from takanawa.dev import compare, listing_reflections_check as check, shelxl

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

LINE = " Floating origin restraints generated"
P1 = ("LATT 1\nSYMM -X,0.5+Y,0.5-Z\n", "LATT -1\n")
P21 = ("LATT 1\nSYMM -X,0.5+Y,0.5-Z\n", "LATT -1\nSYMM -X,0.5+Y,-Z\n")
PC = ("LATT 1\nSYMM -X,0.5+Y,0.5-Z\n", "LATT -1\nSYMM X,-Y,0.5+Z\n")


def polar_ins(group, cycles=2, more=None, cgls=False, fixed_atom=False, dfix=False, afix1=False):
    """The made-up structure of probe.py in a polar space group (P1, P2(1) or Pc), with the instructions asked for.
    afix1: C1 in an AFIX 1 group (its sign is free; its site is not refined)."""
    text = probe.ins_text(ls_cycles=cycles).replace(*group)
    if dfix:
        text = text.replace("HKLF 4", "DFIX 2.0 0.02 CO1 O1\nHKLF 4")
    if cgls:
        text = text.replace("L.S. %d\n" % cycles, "CGLS %d\n" % cycles)
    if more is not None:
        text = text.replace("WGHT ", "MORE %d\nWGHT " % more, 1)
    if fixed_atom:
        text = text.replace("CO1 5 0.10000 0.20000 0.30000", "CO1 5 10.10000 10.20000 10.30000")
    if afix1:
        c1 = "C1 1 0.10000 0.20000 0.12000 11.0 0.035 0.030 0.033 0.001 0.007 0.002"
        text = text.replace(c1, "AFIX 1\n" + c1 + "\nAFIX 0")
    return text


def around(listing):
    """(blank lines in front of the line, blank lines after it) or None when the line is missing."""
    lines = listing.split("\n")
    k = next((i for i, line in enumerate(lines) if line.rstrip() == LINE), None)
    if k is None:
        return None
    before = after = 0
    while not lines[k - 1 - before].strip():
        before += 1
    while not lines[k + 1 + after].strip():
        after += 1
    return before, after


def both(tmp_path, ins):
    return check.run_both(ins, probe.hkl_text(ins), tmp_path, "floating")


@pytest.mark.parametrize("group", [P1, P21], ids=["P1", "P21"])
@pytest.mark.parametrize("more", [None, 0, 3])
def test_the_line_is_written_in_a_polar_space_group_with_the_blank_lines_of_shelxl(tmp_path, group, more):
    out = both(tmp_path, polar_ins(group, more=more))
    shelxl_listing, takanawa_listing = out["shelxl"][1], out["takanawa"][1]
    assert around(shelxl_listing) is not None, "shelxl wrote no line"
    assert around(takanawa_listing) == around(shelxl_listing)
    # the line takes the blank line that MORE 0 leaves after the echo of the instructions, and the data have one more
    assert around(shelxl_listing) == ((3, 3) if more == 0 else (2, 3))
    assert check.differences(shelxl_listing, takanawa_listing) == []
    assert LINE not in out["takanawa"][0]       # name.lst only


@pytest.mark.parametrize("kwargs", [{"cycles": 0}, {"cgls": True}, {"fixed_atom": True}], ids=["L.S. 0", "CGLS", "fixed"])
def test_the_line_is_not_written_without_a_cycle_with_cgls_or_with_an_atom_with_all_coordinates_fixed(tmp_path, kwargs):
    out = both(tmp_path, polar_ins(P1, **kwargs))
    assert around(out["shelxl"][1]) is None and around(out["takanawa"][1]) is None
    assert check.differences(out["shelxl"][1], out["takanawa"][1]) == []


def test_no_line_in_a_space_group_that_is_not_polar(tmp_path):
    out = both(tmp_path, probe.ins_text(ls_cycles=2))
    assert around(out["shelxl"][1]) is None and around(out["takanawa"][1]) is None
    assert check.differences(out["shelxl"][1], out["takanawa"][1]) == []


# ---- the origin-fixing restraints themselves (step L-6o) ----------------------------------------------------------

GOOF = re.compile(r"Restrained GooF =\s*[\d.]+ for\s+(\d+) restraints")
REM = re.compile(r"REM\s+\d+ parameters refined using\s+(\d+) restraints")

# (kwargs of polar_ins, shelxl generates the origin-fixing restraints of the polar directions)
KINDS = {
    "full matrix": ({}, True),
    "CGLS": ({"cgls": True}, False),
    "fixed atom": ({"fixed_atom": True}, False),
    "CGLS and a fixed atom": ({"cgls": True, "fixed_atom": True}, False),
    "AFIX 1 group": ({"afix1": True}, True),
}


def numbers_in(program_listing, program_res):
    return [int(n) for n in GOOF.findall(program_listing)], [int(n) for n in REM.findall(program_res)]


@pytest.mark.parametrize("group, directions", [(P1, 3), (P21, 1), (PC, 2)], ids=["P1", "P21", "Pc"])
@pytest.mark.parametrize("dfix", [False, True], ids=["no restraint", "DFIX"])
@pytest.mark.parametrize("kind", list(KINDS))
def test_the_number_of_restraints_is_shelxls_with_cgls_and_with_a_fixed_atom(tmp_path, group, directions, dfix, kind):
    kwargs, generated = KINDS[kind]
    out = both(tmp_path, polar_ins(group, cycles=3, dfix=dfix, **kwargs))
    expected = int(dfix) + (directions if generated else 0)
    shelxl_res = (tmp_path / "shelxl" / "floating.res").read_text(encoding="latin-1")
    takanawa_res = (tmp_path / "takanawa" / "floating.res").read_text(encoding="latin-1")
    shelxl_numbers = numbers_in(out["shelxl"][1], shelxl_res)
    # every cycle and the final calculation, and the REM of the .res
    assert shelxl_numbers == ([expected] * 4, [expected])
    assert numbers_in(out["takanawa"][1], takanawa_res) == shelxl_numbers


@pytest.mark.parametrize("group", [P1, P21, PC], ids=["P1", "P21", "Pc"])
@pytest.mark.parametrize("dfix", [False, True], ids=["no restraint", "DFIX"])
def test_the_atom_with_all_coordinates_fixed_gives_shelxls_coordinates_esds_and_statistics(tmp_path, group, dfix):
    ins = polar_ins(group, cycles=8, dfix=dfix, fixed_atom=True)
    result = compare.compare(ins, probe.hkl_text(ins), tmp_path, "fixed")
    assert not result.failures, compare.format_comparison(result)


@pytest.mark.parametrize("group", [P1, P21, PC], ids=["P1", "P21", "Pc"])
def test_cgls_gives_shelxls_statistics_and_number_of_restraints(tmp_path, group):
    ins = polar_ins(group, cycles=8, cgls=True)
    result = compare.compare(ins, probe.hkl_text(ins), tmp_path, "cgls")
    summary = [row for row in result.rows if row.summary and row.item != "max shift/su, last cycle"]
    assert summary and all(row.ok for row in summary), compare.format_comparison(result)


@pytest.mark.parametrize("group", [P1, P21, PC], ids=["P1", "P21", "Pc"])
def test_an_atom_in_an_afix_1_group_gives_shelxls_statistics_with_the_origin_rows_counted(tmp_path, group):
    # SHELXL generates the origin-fixing restraints with an atom in an AFIX 1 group, and counts them (the numbers
    # of the KINDS test).  Its coordinates and esds along the polar axes differ from SHELXL's by about 1e-5 as in a
    # polar structure without the group (spec I-9, section 14.5), so only the statistics are compared here.
    ins = polar_ins(group, cycles=8, afix1=True)
    result = compare.compare(ins, probe.hkl_text(ins), tmp_path, "afix1")
    summary = [row for row in result.rows if row.summary and row.item != "max shift/su, last cycle"]
    assert summary and all(row.ok for row in summary), compare.format_comparison(result)
