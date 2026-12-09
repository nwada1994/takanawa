import datetime

import pytest

from takanawa import __version__
from takanawa.shelx import build, insfile, write_res

from test_build import RES


def coded(ins):
    return [(a.name, a.sfac, [c.written for c in a.site], a.sof.written,
             [c.written for c in a.u], a.part, a.residue_number, a.afix)
            for a in ins.atoms]


def test_unchanged_model_reads_back_the_same():
    model = build.build(RES)
    text = write_res.write(model.ins, model.xray_structure, model.free_variables,
                           write_res.tail_lines("t"))
    again = insfile.read(text)
    assert coded(again) == coded(model.ins)
    assert again.fvar == model.ins.fvar
    assert text.rstrip().endswith("END")


def test_a_q_atom_is_refined_and_written_before_hklf():
    text = RES.replace("HKLF 4", "Q1 1 0.2 0.3 0.4 11 0.05 8.15\nHKLF 4")
    model = build.build(text)
    q = model.xray_structure.scatterers()[-1]
    assert q.label == "Q1" and q.scattering_type == "C"
    q.site = (0.21, 0.31, 0.41)
    written = write_res.write(model.ins, model.xray_structure, model.free_variables)
    assert written.index("Q1") < written.index("HKLF")
    again = insfile.read(written)
    assert [c.written for c in again.atoms[-1].site] == [0.21, 0.31, 0.41]
    assert "8.15" not in written


@pytest.mark.parametrize("name", ["C9", "Q1"])
def test_unused_fragment_atoms_are_kept_outside_the_refined_model(name):
    fragment = "FRAG 17 1 1 1 90 90 90\n%s 1 0.2 0.3 0.4\nFEND\n" % name
    model = build.build(RES.replace("HKLF 4", fragment + "HKLF 4"))
    assert name not in [s.label for s in model.xray_structure.scatterers()]
    written = write_res.write(model.ins, model.xray_structure, model.free_variables)
    assert fragment in written
    assert len(insfile.read(written).atoms) == len(model.ins.atoms)


def test_codes_are_kept_and_free_values_replaced():
    model = build.build(RES)
    xs = model.xray_structure
    sc = xs.scatterers()
    sc[1].site = (0.21, 0.31, 0.58)          # O1, free coordinates
    fvar = [0.9, 0.65]
    text = write_res.write(model.ins, xs, fvar)
    again = insfile.read(text)
    o1 = again.atoms[1]
    assert [c.written for c in o1.site] == [0.21, 0.31, 0.58]
    o3 = next(a for a in again.atoms if a.name == "O3")
    assert o3.sof.written == 21.0                    # still tied to fv2
    h1a = next(a for a in again.atoms if a.name == "H1A")
    assert h1a.u[0].written == -1.5                  # still riding
    assert again.fvar == fvar


def test_fvar_lines():
    assert write_res.fvar_lines([0.05479, 0.44072]) == [
        "FVAR       0.05479   0.44072"]
    assert len(write_res.fvar_lines([0.1] * 8)) == 2


# ---------------------------------------------------------------- WGHT, TITL
# What shelxl 2025/1 writes (docs/findings/wght-suggestion.md, section 1)

def test_input_wght_as_shelxl_writes_it():
    assert write_res.input_wght_line((0.03, 0.5)) == "WGHT    0.030000    0.500000"
    assert write_res.input_wght_line((0.0426,)) == "WGHT    0.042600"
    assert write_res.input_wght_line((0.05, 0.0)) == "WGHT    0.050000"
    assert write_res.input_wght_line((0.0, 0.0)) == "WGHT    0.000000"
    assert write_res.input_wght_line((0.0, 0.5)) == "WGHT    0.000000    0.500000"
    assert write_res.input_wght_line((0.1, 0, 0, 0, 0, 0.33333)) == "WGHT    0.100000"
    # f within about 1e-4 of 1/3 is left out, b..e only when 0
    assert write_res.input_wght_line((0.03, 0.5, 0, 0, 0, 0.3334)) == "WGHT    0.030000    0.500000"
    assert write_res.input_wght_line((0.03, 0.5, 0, 0, 0, 0.3335)) == (
        "WGHT    0.030000    0.500000    0.000000    0.000000    0.000000    0.333500")
    assert write_res.input_wght_line((0.03, 0.5, 0, 0, 0, 0.3332)).endswith("0.333200")
    assert write_res.input_wght_line((0.03, 0.00005)) == "WGHT    0.030000    0.000050"
    assert write_res.input_wght_line((0.03, 0.5, 0.0)) == "WGHT    0.030000    0.500000"
    # single precision, as shelxl keeps it
    assert write_res.input_wght_line((0.00001, 123.456789)) == "WGHT    0.000010  123.456787"


def _written(ins_text, **kw):
    model = build.build(ins_text)
    return write_res.write(model.ins, model.xray_structure, model.free_variables,
                           write_res.tail_lines("t"), **kw).split("\n")


def test_wght_goes_just_before_fvar_once():
    lines = _written(RES.replace("WGHT 0.05 1.2", "WGHT 0.05 1.2\nLIST 4"))
    i = next(k for k, line in enumerate(lines) if line.startswith("FVAR"))
    assert lines[i - 1] == "WGHT    0.050000    1.200000"
    assert lines[i - 2] == "LIST 4"
    assert sum(line.startswith("WGHT") for line in lines) == 1


def test_last_wght_wins_and_a_missing_one_is_the_default():
    lines = _written(RES.replace("WGHT 0.05 1.2", "WGHT 0.05 1.2\nWGHT 0.07 =\n   1.5"))
    assert [line for line in lines if line.startswith("WGHT")] == ["WGHT    0.070000    1.500000"]
    lines = _written(RES.replace("WGHT 0.05 1.2\n", ""))
    i = next(k for k, line in enumerate(lines) if line.startswith("FVAR"))
    assert lines[i - 1] == "WGHT    0.100000"


NOW = datetime.datetime(2026, 10, 12, 7, 5, 9)
TAKANAWA = "    created by takanawa %s at 07:05:09 on 12-Oct-2026" % __version__


def test_title_lines():
    assert write_res.title_lines("x.res", NOW) == ["    x.res", TAKANAWA]


@pytest.mark.parametrize("under", [
    [],
    ["    old.res", "    created by SHELXL-2019/1 at 12:19:40 on 12-Feb-2024"],
    ["    old.res"],
    ["    created by SHELXL-2019/1 at 12:19:40 on 12-Feb-2024"],
    ["    my own comment"],
    ["    a.res", "    b", "    c"],
    ["\told.res", "\tcreated by x"],
])
def test_lines_under_titl_are_replaced_by_two(under):
    lines = RES.split("\n")
    text = "\n".join(lines[:1] + under + lines[1:])
    out = _written(text, res_name="x.res", now=NOW)
    assert out[:4] == [lines[0], "    x.res", TAKANAWA, lines[1]]


def test_rem_and_empty_lines_under_titl_are_kept():
    lines = RES.split("\n")
    for kept in ("REM a remark", ""):
        text = "\n".join(lines[:1] + [kept] + lines[1:])
        out = _written(text, res_name="x.res", now=NOW)
        assert out[:5] == [lines[0], "    x.res", TAKANAWA, kept, lines[1]]


def test_without_a_name_the_title_lines_are_left_alone():
    lines = RES.split("\n")
    text = "\n".join(lines[:1] + ["    old.res"] + lines[1:])
    assert _written(text)[:2] == [lines[0], "    old.res"]


def test_indented_comments_go_everywhere_continuations_stay():
    """shelxl 2025/1: indented comment lines with something on them are
    dropped wherever they are, lines of blanks become empty lines, REM and
    continuation lines (of DFIX here) stay."""
    lines = RES.split("\n")
    cell = next(i for i, line in enumerate(lines) if line.startswith("CELL"))
    unit = next(i for i, line in enumerate(lines) if line.startswith("UNIT"))
    text = "\n".join(lines[:cell + 1] + ["   an indented comment", "    ", "\ttab comment",
                                         "REM a rem line"]
                     + lines[cell + 1:unit + 1] + ["DFIX 1.52 0.02 O1 =", "   CO1",
                                                    "   another comment"]
                     + lines[unit + 1:])
    out = _written(text, res_name="x.res", now=NOW)
    i = out.index(lines[cell])
    assert out[i + 1:i + 3] == ["", "REM a rem line"]
    j = out.index("DFIX 1.52 0.02 O1 =")
    assert out[j + 1] == "   CO1"
    assert out[j + 2] == lines[unit + 1]
    assert not any("comment" in line for line in out)
    # without the name of the .res nothing is dropped
    assert "   an indented comment" in _written(text)


# ---------------------------------------------------------------- blank lines, AFIX 0
# What shelxl 2025/1 writes (docs/findings/res-layout.md): a run of blank lines gives
# one empty line, but only while no instruction (or REM line) has been written since
# the last one; WGHT and FVAR do not count, atoms do not count, indented comments end
# no run.  An AFIX 0 is written only when the AFIX before it was not 0.

LAYOUT = """TITL layout
CELL 0.71073 8.0 9.0 10.0 90 100 90
ZERR 1 0.001 0.001 0.001 0 0.01 0
LATT 1
SFAC C
UNIT 3
L.S. 0
%s
C1 1 0.13 0.21 0.37 11.0 0.05
%s
C2 1 0.45 0.35 0.60 11.0 0.05
%s
C3 1 0.25 0.55 0.10 11.0 0.05
HKLF 4
END
"""
# the three slots of LAYOUT: after L.S. (before the first atom), between C1 and C2,
# between C2 and C3


def _ins(head="WGHT 0.1 0", c1_c2="", c2_c3=""):
    return LAYOUT % (head, c1_c2, c2_c3)


def _at(lines, name):
    return next(i for i, line in enumerate(lines) if line.split()[:1] == [name])


def _between(lines, first, second):
    return lines[_at(lines, first) + 1:_at(lines, second)]


def _body(text, **kw):
    """The lines from TITL to HKLF of the .res written for `text`."""
    lines = _written(text, **kw)
    return lines[:lines.index("HKLF 4") + 1]


def test_a_run_of_blank_lines_is_one_empty_line():
    lines = _body(_ins(c1_c2="\n   \n\n   \n"), res_name="x.res", now=NOW)
    assert _between(lines, "C1", "C2") == [""]


def test_blank_lines_under_titl_give_one_empty_line():
    text = LAYOUT.replace("TITL layout\n", "TITL layout\n   \n\n") % ("WGHT 0.1 0", "", "")
    lines = _written(text, res_name="x.res", now=NOW)
    assert lines[:5] == ["TITL layout", "    x.res", TAKANAWA, "",
                         "CELL 0.71073 8.0 9.0 10.0 90 100 90"]


def test_a_second_run_between_atoms_is_dropped():
    # the run after C1 is written; the one after C2 is not (no instruction since)
    lines = _body(_ins(c1_c2="\n", c2_c3="   \n"), res_name="x.res", now=NOW)
    assert _between(lines, "C1", "C2") == [""]
    assert _between(lines, "C2", "C3") == []


def test_wght_does_not_end_a_run_but_l_s_does():
    # the run after L.S. is written; the one after WGHT, before the first atom, is not
    lines = _body(_ins(head="\nWGHT 0.1 0\n"), res_name="x.res", now=NOW)
    i = lines.index("L.S. 0")
    assert lines[i + 1] == ""
    assert lines[i + 2] == "WGHT    0.100000"
    assert lines[i + 3].startswith("FVAR")
    assert lines[i + 4].startswith("C1")
    assert "" not in lines[i + 2:_at(lines, "C1")]


def test_part_and_rem_lines_end_a_run():
    lines = _body(_ins(c1_c2="\nPART 0\n\nREM between"), res_name="x.res", now=NOW)
    assert _between(lines, "C1", "C2") == ["", "PART 0", "", "REM between"]


def test_indented_comments_do_not_end_a_run():
    lines = _body(_ins(c1_c2="   \n   note\n   "), res_name="x.res", now=NOW)
    assert _between(lines, "C1", "C2") == [""]


def test_afix_0_that_ends_no_group_is_dropped():
    # the AFIX 0 ends the run, so the blank line after it is written too
    lines = _body(_ins(c1_c2="\nAFIX 0\n"), res_name="x.res", now=NOW)
    assert not any(line.startswith("AFIX") for line in lines)
    assert _between(lines, "C1", "C2") == ["", ""]


def test_afix_0_after_an_afix_is_kept_once():
    # AFIX 2 needs an atom to act on: C2 is in the group, the AFIX 0s follow it
    lines = _body(_ins(c1_c2="AFIX 2", c2_c3="AFIX 0\nAFIX 0"), res_name="x.res", now=NOW)
    assert [line for line in lines if line.startswith("AFIX")] == ["AFIX   2", "AFIX   0"]


@pytest.mark.parametrize("closing", ["AFIX 0", "AFIX   0", "AFIX 0.0", "AFIX 0 ! close"])
def test_closing_afix_0_is_normalised(closing):
    lines = _body(_ins(c1_c2="AFIX 2", c2_c3=closing), res_name="x.res", now=NOW)
    assert _between(lines, "C2", "C3") == ["AFIX   0"]


@pytest.mark.parametrize("tail", ["", "\n   \n", "AFIX 2\n"])
def test_open_nonempty_afix_is_closed_just_before_hklf(tail):
    text = _ins(c1_c2="AFIX 2").replace("HKLF 4", tail + "HKLF 4")
    lines = _body(text, res_name="x.res", now=NOW)
    assert lines[-2:] == ["AFIX   0", "HKLF 4"]
    assert sum(line == "AFIX   0" for line in lines) == 1
    # With no output name the original instruction layout remains available.
    assert "AFIX   0" not in _body(text)


def test_empty_afix_at_hklf_does_not_get_a_closing_line():
    text = _ins().replace("HKLF 4", "AFIX 2\nHKLF 4")
    assert "AFIX   0" not in _body(text, res_name="x.res", now=NOW)


@pytest.mark.parametrize("resumed_atom", [True, False])
def test_rigid_group_resume_keeps_the_closing_line_pending(resumed_atom):
    if resumed_atom:
        text = _ins(head="AFIX 6", c1_c2="AFIX 3", c2_c3="AFIX 5")
    else:
        text = _ins(head="AFIX 6", c2_c3="AFIX 3").replace("HKLF 4", "AFIX 5\nHKLF 4")
    lines = _body(text, res_name="x.res", now=NOW)
    assert lines[-2:] == ["AFIX   0", "HKLF 4"]


@pytest.mark.parametrize("head", ["", "AFIX 2"])
def test_idealisation_only_afix_does_not_get_a_closing_line(head):
    text = _ins(head=head, c2_c3="AFIX 10")
    lines = _body(text, res_name="x.res", now=NOW)
    assert _between(lines, "C2", "C3") == (["AFIX   0"] if head else [])
    assert lines[-1] == "HKLF 4"
    assert sum(line == "AFIX   0" for line in lines) == bool(head)


def test_without_the_name_the_blank_lines_and_afix_0_are_left_alone():
    lines = _body(_ins(c1_c2="\n   \n\nAFIX 0\n"))
    assert _between(lines, "C1", "C2") == ["", "   ", "", "AFIX 0", ""]


# WGHT and FVAR go before the first RESI, PART or AFIX before the first atom, as SHELXL
# writes them (docs/findings/res-layout.md §4); with none of them, before the first atom
def test_wght_and_fvar_go_before_a_residue_or_part_before_the_first_atom():
    for head, first in (("WGHT 0.1 0\nRESI 1", "RESI"),
                        ("WGHT 0.1 0\nPART 1\nAFIX 2", "PART"),
                        ("WGHT 0.1 0\nRESI 1\nREM note", "RESI")):
        lines = _body(_ins(head=head), res_name="x.res", now=NOW)
        i = _at(lines, first)
        assert lines[i - 2] == "WGHT    0.100000", (head, lines)
        assert lines[i - 1].startswith("FVAR"), (head, lines)
        assert lines[_at(lines, "C1") - 1] != "WGHT    0.100000"


def test_fvar_after_a_residue_is_written_before_it_and_only_once():
    lines = _body(_ins(head="RESI 1\nFVAR 0.5"), res_name="x.res", now=NOW)
    i = _at(lines, "RESI")
    assert lines[i - 1].startswith("FVAR") and lines[i - 2] == "WGHT    0.100000"
    assert sum(line.startswith("FVAR") for line in lines) == 1


def test_a_blank_line_before_the_residue_stays_before_wght_and_fvar():
    lines = _body(_ins(head="\nWGHT 0.1 0\nRESI 1"), res_name="x.res", now=NOW)
    i = _at(lines, "RESI")
    assert lines[i - 3] == "" and lines[i - 2] == "WGHT    0.100000"


@pytest.mark.parametrize("line, written", [
    ("AFIX 23", "AFIX  23"), ("AFIX 0", "AFIX   0"), ("AFIX   0", "AFIX   0"),
    ("afix 137", "AFIX 137"), ("AFIX 023", "AFIX  23"), ("AFIX 23 0.99", "AFIX  23  0.9900"),
    ("AFIX 23 0.99 11 0.05", "AFIX  23  0.9900"),      # the sof and U go to the atoms
    ("AFIX 23 0 10.5 0.04", "AFIX  23"), ("AFIX 23 ! comment", "AFIX  23"),
    ("AFIX 66 1.40", "AFIX  66  1.4000"),
])
def test_an_afix_line_as_shelxl_writes_it(line, written):
    # docs/findings/hfix.md §3
    from takanawa.shelx import lexer, write_res
    (record,) = lexer.lex(line + "\n")
    assert write_res.afix_line(record) == written


def test_extinction_is_moved_between_weight_and_free_variables():
    model = build.build(RES.replace('FVAR', 'EXTI .1\nFVAR', 1))
    text = write_res.write(model.ins, model.xray_structure, model.free_variables,
                           extinction=0.04162)
    lines = text.splitlines()
    index = next(i for i, line in enumerate(lines) if line.startswith('EXTI'))
    assert lines[index] == 'EXTI    0.041620'
    assert lines[index - 1].startswith('WGHT')
    assert lines[index + 1].startswith('FVAR')
    assert sum(line.startswith('EXTI') for line in lines) == 1
