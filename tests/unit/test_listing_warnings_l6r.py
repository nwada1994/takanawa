"""The lines of the listing that step L-6r (second half, docs/findings/output-review.md, sections 9 to 11) turned into
warnings or counted by SHELXL's rule: the notes of the input and the free variables are takanawa's own lines, so
` ** Warning: ... **`; the table of the most disagreeable reflections has 99 rows from MORE 2; L.S. 0 with an osf of
the input that the least squares does not confirm names the two scales."""

import io
import os
import re

import pytest

import probe
from takanawa import job, listing, listing_values


def run(tmp_path, ins_text, hkl_base=None):
    base = hkl_base if hkl_base is not None else ins_text
    (tmp_path / "t.ins").write_text(ins_text)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        stream = io.StringIO()
        assert job.run("t", threads=1, stream=stream, flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    return (tmp_path / "t.lst").read_text().splitlines(), stream.getvalue().splitlines()


def test_the_notes_of_the_input_are_warnings_in_the_listing_and_on_the_terminal(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    ins = base.replace("DISP $Co 0.3494 0.9721 0\n", "")
    lst, terminal = run(tmp_path, ins, base)
    for lines in (lst, terminal):
        assert not any(line.startswith(" note:") for line in lines)
        warning = [line for line in lines if "no DISP for Co" in line]
        assert len(warning) == 1
        # (Mo K-alpha: the values of International Tables Vol C Table 4.2.6.8, those of the DISP that was taken out)
        assert warning[0] == " ** Warning: no DISP for Co; using International Tables Vol C 4.2.6.8 f'=0.3494 f''=0.9721 **"


def test_the_free_variables_are_a_warning_with_the_values_and_su_of_the_last_cycle(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lst, terminal = run(tmp_path, base)
    for lines in (lst, terminal):
        assert not any(line.startswith((" Free variables", " FVAR 2 ")) for line in lines)
    warning = [line for line in lst if "free variables after the last cycle" in line]
    assert len(warning) == 1
    assert re.fullmatch(r" \*\* Warning: free variables after the last cycle \(a line SHELXL does not write; value "
                        r"and su\): FVAR 2 \d\.\d{5} \d\.\d{5} \*\*", warning[0])
    # the line is on the terminal as well
    assert warning[0] in terminal


def test_the_listing_function_of_the_free_variables():
    assert listing.free_variables_warning([(2, 0.61129), (3, 0.4)], {2: 0.01281, 3: 0.0}) == (
        "Warning: free variables after the last cycle (a line SHELXL does not write; value and su): "
        "FVAR 2 0.61129 0.01281; FVAR 3 0.40000 0.00000")
    assert listing.free_variables_warning([(2, 0.61129)]) == (
        "Warning: free variables after the last cycle (a line SHELXL does not write; value): FVAR 2 0.61129")


@pytest.mark.parametrize("level, rows", [(0, 50), (1, 50), (2, 99), (3, 99), (4, 99), (5, 99)])
def test_the_most_disagreeable_rows_follow_the_level_of_more(level, rows):
    assert listing_values.most_disagreeable_rows(level) == rows


@pytest.mark.parametrize("more, rows", [(None, 50), ("1", 50), ("1.5", 50), ("-1", 50), ("2", 99), ("2.5", 99),
                                        ("-2", 99), ("3", 99), ("0", None)])
def test_the_table_of_the_most_disagreeable_reflections_has_the_rows_shelxl_writes(tmp_path, more, rows):
    base = probe.ins_text(ls_cycles=1)
    ins = base if more is None else base.replace("HKLF 4", "MORE %s\nHKLF 4" % more)
    lst, _ = run(tmp_path, ins, base)
    k = next((i for i, line in enumerate(lst) if line.startswith(" Most Disagreeable")), None)
    if rows is None:
        assert k is None
        return
    table = []
    for line in lst[k + 3:]:
        if not re.match(r"^[ *]\s*[ *]?\s*-?\d+\s+-?\d+\s+-?\d+\s", line):
            break
        table.append(line)
    assert len(table) == rows


def test_the_scales_of_l_s_0_are_named_when_the_osf_of_the_input_is_not_the_least_squares_scale():
    assert not listing_values.scales_differ(0.36647, 0.36803)      # SHELXL's saved listings: 0.43 %, no difference seen
    assert listing_values.scales_differ(4.0, 0.4)                    # the probe with an osf of 2.0
    assert listing_values.scales_differ(1.0, 1.0 / 1.011)
    assert listing_values.scales_differ(1.0, 1.0 / 1.006)            # 0.6 %: named
    assert not listing_values.scales_differ(1.0, 1.0 / 1.004)        # 0.4 %: not named


def two_scales(lines):
    return [line for line in lines if "L.S. 0 keeps the overall scale factor" in line]


def test_an_osf_far_from_the_least_squares_scale_names_the_two_scales_at_l_s_0(tmp_path):
    base = probe.ins_text(ls_cycles=0)
    far = base.replace("FVAR 1.0 0.6", "FVAR 0.6 0.6")
    (tmp_path / "far").mkdir()
    lst, terminal = run(tmp_path / "far", far, base)
    warning = two_scales(lst)
    assert len(warning) == 1 and warning[0] in terminal
    assert "the table of the most disagreeable reflections and the analysis of variance" in warning[0]
    # the warning stands after the analysis of variance and before the recommended weights
    assert (next(i for i, line in enumerate(lst) if line.startswith(" Analysis of variance"))
            < lst.index(warning[0])
            < next(i for i, line in enumerate(lst) if line.startswith(" Recommended weighting")))


def test_an_osf_that_the_least_squares_confirms_names_nothing_at_l_s_0(tmp_path):
    base = probe.ins_text(ls_cycles=0)
    (tmp_path / "near").mkdir()
    # the osf of the structure that the probe's data have is 0.385 (the cycles of the other tests converge to it)
    near = base.replace("FVAR 1.0 0.6", "FVAR 0.3852 0.6")
    lst, _ = run(tmp_path / "near", near, base)
    assert two_scales(lst) == []
    (tmp_path / "ls2").mkdir()
    lst, _ = run(tmp_path / "ls2", probe.ins_text(ls_cycles=2))
    assert two_scales(lst) == []


def test_the_warnings_of_the_reading_stand_after_read_instructions_and_data_on_the_terminal(tmp_path):
    # SHELXL's own warnings of the reading are all after that line (2259 lines of 6610 saved standard outputs, step
    # L-6r, review 2-3); name.lst has them where it had them
    base = probe.ins_text(ls_cycles=2)
    lst, terminal = run(tmp_path, base.replace("L.S. 2", "CGLS 2"), base)
    k = terminal.index(" Read instructions and data")
    warning = next(i for i, line in enumerate(terminal) if "CGLS is solved by full-matrix" in line)
    assert k < warning < next(i for i, line in enumerate(terminal) if line.startswith(" Data: "))
    assert sum("CGLS is solved by full-matrix" in line for line in lst) == 1


def test_every_warning_of_the_reading_is_after_read_instructions_and_data_on_the_terminal_in_name_lst_order(tmp_path):
    # the warnings written while the .ins is read (the policy's, OMIT's, the restraint tables') are on the terminal after
    # `Read instructions and data`, in the order of name.lst (step L-6r, review 3)
    base = probe.ins_text(ls_cycles=2)
    ins = base.replace("WGHT", "OMIT 9 9 9\nDELU 0.01 0.01 C1 C2\nDELU 0.01 0.01 C3\nWGHT", 1).replace("L.S. 2", "CGLS 2")
    lst, terminal = run(tmp_path, ins, base)
    k = terminal.index(" Read instructions and data")
    assert not any(line.startswith(" **") for line in terminal[:k])
    data = next(i for i, line in enumerate(terminal) if line.startswith(" Data: "))
    reading = [line for line in terminal[k:data] if line.startswith(" **")]
    assert len(reading) == 4
    assert "CGLS is solved by full-matrix" in reading[0]
    assert "DELU: restrains nothing" in reading[1]          # (the DELU of C3 alone)
    assert "DELU/RIGU restraint table order may differ" in reading[2]
    assert "OMIT 9 9 9 removed no reflection" in reading[3]
    positions = [lst.index(line) for line in reading]
    assert positions == sorted(positions)


def test_a_part_beyond_26_is_named_once_and_its_names_have_no_letter(tmp_path):
    # the names of PART 27 have no letter (listing.part_mark, not seen in SHELXL's listings): named once, on the terminal too
    base = probe.ins_text(ls_cycles=2)
    lst, terminal = run(tmp_path, base.replace("PART 2", "PART 27"), base)
    warning = [line for line in lst if "PART beyond 26" in line]
    assert len(warning) == 1 and warning[0] in terminal
    assert any(line.strip() == "O2B - no bonds found" for line in lst)
    assert not any("O2B^" in line for line in lst)


@pytest.mark.parametrize("cycles, solver", [("CGLS 2\nL.S. 2", False), ("L.S. 2\nCGLS 2", True),
                                             ("CGLS 2\nCGLS 3", True)])
def test_the_cgls_warning_is_for_a_cgls_that_solves_and_names_the_first_one(cycles, solver):
    # the last of the L.S. and CGLS before HKLF solves (step L-6r, review 5): a CGLS followed by an L.S. is not named
    from takanawa.shelx import insfile, policy
    text = probe.ins_text(ls_cycles=2).replace("L.S. 2", cycles)
    warnings = [w for w in policy.check(insfile.read(text)).warnings if "CGLS is solved" in w]
    assert len(warnings) == (1 if solver else 0), warnings
    if solver:
        assert "(line %d)" % (text.split("\n").index("CGLS 2") + 1) in warnings[0], warnings[0]


def test_a_refused_input_still_has_its_warnings_before_the_errors_on_the_terminal(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    ins = base.replace("L.S. 2", "CGLS 2").replace("FVAR", "EXTI 0.01\nFVAR", 1)
    lst, terminal = run(tmp_path, ins, base)
    warning = next(i for i, line in enumerate(terminal) if "CGLS is solved by full-matrix" in line)
    error = next(i for i, line in enumerate(terminal) if "EXTI with CGLS is not verified yet" in line)
    assert warning < error
    assert not any(line.startswith(" Data: ") for line in terminal)


def test_the_classical_flack_keeps_shelxl_forms_at_the_edges_without_a_warning():
    # the forms that SHELXL writes (saved listings: x = -99.999(999), 0.492(0), 0.627(0), -0.953(999)), so no warning
    assert listing.classical_flack(-150.0, 0.9995) == (
        " Flack x =  -99.999(999) by classical fit to all intensities")
    assert listing.classical_flack(0.492, 0.0001) == " Flack x =    0.492(0) by classical fit to all intensities"
    assert listing.classical_flack(-0.953, 1.0) == " Flack x =   -0.953(999) by classical fit to all intensities"


def test_the_conf_and_the_search_of_hydrogen_bonds_keep_their_forms(tmp_path):
    # the HTAB search and the rows of `HTAB D A` for a structure with a hydrogen bond: written as before
    base = probe.ins_text(ls_cycles=0)
    lst, terminal = run(tmp_path, base.replace("FVAR", "HTAB\nFVAR", 1), base)
    assert not any("No suitable H-bond" in line for line in lst + terminal)


@pytest.mark.parametrize("note, text", [
    ("no DISP for O; using Sasaki f'=0.0079 f''=0.0061", "Warning: no DISP for O; using Sasaki f'=0.0079 f''=0.0061"),
    ("** CHIV centre C1 ignored; neighbours: C2, C3 **", "CHIV centre C1 ignored; neighbours: C2, C3"),
    ("Warning: CONN atom selector X has no match (line 5)", "Warning: CONN atom selector X has no match (line 5)"),
    ("no WGHT suggested (ValueError: x); the WGHT of the run is written instead",
     "Warning: no WGHT suggested (ValueError: x); the WGHT of the run is written instead"),
    ("AFIX 4 at line 9: geometry is not re-idealised", "Warning: AFIX 4 at line 9: geometry is not re-idealised")])
def test_a_note_of_the_input_is_one_warning_whatever_its_form(note, text):
    assert job.note_message(note) == text
    assert listing.stars(job.note_message(note)).count("**") == 2
