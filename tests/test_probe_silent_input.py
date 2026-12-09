"""Comparison guards for the development-only silent-input audit."""

import importlib.util
import os
import sys
from pathlib import Path

import pytest

from takanawa import fcf as takanawa_fcf

SCRIPT = Path(__file__).parents[1] / "scripts/dev/probe_silent_input.py"
_path, _environment = sys.path[:], dict(os.environ)
try:
    SPEC = importlib.util.spec_from_file_location("probe_silent_input", SCRIPT)
    probe = importlib.util.module_from_spec(SPEC)
    SPEC.loader.exec_module(probe)
finally:
    sys.path[:] = _path
    os.environ.clear()
    os.environ.update(_environment)


def refined(atoms=None, fcf="fcf-a"):
    row = dict(outcome="refinement", finished=True, goof=2.0,
               atoms=atoms if atoms is not None else {"C1": [.1] * 10})
    if fcf is not None:
        row["fcf_sha256"] = fcf
    return row


def rejected():
    return dict(outcome="rejected_or_incomplete", finished=True, goof=None)


def refined_with_empty_fcf():
    """The row summarize writes for an empty FCF file: recorded as empty, not hashed."""
    row = refined(fcf=None)
    row["fcf_nonempty"] = False
    return row


def header_only_row():
    """The row summarize writes for an FCF with a header and no reflection row."""
    row = refined(fcf=None)
    row["fcf_nonempty"] = True
    row["fcf_reflections"] = 0
    return row


def takanawa_fcf_text(list_code):
    """The FCF takanawa writes for two reflections, in LIST 4 or LIST 6."""
    if list_code == 4:
        reflections = [
            takanawa_fcf.Reflection(hkl=(1, 0, 0), f_sq_calc=551.39, f_sq_meas=539.04, f_sq_sigma=19.39),
            takanawa_fcf.Reflection(hkl=(-11, 1, 0), f_sq_calc=2.91, f_sq_meas=3.26, f_sq_sigma=2.92)]
    else:
        reflections = [
            takanawa_fcf.Reflection(hkl=(1, 0, 0), f_sq_meas=539.04, f_sq_sigma=19.39, f_calc=23.48, phase=180.0),
            takanawa_fcf.Reflection(hkl=(-11, 1, 0), f_sq_meas=3.26, f_sq_sigma=2.92, f_calc=1.8, phase=0.0)]
    return takanawa_fcf.write(takanawa_fcf.Document(
        name="t", title="silent input audit", list_code=list_code, f_calc_max=65.37,
        f000=76.0, d_high=1.2, symmetry=["x, y, z", "-x, -y, -z"],
        cell=(14.0, 15.0, 16.0, 90.0, 90.0, 90.0), reflections=reflections, multiplier=1.0))


# The start of a .fcf as SHELXL writes it, from the audit runs: the header, the
# reflection tags and the first two reflections, then the line after them.
SHELXL_LIST6 = "\n".join([
    "#", "# h,k,l, Fo-squared, sigma(Fo-squared), Fc and phi(calc)", "#", "data_t",
    "_shelx_title ' silent input audit'", "_shelx_refln_list_code          6",
    "_shelx_F_calc_maximum       65.37", "_exptl_crystal_F_000        76.00",
    "_reflns_d_resolution_high  1.2000", "", "loop_",
    " _space_group_symop_operation_xyz", " 'x, y, z'", " '-x, -y, -z'", "",
    "_cell_length_a    14.0000", "_cell_length_b    15.0000", "_cell_length_c    16.0000",
    "_cell_angle_alpha  90.000", "_cell_angle_beta   90.000", "_cell_angle_gamma  90.000", "",
    "loop_", " _refln_index_h", " _refln_index_k", " _refln_index_l",
    " _refln_F_squared_meas", " _refln_F_squared_sigma", " _refln_F_calc", " _refln_phase_calc",
    "1 0 0 539.04 19.39 23.48 180.0", "2 0 0 344.52 13.19 18.60 180.0", " ", ""])
SHELXL_LIST4 = "\n".join([
    "#", "# h,k,l, Fc-squared, Fo-squared, sigma(Fo-squared), status flag", "#", "data_t",
    "_shelx_title ' silent input audit'", "_shelx_refln_list_code          4",
    "_shelx_F_calc_maximum       65.37", "_exptl_crystal_F_000        76.00",
    "_reflns_d_resolution_high  1.2000", "", "loop_",
    " _space_group_symop_operation_xyz", " 'x, y, z'", " '-x, -y, -z'", "",
    "_cell_length_a    14.0000", "_cell_length_b    15.0000", "_cell_length_c    16.0000",
    "_cell_angle_alpha  90.000", "_cell_angle_beta   90.000", "_cell_angle_gamma  90.000", "",
    "_shelx_F_squared_multiplier     1.000", "", "loop_", " _refln_index_h", " _refln_index_k",
    " _refln_index_l", " _refln_F_squared_calc", " _refln_F_squared_meas",
    " _refln_F_squared_sigma", " _refln_observed_status",
    "   1   0   0        551.39        539.04        19.39 o",
    "   2   0   0        345.88        344.52        13.19 o", " " * 48, ""])


def test_equal_atom_sets_give_the_largest_difference_and_fcf_equality():
    first = refined({"C1": [.1] * 10}, fcf="a")
    second = refined({"C1": [.1 + 1e-3] + [.1] * 9}, fcf="a")
    result = probe.compare_rows(first, second)
    assert result["comparable"] is True
    assert result["max_atom_value_difference"] == pytest.approx(1e-3)
    assert result["fcf_equal"] is True
    assert probe.compare_rows(first, refined({"C1": [.1] * 10}, fcf="b"))["fcf_equal"] is False


def test_rejected_side_is_not_reported_as_zero_difference():
    result = probe.compare_rows(rejected(), refined())
    assert result["comparable"] is False
    assert any(reason.startswith("first side") for reason in result["reasons"])


def test_fcf_on_one_side_only_is_not_comparable():
    result = probe.compare_rows(refined(fcf="a"), refined(fcf=None))
    assert result["comparable"] is False
    assert result["reasons"] == ["second side has no FCF"]


def test_no_fcf_on_either_side_is_not_fcf_equal():
    result = probe.compare_rows(refined(fcf=None), refined(fcf=None))
    assert result["comparable"] is False
    assert "fcf_equal" not in result


def test_empty_fcf_on_one_side_is_not_comparable():
    result = probe.compare_rows(refined(fcf="a"), refined_with_empty_fcf())
    assert result["comparable"] is False
    assert result["reasons"] == ["empty fcf on second side"]


def test_empty_fcf_on_both_sides_is_not_comparable():
    result = probe.compare_rows(refined_with_empty_fcf(), refined_with_empty_fcf())
    assert result["comparable"] is False
    assert result["reasons"] == ["empty fcf on first side", "empty fcf on second side"]
    assert "fcf_equal" not in result


def test_empty_fcf_saved_as_a_hash_is_not_comparable():
    # Results saved before the emptiness record hashed the empty file.
    empty = probe.digest("")
    result = probe.compare_rows(refined(fcf=empty), refined(fcf=empty))
    assert result["comparable"] is False
    assert result["reasons"] == ["empty fcf on first side", "empty fcf on second side"]


def test_header_only_fcf_on_one_side_is_not_comparable():
    result = probe.compare_rows(refined(fcf="a"), header_only_row())
    assert result["comparable"] is False
    assert result["reasons"] == ["fcf without reflections on second side"]
    assert "fcf_equal" not in result


def test_header_only_fcf_on_both_sides_is_not_comparable():
    result = probe.compare_rows(header_only_row(), header_only_row())
    assert result["comparable"] is False
    assert result["reasons"] == ["fcf without reflections on first side",
                                 "fcf without reflections on second side"]
    assert "fcf_equal" not in result


def test_summarize_records_an_empty_fcf_without_a_hash(tmp_path):
    (tmp_path / "t.lst").write_text("")
    (tmp_path / "t.fcf").write_text("")
    row = probe.summarize(tmp_path, "")
    assert row["fcf_nonempty"] is False
    assert "fcf_sha256" not in row


def test_summarize_records_a_header_only_fcf_without_a_hash(tmp_path):
    (tmp_path / "t.lst").write_text("")
    (tmp_path / "t.fcf").write_text("data_t\n")
    row = probe.summarize(tmp_path, "")
    assert row["fcf_nonempty"] is True
    assert row["fcf_reflections"] == 0
    assert "fcf_sha256" not in row


@pytest.mark.parametrize("list_code", [4, 6])
def test_summarize_hashes_an_fcf_with_reflections(tmp_path, list_code):
    text = takanawa_fcf_text(list_code)
    (tmp_path / "t.fcf").write_text(text)
    row = probe.summarize(tmp_path, "")
    assert row["fcf_nonempty"] is True
    assert row["fcf_reflections"] == 2
    assert row["fcf_sha256"] == probe.digest(text)


@pytest.mark.parametrize("text", [SHELXL_LIST4, SHELXL_LIST6])
def test_shelxl_fcf_reflections_are_counted(text):
    assert probe.reflection_rows(text) == 2


@pytest.mark.parametrize("text", [
    "", "data_t\n", "data_t\nloop_\n _refln_index_h\n _refln_index_k\n _refln_index_l\n"])
def test_fcf_without_reflection_rows_has_none(text):
    assert probe.reflection_rows(text) == 0


@pytest.mark.parametrize("text, last_tag", [
    (SHELXL_LIST4, " _refln_observed_status"), (SHELXL_LIST6, " _refln_phase_calc")])
def test_blank_and_comment_lines_after_the_last_tag_do_not_hide_the_rows(text, last_tag):
    edited = text.replace(last_tag + "\n", last_tag + "\n\n# a comment before the rows\n", 1)
    assert edited != text
    assert probe.reflection_rows(edited) == 2


def test_blank_and_comment_lines_are_skipped_wherever_they_fall_in_the_loop():
    text = "\n".join([
        "data_t", "loop_", " _refln_index_h", "", " _refln_index_k", "# between two tags",
        " _refln_index_l", " _refln_F_calc", "# before the first row", "", "1 0 0 23.48",
        "# between two rows", "", "2 0 0 18.60", " ", "#END", ""])
    assert probe.reflection_rows(text) == 2


def test_a_line_beginning_with_three_indices_counts_as_a_row():
    """A known limit: only the three indices are checked, so the rest of the line is not."""
    text = "\n".join(["data_t", "loop_", " _refln_index_h", " _refln_index_k", " _refln_index_l",
                       "1 0 0 garbage", ""])
    assert probe.reflection_rows(text) == 1


def test_different_atom_sets_are_not_compared_on_common_atoms():
    result = probe.compare_rows(refined({"C1": [.1] * 10, "C2": [.2] * 10}),
                                refined({"C1": [.1] * 10}))
    assert result["comparable"] is False
    assert any("atom sets differ" in reason for reason in result["reasons"])


def test_array_lengths_must_match_for_each_atom():
    result = probe.compare_rows(refined({"C1": [.1] * 10}), refined({"C1": [.1]}))
    assert result["comparable"] is False
    assert result["reasons"] == ["array lengths differ for C1: 10 and 1"]


def test_missing_case_is_listed_as_not_comparable():
    rows = {"a": {"takanawa": refined()}}
    assert probe.compare_pair(rows, "a", "b") == {
        "pair": ["a", "b"], "comparable": False,
        "reasons": ["missing or stale result: b"]}


def legacy_result(directory, text):
    """A result saved before fcf_nonempty was recorded, with its FCF file beside it."""
    directory.mkdir(exist_ok=True)
    (directory / "t.fcf").write_text(text, encoding="latin-1")
    return refined(fcf=probe.digest(text))


def test_legacy_blank_fcf_is_judged_from_its_file(tmp_path):
    row = legacy_result(tmp_path, "  \n\n")
    probe.reread_legacy_fcf(row, tmp_path)
    result = probe.compare_rows(refined(fcf="a"), row)
    assert result["comparable"] is False
    assert result["reasons"] == ["empty fcf on second side"]


def test_legacy_header_only_fcf_is_judged_from_its_file(tmp_path):
    row = legacy_result(tmp_path, "data_t\n")
    probe.reread_legacy_fcf(row, tmp_path)
    result = probe.compare_rows(refined(fcf="a"), row)
    assert result["comparable"] is False
    assert result["reasons"] == ["fcf without reflections on second side"]


def test_legacy_fcf_without_its_file_is_not_comparable(tmp_path):
    row = refined(fcf="a")
    probe.reread_legacy_fcf(row, tmp_path / "missing")
    result = probe.compare_rows(refined(fcf="a"), row)
    assert result["comparable"] is False
    assert result["reasons"] == ["second side: legacy row without fcf file; re-run summarize"]


def test_legacy_fcf_with_reflections_stays_comparable(tmp_path):
    text = takanawa_fcf_text(6)
    row = legacy_result(tmp_path, text)
    probe.reread_legacy_fcf(row, tmp_path)
    result = probe.compare_rows(refined(fcf=probe.digest(text)), row)
    assert result["comparable"] is True
    assert result["fcf_equal"] is True


def intermediate_row(text):
    """The row summarize wrote before fcf_reflections was recorded: the hash of any FCF
    that is not blank, header-only ones included, and no reflection count."""
    row = refined(fcf=probe.digest(text))
    row["fcf_nonempty"] = True
    return row


def test_intermediate_header_only_fcf_is_judged_from_its_file(tmp_path):
    # Before the reread covered this format, a header-only FCF compared as present.
    (tmp_path / "t.fcf").write_text("data_t\n", encoding="latin-1")
    row = intermediate_row("data_t\n")
    probe.reread_legacy_fcf(row, tmp_path)
    result = probe.compare_rows(refined(fcf="a"), row)
    assert result["comparable"] is False
    assert result["reasons"] == ["fcf without reflections on second side"]
    assert "fcf_equal" not in result


@pytest.mark.parametrize("list_code", [4, 6])
def test_intermediate_fcf_with_reflections_is_judged_from_its_file(tmp_path, list_code):
    text = takanawa_fcf_text(list_code)
    (tmp_path / "t.fcf").write_text(text, encoding="latin-1")
    row = intermediate_row(text)
    probe.reread_legacy_fcf(row, tmp_path)
    result = probe.compare_rows(refined(fcf=probe.digest(text)), row)
    assert result["comparable"] is True
    assert result["fcf_equal"] is True


def test_intermediate_fcf_without_its_file_is_not_comparable(tmp_path):
    row = intermediate_row("data_t\n")
    probe.reread_legacy_fcf(row, tmp_path / "missing")
    result = probe.compare_rows(refined(fcf="a"), row)
    assert result["comparable"] is False
    assert result["reasons"] == ["second side: legacy row without fcf file; re-run summarize"]
