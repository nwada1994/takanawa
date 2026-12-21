"""ACTA: read as SHELXL reads it, and no CIF written (spec §5, docs/findings/acta.md).

takanawa does everything for ACTA but the CIF: the BOND table, the FMAP 2 and the .fcf of LIST 4 that SHELXL gives an input with
ACTA, the d of the full data in `Reflection statistics`, the text of the stops, and one warning that no CIF is written.  The
comparison with shelxl is tests/shelxl/test_acta.py.
"""

import io

import pytest

from takanawa import fourier, job, listing, reflections
from takanawa.shelx import build, insfile, policy

from test_build import RES
from test_job import write_hkl

CIF_WARNING = "Warning: ACTA is read but takanawa writes no CIF: make the CIF with shelxl"


def with_lines(*lines, cycles=3):
    """RES (L.S. 0, no WGHT of its own) with `L.S. cycles` and the lines before FVAR."""
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "\n".join(("L.S. %d" % cycles, *lines, "FVAR 1.0 0.7")))
    return text


def verdict(*lines, cycles=3):
    return policy.check(insfile.read(with_lines(*lines, cycles=cycles)))


# ---- reading

@pytest.mark.parametrize("line, number, nohkl", [
    ("ACTA", None, False), ("ACTA 50", 50.0, False), ("acta 52.5", 52.5, False), ("ACTA NOHKL", None, True),
    ("ACTA 50 NOHKL", 50.0, True), ("ACTA NOHKL 60", 60.0, True), ("ACTA nohkl 1", 1.0, True), ("ACTA 100000", 100000.0, False),
    ("ACTA +50", 50.0, False), ("ACTA 50. ! the 2 theta", 50.0, False),
])
def test_acta_is_read_with_its_number_and_nohkl(line, number, nohkl):
    ins = insfile.read(with_lines(line))
    assert ins.acta.two_theta_full == number and ins.acta.nohkl == nohkl


@pytest.mark.parametrize("line, message", [
    ("ACTA -5", "PARAMETER OUT OF RANGE"), ("ACTA 0", "PARAMETER OUT OF RANGE"), ("ACTA 0.9999", "PARAMETER OUT OF RANGE"),
    ("ACTA FOO", "ATOM NAMES NOT ALLOWED"), ("ACTA NOHKL NOHKL", "ATOM NAMES NOT ALLOWED"), ("ACTA NOHK", "ATOM NAMES NOT ALLOWED"),
    ("ACTA 50 (2)", "ATOM NAMES NOT ALLOWED"), ("ACTA 50 60", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("ACTA 50(2)", "WRONG NUMBER OF NUMERICAL PARAMETERS"), ("ACTA NOHKL 50 60", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
])
def test_acta_numbers_are_checked_as_shelxl_checks_them(line, message):
    with pytest.raises(insfile.ShelxError) as stop:
        insfile.read(with_lines(line))
    assert stop.value.messages == [message]


def test_acta_before_unit_is_unit_missing_and_every_acta_line_is_checked():
    text = with_lines("ACTA 50")
    with pytest.raises(insfile.ShelxError) as stop:
        insfile.read("ACTA\n" + text)
    assert stop.value.messages == ["UNIT MISSING"]
    with pytest.raises(insfile.ShelxError) as stop:
        insfile.read(with_lines("ACTA 50", "ACTA FOO"))
    assert stop.value.messages == ["ATOM NAMES NOT ALLOWED"]


def test_the_last_acta_counts_and_one_after_hklf_is_not_read():
    assert insfile.read(with_lines("ACTA 50", "ACTA")).acta.two_theta_full is None
    assert insfile.read(with_lines("ACTA", "ACTA 50 NOHKL")).acta.nohkl
    ins = insfile.read(with_lines().replace("HKLF 4\n", "HKLF 4\nACTA FOO\n"))
    assert ins.acta is None


# ---- the policy

def test_acta_is_a_warning_with_the_line_of_the_first_acta_and_no_error():
    v = verdict("ACTA", "ACTA 50")
    assert v.errors == [] and len(v.warnings) == 1, v
    assert v.warnings[0].startswith(CIF_WARNING) and "shelxl" in v.warnings[0]
    line = next(r.first_line for r in insfile.read(with_lines("ACTA", "ACTA 50")).records if r.keyword == "ACTA")
    assert v.warnings[0].endswith("(line %d)" % line)


@pytest.mark.parametrize("lines, cycles, text", [
    (["ACTA"], 0, "L.S. 0 incompatible with ACTA"),
    (["ACTA", "CGLS 3"], 3, "CGLS incompatible with ACTA"),
    (["ACTA", "CGLS 0"], 3, "CGLS incompatible with ACTA"),
    (["ACTA", "FMAP 3"], 3, "FMAP  3 incompatible with ACTA"),
    (["ACTA", "FMAP -3.5"], 3, "FMAP  3 incompatible with ACTA"),
    (["ACTA", "FMAP 6 0 0"], 3, "FMAP  6 incompatible with ACTA"),
    (["ACTA", "FMAP 2", "FMAP 4"], 3, "FMAP  4 incompatible with ACTA"),
    (["ACTA", "FMAP 3", "CGLS 3"], 3, "CGLS incompatible with ACTA"),
    (["ACTA", "FMAP 3"], 0, "L.S. 0 incompatible with ACTA"),
])
def test_acta_does_not_go_with_cgls_l_s_0_and_an_fmap_of_another_code(lines, cycles, text):
    """The one error SHELXL gives, in this order, and no warning with it."""
    v = verdict(*lines, cycles=cycles)
    assert v.errors == [text] and v.warnings == [], v


def test_an_input_without_l_s_has_no_cycles_and_the_error_of_l_s_0():
    text = with_lines("ACTA").replace("L.S. 3\n", "")
    assert policy.check(insfile.read(text)).errors == ["L.S. 0 incompatible with ACTA"]


@pytest.mark.parametrize("lines", [
    ["ACTA", "FMAP 2"], ["ACTA", "FMAP 2.5"], ["ACTA", "FMAP -2", "PLAN 5"], ["ACTA", "FMAP 3", "FMAP 2"], ["ACTA", "PLAN 5"],
    ["ACTA", "BOND $H"], ["ACTA", "LIST 4"], ["ACTA", "LIST 6"], ["ACTA", "CONF"], ["ACTA", "FMAP"],
])
def test_acta_with_the_instructions_it_goes_with_has_the_one_warning(lines):
    v = verdict(*lines)
    assert v.errors == [] and len(v.warnings) == 1 and v.warnings[0].startswith(CIF_WARNING), v


def test_acta_gives_the_fmap_2_that_a_grid_needs():
    # without an FMAP a GRID does nothing; with an ACTA it is the grid of an FMAP 2 without an axis
    plain = verdict("GRID -1.429 -2 -2 1.429 2 2")
    assert len(plain.warnings) == 1 and "GRID without FMAP" in plain.warnings[0]
    v = verdict("ACTA", "GRID -1.429 -2 -2 1.429 2 2")
    assert v.errors == [] and len(v.warnings) == 2 and "GRID is used only" in v.warnings[1], v


def test_an_acta_inside_a_fragment_is_refused_as_before():
    text = with_lines().replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\nACTA\nFEND\nCO1 3 ")
    v = policy.check(insfile.read(text))
    assert len(v.errors) == 1 and "FRAG" in v.errors[0] and "ACTA" in v.errors[0], v


# ---- what ACTA implies

def test_without_an_fmap_acta_gives_an_fmap_2_with_the_default_peaks():
    assert fourier.settings(insfile.read(with_lines())) is None
    setting = fourier.settings(insfile.read(with_lines("ACTA")))
    assert setting.code == 2 and setting.peaks == fourier.DEFAULT_PEAKS and setting.axis == 0
    assert fourier.settings(insfile.read(with_lines("ACTA", "PLAN 5"))).peaks == 5
    assert fourier.settings(insfile.read(with_lines("ACTA", "FMAP 2 1 20", "GRID -2 -2 -2 2 2 2"))).axis == 1


def test_the_fcf_is_of_list_4_without_a_list_and_with_an_acta():
    assert job.list_code(insfile.read(with_lines())) == 6
    assert job.list_code(insfile.read(with_lines("ACTA"))) == 4
    assert job.list_code(insfile.read(with_lines("ACTA", "LIST 6"))) == 6
    assert job.list_code(insfile.read(with_lines("ACTA", "LIST 6", "LIST 4"))) == 4
    # an ACTA after HKLF is not read
    assert job.list_code(insfile.read(with_lines().replace("HKLF 4\n", "HKLF 4\nACTA\n"))) == 6


# ---- the d of the full data of the CIF

def test_the_d_of_the_full_data_is_that_of_the_acta_number_at_the_wavelength_of_cell():
    wavelength = insfile.read(with_lines()).wavelength
    assert wavelength == 0.75
    assert reflections.cif_full_d(insfile.read(with_lines())) is None
    assert reflections.cif_full_d(insfile.read(with_lines("ACTA"))) == reflections.CIF_FULL_D
    assert reflections.cif_full_d(insfile.read(with_lines("ACTA NOHKL"))) == reflections.CIF_FULL_D
    # 2 theta 50: d = 0.75 / (2 sin 25 deg)
    assert reflections.cif_full_d(insfile.read(with_lines("ACTA 50"))) == pytest.approx(0.8873, abs=1e-4)
    # 180 and more is beyond any data
    for number in ("180", "181", "360", "1000"):
        assert reflections.cif_full_d(insfile.read(with_lines("ACTA " + number))) == 0.0


@pytest.fixture(scope="module")
def data():
    """The reflections of RES at d(min) 0.8 (merged, as the statistics count them)."""
    model = build.build(with_lines())
    fc = model.xray_structure.structure_factors(d_min=0.8, anomalous_flag=True, algorithm="direct").f_calc()
    return fc.as_intensity_array().merge_equivalents().array()


def test_statistics_without_acta_count_the_second_column_down_to_0_833(data):
    stats = reflections.reflection_statistics(data, True)
    assert stats.d_full == reflections.CIF_FULL_D
    assert stats.found_point[1] < stats.found_point[0]


def test_acta_gives_the_second_column_its_d(data):
    d_min = reflections.reflection_statistics(data, True).d_min
    for d_full in (1.0, 1.5, 2.0):
        stats = reflections.reflection_statistics(data, True, d_full)
        assert stats.d_full == d_full
        assert stats.found_point[1] < stats.found_point[0] and stats.possible_point[1] < stats.possible_point[0]
        assert stats.found_laue[1] <= stats.found_point[1] <= stats.possible_point[1]
    assert d_min == pytest.approx(0.8, abs=1e-3)


def test_where_the_data_stop_short_of_the_full_data_the_second_column_is_the_first(data):
    # the data reach 0.8 A; an ACTA that asks for 0.7 A, or for nothing beyond the data, gets all of them in both columns
    for d_full in (0.7, reflections.CIF_FULL_D * 0.9, 0.0):
        stats = reflections.reflection_statistics(data, True, d_full)
        assert stats.d_full == stats.d_min
        assert stats.found_point[1] == stats.found_point[0] and stats.possible_point[1] == stats.possible_point[0]
        assert stats.found_laue[1] == stats.found_laue[0] and stats.possible_laue[1] == stats.possible_laue[0]
        assert stats.friedel_found[1] == stats.friedel_found[0] and stats.n_at_cif_limit == 0
    # short of 0.833: data that stop at 0.9 A
    coarse = data.select(data.d_spacings().data() >= 0.9)
    stats = reflections.reflection_statistics(coarse, True, reflections.CIF_FULL_D)
    assert stats.d_full == stats.d_min > reflections.CIF_FULL_D
    assert stats.found_point[1] == stats.found_point[0] and stats.possible_point[1] == stats.possible_point[0]
    # without the ACTA they count to 0.833
    assert reflections.reflection_statistics(coarse, True).possible_point[1] > stats.possible_point[1]


def test_the_listing_prints_the_d_of_the_second_column(data):
    for d_full, text in ((None, "d > 0.833A (CIF: full)"), (1.5, "d > 1.500A (CIF: full)"), (0.0, "(CIF: full)")):
        stats = reflections.reflection_statistics(data, True, d_full)
        line = listing.reflection_statistics(stats)[1]
        assert line.endswith(text) or (d_full == 0.0 and "d > %5.3fA (CIF: full)" % stats.d_min in line), line
    assert listing.reflection_statistics(reflections.reflection_statistics(data, True, 88.339))[1].endswith(
        "d >88.339A (CIF: full)")


# ---- a run

def run(tmp_path, text):
    write_hkl(build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0")), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    stream = io.StringIO()
    code = job.run(str(tmp_path / "x"), threads=1, stream=stream)
    return code, stream.getvalue(), (tmp_path / "x.lst").read_text()


def test_a_run_with_acta_writes_the_bond_table_the_peaks_and_the_fcf_of_list_4_and_the_one_warning(tmp_path):
    code, out, lst = run(tmp_path, with_lines("ACTA 60"))
    assert code == 0
    assert " Bond lengths and angles" in lst and " FMAP and GRID set by program" in lst
    assert "Fourier peaks appended to .res file" in lst and "Highest peak" in out
    res = (tmp_path / "x.res").read_text()
    assert "\nACTA 60\n" in res and res.count("\nQ") == 20
    assert "_shelx_refln_list_code          4" in (tmp_path / "x.fcf").read_text()
    assert not (tmp_path / "x.cif").exists()
    for text in (out, lst):
        warnings = [line for line in text.split("\n") if CIF_WARNING in line]
        assert len(warnings) == 1 and warnings[0].startswith(" ** Warning:") and warnings[0].endswith("**"), warnings
    # the warning on the terminal stands after `Read instructions and data`, where the others of the reading do
    lines = out.split("\n")
    assert lines.index(next(line for line in lines if CIF_WARNING in line)) == lines.index(" Read instructions and data") + 1


def test_a_run_without_acta_is_as_it_was(tmp_path):
    code, out, lst = run(tmp_path, with_lines())
    assert " Bond lengths and angles" not in lst and "FMAP" not in lst and "Highest peak" not in out
    assert "_shelx_refln_list_code          6" in (tmp_path / "x.fcf").read_text()
    assert CIF_WARNING not in out and CIF_WARNING not in lst


def test_an_existing_cif_is_left_alone(tmp_path):
    (tmp_path / "x.cif").write_text("old cif\n")
    run(tmp_path, with_lines("ACTA"))
    assert (tmp_path / "x.cif").read_text() == "old cif\n"


@pytest.mark.parametrize("lines, cycles, text", [
    (["ACTA"], 0, "L.S. 0 incompatible with ACTA"),
    (["ACTA", "CGLS 3"], 3, "CGLS incompatible with ACTA"),
    (["ACTA", "FMAP 3"], 3, "FMAP  3 incompatible with ACTA"),
    (["ACTA -5"], 3, "PARAMETER OUT OF RANGE"),
])
def test_a_stop_leaves_an_empty_res_and_the_old_fcf_and_writes_the_message_alone(tmp_path, lines, cycles, text):
    (tmp_path / "x.res").write_text("old\n")
    (tmp_path / "x.fcf").write_text("old\n")
    code, out, lst = run(tmp_path, with_lines(*lines, cycles=cycles))
    assert code == 0
    assert (tmp_path / "x.res").read_text() == "" and (tmp_path / "x.fcf").read_text() == "old\n"
    for text_of in (out, lst):
        stars = [line for line in text_of.split("\n") if line.startswith(" ** ")]
        assert stars == [" ** %s **" % text], stars


def test_the_cell_contents_warning_is_on_the_terminal_with_an_acta_only(tmp_path):
    changed = RES.replace("UNIT 2 4 2 8", "UNIT 2 4 2 9")
    mismatch = " ** Cell contents from UNIT instruction and atom list do not agree **"
    code, out, lst = run(tmp_path, with_lines("ACTA").replace("UNIT 2 4 2 8", "UNIT 2 4 2 9"))
    assert mismatch in out.split("\n") and mismatch in lst.split("\n")
    code, out, lst = run(tmp_path, with_lines().replace("UNIT 2 4 2 8", "UNIT 2 4 2 9"))
    assert mismatch not in out.split("\n") and mismatch in lst.split("\n")
    assert changed != RES


MERGED = " ** WARNING: Input data appear to be merged: CIF file will be incomplete **"


def test_with_an_acta_data_without_an_equivalent_are_said_to_be_merged_on_the_terminal_and_in_the_lst(tmp_path):
    # the reflections that write_hkl makes are each reflection once: nothing is an equivalent of another
    code, out, lst = run(tmp_path, with_lines("ACTA"))
    lines = out.split("\n")
    assert MERGED in lines and lines.index(MERGED) < next(k for k, line in enumerate(lines) if line.startswith(" Data:"))
    lst_lines = lst.split("\n")
    at = lst_lines.index(MERGED)
    assert lst_lines[at - 1] == "" and lst_lines[at + 1] == "" and "Inconsistent equivalents" in lst_lines[at + 2]
    assert "Systematic absence violations" in lst_lines[at - 2]
    # one reflection that has an equivalent takes the line away, and so does an input without ACTA
    hkl = (tmp_path / "x.hkl").read_text().split("\n")
    (tmp_path / "x.hkl").write_text("\n".join([hkl[0], *hkl]))
    stream = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=stream)
    assert MERGED not in stream.getvalue().split("\n") and MERGED not in (tmp_path / "x.lst").read_text().split("\n")
    (tmp_path / "plain").mkdir()
    code, out, lst = run(tmp_path / "plain", with_lines())
    assert MERGED not in out.split("\n") and MERGED not in lst.split("\n")
