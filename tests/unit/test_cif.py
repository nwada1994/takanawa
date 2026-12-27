"""name.cif (spec §9.5; docs/findings/cif-output.md): the rules of its items and the file that a run writes.  The
comparison with shelxl is tests/shelxl/test_cif_compare.py."""

import io
import re
import sys
from pathlib import Path

import iotbx.cif
import pytest
from cctbx import sgtbx

from takanawa import __version__, cif_writer, job, native_rows
from takanawa.shelx import build

import sfac_inputs
from test_build import RES
from test_job import write_hkl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402


def test_checksum_counts_the_bytes_above_the_space():
    # ((65 + 66 + 233) mod 714025 * 1366 + 150889) mod 714025 mod 100000: blanks and line ends do not count
    total = 65 + 66 + 233
    assert cif_writer.checksum("A B\n\t\r\n\xe9 ") == (total * 1366 + 150889) % 714025 % 100000


def test_embedded_text_keeps_the_field_open():
    text = "A   \n;\n;not the end\n ;x  \nB\r\n"
    assert cif_writer.embedded_text(text) == "A\n)\n)not the end\n ;x\nB\r\n"


@pytest.mark.parametrize("value, su, digits, most, text", [
    (0.123456, 0.000017, 6, 5, "0.12346(2)"),       # no more than 5 decimals
    (0.59890, 0.0000998, 6, 5, "0.59890(10)"),      # 9.98 units are written 10
    (1.23456, 0.0019, 4, 5, "1.2346(19)"),
    (1.23456, 0.00196, 4, 5, "1.235(2)"),
    (180.0, 0.0, 1, 3, "180.000(0)"),
    (123.4, 25.0, 1, 3, "123(25)"),
    (-0.0000001, None, 3, 5, "0.000"),
    (0.25, None, 6, 5, "0.250000"),
])
def test_number_with_its_su(value, su, digits, most, text):
    assert cif_writer.number(value, su, digits, most) == text


def test_the_formula_of_the_weights():
    assert cif_writer.weighting_formula({"a": 0.0422, "b": 4.22}) == (
        "w=1/[\\s^2^(Fo^2^)+(0.0422P)^2^+4.2200P] where P=(Fo^2^+2Fc^2^)/3")
    assert cif_writer.weighting_formula({"a": 0.0}) == "w=1/[\\s^2^(Fo^2^)] where P=(Fo^2^+2Fc^2^)/3"


@pytest.mark.parametrize("symbol, items", [
    ("P 1 21/c 1", ("monoclinic", "14", "P 21/c", "-P 2ybc")),
    ("P 1 21/n 1", ("monoclinic", "14", "P 21/n", "-P 2yn")),
    ("A b a 2", ("orthorhombic", "41", "A b a 2", "A 2 -2ac")),
    ("P n n n :2", ("orthorhombic", "48", "P n n n", "-P 2ab 2bc")),
    ("R -3 :H", ("trigonal", "148", "R -3 :H", "-R 3")),
])
def test_the_space_group_items_of_a_setting_that_shelxl_names(symbol, items):
    assert cif_writer.space_group_items(sgtbx.space_group_info(symbol).group()) == items


@pytest.mark.parametrize("symbol", ["P 1 21/a 1", "P 1 1 21/m", "P b n m", "A 1 a 1"])
def test_another_setting_has_no_names(symbol):
    assert cif_writer.space_group_items(sgtbx.space_group_info(symbol).group()) is None


def test_the_operations_keep_the_translations_that_the_centring_adds():
    from takanawa import fcf
    operations = cif_writer.cif_operators(["0.5-X,+Y,-Z"], 2)
    assert [fcf.format_operator(op) for op in operations] == [
        "x, y, z", "-x+1/2, y, -z", "x+1/2, y+1/2, z+1/2", "-x+1, y+1/2, -z+1/2",
        "-x, -y, -z", "x-1/2, -y, z", "-x+1/2, -y+1/2, -z+1/2", "x, -y+1/2, z+1/2"]


def test_the_volume_su_ties_the_parameters_that_symmetry_ties():
    cubic = sgtbx.space_group_info("P m -3 m").group()
    triclinic = sgtbx.space_group_info("P 1").group()
    cell, su = (10.0, 10.0, 10.0, 90.0, 90.0, 90.0), (0.001, 0.001, 0.001, 0.0, 0.0, 0.0)
    assert cif_writer.volume_esd(cell, su, cubic) == pytest.approx(0.3, rel=1e-4)
    assert cif_writer.volume_esd(cell, su, triclinic) == pytest.approx(0.1 * 3 ** 0.5, rel=1e-4)


def test_the_lines_after_the_end_of_the_data():
    hkl = "\n".join([
        "   1   0   0    1.00    0.10",
        "   0   0   0    0.00    0.00",
        "_exptl_crystal_colour  'pale yellow'  ",
        " _diffrn_source 'tube'",
        "_exptl_absorpt_process_details",        # no blank before it: not taken
        ";",
        " not taken",
        ";",
        " _exptl_absorpt_special_details",
        ")",
        " taken",
        ")",
        " _diffrn_source 'the last one'",
    ]) + "\n"
    taken = cif_writer.hkl_items(hkl)
    assert taken.items == {
        "_exptl_crystal_colour": ["_exptl_crystal_colour  'pale yellow'"],
        "_diffrn_source": ["_diffrn_source 'the last one'"],
        "_exptl_absorpt_special_details": ["_exptl_absorpt_special_details", ";", " taken", ";"],
    }
    assert [tag for tag, _ in taken.refused] == ["_exptl_absorpt_process_details"]
    assert cif_writer.hkl_items("   1   0   0    1.00    0.10\n") == cif_writer.HklItems({}, ())


def run(tmp_path, *lines, tail="", cycles=3):
    """The small structure of test_build with the lines before FVAR, and ACTA if one of them is it."""
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "\n".join(
        ("L.S. %d" % cycles, *lines, "FVAR 1.0 0.7")))
    write_hkl(build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0")), tmp_path / "x.hkl")
    with open(tmp_path / "x.hkl", "a") as f:
        f.write(tail)
    (tmp_path / "x.ins").write_text(text)
    stream = io.StringIO()
    assert job.run(str(tmp_path / "x"), threads=1, stream=stream) == 0
    return stream.getvalue()


def block(tmp_path):
    text = (tmp_path / "x.cif").read_bytes().decode("latin-1")
    model = iotbx.cif.reader(input_string=text, raise_if_errors=True).model()
    return model["x"], text


def test_a_run_with_acta_writes_a_cif_that_holds_the_result(tmp_path):
    out = run(tmp_path, "ACTA", "BOND $H", "CONF", "HTAB O1 O2", "SIZE 0.1 0.3 0.2")
    b, text = block(tmp_path)
    assert b["_audit_creation_method"] == "takanawa-%s" % __version__
    assert b["_computing_structure_refinement"] == "takanawa-%s" % __version__
    assert "_shelx_SHELXL_version_number" not in text
    assert b["_cell_measurement_temperature"] == "100(2)"
    assert (b["_exptl_crystal_size_max"], b["_exptl_crystal_size_min"]) == ("0.300", "0.100")
    assert b["_shelx_estimated_absorpt_T_min"] == "?"
    assert b["_space_group_name_H-M_alt"] == "P 21"
    assert b["_diffrn_reflns_av_R_equivalents"] == "?"          # merged data
    assert (b["_atom_sites_solution_hydrogens"], b["_refine_ls_hydrogen_treatment"]) == ("difmap", "constr")
    assert "Co1" in list(b["_atom_site_label"])
    assert int(b["_refine_ls_number_parameters"]) > 0
    assert float(b["_refine_ls_R_factor_gt"]) < 0.05
    res = (tmp_path / "x.res").read_text()
    assert b["_shelx_res_file"].strip().split("\n")[0] == res.split("\n")[0].rstrip()
    assert int(b["_shelx_res_checksum"]) == cif_writer.checksum(cif_writer.embedded_text(res))
    assert int(b["_shelx_hkl_checksum"]) == cif_writer.checksum(cif_writer.embedded_text((tmp_path / "x.hkl").read_text()))
    # one warning names the items that are '?' although shelxl fills them
    warnings = [line for line in out.split("\n") if "x.cif has '?'" in line]
    assert len(warnings) == 1 and "_shelx_estimated_absorpt_T_min" in warnings[0]
    assert "x.cif has '?'" in (tmp_path / "x.lst").read_text()
    # the atoms and their flags: the H atoms of AFIX 7 and of the rigid group ride
    flags = dict(zip(b["_atom_site_label"], b["_atom_site_refinement_flags_posn"]))
    assert flags["H1A"] == "R" and flags["H2A"] == "G" and flags["O2"] == "G" and flags["Co1"] == "."


def test_the_lines_of_the_hkl_file_stand_where_the_cif_has_a_question_mark(tmp_path):
    out = run(tmp_path, "ACTA", tail="_exptl_crystal_colour 'blue'\n_cell_measurement_temperature 1\n")
    b, text = block(tmp_path)
    assert b["_exptl_crystal_colour"] == "blue"
    assert b["_cell_measurement_temperature"] == "100(2)"
    assert "_exptl_crystal_colour 'blue'" in text
    assert "x.cif has '?'" not in out


def test_no_cif_without_acta(tmp_path):
    run(tmp_path)
    assert not (tmp_path / "x.cif").exists()


def test_a_count_of_the_formula_that_is_not_whole_has_two_decimals(tmp_path):
    out = run(tmp_path, "ACTA")
    assert block(tmp_path)[0]["_chemical_formula_sum"] == "C H2 Co O4"
    text = (tmp_path / "x.ins").read_text().replace("UNIT 2 4 2 8", "UNIT 1.8 4 2 8")
    (tmp_path / "x.ins").write_text(text)
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    assert block(tmp_path)[0]["_chemical_formula_sum"] == "C0.90 H2 Co O4", out


def test_no_angle_between_two_atoms_of_different_parts(tmp_path):
    # two half-occupied O atoms about Co1 (C is made O so that the first atoms are the same)
    disordered = "PART 1\nO7 4 0.2 0.475 0.4 21.0 0.03\nPART 2\nO8 4 0.375 0.3 0.4 -21.0 0.03\nPART 0\nHKLF 4"
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("HKLF 4", disordered)
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text.replace("FVAR 1.0 0.7", "L.S. 1\nACTA\nFVAR 1.0 0.7"))
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    b = block(tmp_path)[0]
    pairs = {frozenset((a, c)) for a, c, centre in zip(b["_geom_angle_atom_site_label_1"],
             b["_geom_angle_atom_site_label_3"], b["_geom_angle_atom_site_label_2"]) if centre == "Co1"}
    assert {frozenset(("O1", "O7_3")), frozenset(("O1", "O8_3"))} <= pairs
    assert frozenset(("O7", "O8_3")) not in pairs


def words(b, tag):
    return " ".join(b[tag].split())


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built (a law that does not keep the metric needs it)")
@pytest.mark.parametrize("lines, components, inversion, perfect, structure", [
    # TWIN, BASF; what _refine_special_details says; the sentence, x and whether a warning names the x of the absolute structure
    (("TWIN", "BASF 0.2"), 2, True, False, ("refined as an inversion twin", None, False)),
    (("TWIN",), 2, True, True, ("perfect inversion twin", "0.5", False)),
    (("TWIN -1 0 0 0 -1 0 0 0 1", "BASF 0.2"), 2, False, False, ("?", "?", True)),
    (("TWIN 1 0 0 0 1 0 0 0 -1", "BASF 0.2"), 2, True, False, ("includes an inversion", "?", False)),
    (("TWIN 0 1 0 -1 0 0 0 0 1 4", "BASF 0.1 0.1 0.1"), 4, False, False, ("?", "?", True)),
    # (n = -4: two components by the law and their two inverses)
    (("TWIN 0 1 0 -1 0 0 0 0 1 -4", "BASF 0.1 0.1 0.1"), 4, True, False, ("includes an inversion", "?", False)),
])
def test_the_texts_of_a_twin(tmp_path, lines, components, inversion, perfect, structure):
    out = run(tmp_path, "ACTA", *lines, cycles=1)
    b, _ = block(tmp_path)
    special = words(b, "_refine_special_details")
    assert "a twin of %d components%s." % (components, ", an inversion twin" if inversion else "") in special
    assert ("a perfect twin" in special) == perfect
    # the statistics count the first component alone, as with TWST 1; without BASF, and with n < 0, they count them all
    counted = not perfect and not (len(lines) > 1 and lines[0].endswith(" -4"))
    assert ("a reflection of twin component 1." in words(b, "_reflns_special_details")) == counted
    sentence, x, warned = structure
    assert sentence in words(b, "_refine_ls_abs_structure_details")
    flack = b["_refine_ls_abs_structure_Flack"]
    if x is None:       # the BASF with its su
        assert re.fullmatch(r"-?\d+\.\d+\(\d+\)", flack)
    else:
        assert flack == x
    assert ("_refine_ls_abs_structure_Flack" in out.split("x.cif has '?'")[-1].split("\n")[0]) == warned
    assert b["_chemical_absolute_configuration"] == "?"


def test_without_a_twin_there_is_a_flack_x_of_the_quotients_and_no_special_details(tmp_path):
    run(tmp_path, "ACTA", cycles=1)
    b, _ = block(tmp_path)
    assert b["_refine_special_details"] == "?"
    assert "quotients" in words(b, "_refine_ls_abs_structure_details")
    assert b["_refine_ls_abs_structure_Flack"] != "?"


def test_without_an_fpp_the_absolute_structure_cannot_be_determined(tmp_path):
    text = RES.replace("DISP $Co 0.35 1.08 0", "DISP $Co 0 0 0").replace("DISP $O 0.013 0.007 0", "DISP $O 0 0 0").replace(
        "DISP C 0.004 0.002 0", "DISP C 0 0 0").replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7",
                                                                                          "L.S. 1\nACTA\nFVAR 1.0 0.7")
    write_hkl(build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0")), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    b = block(tmp_path)[0]
    assert "f'' is zero" in words(b, "_refine_ls_abs_structure_details")
    assert b["_refine_ls_abs_structure_Flack"] == "?"


def test_the_extinction_coefficient_of_exti(tmp_path):
    run(tmp_path, "ACTA", "EXTI 0.001")
    b = block(tmp_path)[0]
    assert b["_refine_ls_extinction_method"] == "takanawa-%s" % __version__
    assert b["_refine_ls_extinction_coef"] != "." and "_refine_ls_extinction_expression" in b


def test_the_fab_file_of_abin_is_embedded_and_named_in_the_text(tmp_path):
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "L.S. 1\nACTA\nABIN\nFVAR 1.0 0.7")
    write_hkl(build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0")), tmp_path / "x.hkl")
    lines = ["%s%10.4f%10.4f" % (line[:12], 0, 0) for line in (tmp_path / "x.hkl").read_text().splitlines()
             if line[:12].strip()]
    (tmp_path / "x.fab").write_text("\n".join(lines) + "\n")
    (tmp_path / "x.ins").write_text(text)
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    b = block(tmp_path)[0]
    assert ".fab file" in words(b, "_reflns_special_details")
    assert int(b["_shelx_fab_checksum"]) == cif_writer.checksum(cif_writer.embedded_text((tmp_path / "x.fab").read_text()))


def run_with_a_centre(tmp_path, *lines):
    """name.cif of a structure in P2(1)/c with HKLF 4 data, after the reflections of its own model."""
    synth = hs.structure("P 1 21/c 1", seed=7, d_min=1.3, cell=(7.914, 6.358, 10.858, 90.0, 97.5, 90.0))
    basf = [0.2] if any(line.startswith("TWIN") for line in lines) else None
    text = hs.ins_for(synth, basf=basf, ls=1, extra_lines=["ACTA", *lines]).replace("HKLF 5", "HKLF 4")
    plain = hs.ins_for(synth, ls=1).replace("HKLF 5", "HKLF 4")
    assert "HKLF 4" in text
    write_hkl(build.build(plain), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    return block(tmp_path)[0]


def test_the_source_of_written_scattering_factors_is_the_input(tmp_path):
    sfac = next(line for line in RES.splitlines() if line.startswith("SFAC "))
    elements = sfac.split()[1:]
    assert "C" in elements
    text = RES.replace(sfac, "\n".join(sfac_inputs.long_line(e, 0.01, 0.02, 11.5) if e == "C" else "SFAC " + e for e in elements))
    text = re.sub(r"(?m)^DISP C .*\n", "", text).replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text.replace("FVAR 1.0 0.7", "L.S. 1\nACTA\nFVAR 1.0 0.7"))
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    cif = (tmp_path / "x.cif").read_text(encoding="latin-1").split("_shelx_res_file")[0]
    assert cif.count("'SFAC of the input (f, f-prime, f-double-prime)'") == 1
    assert re.search(r"'C'  'C' +0\.0100 +0\.0200", cif)


def test_takanawa_writes_no_line_of_more_than_80_characters(tmp_path):
    run(tmp_path, "ACTA", "TWIN", "BASF 0.2", cycles=1)
    lines = (tmp_path / "x.cif").read_text(encoding="latin-1").split("_shelx_res_file")[0].splitlines()
    assert not [line for line in lines if len(line) > 80]
    assert any(line.startswith(" ") and len(line) > 70 for line in lines)


def test_merg_3_with_a_centre_of_symmetry_says_that_friedel_pairs_were_averaged(tmp_path):
    assert "the two of a Friedel pair too" in words(run_with_a_centre(tmp_path, "MERG 3"), "_reflns_special_details")


def test_a_twin_of_a_structure_with_a_centre_of_symmetry_is_no_inversion_twin(tmp_path):
    b = run_with_a_centre(tmp_path, "TWIN 1 0 0 0 1 0 0 0 -1")
    assert "a twin of 2 components." in words(b, "_refine_special_details")


@pytest.mark.parametrize("twins", [("TWIN", "BASF 0.2"), ()])
def test_merg_3_is_refused_without_a_centre_of_symmetry(tmp_path, twins):
    text = RES.replace("FVAR 1.0 0.7", "\n".join(("L.S. 1", "ACTA", "MERG 3", *twins, "FVAR 1.0 0.7")))
    write_hkl(build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0")), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    stream = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=stream)
    assert "ACTA requires MERG <3 for non-centrosymmetric space group" in stream.getvalue()
    assert not (tmp_path / "x.cif").exists()


@pytest.mark.parametrize("basf, domains", [([0.3], 2), ([], 1)])
def test_the_twin_of_hklf5_data_is_that_of_its_domains(tmp_path, basf, domains):
    synth = hs.structure("P 1 21/c 1", seed=7, d_min=1.3, cell=(7.914, 6.358, 10.858, 90.0, 97.5, 90.0))
    lines, _ = hs.hklf5(synth, [(1, 0, 0, 0, -1, 0, 0, 0, -1)] if domains > 1 else [], basf, noise=0.0)
    (tmp_path / "x.ins").write_text(hs.ins_for(synth, basf=basf or None, ls=1, extra_lines=["ACTA"]))
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    assert job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO()) == 0
    b = block(tmp_path)[0]
    if domains > 1:
        assert "a twin of 2 components." in words(b, "_refine_special_details")
        assert "a reflection of twin component 1." in words(b, "_reflns_special_details")
    else:
        assert b["_refine_special_details"] == "?"
        assert "twin" not in words(b, "_reflns_special_details")


def test_a_line_that_shelxl_does_not_take_leaves_the_value_of_an_earlier_line():
    found = cif_writer.hkl_items("   0   0   0    0.00    0.00\n_exptl_a 'good'\n_exptl_a\n 'x'\n_exptl_b 'good'\n_exptl_b\t'x'\n")
    assert set(found.items) == {"_exptl_a", "_exptl_b"}
    assert {tag for tag, _ in found.refused} == {"_exptl_a", "_exptl_b"}


def test_lines_of_the_hkl_file_that_would_break_the_cif_are_left_out_and_named(tmp_path):
    tail = "\n".join([
        "_exptl_crystal_colour pale yellow",            # several plain words: not one value
        "_diffrn_source data_x",                        # a word that CIF keeps for itself
        " _diffrn_measurement_method 'open",            # a quote that is not closed
        "_exptl_crystal_description 'needle'",          # taken
        " _computing_data_collection",                  # a text that is not closed
        ";",
        " text",
        "_computing_cell_refinement 'after'",
    ]) + "\n"
    out = run(tmp_path, "ACTA", tail=tail)
    b, _ = block(tmp_path)                             # the CIF reads
    assert b["_exptl_crystal_description"] == "needle"
    assert b["_diffrn_source"] == "?" and b["_computing_data_collection"] == "?"
    warning = [line for line in out.split("\n") if "lines of x.hkl after the data" in line]
    assert len(warning) == 1
    for tag in ("_diffrn_source", "_diffrn_measurement_method", "_computing_data_collection"):
        assert tag in warning[0]


def test_a_cif_that_cannot_be_written_leaves_the_old_one_and_says_so(tmp_path, monkeypatch):
    (tmp_path / "x.cif").write_text("OLD\n")

    def fail(*args):
        raise OSError("no room")

    monkeypatch.setattr(cif_writer, "write", fail)
    out = run(tmp_path, "ACTA")
    assert (tmp_path / "x.cif").read_text() == "OLD\n"
    assert "x.cif was NOT written (OSError: no room); a x.cif that is there is from an earlier run" in out
    assert "x.cif was NOT written" in (tmp_path / "x.lst").read_text()
    assert not list(tmp_path.glob("x.cif*tmp"))
    assert (tmp_path / "x.res").read_text()
