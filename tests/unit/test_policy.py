import pytest

from takanawa.shelx import build as shelx_build
from takanawa.shelx import insfile, policy

from test_build import RES


def verdict(text):
    return policy.check(insfile.read(text))


def with_line(line, after="FVAR 1.0 0.7"):
    return RES.replace(after + "\n", after + "\n" + line + "\n")


def test_the_test_structure_passes():
    v = verdict(RES)
    assert v.errors == [] and v.warnings == []


@pytest.mark.parametrize("line", [
    "SPEC .2",
    "NEUT", "LIST 3", "LIST 2", "LIST 8",
    "OMIT O1", "MERG 5", "OMIT 2 50", "+extra.ins",
])
def test_refused(line):
    v = verdict(with_line(line))
    assert len(v.errors) == 1, v.errors


@pytest.mark.parametrize("line", ["WPDB", "CGLS 4"])
def test_warned(line):
    v = verdict(with_line(line))
    assert v.errors == [] and len(v.warnings) == 1, v


@pytest.mark.parametrize("line", ["CONF", "HTAB", "MPLA C1 C2 C3", "RTAB DIST C1 C2"])
def test_the_instructions_of_the_tables_of_the_geometry_are_not_ignored(line):
    """CONF, HTAB, MPLA and RTAB write their tables (geometry_listing.py, step L-6d): no warning that they are ignored."""
    v = verdict(with_line(line))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize("lines", [
    ["PLAN 20"], ["FMAP 2", "PLAN 20"], ["FMAP -2", "PLAN"],
    ["FMAP 2", "PLAN 20 0 0"], ["FMAP 2", "PLAN 20 0 3"],
])
def test_plan_with_its_number_only_is_silent(lines):
    """The Q peak list is made (with an FMAP); PLAN alone starts no map (and says nothing)."""
    v = verdict(with_line("\n".join(lines)))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize("plan", ["PLAN 20 1.0 3.0", "PLAN 20 -1 0"])
def test_plan_d1_is_not_followed_and_says_so(plan):
    v = verdict(with_line("FMAP 2\n" + plan))
    assert v.errors == [] and len(v.warnings) == 1 and "PLAN d1 and d2" in v.warnings[0], v


def test_a_q_peak_among_the_atoms_is_an_atom_one_after_end_is_not_read():
    q = "Q1 1 0.2 0.3 0.4 11.0 0.05 0.5"
    assert verdict(RES.replace("HKLF 4\n", q + "\nHKLF 4\n")).errors == []
    assert verdict(RES.rstrip("\n") + "\n" + q + "\n").errors == []


@pytest.mark.parametrize("line", ["LIST 4", "LIST 6", "LIST 1", "LIST 0", "LIST"])
def test_list_0_1_4_6_and_a_bare_list_write_the_fcf_silently(line):
    v = verdict(with_line(line))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize("lines", [
    ["FMAP 2"], ["FMAP -2", "PLAN"], ["FMAP 2", "PLAN 5"], ["FMAP 2 3 38", "GRID -1.429 -2 -2 1.429 2 2"],
    ["FMAP 2 3 -38", "GRID -1.429 -2 -2 1.429 1 1"],
    # one or two layers: shelxl runs on and prints neither line (so does takanawa, silently)
    ["FMAP 2 3 2", "GRID 0 0 0 2 2 2"], ["FMAP 2 3 -1", "GRID 0 0 0 2 2 2"],
])
def test_fmap_2_is_silent(lines):
    v = verdict(with_line("\n".join(lines)))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize("lines, text", [
    (["FMAP 4"], "only the difference map"),
    (["FMAP 2 3 38"], "FMAP axis and nl without GRID are not supported"),
    (["FMAP 2", "GRID -1.429 -2 -2 1.429 2 2"], "GRID is used only"),
    (["FMAP 2 3 38", "GRID -1.4 -2 -2"], "GRID is used only"),
    (["FMAP 2 3 0", "GRID -1.429 -2 -2 1.429 2 2"], "GRID is used only"),
    (["FMAP 2 3 38", "GRID -1.429 -2 -2 1.429 0 2"], "GRID is used only"),
    (["GRID -1.429 -2 -2 1.429 2 2"], "GRID without FMAP"),
])
def test_fmap_and_grid_warnings(lines, text):
    v = verdict(with_line("\n".join(lines)))
    assert v.errors == [] and len(v.warnings) == 1 and text in v.warnings[0], v


def test_size_is_silent():
    v = verdict(with_line("SIZE 0.1 0.2 0.3"))
    assert v.errors == [] and v.warnings == []


def test_acta_is_accepted_without_a_warning():
    # (RES has no L.S., which ACTA does not go with: the cycles are put in; tests/unit/test_acta_reading.py has the rest)
    v = verdict(with_line("L.S. 3\nACTA"))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize("old, new", [
    ("O1 4 0.2 0.3 0.575 11.0 0.03", "O1 4 21.0 0.3 0.575 11.0 0.03"),    # x = fv2
    ("O1 4 0.2 0.3 0.575 11.0 0.03", "O1 4 0.2 10.3 0.575 11.0 0.03"),    # y fixed
])
def test_atoms_refused(old, new):
    assert verdict(RES.replace(old, new)).errors


def test_fully_fixed_coordinates_are_fine():
    v = verdict(RES.replace("O1 4 0.2 0.3 0.575 11.0 0.03",
                            "O1 4 10.2 10.3 10.575 11.0 0.03"))
    assert v.errors == []


@pytest.mark.parametrize("afix", ["AFIX 66", "AFIX 126", "AFIX 176"])
def test_afix_not_fitted_refused(afix):
    text = RES.replace("AFIX 6\n", afix + "\n")
    assert any("AFIX" in e for e in verdict(text).errors)


@pytest.mark.parametrize("wavelength, warned", [
    (0.75, True), (0.80, True), (1.50, True), (2.2909, True),
    (0.71073, False), (0.7205, False), (1.54184, False), (0.56086, False),
    (1.3414, False), (0.5136, False),
])
def test_disp_warning(wavelength, warned):
    text = "\n".join(line for line in RES.splitlines() if not line.startswith("DISP"))
    text = text.replace("CELL 0.75", "CELL %s" % wavelength)
    assert (policy.DISP_WARNING in verdict(text).warnings) == warned


def test_no_disp_warning_when_any_disp_is_given():
    text = "\n".join(line for line in RES.splitlines()
                     if not line.startswith("DISP") or "$O" in line)
    assert policy.DISP_WARNING not in verdict(text).warnings


@pytest.mark.parametrize("line", ["L.S. 4 1", "L.S. 4 1 2", "CGLS 4 -1", "L.S. 4 -3 0", "L.S. 4 -10", "L.S. 0 -2", "CGLS 4 -20 5",
                                  "L.S. 4 -100000"])
def test_nrf_that_was_compared_with_shelxl_is_accepted(line):
    """nrf = -m (m = 2 or more) and -1 (R_free), and a positive nrf (the cycles that ANIS waits for), docs/findings/rfree.md."""
    assert verdict(with_line(line)).errors == []


@pytest.mark.parametrize("line", ["CGLS 4 0.5 100", "L.S. 4 -2.5", "L.S. 4 1.5", "L.S. 4 -0.5"])
def test_a_fraction_as_nrf_is_refused(line):
    errors = verdict(with_line(line)).errors
    assert len(errors) == 1 and "nrf" in errors[0] and "non-integer" in errors[0]


@pytest.mark.parametrize("line", ["L.S. 4 -10", "L.S. 4 -1"])
def test_nrf_with_hklf_5_data_is_refused_for_r_free(line):
    text = with_line(line).replace("HKLF 4", "HKLF 5")
    errors = verdict(text).errors
    assert any("nrf < 0" in e and "HKLF 5" in e for e in errors), errors


@pytest.mark.parametrize("line", ["L.S. 4 0 2", "L.S. 4 0 0", "CGLS 4 0 111", "L.S. 4 0 -5", "L.S. 4 0 2.5", "L.S. 0 0 26",
                                  "CGLS 4 0 -3000", "L.S. 4 0 805.9"])
def test_ls_extra_parameters_are_accepted(line):
    # nextra, the third number, is used (docs/findings/lsx-nextra.md); whatever its sign or fraction
    assert verdict(with_line(line)).errors == []


@pytest.mark.parametrize("twin, refused", [("TWIN", False), ("TWIN 0 1 0 1 0 0 0 0 -1", True)])
def test_ls_extra_parameters_with_a_twin(twin, refused):
    # nextra was compared with shelxl with an inversion twin only (docs/findings/lsx-nextra.md)
    text = with_line("L.S. 4 0 26").replace("HKLF 4\n", twin + "\nBASF 0.2\nHKLF 4\n")
    assert any("nextra" in e for e in verdict(text).errors) == refused


@pytest.mark.parametrize("twin, number, refused", [
    (True, 3, False),           # BASF: the number after the 2 free variables, compared with SWAT
    (True, 4, True), (True, 5, True),        # g and U follow it
    (False, 3, True),           # without BASF g is number 3
])
def test_sump_with_swat_names_g_and_u_after_the_basf(twin, number, refused):
    text = with_line("SWAT\nSUMP 0.2 0.001 1 %d" % number)
    if twin:
        text = text.replace("HKLF 4\n", "TWIN\nBASF 0.2\nHKLF 4\n")
    assert any("SUMP with g or U of SWAT" in e for e in verdict(text).errors) == refused


def test_ls_extra_parameters_with_hklf_5_are_refused():
    text = with_line("L.S. 4 0 26").replace("HKLF 4\n", "HKLF 5\n")
    assert any("nextra" in e for e in verdict(text).errors)
    assert not any("nextra" in e for e in verdict(with_line("L.S. 4").replace("HKLF 4\n", "HKLF 5\n")).errors)


@pytest.mark.parametrize("hklf", [
    "HKLF 4 1 1 0 0 0 1 0 0 0",                        # ten numbers: r33 is left out (1)
    "HKLF 4 1 1 0 0 0 1 0 0 0 1 1 0",                  # m = 0
    "HKLF 4 1 1 0 0 0 1 0 0 0 1 1 2",                  # m = 2 (no effect with HKLF 4)
    "HKLF 4 1 1 0 0 0 1 0 0 0 1 1 0 7",                # a number after m
    "HKLF 4 1 0 0 1 1 0 0 0 1 0",                      # a matrix that is not the identity
])
def test_hklf_numbers_shelxl_reads(hklf):
    assert verdict(RES.replace("HKLF 4", hklf)).errors == []


@pytest.mark.parametrize("hklf", ["HKLF 4 1 1", "HKLF 4 1 1 0 0", "HKLF 4 1 1 0 0 0 1 0 0",
                                  "HKLF 4 1 1 0 0 0 1 0 0 0 1 1 0 7 7"])
def test_hklf_numbers_shelxl_does_not_read(hklf):
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        verdict(RES.replace("HKLF 4", hklf))


def test_partly_fixed_uij_accepted():
    text = RES.replace("CO1 3 0.2 0.3 0.4 11.0 0.02",
                       "CO1 3 0.2 0.3 0.4 11.0 0.02 0.02 0.02 10.0 0.005 0")
    assert not verdict(text).errors


def test_instructions_after_hklf_are_not_refused():
    text = RES.replace("HKLF 4\n", "HKLF 4\nSAME O1 CO1\n")
    assert verdict(text).errors == []


# UNIT (D-34; docs/findings/unit.md): shelxl stops before the cycles, with its own
# messages, when UNIT is missing or gives other than one number per SFAC entry (RES
# has SFAC C H Co O and UNIT 2 4 2 8)
def without_unit(text):
    return "\n".join(line for line in text.split("\n") if not line.startswith("UNIT"))


def test_unit_missing_stops_as_shelxl_says():
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        verdict(without_unit(RES))


@pytest.mark.parametrize("unit", ["UNIT 2 4 2", "UNIT 2 4 2 8 1", "UNIT"])
def test_unit_with_the_wrong_number_of_numbers_stops(unit):
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        verdict(RES.replace("UNIT 2 4 2 8", unit))


def test_unit_after_hklf_is_not_read_so_it_is_missing():
    text = without_unit(RES).replace("HKLF 4\n", "HKLF 4\nUNIT 2 4 2 8\n")
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        verdict(text)


# --- the interim guards (D58; docs/findings/silent-input-audit.md §1, step 13-0c) ---

def test_a_negative_plan_is_warned_and_its_d1_too():
    v = verdict(with_line("FMAP 2\nPLAN -20 2.3"))
    assert v.errors == [] and len(v.warnings) == 2, v
    assert "PLAN d1 and d2" in v.warnings[0] and "negative PLAN" in v.warnings[1], v


def test_a_negative_plan_is_warned():
    v = verdict(with_line("FMAP 2\nPLAN -5"))
    assert v.errors == [] and len(v.warnings) == 1 and "negative PLAN" in v.warnings[0], v


@pytest.mark.parametrize("line, code", [("LIST 4 99", "4"), ("LIST 6 99", "6")])
def test_list_multiplier_is_warned(line, code):
    v = verdict(with_line(line))
    assert v.errors == [] and len(v.warnings) == 1
    assert "multiplier of LIST %s" % code in v.warnings[0], v


@pytest.mark.parametrize("line, text", [
    ("FMAP 2 garbage", "not a number"), ("FMAP 2 0 53 99", "more than three numbers"),
])
def test_fmap_with_a_word_or_a_fourth_number_is_refused(line, text):
    v = verdict(with_line(line))
    assert len(v.errors) == 1 and text in v.errors[0], v


@pytest.mark.parametrize("line", [
    "DFIX -1.0 0.02 O1 O2", "DANG -1.0 0.02 O1 O2", "DFIX_1 -1.0 0.02 O1 O2",
    "DFIX 21.5 0.02 O1 O2", "DANG 21.5 0.02 O1 O2", "DFIX_CLASS 15 0.02 O1 O2",
])
def test_native_distance_target_is_not_refused_by_policy(line):
    assert verdict(with_line(line)).errors == []


@pytest.mark.parametrize("line", [
    "DFIX 7.5 0.0001 O1 O2", "DANG 11.5 0.02 O1 O2", "DFIX 1.5 0.02 O1 O2",
])
def test_restraint_targets_that_shelxl_reads_as_numbers_are_fine(line):
    assert verdict(with_line(line)).errors == []


@pytest.mark.parametrize("keyword", ["DFIX", "DANG", "DFIX_1", "DANG_CLASS"])
@pytest.mark.parametrize("arguments", [
    "{d} .02 O1 O2", "O1 {d} .02 O2", "O1 O2 {d} .02", "O1 O2 {d}",
])
@pytest.mark.parametrize("target", ["-1.0", "21.5", "14.9", "15.0", "15.1", "1.6"])
def test_native_distance_target_policy_accepts_numbers_anywhere(keyword, arguments, target):
    text = with_line(keyword + " " + arguments.format(d=target))
    assert verdict(text).errors == []


@pytest.mark.parametrize("line", ["L.S. -6", "CGLS -6"])
def test_negative_cycles_are_refused(line):
    v = verdict(with_line(line))
    assert len([e for e in v.errors if "negative number of cycles" in e]) == 1, v


def ch3_with_coordinates(afix):
    """RES with its AFIX 7 group (two H) replaced by a CH3 of three H with coordinates,
    under the AFIX `afix`."""
    old = "AFIX 7\nH1A 2 0.25 0.35 0.62 11.0 -1.5\nH1B 2 0.15 0.25 0.62 11.0 -1.5\n"
    assert old in RES
    return RES.replace(old, "AFIX %s\nH1A 2 0.25 0.35 0.62 11.0 -1.5\n"
                            "H1B 2 0.15 0.25 0.62 11.0 -1.5\n"
                            "H1C 2 0.2 0.2 0.7 11.0 -1.5\nAFIX 0\n" % afix)


@pytest.mark.parametrize("afix", ["30", "31", "32", "130", "131", "132"])
def test_ch3_hydrogen_atoms_with_coordinates_are_refused_for_n_0_1_2(afix):
    v = verdict(ch3_with_coordinates(afix))
    assert len(v.errors) == 1 and "does not idealise" in v.errors[0], v


@pytest.mark.parametrize("afix", ["33", "137"])
def test_ch3_with_coordinates_for_other_n_is_not_refused_by_this_check(afix):
    assert not any("does not idealise" in e for e in verdict(ch3_with_coordinates(afix)).errors)


@pytest.mark.parametrize("afix", ["30", "130"])
def test_ch3_hydrogen_atoms_without_coordinates_are_placed_not_refused(afix):
    text = (ch3_with_coordinates(afix).replace("0.25 0.35 0.62", "0 0 0")
            .replace("0.15 0.25 0.62", "0 0 0").replace("0.2 0.2 0.7", "0 0 0"))
    assert verdict(text).errors == []


@pytest.mark.parametrize("sof", ["15.0", "16.0", "8.0", "5.0", "-0.5"])
def test_a_negative_occupancy_from_a_coded_sof_is_refused(sof):
    # RES has FVAR 1.0 0.7: 15 and 16 are free-variable codings (-3.5, -2.8), 8 and 5 fixed ones
    text = RES.replace("CO1 3 0.2 0.3 0.4 11.0 0.02", "CO1 3 0.2 0.3 0.4 %s 0.02" % sof)
    v = verdict(text)
    assert len(v.errors) == 1 and "NEGATIVE OCCUPANCY FOR ATOM Co1" in v.errors[0], v


@pytest.mark.parametrize("fvar, sof, expected", [
    ("1.0 1.2", "-21", -0.2), ("1.0 -0.5", "21", -0.5),
])
def test_negative_occupancy_from_either_free_variable_coding_is_refused(fvar, sof, expected):
    # Keep the other atoms fixed so only Co1 has a negative occupancy.
    text = (RES.replace("FVAR 1.0 0.7", "FVAR " + fvar)
            .replace("-21.0 0.05", "11.0 0.05").replace("21.0 0.05", "11.0 0.05")
            .replace("CO1 3 0.2 0.3 0.4 11.0", "CO1 3 0.2 0.3 0.4 " + sof))
    ins = insfile.read(text)
    assert ins.atoms[0].sof.value(ins.fvar) == pytest.approx(expected)
    v = policy.check(ins)
    assert len(v.errors) == 1 and "NEGATIVE OCCUPANCY FOR ATOM Co1" in v.errors[0], v
    assert "line %d" % ins.atoms[0].record.first_line in v.errors[0], v


@pytest.mark.parametrize("override, sof, expected", [
    ("PART 1", "-21", -0.2), ("AFIX 1 0", "-0.5", -0.5),
])
def test_negative_occupancy_in_part_or_afix_overrides_the_atom(override, sof, expected):
    text = (RES.replace("FVAR 1.0 0.7", "FVAR 1.0 1.2")
            .replace("-21.0 0.05", "11.0 0.05").replace("21.0 0.05", "11.0 0.05")
            .replace("CO1 3 ", override + " " + sof + "\nCO1 3 ")
            .replace("O1 4 ", ("PART 0" if override.startswith("PART") else "AFIX 0")
                     + "\nO1 4 "))
    ins = insfile.read(text)
    assert ins.atoms[0].sof.value(ins.fvar) == pytest.approx(expected)
    v = policy.check(ins)
    assert len(v.errors) == 1 and "NEGATIVE OCCUPANCY FOR ATOM Co1" in v.errors[0], v


def test_a_negative_hydrogen_occupancy_is_refused():
    text = RES.replace("H1A 2 0.25 0.35 0.62 11.0", "H1A 2 0.25 0.35 0.62 -0.5")
    v = verdict(text)
    assert len(v.errors) == 1 and "NEGATIVE OCCUPANCY FOR ATOM H1A" in v.errors[0], v


@pytest.mark.parametrize("afix", ["AFIX 7 0 -0.5", "AFIX 7 0 -21"])
def test_a_negative_afix_hydrogen_occupancy_is_refused(afix):
    text = RES.replace("FVAR 1.0 0.7", "FVAR 1.0 1.2").replace("AFIX 7", afix)
    v = verdict(text)
    assert any("NEGATIVE OCCUPANCY FOR ATOM H1A" in e for e in v.errors), v


AFIX_ZERO_REFUSED = "takanawa does not apply the sof or U of AFIX 0 yet (line %d)"


def afix_zero_refusal(text, line):
    """The message for the AFIX 0 line `line` of `text`."""
    return AFIX_ZERO_REFUSED % (text.splitlines().index(line) + 1)


@pytest.mark.parametrize("line", ["AFIX 0 0 11", "AFIX 0 0 -0.5", "AFIX 0 0 15", "AFIX 0 0 31",
                                  "AFIX 0 0 11 0.05"])
def test_afix_zero_with_a_sof_or_u_is_refused(line):
    # shelxl applies the sof of AFIX 0 to the atoms up to the next AFIX; takanawa does not
    text = RES.replace("CO1 3 ", line + "\nCO1 3 ")
    assert verdict(text).errors == [afix_zero_refusal(text, line)]


@pytest.mark.parametrize("reset", ["AFIX 0", "AFIX 1", "PART 1 11"])
def test_afix_zero_sof_is_refused_even_when_a_later_instruction_resets_it(reset):
    text = RES.replace("CO1 3 ", "AFIX 0 0 -0.5\n" + reset + "\nCO1 3 ")
    assert verdict(text).errors == [afix_zero_refusal(text, "AFIX 0 0 -0.5")]


@pytest.mark.parametrize("line", ["AFIX 0", "AFIX 0 1.39", "AFIX 0 0"])
def test_afix_zero_without_a_sof_or_u_is_fine(line):
    assert verdict(RES.replace("CO1 3 ", line + "\nCO1 3 ")).errors == []


def test_a_negative_atom_sof_under_afix_zero_with_a_sof_is_refused_twice():
    # the first finding: the AFIX 0 sof 11 would hide the atom's own sof -0.5 from the check,
    # which the model uses; both the AFIX 0 line and the atom are refused
    text = RES.replace("CO1 3 0.2 0.3 0.4 11.0", "AFIX 0 0 11\nCO1 3 0.2 0.3 0.4 -0.5")
    errors = verdict(text).errors
    assert len(errors) == 2, errors
    assert afix_zero_refusal(text, "AFIX 0 0 11") in errors
    assert any(e.startswith("NEGATIVE OCCUPANCY FOR ATOM Co1") for e in errors), errors


@pytest.mark.parametrize("sof", ["0", "-0.0", "10", "20", "-20", "-11"])
def test_exactly_zero_initial_occupancy_is_not_refused(sof):
    text = RES.replace("CO1 3 0.2 0.3 0.4 11.0", "CO1 3 0.2 0.3 0.4 " + sof)
    assert verdict(text).errors == []


def test_positive_part_override_replaces_a_negative_atom_sof():
    text = (RES.replace("CO1 3 0.2 0.3 0.4 11.0", "PART 1 11\nCO1 3 0.2 0.3 0.4 -0.5")
            .replace("O1 4 ", "PART 0\nO1 4 "))
    assert verdict(text).errors == []


@pytest.mark.parametrize("line", ["AFIX 0 0 ignored", "AFIX 0 0 -5", "AFIX 0 0 11",
                                  "AFIX 0 0 11 0.05"])
def test_afix_after_hklf_is_not_read_for_the_occupancy(line):
    """Nothing after HKLF is read: a word that is not a number there is no error, and a sof or
    U there (negative or not) is used for no atom (the atoms are all before HKLF)."""
    v = verdict(RES.replace("HKLF 4\n", "HKLF 4\n" + line + "\n"))
    assert v.errors == [] and v.warnings == [], v


def test_afix_zero_with_a_word_that_is_not_a_number_stops_in_insfile():
    with pytest.raises(insfile.ShelxError, match="^ATOM NAMES NOT ALLOWED$"):
        verdict(RES.replace("CO1 3 ", "AFIX 0 0 ignored\nCO1 3 "))


FRAG_REFUSAL = "does not read instructions inside a FRAG ... FEND block"


def test_afix_in_a_fragment_with_a_word_that_is_not_a_number_stops_as_in_shelxl():
    # shelxl stops at an instruction inside a FRAG ... FEND (probe_frag_lines.py), whatever it is
    v = verdict(RES.replace("CO1 3 ", "FRAG 17\nAFIX 0 0 ignored\nFEND\nCO1 3 "))
    assert len(v.errors) == 1 and FRAG_REFUSAL in v.errors[0] and v.warnings == [], v


# the occupancy scan skips a FRAG ... FEND as insfile does: an AFIX there neither hides the sof
# of the atom after it nor clears an outer AFIX 0 sof.  (The AFIX there is refused on its own, see
# FRAG_REFUSAL; these tests look at the occupancy errors only.)
def test_afix_zero_in_a_fragment_does_not_hide_a_negative_sof_after_it():
    text = RES.replace("CO1 3 0.2 0.3 0.4 11.0 0.02",
                       "FRAG 17\nAFIX 0 0 11\nFEND\nCO1 3 0.2 0.3 0.4 -0.5 0.02")
    errors = [e for e in verdict(text).errors if FRAG_REFUSAL not in e]
    assert len(errors) == 1 and "NEGATIVE OCCUPANCY FOR ATOM Co1" in errors[0], errors


def test_afix_zero_in_a_fragment_does_not_stop_an_atom_with_a_positive_sof():
    text = RES.replace("CO1 3 0.2 0.3 0.4 11.0 0.02",
                       "FRAG 17\nAFIX 0 0 -0.5\nFEND\nCO1 3 0.2 0.3 0.4 11 0.02")
    v = verdict(text)
    assert [e for e in v.errors if FRAG_REFUSAL not in e] == [] and v.warnings == [], v


# probe_frag_lines.py: shelxl stops at each of these inside a FRAG ... FEND ("NOT ALLOWED IN
# FRAG...FEND SECTION") and accepts the same line outside it; takanawa refuses the first one
FRAG_LINES = ["L.S. 0", "WGHT 0.1", "OMIT 1 0 0", "SHEL 999 1.2", "DFIX 1.6 CO1 O1",
              "DFIX 21.5 CO1 O1", "SAME CO1 O1", "SADI CO1 O1 O1 N1", "FMAP 2 garbage",
              "ACTA", "HKLF 4", "FRAG 18 1 1 1 90 90 90", "AFIX 0", "AFIX 23", "PART 1",
              "RESI 1 LIG"]


@pytest.mark.parametrize("line", FRAG_LINES)
def test_instruction_inside_a_fragment_is_refused_as_shelxl_stops(line):
    text = RES.replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\n" + line + "\nFEND\nCO1 3 ")
    v = verdict(text)
    assert len(v.errors) == 1 and FRAG_REFUSAL in v.errors[0] and line.split()[0] in v.errors[0], v


def test_instruction_inside_a_fragment_is_refused_in_the_hkl_part_too():
    # HKLF inside the block is a line of the block, not the end of the input (as in insfile)
    text = RES.replace("CO1 3 ", "FRAG 17\nHKLF 4\nFEND\nCO1 3 ")
    assert len(verdict(text).errors) == 1 and FRAG_REFUSAL in verdict(text).errors[0]


@pytest.mark.parametrize("line", ["REM something", ""])
def test_rem_and_blank_lines_in_a_fragment_are_read_as_nothing(line):
    # shelxl accepts them (probe_frag_lines.py); insfile skips the block, so the model is the same
    base = RES.replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\nCf1 1 0.2 0.3 0.4 11.0 0.03\n"
                       "Cf2 1 0.25 0.35 0.45 11.0 0.03\nFEND\nCO1 3 ")
    text = RES.replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\nCf1 1 0.2 0.3 0.4 11.0 0.03\n"
                       + line + "\nCf2 1 0.25 0.35 0.45 11.0 0.03\nFEND\nCO1 3 ")
    assert verdict(text).errors == [] and verdict(text).warnings == [], verdict(text)

    def model(t):
        return [(a.label, [c.written for c in a.site]) for a in insfile.read(t).atoms]
    assert model(text) == model(base)


@pytest.mark.parametrize("include", ["+extra.ins", "++extra.ins"])
def test_include_inside_a_fragment_is_refused_too(include):
    # the include is not an instruction; takanawa does not read include files, in or out
    text = RES.replace("CO1 3 ", "FRAG 17\n" + include + "\nFEND\nCO1 3 ")
    assert [e for e in verdict(text).errors if "include files" in e], verdict(text)


def test_defs_inside_a_fragment_does_not_reach_a_restraint_outside():
    text = RES.replace("CO1 3 ", "FRAG 17\nDEFS 0.04\nFEND\nCO1 3 ").replace(
        "HKLF 4\n", "SIMU CO1 O1\nHKLF 4\n")
    errors = verdict(text).errors
    assert not [e for e in errors if "DEFS with" in e], errors


def test_hkl_inside_a_fragment_does_not_end_the_restraints_read():
    # HKLF inside the block is a line of it (insfile): the DFIX after it is read
    text = RES.replace("CO1 3 ", "FRAG 17\nHKLF 4\nFEND\nCO1 3 ")
    head, tail = text.rsplit("HKLF 4", 1)
    text = head + "DFIX 1.6 CO1 O1\nHKLF 4" + tail
    from takanawa.shelx import restraints
    keywords = [i.keyword for i in restraints.read_instructions(insfile.read(text))]
    assert "DFIX" in keywords, keywords


def test_fragment_without_fend_runs_to_hkl_and_is_refused():
    # no FEND: the block runs on to HKLF, which is then a line of the block (shelxl stops there)
    text = RES.replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\nCf1 1 0.2 0.3 0.4 11.0 0.03\nCO1 3 ")
    assert any(FRAG_REFUSAL in e for e in verdict(text).errors), verdict(text)


def test_fragment_atoms_alone_are_not_refused():
    # a FRAG with atoms only, and an atom there with the name of an atom outside (shelxl accepts
    # both): nothing is read from the block
    text = RES.replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\nCf1 1 0.2 0.3 0.4 11.0 0.03\n"
                       "CO1 1 0.2 0.3 0.4 11.0 0.03\nFEND\nCO1 3 ")
    assert [e for e in verdict(text).errors if FRAG_REFUSAL in e] == []


def test_the_same_instructions_outside_a_fragment_are_not_refused_by_the_fragment_rule():
    for line in FRAG_LINES:
        if line.startswith(("HKLF", "FRAG")):
            continue
        text = RES.replace("CO1 3 ", "FRAG 17 1 1 1 90 90 90\nCf1 1 0.2 0.3 0.4 11.0 0.03\nFEND\n"
                           + line + "\nCO1 3 ")
        assert [e for e in verdict(text).errors if FRAG_REFUSAL in e] == [], line


@pytest.mark.parametrize("fragment", ["AFIX 0 0 11", "AFIX 0 0 ignored", "AFIX 7"])
def test_outer_afix_zero_sof_is_refused_whatever_a_fragment_holds(fragment):
    text = RES.replace("CO1 3 ", "AFIX 0 0 -0.5\nFRAG 17\n" + fragment + "\nFEND\nCO1 3 ")
    errors = verdict(text).errors
    assert [e for e in errors if FRAG_REFUSAL not in e] == [afix_zero_refusal(text, "AFIX 0 0 -0.5")]
    assert len([e for e in errors if FRAG_REFUSAL in e]) == 1


# R15: the negative occupancies the check finds are those the model gives the scatterers
# (build), for each coding, PART and AFIX group override; the other fv atoms are fixed here
FIXED_OTHERS = RES.replace("-21.0 0.05", "11.0 0.05").replace("21.0 0.05", "11.0 0.05")
R15_CASES = {
    "fixed negative": (FIXED_OTHERS.replace("CO1 3 0.2 0.3 0.4 11.0", "CO1 3 0.2 0.3 0.4 -0.5"),
                       {"Co1"}),
    "free variable 15": (FIXED_OTHERS.replace("CO1 3 0.2 0.3 0.4 11.0", "CO1 3 0.2 0.3 0.4 15.0"),
                         {"Co1"}),
    "fv minus 1 with FVAR 1.2": (FIXED_OTHERS.replace("FVAR 1.0 0.7", "FVAR 1.0 1.2")
                                 .replace("CO1 3 0.2 0.3 0.4 11.0", "CO1 3 0.2 0.3 0.4 -21"),
                                 {"Co1"}),
    "exactly zero": (FIXED_OTHERS.replace("CO1 3 0.2 0.3 0.4 11.0", "CO1 3 0.2 0.3 0.4 10"),
                     set()),
    "positive PART over a negative sof": (
        FIXED_OTHERS.replace("CO1 3 0.2 0.3 0.4 11.0", "PART 1 11\nCO1 3 0.2 0.3 0.4 -0.5")
        .replace("O1 4 ", "PART 0\nO1 4 "), set()),
    "negative PART": (
        FIXED_OTHERS.replace("FVAR 1.0 0.7", "FVAR 1.0 1.2")
        .replace("CO1 3 0.2 0.3 0.4 11.0", "PART 1 -21\nCO1 3 0.2 0.3 0.4 11.0")
        .replace("O1 4 ", "PART 0\nO1 4 "), {"Co1^a"}),
    "negative AFIX 1 group": (
        FIXED_OTHERS.replace("CO1 3 ", "AFIX 1 0 -0.5\nCO1 3 ").replace("O1 4 ", "AFIX 0\nO1 4 "),
        {"Co1"}),
    "negative AFIX 7 group": (RES.replace("AFIX 7", "AFIX 7 0 -0.5"), {"H1A", "H1B"}),
    "AFIX 0 sof 11 over a negative own sof": (
        FIXED_OTHERS.replace("CO1 3 0.2 0.3 0.4 11.0", "AFIX 0 0 11\nCO1 3 0.2 0.3 0.4 -0.5")
        .replace("O1 4 ", "AFIX 0\nO1 4 "), {"Co1"}),
    "AFIX 0 sof -0.5 over an own 11": (FIXED_OTHERS.replace("CO1 3 ", "AFIX 0 0 -0.5\nCO1 3 "),
                                       set()),
}


@pytest.mark.parametrize("name", list(R15_CASES))
def test_the_negative_occupancies_the_check_finds_are_those_the_model_gives(name):
    text, expected = R15_CASES[name]
    model = shelx_build.build(text)
    given = {insfile.display_name(atom)
             for atom, sc in zip(model.ins.atoms, model.xray_structure.scatterers())
             if sc.occupancy < 0}
    found = {e.split("FOR ATOM ")[1].split(":")[0]
             for e in policy.check(insfile.read(text)).errors
             if e.startswith("NEGATIVE OCCUPANCY")}
    assert given == found and found == expected, (given, found)


def test_a_negative_group_sof_on_a_ch3_stops_each_of_its_hydrogen_atoms():
    # shelxl stops for AFIX 137 0 -0.5 (the probe's occupancy_afix_group_negative); the CH3 is
    # not built here, as its pivot is an O atom (smtbx has no ideal bond length to O)
    errors = verdict(ch3_with_coordinates("137 0 -0.5")).errors
    assert {e.split("FOR ATOM ")[1].split(":")[0] for e in errors
            if e.startswith("NEGATIVE OCCUPANCY")} == {"H1A", "H1B", "H1C"}, errors


def test_defs_for_native_distances_is_accepted_but_other_effects_stay_guarded():
    assert verdict(with_line('DEFS .03 .2 .005 .06\nDFIX 1.6 O1 O2')).errors == []
    assert any('DEFS maxsof' in e for e in verdict(with_line('DEFS .02 .1 .01 .04 .4')).errors)
    assert not verdict(with_line('DEFS .03\nSADI O1 O2 O3 O4')).errors
    assert not verdict(with_line('DEFS .03 .2\nCHIV O1')).errors


def test_bond_is_not_reported_as_unsupported_output():
    v = verdict(with_line("BOND"))
    assert v.errors == [] and v.warnings == []


def test_partly_fixed_coordinate_refuses_unverified_combinations():
    text = ('TITL fixed\nCELL .71073 14 15 16 90 90 90\n'
            'ZERR 2 .001 .001 .001 0 0 0\nLATT 1\nSFAC C\nUNIT 2\n'
            'FVAR 1 .7\nC1 1 10.1 .2 .3 11 .03\n'
            'C2 1 .2 .3 .4 11 .03\nHKLF 4\nEND\n')
    assert not verdict(text).errors
    coded_u = text.replace('11 .03', '11 21.0', 1)
    assert any('coded U' in e and 'C1' in e and 'x' in e for e in verdict(coded_u).errors)
    unverified = text.replace('HKLF 4', 'FLAT C1 C2\nHKLF 4')
    assert any('FLAT' in e and 'C1' in e and 'x' in e for e in verdict(unverified).errors)


def _partly_fixed(atoms=None, instructions='', header='', sfac='C', fvar='FVAR 1 .7'):
    """A file whose first atom has x fixed (10.1) and y, z refined; `atoms` are the lines
    after it (the default is a second atom with plain coordinates)."""
    atoms = ['C2 1 .2 .3 .4 11 .03'] if atoms is None else atoms
    return ('TITL fixed\nCELL .71073 14 15 16 90 90 90\nZERR 2 .001 .001 .001 0 0 0\n'
            'LATT 1\nSFAC %s\nUNIT %s\nL.S. 1\n%s\n%sC1 1 10.1 .2 .3 11 .03\n%s\n%sHKLF 4\nEND\n'
            % (sfac, ' '.join('2' for _ in sfac.split()), fvar, header, '\n'.join(atoms),
               instructions))


def _refused(text, *words):
    """The errors of the file, which must include one that has all `words`."""
    errors = verdict(text).errors
    assert any(all(w in e for w in words) for e in errors), (words, errors)


def test_partly_fixed_forms_that_were_compared_are_accepted():
    assert not verdict(_partly_fixed()).errors
    for instructions in ('DFIX 1.45 .02 C1 C2\n', 'SADI .02 C1 C2 C3 C4\n',
                         'DELU .01 C1 C2\n', 'RIGU .01 C1 C2\n', 'EADP C1 C2\n'):
        text = _partly_fixed(['C2 1 .2 .3 .4 11 .03', 'C3 1 .3 .3 .4 11 .03',
                              'C4 1 .4 .3 .4 11 .03'], instructions)
        assert not verdict(text).errors, (instructions, verdict(text).errors)
    # the atom alone in PART 1 with the occupancy 21
    part = _partly_fixed().replace('C1 1 10.1 .2 .3 11 .03', 'PART 1\nC1 1 10.1 .2 .3 21 .03\nPART 0')
    assert not verdict(part).errors, verdict(part).errors
    # riding hydrogen atoms typed after the atom: AFIX 13, 23 and 43 with the coordinates
    for mn, hydrogens in ((13, 1), (23, 2), (43, 1)):
        lines = ['AFIX %d' % mn] + ['H%d 2 .%d .3 .4 11 -1.2' % (i, i) for i in range(1, hydrogens + 1)]
        text = _partly_fixed(['C2 1 .2 .3 .4 11 .03'], sfac='C H').replace(
            'C1 1 10.1 .2 .3 11 .03\n', 'C1 1 10.1 .2 .3 11 .03\n' + '\n'.join(lines) + '\nAFIX 0\n')
        assert not verdict(text).errors, (mn, verdict(text).errors)


def test_partly_fixed_coordinate_written_with_m_minus_1_is_refused():
    """m = -1 has no documented meaning (spec I-3); main refused it as partly fixed and no
    comparison with SHELXL covers it: it is not read as a fixed 0 with a written value of -9.7."""
    text = _partly_fixed().replace('C1 1 10.1 .2 .3', 'C1 1 -9.7 .2 .3')
    _refused(text, 'm = -1', 'C1')
    _refused(_partly_fixed().replace('C1 1 10.1 .2 .3', 'C1 1 .1 -9.8 .3'), 'm = -1', 'C1')
    # with all three fields fixed it is not a partly fixed atom (the behaviour of main)
    fixed = _partly_fixed().replace('C1 1 10.1 .2 .3', 'C1 1 -9.7 10.2 10.3')
    assert not any('m = -1' in e for e in verdict(fixed).errors)


def test_partly_fixed_coordinate_with_exyz_of_other_atoms_is_refused():
    group = ['C2 1 .2 .3 .4 11 .03', 'C3 1 .3 .3 .4 11 .03', 'C4 1 .4 .3 .4 11 .03']
    assert not verdict(_partly_fixed(group, 'EXYZ C3 C4\nEADP C3 C4\n').replace(
        'C1 1 10.1 .2 .3', 'C1 1 .1 .2 .3')).errors
    _refused(_partly_fixed(group, 'EXYZ C3 C4\n'), 'EXYZ', 'C1')
    # the EXYZ with the atom itself is refused as before, too
    assert verdict(_partly_fixed(group, 'EXYZ C1 C3\n')).errors


def test_partly_fixed_coordinate_with_distance_restraint_target_that_is_not_plain_is_refused():
    for instruction in ('DFIX 21.45 .02 C1 C2', 'DFIX -1.45 .02 C1 C2', 'DFIX 1.45 C1 C2',
                        'DFIX 0 .02 C1 C2', 'DELU .01 .02 C1 C2', 'RIGU C1 C2', 'SADI C1 C2 C3 C4'):
        group = ['C2 1 .2 .3 .4 11 .03', 'C3 1 .3 .3 .4 11 .03', 'C4 1 .4 .3 .4 11 .03']
        text = _partly_fixed(group, instruction + '\n')
        _refused(text, instruction.split()[0], 'C1')
    assert not verdict(_partly_fixed(instructions='DFIX 14.9 .02 C1 C2\n')).errors


def test_partly_fixed_restraint_or_eadp_that_leaves_the_atom_out_is_refused():
    """A restraint line or an EADP line of other atoms only was not compared with the atom fixed
    (decision C, step 22c review): refused; the same instruction naming the atom is accepted."""
    group = ['C2 1 .2 .3 .4 11 .03', 'C3 1 .3 .3 .4 11 .03', 'C4 1 .4 .3 .4 11 .03']
    for instruction in ('DFIX 1.5 .02 C2 C3', 'DELU .01 C2 C3', 'RIGU .01 C2 C3',
                        'SADI .02 C2 C3 C3 C4', 'EADP C2 C3'):
        _refused(_partly_fixed(group, instruction + '\n'), instruction.split()[0], 'C1')
    assert not verdict(_partly_fixed(group, 'DFIX 1.5 .02 C1 C3\n')).errors
    assert not verdict(_partly_fixed(group, 'EADP C1 C3\n')).errors


def test_partly_fixed_eadp_other_than_one_pair_is_refused():
    """EADP C1 C2 was compared (decision C, step 22c review): a group of three, or a second EADP
    line with the atom, is refused."""
    group = ['C2 1 .2 .3 .4 11 .03', 'C3 1 .3 .3 .4 11 .03', 'C4 1 .4 .3 .4 11 .03']
    _refused(_partly_fixed(group, 'EADP C1 C3 C4\n'), 'EADP with 3 atoms', 'C1')
    _refused(_partly_fixed(group, 'EADP C1 C3\nEADP C1 C4\n'), 'more than one EADP line', 'C1')


def test_partly_fixed_eadp_of_a_class_takes_no_written_number():
    """On a line with a class shelxl uses no residue number written on a name: `EADP_LIG C1_1 C2_1` is the C1 and C2 of
    every residue of the class, two groups, and not the one pair that was compared."""
    one = ['C2 1 .2 .3 .4 11 .03', 'RESI 0']
    two = ['C2 1 .2 .3 .4 11 .03', 'RESI 2 LIG', 'C1 1 .5 .3 .4 11 .03', 'C2 1 .6 .3 .4 11 .03', 'RESI 0']
    for line in ('EADP_LIG C1_1 C2_1\n', 'EADP_* C1 C2\n'):
        _refused(_partly_fixed(two, line, header='RESI 1 LIG\n'), 'EADP with 4 atoms', 'C1')
        assert not verdict(_partly_fixed(one, line, header='RESI 1 LIG\n')).errors, line


def test_partly_fixed_dfix_with_a_d_exponent():
    """The reader refuses a D or E exponent before policy sees it (test_insfile), so the file is an
    InsError.  Should the exponent reach the DFIX target, policy reads it as 1.45 (D as E), as
    insfile does, and does not stop with a float error."""
    with pytest.raises(insfile.InsError, match="D/E exponent '1.45D0'"):
        insfile.read(_partly_fixed(instructions='DFIX 1.45D0 .02 C1 C2\n'))
    ins = insfile.read(_partly_fixed(instructions='DFIX 1.45 .02 C1 C2\n'))
    ins.by_keyword('DFIX')[0].words[0] = '1.45D0'
    assert not policy.check(ins).errors


@pytest.mark.parametrize('c2,part', [
    ('0.5', ''), ('-21', ''), ('21', ''), ('11', 'PART -1\n'), ('11', 'PART 1\n'),
])
def test_partly_fixed_coordinate_with_occupancy_of_other_atoms_is_refused(c2, part):
    """The compared form is the atom itself in PART 1 with 21; every other atom has PART 0
    and a fixed occupancy."""
    text = _partly_fixed(['%sC2 1 .2 .3 .4 %s .03' % (part, c2)])
    _refused(text, 'C2', 'occupancy or PART')


@pytest.mark.parametrize('c1,part', [
    ('11', 'PART 1'), ('11', 'PART -1'), ('21', 'PART 2'), ('31', 'PART 1'), ('20.5', 'PART 1'),
    ('20.5', ''), ('21', ''), ('-21', 'PART 1'), ('0.5', ''), ('-21', ''),
])
def test_partly_fixed_atom_occupancy_other_than_the_compared_form_is_refused(c1, part):
    """PART 1 with 21 is compared; so are the plain occupancy and the special-position one (a
    fixed value).  A free variable without a PART (C1 1 .14 10.0 .125 20.5), a negative PART,
    a refined sof or another free variable are not."""
    text = _partly_fixed(fvar='FVAR 1 .7 .6 .5').replace(
        'C1 1 10.1 .2 .3 11 .03', '%s\nC1 1 10.1 .2 .3 %s .03\nPART 0' % (part, c1))
    _refused(text, 'C1', 'occupancy or PART')
    assert not verdict(_partly_fixed().replace('C1 1 10.1 .2 .3 11', 'C1 1 10.1 .2 .3 10.5')).errors


def test_partly_fixed_coordinate_with_hfix_hydrogen_atoms_is_refused():
    """Only the hydrogen atoms typed with their coordinates after an AFIX were compared."""
    hfix = _partly_fixed(['C2 1 .2 .3 .4 11 .03'], sfac='C H', header='HFIX 23 C1\n')
    _refused(hfix, 'HFIX', 'C1')
    on_other = _partly_fixed(['C2 1 .2 .3 .4 11 .03'], sfac='C H', header='HFIX 23 C2\n')
    _refused(on_other, 'HFIX', 'C1')
    # the same HFIX without the partly fixed coordinate is not a policy error
    assert not verdict(hfix.replace('C1 1 10.1', 'C1 1 .1')).errors


def test_partly_fixed_coordinate_branches_that_were_not_compared_are_refused():
    hydrogens = ['H1 2 .1 .3 .4 11 -1.2', 'H2 2 .2 .3 .4 11 -1.2', 'H3 2 .3 .3 .4 11 -1.2']
    # an AFIX 137 on the atom (a rotating group)
    rotating = _partly_fixed(['C2 1 .2 .3 .4 11 .03'], sfac='C H').replace(
        'C1 1 10.1 .2 .3 11 .03\n', 'C1 1 10.1 .2 .3 11 .03\nAFIX 137\n' + '\n'.join(hydrogens) + '\nAFIX 0\n')
    _refused(rotating, 'AFIX', 'C1')
    # an AFIX on another atom
    other = _partly_fixed(['C2 1 .2 .3 .4 11 .03', 'AFIX 23', 'H1 2 .1 .3 .4 11 -1.2',
                           'H2 2 .2 .3 .4 11 -1.2', 'AFIX 0'], sfac='C H')
    _refused(other, 'AFIX', 'C1')
    # two atoms with partly fixed coordinates
    two = _partly_fixed(['C2 1 .2 10.3 .4 11 .03'])
    _refused(two, 'multiple atoms', 'C1')
    # two restraint lines, and a restraint that was not compared
    group = ['C2 1 .2 .3 .4 11 .03', 'C3 1 .3 .3 .4 11 .03']
    _refused(_partly_fixed(group, 'DFIX 1.45 .02 C1 C2\nDFIX 1.5 .02 C2 C3\n'), 'DFIX', 'C1')
    _refused(_partly_fixed(group, 'FLAT C1 C2\n'), 'FLAT', 'C1')
    # two of the compared forms together
    part = _partly_fixed().replace('C1 1 10.1 .2 .3 11 .03', 'PART 1\nC1 1 10.1 .2 .3 21 .03\nPART 0')
    both = part.replace('HKLF 4', 'DFIX 1.45 .02 C1 C2\nHKLF 4')
    _refused(both, 'combined constraints', 'C1')
    eadp = _partly_fixed(instructions='DFIX 1.45 .02 C1 C2\nEADP C1 C2\n')
    _refused(eadp, 'combined constraints', 'C1')


def test_extinction_rejects_unverified_combinations():
    base = RES.replace("L.S. 0", "L.S. 5")
    for extra in ("FMAP 3",):
        errors = verdict(base.replace("FVAR 1.0", "EXTI .1\n" + extra + "\nFVAR 1.0")).errors
        assert any("EXTI with" in error and extra.split()[0] in error for error in errors)
    # (SUMP, SAME and EXYZ with HKLF 4 data were compared: tests/shelxl/test_sponge_combinations.py, C; CGLS: docs/findings/cgls.md)
    for extra in ("SUMP 1 .01 1 2", "EXYZ CO1 O1", "SAME CO1 O1", "CGLS 5"):
        errors = verdict(base.replace("FVAR 1.0", "EXTI .1\n" + extra + "\nFVAR 1.0")).errors
        assert not any("EXTI with" in error and extra.split()[0] in error for error in errors), extra


def test_extinction_accepts_zero_cycles():
    """L.S. 0 with EXTI (compared with shelxl for centrosymmetric and non-centrosymmetric
    inputs, docs/findings/exti.md): the scale of the one least-squares pass carries the
    multipliers m.  The other refusals of the test structure (its free variable, its AFIX)
    stay."""
    ins = RES.replace("FVAR 1.0 0.7", "EXTI .1\nFVAR 0.8 0.7").replace("L.S. 4", "L.S. 0")
    assert not any("L.S. 0" in error for error in verdict(ins).errors)


def test_extinction_at_zero_cycles_refuses_an_osf_that_shelxl_estimates():
    """FVAR 1.0 at L.S. 0, exactly or in single precision (1.00000001): shelxl estimates the osf,
    takanawa does not (I-25), and the statistics differ more with EXTI than without
    (docs/findings/exti.md).  FVAR 0.8 is accepted."""
    for first in ("1.0", "1", "1.00000001", "0", "-0.5"):
        ins = RES.replace("FVAR 1.0 0.7", "EXTI .1\nFVAR %s 0.7" % first).replace("L.S. 4", "L.S. 0")
        errors = verdict(ins).errors
        assert any("EXTI with L.S. 0" in error for error in errors), (first, errors)
    ins = RES.replace("FVAR 1.0 0.7", "EXTI .1\nFVAR 0.8 0.7").replace("L.S. 4", "L.S. 0")
    assert not any("L.S. 0" in error for error in verdict(ins).errors)
    ins = RES.replace("FVAR 1.0 0.7", "FVAR 1.0 0.7").replace("L.S. 4", "L.S. 0")
    assert not any("EXTI" in error for error in verdict(ins).errors)


def test_extinction_accepts_noncentrosymmetric_latt():
    """EXTI with a negative LATT (polar and non-polar space groups; the origin of a polar group
    is fixed as without EXTI, I-9)."""
    for latt in ("-1", "-7"):
        ins = RES.replace("FVAR 1.0 0.7", "EXTI .1\nFVAR 1.0 0.7").replace("LATT -1", "LATT " + latt)
        assert not any("LATT" in error for error in verdict(ins).errors)


def test_extinction_takes_the_hfix_of_the_plain_path_with_hklf4_data():
    """EXTI with HKLF 4 data takes every HFIX that the plain path takes (docs/findings/sponge-combinations.md, C; the forms with HKLF 5
    data are those of test_hklf5_reading.py)."""
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    for line in ('HFIX 23 C1', 'HFIX 33 C1', 'HFIX 43 C1', 'HFIX 137 C1', 'HFIX 147 C1', 'HFIX 163 C1', 'HFIX 83 C1', 'HFIX 93 C1',
                 'HFIX 43 C1 C2'):
        assert not any('EXTI with HFIX' in e for e in verdict(base.replace('FVAR 1.0', line + '\nFVAR 1.0')).errors), line


def test_extinction_takes_an_fmap_with_the_axis_and_nl_with_hklf4_data():
    """`FMAP 2 53` (deposits write it): the grid is set automatically, as without EXTI (docs/findings/sponge-combinations.md, C); FMAP 3
    stays refused."""
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    assert not any('EXTI with FMAP' in e for e in verdict(base.replace('FVAR 1.0', 'FMAP 2 53\nFVAR 1.0')).errors)
    assert any('EXTI with FMAP 3' in e for e in verdict(base.replace('FVAR 1.0', 'FMAP 3\nFVAR 1.0')).errors)


def test_extinction_accepts_hfix_13():
    """HFIX 13 with EXTI (step 27b, docs/findings/exti.md: five deposits with AFIX 13 groups).  Its
    pairs with 33, 147 and 163 stay refused (test_swat.py, which has a structure that HFIX can
    build on)."""
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    alone = base.replace('FVAR 1.0', 'HFIX 13 C1\nFVAR 1.0')
    assert not any('HFIX' in e or 'AFIX 13' in e for e in verdict(alone).errors)


def test_extinction_takes_the_afix_of_the_plain_path_with_hklf4_data():
    """AFIX 83 and 93 and the rest with EXTI (step 27b, docs/findings/exti.md: three deposits with hydroxyl groups; the forms of the plain
    path with HKLF 4 data: docs/findings/sponge-combinations.md, C), AFIX 13 with the pairs 33, 83, 147 and 163 too."""
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    for code in ('83', '93', '103', '12', '53'):
        accepted = base.replace('HKLF 4', 'AFIX %s\nAFIX 0\nHKLF 4' % code)
        assert not any('EXTI with AFIX' in e for e in verdict(accepted).errors), code
    ins = base.replace('HKLF 4', 'AFIX 13\nAFIX 0\nAFIX 33\nAFIX 0\nHKLF 4')
    assert not any('EXTI with AFIX 13 and' in e for e in verdict(ins).errors)
    ins = base.replace('FVAR 1.0', 'HFIX 33 C1\nFVAR 1.0').replace('HKLF 4', 'AFIX 13\nAFIX 0\nHKLF 4')
    assert not any('EXTI with AFIX 13 and' in e for e in verdict(ins).errors)


def test_extinction_with_hklf5_data_keeps_the_forms_that_were_compared():
    """The forms with HKLF 5 data (a compared list: tests/unit/test_hklf5_reading.py has the others) are not those of the plain path."""
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    ins = base.replace('HKLF 4', 'AFIX 13\nAFIX 0\nAFIX 33\nAFIX 0\nHKLF 5')
    assert any('EXTI with AFIX 13 and AFIX/HFIX 33/83/147/163' in e for e in verdict(ins).errors)


def test_extinction_rejects_partly_fixed_anisotropic_u():
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    anisotropic = "CO1 3 0.2 0.3 0.4 11.0 %s 0.02 0.02 0.001 0.001 0.001"
    for first in ("10.02", "-10"):
        ins = base.replace("CO1 3 0.2 0.3 0.4 11.0 0.02", anisotropic % first)
        assert any('EXTI with a partly fixed anisotropic U' in e for e in verdict(ins).errors)
    free = base.replace("CO1 3 0.2 0.3 0.4 11.0 0.02", anisotropic % "0.02")
    assert not any('partly fixed' in e for e in verdict(free).errors)


def test_extinction_rejects_partly_fixed_coordinates():
    """The least squares keeps a linear transform for the coordinates of an atom that are partly
    fixed (step 22c); the .lst parameter row and su of EXTI come from the plain normal matrix,
    so the pair is refused as the partly fixed U is."""
    base = RES.replace('L.S. 0', 'L.S. 5').replace('FVAR 1.0', 'EXTI .1\nFVAR 1.0')
    fixed = base.replace("CO1 3 0.2 0.3 0.4 11.0 0.02", "CO1 3 10.2 0.3 0.4 11.0 0.02")
    assert any('EXTI with partly fixed coordinates' in e and 'CO1' in e
               for e in verdict(fixed).errors)
    assert not any('partly fixed' in e for e in verdict(base).errors)


@pytest.mark.parametrize('merg', [0, 1, 3, 4])
def test_every_merg_of_shelxl_is_taken_without_a_warning(merg):
    v = verdict(with_line('MERG %d' % merg))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize('merg', [0, 1, 4])
def test_merg_zero_one_and_four_with_twin_or_abin_are_refused(merg):
    for extra, name in (("TWIN\nBASF 0.3", "TWIN"), ("ABIN", "ABIN")):
        errors = verdict(with_line("MERG %d\n%s" % (merg, extra))).errors
        assert any(e.startswith("takanawa does not support MERG %d together with %s" % (merg, name)) for e in errors), errors


@pytest.mark.parametrize("line", ["OMIT 1.5 0 0", "OMIT 0 2.5 0", "OMIT 0 0 -0.5"])
def test_omit_hkl_that_are_not_integers_are_refused(line):
    """insfile truncates h k l to integers; shelxl reads them differently, so they are refused."""
    assert len(verdict(with_line(line)).errors) == 1


@pytest.mark.parametrize("line", ["OMIT 1 0 0", "OMIT -3 0 0", "OMIT 1.0 0 0", "OMIT 0 0 0"])
def test_omit_integer_hkl_is_fine(line):
    assert verdict(with_line(line)).errors == []


@pytest.mark.parametrize("hklf, refused", [
    ("HKLF 4 0", True),                               # s = 0: ZeroDivisionError before
    ("HKLF 4 -1", True),                              # s < 0: an error inside smtbx before
    ("HKLF 4 .5", False),
    ("HKLF 4 2", False),
])
def test_hklf_scale_must_be_positive(hklf, refused):
    v = verdict(RES.replace("HKLF 4", hklf))
    assert bool(v.errors) == refused, v
    if refused:
        assert v.errors == ["takanawa does not support HKLF with s <= 0"]


def test_merg_2_is_not_warned():
    assert verdict(with_line("MERG 2")).warnings == []


@pytest.mark.parametrize("line", ["WGHT 0.1 0 2", "WGHT 0.1 0 -2", "WGHT 0.1 0 0 50", "WGHT 0.1 0 0 0 50", "WGHT 0.1 0 0 0 0 0.9"])
def test_every_number_of_wght_is_taken(line):
    v = verdict(with_line(line))
    assert v.errors == [] and v.warnings == [], v


@pytest.mark.parametrize("extra", ["EXTI 0.01", "SWAT 0.3 2"])
def test_a_correction_takes_a_u_tied_to_a_free_variable_and_fmap_minus_2(extra):
    text = with_line(extra + "\nFMAP -2").replace("FVAR 1.0 0.7", "FVAR 1.1 0.7 0.03").replace("0.4 11.0 0.02", "0.4 11.0 31.0")
    assert "31.0" in text
    errors = verdict(text).errors
    assert not [e for e in errors if "EXTI" in e or "SWAT" in e], errors
