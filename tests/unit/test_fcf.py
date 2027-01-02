"""The .fcf writer (fcf.py): the operators and their order, the representative of a
class, the phase, and the layout of the header and rows.  The expected text is
the layout of shelxl's files, written out from them (no shelxl output here; see
docs/findings/fcf.md)."""

import pytest
from cctbx import sgtbx

from takanawa import fcf
from takanawa.shelx import build, insfile


def test_operators_of_p21c_as_shelxl_lists_them():
    ops = fcf.generate_operators(["-X,0.5+Y,0.5-Z"], 1)
    assert [fcf.format_operator(op) for op in ops] == [
        "x, y, z", "-x, y+1/2, -z+1/2", "-x, -y, -z", "x, -y-1/2, z-1/2"]


def test_centring_is_outermost_and_the_inversion_follows():
    ops = fcf.generate_operators(["-Y,X-Y,Z", "-X+Y,-X,Z"], 3)
    text = [fcf.format_operator(op) for op in ops]
    assert text[:4] == ["x, y, z", "-y, x-y, z", "-x+y, -x, z", "x+2/3, y+1/3, z+1/3"]
    assert text[9] == "-x, -y, -z"
    assert len(text) == 18


def test_symmetry_text_round_trips():
    for text in ["-x+1/2, -y, z+1/2", "x-y, x, -z", "-x+y+2/3, -x+1/3, z+1/3",
                 "x, -y-1/2, z-1/2"]:
        assert fcf.format_operator(fcf.parse_operator(text)) == text


def test_representative_is_the_largest_l_k_h():
    sg = sgtbx.space_group_info("P 1 21/c 1").group()
    assert fcf.representative((-1, 0, 0), sg, friedel=False) == (1, 0, 0)
    assert fcf.representative((0, 2, -3), sg, friedel=True) == (0, 2, 3)


def test_phase_is_in_0_360_and_zero_for_positive_real():
    assert fcf.phase_degrees(complex(-5.0, -1e-12)) == pytest.approx(180.0)
    assert fcf.phase_degrees(complex(1.0, -1e-14)) == 0.0
    assert fcf.phase_degrees(complex(0.0, -1.0)) == pytest.approx(270.0)


def test_list_6_header_and_row_layout():
    doc = fcf.Document(
        name="x", title="x in P1", list_code=6, f_calc_max=12.5, f000=8.0, d_high=0.8,
        symmetry=["x, y, z"], cell=(10.0, 11.0, 12.0, 90.0, 100.0, 90.0),
        reflections=[fcf.Reflection(hkl=(1, 0, 0), f_sq_meas=3607.17, f_sq_sigma=122.15,
                                    f_calc=59.9, phase=0.0)])
    lines = fcf.write(doc).split("\n")
    assert lines[:3] == ["#", "# h,k,l, Fo-squared, sigma(Fo-squared), Fc and phi(calc)", "#"]
    assert "_shelx_refln_list_code          6" in lines
    assert "_shelx_title ' x in P1'" in lines
    assert "_cell_angle_beta  100.000" in lines
    assert "1 0 0 3607.17 122.15 59.90 0.0" in lines
    assert lines[-2] == " " and lines[-1] == ""


def test_list_4_row_columns():
    doc = fcf.Document(
        name="x", title="x", list_code=4, f_calc_max=1.0, f000=1.0, d_high=1.0,
        symmetry=["x, y, z"],
        reflections=[fcf.Reflection(hkl=(0, -2, -12), f_sq_calc=16.18, f_sq_meas=16.91,
                                    f_sq_sigma=1.84)])
    lines = fcf.write(doc).split("\n")
    assert "_shelx_F_squared_multiplier     1.000" in lines
    assert "   0  -2 -12         16.18         16.91         1.84 o" in lines
    assert lines[-2] == " " * 48


def test_list_1_has_one_line_of_words_and_numbers_and_no_header():
    # docs/findings/reflections-weights-0-6.md: Fo, not Fo^2, and 0.00 for a negative Fo'^2
    doc = fcf.Document(
        name="x", title="x", list_code=1, f_calc_max=1.0, f000=1.0, d_high=1.0, symmetry=["x, y, z"],
        reflections=[fcf.Reflection(hkl=(1, 0, 0), f_sq_meas=3607.17, f_sq_sigma=1.0, f_calc=59.9, phase=0.0),
                     fcf.Reflection(hkl=(-1, 4, 14), f_sq_meas=-3.5, f_sq_sigma=1.0, f_calc=0.97, phase=180.0)])
    assert fcf.write(doc) == ("index 1 0 0 fobs 60.06 fcalc 59.90 0.0\n"
                              "index -1 4 14 fobs 0.00 fcalc 0.97 180.0\n")


UNIT_TEXT = """TITL unit
CELL 0.71073 8.0 9.0 10.0 90 100 90
ZERR 1 0.001 0.001 0.001 0 0.01 0
LATT 1
SFAC %s
UNIT %s
L.S. 0
C1 1 0.13 0.21 0.37 11.0 0.05
HKLF 4
END
"""


def test_f000_from_unit_is_the_electrons_of_the_unit_contents():
    # shelxl's F(000) is the UNIT contents in SFAC order times the electrons (C 6, N 7)
    ins = insfile.read(UNIT_TEXT % ("C N", "1 3"))
    assert fcf.f000_from_unit(ins) == pytest.approx(27.0)
    ins = insfile.read(UNIT_TEXT % ("CO", "4"))           # the label CO is cobalt
    assert fcf.f000_from_unit(ins) == pytest.approx(108.0)


def test_f000_from_unit_needs_one_number_per_sfac_entry():
    # shelxl stops in the reading for these (docs/findings/unit.md)
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        insfile.read(UNIT_TEXT % ("C N", "2"))
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        insfile.read(UNIT_TEXT % ("C", "2 2"))
    with pytest.raises(insfile.ShelxError, match="^UNIT MISSING$"):
        insfile.read(UNIT_TEXT.replace("UNIT %s\n", "") % "C")
    # the function gives None for such a list all the same
    assert fcf.f000_from_unit(insfile.InsFile(records=[], sfac=["C", "N"], unit=[2.0])) is None


def test_f000_from_atoms_counts_a_special_site_once():
    # a carbon on the inversion centre of P -1 is one atom in the cell: 6 electrons
    text = UNIT_TEXT.replace("C1 1 0.13 0.21 0.37", "C1 1 0.0 0.0 0.0") % ("C", "1")
    model = build.build(text)
    ins = insfile.read(text)
    assert fcf.f000_from_atoms(ins, model.xray_structure) == pytest.approx(6.0)
    # sof 0.5 on the same site is a share of the general position: sof x Z = 1 atom
    half = text.replace("11.0 0.05", "10.5 0.05")
    assert fcf.f000_from_atoms(insfile.read(half),
                               build.build(half).xray_structure) == pytest.approx(6.0)


def test_deuterium_and_tritium_count_as_hydrogen():
    # cctbx's table has no D or T: both have one electron, as H (review P4)
    assert fcf.atomic_number("D") == 1 and fcf.atomic_number("T") == 1
    assert fcf.atomic_number("CO") == 27
    ins = insfile.read(UNIT_TEXT % ("C D T", "1 2 3"))
    assert fcf.f000_from_unit(ins) == pytest.approx(6.0 + 2.0 + 3.0)


def test_symm_with_a_leading_point_five_reads_the_translation():
    # SHELXL writes one half as .5 as well as 0.5: the translation is not lost (review P5)
    assert fcf.format_operator(fcf.parse_operator(".5+X, -Y, 0.5-Z")) == "x+1/2, -y, -z+1/2"
    assert fcf.format_operator(fcf.parse_operator("-X,0.5+Y,0.5-Z")) == "-x, y+1/2, -z+1/2"
    assert fcf.format_operator(fcf.parse_operator("1/2+X,-Y,1/2-Z")) == "x+1/2, -y, -z+1/2"


def test_the_squared_amplitudes_are_the_bits_of_those_made_one_by_one():
    """The array abs() of a complex array can differ from the abs() of one number in the last bit; the hypot of the real and
    imaginary parts does not; abs(F) ** 2 of one number takes the libm's pow, and so does float_power."""
    import numpy as np
    z = np.random.default_rng(0).normal(size=20000) * 300 + 1j * np.random.default_rng(1).normal(size=20000) * 300
    amplitude = np.array([abs(v) for v in z])
    assert np.array_equal(np.hypot(z.real, z.imag), amplitude)
    expected = np.array([float(abs(v) ** 2) for v in z])
    assert np.array_equal(fcf.squared_amplitudes(z), expected)
    assert fcf.squared_amplitudes([]).shape == (0,)
