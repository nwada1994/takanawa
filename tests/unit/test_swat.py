"""SWAT (step 27b, docs/findings/swat.md): the multiplier, its derivatives, the objective, the rows
of the normal equations, the accepted forms and the output lines.  Nothing here needs shelxl."""

import numpy as np
import pytest
from cctbx import uctbx
from cctbx.array_family import flex

from takanawa import listing, swat
from takanawa.normal_eqns import swat_gradient
from takanawa.shelx import build, insfile, policy

CELL = uctbx.unit_cell((14, 15, 16, 90, 90, 90))
OBLIQUE = uctbx.unit_cell((11, 12.5, 17, 90, 103, 90))
INDICES = [(1, 0, 0), (0, 1, 1), (2, -1, 3), (-1, 2, 0), (0, 0, 1), (5, 4, 7)]


@pytest.mark.parametrize("cell", [CELL, OBLIQUE])
def test_s_squared_is_the_quarter_of_d_star_squared(cell):
    expected = [cell.d_star_sq(h) / 4 for h in INDICES]
    assert swat.s_squared(cell, INDICES, False) == pytest.approx(expected, rel=1e-13)


def test_the_limit_is_a_spacing_of_6_point_5_angstrom():
    limited = swat.s_squared(CELL, INDICES, True)
    free = swat.s_squared(CELL, INDICES, False)
    long_spacing = free < 1 / (4 * 6.5 ** 2)
    assert long_spacing.sum() >= 2 and not long_spacing.all()
    assert limited[long_spacing] == pytest.approx(1 / (4 * 6.5 ** 2))
    assert limited[~long_spacing] == pytest.approx(free[~long_spacing])
    # (1,0,0) is 14 A, (0,1,1) is 10.9 A, (5,4,7) is 1.7 A
    assert 1 / (2 * np.sqrt(limited[0])) == pytest.approx(6.5)


@pytest.mark.parametrize("clamp", [True, False])
def test_the_derivatives_of_the_multiplier_are_those_of_the_formula(clamp):
    s_sq = swat.s_squared(CELL, INDICES, clamp)
    g, u, step = 0.45, 2.7, 1e-6
    a, d_g, d_u = swat.multipliers(s_sq, g, u)
    assert a == pytest.approx(1 - g * np.exp(-8 * np.pi ** 2 * u * s_sq))
    plus = swat.multipliers(s_sq, g + step, u)[0]
    minus = swat.multipliers(s_sq, g - step, u)[0]
    assert d_g == pytest.approx((plus - minus) / (2 * step), rel=1e-7, abs=1e-9)
    plus = swat.multipliers(s_sq, g, u + step)[0]
    minus = swat.multipliers(s_sq, g, u - step)[0]
    assert d_u == pytest.approx((plus - minus) / (2 * step), rel=1e-6, abs=1e-9)


def test_the_weights_are_shelxls_on_the_corrected_intensity():
    fo, sigma, fc = np.array([50.0, -3.0]), np.array([3.0, 2.0]), np.array([40.0, 10.0])
    scale, a, b = 1.2, 0.05, 2.0
    p = (np.maximum(fo, 0) + 2 * scale * fc) / 3
    expected = 1 / (sigma ** 2 + (a * p) ** 2 + b * scale * p)
    assert swat.weights(fo, sigma, fc, scale, a, b) == pytest.approx(expected)


@pytest.mark.parametrize("words,expected", [
    ([], (0.8, 5.0)), (["0.1"], (0.1, 5.0)), (["0", "2"], (0.0, 2.0)), (["0.3", "2.5"], (0.3, 2.5))])
def test_the_values_a_swat_line_gives(words, expected):
    assert swat.read_words(words) == expected


def test_the_columns_of_the_rows_are_the_derivatives_of_the_corrected_intensity():
    """swat_gradient: A^2 on the atoms' derivatives, 2 A dA/dg |F|^2 and 2 A dA/dU |F|^2 in the
    columns of g and U, against central differences of A^2 |F|^2."""
    s_sq = swat.s_squared(CELL, INDICES, False)
    g, u = 0.4, 2.2
    a, d_g, d_u = swat.multipliers(s_sq, g, u)
    raw = np.array([3000.0, 120.0, 55.0, 800.0, 40.0, 9.0])
    state = (a, d_g, d_u, raw)
    swat_obj = swat.Swat(g, u)

    class Parameter:
        def __init__(self, index):
            self.index = index
    swat_obj.parameters = [Parameter(2), Parameter(3)]
    slopes = np.array([7.0, -3.0, 0.5, 2.0, -1.0, 0.1])      # d|F|^2/d(an atom parameter)
    for row in range(len(INDICES)):
        gradient = swat_gradient(swat_obj, state, row, raw[row], flex.double([slopes[row], 0, 0, 0]))
        step = 1e-6

        def corrected(gg, uu, scale=1.0):
            return swat.multipliers(s_sq[row:row + 1], gg, uu)[0][0] ** 2 * raw[row] * scale
        assert gradient[0] == pytest.approx(a[row] ** 2 * slopes[row], rel=1e-13)
        assert gradient[2] == pytest.approx(
            (corrected(g + step, u) - corrected(g - step, u)) / (2 * step), rel=1e-7, abs=1e-8)
        assert gradient[3] == pytest.approx(
            (corrected(g, u + step) - corrected(g, u - step)) / (2 * step), rel=1e-5, abs=1e-8)


# ------------------------------------------------------------------ the accepted forms

BASE = """TITL t
CELL 0.71073 14 15 16 90 90 90
ZERR 2 .001 .001 .001 0 0 0
LATT 1
SFAC C H
DISP C 0 0 0
UNIT 12 12
L.S. 5
{extra}FVAR {fvar}
C1 1 0.14 0.13 0.12 11 0.025
HKLF 4
END
"""


def verdict(extra="", fvar="0.8", ls=5):
    return policy.check(insfile.read(BASE.format(extra=extra, fvar=fvar).replace("L.S. 5", "L.S. %d" % ls)))


@pytest.mark.parametrize("line", ["SWAT", "SWAT .1", "SWAT 0 2", "SWAT 0.3 2", "SWAT 1 0.5",
                                  "SWAT 0.3 2.5", "SWAT 1.5 2", "SWAT -0.2 2", "SWAT 0.5 0"])
def test_accepted_forms(line):
    assert verdict(line + "\n").errors == []


@pytest.mark.parametrize("line", ["SWAT 0.3 1e-3", "SWAT 1d-1"])
def test_a_number_with_an_exponent_is_not_read(line):
    # shelxl reads 1e-3 as 1: the reader of the .ins does not accept the exponent at all
    with pytest.raises(insfile.InsError):
        verdict(line + "\n")


def test_a_negative_g_of_the_input_is_zero():
    assert swat.read_words(["-0.2", "2"]) == (0.0, 2.0)
    assert swat.read_words(["-0.2"]) == (0.0, swat.DEFAULT_U)


def test_the_g_and_u_that_shelxl_warns_of():
    """g of 1.2 or more (in single precision) and a negative U (docs/findings/swat.md, "The range")."""
    assert [swat.unusual(g, u) for g, u in ((1.19999, 2), (1.2, 2), (1.2, 0), (0.5, 0), (0.5, -0.00001))] \
        == [False, True, True, False, True]


def test_swat_is_no_longer_refused_as_not_yet():
    assert "SWAT" not in policy.NOT_YET


@pytest.mark.parametrize("line,part", [
    ("SWAT 0.3 2 7", "at most 2 numbers"),
    ("SWAT 0 0", "g = 0 with U = 0"),
    ("SWAT -1 0", "g = 0 with U = 0"),
    ("SWAT 0.5 -1", "negative U"),
    ("EXTI 0.1\nSWAT 0.1 2", "EXTI and SWAT may not be used together"),
    ("SWAT 0.1 2\nSWAT 0.2 2", "expected one instruction"),
])
def test_refused_forms(line, part):
    errors = verdict(line + "\n").errors
    assert any(part in e for e in errors), errors


def test_hfix_13_with_extinction_takes_its_pairs_with_33_147_163():
    """HFIX 13 with HFIX 33, 83, 147 or 163 and EXTI (HKLF 4 data: docs/findings/sponge-combinations.md, C)."""
    assert verdict("EXTI .1\nHFIX 13 C1\n").errors == []
    for other in ("HFIX 33 C1", "HFIX 83 C1", "HFIX 147 C1", "HFIX 163 C1"):
        errors = verdict("EXTI .1\nHFIX 13 C1\n" + other + "\n").errors
        assert not any("EXTI with AFIX 13" in e for e in errors), other


# what EXTI takes with HKLF 4 data was compared with SWAT too (docs/findings/swat.md, "Combinations")
@pytest.mark.parametrize("line", ["SUMP 1 0.01 1 2", "EXYZ C1 C1", "CGLS 4", "HFIX 93 C1", "AFIX 93", "HFIX 43 C1 C2",
                                  "AFIX 13\nAFIX 0\nAFIX 147\nAFIX 0", "HFIX 13 C1\nHFIX 147 C1", "HFIX 13 C1\nHFIX 163 C1",
                                  "AFIX 13\nAFIX 0\nAFIX 83\nAFIX 0", "FMAP 2 53"])
def test_the_combinations_that_extinction_takes(line):
    errors = verdict("SWAT 0.3 2\n" + line + "\n", fvar="0.8 0.5").errors
    assert not any("SWAT" in e for e in errors), errors


@pytest.mark.parametrize("line,part", [
    ("XNPD 0.001", "SWAT with XNPD"),
    # g is number 2 and U number 3 of SUMP with one FVAR
    ("SUMP 0.4 0.001 1 2", "SUMP with g or U of SWAT"),
    ("SUMP 1 0.01 1 3", "SUMP with g or U of SWAT"),
])
def test_the_combinations_that_were_not_compared(line, part):
    errors = verdict("SWAT 0.3 2\n" + line + "\n").errors
    assert any(part in e for e in errors), errors


@pytest.mark.parametrize("line", ["DAMP 5 10", "DFIX 1.45 .02 C1 C1", "SIMU 0.04 C1", "DELU .01 C1",
                                  "RIGU .004 C1", "ISOR .1 C1", "SADI .02 C1 C1 C1 C1",
                                  "FLAT .1 C1 C1 C1 C1", "DANG 2.5 .04 C1 C1", "EADP C1", "BOND",
                                  "FMAP 2", "PLAN 20", "AFIX 137", "AFIX 43", "AFIX 23", "HFIX 43 C1",
                                  # the groups and restraints added after the review (step 27b)
                                  "AFIX 13", "AFIX 33", "AFIX 83", "AFIX 147", "AFIX 163",
                                  "HFIX 13 C1", "HFIX 33 C1", "HFIX 83 C1", "HFIX 147 C1",
                                  "HFIX 163 C1", "CHIV 0 .1 C1", "CONN 4 C1", "BIND C1 C1",
                                  "FREE C1 C1", "SIMU .04 C1 C1",
                                  # docs/findings/cif-inputs.md, 2.4: SAME, and AFIX 13 with 33
                                  "SAME C1 C2", "AFIX 13\nAFIX 0\nAFIX 33\nAFIX 0"])
def test_the_combinations_that_were_compared(line):
    errors = [e for e in verdict("SWAT 0.3 2\n" + line + "\n").errors if "SWAT" in e]
    assert errors == []


def test_free_variables_of_the_occupancies_are_accepted():
    """A second FVAR is in no way a reason (the occupancies of the PARTs of a disorder use it: docs/findings/cif-inputs.md, 2.4);
    one that a coordinate or U uses is still refused."""
    assert verdict("SWAT 0.3 2\n", fvar="0.8 0.5").errors == []
    text = BASE.format(extra="SWAT 0.3 2\n", fvar="0.8 0.5").replace("C1 1 0.14 0.13 0.12 11 0.025", "C1 1 0.14 0.13 0.12 21 0.025")
    assert policy.check(insfile.read(text)).errors == []
    coded = BASE.format(extra="SWAT 0.3 2\n", fvar="0.8 0.5").replace("C1 1 0.14 0.13 0.12 11 0.025", "C1 1 0.14 0.13 0.12 11 20.025")
    errors = policy.check(insfile.read(coded)).errors
    assert any("SWAT with free variables" in e for e in errors), errors


def test_l_s_0_with_an_osf_of_one_is_refused():
    errors = verdict("SWAT 0.3 2\n", fvar="1.0", ls=0).errors
    assert any("SWAT with L.S. 0" in e for e in errors), errors
    assert verdict("SWAT 0.3 2\n", fvar="1.2", ls=0).errors == []


# ------------------------------------------------------------------ the output lines

def test_the_parameter_rows_of_the_listing():
    assert listing.swat_parameter(2, 0.23749, 0.01075, -5.817, 1) == \
        "     2     0.23749     0.01075    -5.817   SWAT  1 "
    assert listing.swat_parameter(3, 1.73211, 0.09588, -2.794, 2) == \
        "     3     1.73211     0.09588    -2.794   SWAT  2 "


def test_the_mean_shift_line_names_swat_and_its_number():
    line = listing.shift_mean_max(0.227, 1.730, "SWAT", "2")
    assert line == " Mean shift/esd =   0.227  Maximum =     1.730 for SWAT  2       "
    assert listing.shift_mean_max(0.227, 1.730, "SWAT", "1", clock="01:02:03") == \
        " Mean shift/esd =   0.227  Maximum =     1.730 for SWAT  1         at 01:02:03"


def test_the_final_line():
    assert listing.final_swat(0.22764, 1.69819) == \
        " Final diffuse solvent parameters (SWAT) are   0.22764   1.69819"
    assert listing.final_swat(0.4, 851.41687) == \
        " Final diffuse solvent parameters (SWAT) are   0.40000 851.41687"


def test_the_difference_map_has_a_times_f0_as_fc():
    """fourier.coefficients: w (Fo' - |A F0|) with the phase of A F0; the weight w is that of |A F0|, SHELXL's."""
    from takanawa import fourier
    f0 = np.array([30 + 40j, -12 + 5j, 7 - 24j])
    fo_sq = np.array([2000.0, 90.0, 700.0])
    sigma = np.array([20.0, 5.0, 12.0])
    a = np.array([0.8, 0.95, 1.0])
    plain = fourier.coefficients(fo_sq, sigma, f0)
    scaled = fourier.coefficients(fo_sq, sigma, f0, a)
    amplitude = np.abs(f0)
    expected = fourier.weight(sigma, a * amplitude) * (np.sqrt(fo_sq) - a * amplitude) * f0 / amplitude
    assert scaled == pytest.approx(expected)
    assert fourier.coefficients(fo_sq, sigma, f0, np.ones(3)) == pytest.approx(plain)
    assert not np.allclose(scaled, plain)
    # a negative A (g above 1): the phase is that of A F0
    negative = np.array([-0.2, 0.95, 1.0])
    calculated = np.abs(negative) * amplitude
    signs = np.where(negative < 0, -1, 1)
    expected = fourier.weight(sigma, calculated) * (np.sqrt(fo_sq) - calculated) * signs * f0 / amplitude
    assert fourier.coefficients(fo_sq, sigma, f0, negative) == pytest.approx(expected)


# ------------------------------------------------------------------ special positions, PART

def _model_errors(swat_line, atom_line="C1 1 0.14 0.13 0.12 11 0.025", before=""):
    text = (BASE.format(extra=swat_line + "\n", fvar="0.8")
            .replace("C1 1 0.14 0.13 0.12 11 0.025", before + atom_line))
    return build.build(text).unsupported


def test_an_atom_on_a_special_position_is_not_refused_with_swat():
    """Special positions were compared with SHELXL with SWAT (COD 2243923 in R-3, COD 2023221 in
    C2/c: docs/findings/swat.md), so they are no reason for an error."""
    on_centre = "C1 1 0.0 0.0 0.0 10.5 0.025"
    assert not any("SWAT" in e for e in _model_errors("SWAT 0.3 2", on_centre))


def test_a_negative_part_is_not_refused_with_swat_or_extinction():
    """Compared with SHELXL with SWAT and with EXTI (step 27b, second round: the forms of step 22b,
    a general position and COD 2022795; docs/findings/swat.md and exti.md): no error of its own."""
    for correction in ("SWAT 0.3 2", "EXTI .02", ""):
        errors = _model_errors(correction, before="PART -1\n")
        assert not any("SWAT" in e or "EXTI" in e or "PART" in e for e in errors), (correction, errors)
    assert not any("SWAT" in e for e in _model_errors("SWAT 0.3 2", before="PART 1\n"))
