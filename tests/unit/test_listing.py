"""SHELXL listing lines, in its wording and column layout
(docs/findings/listing.md).  The expected lines are short examples from shelxl
2025/1 output; shelxl's trailing blanks are not reproduced, so they are
compared without them."""

import pytest

from takanawa import listing


@pytest.mark.parametrize("got, expected", [
    (listing.running(1, 8), " Running  1 threads on  8 processors"),
    (listing.running(12, 8), " Running 12 threads on  8 processors"),
    (listing.data(2661, 0, 0.0, 0.0547),
     " Data:    2661 unique,      0 suppressed   R(int) = 0.0000   R(sigma) = 0.0547"),
    (listing.data(37, 0, 0.0502, 0.0127),
     " Data:      37 unique,      0 suppressed   R(int) = 0.0502   R(sigma) = 0.0127"),
    (listing.cycle_wr2(0.0771, 1, 2661, 65, 65),
     " wR2 =  0.0771 before cycle   1 for    2661 data and     65 /     65 parameters"),
    (listing.cycle_wr2(0.1106, 4, 5028, 0, 326),
     " wR2 =  0.1106 before cycle   4 for    5028 data and      0 /    326 parameters"),
    (listing.cycle_goof(0.875, 0.875, 0),
     " GooF = S =     0.875;     Restrained GooF =      0.875 for       0 restraints"),
    (listing.cycle_goof(1.122, 1.121, 3),
     " GooF = S =     1.122;     Restrained GooF =      1.121 for       3 restraints"),
    (listing.shift_mean_max(0.562, 1.978, "y", "C3", clock="15:24:46"),
     " Mean shift/esd =   0.562  Maximum =     1.978 for   y  C3         at 15:24:46"),
    (listing.shift_mean_max(0.188, -0.678, "tors", "H3A", clock="15:24:46"),
     " Mean shift/esd =   0.188  Maximum =    -0.678 for tors H3A        at 15:24:46"),
    (listing.shift_mean_max(0.015, -0.129, "U22", "I1", clock="15:26:33"),
     " Mean shift/esd =   0.015  Maximum =    -0.129 for  U22 I1         at 15:26:33"),
    (listing.shift_mean_max(0.001, -0.018, "z", "Au1", clock="15:26:35"),
     " Mean shift/esd =   0.001  Maximum =    -0.018 for   z  Au1        at 15:26:35"),
    (listing.shift_mean_max(0.0, -0.0, "OSF", ""),
     " Mean shift/esd =   0.000  Maximum =    -0.000 for  OSF            "),
    # the extinction parameter has no atom: shelxl's name.lst has 10 spaces after EXTI and the
    # terminal 12 (out/exti/boundaries/negative_shift of step 27a)
    (listing.shift_mean_max(0.491, -15.0, "EXTI", "", clock="15:42:38"),
     " Mean shift/esd =   0.491  Maximum =   -15.000 for EXTI            at 15:42:38"),
    (listing.shift_mean_max(0.491, -15.0, "EXTI", ""),
     " Mean shift/esd =   0.491  Maximum =   -15.000 for EXTI          "),
    # the twin fraction: BASF  1 (two spaces), 14 columns in name.lst and 16 with the clock
    # (out/inversion-twin/compare-refined/shelxl/cmp.lst and the terminal output of step 28a)
    (listing.shift_mean_max(0.420, 1.367, "BASF", "1", clock="13:30:33"),
     " Mean shift/esd =   0.420  Maximum =     1.367 for BASF  1         at 13:30:33"),
    (listing.shift_mean_max(0.420, 1.367, "BASF", "1"),
     " Mean shift/esd =   0.420  Maximum =     1.367 for BASF  1       "),
    (listing.extinction_parameter(2, 0.04162, 0.00519, -11.25),
     "     2     0.04162     0.00519   -11.250   EXTI    "),
    (listing.shift_max(0.037, "H3C", -0.001, "O2B^b"),
     " Max. shift = 0.037 A for H3C        Max. dU =-0.001 for O2B^b"),
    (listing.shift_max(0.0, "H1", 0.0, "C3"),
     " Max. shift = 0.000 A for H1        Max. dU = 0.000 for C3"),
    (listing.final_wr2(0.0763, 0.861, 0.861),
     " wR2 = 0.0763, GooF = S = 0.861, Restrained GooF = 0.861 for all data"),
    (listing.final_r1(0.0303, 2073, 0.0496, 2661),
     " R1 = 0.0303 for 2073 Fo > 4sig(Fo) and 0.0496 for all 2661 data"),
    (listing.final_r1(0.0108, 37, 0.0108, 37),
     " R1 = 0.0108 for 37 Fo > 4sig(Fo) and 0.0108 for all 37 data"),
    (listing.r1_merged(0.0489, 2661),
     " R1 =  0.0489 for   2661 unique reflections after merging for Fourier"),
    (listing.r1_merged(0.0108, 37),
     " R1 =  0.0108 for     37 unique reflections after merging for Fourier"),
    (listing.peak("Highest peak", 0.78, (0.5968, 0.1234, 0.0807), 0.70, "C4"),
     " Highest peak    0.78  at  0.5968  0.1234  0.0807  [  0.70 A from C4 ]"),
    (listing.peak("Deepest hole", -0.50, (0.8359, 0.0639, 0.3215), 1.68, "C5"),
     " Deepest hole   -0.50  at  0.8359  0.0639  0.3215  [  1.68 A from C5 ]"),
    (listing.peak("Highest peak", 0.46, (0.3503, -0.0, 0.1724), 0.62, "N1"),
     " Highest peak    0.46  at  0.3503 -0.0000  0.1724  [  0.62 A from N1 ]"),
    (listing.total_elapsed("probe", "15:24:47", 1.0),
     " +  probe         finished at 15:24:47   Total elapsed time:      1.00 secs  +"),
    (listing.worst_row((6, 3, 0), 54.67, 9.40, 3.75, 0.022, 1.50),
     "     6   3   0         54.67          9.40       3.75       0.022       1.50"),
    (listing.worst_row((-10, 1, 7), 38.49, 83.26, 3.07, 0.064, 0.92),
     "   -10   1   7         38.49         83.26       3.07       0.064       0.92"),
    (listing.stars("CANNOT OPEN FILE x.hkl"), " ** CANNOT OPEN FILE x.hkl **"),
])
def test_line_matches_shelxl(got, expected):
    assert got.rstrip() == expected.rstrip()


def test_worst_header_matches_shelxl():
    assert listing.WORST_HEADER == (
        "     h   k   l          Fo^2          Fc^2    Error/esd  Fc/Fc(max)  Resolution(A)")


def test_parameter_fields_are_16_columns():
    for label, atom in (("y", "C3"), ("U11", "Ag1"), ("tors", "H3A"), ("OSF", ""),
                        ("U", "O2B^b"), ("z", "O1B\"^b")):
        assert len(listing.parameter_field(label, atom)) == 16, (label, atom)


def test_basf_shift_line_has_shelxls_trailing_blanks():
    """shelxl pads the field after 'for ' to 14 columns in name.lst ('BASF  1' and 7 blanks) and to
    16 where the clock follows, as it does for EXTI (the generic parameter field would give
    'BASF 1' and 10 blanks)."""
    plain = listing.shift_mean_max(0.420, 1.367, "BASF", "1")
    assert plain == " Mean shift/esd =   0.420  Maximum =     1.367 for BASF  1       "
    clocked = listing.shift_mean_max(0.420, 1.367, "BASF", "1", clock="13:30:33")
    assert clocked == " Mean shift/esd =   0.420  Maximum =     1.367 for BASF  1         at 13:30:33"


def test_basf_parameter_uses_component_number():
    assert listing.basf_parameter(3, -0.03484, 0.04453, -7.519, 2) == (
        "     3    -0.03484     0.04453    -7.519   BASF  2 ")


@pytest.mark.parametrize('anomalous, suffix', [(False, 'merged'), (True, 'not merged')])
def test_friedel_merging_line(anomalous, suffix):
    assert listing.friedel_merging(0.0428, 0.0417, anomalous) == (
        ' R(int) = 0.0428     R(sigma) = 0.0417      Friedel opposites ' + suffix)


def test_classical_flack_line():
    assert listing.classical_flack(-0.037346, 0.029725) == (
        ' Flack x =   -0.037(30) by classical fit to all intensities')
