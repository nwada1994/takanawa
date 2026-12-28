"""The sections of name.lst about the reflections (step L-6b, docs/findings/listing-reflections.md):
the values the reflection code keeps (rejected reflections, ranges, inconsistent equivalents, the
statistics), the lines in SHELXL's form (the literal lines are SHELXL's own), the order and blank lines
of the sections with each MORE, and a run of the takanawa command on a small input."""

import io
import math

import numpy as np
import pytest
from cctbx import crystal, miller
from cctbx.array_family import flex

from takanawa import job, listing, listing_values, reflections
from takanawa.shelx import insfile

P21_C = crystal.symmetry(unit_cell=(10, 11, 12, 90, 100, 90), space_group_symbol="P2(1)/c")
P212121 = crystal.symmetry(unit_cell=(7, 9, 11, 90, 90, 90), space_group_symbol="P2(1)2(1)2(1)")
WAVELENGTH = 0.75


def array(cs, rows):
    indices = flex.miller_index([r[0] for r in rows])
    return miller.array(
        miller.set(cs, indices, anomalous_flag=True),
        data=flex.double([r[1] for r in rows]),
        sigmas=flex.double([r[2] for r in rows])).set_observation_type_xray_intensity()


def prepare(rows, cs=P21_C, **options):
    return reflections.prepare(array(cs, rows), WAVELENGTH, reflections.Options(**options))


# ---- the lines: SHELXL's own ------------------------------------------------------------------------

def test_rows_of_why_rejected_are_shelxls():
    assert listing.WHY_REJECTED_HEADING == (
        "   h   k   l        Fo^2      Sigma    Why rejected (first 50 of each listed)")
    assert listing.rejected_row("absent", 0, 11, 0, 0.7, 0.2) == (
        "   0  11   0        0.70      0.20     systematically absent but >3sig(I)")
    assert listing.rejected_row("shel", 3, 23, -3, 498.65, 18.1) == (
        "   3  23  -3      498.65     18.10     resolution outside SHEL limits")
    assert listing.rejected_row("omit", -6, 0, -3, -0.7, 0.7) == (
        "  -6   0  -3       -0.70      0.70     resolution outside OMIT limit")
    assert listing.ETC == " ** etc. **"


def test_counts_and_reflections_read_lines_are_shelxls():
    assert listing.rejection_count(33320, "shel") == "    33320  Reflections outside SHEL resolution limits rejected"
    assert listing.rejection_count(1302, "omit") == "     1302  Reflections outside OMIT resolution limit rejected"
    assert listing.rejection_count(524, "absent") == "      524  Systematically absent reflections rejected"
    assert listing.reflections_read(57339, 35146) == "    57339  Reflections read, of which   35146  rejected"
    assert listing.reflections_read(2661, 0) == "     2661  Reflections read, of which       0  rejected"
    assert listing.absence_violations(133) == "      133  Systematic absence violations (I>3sig(I)) before merging"
    assert listing.inconsistent_count(6) == "        6  Inconsistent equivalents"


def test_the_range_line_has_shelxls_widths():
    assert listing.index_range((-7, 7, -27, 27, -6, 6), 39.99) == (
        "  -7 =< h =<  7,    -27 =< k =< 27,     -6 =< l =<  6,   Max. 2-theta =   39.99")
    assert listing.index_range((-11, 11, -42, 42, -9, 9), 63.93) == (
        " -11 =< h =< 11,    -42 =< k =< 42,     -9 =< l =<  9,   Max. 2-theta =   63.93")
    assert listing.index_range((-12, 12, 0, 13, 0, 14), 52.74) == (
        " -12 =< h =< 12,      0 =< k =< 13,      0 =< l =< 14,   Max. 2-theta =   52.74")
    assert listing.index_range((-43, 43, -18, 16, -39, 39), 151.95) == (
        " -43 =< h =< 43,    -18 =< k =< 16,    -39 =< l =< 39,   Max. 2-theta =  151.95")


def test_the_rows_of_the_inconsistent_equivalents_are_shelxls():
    assert listing.INCONSISTENT_HEADING == " Inconsistent equivalents (first 50 only):"
    assert listing.INCONSISTENT_COLUMNS == "   h   k   l      Fo^2   Sigma(Fo^2)  N  Esd of mean(Fo^2)"
    assert listing.inconsistent_row(3, 10, 1, 136.32, 2.83, 2, 14.71) == "   3  10   1      136.32      2.83    2     14.71"
    assert listing.inconsistent_row(-3, 3, 3, 148.5, 2.31, 3, 11.78) == "  -3   3   3      148.50      2.31    3     11.78"
    assert listing.inconsistent_row(5, 5, 19, 74.52, 0.37, 2, 38.15) == "   5   5  19       74.52      0.37    2     38.15"


def test_statistics_lines_are_shelxls():
    stats = reflections.Statistics(0.8199, (1295, 1232), (1297, 1234), (1295, 1232), (1297, 1234), None, None)
    assert listing.reflection_statistics(stats) == [
        " Reflection statistics for all twin components combined (TWST 0 set)",
        " Number of data for d > 0.820A (CIF: max) and d > 0.833A (CIF: full)",
        " (ignoring systematic absences):",
        " Unique reflections found (point group)       1295    1232",
        " Unique reflections possible (point group)    1297    1234",
        " Unique reflections found (Laue group)        1295    1232",
        " Unique reflections possible (Laue group)     1297    1234"]


def test_statistics_lines_with_friedel_pairs_and_wide_counts():
    stats = reflections.Statistics(0.7696, (3786, 2974), (3805, 2989), (2182, 1731), (2194, 1741),
                                   (1604, 1243), (1611, 1248))
    lines = listing.reflection_statistics(stats, listing.TWIN_COMPONENT_ONE)
    assert lines[0] == " Reflection statistics for twin component 1 only (TWST 1 set)"
    assert lines[1] == " Number of data for d > 0.770A (CIF: max) and d > 0.833A (CIF: full)"
    assert lines[3:] == [
        " Unique reflections found (point group)       3786    2974",
        " Unique reflections possible (point group)    3805    2989",
        " Unique reflections found (Laue group)        2182    1731",
        " Unique reflections possible (Laue group)     2194    1741",
        " Unique Friedel pairs found                   1604    1243",
        " Unique Friedel pairs possible                1611    1248"]
    wide = reflections.Statistics(1.0, (6989, 6989), (6989, 2023332), (6989, 6989), (6989, 2023332), None, None)
    assert listing.reflection_statistics(wide)[4] == " Unique reflections possible (point group)    6989 2023332"
    big = reflections.Statistics(0.5311, (31247, 27412), (34019, 29303), (17604, 15388), (17711, 15402),
                                 (13574, 12011), (16342, 14120))
    assert listing.reflection_statistics(big)[3] == " Unique reflections found (point group)      31247   27412"
    assert listing.reflection_statistics(big)[8] == " Unique Friedel pairs possible               16342   14120"


# ---- the values of the Report -----------------------------------------------------------------------

def test_range_and_max_two_theta_are_of_the_reflections_inside_the_limits():
    d_of = lambda h: P21_C.unit_cell().d(h)        # noqa: E731
    rows = [((1, 2, 3), 10, 1), ((-3, 1, 2), 10, 1), ((0, 1, 0), 10, 1),     # (0 1 0) is absent
            ((6, 0, 6), 10, 1)]                                                 # beyond SHEL
    d_limit = min(d_of((1, 2, 3)), d_of((-3, 1, 2)), d_of((0, 1, 0))) * 0.99
    assert d_of((6, 0, 6)) < d_limit
    fo, report = prepare(rows, shel=(100.0, d_limit))
    assert report.n_outside_shel == 1 and report.n_outside_omit_limit == 0
    assert report.index_range == (-3, 1, 1, 2, 0, 3)           # the absent reflection counts, the one outside SHEL not
    d_smallest = min(d_of((1, 2, 3)), d_of((-3, 1, 2)), d_of((0, 1, 0)))
    assert report.max_two_theta == pytest.approx(2 * math.degrees(math.asin(WAVELENGTH / (2 * d_smallest))))


def test_resolution_counts_split_shel_first_and_omit_limit_second():
    d_of = lambda h: P21_C.unit_cell().d(h)        # noqa: E731
    rows = [((1, 2, 3), 10, 1), ((2, 3, 4), 10, 1), ((3, 4, 5), 10, 1), ((4, 5, 6), 10, 1)]
    d3, d4, d5 = d_of((2, 3, 4)), d_of((3, 4, 5)), d_of((4, 5, 6))
    # SHEL cuts at d4 and below it; OMIT's limit cuts at d3 and below it: the reflections beyond both are SHEL's
    two_theta = 2 * math.degrees(math.asin(WAVELENGTH / (2 * (d3 * 1.001))))
    fo, report = prepare(rows, shel=(100.0, d4 * 1.001), omit_two_theta=two_theta)
    assert (report.n_outside_shel, report.n_outside_omit_limit) == (2, 1)
    assert report.n_outside_resolution == 3
    assert report.n_rejected == 3
    assert sorted((r[1], r[2:5]) for r in report.resolution_rows) == [
        ("omit", (2, 3, 4)), ("shel", (3, 4, 5)), ("shel", (4, 5, 6))]
    assert d5 < d4 < d3


def test_rejected_count_has_the_measurements_of_omit_hkl_classes():
    # OMIT 1 2 3 takes the class of (1, 2, 3) out before merging: its two measurements are rejected
    rows = [((1, 2, 3), 10, 1), ((-1, 2, -3), 12, 1), ((2, 2, 2), 7, 1), ((0, 1, 0), 5, 1)]
    fo, report = prepare(rows, omit_hkl=[(1, 2, 3)])
    assert report.n_omitted_measurements == 2
    assert report.n_systematic_absences == 1
    assert report.n_rejected == 3
    assert fo.size() == 1


def test_resolution_rows_cap_each_reason_at_fifty_and_keep_the_file_order():
    cell = P21_C.unit_cell()
    rows = [((1 + i % 20, 3 + i % 7, 5 + i % 3), 4.0 + i, 1.0 + i / 10) for i in range(70)]    # all beyond SHEL
    keeper = ((1, 1, 1), 9.0, 1.0)
    d_cut = max(cell.d(r[0]) for r in rows) * 1.01
    assert cell.d(keeper[0]) > d_cut
    fo, report = prepare(rows + [keeper], shel=(100.0, d_cut))
    assert report.n_outside_shel == 70
    assert len(report.resolution_rows) == 50
    assert [r[0] for r in report.resolution_rows] == list(range(50))
    first = report.resolution_rows[0]
    assert first[2:5] == rows[0][0] and first[5] == pytest.approx(4.0) and first[6] == pytest.approx(1.0)


def test_the_two_reasons_are_each_capped_at_fifty_and_their_rows_interleave_in_the_file_order():
    cell = P21_C.unit_cell()
    # SHEL's rows are repeated measurements of (4 6 9), OMIT's of (2 3 1): the first is beyond both
    # limits (SHEL has it), the second only beyond OMIT's
    shel = [((4, 6, 9), 6.0 + i, 1.0) for i in range(60)]
    omit = [((2, 3, 1), 7.0 + i, 1.0) for i in range(60)]
    d_shel, d_omit = cell.d((4, 6, 9)), cell.d((2, 3, 1))
    assert d_omit > 1.05 * d_shel
    keeper = ((1, 1, 1), 9.0, 1.0)
    two_theta = 2 * math.degrees(math.asin(WAVELENGTH / (2 * d_omit * 1.01)))
    mixed = [r for pair in zip(shel, omit) for r in pair]
    fo, report = prepare(mixed + [keeper], shel=(100.0, d_shel * 1.01), omit_two_theta=two_theta)
    assert (report.n_outside_shel, report.n_outside_omit_limit) == (60, 60)
    rows = report.resolution_rows
    assert sum(1 for r in rows if r[1] == "shel") == 50 and sum(1 for r in rows if r[1] == "omit") == 50
    assert [r[0] for r in rows] == sorted(r[0] for r in rows)
    assert [r[1] for r in rows[:4]] == ["shel", "omit", "shel", "omit"]


def test_omit_limit_rows_are_listed_with_the_index_as_read_and_single_precision_values():
    rows = [((-3, 4, 5), 0.1 + 0.2, 0.3)]
    cell = P21_C.unit_cell()
    two_theta = 2 * math.degrees(math.asin(WAVELENGTH / (2 * cell.d((3, 4, 5))))) * 0.5
    fo, report = prepare(rows + [((1, 0, 0), 5.0, 1.0)], omit_two_theta=two_theta)
    assert report.n_outside_omit_limit == 1
    position, reason, h, k, l, fo_sq, sigma = report.resolution_rows[0]
    assert (position, reason, (h, k, l)) == (0, "omit", (-3, 4, 5))
    assert fo_sq == float(np.float32(0.30000000000000004)) and sigma == float(np.float32(0.3))


def test_violation_rows_have_the_index_of_the_class_the_position_and_no_limit():
    # in P2(1)/c 0 k 0 with k odd is absent; (0 -3 0) is the class of (0 3 0): shelxl writes the one
    # with the larger k (the representative: the largest (l, k, h))
    rows = [((1, 2, 3), 10, 1), ((0, -3, 0), 50, 1), ((0, 3, 0), 40, 1), ((0, -5, 0), 2, 1), ((2, 0, 1), 30, 2),
            ((-1, 0, -1), 9, 3)]       # the first row is the only allowed one
    fo, report = prepare(rows)
    # (0 -5 0): I = 2 < 3 sigma; (-1 0 -1) is a class of h0l with l odd (absent) with I = 3 sigma: listed
    assert report.n_absence_violations == 4 and report.n_systematic_absences == 5
    assert report.violation_rows == [
        (1, 0, 3, 0, 50.0, 1.0), (2, 0, 3, 0, 40.0, 1.0), (4, 2, 0, 1, 30.0, 2.0), (5, 1, 0, 1, 9.0, 3.0)]
    many = [((0, 1 + 2 * i, 0), 50.0, 1.0) for i in range(60)] + [((1, 1, 1), 5.0, 1.0)]
    # (a long b, so that (0 119 0) is a reflection: sin(theta) < 1)
    long_b = crystal.symmetry(unit_cell=(10, 80, 12, 90, 100, 90), space_group_symbol="P2(1)/c")
    assert len(prepare(many, cs=long_b)[1].violation_rows) == 60


def test_violation_positions_are_those_of_the_file_with_the_resolution_rows_in_it():
    cell = P21_C.unit_cell()
    rows = [((0, 3, 0), 50, 1), ((6, 6, 6), 5, 1), ((0, 5, 0), 50, 1), ((1, 1, 1), 5, 1)]
    fo, report = prepare(rows, shel=(100.0, cell.d((6, 6, 6)) * 1.01))
    assert [row[0] for row in report.violation_rows] == [0, 2]
    assert [row[0] for row in report.resolution_rows] == [1]


def two(i1, s1, i2, s2, hkl=((1, 2, 3), (-1, 2, -3))):
    return [(hkl[0], i1, s1), (hkl[1], i2, s2)]


def ratio_of_two(i1, i2, sigma=4.0):
    """The esd of the mean over the sigma of the measurements for two measurements of one sigma (SHELX weights)."""
    i = np.array([i1, i2], dtype=np.float32)
    s = np.array([sigma, sigma], dtype=np.float32)
    w = np.where(i > 3 * s, i / s**2, np.float32(3) / s)
    mean = (w * i).sum() / w.sum()
    return float(np.abs(i - mean).sum() / 2 / (sigma / math.sqrt(2)))


def second_measurement_for(ratio):
    lo, hi = 100.0, 5000.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ratio_of_two(100.0, mid) < ratio else (lo, mid)
    return round(hi, 2)


def test_inconsistent_equivalents_need_the_esd_of_the_mean_above_five_sigma():
    below, above = second_measurement_for(4.9), second_measurement_for(5.1)
    assert 4.85 < ratio_of_two(100.0, below) < 4.95 and 5.05 < ratio_of_two(100.0, above) < 5.15
    assert prepare(two(100.0, 4.0, below, 4.0))[1].n_inconsistent == 0
    assert prepare(two(100.0, 4.0, above, 4.0))[1].n_inconsistent == 1


def test_an_inconsistent_equivalent_has_its_index_values_and_n():
    fo, report = prepare(two(100.0, 4.0, 150.0, 4.0))          # sigma_int 12.5 > 5 sigma_ext 2.83: inconsistent
    assert report.n_inconsistent == 1
    h, k, l, mean, sigma_ext, n, sigma_int = report.inconsistent[0]
    assert sigma_ext == pytest.approx(4.0 / math.sqrt(2), rel=1e-6)
    assert sigma_int > 5 * sigma_ext
    assert mean == pytest.approx(fo.data()[0], rel=1e-6)
    # the index is the one of the class with the larger (l, k, h)
    assert (h, k, l) == (1, 2, 3)


def test_inconsistent_equivalents_are_ordered_by_l_then_k_then_h():
    rows = (two(100.0, 4.0, 200.0, 4.0, ((3, 1, 5), (-3, 1, -5)))
            + two(100.0, 4.0, 200.0, 4.0, ((1, 4, 2), (-1, 4, -2)))
            + two(100.0, 4.0, 200.0, 4.0, ((2, 1, 2), (-2, 1, -2)))
            + two(100.0, 4.0, 200.0, 4.0, ((1, 1, 2), (-1, 1, -2))))
    fo, report = prepare(rows)
    assert [r[:3] for r in report.inconsistent] == [(1, 1, 2), (2, 1, 2), (1, 4, 2), (3, 1, 5)]


def test_equivalents_of_a_gaussian_merging_have_no_list():
    raw = array(P21_C, two(100.0, 4.0, 200.0, 4.0))
    fo, report = reflections.prepare(raw, WAVELENGTH, reflections.Options(merge_algorithm="gaussian"))
    assert report.inconsistent is None and report.n_inconsistent == 0


# ---- the statistics ---------------------------------------------------------------------------------

def hemisphere_data(cs, d_min, anomalous):
    full = miller.build_set(cs, anomalous_flag=anomalous, d_min=d_min)
    rows = [(h, 10.0, 1.0) for h in full.indices()]
    return rows


def test_complete_data_have_found_equal_to_possible():
    rows = hemisphere_data(P21_C, 1.5, False)
    fo, report = prepare(rows)
    stats = reflections.reflection_statistics(fo, False)
    assert stats.found_point[0] == stats.possible_point[0] == stats.found_laue[0] == stats.possible_laue[0]
    assert stats.found_point[0] == len(rows)
    assert stats.friedel_found is None and stats.friedel_possible is None
    assert stats.d_min == pytest.approx(min(P21_C.unit_cell().d(r[0]) for r in rows))


def test_the_second_column_counts_down_to_0_833_whatever_the_data_reach():
    rows = hemisphere_data(P21_C, 1.5, False)          # the data stop at 1.5 A
    fo, report = prepare(rows)
    stats = reflections.reflection_statistics(fo, False)
    assert stats.found_point[1] == stats.found_point[0]                 # every reflection has d > 0.833
    assert stats.possible_point[1] == miller.build_set(P21_C, anomalous_flag=False, d_min=5.0 / 6.0 * (1 - 1e-9)).size()
    assert stats.possible_point[1] > stats.possible_point[0]


def test_found_reflections_beyond_0_833_are_not_in_the_second_column():
    rows = hemisphere_data(P21_C, 0.8, False)
    fo, report = prepare(rows)
    stats = reflections.reflection_statistics(fo, False)
    d = [P21_C.unit_cell().d(r[0]) for r in rows]
    assert stats.found_point[1] == sum(1 for x in d if x > 5.0 / 6.0 * (1 - 1e-9))
    assert stats.found_point[1] < stats.found_point[0]
    assert stats.possible_point[0] == stats.found_point[0]              # complete data


def test_friedel_pairs_are_the_difference_of_the_two_groups_for_a_non_centrosymmetric_lattice():
    rows = hemisphere_data(P212121, 1.5, True)
    fo, report = prepare(rows, cs=P212121)
    stats = reflections.reflection_statistics(fo, True)
    assert fo.anomalous_flag()
    assert stats.found_point[0] == len(rows)
    assert stats.friedel_found == tuple(a - b for a, b in zip(stats.found_point, stats.found_laue))
    assert stats.friedel_possible == tuple(a - b for a, b in zip(stats.possible_point, stats.possible_laue))
    assert stats.friedel_found[0] > 0
    # LATT 1 would not write the Friedel rows
    assert reflections.reflection_statistics(fo, False).friedel_found is None


def test_a_centric_group_with_a_negative_lattice_has_friedel_rows_of_zero():
    rows = hemisphere_data(P21_C, 1.5, False)
    fo, report = prepare(rows)
    stats = reflections.reflection_statistics(fo, True)           # LATT -1 with the inversion by SYMM
    assert stats.friedel_found == (0, 0) and stats.friedel_possible == (0, 0)


def test_complete_data_have_no_possible_reflection_in_the_band_below_d_min_or_at_0_833():
    fo, report = prepare(hemisphere_data(P21_C, 1.5, False))
    stats = reflections.reflection_statistics(fo, False)
    assert stats.band_possible == (0, 0) and stats.n_at_cif_limit == 0


def test_a_possible_reflection_just_below_d_min_is_counted_and_named_in_the_band():
    # a = 7, b = 7.00001: (0 4 0) has d 1.750002 and (4 0 0) 1.749999, 1.4e-6 below it.  The data stop at
    # the d of (0 4 0), so (4 0 0) is not measured; its d is inside the 2.5e-6 margin, where possible counts it
    cs = crystal.symmetry(unit_cell=(7, 7.00001, 9, 90, 90, 90), space_group_symbol="P222")
    unit_cell = cs.unit_cell()
    d_end = unit_cell.d((0, 4, 0))
    assert unit_cell.d((4, 0, 0)) == pytest.approx(d_end * (1 - 1.4e-6), rel=1e-6)
    rows = [(h, 10.0, 1.0) for h in miller.build_set(cs, anomalous_flag=True, d_min=1.4).indices()
            if unit_cell.d(h) >= d_end]
    fo, report = prepare(rows, cs=cs)
    stats = reflections.reflection_statistics(fo, False)
    assert stats.d_min == pytest.approx(d_end)
    assert stats.possible_laue[0] == stats.found_laue[0] + 1
    assert stats.possible_point[0] == stats.found_point[0] + 1             # (4 0 0) is centric: one reflection
    assert stats.band_possible == (1, 1)


def test_reflections_beyond_the_margin_below_d_min_are_not_possible_and_not_in_the_band():
    # b = 7.001: (4 0 0) is 1.4e-4 below (0 4 0), well outside the margin
    cs = crystal.symmetry(unit_cell=(7, 7.001, 9, 90, 90, 90), space_group_symbol="P222")
    unit_cell = cs.unit_cell()
    d_end = unit_cell.d((0, 4, 0))
    rows = [(h, 10.0, 1.0) for h in miller.build_set(cs, anomalous_flag=True, d_min=1.4).indices()
            if unit_cell.d(h) >= d_end]
    fo, report = prepare(rows, cs=cs)
    stats = reflections.reflection_statistics(fo, False)
    assert stats.possible_laue[0] == stats.found_laue[0] and stats.band_possible == (0, 0)


def test_a_reflection_near_d_5_6_angstrom_is_named_within_a_relative_1e_6_and_counted_within_1e_9():
    # a = 5.0000007: (6 0 0) has d 1.4e-7 above 5/6, a = 5.00001: 2e-6 above.  Both are in the second column
    # (d > 5/6 less 1e-9), only the first is named
    for a, named in ((5.0000007, 1), (5.00001, 0)):
        cs = crystal.symmetry(unit_cell=(a, 7, 9, 90, 90, 90), space_group_symbol="P222")
        fo, report = prepare(hemisphere_data(cs, 1.2, True), cs=cs)
        stats = reflections.reflection_statistics(fo, False)
        assert stats.n_at_cif_limit == named
        assert stats.possible_laue[1] == miller.build_set(cs, anomalous_flag=False, d_min=5.0 / 6.0 * (1 - 1e-9)).size()
    # (6 0 0) with d 1.4e-7 below 5/6 is not counted in the second column here, as SHELXL counted one in
    # the case that was seen: it is named
    cs = crystal.symmetry(unit_cell=(4.9999993, 7, 9, 90, 90, 90), space_group_symbol="P222")
    fo, report = prepare(hemisphere_data(cs, 1.2, True), cs=cs)
    stats = reflections.reflection_statistics(fo, False)
    assert stats.n_at_cif_limit == 1
    assert stats.possible_laue[1] == miller.build_set(cs, anomalous_flag=False, d_min=5.0 / 6.0 * (1 - 1e-9)).size()


def test_a_reflection_at_d_5_6_angstrom_is_counted_and_named():
    # a = 5: (6 0 0) has d = 5/6 to the last digit
    cs = crystal.symmetry(unit_cell=(5, 7, 9, 90, 90, 90), space_group_symbol="P222")
    fo, report = prepare(hemisphere_data(cs, 1.2, True), cs=cs)
    stats = reflections.reflection_statistics(fo, False)
    assert stats.n_at_cif_limit == 1
    assert stats.possible_laue[1] == miller.build_set(cs, anomalous_flag=False, d_min=5.0 / 6.0 * (1 - 1e-9)).size()


def test_an_inversion_twin_with_all_components_combined_counts_every_laue_class_with_its_mate():
    full = miller.build_set(P212121, anomalous_flag=True, d_min=1.5)
    # one of each pair of Friedel opposites only
    half = []
    seen = set()
    for h in full.indices():
        key = tuple(sorted((h, tuple(-v for v in h))))
        if key not in seen:
            seen.add(key)
            half.append((h, 10.0, 1.0))
    fo, report = prepare(half, cs=P212121)
    plain = reflections.reflection_statistics(fo, True)
    twin = insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT -1", "SFAC C", "UNIT 4", "TWIN", "BASF 0.2",
                                   "TWST 0", "HKLF 4", "END"]))
    combined = reflections.reflection_statistics(reflections.twin_statistics_set(fo, twin, None), True)
    centric = int(np.count_nonzero(np.asarray(
        miller.set(P212121, full.indices(), anomalous_flag=False).map_to_asu().unique_under_symmetry().centric_flags().data())))
    assert plain.found_point[0] == len(half) and plain.friedel_found[0] < len(half)
    assert combined.found_laue == plain.found_laue
    assert combined.friedel_found[0] == combined.found_laue[0] - centric
    assert combined.found_point[0] == combined.found_laue[0] + combined.friedel_found[0]


# ---- MORE, the order and the blank lines -------------------------------------------------------------

def report_with(violations=0, resolution=0, inconsistent=0):
    report = reflections.Report(n_read=1000, n_systematic_absences=violations + 3, n_absence_violations=violations,
                                n_outside_shel=resolution, n_merged=500, index_range=(-5, 5, -6, 6, -7, 7),
                                max_two_theta=41.5)
    report.n_outside_resolution = resolution
    report.violation_rows = [(10 + 2 * i, 0, 1 + 2 * i, 0, 20.0 + i, 1.0) for i in range(violations)]
    report.resolution_rows = [(2 * i, "shel", 5, 6, 7, 1.0 + i, 0.5) for i in range(min(resolution, 50))]
    report.inconsistent = [(i + 1, 1, 2, 100.0, 2.0, 2, 30.0) for i in range(inconsistent)]
    return report


def text_of(report, more):
    lines = []
    for gap, line in listing_values.reflection_lines(report, more):
        lines.extend([""] * gap + [line])
    return lines


def test_nothing_rejected_is_just_the_read_lines():
    report = reflections.Report(n_read=2661, n_merged=2661, index_range=(-12, 12, 0, 13, 0, 14), max_two_theta=52.74)
    assert text_of(report, 1.0) == [
        "", "", "     2661  Reflections read, of which       0  rejected",
        "", " -12 =< h =< 12,      0 =< k =< 13,      0 =< l =< 14,   Max. 2-theta =   52.74",
        "", "        0  Systematic absence violations (I>3sig(I)) before merging",
        "", "        0  Inconsistent equivalents"]


def test_absent_rows_with_etc_and_the_counts_follow_shelxls_blank_lines():
    lines = text_of(report_with(violations=55), 1.0)
    assert lines[:3] == ["", "", listing.WHY_REJECTED_HEADING]
    assert sum(1 for line in lines if "systematically absent but" in line) == 50
    at = lines.index(listing.ETC)
    assert lines[at - 1] == "" and lines[at + 1] == "" and "Systematically absent reflections rejected" in lines[at + 2]
    assert lines[at + 3:at + 5] == ["", ""] and "Reflections read" in lines[at + 5]


def test_exactly_fifty_absent_rows_have_etc_too_and_fewer_do_not():
    assert listing.ETC in text_of(report_with(violations=50), 1.0)
    assert listing.ETC not in text_of(report_with(violations=49), 1.0)


def test_more_three_lists_the_resolution_rows_the_absent_rows_without_limit_and_the_equivalents():
    report = report_with(violations=55, resolution=80, inconsistent=2)
    lines = text_of(report, 3.0)
    assert listing.ETC not in lines
    assert sum(1 for line in lines if "systematically absent but" in line) == 55
    assert sum(1 for line in lines if "resolution outside SHEL" in line) == 50
    at = lines.index(listing.INCONSISTENT_HEADING)
    assert lines[at - 3:at] == ["", "", ""]
    assert lines[at + 1] == listing.INCONSISTENT_COLUMNS
    assert lines[at + 4] == "" and lines[at + 5] == "        2  Inconsistent equivalents"
    # in the order of the file: the SHEL rows (positions 0, 2, 4 ...) with the absent ones (10, 12 ...)
    kinds = [("s" if "SHEL" in line else "a") for line in lines if "resolution outside" in line or "absent but" in line]
    expected = sorted([(r[0], 0, "s") for r in report.resolution_rows] + [(r[0], 1, "a") for r in report.violation_rows])
    assert kinds == [kind for _, _, kind in expected]
    assert kinds.count("s") == 50 and kinds.count("a") == 55 and kinds[:12].count("a") > 0


def test_more_one_and_two_list_the_absent_rows_only_and_count_the_equivalents():
    report = report_with(violations=3, resolution=80, inconsistent=2)
    for more in (-1.0, 1.0, 2.0):
        lines = text_of(report, more)
        assert not any("resolution outside" in line for line in lines)
        assert listing.INCONSISTENT_HEADING not in lines
        assert "        2  Inconsistent equivalents" in lines


def test_more_zero_lists_no_row_but_counts_the_rejected_reflections_with_one_blank_line_more():
    report = report_with(violations=3, resolution=80, inconsistent=2)
    lines = text_of(report, 0.0)
    assert lines[:3] == ["", "", "    %5d  Reflections outside SHEL resolution limits rejected" % 80][:2] + [lines[2]]
    assert lines[2].endswith("Reflections outside SHEL resolution limits rejected")
    assert listing.WHY_REJECTED_HEADING not in lines
    assert lines[0:2] == ["", ""] and lines[2] != ""
    # nothing rejected: Reflections read comes after three blank lines
    plain = reflections.Report(n_read=10, index_range=(0, 1, 0, 1, 0, 1), max_two_theta=10.0)
    assert text_of(plain, 0.0)[:4] == ["", "", "", "       10  Reflections read, of which       0  rejected"]


def test_counts_only_have_one_blank_line_before_them_except_with_more_zero():
    report = reflections.Report(n_read=100, n_outside_shel=40, n_outside_resolution=40,
                                index_range=(0, 1, 0, 1, 0, 1), max_two_theta=10.0)
    assert text_of(report, 1.0)[:2] == ["", "    %5d  Reflections outside SHEL resolution limits rejected" % 40]
    assert text_of(report, 0.0)[:3] == ["", "", "    %5d  Reflections outside SHEL resolution limits rejected" % 40]


def test_the_counts_come_in_the_order_shel_omit_absent():
    report = reflections.Report(n_read=100, n_outside_shel=40, n_outside_omit_limit=5, n_systematic_absences=7,
                                n_outside_resolution=45, index_range=(0, 1, 0, 1, 0, 1), max_two_theta=10.0)
    texts = [line for line in text_of(report, 1.0) if "rejected" in line and "Reflections read" not in line]
    assert [t.split(None, 1)[1][:20] for t in texts] == ["Reflections outside ", "Reflections outside ",
                                                         "Systematically absen"]
    assert "SHEL" in texts[0] and "OMIT" in texts[1]


def test_inconsistent_equivalents_are_cut_at_fifty_with_etc():
    report = report_with(inconsistent=60)
    lines = text_of(report, 3.0)
    at = lines.index(listing.INCONSISTENT_HEADING)
    assert lines[at + 53] == listing.ETC and lines[at + 52] == ""
    assert sum(1 for line in lines if line.endswith("     30.00")) == 50


# ---- the heading of the statistics -------------------------------------------------------------------

def ins_of(*lines):
    return insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT -1",
                                   "SYMM 1/2-X,-Y,1/2+Z", "SYMM -X,1/2+Y,1/2-Z", "SYMM 1/2+X,1/2-Y,-Z",
                                   "SFAC C", "UNIT 4", *lines, "HKLF 4", "END"]))


def heading_of(ins):
    """(heading, stop) of the statistics of an HKLF 4 input: the component that TWIN, BASF and TWST ask for."""
    component, stop = reflections.hklf4_twst(ins)
    return listing_values.twin_heading(component), stop


def test_a_twin_with_basf_has_the_component_one_heading():
    assert heading_of(ins_of("TWIN", "BASF 0.2")) == (listing.TWIN_COMPONENT_ONE, False)
    assert heading_of(ins_of("TWIN -1 0 0 0 -1 0 0 0 -1 2", "BASF 0.2")) == (listing.TWIN_COMPONENT_ONE, False)


def test_a_twin_without_basf_or_with_a_negative_number_has_all_components_combined():
    assert heading_of(ins_of("TWIN")) == (listing.TWIN_COMPONENTS_COMBINED, False)
    assert heading_of(ins_of("TWIN 0 1 0 1 0 0 0 0 -1 -4", "BASF 0.3 0.2 0.1")) == (listing.TWIN_COMPONENTS_COMBINED, False)
    assert heading_of(ins_of()) == (listing.TWIN_COMPONENTS_COMBINED, False)


def test_a_general_twin_law_with_basf_has_the_component_one_heading_and_is_a_twin_composite():
    ins = ins_of("TWIN 0 1 0 1 0 0 0 0 -1 2", "BASF 0.3")
    assert heading_of(ins) == (listing.TWIN_COMPONENT_ONE, False)
    assert reflections.twin_composite_of(ins)
    assert not reflections.twin_composite_of(ins_of("TWIN", "BASF 0.3"))
    assert not reflections.twin_composite_of(ins_of("TWIN -1 0 0 0 -1 0 0 0 -1 2"))
    assert not reflections.twin_composite_of(ins_of())


def test_a_twin_instruction_after_hklf_is_not_read():
    ins = insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT -1", "SFAC C", "UNIT 4",
                                  "HKLF 4", "TWIN", "BASF 0.2", "TWST 0", "END"]))
    assert heading_of(ins) == (listing.TWIN_COMPONENTS_COMBINED, False)
    assert ins.twst is None


# ---- TWST -------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("twst, heading, stop", [
    (None, "twin component 1 only (TWST 1 set)", False),
    ("0", "all twin components combined (TWST 0 set)", False),
    ("1", "twin component 1 only (TWST 1 set)", False),
    ("2", "twin component 2 only (TWST 2 set)", False),
    ("3", "twin component 3 only (TWST 3 set)", True),            # a TWIN of two components: SHELXL stops
    ("-1", "twin component 1 only (TWST 1 set)", False),
    ("-2", "twin component 2 only (TWST 2 set)", False),          # the sign is dropped
    ("0.4", "all twin components combined (TWST 0 set)", False),   # the number is rounded, a half away from zero
    ("-0.4", "all twin components combined (TWST 0 set)", False),
    ("0.5", "twin component 1 only (TWST 1 set)", False),
    ("-0.5", "twin component 1 only (TWST 1 set)", False),
    ("1.49", "twin component 1 only (TWST 1 set)", False),
    ("1.5", "twin component 2 only (TWST 2 set)", False),
    ("2.9", "twin component 3 only (TWST 3 set)", True),
    ("10", "twin component10 only (TWST10 set)", True),            # the Fortran field of two characters
    ("99", "twin component99 only (TWST99 set)", True),
    ("100", "twin component** only (TWST** set)", True),
])
def test_twst_chooses_the_component_of_a_twin_with_a_basf(twst, heading, stop):
    lines = ["TWIN", "BASF 0.2"] + ([] if twst is None else ["TWST " + twst])
    assert heading_of(ins_of(*lines)) == (heading, stop)


@pytest.mark.parametrize("lines", [["TWIN"],                                                       # no BASF: the number is not used
                                   ["TWIN 0 1 0 1 0 0 0 0 -1 -4", "BASF 0.3 0.2 0.1"],            # a negative n
                                   [], ["TWIN -1 0 0 0 -1 0 0 0 -1 2"]])
@pytest.mark.parametrize("twst", ["0", "1", "2", "7", "-3", "100"])
def test_twst_is_not_used_without_a_basf_with_n_above_zero(lines, twst):
    assert heading_of(ins_of(*lines, "TWST " + twst)) == (listing.TWIN_COMPONENTS_COMBINED, False)


def test_the_last_twst_before_hklf_counts():
    assert heading_of(ins_of("TWIN", "BASF 0.2", "TWST 0", "TWST 2")) == ("twin component 2 only (TWST 2 set)", False)
    assert heading_of(ins_of("TWIN", "BASF 0.2", "TWST 2", "TWST 0")) == (listing.TWIN_COMPONENTS_COMBINED, False)


def test_twst_is_one_number_and_needs_the_unit_before_it():
    for words, error in (("", "WRONG NUMBER OF NUMERICAL PARAMETERS"), ("1 2", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
                         ("2(1)", "WRONG NUMBER OF NUMERICAL PARAMETERS"), ("abc", "ATOM NAMES NOT ALLOWED")):
        with pytest.raises(insfile.ShelxError, match=error):
            ins_of("TWST " + words)
    with pytest.raises(insfile.ShelxError, match="UNIT MISSING"):
        insfile.read("\n".join(["TITL t", "CELL 0.71073 7 9 11 90 90 90", "LATT -1", "SFAC C", "TWST 0", "UNIT 4", "HKLF 4", "END"]))
    assert ins_of("TWST 1.5").twst == 1.5 and ins_of("TWST -2").twst == -2.0 and ins_of().twst is None


def monoclinic_twin_data(cs, law, thin=0.6):
    """Merged data of a P2(1)2(1)2(1)-like lattice with the Friedel opposites apart, a share of them left out."""
    rows = [(h, 10.0, 1.0) for k, h in enumerate(miller.build_set(cs, anomalous_flag=True, d_min=1.5).indices()) if k % 5 < 5 * thin]
    return prepare(rows, cs=cs)[0]


def test_the_set_of_a_general_law_is_made_of_the_indices_that_each_component_makes():
    cs = crystal.symmetry(unit_cell=(7, 7, 11, 90, 90, 90), space_group_symbol="P2(1)2(1)2(1)")
    ins = ins_of("TWIN 0 1 0 1 0 0 0 0 -1 2", "BASF 0.3")
    fo = monoclinic_twin_data(cs, None)
    first = reflections.twin_statistics_set(fo, ins, 1)
    second = reflections.twin_statistics_set(fo, ins, 2)
    both = reflections.twin_statistics_set(fo, ins, None)
    assert first is fo
    indices = {tuple(int(v) for v in h) for h in fo.indices()}
    # the second component is (k, h, -l) of the first; both are the data and what the law makes of them
    expected = {tuple(int(v) for v in h) for h in miller.set(cs, flex.miller_index([(k, h, -l) for h, k, l in indices]),
                                                              anomalous_flag=True).map_to_asu().indices()}
    assert {tuple(int(v) for v in h) for h in second.indices()} == expected
    assert {tuple(int(v) for v in h) for h in both.indices()} == expected | indices
    assert reflections.laue_count(both) >= reflections.laue_count(first)
    # with the matrix of four components (the first two powers and their opposites) the Friedel opposites are made too
    laws, n = reflections.twin_laws(ins_of("TWIN 0 1 0 1 0 0 0 0 -1 -4", "BASF 0.3 0.2 0.1"))
    assert n == -4 and [law.tolist() for law in laws] == [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 1, 0], [1, 0, 0], [0, 0, -1]],
        [[-1, 0, 0], [0, -1, 0], [0, 0, -1]], [[0, -1, 0], [-1, 0, 0], [0, 0, 1]]]
    laws, n = reflections.twin_laws(ins_of("TWIN 0 -1 0 1 -1 0 0 0 1 3", "BASF 0.3 0.2"))
    assert n == 3 and np.array_equal(laws[2], laws[1] @ laws[1]) and np.array_equal(laws[0], np.eye(3, dtype=int))
    assert reflections.twin_laws(ins_of()) is None
    assert reflections.twin_laws(ins_of("TWIN 1 0 0")) is None
    # a matrix with numbers that are not integers is used once only: the components are made with the nearest integer
    # (twin.nint), where a third component would need the matrix twice
    laws, n = reflections.twin_laws(ins_of("TWIN 1.5 0 0 0 1 0 0 0 1"))
    assert n == 2 and laws[1][0][0] == 1.5
    assert reflections.twin_laws(ins_of("TWIN 1.5 0 0 0 1 0 0 0 1 3", "BASF 0.3 0.2")) is None
    assert reflections.twin_laws(ins_of("TWIN 0.5 0 0 0 1 0 0 0 -1 -4", "BASF 0.3 0.2 0.1")) is not None


# ---- a run of the command -----------------------------------------------------------------------------

INPUT = """TITL reflections P2(1)/c
CELL 0.71073 10.0 11.0 12.0 90.0 100.0 90.0
ZERR 4 0.001 0.001 0.001 0 0.01 0
LATT 1
SYMM -X,0.5+Y,0.5-Z
SFAC C N
UNIT 12 4
L.S. 0
MORE %(more)s
SHEL 100 %(shel)s
FVAR 1.0
C1 1 0.10000 0.20000 0.30000 11.0 0.030 0.030 0.030 0 0 0
N1 2 0.30000 0.05000 0.25000 11.0 0.030 0.030 0.030 0 0 0
C2 1 0.45000 0.35000 0.60000 11.0 0.030 0.030 0.030 0 0 0
HKLF 4
END
"""


def hkl_lines(cs, d_min):
    out = []
    for i, h in enumerate(miller.build_set(cs, anomalous_flag=True, d_min=d_min).indices()):
        out.append("%4d%4d%4d%8.2f%8.2f" % (*h, 30.0 + (i % 7), 3.0))
    # absent measurements, strong, 55 of them in the file after the allowed ones; two equivalents that disagree
    for i in range(55):
        out.append("%4d%4d%4d%8.2f%8.2f" % (0, 1 + 2 * (i % 5), 0, 40.0 + i, 1.0))
    out.append("%4d%4d%4d%8.2f%8.2f" % (2, 3, 1, 30.0, 3.0))
    out.append("%4d%4d%4d%8.2f%8.2f" % (-2, 3, -1, 130.0, 3.0))
    # beyond SHEL
    out.append("%4d%4d%4d%8.2f%8.2f" % (9, 9, 9, 3.0, 1.0))
    out.append("   0   0   0    0.00    0.00")
    return "\n".join(out) + "\n"


def run_input(tmp_path, more, shel="1.0"):
    (tmp_path / "t.ins").write_text(INPUT % {"more": more, "shel": shel})
    (tmp_path / "t.hkl").write_text(hkl_lines(P21_C, 1.2))
    out = io.StringIO()
    import os
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        job.run("t", threads=1, stream=out)
    finally:
        os.chdir(cwd)
    listing_text = (tmp_path / "t.lst").read_text(encoding="latin-1").splitlines()
    return out.getvalue(), listing_text


def section(lines):
    start = next(k for k, line in enumerate(lines) if "Why rejected" in line or "Reflections read" in line
                 or "Reflections outside" in line or "Systematically absent reflections" in line)
    stop = next(k for k, line in enumerate(lines) if "Unique reflections, of which" in line)
    return lines[start:stop]


def test_the_command_writes_the_reflection_sections(tmp_path):
    stdout, lines = run_input(tmp_path, 1)
    block = section(lines)
    assert block[0] == listing.WHY_REJECTED_HEADING
    assert sum(1 for line in block if "systematically absent but" in line) == 50
    assert listing.ETC in block
    assert any(line.endswith("Reflections outside SHEL resolution limits rejected") for line in block)
    assert any("Systematic absence violations" in line and line.split()[0] == "55" for line in block)
    assert not any("Inconsistent equivalents (first" in line for line in block)       # MORE 1: counted only
    assert any(line.split()[:1] == ["1"] and line.endswith("Inconsistent equivalents") for line in block)
    assert any("Systematic absence violations:   55    Bad equivalents:    1" in line for line in stdout.split("\n"))
    start = next(k for k, line in enumerate(lines) if "Reflection statistics for" in line)
    assert lines[start] == " Reflection statistics for all twin components combined (TWST 0 set)"
    assert lines[start - 3].startswith(" Maximum memory for data reduction")
    assert lines[start - 2] == "" and lines[start - 1] == ""


def test_the_command_with_more_three_lists_the_inconsistent_equivalents_and_the_resolution_rows(tmp_path):
    stdout, lines = run_input(tmp_path, 3)
    block = section(lines)
    assert any("resolution outside SHEL limits" in line for line in block)
    assert sum(1 for line in block if "systematically absent but" in line) == 55
    at = block.index(listing.INCONSISTENT_HEADING)
    assert block[at + 2].split()[:3] == ["2", "3", "1"] and block[at + 2].split()[5] == "3"
    assert listing.ETC not in block


def test_the_command_with_more_zero_has_no_rows_but_the_counts(tmp_path):
    stdout, lines = run_input(tmp_path, 0)
    block = section(lines)
    assert not any("Why rejected" in line for line in block)
    assert any(line.endswith("Systematically absent reflections rejected") or "Reflections outside SHEL" in line
               for line in block)
    assert any("Reflections read" in line for line in block)


def test_blank_lines_and_crlf_do_not_matter_to_the_sections(tmp_path):
    # the listing is written in text mode: splitlines() reads it the same on every platform
    stdout, lines = run_input(tmp_path, 1)
    raw = (tmp_path / "t.lst").read_bytes()
    assert b"\r\r" not in raw
    assert [line.rstrip("\r") for line in lines] == lines


# ---- the warnings -----------------------------------------------------------------------------------------

class Messages:
    def __init__(self):
        self.stars_written = []

    def stars(self, message):
        self.stars_written.append(message)


def warnings_of(report, ins, more):
    out = Messages()
    job._reflection_warnings(out, report, ins, more)
    return out.stars_written


def test_more_levels_that_were_not_seen_are_named():
    report = reflections.Report()
    for seen in (-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0):
        assert warnings_of(report, None, seen) == []
    for unseen, as_for in ((5.0, "MORE 3"), (-3.0, "MORE 3"), (1.5, "MORE 1"), (0.5, "MORE 0"), (-0.5, "MORE 0")):
        (message,) = warnings_of(report, None, unseen)
        assert "as for %s" % as_for in message and "not verified" in message
    # a MORE that is not a number (the word is unreadable) is written as MORE 1 and named too
    (message,) = warnings_of(report, None, float("nan"))
    assert "as for MORE 1" in message and "MORE nan" in message and "not verified" in message


def test_a_twin_law_other_than_the_inversion_is_not_named_for_incomplete_combined_counts():
    # (the counts of all the components together are those of the indices that the components make, T-2: nothing is unverified)
    ins = ins_of("TWIN 0 1 0 1 0 0 0 0 -1 -4", "BASF 0.3 0.2 0.1")
    report = reflections.Report(statistics=reflections.Statistics(1.0, (90, 90), (100, 200), (50, 50), (60, 100), None, None))
    assert warnings_of(report, ins, 1.0) == []


def test_an_inversion_twin_is_not_named():
    ins = ins_of("TWIN")
    report = reflections.Report(n_systematic_absences=5)
    assert warnings_of(report, ins, 1.0) == []


def statistics_with(**changes):
    values = dict(d_min=1.0, found_point=(100, 100), possible_point=(100, 200), found_laue=(50, 50),
                  possible_laue=(50, 100), friedel_found=None, friedel_possible=None)
    values.update(changes)
    return reflections.Statistics(**values)


def test_the_band_below_d_min_is_named_only_when_it_has_possible_reflections():
    report = reflections.Report(statistics=statistics_with())
    assert warnings_of(report, None, 1.0) == []
    report = reflections.Report(statistics=statistics_with(band_possible=(1, 1)))
    (message,) = warnings_of(report, None, 1.0)
    assert "1 (point group) and 1 (Laue group)" in message and "d(min)" in message
    assert "2.5e-06" in message and "SHELXL's limit is not verified" in message
    report = reflections.Report(statistics=statistics_with(band_possible=(3, 2)))
    assert "3 (point group) and 2 (Laue group)" in warnings_of(report, None, 1.0)[0]


def test_reflections_at_d_5_6_angstrom_are_named_only_when_there_are_some():
    assert warnings_of(reflections.Report(statistics=statistics_with()), None, 1.0) == []
    report = reflections.Report(statistics=statistics_with(n_at_cif_limit=2))
    (message,) = warnings_of(report, None, 1.0)
    assert "2 unique reflection(s) have d within a relative 1e-06 of 0.833A (5/6 A)" in message
    assert "counts only some" in message


def test_a_run_with_a_reflection_at_d_5_6_angstrom_and_a_missing_more_value_names_both(tmp_path):
    cs = crystal.symmetry(unit_cell=(5, 7, 9, 90, 90, 90), space_group_symbol="P222")
    ins = ("TITL t\nCELL 0.71073 5 7 9 90 90 90\nZERR 4 0.001 0.001 0.001 0 0 0\nLATT -1\nSYMM -X,-Y,Z\n"
           "SYMM X,-Y,-Z\nSFAC C\nUNIT 4\nL.S. 0\nMORE abc\nC1 1 0.1 0.2 0.3 11.0 0.03\nHKLF 4\nEND\n")
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text("".join("%4d%4d%4d%8.2f%8.2f\n" % (*h, 30.0, 3.0) for h in
                                            miller.build_set(cs, anomalous_flag=True, d_min=1.2).indices()))
    out = io.StringIO()
    import os
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        job.run("t", threads=1, stream=out)
    finally:
        os.chdir(cwd)
    text = (tmp_path / "t.lst").read_text(encoding="latin-1")
    for fragment in ("are written as for MORE 1 (SHELXL's lists for MORE nan are not verified)",
                     "1 unique reflection(s) have d within a relative 1e-06 of 0.833A (5/6 A)"):
        assert any(line.startswith(" ** Warning: ") and fragment in line for line in text.splitlines()), fragment
        assert fragment in out.getvalue()


# ---- a twin with a law other than the inversion keeps the absent reflections in the merging ---------------

def test_a_twin_composite_merges_the_absent_reflections_and_drops_them_afterwards():
    # P2(1)/c: 0 k 0 with k odd is absent.  Two measurements of (0 3 0), strong and weak, are an inconsistent
    # class and give R(int) a value; shelxl does not reject them, does not count them as violations, and the
    # merged data have only the allowed class
    rows = [((1, 1, 1), 20.0, 2.0), ((0, 3, 0), 60.0, 1.0), ((0, -3, 0), 1.5, 1.0)]
    fo, plain = prepare(rows)
    fo_t, twin = prepare(rows, twin_composite=True)
    assert plain.n_systematic_absences == 2 and plain.n_absence_violations == 1 and plain.r_int is None
    assert twin.n_systematic_absences == 0 and twin.n_absence_violations == 0 and twin.violation_rows == []
    assert twin.n_rejected == 0
    assert twin.r_int == pytest.approx(0.9512, abs=1e-4)           # 58.5 / 61.5, as shelxl's 0.9512
    assert twin.n_inconsistent == 1 and twin.inconsistent[0][:3] == (0, 3, 0)
    assert fo_t.size() == fo.size() == 1 and list(fo_t.indices()) == [(1, 1, 1)]
    assert list(fo_t.data()) == list(fo.data()) and list(fo_t.sigmas()) == list(fo.sigmas())      # the refinement's data
    assert twin.n_merged == 1 and twin.r_sigma == pytest.approx(plain.r_sigma)


def test_options_of_a_model_without_instructions_have_no_twin_composite():
    # the models of the iotbx path have no `ins`
    from types import SimpleNamespace
    settings = dict(merg=2, omit_s=-2.0, omit_two_theta=180.0, omit_hkl=[], shel=None, hklf_format=4,
                    hklf_scale=1.0, hklf_matrix=None)
    options = reflections.options_for(SimpleNamespace(reflection_settings=settings, ins=None))
    assert options.twin_composite is False
    twin = SimpleNamespace(reflection_settings=settings, ins=ins_of("TWIN 0 1 0 1 0 0 0 0 -1 2", "BASF 0.3"))
    assert reflections.options_for(twin).twin_composite is True


# ---- R(sigma): the merged intensities as the OMIT s clipping leaves them (step L-6s) ---------------------

def test_r_sigma_is_the_sum_of_sigma_over_the_sum_of_the_clipped_intensities():
    # OMIT -2 (the default) puts a reflection below -sigma at -sigma: -5 +- 2 stands at -2, so that
    # R(sigma) = (2 + 2) / (10 - 2), not (2 + 2) / (10 - 5)
    rows = [((1, 1, 1), 10.0, 2.0), ((2, 1, 1), -5.0, 2.0)]
    fo, report = prepare(rows)
    assert report.r_sigma == pytest.approx(0.5)
    assert list(fo.data()) == [10.0, -2.0]               # the refinement's data are the clipped ones
    assert report.n_clipped == 1
    # the threshold is s sigma / 2: with -4 it is -2 sigma = -4, where -5 is put and -3 stays
    assert prepare(rows, omit_s=-4.0)[1].r_sigma == pytest.approx(4 / 6)
    assert prepare([rows[0], ((2, 1, 1), -3.0, 2.0)], omit_s=-4.0)[1].r_sigma == pytest.approx(4 / 7)
    # 0 clips at zero
    assert prepare(rows, omit_s=0.0)[1].r_sigma == pytest.approx(4 / 10)


def test_r_sigma_clips_the_merged_values_not_the_measurements():
    # two weak measurements, -8 +- 1 and -6 +- 1: mean -7, internal sigma 1 (the larger one).  Clipped after
    # the merging the class stands at -1 with sigma 1: (1 + 2) / (-1 + 20).  Clipped before it, both
    # measurements stand at -1 and the class has the external sigma 0.7071: (0.7071 + 2) / (-1 + 20), which
    # SHELXL's listings do not agree with (docs/findings/listing-reflections.md, section 11)
    rows = [((1, 1, 1), -8.0, 1.0), ((1, -1, 1), -6.0, 1.0), ((2, 1, 1), 20.0, 2.0)]
    fo, report = prepare(rows)
    assert report.n_merged == 2
    assert report.r_sigma == pytest.approx((1.0 + 2.0) / (-1.0 + 20.0))
    assert report.r_sigma != pytest.approx((math.sqrt(0.5) + 2.0) / (-1.0 + 20.0), rel=1e-3)


def test_r_sigma_is_negative_when_the_clipped_intensities_sum_below_zero_and_none_at_zero():
    # -10 +- 1 stands at -1: R(sigma) = 1 / -1; shelxl prints it, `R(sigma) =-1.0000`
    negative = prepare([((1, 1, 1), -10.0, 1.0)])[1].r_sigma
    assert negative == pytest.approx(-1.0)
    assert prepare([((1, 1, 1), -10.0, 1.0)], omit_s=0.0)[1].r_sigma is None      # a zero sum
    assert listing.friedel_merging(0.0, negative, False) == (
        " R(int) = 0.0000     R(sigma) =-1.0000      Friedel opposites merged")
    assert listing.data(4816, 0, 0.0, -1.5376) == (
        " Data:    4816 unique,      0 suppressed   R(int) = 0.0000   R(sigma) =-1.5376")


def test_the_lines_of_r_sigma_keep_the_form_for_a_positive_value():
    assert listing.friedel_merging(0.0428, 0.0417, True) == (
        " R(int) = 0.0428     R(sigma) = 0.0417      Friedel opposites not merged")
    assert listing.data(2661, 0, 0.0, 0.0547) == (
        " Data:    2661 unique,      0 suppressed   R(int) = 0.0000   R(sigma) = 0.0547")
