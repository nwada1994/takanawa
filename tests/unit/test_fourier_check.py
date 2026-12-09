"""The comparison of the Highest peak and Deepest hole lines with shelxl's
(takanawa.dev.fourier_check): what it lets through (spec §2, D-39).

A peak of takanawa's that is not shelxl's peak may be accepted as a swap of two peaks
of the same printed height, but only where it is a real peak itself and its atom and
distance are right.  The tests give the comparison made-up lines and a made-up map,
so that a comparison that lets everything through fails here."""

import itertools

import numpy as np
import pytest
from cctbx import uctbx

from takanawa import fourier
from takanawa.dev import fourier_check as fc
from takanawa.shelx import build

# a 10 A cube, so that a distance is 10 times a fractional difference; A1 sits 0.5 A
# above the point (0.4, 0.4, 0.4) and B1 1.0 A above (0.1, 0.1, 0.1)
CUBE = """TITL t
CELL 0.71073 10 10 10 90 90 90
LATT -1
SFAC C
UNIT 2
FVAR 1.0
A1 1 0.4 0.4 0.45 11.0 0.03
B1 1 0.1 0.1 0.2 11.0 0.03
HKLF 4
END
"""
S_POS = (0.1, 0.1, 0.1)         # shelxl's peak: 1.0 A from B1
T_POS = (0.4, 0.4, 0.4)         # takanawa's: 0.5 A from A1


@pytest.fixture(scope="module")
def xs():
    return build.build(CUBE).xray_structure


def line(kind, height, frac, distance, atom):
    return fc.Line(kind, height, frac, distance, atom)


def map_with(xs, *peaks):
    """real_peak(kind, frac) of a made-up map whose only extrema are `peaks`
    ((kind, height, frac)): the one within 1.5 A of the point, as the extremum among the
    nodes around it."""
    uc = xs.unit_cell()

    def real_peak(kind, frac):
        for k, height, where in peaks:
            if k == kind and uc.distance(frac, where) < 1.5:
                return fourier.Peak(height=height, frac=where, node=(0, 0, 0))
        return None
    return real_peak


def row_of(xs, s, t, **kwargs):
    row, = [r for r in fc.compare_lines({s.kind: s}, {t.kind: t}, xs, **kwargs) if r.shelxl is not None]
    return row


def highest(height, frac, distance, atom):
    return line("Highest peak", height, frac, distance, atom)


def test_a_peak_where_the_map_has_none_is_not_a_swap(xs):
    """shelxl's peak is real, takanawa reports another position of the same height,
    where the map has no peak: not a swap, whichever map is used."""
    s, t = highest(1.00, S_POS, 1.0, "B1"), highest(1.00, T_POS, 0.5, "A1")
    only_shelxl = map_with(xs, ("Highest peak", 1.00, S_POS))
    for shelxl_in_map in (True, False):
        row = row_of(xs, s, t, real_peak=only_shelxl, shelxl_in_map=shelxl_in_map)
        assert not row.swapped and not row.ok, (shelxl_in_map, row)
    # no map and no list of peaks either
    assert not row_of(xs, s, t).ok
    # a list of shelxl's Q peaks that has the peak at shelxl's position only
    assert not row_of(xs, s, t, peaks=[(1.00, S_POS)]).ok


def test_a_swap_to_a_real_peak_of_the_same_height_is_accepted(xs):
    s, t = highest(1.00, S_POS, 1.0, "B1"), highest(1.00, T_POS, 0.5, "A1")
    both = map_with(xs, ("Highest peak", 1.00, S_POS), ("Highest peak", 1.01, T_POS))
    for shelxl_in_map in (True, False):
        row = row_of(xs, s, t, real_peak=both, shelxl_in_map=shelxl_in_map)
        assert row.swapped and row.ok, row
        assert row.partner == (1.01, T_POS)
    # or by shelxl's own list of Q peaks (the highest peak only)
    row = row_of(xs, s, t, peaks=[(1.00, S_POS), (1.01, T_POS), (0.80, (0.7, 0.7, 0.7))])
    assert row.swapped and row.ok


def test_a_swap_needs_the_same_printed_height(xs):
    s, t = highest(1.00, S_POS, 1.0, "B1"), highest(1.00, T_POS, 0.5, "A1")
    other = map_with(xs, ("Highest peak", 1.00, S_POS), ("Highest peak", 1.03, T_POS))
    assert not row_of(xs, s, t, real_peak=other).swapped
    assert not row_of(xs, s, t, peaks=[(1.03, T_POS)]).swapped
    # the Q peak list does not tell holes
    hole_s = line("Deepest hole", -1.00, S_POS, 1.0, "B1")
    hole_t = line("Deepest hole", -1.00, T_POS, 0.5, "A1")
    assert not row_of(xs, hole_s, hole_t, peaks=[(-1.00, T_POS)]).swapped
    both = map_with(xs, ("Deepest hole", -1.00, S_POS), ("Deepest hole", -1.01, T_POS))
    assert row_of(xs, hole_s, hole_t, real_peak=both).ok


def test_shelxl_peak_must_be_in_our_map_when_the_map_is_ours(xs):
    """In the comparison made from shelxl's own .fcf the map is ours: if shelxl's peak is
    not found in it, the lines do not agree, however well takanawa's peak is a peak."""
    s, t = highest(1.00, S_POS, 1.0, "B1"), highest(1.00, T_POS, 0.5, "A1")
    only_takanawa = map_with(xs, ("Highest peak", 1.00, T_POS))
    assert not row_of(xs, s, t, real_peak=only_takanawa, shelxl_in_map=True).ok
    # in the comparison of the two programs shelxl's line is shelxl's own output
    assert row_of(xs, s, t, real_peak=only_takanawa, shelxl_in_map=False).ok


@pytest.mark.parametrize("atom, distance, ok", [
    ("A1", 0.50, True), ("a1", 0.50, True),     # the case of the atom name does not matter
    ("A1", 0.52, True), ("A1", 0.475, True), ("A1", 0.53, False),   # 0.025 A
    ("B1", 0.50, False), ("ZZ9", 0.50, False),
    ("A1", 99.0, False),
])
def test_a_swap_does_not_excuse_the_atom_or_the_distance(xs, atom, distance, ok):
    """The partner is a real peak 0.5 A from A1.  The name and the distance in
    takanawa's brackets are checked against it."""
    s = highest(1.00, S_POS, 1.0, "B1")
    t = highest(1.00, T_POS, distance, atom)
    both = map_with(xs, ("Highest peak", 1.00, S_POS), ("Highest peak", 1.00, T_POS))
    row = row_of(xs, s, t, real_peak=both)
    assert row.swapped
    assert row.ok is ok, row


def test_a_peak_at_the_same_position_still_needs_the_atom_and_the_distance(xs):
    s = highest(1.00, S_POS, 1.0, "B1")
    assert row_of(xs, s, highest(1.00, S_POS, 1.01, "B1")).ok
    assert not row_of(xs, s, highest(1.00, S_POS, 1.0, "A1")).ok
    assert not row_of(xs, s, highest(1.00, S_POS, 1.04, "B1")).ok
    # and the height
    assert not row_of(xs, s, highest(1.03, S_POS, 1.0, "B1")).ok


def test_a_row_without_a_distance_is_not_ok_and_can_be_printed(xs):
    s = highest(1.00, S_POS, 1.0, "B1")
    row = row_of(xs, s, highest(1.00, S_POS, 1.0, "B1"))
    assert row.ok
    assert "ok" in fc.format_rows("t", [row])
    row.d_distance = None
    assert not row.ok
    assert "dd ?" in fc.format_rows("t", [row])


def test_the_extremum_near_a_point_is_found_only_at_a_real_peak():
    grid = fourier.Grid.lattice(2, n_step=(40, 50, 50), first=(0, 0, 0), count=(9, 9, 9))
    index = np.indices((9, 9, 9)).astype(float)
    bump = 5.0 - 0.5 * ((index[0] - 4.2) ** 2 + (index[1] - 3.9) ** 2 + (index[2] - 4.0) ** 2)
    # the point is the bump's position: found, and refined between the nodes
    frac = (grid.start[1] + 3.9 * grid.step[1], grid.start[2] + 4.0 * grid.step[2],
            grid.start[0] + 4.2 * grid.step[0])
    peak = fourier.extremum_near(bump, grid, frac)
    assert peak is not None and peak.node == (4, 4, 4)
    # the same point of a map that only rises (a slope, no peak): not a peak
    slope = index[0] + 2.0 * index[1] + 3.0 * index[2]
    assert fourier.extremum_near(slope, grid, frac) is None
    # a hole is the extremum of the negative map
    assert fourier.extremum_near(-bump, grid, frac, sign=-1) is not None
    assert fourier.extremum_near(slope, grid, frac, sign=-1) is None


# ---------------------------------------------------------------- the nearest atom

SKEW = """TITL t
CELL 0.71073 5 50 10 90 90 5
LATT -1
SFAC C
UNIT 2
FVAR 1.0
C1 1 0.0 0.49 0.0 11.0 0.03
C2 1 0.0 0.0 0.3 11.0 0.03
HKLF 4
END
"""


def brute_force(unit_cell, delta, reach=((-60, 60), (-8, 8), (-8, 8))):
    """The shortest length of delta + t over a wide range of translations t."""
    shifts = np.array(list(itertools.product(*[range(a, b + 1) for a, b in reach])), dtype=float)
    ortho = np.array(unit_cell.orthogonalization_matrix()).reshape(3, 3)
    cart = (np.asarray(delta, dtype=float) + shifts) @ ortho.T
    return float(np.sqrt((cart ** 2).sum(axis=1).min()))


def test_the_nearest_atom_is_found_in_an_oblique_cell():
    """The cell has a 5 degree angle between a and b: the nearest image of C1 (0, 0.49, 0)
    from the origin is 5 cells away along a, 2.2 A, not the 19.5 A that the nearest
    of the translations -1, 0, 1 gives; C2 is 3.0 A."""
    xs = build.build(SKEW).xray_structure
    distance, label = fourier.nearest_atom((0.0, 0.0, 0.0), xs)
    assert label == "C1"
    assert distance == pytest.approx(2.2154, abs=1e-3)
    assert distance == pytest.approx(brute_force(xs.unit_cell(), (0.0, -0.49, 0.0)), abs=1e-9)
    d = fourier.image_distances((0.0, 0.0, 0.0), [(0.0, 0.49, 0.0), (0.0, 0.0, 0.3)],
                                xs.space_group(), xs.unit_cell())
    assert d == pytest.approx([2.2154, 3.0], abs=1e-3)


@pytest.mark.parametrize("cell", [(5, 50, 10, 90, 90, 5), (8, 9, 40, 70, 80, 120), (20, 6, 7, 90, 150, 90),
                                  (10, 11, 12, 90, 100, 90)])
def test_the_shortest_length_is_the_brute_force_one(cell):
    rng = np.random.default_rng(7)
    uc = uctbx.unit_cell(cell)
    for _ in range(10):
        delta = rng.uniform(-0.5, 0.5, size=(3, 3))
        found = fourier.shortest_length(delta, uc)
        best = min(brute_force(uc, row, ((-45, 45), (-6, 6), (-6, 6))) for row in delta)
        assert found == pytest.approx(best, abs=1e-9)


def test_a_swap_compares_the_height_with_the_partner(xs):
    """After a swap takanawa's height is that of the other peak: shelxl 1.00 here, a
    real peak of 0.99 at takanawa's position, takanawa printing 1.02 for it is 0.03 off."""
    s = highest(1.00, S_POS, 1.0, "B1")
    for height, ok in ((1.02, False), (1.01, True), (0.97, True), (0.96, False)):
        row = row_of(xs, s, highest(height, T_POS, 0.5, "A1"), peaks=[(0.99, T_POS)])
        assert row.swapped and row.ok is ok, (height, row)
        assert row.d_height == pytest.approx(height - 0.99)


@pytest.mark.parametrize("field", ["height", "distance"])
def test_nan_is_not_a_match(xs, field):
    s = highest(1.00, S_POS, 1.0, "B1")
    values = dict(height=1.00, distance=1.0)
    values[field] = float("nan")
    t = highest(values["height"], S_POS, values["distance"], "B1")
    row = row_of(xs, s, t)
    assert not row.ok
    # nor within the limits of a KNOWN entry
    known = {("x", "Highest peak"): (0.5, 0.5, 0.5, None, "test")}
    assert fc.check_known(known, "x", [row, fc.Row("Deepest hole", None, None)])[0][0] == "Highest peak"


def test_nan_in_the_printed_line_is_read_and_fails(xs):
    lines = fc.parse("Highest peak    nan  at  0.1000  0.1000  0.1000  [  1.00 A from B1 ]")
    assert np.isnan(lines["Highest peak"].height)
    s = highest(1.00, S_POS, 1.0, "B1")
    assert not row_of(xs, s, lines["Highest peak"]).ok


def test_the_atoms_of_a_swap_are_those_of_shelxl_refined_model():
    """analyse() takes the nearest atom of a swapped peak from shelxl's .res, not from
    the input: A1 moves from 0.5 A to 1.0 A above takanawa's position."""
    res = CUBE.replace("A1 1 0.4 0.4 0.45", "A1 1 0.4 0.4 0.50").replace(
        "END\n", "END\nQ1    1   0.4000  0.4000  0.4000  11.00000  0.05    1.00\n")
    shelxl_out = "Highest peak    1.00  at  0.1000  0.1000  0.1000  [  1.00 A from B1 ]\n"
    for distance, ok in (("0.50", False), ("1.00", True)):
        takanawa_out = ("Highest peak    1.00  at  0.4000  0.4000  0.4000  [  %s A from A1 ]\n"
                        % distance)
        out = {"shelxl": (shelxl_out, ""), "takanawa": (takanawa_out, ""), "shelxl_res": res}
        rows, xs, _ = fc.analyse(out, CUBE)
        row, = [r for r in rows if r.kind == "Highest peak"]
        assert row.swapped and row.ok is ok, (distance, row)
        a1 = [sc for sc in xs.scatterers() if sc.label.upper() == "A1"][0]
        assert a1.site[2] == pytest.approx(0.50)


# ---------------------------------------------------------------- the height tolerance (D-47)

@pytest.mark.parametrize("shelxl, limit", [(0.30, 0.02), (-0.50, 0.02), (1.00, 0.02), (1.50, 0.03),
                                           (-4.49, 0.0898), (18.95, 0.379), (0.0, 0.02)])
def test_the_height_may_differ_by_0_02_or_2_percent_of_shelxls_whichever_is_more(shelxl, limit):
    assert fc.height_tolerance(shelxl) == pytest.approx(limit)


def test_a_strong_peak_may_be_2_percent_off(xs):
    s = highest(8.07, S_POS, 1.0, "B1")
    for height, ok in ((8.07, True), (7.92, True), (8.23, True), (7.90, False), (8.24, False)):
        row = row_of(xs, s, highest(height, S_POS, 1.0, "B1"))
        assert row.ok is ok, (height, row)
    # a weak one only by 0.02
    s = highest(0.50, S_POS, 1.0, "B1")
    assert row_of(xs, s, highest(0.52, S_POS, 1.0, "B1")).ok
    assert not row_of(xs, s, highest(0.53, S_POS, 1.0, "B1")).ok


# ---------------------------------------------------------------- the Q peak lists

def q(name, height, frac, occupancy=1.0):
    return fc.QLine(name, height, frac, occupancy)


def spread(heights):
    """Peaks at 1 A intervals along x in the 10 A cube, one for each of `heights`."""
    return [q("Q%d" % (k + 1), h, (0.05 + 0.1 * k, 0.5, 0.5)) for k, h in enumerate(heights)]


def test_equal_lists_agree(xs):
    a = spread([5.0, 3.0, 1.0, 0.5])
    result = fc.compare_peak_lists(a, [fc.QLine(p.name, p.height, p.frac, p.occupancy) for p in a], xs)
    assert result.ok and result.pairs == [(0, 0), (1, 1), (2, 2), (3, 3)]
    assert result.at_same_place == 4 and result.misordered == []


def test_a_missing_peak_in_the_middle_is_one_miss_not_a_shift_of_the_rest(xs):
    """takanawa lacks shelxl's second peak and ends with another: every later peak is at another
    rank, which is not an error of its own."""
    a = spread([5.0, 3.0, 1.0, 0.5])
    b = [q("Q1", 5.0, a[0].frac), q("Q2", 1.0, a[2].frac), q("Q3", 0.5, a[3].frac),
         q("Q4", 0.3, (0.95, 0.5, 0.5))]
    result = fc.compare_peak_lists(a, b, xs)
    assert not result.ok
    assert result.only_shelxl == [1] and result.only_takanawa == [3] and result.n_wrong == 1
    assert result.out_of_order == 2 and result.misordered == []


def test_peaks_of_the_same_printed_height_may_come_in_the_other_order(xs):
    a = spread([5.0, 1.01, 1.00, 0.5])
    b = [q("Q1", 5.0, a[0].frac), q("Q2", 1.00, a[2].frac), q("Q3", 1.01, a[1].frac), q("Q4", 0.5, a[3].frac)]
    result = fc.compare_peak_lists(a, b, xs)
    assert result.ok and result.out_of_order == 2


def test_peaks_of_other_heights_may_not_come_in_the_other_order(xs):
    a = spread([5.0, 1.10, 1.00, 0.5])
    b = [q("Q1", 5.0, a[0].frac), q("Q2", 1.00, a[2].frac), q("Q3", 1.10, a[1].frac), q("Q4", 0.5, a[3].frac)]
    result = fc.compare_peak_lists(a, b, xs)
    assert not result.ok and result.misordered == [(1, 2)] and result.n_wrong == 0


@pytest.mark.parametrize("heights, allowed", [
    ([-1.0, -0.5], False),
    ([-1.01, -1.00], True),
    ([1.0, -1.0], False),
])
def test_signed_peak_lists_require_order_except_for_equal_signed_heights(xs, heights, allowed):
    a = spread(heights)
    result = fc.compare_peak_lists(a, list(reversed(a)), xs)
    assert result.n_wrong == 0
    assert result.ok is allowed
    assert result.misordered == ([] if allowed else [(0, 1)])


def test_opposite_signs_at_the_cut_are_not_equal_printed_heights(xs):
    a = spread([2.0, 1.0, -1.0])
    result = fc.compare_peak_lists(a, [a[0], a[2], a[1]], xs, count=2)
    assert not result.ok and result.n_wrong == 1
    assert result.tied_at_cut == []


def test_a_peak_is_paired_only_within_the_position_the_height_and_the_occupancy(xs):
    a = [q("Q1", 5.00, (0.5, 0.5, 0.5), 0.5)]
    def check(**kwargs):
        peak = dict(name="Q1", height=5.00, frac=(0.5, 0.5, 0.5), occupancy=0.5)
        peak.update(kwargs)
        return fc.compare_peak_lists(a, [fc.QLine(**peak)], xs)
    assert check().ok
    assert check(frac=(0.501, 0.5, 0.5)).ok                    # 0.01 A
    assert not check(frac=(0.503, 0.5, 0.5)).ok                # 0.03 A
    assert check(height=5.10).ok                               # 2 % of 5.00 is 0.10
    assert not check(height=5.11).ok
    assert not check(occupancy=1.0).ok
    far = check(height=5.50)
    assert not far.ok and far.at_same_place == 1 and far.max_d_height_same_place == pytest.approx(0.5)


def test_a_peak_at_another_copy_of_the_same_point_is_the_same_peak(xs):
    """A lattice translation, and in P-1 the inversion image, give the same point of the crystal."""
    a = [q("Q1", 1.0, (0.2, 0.3, 0.4))]
    result = fc.compare_peak_lists(a, [q("Q1", 1.0, (1.2, 0.3, -0.6))], xs)
    assert result.ok and result.copies == 1
    centric = build.build(CUBE.replace("LATT -1", "LATT 1")).xray_structure
    result = fc.compare_peak_lists(a, [q("Q1", 1.0, (-0.2, -0.3, -0.4))], centric)
    assert result.ok and result.copies == 1
    assert not fc.compare_peak_lists(a, [q("Q1", 1.0, (-0.2, -0.3, -0.4))], xs).ok


def test_different_numbers_of_peaks_never_agree(xs):
    a = spread([5.0, 3.0])
    assert not fc.compare_peak_lists(a, a[:1], xs).ok
    assert not fc.compare_peak_lists(a[:1], a, xs).ok


def test_the_q_lines_of_a_res_are_read_with_the_occupancy_and_negative_heights():
    text = ("END\n\nREM Highest difference peak  8.152,  deepest hole -0.668,  1-sigma level  0.208\n"
            "Q1    1   0.1018  0.2004  0.1196  11.00000  0.05    8.15\n"
            "Q2    1   0.3333  0.6667 -0.0053  10.33333  0.05   -0.67\n")
    lines = fc.q_lines(text)
    assert [(l.name, l.height, l.frac, l.occupancy) for l in lines] == [
        ("Q1", 8.15, (0.1018, 0.2004, 0.1196), 1.0), ("Q2", -0.67, (0.3333, 0.6667, -0.0053), pytest.approx(0.33333))]
    assert fc.rem_peak(text) == (8.152, -0.668, 0.208)
    stars = "REM Highest difference peak*******,  deepest hole*******,  1-sigma level  0.000"
    assert fc.rem_peak(stars) == (None, None, 0.0)
    assert fc.rem_peak("END\n") is None


@pytest.mark.parametrize("allow_missing_end", [False, True])
def test_q_atoms_before_end_are_not_difference_peaks(allow_missing_end):
    atom = "Q1 1 0.1 0.2 0.3 11 0.05 0.9\n"
    prefix = atom + "HKLF 4\n" + atom + " END\nREM END\n" + atom
    assert fc.q_lines(prefix, allow_missing_end=allow_missing_end) == []
    peak = "Q2 1 0.4 0.5 0.6 11 0.05 0.8\n"
    lines = fc.q_lines(prefix + "end ! finished model\n" + peak,
                       allow_missing_end=allow_missing_end)
    assert [(q.name, q.height) for q in lines] == [("Q2", 0.8)]


MAP_REM = "REM Highest difference peak  1.995,  deepest hole -0.342,  1-sigma level  0.140\n"
Q_ATOM = "Q1 1 0.1 0.2 0.3 11 0.05 0.9\n"
Q_TAIL = "Q2 1 0.4 0.5 0.6 11 0.05 0.8\n"


def test_missing_end_requires_explicit_permission_and_a_map_summary_after_hklf():
    text = Q_ATOM + MAP_REM + "HKLF 4\n" + Q_ATOM + MAP_REM + Q_TAIL
    assert fc.q_lines(text) == []
    assert [(q.name, q.height) for q in fc.q_lines(text, allow_missing_end=True)] == [("Q2", 0.8)]
    # An explicit END remains authoritative, even if a map-like REM precedes it.
    assert fc.q_lines(text + "END\n", allow_missing_end=True) == []


@pytest.mark.parametrize("text", ["", Q_ATOM, MAP_REM + Q_TAIL,
                                   "HKLF 4\n" + Q_ATOM,
                                   MAP_REM + "HKLF 4\n" + Q_TAIL,
                                   " HKLF 4\n" + MAP_REM + Q_TAIL,
                                   "HKLF 4 =\n " + MAP_REM + Q_TAIL,
                                   "HKLF 4\n" + MAP_REM.replace("1.995", "nan") + Q_TAIL,
                                   "HKLF 4\n" + MAP_REM.replace("1.995", "*******") + Q_TAIL,
                                   "HKLF 4\n" + MAP_REM[:30]])
def test_missing_end_does_not_turn_empty_or_incomplete_prefixes_into_peaks(text):
    assert fc.q_lines(text, allow_missing_end=True) == []


def test_fragment_q_atoms_and_fragment_hklf_are_not_a_missing_end_peak_section():
    fragment = "FRAG 17 1 1 1 90 90 90\nHKLF 4\n" + MAP_REM + Q_ATOM + "FEND\n"
    assert fc.q_lines(fragment + MAP_REM + Q_TAIL, allow_missing_end=True) == []
    text = fragment + Q_ATOM + "HKLF 4\n" + MAP_REM + Q_TAIL
    assert [q.name for q in fc.q_lines(text, allow_missing_end=True)] == ["Q2"]
    # A fragment cannot extend a tail either, even after a real map summary.
    assert fc.q_lines("HKLF 4\n" + MAP_REM + fragment, allow_missing_end=True) == []
    assert [q.name for q in fc.q_lines(text + fragment, allow_missing_end=True)] == ["Q2"]


def test_the_rem_line_is_compared_in_the_height_tolerance_and_the_sigma_in_3_percent():
    def rem(h, d, s):
        return "REM Highest difference peak%7.3f,  deepest hole%7.3f,  1-sigma level%7.3f\n" % (h, d, s)
    base = rem(8.152, -0.668, 0.208)
    assert fc.compare_rem(base, rem(8.152, -0.668, 0.208)) == []
    assert fc.compare_rem(base, rem(8.310, -0.680, 0.214)) == []          # 1.9 %, 0.012, 2.9 %
    problems = fc.compare_rem(base, rem(8.330, -0.700, 0.215))
    assert len(problems) == 3
    assert fc.compare_rem("END\n", "END\n") == []
    assert fc.compare_rem(base, "END\n") != []


def test_a_known_entry_allows_what_it_says_and_no_more(xs):
    a = spread([5.0, 3.0, 1.0, 0.5])
    b = [q("Q1", 5.0, a[0].frac), q("Q2", 1.0, a[2].frac), q("Q3", 0.5, a[3].frac), q("Q4", 0.3, (0.95, 0.5, 0.5))]
    result = fc.compare_peak_lists(a, b, xs)
    assert fc.check_known_list({}, "s", result) == ["the Q peak list differs and is not in KNOWN"]
    assert fc.check_known_list({"s": (1, 0, 0.0, 0.0, "test")}, "s", result) == []
    assert fc.check_known_list({"s": (0, 0, 0.0, 0.0, "test")}, "s", result) != []
    # a list that agrees is a warning when it is still in KNOWN
    with pytest.warns(UserWarning, match="take it out"):
        assert fc.check_known_list({"s": (1, 0, 0.0, 0.0, "test")}, "s",
                                   fc.compare_peak_lists(a, a, xs)) == []


def test_all_twenty_unmatched_peaks_cannot_hide_arbitrary_regressions(xs):
    a = [q("Q%d" % (i + 1), 5.0, (0.1 + 0.2 * (i % 4), 0.1 + 0.18 * (i // 4), 0.5))
         for i in range(20)]
    b = [q(p.name, 5.2, (p.frac[0], p.frac[1], 0.53)) for p in a]
    count_only = {"s": (20, 0, 0, 0, "known map difference")}
    offsets = {"s": (tuple(range(1, 21)),
                     [(i + 1, (0, 0, 0.3), 0.2, 1.0, i + 1) for i in range(20)])}
    result = fc.compare_peak_lists(a, b, xs)
    assert result.n_wrong == 20 and fc.check_known_list(count_only, "s", result) == []
    assert fc.check_known_peak_offsets(offsets, "s", result, xs) == []
    for changed in [q("Q1", 5.2, (0.1, 0.1, 0.54)),
                    q("Q1", 6.0, b[0].frac), q("Q1", 5.2, b[0].frac, 0.5)]:
        worse = fc.compare_peak_lists(a, [changed] + b[1:], xs)
        assert fc.check_known_list(count_only, "s", worse) == []
        assert fc.check_known_peak_offsets(offsets, "s", worse, xs) != []


def test_a_known_peak_offset_accepts_another_crystal_copy(xs):
    a = [q("Q1", 5.0, (0.2, 0.3, 0.4))]
    b = [q("Q1", 5.2, (1.23, -0.7, 0.4))]
    result = fc.compare_peak_lists(a, b, xs)
    offsets = {"s": ((1,), [(1, (0.3, 0, 0), 0.2, 1.0, 1)])}
    assert fc.check_known_peak_offsets(offsets, "s", result, xs) == []


def test_nonfinite_peaks_cannot_pass_a_twenty_peak_known_allowance(xs):
    a = spread([5.0])
    b = [q("Q1", float("nan"), (0.1, 0.2, 0.3))]
    result = fc.compare_peak_lists(a, b, xs)
    assert fc.check_known_list({"s": (20, 0, 1, 1, "test")}, "s", result) == ["non-finite Q peak"]


def test_known_rem_errors_are_bounded_numerically():
    def rem(a, b, c):
        return "REM Highest difference peak %.3f,  deepest hole %.3f,  1-sigma level %.3f" % (a, b, c)
    ref = rem(1.0, -1.0, 0.1)
    known = {"s": (0.2, -0.3, 0.02)}
    assert fc.check_known_rem_offsets(known, "s", ref, rem(1.2, -1.3, 0.12)) == []
    for bad in [rem(2.0, -1.3, 0.12), rem(1.2, -2.0, 0.12), rem(1.2, -1.3, 1.2),
                rem(float("nan"), -1.3, 0.12)]:
        assert fc.check_known_rem_offsets(known, "s", ref, bad) != []


@pytest.mark.parametrize("heights, accepted", [([20.0 - i for i in range(20)], False),
                                              ([5.0] * 20, True),
                                              ([5.0 + 0.01 * (i % 2) for i in range(20)], True),
                                              ([5.0 + 0.02 * (i % 2) for i in range(20)], False)])
def test_known_offsets_preserve_order_except_for_equal_printed_heights(xs, heights, accepted):
    a = [q("Q%d" % (i + 1), h, (0.1 + 0.2 * (i % 4), 0.1 + 0.18 * (i // 4), 0.5))
         for i, h in enumerate(heights)]
    b = [q(p.name, p.height + 0.5, (p.frac[0], p.frac[1], 0.53)) for p in a]
    offsets = {"s": (tuple(range(1, 21)),
                     [(i + 1, (0, 0, 0.3), 0.5, 1.0, i + 1) for i in range(20)])}
    original = fc.compare_peak_lists(a, b, xs)
    assert fc.check_known_peak_offsets(offsets, "s", original, xs) == []
    reversed_list = fc.compare_peak_lists(a, list(reversed(b)), xs)
    assert reversed_list.n_wrong == 20
    assert fc.check_known_list({"s": (20, 0, 0, 0, "test")}, "s", reversed_list) == []
    assert (fc.check_known_peak_offsets(offsets, "s", reversed_list, xs) == []) is accepted


def test_a_known_unmatched_peak_cannot_jump_across_a_matched_peak_of_another_height(xs):
    a = spread([5.0, 3.0])
    wrong = q("Q1", 5.5, (a[0].frac[0], 0.5, 0.53))
    offsets = {"s": ((1,), [(1, (0, 0, 0.3), 0.5, 1.0, 1)])}
    assert fc.check_known_peak_offsets(offsets, "s", fc.compare_peak_lists(a, [wrong, a[1]], xs), xs) == []
    assert fc.check_known_peak_offsets(offsets, "s", fc.compare_peak_lists(a, [a[1], wrong], xs), xs) != []


@pytest.mark.parametrize("recorded, tested, accepted", [((1.52, 1.50), (1.51, 1.51), False),
                                                       ((1.50, 1.50), (1.49, 1.51), True)])
def test_known_order_uses_recorded_heights_rather_than_new_ties(xs, recorded, tested, accepted):
    a = spread([h - 0.5 for h in recorded])
    b = [q(p.name, tested[i], (p.frac[0], 0.5, 0.53)) for i, p in enumerate(a)]
    offsets = {"s": ((1, 2), [(i + 1, (0, 0, 0.3), 0.5, 1.0, i + 1) for i in range(2)])}
    result = fc.compare_peak_lists(a, list(reversed(b)), xs)
    assert (fc.check_known_peak_offsets(offsets, "s", result, xs) == []) is accepted


@pytest.mark.parametrize("field", range(3))
@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
@pytest.mark.parametrize("side", ["shelxl", "takanawa"])
def test_nonfinite_rem_fields_fail_with_or_without_a_known_profile(field, bad, side):
    def rem(values):
        return "REM Highest difference peak %s,  deepest hole %s,  1-sigma level %s" % tuple(values)
    good = rem([1.0, -1.0, 0.1])
    values = [1.0, -1.0, 0.1]
    values[field] = bad
    left, right = (rem(values), good) if side == "shelxl" else (good, rem(values))
    assert fc.compare_rem(left, right) != []
    assert fc.check_known_rem_offsets({}, "s", left, right) != []
    assert fc.check_known_rem_offsets({"s": (0, 0, 0)}, "s", left, right) != []


# ---------------------------------------------------------------- the grid shelxl chose

LST_GRID = """
 FMAP and GRID set by program

 FMAP   2   3  17
 GRID    -1.191  -2  -2     1.190   2   2

 R1 =  0.0213 for   1051 unique reflections after merging for Fourier
"""


def test_the_grid_shelxl_printed_is_made_into_instructions():
    assert fc.grid_instructions(LST_GRID) == ["FMAP 2 3 17", "GRID -1.191 -2 -2 1.190 2 2"]
    assert fc.grid_instructions(" FMAP 2\n PLAN 20\n") is None
    # a negative layer count (103-node sections) is kept
    assert fc.grid_instructions(LST_GRID.replace("3  17", "1 -38"))[0] == "FMAP 2 1 -38"


def test_a_run_on_shelxls_grid_has_those_instructions_and_no_other_fmap_or_grid():
    ins = "TITL t\nFMAP 2\nGRID 0 0 0 1 1 1\nPLAN 5\nL.S. 4\nHKLF 4\nEND\n"
    out = fc.with_grid(ins, fc.grid_instructions(LST_GRID))
    assert out.splitlines() == ["TITL t", "FMAP 2 3 17", "GRID -1.191 -2 -2 1.190 2 2", "PLAN 5", "L.S. 4",
                                "HKLF 4", "END"]
    # and takanawa reads them as the grid shelxl printed
    from takanawa import grids
    from takanawa.shelx import insfile
    setting = fourier.settings(insfile.read(CUBE.replace("FVAR 1.0", "".join(
        l + "\n" for l in fc.grid_instructions(LST_GRID)) + "FVAR 1.0")))
    printed = fc.printed_grid(LST_GRID)
    assert fc.same_grid(setting.explicit, printed) and printed.count == (17, 53, 53)


def test_a_peak_just_below_the_end_of_the_other_list_is_a_swap_at_the_cut(xs):
    """Two peaks of the same printed height compete for the last place of a list of 4: shelxl
    keeps one, takanawa the other, and each has the other's just after its end (a run with a
    longer PLAN shows it).  That is the swap of D-39, not a miss."""
    p = spread([5.0, 3.0, 1.0, 0.50, 0.495])
    a = p
    b = [p[0], p[1], p[2], q("Q4", 0.495, p[4].frac), q("Q5", 0.50, p[3].frac)]
    strict = fc.compare_peak_lists(a[:4], b[:4], xs)
    assert not strict.ok and strict.n_wrong == 1
    result = fc.compare_peak_lists(a, b, xs, count=4)
    assert result.ok and result.n_shelxl == result.n_takanawa == 4
    assert sorted(result.tied_at_cut) == [("shelxl", 3), ("takanawa", 3)]


def test_a_peak_that_is_not_at_the_height_of_the_end_is_a_miss_at_the_cut(xs):
    p = spread([5.0, 3.0, 1.0, 0.50, 0.30])
    a = p
    b = [p[0], p[1], p[2], q("Q4", 0.30, p[4].frac), q("Q5", 0.50, p[3].frac)]    # not sorted by height
    result = fc.compare_peak_lists(a, b, xs, count=4)
    assert not result.ok and result.tied_at_cut == []
    # takanawa's list is missing a peak that is nowhere in its longer list either
    b = [p[0], p[1], p[2], q("Q4", 0.495, (0.95, 0.5, 0.5)), q("Q5", 0.40, (0.97, 0.9, 0.5))]
    assert not fc.compare_peak_lists(a, b, xs, count=4).ok


def test_the_lists_are_cut_at_count_before_they_are_compared(xs):
    a = spread([5.0, 3.0, 1.0])
    b = spread([5.0, 3.0, 1.0, 0.5])
    assert fc.compare_peak_lists(a, b, xs, count=3).ok
    assert not fc.compare_peak_lists(a, b, xs).ok


def test_a_pair_made_at_the_cut_is_in_the_order_check_too(xs):
    """Peaks A, B, C of heights 1.00, 0.99, 0.98 at distant places, occupancy 1: shelxl lists A, B, C and
    takanawa C, B, A, and the first two are compared.  A and C are each paired at the cut (the other list
    has the peak just after its end, 0.01 from B), but they are 0.02 apart in height: a miss of order."""
    a = spread([1.00, 0.99, 0.98])
    b = [a[2], a[1], a[0]]
    result = fc.compare_peak_lists(a, b, xs, count=2)
    assert result.n_wrong == 0 and sorted(result.tied_at_cut) == [("shelxl", 0), ("takanawa", 0)]
    assert not result.ok and result.misordered == [(0, 2)]
    assert "shelxl Q1 1.00 before Q3 0.98" in fc.format_list("cut", result)
    # B and C, 0.01 apart, may come the other way round at the cut (D-39); the list itself is ok
    assert fc.compare_peak_lists(a, [a[0], a[2], a[1]], xs, count=2).ok
    assert fc.compare_peak_lists(a, a, xs, count=2).ok


def test_an_unmatched_peak_is_held_to_its_record_by_the_printing_only(xs):
    """The record of an unmatched peak is an offset of printed positions (four decimals of the fraction):
    the printing of a 10 A cube moves it by 0.0031 A at most, so 0.001 A more is still ok and 0.02 A
    (the position tolerance of the matched peaks) is not."""
    assert fc.printing_margin(xs) == pytest.approx(0.0031)
    a = [q("Q1", 5.0, (0.5, 0.5, 0.5)), q("Q2", 3.0, (0.2, 0.7, 0.3))]
    offsets = {"s": ((1,), [(1, (0.0773, 0.0773, 0.0), 0.2, 1.0, 1)])}

    def moved(d):                       # the unmatched peak moved by d A along x and y from its record
        return fc.compare_peak_lists(a, [q("Q1", 5.2, (0.5 + d / 10, 0.5 + d / 10, 0.5)), a[1]], xs)
    assert fc.check_known_peak_offsets(offsets, "s", moved(0.0773), xs) == []
    assert fc.check_known_peak_offsets(offsets, "s", moved(0.0783), xs) == []
    assert fc.check_known_peak_offsets(offsets, "s", moved(0.0907), xs) != []
    # the KNOWN position of the structure bounds it too, where that is the smaller
    assert fc.check_known_peak_offsets(offsets, "s", moved(0.0783), xs, position=0.0005) != []
