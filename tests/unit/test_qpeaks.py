"""The Q peak list: the maxima of the grid, the merging of a peak found twice, the copy
nearest an atom, the sof, the 1-sigma level, and the lines of the .res
(spec §2, §8.6, §9.1; docs/findings/qpeaks.md)."""

import io

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import fourier, job
from takanawa.shelx import build, insfile, write_res

from test_fourier import TRUE, _P4, _p21c_structure, _write_inputs


def _grid(count=(9, 9, 9), axis=2):
    return fourier.Grid.lattice(axis, n_step=(40, 50, 50), first=(0, 0, 0), count=count)


# ---------------------------------------------------------------- the maxima of the grid

def test_a_maximum_is_higher_than_all_26_nodes_around_it():
    rng = np.random.default_rng(7)
    v = rng.normal(size=(7, 8, 9))
    found = {tuple(n) for n in fourier.local_maxima(v)}
    expected = set()
    for i in range(1, 6):
        for j in range(1, 7):
            for k in range(1, 8):
                around = v[i - 1:i + 2, j - 1:j + 2, k - 1:k + 2].copy()
                around[1, 1, 1] = -np.inf
                if v[i, j, k] > around.max():
                    expected.add((i, j, k))
    assert found == expected and len(found) > 3


def test_the_nodes_of_the_border_are_not_maxima():
    v = np.zeros((5, 5, 5))
    v[0, 2, 2] = 9.0
    v[4, 2, 2] = 9.0
    v[2, 2, 2] = 1.0
    assert [tuple(n) for n in fourier.local_maxima(v)] == [(2, 2, 2)]


def test_of_two_equal_nodes_the_earlier_one_in_the_array_is_the_maximum():
    v = np.zeros((6, 6, 6))
    v[2, 2, 2] = 3.0
    v[2, 2, 3] = 3.0
    assert [tuple(n) for n in fourier.local_maxima(v)] == [(2, 2, 2)]


def test_a_diagonal_neighbour_counts_only_with_26_neighbours():
    v = np.zeros((7, 7, 7))
    v[3, 3, 3] = 2.0
    v[4, 4, 4] = 3.0        # a corner neighbour, higher
    assert {tuple(n) for n in fourier.local_maxima(v, 26)} == {(4, 4, 4)}
    assert {tuple(n) for n in fourier.local_maxima(v, 6)} == {(3, 3, 3), (4, 4, 4)}
    assert {tuple(n) for n in fourier.local_maxima(v, 18)} == {(3, 3, 3), (4, 4, 4)}


def test_q_candidates_need_not_beat_a_corner_but_close_candidates_are_merged():
    grid = _grid((9, 9, 9))
    values = _bumps((9, 9, 9), [((3, 3, 3), 2.0, 1.0), ((4, 4, 4), 3.0, 1.0)])
    assert len(fourier.peak_list(values, grid, _p1(), 20)) == 2


@pytest.mark.parametrize("apart, count", [(31, 1), (33, 2)])
def test_peak_merging_uses_squared_distance_point_one(apart, count):
    # The centres are 0.31 and 0.33 A apart along a; other directions are unchanged.
    grid = fourier.Grid(2, (0, 0, 0), (0.025, 0.001, 0.02), (9, 40, 9))
    values = _bumps((9, 40, 9), [((3, 3, 3), 3.0, 1.0), ((3, 3 + apart, 3), 2.0, 1.0)])
    assert len(fourier.peak_list(values, grid, _p1(), 20)) == count


# ---------------------------------------------------------------- the list

def _bumps(shape, bumps):
    """A sum of paraboloid-topped bumps: (centre in nodes, height, curvature)."""
    index = np.indices(shape).astype(float)
    out = np.zeros(shape)
    for centre, height, curvature in bumps:
        r2 = sum((index[i] - c) ** 2 for i, c in enumerate(centre))
        out = np.maximum(out, height - curvature * r2)
    return out


def _p1(cell="10 11 12 90 90 90"):
    return build.build("TITL t\nCELL 0.71 %s\nLATT -1\nSFAC C\nUNIT 4\nFVAR 1\n"
                       "C1 1 0.1 0.2 0.3 11 0.03\nHKLF 4\nEND\n" % cell).xray_structure


def test_the_peaks_come_highest_first_each_refined_as_the_highest_peak_is():
    xs = _p1()
    grid = _grid((10, 12, 12))
    values = _bumps(values_shape := (10, 12, 12), [((4.3, 3.0, 8.0), 5.0, 1.0),
                                                   ((6.0, 8.2, 3.0), 7.0, 1.0),
                                                   ((2.0, 3.0, 3.0), 2.0, 1.0)])
    peaks = fourier.peak_list(values, grid, xs, 10)
    assert [round(p.height) for p in peaks] == [7, 5, 2]
    first = fourier.find_extremum(values, grid)
    assert peaks[0].height == pytest.approx(first.height)
    assert peaks[0].grid_frac == pytest.approx(first.frac)
    assert all(p.occupancy == 1.0 for p in peaks)


def test_the_list_is_cut_at_the_number_of_peaks_asked_for():
    xs = _p1()
    grid = _grid((7, 16, 7))
    values = _bumps((7, 16, 7), [((3.0, 2.0 + 3 * k, 3.0), 1.0 + k, 1.0) for k in range(4)])
    assert [round(p.height) for p in fourier.peak_list(values, grid, xs, 2)] == [4, 3]
    assert len(fourier.peak_list(values, grid, xs, 20)) == 4


def test_a_peak_found_twice_in_the_box_through_a_symmetry_image_is_listed_once():
    """P-1: the box holds both a peak and its inversion image, and only one is a Q peak."""
    xs = build.build(_P4.replace("LATT -1", "LATT 1").replace(
        "SYMM -X,-Y,Z\nSYMM -Y,X,Z\nSYMM Y,-X,Z\n", "")).xray_structure
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(0, 0, 0), count=(26, 51, 51))
    # layers along c, across a, down b: a peak at (x, y, z) = (0.3, 0.2, 0.5) and its inversion
    # image (0.7, 0.8, 0.5)
    k, i, j = round(0.5 * 24), round(0.3 * 50), round(0.2 * 50)
    values = _bumps((26, 51, 51), [((k, i, j), 5.0, 1.0), ((24 - k, 50 - i, 50 - j), 5.0, 1.0)])
    assert len(fourier.peak_list(values, grid, xs, 10)) == 1
    # a second peak that is not an image of the first is another Q peak
    values = np.maximum(values, _bumps((26, 51, 51), [((k + 4, i + 9, j - 6), 3.0, 1.0)]))
    assert len(fourier.peak_list(values, grid, xs, 10)) == 2


def test_images_through_a_symmetry_operator_are_one_peak_and_the_higher_is_listed():
    xs = build.build("TITL t\nCELL 0.71 10 11 12 90 90 90\nLATT 1\nSYMM -X,-Y,Z\nSFAC C\nUNIT 4\n"
                     "FVAR 1\nC1 1 0.1 0.2 0.3 11 0.03\nHKLF 4\nEND\n").xray_structure
    # layers along c, across a, down b; the 2-fold axis along c maps (x, y) to (-x, -y)
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(0, -25, -25), count=(25, 52, 52))
    values = _bumps((25, 52, 52), [((5, 25 + 10, 25 + 8), 4.0, 1.0), ((5, 25 - 10, 25 - 8), 3.0, 1.0)])
    peaks = fourier.peak_list(values, grid, xs, 10)
    assert len(peaks) == 1
    assert round(peaks[0].height) == 4


def test_a_peak_on_a_special_position_has_the_occupancy_of_the_site():
    xs = build.build(_P4).xray_structure
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(-1, -25, -25), count=(10, 52, 52))
    values = _bumps((10, 52, 52), [((4.0, 25.0, 25.0), 6.0, 1.0)])      # on the 4-fold axis x = y = 0
    peaks = fourier.peak_list(values, grid, xs, 5)
    assert len(peaks) == 1
    assert peaks[0].occupancy == pytest.approx(0.25)
    assert peaks[0].grid_frac[:2] == (0.0, 0.0)


def test_with_signed_the_holes_come_in_the_order_of_the_size_of_the_height():
    xs = _p1()
    grid = _grid((10, 12, 12))
    values = _bumps((10, 12, 12), [((3.0, 3.0, 3.0), 2.0, 1.0)]) \
        - _bumps((10, 12, 12), [((6.0, 7.0, 7.0), 5.0, 1.0)])
    plain = fourier.peak_list(values, grid, xs, 5)
    assert [round(p.height) for p in plain] == [2]
    signed = fourier.peak_list(values, grid, xs, 5, signed=True)
    assert [round(p.height) for p in signed] == [-5, 2]


def test_unsigned_peaks_are_highest_first_by_height_so_a_negative_maximum_does_not_push_a_peak_out():
    """Two local maxima on a plateau of -4: -2 at (0.2, 0.2, 0.2) and +1 at (0.6, 0.6, 0.6), with an atom at
    the origin.  Without the holes the list has the +1 peak first (by its height, not by its size, which is the
    -2); with the holes (signed) they come in the order of their size."""
    xs = build.build("TITL t\nCELL 0.71 10 10 10 90 90 90\nLATT -1\nSFAC C\nUNIT 4\nFVAR 1\n"
                     "C1 1 0 0 0 11 0.03\nHKLF 4\nEND\n").xray_structure
    grid = fourier.Grid(2, (0, 0, 0), (0.1, 0.1, 0.1), (9, 9, 9))
    values = np.full((9, 9, 9), -4.0)
    values[2, 2, 2] = -2.0
    values[6, 6, 6] = 1.0
    assert [round(p.height) for p in fourier.peak_list(values, grid, xs, 1)] == [1]
    assert [round(p.height) for p in fourier.peak_list(values, grid, xs, 2)] == [1, -2]
    assert [round(p.height) for p in fourier.peak_list(values, grid, xs, 2, signed=True)] == [-2, 1]


def test_the_position_written_is_the_copy_nearest_an_atom():
    xs = _p21c_structure()         # C1 at (0.1, 0.2, 0.3), BR1 at (0.7, 0.35, 0.8)
    near = (0.12, 0.21, 0.31)
    for shift in ((0, 0, 0), (1, -1, 2), (-0.1 - 0.12, -0.2 - 0.21, -0.3 - 0.31)):
        point = tuple(a + b for a, b in zip(near, shift)) if len(shift) == 3 and shift[0] in (0, 1) \
            else tuple(-v for v in near)        # the inversion image
        copy, distance, label = fourier.near_atom_copy(point, xs)
        assert label == "C1"
        assert distance == pytest.approx(xs.unit_cell().length((0.02, 0.01, 0.01)), abs=1e-6)
        assert copy == pytest.approx(near, abs=1e-6)


def test_the_atom_first_in_the_list_is_taken_when_two_are_equally_near():
    text = """TITL t
CELL 0.71073 10 10 10 90 90 90
LATT -1
SFAC C
UNIT 4
FVAR 1
C1 1 0.4 0.5 0.5 11 0.03
C2 1 0.6 0.5 0.5 11 0.03
HKLF 4
END
"""
    xs = build.build(text).xray_structure
    # P-1: the inversion images are at 0.6 and 0.4, so the point 0.5 is 1 A from C1, C2 and
    # their images alike: the first atom in the list, then the first operator, is taken
    copy, distance, label = fourier.near_atom_copy((0.5, 0.5, 0.5), xs)
    assert label == "C1" and distance == pytest.approx(1.0)


def test_a_structure_without_atoms_leaves_the_point_alone():
    xs = _p1()
    empty = xs.select(flex.bool(1, False))
    assert fourier.near_atom_copy((0.2, 0.3, 0.4), empty) == ((0.2, 0.3, 0.4), None, None)


def _atom_at(frac):
    return build.build("TITL t\nCELL 0.71 10 11 12 90 90 90\nLATT -1\nSFAC C\nUNIT 4\nFVAR 1\n"
                       "C1 1 %.4f %.4f %.4f 11 0.03\nHKLF 4\nEND\n" % frac).xray_structure


def test_a_peak_within_sqrt_0_1_a_of_an_atom_is_left_out_of_the_list():
    """shelxl leaves out a peak with d^2 < 0.1 A^2 from an atom (docs/findings/qpeaks.md); grid
    steps of 0.2 A along a, 0.22 A along b and 0.5 A along c."""
    xs = _atom_at((0.1, 0.2, 0.25))
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(0, 0, 0), count=(13, 30, 30))
    for nodes, expected in ((1, 0), (2, 1)):        # 0.2 A and 0.4 A from the atom along a
        values = _bumps((13, 30, 30), [((6, 5 + nodes, 10), 5.0, 1.0)])
        assert len(fourier.peak_list(values, grid, xs, 5)) == expected, nodes
    # the peak is still the highest peak of the map
    values = _bumps((13, 30, 30), [((6, 6, 10), 5.0, 1.0)])
    assert fourier.find_extremum(values, grid).height == pytest.approx(5.0, abs=0.5)


def _atom_in_cell(cell, frac):
    return build.build("TITL t\nCELL 0.71 %s\nLATT -1\nSFAC C\nUNIT 4\nFVAR 1\n"
                       "C1 1 %.4f %.4f %.4f 11 0.03\nHKLF 4\nEND\n" % (cell, *frac)).xray_structure


@pytest.mark.parametrize("angles, limit", [("90 90 90", 0.1), ("90 105 90", 0.1), ("90 109.9 90", 0.1),
                                            ("90 90 110", 0.3), ("90 120 90", 0.3), ("90 90 120", 0.3),
                                            ("100 90 111.5", 0.3)])
def test_the_distance_below_which_a_peak_is_left_out_follows_the_largest_angle_of_the_cell(angles, limit):
    """d^2 < 0.1 A^2 in a cell whose largest angle is below 110 degrees, d^2 < 0.3 A^2 from 110 degrees on
    (docs/findings/qpeaks-near-atoms.md: shelxl leaves out the peaks 0.33-0.51 A from an atom in cells of
    120 degrees and none in cells of 105 degrees)."""
    xs = _atom_in_cell("10 11 12 " + angles, (0.1, 0.2, 0.25))
    assert fourier.min_atom_distance_sq(xs.unit_cell()) == limit


@pytest.mark.parametrize("angles, limit", [("90 70 90", 0.1), ("90 90 60", 0.1), ("90 125 90", 0.3),
                                            ("115 100 90", 0.3), ("100 95 90", 0.1)])
def test_unusual_cell_settings_follow_the_angle_as_written(angles, limit):
    """What the code does today: the rule looks at the largest angle as the cell is written, so the same lattice
    written with beta = 70 (0.1) or beta = 110 (0.3), or hexagonal with gamma = 60 (0.1) or 120 (0.3), gets a
    different distance.  The owner decided (2026-11-15) to keep the angle as written: a crystal structure may be
    described by either lattice setting (International Tables Vol. A recommends the conventional cell and does not
    forbid the others).  The one input of shelxl that bears on it is COD 2023294 (P-1, 72.39, 64.05 and 75.83
    degrees; reversing a writes the same lattice with beta = 115.95): shelxl lists 5 peaks 0.36-0.55 A from an
    atom there, which the angle as written (0.1) allows and a rule by the lattice would have left out.  One input.
    The cells of shelxl's comparisons: one angle other than 90 degrees between 90 and 120 degrees (most), one above
    120 degrees (COD 2023450, 123.8), two or three angles other than 90 degrees (COD 2023477, 2244034; for 1569852
    shelxl lists no peak to leave out): one or two inputs each (docs/findings/qpeaks-near-atoms.md 2.18, 5)."""
    xs = _atom_in_cell("10 11 12 " + angles, (0.1, 0.2, 0.25))
    assert fourier.min_atom_distance_sq(xs.unit_cell()) == limit


@pytest.mark.parametrize("angles, nodes, expected", [("90 90 90", 2, 1), ("90 90 90", 3, 1),
                                                     ("90 90 120", 2, 0), ("90 90 120", 3, 1),
                                                     ("90 90 120", 1, 0), ("90 105 90", 2, 1)])
def test_a_peak_within_sqrt_0_3_of_an_atom_is_left_out_in_a_cell_with_an_obtuse_angle(angles, nodes, expected):
    """The peak is `nodes` steps of 0.2 A along a from the atom: 0.4 A is left out only in the cell of 120 degrees
    (0.4 A < sqrt(0.3) = 0.548 A), 0.6 A is listed in every cell."""
    xs = _atom_in_cell("10 11 12 " + angles, (0.1, 0.2, 0.25))
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(0, 0, 0), count=(13, 30, 30))
    values = _bumps((13, 30, 30), [((6, 5 + nodes, 10), 5.0, 1.0)])
    assert len(fourier.peak_list(values, grid, xs, 5)) == expected


def test_the_list_goes_on_past_the_peaks_left_out_near_atoms(monkeypatch):
    monkeypatch.setattr(fourier, "SHORTLIST_FACTOR", 1)
    monkeypatch.setattr(fourier, "SHORTLIST_EXTRA", 0)
    xs = _atom_at((0.1, 0.2, 0.25))
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(0, 0, 0), count=(13, 30, 30))
    values = _bumps((13, 30, 30), [((6, 6, 10), 9.0, 1.0), ((6, 6, 20), 4.0, 1.0), ((3, 20, 5), 3.0, 1.0)])
    peaks = fourier.peak_list(values, grid, xs, 1)
    assert [round(p.height) for p in peaks] == [4]
    assert [round(p.height) for p in fourier.peak_list(values, grid, xs, 5)] == [4, 3]


def test_the_one_sigma_level_is_the_standard_deviation_of_interior_nodes():
    v = np.zeros((5, 5, 5))
    v[0, :, :] = 100.0          # the margin does not count
    v[2, 2, 2] = 3.0
    v[1, 1, 1] = -4.0
    # The finite box has a nonzero mean; its RMS is not its standard deviation.
    interior = v[1:-1, 1:-1, 1:-1]
    assert fourier.sigma_level(v) == pytest.approx(interior.std())
    assert fourier.sigma_level(v + 7.0) == pytest.approx(interior.std())
    assert fourier.sigma_level(np.ones((2, 5, 5))) == 0.0


# ---------------------------------------------------------------- the lines of the .res

def test_the_rem_line_has_three_decimals_in_seven_columns():
    assert write_res.rem_peak_line(0.784, -0.497, 0.092) == \
        "REM Highest difference peak  0.784,  deepest hole -0.497,  1-sigma level  0.092"
    assert write_res.rem_peak_line(12.3456, -10.0, 1.0).startswith(
        "REM Highest difference peak 12.346,  deepest hole-10.000,  1-sigma level  1.000")


def test_a_height_that_does_not_fit_is_stars():
    line = write_res.rem_peak_line(1234.5, -0.1, 0.05)
    assert line.startswith("REM Highest difference peak*******,  deepest hole -0.100,")
    # a grid with no node that has neighbours on every side
    assert write_res.rem_peak_line(None, None, 0.0) == \
        "REM Highest difference peak*******,  deepest hole*******,  1-sigma level  0.000"


def test_a_q_peak_line_is_shelxls():
    assert write_res.q_peak_line(1, (0.4032, 0.6234, 0.4193), 1.0, 0.78) == \
        "Q1    1   0.4032  0.6234  0.4193  11.00000  0.05    0.78"
    assert write_res.q_peak_line(10, (0.8185, 0.5510, -0.1007), 1.0, 0.4) == \
        "Q10   1   0.8185  0.5510 -0.1007  11.00000  0.05    0.40"
    # a special position: sof 10 + 1/2, a hole in a signed list
    assert write_res.q_peak_line(12, (0.0, 0.5, 0.1234), 0.5, -1.234) == \
        "Q12   1   0.0000  0.5000  0.1234  10.50000  0.05   -1.23"


def test_the_peaks_go_after_an_empty_line_below_the_next_wght():
    tail = write_res.tail_lines("t", wght=(0.1, 0.2), peaks=["REM x", "Q1 y"])
    assert tail[-4:] == [write_res.wght_line(0.1, 0.2), "", "REM x", "Q1 y"]
    assert write_res.tail_lines("t", wght=(0.1, 0.2))[-1] == write_res.wght_line(0.1, 0.2)


def test_without_a_map_the_peak_lines_are_stars_only():
    assert write_res.peak_lines(None) == [
        "REM Highest difference peak*******,  deepest hole*******,  1-sigma level  0.000"]


# ---------------------------------------------------------------- the run

def _q_lines(text):
    return [l for l in text.splitlines() if l.startswith("Q") and l[1:2].isdigit()]


def _run_job(tmp_path, lines):
    _write_inputs(tmp_path, lines)
    job.run(str(tmp_path / "x"), threads=1, stream=io.StringIO())
    return (tmp_path / "x.res").read_text(encoding="latin-1")


def test_the_res_has_20_q_peaks_by_default_and_the_rem_line(tmp_path):
    res = _run_job(tmp_path, ["FMAP 2"])
    q = _q_lines(res)
    assert len(q) == 20
    assert q[0].startswith("Q1    1 ")
    heights = [float(l.split()[7]) for l in q]
    assert heights == sorted(heights, reverse=True) and heights[0] > 2.0
    after = res.split("END")[1].splitlines()
    wght = next(i for i, l in enumerate(after) if l.startswith("WGHT"))
    assert after[wght + 1] == "" and after[wght + 2].startswith("REM Highest difference peak")
    assert after[wght + 3] == q[0]


@pytest.mark.parametrize("plan, n", [("PLAN 5", 5), ("PLAN -4", 4), ("PLAN 0", 20), ("PLAN", 20)])
def test_plan_sets_the_number_of_q_peaks(tmp_path, plan, n):
    assert len(_q_lines(_run_job(tmp_path, ["FMAP 2", plan]))) == n


def test_without_fmap_the_res_has_no_q_peaks(tmp_path):
    res = _run_job(tmp_path, ["PLAN 5"])
    assert _q_lines(res) == [] and "Highest difference peak" not in res


def test_the_q_peaks_of_the_input_are_not_kept(tmp_path):
    res = _run_job(tmp_path, ["FMAP 2", "PLAN 3"])
    assert len(_q_lines(res)) == 3
    again = tmp_path / "again"
    again.mkdir()
    (again / "x.hkl").write_text((tmp_path / "x.hkl").read_text())
    (again / "x.ins").write_text(res)
    job.run(str(again / "x"), threads=1, stream=io.StringIO())
    assert len(_q_lines((again / "x.res").read_text(encoding="latin-1"))) == 3


# ---------------------------------------------------------------- the scale of Fo' at L.S. 0

def _refinement_without_c2():
    import test_fourier as tf
    from takanawa import reflections
    from takanawa.refine import Refinement
    true = build.build(TRUE)
    f = true.xray_structure.structure_factors(d_min=0.8, anomalous_flag=False, algorithm="direct").f_calc()
    i = f.as_intensity_array()
    obs = i.customized_copy(data=i.data(), sigmas=flex.double(i.size(), 1.0))
    text = io.StringIO()
    obs.export_as_shelx_hklf(file_object=text, normalise_if_format_overflow=True)
    model = build.build(TRUE.replace("C2 1 0.55 0.27 0.48 11.0 0.04\n", ""))
    raw = reflections.read_hklf4(text.getvalue(), model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    refinement = Refinement(model, fo)
    refinement.evaluate()
    return refinement


def test_the_scale_of_one_pass_is_the_one_of_the_statistics_at_an_osf():
    """The scale K of shelxl's .fcf (one least-squares pass at K_res, docs/findings/ls0-and-sigma0.md) is the one that
    Refinement.statistics_at_osf has; where the model fits, at the K of the refinement, it is that K."""
    refinement = _refinement_without_c2()
    for k_res in (0.5, 1.0, 2.0):
        k = fourier.one_pass_scale(refinement, k_res)
        assert k == pytest.approx(refinement.statistics_at_osf(k_res).scale, rel=1e-12)
    # K_res at the fixed point of the pass is the scale of the refinement itself
    k = refinement.ls.scale_factor()
    for _ in range(100):
        k = fourier.one_pass_scale(refinement, k)
    assert k == pytest.approx(refinement.ls.scale_factor(), rel=1e-3)
    assert fourier.one_pass_scale(refinement, 0.3) != pytest.approx(fourier.one_pass_scale(refinement, 3.0), rel=1e-3)


def test_the_map_at_an_osf_has_fo_on_the_scale_of_one_pass():
    refinement = _refinement_without_c2()
    setting = fourier.Settings(code=2)
    k_res = 0.5 * refinement.ls.scale_factor()
    data = fourier.fourier_data_at(refinement, k_res)
    plain = refinement.fourier_data()
    ratio = fourier.one_pass_scale(refinement, k_res) / refinement.ls.scale_factor()
    assert ratio != pytest.approx(1.0, rel=1e-3)
    assert data.fo_sq == pytest.approx(plain.fo_sq / ratio, rel=1e-9)
    assert data.sigma == pytest.approx(plain.sigma / ratio, rel=1e-9)
    # the highest peak differs, and is the one made with the data of that scale
    assert fourier.difference_map(refinement, setting, k_res).highest.height != \
        pytest.approx(fourier.difference_map(refinement, setting).highest.height, rel=1e-3)


def test_a_run_at_l_s_0_with_an_osf_makes_the_map_at_that_osf(tmp_path):
    """job.refine_files hands the osf of the input to the map at L.S. 0 (not when it is 1.0, which shelxl
    estimates, nor at L.S. n)."""
    peaks = {}
    for fvar in ("1.0", "0.9", "0.5"):
        _write_inputs(tmp_path, ["FMAP 2"])
        ins = (tmp_path / "x.ins").read_text().replace("FVAR 1.0", "FVAR %s" % fvar)
        (tmp_path / "x.ins").write_text(ins)
        result = job.refine_files(str(tmp_path / "x.ins"), str(tmp_path / "x.hkl"), str(tmp_path / "x.res"))
        peaks[fvar] = result.difference.highest.height
    assert peaks["0.9"] != pytest.approx(peaks["1.0"], rel=1e-3)
    assert peaks["0.5"] != pytest.approx(peaks["0.9"], rel=1e-3)
    # at L.S. 1 the osf is refined: the input one does not matter
    _write_inputs(tmp_path, ["FMAP 2"])
    heights = []
    for fvar in ("0.9", "0.5"):
        text = (tmp_path / "x.ins").read_text().replace("L.S. 0", "L.S. 1")
        text = text.replace("FVAR 1.0", "FVAR %s" % fvar).replace("FVAR 0.9", "FVAR %s" % fvar)
        (tmp_path / "y.ins").write_text(text)
        (tmp_path / "y.hkl").write_text((tmp_path / "x.hkl").read_text())
        heights.append(job.refine_files(str(tmp_path / "y.ins"), str(tmp_path / "y.hkl"),
                                        str(tmp_path / "y.res")).difference.highest.height)
    assert heights[0] == pytest.approx(heights[1], rel=2e-3)


# ---------------------------------------------------------------- the layer axis (docs/findings/qpeaks.md section 6)

def _axial_case():
    h = np.array([[2, 0, 0], [-2, 0, 0], [0, 2, 0], [0, -2, 0], [0, 0, 3], [1, 1, 0], [2, 0, 1]])
    return h, np.ones(len(h), dtype=complex)


def _weights(symm, layer):
    from cctbx import sgtbx
    h, f = _axial_case()
    grid = fourier.Grid.lattice(layer, n_step=(50, 50, 50), first=(0, 0, 0), count=(9, 9, 9))
    ops = [sgtbx.rt_mx(s) for s in symm]
    return fourier.layer_axial(h, f, grid, ops).real.tolist()


def test_the_reflections_along_the_layer_axis_weigh_twice_when_a_listed_operator_reverses_them():
    p21c = ["-x,y+1/2,-z+1/2"]
    assert _weights(p21c, 0) == [2, 2, 1, 1, 1, 1, 1]        # layers perpendicular to a: the 2(1) axis reverses a
    assert _weights(p21c, 1) == [1, 1, 1, 1, 1, 1, 1]        # b is the axis itself: not reversed
    assert _weights(p21c, 2) == [1, 1, 1, 1, 2, 1, 1]        # and c


def test_a_mirror_listed_for_a_centric_group_counts_as_well_and_the_inversion_does_not():
    assert _weights(["x,-y+1/2,z+1/2"], 1) == [1, 1, 2, 2, 1, 1, 1]
    assert _weights([], 0) == [1] * 7          # P-1 (the inversion is not in the list), P1


def test_without_an_operator_that_reverses_the_axis_nothing_changes():
    assert _weights(["-x,-y,z"], 2) == [1] * 7                 # a 2-fold axis along the layer axis keeps its index
    assert _weights(["x,y,-z"], 0) == [1] * 7                  # a mirror perpendicular to another axis too


def test_the_operators_are_those_of_the_symm_lines_in_the_order_listed():
    text = "TITL t\nCELL 0.71 10 11 12 90 90 90\nLATT -1\nSYMM -X, 1/2+Y, -Z\nSYMM -X,-Y,Z\nSFAC C\nUNIT 4\nHKLF 4\nEND\n"
    ops = fourier.listed_operators(insfile.read(text))
    assert [o.as_xyz() for o in ops] == ["-x,y+1/2,-z", "-x,-y,z"]
    assert [fourier.reverses_axis(ops[:1], axis) for axis in range(3)] == [True, False, True]
    assert [fourier.reverses_axis(ops, axis) for axis in range(3)] == [True, True, True]


def test_the_one_sigma_level_equals_rms_when_the_interior_mean_is_zero():
    values = np.zeros((5, 5, 5))
    values[1, 1, 1], values[2, 2, 2] = -4.0, 4.0
    assert fourier.sigma_level(values) == pytest.approx(np.sqrt(32.0 / 27.0))


@pytest.mark.parametrize("signed", [False, True])
def test_the_peaks_from_the_maxima_that_extrema_refined_are_those_made_from_the_map(signed):
    """difference_map hands the refined maxima of extrema() to peak_list(): the list is the one that peak_list makes alone."""
    rng = np.random.default_rng(9)
    values = rng.normal(size=(9, 9, 9))
    grid = _grid()
    xs = _p1()
    result = fourier.extrema(values, grid, xs)
    assert set(result.maxima) == {1, -1}
    alone = fourier.peak_list(values, grid, xs, 10, signed=signed)
    shared = fourier.peak_list(values, grid, xs, 10, signed=signed, maxima=result.maxima)
    assert [(p.height, p.frac, p.occupancy, p.distance, p.atom, p.grid_frac) for p in shared] == [
        (p.height, p.frac, p.occupancy, p.distance, p.atom, p.grid_frac) for p in alone]
