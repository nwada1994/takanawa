"""The difference Fourier synthesis and its extrema (docs/findings/fourier.md)."""

import numpy as np
import pytest
from cctbx import sgtbx, uctbx
from cctbx.array_family import flex

from takanawa import fourier, reflections
from takanawa.refine import Refinement
from takanawa.shelx import build, insfile


def test_weight_falls_to_one_half_when_two_sigma_equals_fc_squared():
    assert fourier.weight(0.0, 10.0) == pytest.approx(1.0)
    # sigma(Fo'^2) = Fc^2 / 2
    assert fourier.weight(50.0, 10.0) == pytest.approx(0.5)
    assert fourier.weight(100.0, 10.0) == pytest.approx(0.2)
    # an unobserved Fc gets no weight
    assert fourier.weight(1.0, 0.0) == pytest.approx(0.0, abs=1e-12)


def _direct(h, f, volume, frac):
    return float((np.exp(-2j * np.pi * (h @ np.asarray(frac))) * f).sum().real / volume)


def _random_p1(rng, n=60, hmax=6):
    """Random coefficients of a real map: F(-h) = conj F(h)."""
    h = rng.integers(-hmax, hmax + 1, size=(n, 3))
    h = np.unique(h[np.any(h != 0, axis=1)], axis=0)
    f = rng.normal(size=len(h)) + 1j * rng.normal(size=len(h))
    return np.vstack([h, -h]), np.concatenate([f, f.conj()])


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_density_on_grid_is_the_fourier_sum_at_the_nodes(axis):
    rng = np.random.default_rng(3)
    h, f = _random_p1(rng)
    volume = 321.0
    # the layer axis with 17 nodes of 1/14 from one node before 0, the others 1/50 and 1/20
    grid = fourier.Grid.lattice(axis, n_step=(14, 50, 20), first=(-1, -1, 4), count=(17, 9, 7))
    values = fourier.density_on_grid(h, f, volume, grid)
    assert values.shape == (17, 9, 7)
    axes = grid.physical_axes()
    for index in [(0, 0, 0), (3, 5, 2), (16, 8, 6), (9, 1, 6)]:
        frac = [0.0, 0.0, 0.0]
        for which, ax in enumerate(axes):
            frac[ax] = grid.start[which] + index[which] * grid.step[which]
        assert values[index] == pytest.approx(_direct(h, f, volume, frac), abs=1e-9)


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_density_on_grid_takes_any_start_and_step(axis):
    """The nodes need not be multiples of the step (shelxl does not round the
    start of a GRID), nor the step 1/n."""
    rng = np.random.default_rng(11)
    h, f = _random_p1(rng, n=50, hmax=5)
    grid = fourier.Grid(axis=axis, start=(-0.00714, 0.0123, -0.031),
                        step=(0.00714, 0.0203, 0.0333), count=(6, 5, 4))
    values = fourier.density_on_grid(h, f, 250.0, grid)
    axes = grid.physical_axes()
    for index in [(0, 0, 0), (5, 4, 3), (2, 3, 1)]:
        frac = [0.0, 0.0, 0.0]
        for which, ax in enumerate(axes):
            frac[ax] = grid.start[which] + index[which] * grid.step[which]
        assert values[index] == pytest.approx(_direct(h, f, 250.0, frac), abs=1e-9)


def test_density_on_grid_does_not_alias_a_coarse_grid():
    """Indices beyond half the number of nodes are not folded onto others."""
    rng = np.random.default_rng(5)
    h, f = _random_p1(rng, n=40, hmax=30)
    grid = fourier.Grid.lattice(2, n_step=(20, 50, 50), first=(0, 0, 0), count=(5, 5, 5))
    values = fourier.density_on_grid(h, f, 100.0, grid)
    frac = [2 / 50, 3 / 50, 4 / 20]
    assert values[4, 2, 3] == pytest.approx(_direct(h, f, 100.0, frac), abs=1e-9)


def test_the_twist_is_a_phase_shift_of_sign_k_on_the_down_direction():
    """With a non-zero start of the 'down' direction, shelxl's map is that of the
    coefficients with the phase sign(k) * 2 pi / 100 on the index k along it."""
    h = np.array([[1, 3, 2], [-1, -3, -2], [4, 0, 1], [-4, 0, -1], [2, -5, 0], [-2, 5, 0]])
    f = np.array([1.0, 1.0, 2.0j, -2.0j, 0.5, 0.5])
    # layers along z, across x, down y: the 'down' index is k
    grid = fourier.Grid.lattice(2, n_step=(40, 50, 50), first=(0, 0, -1), count=(4, 4, 4))
    assert grid.twisted
    twisted = fourier.twisted(h, f, grid)
    expected = f * np.exp(1j * fourier.TWIST * np.array([1, -1, 0, 0, -1, 1]))
    assert twisted == pytest.approx(expected)
    # the map stays real: the Friedel opposites carry opposite shifts
    assert twisted[1] == pytest.approx(twisted[0].conjugate())
    # with the start of the 'down' direction at 0 there is none
    plain = fourier.Grid.lattice(2, n_step=(40, 50, 50), first=(0, 0, 0), count=(4, 4, 4))
    assert not plain.twisted
    assert fourier.twisted(h, f, plain) is f
    # layers along x: the 'down' direction is z, so l counts
    along_x = fourier.Grid.lattice(0, n_step=(40, 50, 50), first=(0, 0, -1), count=(4, 4, 4))
    expected = f * np.exp(1j * fourier.TWIST * np.sign(h[:, 2]))
    assert fourier.twisted(h, f, along_x) == pytest.approx(expected)


def test_the_map_of_one_reflection_along_the_down_direction_is_shifted_in_phase():
    """A single (0 k 0) pair, 'down' = y: rho(y) = 2 |F|/V cos(2 pi k y - phase - TWIST)."""
    k, amplitude, phase, volume = 3, 2.0, 0.7, 500.0
    h = np.array([[0, k, 0], [0, -k, 0]])
    f = amplitude * np.array([np.exp(1j * phase), np.exp(-1j * phase)])
    grid = fourier.Grid(axis=2, start=(0.0, 0.0, -0.02), step=(0.01, 0.02, 0.01), count=(3, 3, 12))
    values = fourier.density_on_grid(h, fourier.twisted(h, f, grid), volume, grid)
    y = grid.fractions(2)
    expected = 2 * amplitude / volume * np.cos(2 * np.pi * k * y - phase - fourier.TWIST)
    assert values[1, 1, :] == pytest.approx(expected, abs=1e-12)
    # at y = 0 the plain map would be cos(phase), the twisted one cos(phase + TWIST)
    zero_start = fourier.Grid(axis=2, start=(0.0, 0.0, 0.0), step=(0.01, 0.02, 0.01), count=(3, 3, 12))
    plain = fourier.density_on_grid(h, fourier.twisted(h, f, zero_start), volume, zero_start)
    assert plain[1, 1, 0] == pytest.approx(2 * amplitude / volume * np.cos(phase))


def _paraboloid(offsets, curvature=(2.0, 3.0, 5.0), shape=(9, 9, 9)):
    index = np.indices(shape).astype(float)
    return 10.0 - sum(c * (index[i] - o) ** 2 for i, (c, o) in enumerate(zip(curvature, offsets)))


def test_extremum_is_the_mean_of_the_three_vertex_values():
    offsets = (4.3, 3.8, 4.45)
    grid = fourier.Grid.lattice(2, n_step=(40, 50, 50), first=(-1, -1, -1), count=(9, 9, 9))
    values = _paraboloid(offsets)
    peak = fourier.find_extremum(values, grid)
    assert peak.node == (4, 4, 4)
    # a parabola per axis holds the other two coordinates at the node: the vertex
    # is the offset itself, and the height is the mean of the three vertex values
    # 10 - (the other two curvatures) x (their offsets from the node)^2
    d = [o - n for o, n in zip(offsets, peak.node)]
    c = (2.0, 3.0, 5.0)
    expected = np.mean([10.0 - sum(c[j] * d[j] ** 2 for j in range(3) if j != i) for i in range(3)])
    assert peak.height == pytest.approx(expected)
    # (layer, across, down) = (z, x, y) for axis 3: x from the across offset, ...
    z, x, y = [grid.start[w] + offsets[w] * grid.step[w] for w in range(3)]
    assert peak.frac == pytest.approx((x, y, z))


def test_the_deepest_hole_is_the_extremum_of_the_negative_map():
    grid = fourier.Grid.lattice(0, n_step=(30, 50, 50), first=(0, 0, 0), count=(7, 7, 7))
    values = -_paraboloid((3.2, 2.9, 3.0), shape=(7, 7, 7)) - 4.0
    hole = fourier.find_extremum(values, grid, sign=-1)
    assert hole.height < -6.0
    assert hole.node == (3, 3, 3)


def test_edge_nodes_are_not_candidates():
    """The margin nodes only give the neighbours of the nodes inside the box."""
    grid = fourier.Grid.lattice(0, n_step=(30, 50, 50), first=(0, 0, 0), count=(5, 5, 5))
    values = np.zeros((5, 5, 5))
    values[0, 2, 2] = 100.0         # on the edge
    values[2, 2, 2] = 1.0
    assert fourier.find_extremum(values, grid).node == (2, 2, 2)


def test_a_node_that_is_not_a_maximum_keeps_its_value():
    grid = fourier.Grid.lattice(0, n_step=(30, 50, 50), first=(0, 0, 0), count=(5, 5, 5))
    values = np.ones((5, 5, 5))     # a plateau
    peak = fourier.find_extremum(values, grid)
    assert peak.height == pytest.approx(1.0)


_P4 = """TITL t
CELL 0.71073 10 10 12 90 90 90
LATT -1
SYMM -X,-Y,Z
SYMM -Y,X,Z
SYMM Y,-X,Z
SFAC C
UNIT 4
FVAR 1.0
C1 1 0.30 0.20 0.10 11.0 0.03
HKLF 4
END
"""


def test_a_point_near_a_special_position_is_put_on_it():
    xs = build.build(_P4).xray_structure
    uc, sg = xs.unit_cell(), xs.space_group()
    # on the 4-fold axis x = y = 0: the free z stays
    assert fourier.on_special_position((0.004, -0.003, 0.37), uc, sg) == pytest.approx((0.0, 0.0, 0.37))
    # a point 0.2 A from the axis (0.3 A from its images) is still special, 1 A is not
    assert fourier.on_special_position((0.014, 0.014, 0.37), uc, sg) == pytest.approx((0.0, 0.0, 0.37))
    far = (0.1, 0.07, 0.37)
    assert fourier.on_special_position(far, uc, sg) == pytest.approx(far)
    # the 2-fold axis at (1/2, 0, z)
    assert fourier.on_special_position((0.505, 0.004, 0.2), uc, sg) == pytest.approx((0.5, 0.0, 0.2))


def test_the_extremum_of_a_peak_near_an_axis_is_on_the_axis():
    xs = build.build(_P4).xray_structure
    grid = fourier.Grid.lattice(2, n_step=(24, 50, 50), first=(-1, -1, -1), count=(8, 9, 9))
    # a paraboloid-like peak 0.04 A off the axis in x and y (x = 0.004, y = 0.003), 0.3 above a node in z
    values = _paraboloid((3.3, 1.2, 1.15), curvature=(2.0, 3.0, 5.0), shape=(8, 9, 9))
    result = fourier.extrema(values, grid, xs)
    assert result.highest.frac[:2] == (0.0, 0.0)
    assert result.highest.frac[2] == pytest.approx(grid.start[0] + 3.3 * grid.step[0], abs=0.05)
    # Highest/Deepest keep the interpolated height after moving the coordinate.
    assert result.highest.height == pytest.approx(fourier.find_extremum(values, grid).height)
    shifted = fourier.extrema(values, grid, xs, density=lambda frac: 10.0 * frac[0] + frac[2])
    assert shifted.highest.height == result.highest.height


def _p21c_structure():
    text = """TITL t
CELL 0.71073 10 11 12 90 100 90
LATT 1
SYMM -X,0.5+Y,0.5-Z
SFAC C Br
UNIT 4 4
FVAR 1.0
C1 1 0.1 0.2 0.3 11.0 0.03
BR1 2 0.7 0.35 0.8 11.0 0.03
HKLF 4
END
"""
    return build.build(text).xray_structure


def test_nearest_atom_looks_through_symmetry_and_translations():
    xs = _p21c_structure()
    # a point beside the inversion image of C1: (-0.1, -0.2, -0.3) = (0.9, 0.8, 0.7)
    dist, label = fourier.nearest_atom((0.91, 0.8, 0.7), xs)
    assert label == "C1"
    assert dist == pytest.approx(xs.unit_cell().length((0.01, 0.0, 0.0)))
    # the screw image of BR1 across the cell edge: (-0.7, 0.85, -0.3) = (0.3, 0.85, 0.7)
    dist, label = fourier.nearest_atom((0.3, 0.85, 0.69), xs)
    assert label == "BR1"
    assert dist == pytest.approx(xs.unit_cell().length((0.0, 0.0, 0.01)))


def test_image_distances_are_symmetry_distances():
    xs = _p21c_structure()
    d = fourier.image_distances((0.0, 0.0, 0.0), [(0.001, 0.002, 0.003), (0.5, 0.5, 0.5)],
                                xs.space_group(), xs.unit_cell())
    assert d[0] == pytest.approx(xs.unit_cell().length((0.001, 0.002, 0.003)))
    assert d[1] > 4.0


def _settings(*lines):
    base = ("TITL t\nCELL 0.71073 10 11 12 90 100 90\nLATT 1\nSYMM -X,0.5+Y,0.5-Z\nSFAC C\n"
            "UNIT 4\n%s\nFVAR 1.0\nC1 1 0.1 0.2 0.3 11.0 0.03\nHKLF 4\nEND\n")
    return fourier.settings(insfile.read(base % "\n".join(lines)))


def test_no_fmap_no_map():
    assert _settings() is None
    assert _settings("PLAN 20") is None     # a peak list alone starts no Fourier


@pytest.mark.parametrize("fmap, code", [("FMAP 2", 2), ("FMAP -2", 2), ("FMAP 4", 4), ("FMAP", 2)])
def test_fmap_code(fmap, code):
    s = _settings(fmap)
    assert s.code == code and s.explicit is None


def test_fmap_axis_and_grid_set_the_grid():
    s = _settings("FMAP 2 3 38", "GRID -1.429 -2 -2 1.429 2 2")
    assert s.explicit.printed() == (3, (-1.429, -2.0, -2.0), (1.429, 2.0, 2.0), (38, 53, 53))
    # a negative number of layers marks the 103 x 103 sections
    s = _settings("FMAP 2 3 -38", "GRID -1.429 -2 -2 1.429 1 1")
    assert s.explicit.printed() == (3, (-1.429, -2.0, -2.0), (1.429, 1.0, 1.0), (38, 103, 103))


def test_a_grid_start_is_not_rounded_to_a_multiple_of_the_increment():
    s = _settings("FMAP 2 1 20", "GRID -0.3 -3 0.5 0.7 2 3")
    assert s.explicit.start == pytest.approx((-0.003, -0.03, 0.005))
    assert s.explicit.step == pytest.approx((0.007, 0.02, 0.03))


def test_grid_without_the_axis_is_not_used():
    assert _settings("FMAP 2", "GRID -1.429 -2 -2 1.429 2 2").explicit is None
    assert _settings("FMAP 2 3 38").explicit is None
    # no layers, or an increment of 0, give no grid
    assert _settings("FMAP 2 3 0", "GRID -1.429 -2 -2 1.429 2 2").explicit is None
    assert _settings("FMAP 2 3 38", "GRID -1.429 -2 -2 1.429 0 2").explicit is None


# ---------------------------------------------------------------- a missing atom

TRUE = """TITL true
CELL 0.71073 9.0 10.0 11.0 90 100 90
LATT 1
SYMM -X,0.5+Y,0.5-Z
SFAC C S Br
DISP $C 0 0 0
DISP $S 0 0 0
DISP $Br 0 0 0
UNIT 8 4 4
L.S. 0
FVAR 1.0
C1 1 0.10 0.20 0.30 11.0 0.03
S1 2 0.40 0.15 0.65 11.0 0.03
BR1 3 0.72 0.38 0.21 11.0 0.04
C2 1 0.55 0.27 0.48 11.0 0.04
HKLF 4
END
"""


def test_the_difference_map_shows_the_missing_atom(tmp_path):
    true = build.build(TRUE)
    f = true.xray_structure.structure_factors(d_min=0.8, anomalous_flag=False,
                                              algorithm="direct").f_calc()
    i = f.as_intensity_array()
    obs = i.customized_copy(data=i.data(), sigmas=flex.double(i.size(), 1.0))
    path = tmp_path / "x.hkl"
    with open(path, "w") as out:
        obs.export_as_shelx_hklf(file_object=out, normalise_if_format_overflow=True)
    model = build.build(TRUE.replace("C2 1 0.55 0.27 0.48 11.0 0.04\n", ""))
    raw = reflections.read_hklf4(path.read_text(), model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    refinement = Refinement(model, fo)
    refinement.evaluate()
    result = fourier.difference_map(refinement, fourier.Settings(code=2))
    xs = true.xray_structure
    assert result.highest.height > 2.0
    # the peak is at C2 (or a symmetry mate): within the node spacing
    d = fourier.image_distances(result.highest.frac, [(0.55, 0.27, 0.48)],
                                xs.space_group(), xs.unit_cell())[0]
    assert d < 0.15
    assert result.deepest.height > -result.highest.height
    assert result.grid.count[1] in (53, 103)


# ---------------------------------------------------------------- the run

def _write_inputs(tmp_path, fmap_lines):
    true = build.build(TRUE)
    f = true.xray_structure.structure_factors(d_min=0.8, anomalous_flag=False,
                                              algorithm="direct").f_calc()
    i = f.as_intensity_array()
    obs = i.customized_copy(data=i.data(), sigmas=flex.double(i.size(), 1.0))
    with open(tmp_path / "x.hkl", "w") as out:
        obs.export_as_shelx_hklf(file_object=out, normalise_if_format_overflow=True)
    ins = TRUE.replace("C2 1 0.55 0.27 0.48 11.0 0.04\n", "").replace(
        "FVAR 1.0\n", "".join(l + "\n" for l in fmap_lines) + "FVAR 1.0\n")
    (tmp_path / "x.ins").write_text(ins)


def _run(tmp_path):
    import io
    from takanawa import job
    stream = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=stream)
    return stream.getvalue()


def test_the_listing_gives_the_highest_peak_and_the_deepest_hole(tmp_path):
    from takanawa.dev import fourier_check
    _write_inputs(tmp_path, ["FMAP 2"])
    out = _run(tmp_path)
    lst = (tmp_path / "x.lst").read_text()
    for text in (out, lst):
        found = fourier_check.parse(text)
        assert set(found) == {"Highest peak", "Deepest hole"}
        assert found["Highest peak"].height > 2.0 > -found["Deepest hole"].height
        assert found["Highest peak"].atom in ("C1", "S1", "BR1")
    # the lines follow the R1 after merging, as shelxl's do
    lines = out.splitlines()
    k = next(n for n, l in enumerate(lines) if "unique reflections after merging" in l)
    assert lines[k + 1].startswith(" Highest peak") and lines[k + 2].startswith(" Deepest hole")


def test_without_fmap_no_map_is_calculated(tmp_path):
    _write_inputs(tmp_path, ["PLAN 20"])
    assert "Highest peak" not in _run(tmp_path)


def test_an_fmap_other_than_2_is_warned_about(tmp_path):
    _write_inputs(tmp_path, ["FMAP 4"])
    out = _run(tmp_path)
    assert "Highest peak" not in out
    assert "only the difference map" in out


# ---------------------------------------------------------------- a grid of few layers

def test_a_box_without_a_node_that_has_neighbours_on_every_side_has_no_extremum():
    """The peak is searched among the nodes that have both neighbours along every axis."""
    values = np.random.default_rng(1).normal(size=(2, 9, 9))
    grid = fourier.Grid.lattice(2, n_step=(40, 50, 50), first=(0, 0, 0), count=(2, 9, 9))
    assert fourier.find_extremum(values, grid) is None
    assert fourier.find_extremum(values, grid, sign=-1) is None
    assert fourier.extrema(values, grid, build.build(_P4).xray_structure) is None
    # three layers have one
    values = np.random.default_rng(1).normal(size=(3, 9, 9))
    grid = fourier.Grid.lattice(2, n_step=(40, 50, 50), first=(0, 0, 0), count=(3, 9, 9))
    assert fourier.find_extremum(values, grid).node[0] == 1


@pytest.mark.parametrize("nl", [1, 2, -1, -2])
def test_one_or_two_layers_give_neither_line_as_in_shelxl(tmp_path, nl):
    """shelxl, run with FMAP 2 3 nl and GRID 0 0 0 2 2 2 for nl of 1 or 2 (also negative), prints neither
    the highest peak nor the deepest hole and does not complain (docs/findings/fourier.md
    section 2.10); no layer has neighbours on both sides.  The run goes on."""
    _write_inputs(tmp_path, ["FMAP 2 3 %d" % nl, "GRID 0 0 0 2 2 2"])
    out = _run(tmp_path)
    assert "Highest peak" not in out and "Deepest hole" not in out
    assert "unique reflections after merging" in out
    assert "\nEND" in (tmp_path / "x.res").read_text()
    assert "Highest peak" not in (tmp_path / "x.lst").read_text()


@pytest.mark.parametrize("nl", [3, 4, -3])
def test_three_layers_are_enough_for_the_lines(tmp_path, nl):
    """With one layer that has a neighbour on each side shelxl prints both lines, and
    the same ones for 3 and 4 layers of the same start and increment."""
    from takanawa.dev import fourier_check
    _write_inputs(tmp_path, ["FMAP 2 3 %d" % nl, "GRID 0 0 0 2 2 2"])
    found = fourier_check.parse(_run(tmp_path))
    assert set(found) == {"Highest peak", "Deepest hole"}
    # layers along c at 0, 0.02, 0.04: the node of the peak is in the middle one
    assert 0.0 < found["Highest peak"].frac[2] < 0.04


@pytest.mark.parametrize("axis, expected", [(0, [True, True, False]),
                                           (1, [False, True, False]),
                                           (2, [False, True, True])])
def test_only_the_two_plane_directions_use_representative_index_limits(axis, expected):
    # In P4 the representative of (3,1,1) is (1,3,1), independently of how
    # an equivalent observed index was written.  The layer index has no limit.
    sg = sgtbx.space_group_info("P 4").group()
    h = np.array([[3, 1, 1], [1, 3, 1], [1, 3, 4]])
    coefficient = np.array([2 + 1j, 3 - 1j, 4 + 2j])
    grid = fourier.Grid(axis, (0, 0, 0), (0.02, 0.02, 0.02), (5, 5, 5))
    for representative_index in [(3, 1, 1), (-1, 3, 1), (1, 3, 1)]:
        kept_h, kept_f = fourier.limit_plane_indices(h, coefficient, [representative_index], sg, grid)
        assert np.array_equal(kept_h, h[expected])
        assert np.array_equal(kept_f, coefficient[expected])


def test_empty_fourier_classes_have_no_plane_coefficients():
    sg = sgtbx.space_group_info("P 4").group()
    grid = fourier.Grid(2, (0, 0, 0), (0.02, 0.02, 0.02), (5, 5, 5))
    h, data = fourier.limit_plane_indices(np.empty((0, 3)), [], [], sg, grid)
    assert h.shape == (0, 3) and data.shape == (0,)


def test_zero_coefficients_still_define_the_plane_limits():
    sg = sgtbx.space_group_info("P 4").group()
    grid = fourier.Grid(2, (0, 0, 0), (0.02, 0.02, 0.02), (5, 5, 5))
    indices = np.array([[1, 3, 1], [3, 3, 1]])
    # The zero residual of the high-index class must not shrink the plane.
    h = np.array([[3, 1, 1], [-3, -1, -1], [3, 3, 1]])
    data = np.array([2.0, 2.0, 0.0])
    kept_h, kept_f = fourier.limit_plane_indices(h, data, indices, sg, grid)
    assert np.array_equal(kept_h, h) and np.array_equal(kept_f, data)


@pytest.mark.parametrize("sign", [1, -1])
def test_highest_and_deepest_are_ranked_after_interpolating_all_local_extrema(sign):
    xs = build.build(_P4.replace("SYMM -X,-Y,Z\nSYMM -Y,X,Z\nSYMM Y,-X,Z\n", "")).xray_structure
    grid = fourier.Grid.lattice(2, (20, 20, 20), (0, 0, 0), (9, 9, 9))
    values = np.full((9, 9, 9), -20.0)
    first, second = (2, 2, 2), (6, 6, 6)
    values[first], values[second] = 10.0, 9.9
    for axis in range(3):
        for offset, height in [(-1, 9.0), (1, 9.0)]:
            neighbour = list(first)
            neighbour[axis] += offset
            values[tuple(neighbour)] = height
        for offset, height in [(-1, 6.0), (1, 9.8)]:
            neighbour = list(second)
            neighbour[axis] += offset
            values[tuple(neighbour)] = height
    expected = fourier._refine(values, grid, second, 1)
    assert expected.height > values[first]
    assert fourier.find_extremum(sign * values, grid, sign).node == first
    result = fourier.extrema(sign * values, grid, xs)
    selected = result.highest if sign == 1 else result.deepest
    assert selected.frac == pytest.approx(expected.frac)
    assert selected.height == pytest.approx(sign * expected.height)


def test_flat_and_monotone_maps_keep_their_interior_extrema_when_no_local_peak_exists():
    xs = build.build(_P4).xray_structure
    grid = fourier.Grid.lattice(2, (20, 20, 20), (0, 0, 0), (5, 5, 5))
    for values in [np.ones((5, 5, 5)), np.indices((5, 5, 5)).sum(axis=0).astype(float)]:
        result = fourier.extrema(values, grid, xs)
        assert result.highest.height == fourier.find_extremum(values, grid).height
        assert result.deepest.height == fourier.find_extremum(values, grid, -1).height
