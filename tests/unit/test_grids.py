"""The grid of the Fourier calculation (docs/findings/fourier.md).  The expected
grids are the FMAP and GRID lines shelxl 2025/1 printed for these cells, read as
(axis, number of layers, layers per cell, section nodes)."""

import numpy as np
import pytest
from cctbx import sgtbx, uctbx

from takanawa import fourier, grids


def group(symbol):
    return sgtbx.space_group_info(symbol).group()


def cell(*parameters):
    return uctbx.unit_cell(parameters)


def lattice(g):
    """(n_step, first) of a grid whose nodes are whole multiples of 1/n."""
    n_step = tuple(round(1.0 / s) for s in g.step)
    first = tuple(round(a * n) for a, n in zip(g.start, n_step))
    return n_step, first


def test_explicit_grid_is_read_as_shelxl_prints_it():
    g = grids.explicit_grid(3, 38, -1.429, -2, -2, 1.429, 2, 2)
    assert g.printed() == (3, (-1.429, -2.0, -2.0), (1.429, 2.0, 2.0), (38, 53, 53))
    g = grids.explicit_grid(1, 19, -3.125, 24, -2, 3.125, 1, 2)
    assert g.printed() == (1, (-3.125, 24.0, -2.0), (3.125, 1.0, 2.0), (19, 53, 53))


def test_explicit_grid_does_not_round_the_start_to_the_increment():
    g = grids.explicit_grid(2, 20, -0.3, -3, 0.5, 0.7, 2, 3)
    assert g.start == pytest.approx((-0.003, -0.03, 0.005))
    assert g.step == pytest.approx((0.007, 0.02, 0.03))


def test_explicit_grid_with_a_negative_count_has_103_nodes():
    g = grids.explicit_grid(3, -87, -1.19, -1, -1, 1.19, 1, 1)
    assert g.count == (87, 103, 103)
    assert g.fractions(0)[:2] == pytest.approx([-0.0119, 0.0])


# (symbol, cell, d_min, axis (1-3), layers nl, layers per cell, increments of the sections, first of the sections)
# printed by shelxl for deposited structures (COD 2023249, 1566848, 2244206, 2022811, 1571068)
# and for synthetic cells
SHELXL = [
    ("P -1", (9.3404, 13.1888, 17.4549, 79.515, 87.981, 88.516), 0.8299, 3, 38, 70, (50, 50), (-1, -1)),
    ("P 1 21/c 1", (12.6886, 9.2655, 11.6024, 90, 105.374, 90), 0.7686, 2, 14, 44, (50, 50), (-1, -1)),
    ("P 21 21 21", (8.0717, 9.1135, 22.5064, 90, 90, 90), 0.7696, 3, 27, 96, (50, 50), (-1, -1)),
    ("C 1 2/m 1", (10.5264, 6.7261, 10.8124, 90, 105.95, 90), 0.6165, 2, 13, 40, (100, 50), (-1, -1)),
    ("P c a 21", (13.7387, 20.5469, 8.4283, 90, 90, 90), 0.7461, 3, 22, 38, (50, 100), (-1, -1)),
    ("P 1 21/c 1", (7.161, 26.2706, 7.7474, 90, 95.495, 90), 0.7663, 1, 19, 32, (100, 50), (24, -1)),
    ("P b c a", (12.571619, 8.393956, 20.331872, 90, 90, 90), 0.7301, 2, 13, 40, (100, 50), (24, -1)),
    ("P 1", (10, 11, 20, 90, 90, 90), 0.8, 3, 82, 79, (50, 50), (-1, -1)),
    ("P 1", (10, 10, 10, 90, 90, 120), 0.8, 3, 56, 53, (50, 50), (-1, -1)),
    ("P 1", (10, 11, 6, 90, 90, 90), 1.0, 3, 23, 20, (50, 50), (-1, -1)),
    # two layer axes with the same number of layers (b and c, a and c): the shorter axis
    ("P 1 21/c 1", (14, 15, 16, 90, 90, 90), 1.0, 2, 16, 52, (50, 50), (-1, -1)),
    ("P 21 21 21", (6.308, 8.146, 6.466, 90, 90, 90), 1.0001, 1, 9, 24, (50, 50), (-1, -1)),
]


@pytest.mark.parametrize("symbol, parameters, d_min, axis, nl, n, steps, first", SHELXL,
                         ids=["%s %s" % (r[0], r[1][:3]) for r in SHELXL])
def test_automatic_grid_is_the_grid_shelxl_sets(symbol, parameters, d_min, axis, nl, n, steps, first):
    g = grids.automatic_grid(group(symbol), cell(*parameters), d_min)
    n_step, firsts = lattice(g)
    assert (g.axis + 1, g.count[0], n_step[0]) == (axis, nl, n)
    assert n_step[1:] == steps
    assert firsts == (-1,) + first
    assert g.count[1:] == (53, 53)


def test_of_equal_layer_counts_the_shorter_axis_is_taken_and_of_equal_lengths_the_later_one():
    # P2(1)/c, 14 x 15 x 16 A: b and c both have 16 layers (docs/findings/qpeaks-centric.md)
    g = grids.automatic_grid(group("P 1 21/c 1"), cell(14, 15, 16, 90, 90, 90), 1.0)
    assert g.axis == 1 and g.count[0] == 16
    g = grids.automatic_grid(group("P 1 21/c 1"), cell(14, 16, 15, 90, 90, 90), 1.0)
    assert g.axis == 2 and g.count[0] == 16
    # equal lengths: a tetragonal cell keeps the later of a and b (COD 2022948, P4nc)
    g = grids.automatic_grid(group("P 4 n c"), cell(10.79, 10.79, 11.15, 90, 90, 90), 0.783)
    assert g.axis == 1
    # lengths that differ in the fourth decimal only are equal
    g = grids.automatic_grid(group("P 4 n c"), cell(10.7900, 10.7904, 11.15, 90, 90, 90), 0.783)
    assert g.axis == 1


def test_a_large_cell_gets_the_103_node_sections():
    # shelxl: FMAP 2 3 -87, GRID -1.19 -1 -1 1.19 1 1 (a negative count marks the 103 grid)
    g = grids.automatic_grid(group("P 1"), cell(16, 16, 16, 90, 90, 90), 0.6)
    assert g == fourier.Grid.lattice(2, n_step=(84, 100, 100), first=(-1, -1, -1), count=(87, 103, 103))
    # 53 nodes while 0.02 L is at most d_min / 2
    g = grids.automatic_grid(group("P 1"), cell(14, 14, 14, 90, 90, 90), 0.6)
    assert g.count[1:] == (53, 53) and lattice(g)[0][1:] == (50, 50)


def test_the_box_of_a_group_covers_the_cell_with_the_asymmetric_unit_volume():
    for symbol, volume in [("P 1", 1.0), ("P -1", 0.5), ("P 1 21/c 1", 0.25), ("P b c a", 0.125),
                           ("P 21 21 21", 0.25), ("C 1 2/c 1", 0.125)]:
        g = grids._group_key(group(symbol))
        for axis in range(3):
            ranges, starts = grids.layer_box(g, axis)
            assert ranges[0] * ranges[1] * ranges[2] == pytest.approx(volume)
            assert grids.covers(g, ranges, starts)


def test_a_box_that_is_too_small_does_not_cover():
    g = grids._group_key(group("P 1 21/c 1"))
    assert not grids.covers(g, (0.25, 0.25, 0.25), (0.0, 0.0, 0.0))
    assert not grids.covers(g, (0.25, 0.5, 1.0), (0.0, 0.0, 0.0))     # x only reflects: 1/2 at best


def test_the_longer_in_plane_axis_is_the_one_reduced():
    """P 1 21/c 1 with the layers along a: y or z can take the half range; shelxl
    reduces the longer axis (docs/findings/fourier.md)."""
    g = grids._group_key(group("P 1 21/c 1"))
    long_b = grids.layer_box(g, 0, (7.0, 26.0, 8.0))
    long_c = grids.layer_box(g, 0, (7.0, 8.0, 26.0))
    assert long_b[0][1] < 1.0 and long_b[0][2] == 1.0
    assert long_c[0][2] < 1.0 and long_c[0][1] == 1.0


def test_the_layer_count_of_a_103_node_grid_is_listed_negative():
    # FMAP 2 3 -87 in shelxl's listing (see above): the 103-node sections give a negative count
    g = grids.automatic_grid(group("P 1"), cell(16, 16, 16, 90, 90, 90), 0.6)
    assert grids.listed_layers(g) == -87
    g = grids.automatic_grid(group("P 1"), cell(14, 14, 14, 90, 90, 90), 0.6)
    assert grids.listed_layers(g) == g.count[0] > 0
    assert grids.listed_layers(grids.explicit_grid(3, -1, 0, 0, 0, 2, 2, 2)) == -1


@pytest.mark.parametrize("symbol", ["P 1", "P 1 21/c 1", "P b c a", "R -3 :H", "F m -3 m", "P 63/m m c"])
def test_covers_is_the_test_of_the_points_of_the_cell_images_in_the_box(symbol):
    """The box test made from the residues that the boxes of a group share is the one on the images of the test points."""
    import itertools
    from cctbx import sgtbx
    key = grids._group_key(sgtbx.space_group_info(symbol).group())
    rotations, translations = grids._operators(key)
    images = np.einsum("oij,pj->opi", rotations, grids._test_points()) + translations[:, None, :]

    def by_images(ranges, starts):
        inside = np.all(((images - np.array(starts)) % 1.0) <= np.array(ranges) + 1e-9, axis=2)
        return bool(np.all(inside.any(axis=0)))

    for ranges in itertools.product((0.25, 0.5, 1.0), repeat=3):
        for starts in ((0.0, 0.0, 0.0), (0.0, 0.25, 0.25), (0.25, 0.0, 0.25)):
            assert grids.covers(key, ranges, starts) == by_images(ranges, starts)


def test_points_of_the_boxes_are_those_of_numpy_random():
    """grids makes them itself (numpy.random is slow to import); they are the ones its boxes were fitted with."""
    grids._POINTS = None
    assert np.array_equal(grids._test_points(), np.random.default_rng(20261012).random((1500, 3)))
