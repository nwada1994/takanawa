"""fourier._refine_nodes makes the peaks of many nodes at once with the arithmetic of _refine (issue #10): the same Peak for every node,
bit for bit, also where a node is not a maximum along an axis (the parabola has no vertex: the node itself) and where the three
neighbours are equal."""

import numpy as np
import pytest

from takanawa import fourier, grids


def a_grid():
    return grids.Grid.lattice(0, [20, 50, 100], [-1, -1, 4], [30, 53, 53])


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_the_peaks_of_all_the_nodes_are_those_of_one_node_at_a_time(sign, seed):
    grid = a_grid()
    rng = np.random.default_rng(seed)
    values = rng.normal(0, 1, (12, 20, 17))
    values[3, 3, 3] = values[3, 3, 4] = values[3, 3, 2] = 0.5          # equal neighbours along an axis: c = 0
    values[5, 5, 5] = 100.0                                             # a sharp maximum
    v = sign * values
    nodes = fourier.local_maxima(v, fourier.NEIGHBOURS)
    every = np.argwhere(np.ones((10, 18, 15), dtype=bool)) + 1          # every inner node, maximum or not
    for chosen in (nodes, every, nodes[:0]):
        many = fourier._refine_nodes(v, grid, chosen, sign)
        one = [fourier._refine(v, grid, tuple(node), sign) for node in chosen]
        assert many == one
        assert all(type(p.height) is float and type(n) is int for p in many for n in p.node)
