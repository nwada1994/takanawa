"""The grid of shelxl's Fourier calculation (docs/findings/fourier.md).

shelxl lists the grid it sets itself as an FMAP line (code, axis, number of
layers nl) and a GRID line (the start of each of the layer, across and down
directions, and the increments, all times 100).  The layers are perpendicular
to `axis`; across and down are the next two axes in cyclic order (axis 3: across
a, down b; axis 1: across b, down c; axis 2: across c, down a).  Nodes are
start + i * increment, with the start and the increment as written (real
numbers: shelxl does not round a start to a multiple of the increment); the
sections have 53 x 53 nodes, or 103 x 103 when nl is negative.

What is exact here, from shelxl's output on 18 deposited structures and on
synthetic cells (all with `-t1`):

- an explicit FMAP code axis nl and GRID, read as above (explicit_grid);
- the form of the automatic grid: the layers are 1/N apart from one node before
  0 up to one node past the end of the range, and the two other directions have
  53 nodes (103 for large cells) 0.02 (0.01 for a half range) apart, starting one
  node before their range.

What is a fit, not a rule shelxl states: the box of the cell (a hypothesis that fits most
of what was seen: for each layer axis the box with the least range on that axis that
covers the cell, then the least volume; found here by trying boxes against the symmetry
operators, not by a table), the number of layers N, and the choice of the layer axis.
They give shelxl's grid for 16 of the 18 deposited structures and 183 of 195
synthetic cells they were fitted to, and for 17 of 32 synthetic cells made
afterwards; the grids that differ are listed in the tests with the grid each program
sets.  Building the box from the International Tables asymmetric unit (cctbx's
direct_space_asu) was tried and kept out: it gives shelxl's grid for 6 of the 18 and 7
of the 32 (docs/findings/fourier.md section 3.1), because shelxl's box is not that one.
Where the grid is not shelxl's, the nodes differ and so does the position of an
interpolated peak, by 0.015 A in the median and up to 0.06 A (the criterion is
0.02 A); the heights of weak peaks do not change by more than 0.01 e/A^3.
"""

from __future__ import annotations

import math
from functools import lru_cache
from itertools import product

import numpy as np

from .fourier import Grid

KAPPA = 3.1             # layers per L / d_min
PART_OFFSET = 0.55      # added before rounding up when the range of the layer axis is a part of the cell
STEP_RATIO = 0.5        # the 53-node grid (0.02) is used while 0.02 L_across <= 0.5 d_min, else 103 nodes (0.01)
# a layer axis is accepted while the largest step in a section (Angstrom) is at most
# 0.54 d_min - 0.02 - 0.003 N d_min: fitted, with the other constants, to the grids
# shelxl set for 18 deposited structures and for synthetic cells of P1 and nine other
# space groups (docs/findings/fourier.md section 3)
ACCEPT_SLOPE = 0.54
ACCEPT_OFFSET = -0.02
ACCEPT_LAYERS = 0.003
# two layer axes with the same number of layers: shelxl took the shorter axis in both unequal ties
# seen (P2(1)/c 14 x 15 x 16 A, b and not c; P2(1)2(1)2(1) 6.31 x 8.15 x 6.47 A, a and not c; docs/findings/
# qpeaks-centric.md), the later axis among equal lengths (tetragonal, trigonal and cubic cells).  Lengths
# equal to this many decimals (Angstrom) count as equal.
TIE_DIGITS = 3

_RANGES = (1 / 8, 1 / 6, 1 / 4, 1 / 3, 1 / 2, 1.0)
_STARTS = (0.0, 0.25)
_TOLERANCE = 1e-9


def explicit_grid(axis, nl, sl, sa, sd, dl, da, dd):
    """The Grid of FMAP code axis nl and GRID sl sa sd dl da dd: the layers are
    perpendicular to `axis` (1-3), nodes start at sl, sa, sd and are dl, da, dd
    apart (all times 100, any real numbers: shelxl does not round the start to
    a multiple of the increment, docs/findings/fourier.md section 2.1).  The
    sections are 53 x 53 nodes, or 103 x 103 when nl is negative."""
    nodes = 103 if nl < 0 else 53
    return Grid(axis=axis - 1,
                start=(sl / 100.0, sa / 100.0, sd / 100.0),
                step=(dl / 100.0, da / 100.0, dd / 100.0),
                count=(abs(int(nl)), nodes, nodes))


def listed_layers(grid):
    """The number of layers nl as the FMAP line of name.lst writes it: negative for the 103-node
    sections (shelxl's convention, whether the grid is explicit or automatic: `FMAP 2 3 -87` in
    tests/unit/test_grids.py)."""
    return -grid.count[0] if grid.count[1] > 53 else grid.count[0]


@lru_cache(maxsize=64)
def _operators(group_key):
    """(rotations (n, 3, 3), translations (n, 3)) of all operators of the space
    group (centring and inversion included), from the xyz strings of the key."""
    from cctbx import sgtbx
    ops = [sgtbx.rt_mx(xyz) for xyz in group_key]
    rotations = np.array([op.r().as_double() for op in ops]).reshape(-1, 3, 3)
    translations = np.array([op.t().as_double() for op in ops]).reshape(-1, 3)
    return rotations, translations


def _group_key(space_group):
    """A hashable key of a cctbx space group: the xyz strings of all its operators."""
    return tuple(sorted(op.as_xyz() for op in space_group.all_ops()))


_POINTS = None


# the state of numpy's PCG64 as default_rng(20261012) seeds it, and PCG's multiplier: the test points are the numbers that
# rng.random((1500, 3)) of it gives, made here because numpy.random takes 20 ms to import on macOS (4 ms on Linux)
_PCG_STATE = 258420760993870749347750337791301457869
_PCG_INCREMENT = 272728222272894517524242812836162620421
_PCG_MULTIPLIER = 0x2360ED051FC65DA44385DF649FCCF645


def _test_points():
    """Points of the cell (a fixed pseudo-random set) to check a box against."""
    global _POINTS
    if _POINTS is None:
        state, m128, m64 = _PCG_STATE, (1 << 128) - 1, (1 << 64) - 1
        numbers = []
        for _ in range(4500):
            state = (state * _PCG_MULTIPLIER + _PCG_INCREMENT) & m128
            word, turn = (state >> 64) ^ (state & m64), state >> 122     # XSL-RR: the halves, turned
            numbers.append((((word >> turn) | (word << (64 - turn))) & m64) >> 11)
        _POINTS = np.array(numbers, dtype=np.float64).reshape(1500, 3) * 2.0 ** -53
    return _POINTS


@lru_cache(maxsize=8)
def _images(group):
    """The images of the test points under every operator of the group: (operators, points, 3)."""
    rotations, translations = _operators(group)
    return np.einsum("oij,pj->opi", rotations, _test_points()) + translations[:, None, :]


@lru_cache(maxsize=64)
def _residue(group, axis, start):
    """(image - start) modulo 1 along one axis, for every operator and point: (operators, points).  The boxes of one group
    share a few of them (the starts are 0 and 1/4)."""
    return (_images(group)[:, :, axis] - start) % 1.0


def covers(group, ranges, starts):
    """Whether the box covers the cell: every point has a symmetry image inside
    the box (the box is a union of the ranges from the starts, taken modulo 1)."""
    inside = _residue(group, 0, float(starts[0])) <= float(ranges[0]) + 1e-9
    for axis in (1, 2):
        inside &= _residue(group, axis, float(starts[axis])) <= float(ranges[axis]) + 1e-9
    return bool(np.all(inside.any(axis=0)))


@lru_cache(maxsize=256)
def _valid_boxes(group, layer_axis):
    """The boxes that cover the cell with the least range on the layer axis (always
    starting at 0), of those the ones of least volume: a list of (ranges, starts).
    Of the two other axes a half range starts at 0 or at 1/4."""
    others = [(layer_axis + 1) % 3, (layer_axis + 2) % 3]
    for r_l in _RANGES:
        found, volume_best = [], None
        for r_a, r_d in product((1.0, 0.5), repeat=2):
            volume = r_l * r_a * r_d
            if volume_best is not None and volume > volume_best + _TOLERANCE:
                continue
            for s_a, s_d in product(_STARTS, repeat=2):
                if (r_a == 1.0 and s_a != 0.0) or (r_d == 1.0 and s_d != 0.0):
                    continue
                ranges, starts = [0.0] * 3, [0.0] * 3
                ranges[layer_axis] = r_l
                ranges[others[0]], starts[others[0]] = r_a, s_a
                ranges[others[1]], starts[others[1]] = r_d, s_d
                if covers(group, ranges, starts):
                    if volume_best is None or volume < volume_best - _TOLERANCE:
                        found, volume_best = [], volume
                    found.append((tuple(ranges), tuple(starts)))
        if found:
            return found
    return [((1.0, 1.0, 1.0), (0.0, 0.0, 0.0))]


def layer_box(group, layer_axis, lengths=(1.0, 1.0, 1.0)):
    """(ranges, starts) of the box for the layer axis: the least range on the layer
    axis that covers the cell, then the least volume; of the two other axes the longer
    is the one reduced to half (the shorter needs less), starting at 0 if that covers
    and else at 1/4.  A fit to shelxl's grids, not the International Tables asymmetric
    unit and not a rule known to be shelxl's (module notes)."""
    others = [(layer_axis + 1) % 3, (layer_axis + 2) % 3]

    def preference(box):
        ranges, starts = box
        reduced = [i for i in others if ranges[i] < 1.0]
        return (-sum(lengths[i] for i in reduced), sum(starts[i] for i in others))

    return min(_valid_boxes(group, layer_axis), key=preference)


def _obliquity(unit_cell):
    """(a a*)(b b*)(c c*): 1 for a cell with right angles, 1 / sin^2 beta for a
    monoclinic cell, 1 / sin^2 gamma for hexagonal axes."""
    a, b, c = unit_cell.parameters()[:3]
    ar, br, cr = unit_cell.reciprocal_parameters()[:3]
    return a * ar * b * br * c * cr


def _layers(unit_cell, axis, r_layer, d_min):
    """(N, n): layers per cell and in the range, for the layer axis.  Fitted to the
    grids of shelxl in 213 cases: for the whole cell n = ceil(KAPPA x) + 1, for a part
    n = ceil(KAPPA x + PART_OFFSET), x = L r f / d_min (L the edge, r the range, f
    the obliquity of the cell)."""
    length = unit_cell.parameters()[axis]
    x = length * r_layer * _obliquity(unit_cell) / d_min
    if r_layer >= 1.0:
        n = math.ceil(KAPPA * x - 1e-9) + 1
    else:
        n = math.ceil(KAPPA * x + PART_OFFSET - 1e-9)
    return round(n / r_layer), n


def _options(group, unit_cell, d_min):
    """One candidate for each layer axis, with the box of the least range on it."""
    lengths = unit_cell.parameters()[:3]
    options = []
    for axis in range(3):
        in_plane = [(axis + 1) % 3, (axis + 2) % 3]
        ranges, starts = layer_box(group, axis, lengths)
        N, n = _layers(unit_cell, axis, ranges[axis], d_min)
        # the step of the 53-node sections (0.02, or 0.01 on a half range);
        # shelxl judges the axis by it before it widens the sections
        step = max((0.02 if ranges[i] >= 1.0 else 0.01) * lengths[i] for i in in_plane)
        options.append(dict(axis=axis, ranges=ranges, starts=starts, N=N, n=n, nl=n + 3, step=step))
    return options


def automatic_grid(space_group, unit_cell, d_min):
    """The Grid shelxl would set for this space group, cell and resolution (a
    fit, see the module notes): of the three layer axes, each with its box of the
    least range on it, the one with the fewest layers whose sections are fine
    enough (of equal layer counts the shorter axis, the finer layer spacing; of
    equal lengths the later axis); if none is enough, the longest axis."""
    group = _group_key(space_group)
    lengths = unit_cell.parameters()[:3]
    options = _options(group, unit_cell, d_min)
    accepted = [o for o in options
                if o["step"] <= ACCEPT_SLOPE * d_min + ACCEPT_OFFSET - ACCEPT_LAYERS * o["N"] * d_min + 1e-9]
    if accepted:
        chosen = min(accepted, key=lambda o: (o["nl"], round(lengths[o["axis"]], TIE_DIGITS), -o["axis"]))
    else:
        longest = max(lengths)
        chosen = [o for o in options if lengths[o["axis"]] == longest][-1]
    return _build(chosen, lengths, d_min)


def _wide(ranges, across, lengths, d_min):
    """Whether the sections have 103 nodes of 0.01: when the across axis, with its
    whole range, would be too coarse at 0.02."""
    return ranges[across] >= 1.0 and 0.02 * lengths[across] > STEP_RATIO * d_min + 1e-9


def _build(option, lengths, d_min):
    axis = option["axis"]
    across, down = (axis + 1) % 3, (axis + 2) % 3
    wide = _wide(option["ranges"], across, lengths, d_min)
    n_step = [option["N"], 0, 0]
    first = [-1, 0, 0]
    count = [option["n"] + 3, 103 if wide else 53, 103 if wide else 53]
    for which, ax in ((1, across), (2, down)):
        r = option["ranges"][ax]
        s = option["starts"][ax]
        if wide:
            n_step[which] = 100
            first[which] = round(s / 0.01) - 1
        elif r >= 1.0:
            n_step[which] = 50
            first[which] = -1
        else:
            n_step[which] = 100
            first[which] = round(s / 0.01) - 1
    return Grid.lattice(axis, n_step, first, count)
