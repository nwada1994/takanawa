"""The difference Fourier synthesis and its extrema (spec §8.6, §9.2;
docs/findings/fourier.md).

shelxl computes the map on a grid of nodes in layers, and what it reports for a
peak is a property of that grid, not of the continuous map:

- the coefficients are w (Fo' - |F0|) exp(i phi0) with Fo' and F0 the data of
  fourier_data.py (the anomalous part taken out), and the weight
  w = 1 / (1 + (2 sigma'(Fo'^2) / |F0|^2)^2), sigma' on the Fc scale;
- the nodes are start + i * step along each of the three directions of the grid
  (layers, across, down; see grids.py), with the start and the step as the GRID
  instruction gives them (or as shelxl sets them);
- when the start of the third direction is not zero, shelxl's map is the map of
  the coefficients with a phase shift of sign(k) * 2 pi / 100 on the index k of
  that direction (TWIST);
- the reflections with an index along the layer axis only count twice when a SYMM
  operator of the .ins reverses it (AXIAL_FACTOR);
- local maxima are interpolated: each coordinate moves to the vertex of the
  parabola through the node and its two neighbours on that axis, and the
  height is the mean of the three vertex values; Highest/Deepest are selected
  by those interpolated heights and keep them when moved onto special sites.

This module calculates the map for a given Grid.  The listing uses extrema();
the Q peak list uses peak_list(), with its own selection and correction steps.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from cctbx import miller
from cctbx.array_family import flex

from . import extinction, fourier_data
from .reflections import index_array, miller_indices

def weight(sigma, f0):
    """The weight of a difference-map coefficient: sigma' = sigma(Fo'^2) on the
    Fc scale, f0 = |F0|.  Measured with shelxl on synthetic data
    (docs/findings/fourier.md): 1 / (1 + (2 sigma' / |F0|^2)^2)."""
    f0_sq = np.maximum(np.asarray(f0, dtype=float) ** 2, 1e-30)
    return 1.0 / (1.0 + (2.0 * np.asarray(sigma, dtype=float) / f0_sq) ** 2)


def coefficients(fo_sq, sigma, f0, calc_scale=None):
    """The complex coefficients w (Fo' - |F0|) F0 / |F0| of the difference map, from
    Fo'^2 and sigma' (on the Fc scale) and the complex F0 (f'' left out) of each
    Friedel class; Fo' is zero for a negative Fo'^2.  `calc_scale` multiplies F0 in the
    difference (SWAT: A, docs/findings/swat.md; negative at low angles where g is above 1, and
    the phase is then that of A F0).  The weight is that of the Fc of the difference, |A F0|
    (SHELXL's, docs/findings/swat.md, "The weight of the difference map")."""
    f0 = np.asarray(f0, dtype=complex)
    amplitude = np.abs(f0)
    fo = np.sqrt(np.maximum(np.asarray(fo_sq, dtype=float), 0.0))
    unit = np.where(amplitude > 0, f0 / np.maximum(amplitude, 1e-30), 0.0)
    calculated = amplitude
    if calc_scale is not None:
        calc_scale = np.asarray(calc_scale, dtype=float)
        calculated, unit = amplitude * np.abs(calc_scale), np.where(calc_scale < 0, -unit, unit)
    return weight(sigma, calculated) * (fo - calculated) * unit


def difference_coefficients(data, symmetry, xs, calc_scale=None, zero=None):
    """(miller indices, complex coefficients) of the difference map for the
    FourierData `data`: w (Fo' - |F0|) F0 / |F0| for each Friedel class.  `zero`: the F0 of the classes where they are not those of the
    structure at the classes' indices (a general twin: Refinement.class_f0)."""
    if zero is None:
        _, zero = fourier_data.structure_factors(data.indices, symmetry, xs, parts="F0")
    return miller_indices(data.indices), coefficients(data.fo_sq, data.sigma, zero, calc_scale)


def p1_coefficients(indices, coefficients, symmetry):
    """The coefficients of every index of P1, Friedel opposites included:
    (h array (n, 3), complex array (n,))."""
    ms = miller.set(symmetry, indices, anomalous_flag=False)
    values = np.asarray(coefficients, dtype=complex)
    arr = miller.array(ms, flex.complex_double(flex.double(np.ascontiguousarray(values.real)),
                                               flex.double(np.ascontiguousarray(values.imag))))
    p1 = arr.expand_to_p1().generate_bijvoet_mates()
    return index_array(p1.indices()), p1.data().as_numpy_array()


@dataclass(frozen=True)
class Grid:
    """The grid of a Fourier calculation: layers perpendicular to `axis`
    (0, 1, 2), then 'across' and 'down' the next two axes in cyclic order
    (axis 3: across a, down b; axis 1: across b, down c; axis 2: across c,
    down a).  Along each of the three (layer, across, down) the nodes are
    start + i * step (fractions of the cell edge) for i < count, the margin
    nodes included."""
    axis: int
    start: tuple
    step: tuple
    count: tuple

    @classmethod
    def lattice(cls, axis, n_step, first, count):
        """The grid whose nodes are whole multiples of 1/n_step (per direction),
        from the multiple `first` on."""
        return cls(axis=axis,
                   start=tuple(f / n for f, n in zip(first, n_step)),
                   step=tuple(1.0 / n for n in n_step),
                   count=tuple(count))

    def physical_axes(self):
        """The physical axis (0, 1, 2) of (layer, across, down)."""
        return (self.axis, (self.axis + 1) % 3, (self.axis + 2) % 3)

    def fractions(self, which):
        """Fractional coordinates of all nodes along (layer, across, down)[which]."""
        return self.start[which] + np.arange(self.count[which]) * self.step[which]

    @property
    def twisted(self):
        """Whether shelxl's map of this grid carries the phase shift TWIST: when
        the start of the 'down' direction is not zero."""
        return self.start[2] != 0.0

    def printed(self):
        """(axis (1-3), start, step) as the GRID line gives them, times 100 and
        to the three decimals shelxl prints: grids with the same printed form are
        the same grid."""
        return (self.axis + 1,
                tuple(round(100.0 * v, 3) for v in self.start),
                tuple(round(100.0 * v, 3) for v in self.step),
                tuple(self.count))


# shelxl's map is not the plain Fourier sum when the start of the 'down' direction
# of the grid is not zero: the coefficient of every reflection whose index k along
# that direction is not 0 has the extra phase sign(k) * TWIST.  Found from shelxl's
# own .fcf and the grid it prints, on 14 deposited structures (position within
# 0.001 A against 0.02-0.08 A without it), and on one structure with the start of
# the 'down' direction, its increment and the other starts changed
# (docs/findings/fourier.md section 2.6).  Why is not known.
TWIST = 2.0 * np.pi / 100.0


def twisted(h, f, grid):
    """The coefficients `f` (at the P1 indices `h`, array (n, 3)) as shelxl's map
    of `grid` has them: with the phase shift sign(k) * TWIST on the index k along
    the 'down' direction when the grid has a non-zero start there."""
    if not grid.twisted:
        return f
    down = grid.physical_axes()[2]
    return f * np.exp(1j * TWIST * np.sign(h[:, down]))


# The reflections that have an index along the layer axis of the grid and no other ((0 0 l) for
# layers perpendicular to c) weigh twice in shelxl's map when one of the SYMM operators of the
# .ins turns that index into minus itself (h R = -h): the centre of symmetry and the centring
# translations of LATT do not count, so that for a centric group it is the operators the .ins
# lists that decide (P2(1)/c with -X,1/2+Y,1/2-Z reverses the index along a and c, not along b; with
# X,1/2-Y,1/2+Z written instead, along b only).  Seen on 300 made-up structures in 90 space groups
# and on 34 deposited ones: the map made from shelxl's own .fcf then has its peaks (docs/findings/
# qpeaks.md section 6).  The tetragonal, trigonal, hexagonal and cubic groups are not all explained
# by it (spec I-27).
AXIAL_FACTOR = 2.0


def listed_operators(ins):
    """The SYMM operators of the .ins (insfile.InsFile) as cctbx matrices, in the order listed."""
    from cctbx import sgtbx
    return [sgtbx.rt_mx("".join(text.split())) for text in ins.symm]


def reverses_axis(operators, axis):
    """Whether one of the operators (sgtbx.rt_mx) turns the index of a reflection along the physical
    axis `axis` (0, 1, 2) into minus itself."""
    unit = np.zeros(3, dtype=int)
    unit[axis] = 1
    for op in operators:
        rotation = np.array(op.r().as_double()).reshape(3, 3).round().astype(int)
        if np.array_equal(unit @ rotation, -unit):
            return True
    return False


def layer_axial(h, f, grid, operators):
    """The coefficients `f` (at the P1 indices `h`) of shelxl's map: the reflections with an index
    along the layer axis of `grid` only are weighed AXIAL_FACTOR when an operator reverses it
    (reverses_axis)."""
    layer = grid.physical_axes()[0]
    if not reverses_axis(operators, layer):
        return f
    others = [a for a in range(3) if a != layer]
    axial = (h[:, others[0]] == 0) & (h[:, others[1]] == 0) & (h[:, layer] != 0)
    return np.where(axial, f * AXIAL_FACTOR, f)


def limit_plane_indices(h, f, indices, space_group, grid):
    """Keep the P1 coefficients within SHELXL's two-dimensional Fourier plane.

    Each plane direction is bounded by the largest absolute index of SHELXL's
    Friedel-class representatives (largest (l, k, h)).  The layer direction is
    not bounded: symmetry-related indices outside the representative range still
    contribute to its phase.  The limit belongs to the Fourier plane, not to the
    metric or a named space group (docs/findings/qpeaks.md section 19).
    """
    from .reflections import index_array, representatives as class_representatives
    h = np.asarray(h, dtype=np.int64).reshape(-1, 3)
    f = np.asarray(f, dtype=complex)
    if not len(indices):
        return h[:0], f[:0]
    representatives = class_representatives(index_array(indices), space_group, True)
    limits = np.abs(representatives).max(axis=0)
    plane = grid.physical_axes()[1:]
    keep = (np.abs(h[:, plane]) <= limits[list(plane)]).all(axis=1)
    return h[keep], f[keep]


def density_on_grid(h, f, volume, grid):
    """The density at every node of `grid` as an array indexed (layer, across,
    down): (1/V) sum F exp(-2 pi i h.x).  The coefficients are put on the dense
    array of indices, and the sum over each of the three indices is a product
    with the matrix exp(-2 pi i h x_node) of that direction."""
    axes = grid.physical_axes()
    h = np.asarray(h, dtype=np.int64).reshape(-1, 3)
    hmax = [int(np.abs(h[:, ax]).max()) if len(h) else 0 for ax in range(3)]
    dense = np.zeros([2 * m + 1 for m in hmax], dtype=complex)
    np.add.at(dense, tuple(h[:, ax] + hmax[ax] for ax in range(3)), f)
    # contract the physical axes in the order (layer, across, down)
    result = dense
    for which, ax in enumerate(axes):
        indices = np.arange(-hmax[ax], hmax[ax] + 1)
        matrix = np.exp(-2j * np.pi * np.outer(grid.fractions(which), indices))
        # contract axis `ax` of the array (its size changes from 2 hmax + 1 to the
        # number of nodes); the new axis goes where the old one was
        result = np.moveaxis(np.tensordot(matrix, result, axes=(1, ax)), 0, ax)
    return np.transpose(result.real / volume, axes)


def _vertex(fm, f0, fp):
    """(offset of the vertex in steps, value there) of the parabola through
    three equally spaced values; the node itself when it is not a maximum."""
    c = 0.5 * (fm + fp) - f0
    if c >= 0.0:
        return 0.0, f0
    b = 0.5 * (fp - fm)
    return -b / (2.0 * c), f0 - b * b / (4.0 * c)


@dataclass
class Peak:
    height: float
    frac: tuple             # fractional coordinates (x, y, z), as the grid frame gives them
    node: tuple             # the highest node, (layer, across, down) indices into the grid array


def _refine(v, grid, node, sign):
    """The Peak of the node `node` of v = sign * values: the vertex of the parabola
    on each axis and the mean of the three vertex values."""
    f0 = v[node]
    coordinate = [0.0, 0.0, 0.0]
    total = 0.0
    for which in range(3):
        lo = list(node)
        hi = list(node)
        lo[which] -= 1
        hi[which] += 1
        t, vertex_value = _vertex(v[tuple(lo)], f0, v[tuple(hi)])
        fractions = grid.start[which] + (node[which] + t) * grid.step[which]
        coordinate[grid.physical_axes()[which]] = float(fractions)
        total += vertex_value
    return Peak(height=float(sign * total / 3.0), frac=tuple(coordinate), node=tuple(int(i) for i in node))


def _refine_nodes(v, grid, nodes, sign):
    """[_refine(v, grid, node, sign) for node in nodes] (the rows of `nodes`, none of them on the border of the box), made for all the
    nodes at once: the same operations one by one on arrays, so the same bits (a map has some thousand maxima; this takes the
    fifth of the time of the loop)."""
    nodes = np.asarray(nodes, dtype=np.intp).reshape(-1, 3)
    if len(nodes) == 0:
        return []
    f0 = v[nodes[:, 0], nodes[:, 1], nodes[:, 2]]
    physical = grid.physical_axes()
    coordinates = np.empty((len(nodes), 3))
    total = 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        for which in range(3):
            lo, hi = nodes.copy(), nodes.copy()
            lo[:, which] -= 1
            hi[:, which] += 1
            fm = v[lo[:, 0], lo[:, 1], lo[:, 2]]
            fp = v[hi[:, 0], hi[:, 1], hi[:, 2]]
            c = 0.5 * (fm + fp) - f0
            b = 0.5 * (fp - fm)
            not_a_maximum = c >= 0.0
            t = np.where(not_a_maximum, 0.0, -b / (2.0 * c))
            vertex_value = np.where(not_a_maximum, f0, f0 - b * b / (4.0 * c))
            coordinates[:, physical[which]] = grid.start[which] + (nodes[:, which] + t) * grid.step[which]
            total = total + vertex_value
    heights = sign * total / 3.0
    return [Peak(height=float(height), frac=tuple(frac), node=tuple(node))
            for height, frac, node in zip(heights.tolist(), coordinates.tolist(), nodes.tolist())]


def find_extremum(values, grid, sign=1):
    """The highest (sign = 1) or deepest (sign = -1) peak of `values` (the array
    of density_on_grid): the node, then the vertex of the parabola on each axis
    and the mean of the three vertex values.  Only nodes with both neighbours on
    every axis inside the box are candidates; None when there is none (fewer than
    three nodes along an axis: shelxl then gives no highest peak and no deepest
    hole, docs/findings/fourier.md section 2.10)."""
    v = sign * values
    if min(v.shape) < 3:
        return None
    inner = np.full(v.shape, -np.inf)
    inner[1:-1, 1:-1, 1:-1] = v[1:-1, 1:-1, 1:-1]
    node = np.unravel_index(int(np.argmax(inner)), v.shape)
    return _refine(v, grid, node, sign)


def extremum_near(values, grid, frac, sign=1, radius=3):
    """The peak (hole for sign = -1) of `values` among the nodes within `radius`
    nodes of the point `frac` (a lattice translation of it may be what lies in the
    box), refined as find_extremum does.  None if no such node is inside the box,
    or if the highest of them is not a local maximum of the map (no node of its 26
    neighbours is higher): the point is then on a slope, not at a peak."""
    v = sign * values
    axes = grid.physical_axes()
    best = None
    for shift in np.array(np.meshgrid(*[(-1, 0, 1)] * 3)).reshape(3, -1).T:
        centre = [int(round((frac[axes[w]] + shift[axes[w]] - grid.start[w]) / grid.step[w])) for w in range(3)]
        ranges = [range(max(1, c - radius), min(v.shape[w] - 2, c + radius) + 1)
                  for w, c in enumerate(centre)]
        for i in ranges[0]:
            for j in ranges[1]:
                for k in ranges[2]:
                    if best is None or v[i, j, k] > v[best]:
                        best = (i, j, k)
    if best is None:
        return None
    around = v[best[0] - 1:best[0] + 2, best[1] - 1:best[1] + 2, best[2] - 1:best[2] + 2]
    if around.max() > v[best]:
        return None
    return _refine(v, grid, best, sign)


@lru_cache(maxsize=64)
def _shift_table(reach):
    table = np.array(np.meshgrid(*[np.arange(-r, r + 1) for r in reach],
                                 indexing="ij")).reshape(3, -1).T.astype(float)
    table.setflags(write=False)
    return table


def _shifts(reach):
    """All integer lattice translations (n, 3) with |t_i| <= reach[i] (one table for each reach, shared: do not change it)."""
    return _shift_table(tuple(int(r) for r in reach))


def shortest_vectors(delta, unit_cell, every_row=True):
    """For each row of `delta` (fractional, shape (n, 3)): (the length in Angstrom of
    the shortest of the vectors delta + t over all lattice translations t, and that
    t as an integer array), both with a row per row of `delta`.  With
    `every_row` False only the shortest of all the rows is certain (the others may
    not be their shortest; the search is then as small as for that one).

    The translations are not limited to -1, 0, 1 around the rounded vector: that
    is the shortest only for a cell whose axes are nearly orthogonal and of
    similar length.  Any vector v of length L has |v_i| <= L a*_i along the axis
    i (a*_i the reciprocal length), so once a first length L is known, no
    translation with |delta_i + t_i| > L a*_i, that is |t_i| > |delta_i| + L a*_i,
    can give a shorter one, and the search covers exactly that range."""
    delta = np.asarray(delta, dtype=float).reshape(-1, 3)
    base = np.round(delta)
    reduced = delta - base
    ortho = np.array(unit_cell.orthogonalization_matrix()).reshape(3, 3)

    def search(shifts, rows):
        cart = (reduced[rows][:, None, :] + shifts[None, :, :]) @ ortho.T
        squares = (cart ** 2).sum(axis=-1)
        best = squares.argmin(axis=1)
        return np.sqrt(squares[np.arange(len(best)), best]), shifts[best]

    everyone = np.arange(len(delta))
    length, shift = search(_shifts((1, 1, 1)), everyone)
    bound = (length.max() if every_row else length.min()) if len(length) else 0.0
    reach = np.floor(np.abs(reduced).max(axis=0)
                     + bound * np.array(unit_cell.reciprocal_parameters()[:3]) + 1e-9)
    if reach.max() > 1:
        length, shift = search(_shifts(reach), everyone)
    return length, (shift - base).astype(np.int64)


def shortest_length(delta, unit_cell):
    """The length in Angstrom of the shortest of the vectors delta + t, over the
    rows of `delta` (fractional, shape (n, 3)) and all lattice translations t
    (shortest_vectors)."""
    return float(shortest_vectors(delta, unit_cell, every_row=False)[0].min())


def image_distances(frac, sites, space_group, unit_cell):
    """For each site (fractional coordinates), the distance in Angstrom from the
    point `frac` to the nearest of its symmetry equivalents and lattice
    translations (shortest_length: any cell, not only one with nearly
    orthogonal axes)."""
    sites = np.asarray(sites, dtype=float).reshape(-1, 3)
    operators = list(space_group.all_ops())
    rotations = np.array([op.r().as_double() for op in operators]).reshape(-1, 3, 3)
    translations = np.array([op.t().as_double() for op in operators]).reshape(-1, 3)
    images = np.einsum("oij,aj->oai", rotations, sites) + translations[:, None, :]
    delta = np.asarray(frac, dtype=float)[None, None, :] - images
    return np.array([shortest_length(delta[:, k, :], unit_cell) for k in range(len(sites))])


# What follows leaves out of the searches above the rows that cannot be the shortest, with a bound that is cheap to make.  The rows
# that are left are searched by `shortest_vectors` as they were, so that the lengths, the translations and the order of equal
# lengths are those of the search over every row (docs/findings/qpeaks.md, section 24).

# a probe of this many rows (the ones with the smallest bounds) gives the upper bound of the shortest length of all
PROBE_ROWS = 16
# the bounds are made a little smaller, for the rounding of the lengths that they are compared with
BOUND_SAFETY = 1e-9


def _sites_frac(xs):
    """The sites of the atoms of `xs`, fractional, as an array of shape (n, 3) (the scatterers' own values)."""
    return xs.sites_frac().as_double().as_numpy_array().reshape(-1, 3)


@lru_cache(maxsize=16)
def _smallest_scale(parameters):
    """The smallest singular value of the orthogonalization matrix of a cell (the cell parameters as a tuple): |ortho v| >= it |v|."""
    from cctbx import uctbx
    ortho = np.array(uctbx.unit_cell(parameters).orthogonalization_matrix()).reshape(3, 3)
    return float(np.linalg.svd(ortho, compute_uv=False)[-1])


def length_bounds(delta, unit_cell):
    """A lower bound, for each row of `delta` (fractional, shape (n, 3)), of the length in Angstrom that `shortest_vectors` gives it.
    The row without its nearest lattice translation has no component above 1/2, and a translation can only lengthen each component,
    so the vector is at least that long, and a vector of length l in fractional coordinates is at least s l in Angstrom, s the
    smallest singular value of the orthogonalization matrix."""
    reduced = delta - np.round(delta)
    return _smallest_scale(tuple(unit_cell.parameters())) * np.sqrt((reduced * reduced).sum(axis=-1)) * (1.0 - BOUND_SAFETY)


def candidate_vectors(delta, unit_cell, margin):
    """(rows, length, shift): `shortest_vectors` of the rows of `delta` (fractional, shape (n, 3)) that can have a length within
    `margin` Angstrom of the shortest of all (in the order of the rows), and its result for them.  The rows that are left out have
    a length above the shortest by more than `margin`."""
    n = len(delta)
    bound = length_bounds(delta, unit_cell)
    if n <= PROBE_ROWS:
        rows = np.arange(n)
    else:
        probe = np.argpartition(bound, PROBE_ROWS)[:PROBE_ROWS]
        upper = shortest_vectors(delta[probe], unit_cell)[0].min()
        rows = np.flatnonzero(bound <= upper + margin)
    length, shift = shortest_vectors(delta[rows], unit_cell)
    return rows, length, shift


def _site_bounds(frac, sites, space_group):
    """`frac` minus the images of `sites` (shape (operators, sites, 3)) as `image_distances` makes them."""
    sites = np.asarray(sites, dtype=float).reshape(-1, 3)
    operators = list(space_group.all_ops())
    rotations = np.array([op.r().as_double() for op in operators]).reshape(-1, 3, 3)
    translations = np.array([op.t().as_double() for op in operators]).reshape(-1, 3)
    images = np.einsum("oij,aj->oai", rotations, sites) + translations[:, None, :]
    return np.asarray(frac, dtype=float)[None, None, :] - images


def within_distance(frac, sites, space_group, unit_cell, limit):
    """Whether any of the `sites` is not more than `limit` Angstrom from the point `frac` (images and lattice translations counted),
    which is `image_distances(...).min() <= limit` where the distances of the sites that are certainly farther are not made."""
    if len(sites) == 0:
        return False
    delta = _site_bounds(frac, sites, space_group)
    near = np.flatnonzero(length_bounds(delta, unit_cell).min(axis=0) <= limit)
    return bool(len(near)) and bool(
        image_distances(frac, np.asarray(sites, dtype=float).reshape(-1, 3)[near], space_group, unit_cell).min() <= limit)


def output_structure(model):
    """A geometry-preserving copy with the model's full atom labels for output.

    Calculation labels omit RESI suffixes; cif_labels already uses the existing
    Atom.label formatter.  Validate the index mapping before applying it.
    """
    original = model.xray_structure
    scatterers = original.scatterers()
    labels = model.cif_labels
    if len(labels) != len(scatterers):
        raise ValueError("Fourier output atom labels do not match the scatterer count")
    if model.ins is not None:
        atoms = model.ins.atoms
        if len(atoms) != len(labels) or any(
                atom.index != i or atom.label != labels[i] or atom.name != scatterers[i].label
                for i, atom in enumerate(atoms)):
            raise ValueError("Fourier output atom labels do not match the model atom order")
    result = original.deep_copy_scatterers()
    for i, label in enumerate(labels):
        result.scatterers()[i].label = label
    return result


def nearest_atom(frac, xs):
    """(distance in Angstrom, label) of the atom nearest to the point `frac`, over
    the symmetry equivalents and lattice translations of every atom (H atoms
    included).  None for a structure without atoms."""
    scatterers = xs.scatterers()
    if len(scatterers) == 0:
        return None
    sites = _sites_frac(xs)
    space_group, unit_cell = xs.space_group(), xs.unit_cell()
    # (the sites that cannot be the nearest are left out; of the others the first of the least distances is the one)
    bound = length_bounds(_site_bounds(frac, sites, space_group), unit_cell).min(axis=0)
    if len(sites) > PROBE_ROWS:
        probe = np.argpartition(bound, PROBE_ROWS)[:PROBE_ROWS]
        upper = image_distances(frac, sites[probe], space_group, unit_cell).min()
        near = np.flatnonzero(bound <= upper)
    else:
        near = np.arange(len(sites))
    distances = image_distances(frac, sites[near], space_group, unit_cell)
    k = int(np.argmin(distances))
    return float(distances[k]), scatterers[int(near[k])].label


@dataclass
class Extremum:
    """The highest peak or the deepest hole, as the listing gives it."""
    height: float
    frac: tuple
    distance: float | None      # Angstrom, to the nearest atom (symmetry equivalents included)
    atom: str | None


@dataclass
class FourierResult:
    highest: Extremum
    deepest: Extremum
    grid: Grid
    peaks: list = field(default_factory=list)   # the QPeak list of the .res (peak_list)
    sigma: float = 0.0                          # the 1-sigma level (sigma_level)
    maxima: dict | None = field(default=None, repr=False, compare=False)   # {sign: the refined maxima} (extrema), for peak_list


@dataclass
class Settings:
    """FMAP, PLAN and GRID of the .ins: the code, and the grid if the .ins sets
    it (FMAP code axis nl together with GRID sl sa sd dl da dd); `signed` for an FMAP
    with a negative code (the list has the holes as well, sorted by the size of the
    height); `peaks` the number of Q peaks of PLAN (20 without one or with 0);
    `plan_extra` the numbers of PLAN after the first (d1 and d2); `axis` the layer axis of the
    FMAP (0 when it has none: shelxl then sets the grid itself and writes it in name.lst)."""
    code: int
    explicit: object = None     # a Grid, or None for the automatic grid
    signed: bool = False
    peaks: int = 20
    plan_extra: tuple = ()
    axis: int = 0
    plan_negative: bool = False       # PLAN with a negative number: SHELXL draws the molecule (name.lst, spec 9.3)


def _numbers(record):
    from .shelx import insfile
    return [float(w) for w in record.words if insfile.is_number(w)]


def settings(ins):
    """The Fourier settings of a resolved .ins (insfile.InsFile), or None when it
    has no FMAP (shelxl then calculates no map, and no PLAN alone starts one).  An ACTA before HKLF gives an
    FMAP 2 to an input that has no FMAP (docs/findings/acta.md), except with a general twin."""
    from .shelx import lexer, policy
    after = {id(r) for r in ins.after_hklf}
    found = {}
    for r in ins.records:
        if r.kind == lexer.INSTRUCTION and r.keyword in ("FMAP", "GRID", "PLAN") and id(r) not in after:
            found[r.keyword] = _numbers(r)
    if "FMAP" not in found:
        # (a general twin: the FMAP 2 of the ACTA is not verified with it, shelx/policy.general_twin_refuses_fmap)
        if ins.acta is None or policy.general_twin_refuses_fmap(ins):
            return None
        found["FMAP"] = []
    values = found["FMAP"]
    code = int(abs(values[0])) if values else 2
    explicit = None
    axis = int(values[1]) if len(values) > 1 else 0
    nl = int(values[2]) if len(values) > 2 else 53
    grid = found.get("GRID")
    if (grid is not None and len(grid) == 6 and axis in (1, 2, 3) and nl != 0
            and all(v != 0 for v in grid[3:])):
        from . import grids
        explicit = grids.explicit_grid(axis, nl, *grid)
    plan = found.get("PLAN", [])
    peaks = abs(int(plan[0])) if plan else 0
    return Settings(code=code, explicit=explicit,
                    signed=bool(values) and values[0] < 0,
                    peaks=peaks or DEFAULT_PEAKS, plan_extra=tuple(plan[1:]), axis=axis,
                    plan_negative=bool(plan) and plan[0] < 0)


# the number of Q peaks of PLAN without a number, or with 0 (shelxl 2025/1)
DEFAULT_PEAKS = 20


# shelxl puts a peak that is near a special position on it (exact coordinates such
# as 0.2500 or 0.0000 where the site symmetry fixes them; the coordinates it leaves
# free come from the parabolas).  The largest distance between the peak and its own
# symmetry images (cctbx's min_distance_sym_equiv) at which it did so was 0.22 A
# for certain (a point 0.11 A from a 2-fold axis of P4nc) and 0.31 A probably (a
# hole of P4nc 0.22 A from the 4-fold axis); the closest peak it left in a general
# position was 0.36 A from being special (Fd-3m): 0.33 A between them
# (docs/findings/fourier.md section 2.7).
SPECIAL_TOLERANCE = 0.33


def density_at(h, f, volume, frac):
    """The density (1/V) sum F exp(-2 pi i h.x) at the fractional point `frac`."""
    h = np.asarray(h, dtype=float).reshape(-1, 3)
    return float((np.exp(-2j * np.pi * (h @ np.asarray(frac, dtype=float))) * f).sum().real / volume)


def on_special_position(frac, unit_cell, space_group):
    """The point `frac` moved onto the special position it is within
    SPECIAL_TOLERANCE of (the coordinates the site symmetry fixes are set exactly,
    the others stay); `frac` itself in a general position."""
    from cctbx import sgtbx
    site = sgtbx.site_symmetry(unit_cell, space_group, tuple(frac), SPECIAL_TOLERANCE)
    return tuple(site.exact_site())


def _on_special(frac, height, xs, density=None):
    """(position, height, multiplicity of the site) of a peak after the special
    position step: a peak within SPECIAL_TOLERANCE of a special position is put on
    it, and if `density` (a function of a fractional point) is given the height
    changes by the change of the density there (docs/findings/fourier.md section
    2.7).  The multiplicity is that of the cell (the order of the group when the
    position is general)."""
    from cctbx import sgtbx
    unit_cell, space_group = xs.unit_cell(), xs.space_group()
    site = sgtbx.site_symmetry(unit_cell, space_group, tuple(frac), SPECIAL_TOLERANCE)
    special = tuple(site.exact_site())
    if image_distances(special, [frac], space_group, unit_cell)[0] > 1e-6:
        if density is not None:
            height += density(special) - density(frac)
        frac = special
    return tuple(frac), height, site.multiplicity()


def extrema(values, grid, xs, density=None):
    """The highest and deepest interpolated local extrema of the grid.

    Every face/edge maximum is refined before comparing heights.  A peak near a
    special position is put on it without changing its interpolated height.
    The Q-list corrections are separate (docs/findings/qpeaks.md section 21).
    """
    if min(values.shape) < 3:
        return None
    out = []
    refined = {}
    for sign in (1, -1):
        v = sign * values
        candidates = refined[sign] = _refine_nodes(v, grid, local_maxima(v, NEIGHBOURS), sign)
        peak = max(candidates, key=lambda p: sign * p.height, default=None)
        # A flat or monotone box may have no local maximum; keep the existing
        # interior-node behaviour rather than suppressing its two output lines.
        if peak is None:
            peak = find_extremum(values, grid, sign)
        frac, height, _ = _on_special(peak.frac, peak.height, xs)
        near = nearest_atom(frac, xs)
        out.append(Extremum(height, frac, near[0] if near else None,
                            near[1].upper() if near else None))
    result = FourierResult(highest=out[0], deepest=out[1], grid=grid)
    result.maxima = refined         # the refined maxima of each sign: the Q peaks start from them (peak_list)
    return result


# ------------------------------------------------------------------ the Q peaks

# Candidate peaks closer than sqrt(0.1) A are one peak (the higher is kept).
# Independent Gaussian maps bracket shelxl's cutoff between 0.3150 and 0.3177 A;
# the four-layer and signed probes distinguish this from a 26-neighbour search.
MERGE_DISTANCE = np.sqrt(0.1)
# the list is cut at `count` after the corrections of the special positions: only this
# many of the highest maxima are corrected, and a peak is not lifted by more than that
SHORTLIST_FACTOR = 4
SHORTLIST_EXTRA = 50
# shelxl leaves a peak out of the Q list that lies closer to an atom (of the .res, H atoms and
# symmetry equivalents included) than this: d^2 < 0.1 A^2 (docs/findings/qpeaks.md); the
# Highest peak line and the REM line are not affected
MIN_ATOM_DISTANCE_SQ = 0.1
# In a cell with an obtuse angle of 110 degrees or more it leaves out the peaks within d^2 < 0.3 A^2
# (0.55 A): 0.33-0.51 A in the four made-up inputs with a cell angle of 120 degrees (R-3, P-3, P-1, C2/c), none
# in the made-up inputs with 105 degrees or less, and in the listings of COD 2243923 (120 degrees), 2023221
# (113 degrees) and 2244034 (112 degrees).  An empirical rule: the cause and the exact angle where it starts
# (between 106 and 112 degrees) are not known (docs/findings/qpeaks-near-atoms.md)
MIN_ATOM_DISTANCE_SQ_OBTUSE = 0.3
OBTUSE_ANGLE = 110.0


def min_atom_distance_sq(unit_cell):
    """The d^2 (A^2) below which a peak is left out of the Q list for its distance to an atom: 0.1, and
    0.3 in a cell whose largest angle is OBTUSE_ANGLE degrees or more."""
    if max(unit_cell.parameters()[3:]) >= OBTUSE_ANGLE - 1e-9:
        return MIN_ATOM_DISTANCE_SQ_OBTUSE
    return MIN_ATOM_DISTANCE_SQ

# Face and edge neighbours define candidates; close candidates are merged below.
# The signed probe's extra 18-neighbour candidate is 0.308 A from a higher peak.
NEIGHBOURS = 18
# the rows of nearest-image searches handled at once (memory)
CHUNK = 20000
# two images count as equally near within this (Angstrom): the first of them in the order
# of the atoms, then of the operators, is taken
NEAR_TOLERANCE = 1e-4


@dataclass
class QPeak:
    """A Q peak as the .res lists it: its height, its position as a copy near the atom
    it is nearest to, and the occupancy shelxl gives it (1 / the order of the site
    symmetry)."""
    height: float           # e/A^3, negative for a hole in a list that has them
    frac: tuple             # near the nearest atom
    occupancy: float
    distance: float | None  # Angstrom, to that atom
    atom: str | None
    grid_frac: tuple        # the position in the frame of the grid (as the Highest peak line has it)


def local_maxima(v, neighbours=26):
    """The (n, 3) indices of the nodes of v, none of them on the border of the box, that
    are higher than the nodes around them: the 6 that share a face (`neighbours` 6),
    those and the 12 that share an edge (18), or all 26 (of two equal ones, the later one
    in the order of the array is not a maximum)."""
    inner = v[1:-1, 1:-1, 1:-1]
    found = np.ones(inner.shape, dtype=bool)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            for dk in (-1, 0, 1):
                kind = abs(di) + abs(dj) + abs(dk)       # 1 face, 2 edge, 3 corner
                if kind == 0 or {6: 1, 18: 2, 26: 3}[neighbours] < kind:
                    continue
                around = v[1 + di:v.shape[0] - 1 + di, 1 + dj:v.shape[1] - 1 + dj,
                           1 + dk:v.shape[2] - 1 + dk]
                found &= (inner > around) if (di, dj, dk) < (0, 0, 0) else (inner >= around)
    return np.argwhere(found) + 1


class ImageTable:
    """The images of the atoms of a structure under the operators of its space group (one row for each atom and operator, the atoms
    first), which `near_atom_copy` and the tables of the Q peaks take for every peak: made once for a structure and kept
    (`images_of`)."""

    def __init__(self, xs, sites):
        self.operators = list(xs.space_group().all_ops())
        self.rotations = np.array([op.r().as_double() for op in self.operators]).reshape(-1, 3, 3)
        self.translations = np.array([op.t().as_double() for op in self.operators]).reshape(-1, 3)
        self.sites = sites
        self.images = (np.einsum("oij,aj->aoi", self.rotations, sites) + self.translations[None, :, :]).reshape(-1, 3)


_TABLE = [None, None]       # [the key, the table] of the last structure


def images_of(xs):
    """The ImageTable of `xs`, made again where the space group or a site is not that of the last one."""
    sites = _sites_frac(xs)
    key = (xs.space_group().type().hall_symbol(), sites.tobytes())
    if _TABLE[0] != key:
        _TABLE[:] = [key, ImageTable(xs, sites)]
    return _TABLE[1]


def near_atom_copy(frac, xs):
    """(position, distance, label): the copy of the point `frac` (the point moved by a
    symmetry operator and a lattice translation) that lies nearest to an atom of
    `xs` (H atoms included), with that distance in Angstrom and the label of the atom;
    equally near ones are taken in the order of the atoms and then of the operators.
    A structure without atoms leaves the point as it is."""
    scatterers = xs.scatterers()
    frac = np.asarray(frac, dtype=float)
    if len(scatterers) == 0:
        return tuple(frac), None, None
    table = images_of(xs)
    delta = frac[None, :] - table.images
    # (only the rows that can be within NEAR_TOLERANCE of the shortest are searched: candidate_vectors)
    rows, length, shift = candidate_vectors(delta, xs.unit_cell(), NEAR_TOLERANCE)
    near = int(np.flatnonzero(length <= length.min() + NEAR_TOLERANCE)[0])
    row = int(rows[near])
    atom, operator = divmod(row, len(table.operators))
    copy = np.linalg.solve(table.rotations[operator], frac - table.translations[operator] + shift[near])
    return tuple(float(x) for x in copy), float(length[near]), scatterers[atom].label


def peak_list(values, grid, xs, count, density=None, signed=False, maxima=None):
    """The Q peaks of the density `values` on `grid` (density_on_grid), at most `count`,
    highest first: by the height itself, so that a negative maximum comes after every
    positive one; by the size of the height when `signed` adds the holes (FMAP with a
    negative code), so that the holes come among the peaks.

    The candidates are the maxima of the grid (local_maxima), each refined as
    find_extremum does; a peak near a special position is put on it (_on_special);
    a peak less than sqrt(0.1) A from an atom is left out (MIN_ATOM_DISTANCE_SQ; sqrt(0.3) A
    in a cell with an angle of 110 degrees or more, min_atom_distance_sq);
    peaks that are one (MERGE_DISTANCE) are listed once, by the highest; and the
    position written is the copy that lies nearest to an atom (near_atom_copy),
    as the .res of shelxl has it (docs/findings/qpeaks.md).

    `maxima`: the refined maxima of each sign, {sign: [Peak]}, where extrema() made them from the same `values` and `grid`."""
    space_group, unit_cell = xs.space_group(), xs.unit_cell()
    limit = min_atom_distance_sq(unit_cell)
    order = (lambda h: -abs(h)) if signed else (lambda h: -h)
    candidates = []
    for sign in ((1, -1) if signed else (1,)):
        v = sign * values
        if min(v.shape) < 3:
            continue
        if maxima is not None and sign in maxima:
            candidates += maxima[sign]
            continue
        candidates += _refine_nodes(v, grid, local_maxima(v, NEIGHBOURS), sign)
    candidates.sort(key=lambda p: order(p.height))
    moved, done = [], 0
    shortlist = SHORTLIST_FACTOR * count + SHORTLIST_EXTRA
    while True:
        for peak in candidates[done:shortlist]:
            frac, height, multiplicity = _on_special(peak.frac, peak.height, xs, density)
            moved.append((height, frac, multiplicity, peak))
        done = min(shortlist, len(candidates))
        moved.sort(key=lambda m: order(m[0]))
        kept = []
        for height, frac, multiplicity, peak in moved:
            if len(kept) == count:
                break
            copy, distance, label = near_atom_copy(frac, xs)
            if distance is not None and distance * distance < limit:
                continue
            if kept and within_distance(frac, [k[1] for k in kept], space_group, unit_cell, MERGE_DISTANCE):
                continue
            kept.append((height, frac, multiplicity, (copy, distance, label)))
        if len(kept) == count or done == len(candidates):
            break
        shortlist *= 2          # peaks left out near atoms and as twins: look further down
    return [QPeak(height=height, frac=copy, occupancy=multiplicity / space_group.order_z(),
                  distance=distance, atom=label.upper() if label else None, grid_frac=frac)
            for height, frac, multiplicity, (copy, distance, label) in kept]


def sigma_level(values):
    """The 1-sigma level of the .res: the standard deviation of the density at
    the nodes with a neighbour on every side (0 when there is none).  A finite
    grid box can have a nonzero mean even though the F(000) coefficient is zero."""
    if min(values.shape) < 3:
        return 0.0
    return float(np.std(values[1:-1, 1:-1, 1:-1]))


def one_pass_scale(refinement, k_res):
    """The scale K of shelxl's .fcf, and of the Fo' of its difference map, when the osf of the
    run was not refined: one least-squares pass with the weights at K_res = osf^2,
    K = sum w Fo^2 Fc^2 / sum w Fc^4 (docs/findings/ls0-and-sigma0.md section 2.2).  K depends
    on K_res where the model does not fit: for an L.S. 0 run of a model that lacks an atom, to look
    for it, the strong peak is up to 1 % higher or lower than at the scale of the least-squares
    fixed point (docs/findings/qpeaks.md section 5)."""
    fo = refinement.ls.observations.fo_sq
    fo2 = np.asarray(fo.data().as_numpy_array(), dtype=float)
    sigma = np.asarray(fo.sigmas().as_numpy_array(), dtype=float)
    fc2 = np.asarray(refinement.ls.fc_sq.data().as_numpy_array(), dtype=float)
    p = (np.maximum(fo2, 0) + 2 * k_res * fc2) / 3
    w = 1.0 / (sigma ** 2 + (refinement.a * p) ** 2
               + refinement.b * k_res * extinction.b_multipliers(refinement) * p)
    return float(np.sum(w * fo2 * fc2) / np.sum(w * fc2 * fc2))


def fourier_data_at(refinement, k_res):
    """The Fourier data (fourier_data.FourierData) of the refinement with Fo' on the scale
    of one least-squares pass at K_res (one_pass_scale)."""
    ls = refinement.ls
    fo = refinement.fourier_observations()
    if refinement.extinction is not None:
        return refinement._fourier_data_at_scale(one_pass_scale(refinement, k_res))
    indices = refinement.fourier_indices()
    return fourier_data.build(
        indices, fo.crystal_symmetry(), fo.data(), fo.sigmas(), ls.fc_sq.data(),
        refinement.fourier_f0(fo, indices),
        one_pass_scale(refinement, k_res), skip_unusable=refinement.hklf5 is not None or refinement.twin_law_rows is not None,
        last_rank=refinement.fourier_rank())


def difference_map(refinement, setting, k_res=None):
    """The FourierResult of the refined model: the highest peak and the deepest
    hole of the difference map (FMAP 2) on shelxl's grid, the Q peaks of PLAN and the
    1-sigma level; None when the grid has no interior node (FMAP 2 axis nl with nl of
    1 or 2 in magnitude), where shelxl gives neither line and no peaks.  `k_res` is the
    osf^2 of a run that does not refine it (L.S. 0 with an osf that is not 1.0): Fo' is then
    on the scale of one least-squares pass at it (one_pass_scale), as shelxl's is."""
    from . import grids
    model = refinement.model
    xs = model.xray_structure
    cs = xs.crystal_symmetry()
    data = refinement.fourier_data() if k_res is None else fourier_data_at(refinement, k_res)
    calc_scale = None
    if refinement.swat is not None:
        # Fc of the map is A |F0|, as in LIST 6 (the data have the Fo' of LIST 6)
        calc_scale = refinement.class_multipliers(data, data.indices)
    zero = None if refinement.twin_law_rows is None else refinement.class_f0(data, data.indices)
    indices, coefficient = difference_coefficients(data, cs, xs, calc_scale, zero)
    h, f = p1_coefficients(indices, coefficient, cs)
    if setting.explicit is not None:
        grid = setting.explicit
    else:
        d_min = float(miller.set(cs, indices, anomalous_flag=False).d_min())
        if refinement.twin_law_rows is not None:
            # a general twin: the grid is that of the resolution of the measurements, whatever index a measurement is written under (a
            # measurement whose first component is absent is written under the index of a component, which has another d)
            d_min = min(d_min, float(refinement.fourier_observations().d_min()))
        if refinement.hklf5 is not None:
            # with HKLF 5 data SHELXL's grid is that of the resolution of all the lines that are kept, the lines of the
            # components as well as the measurements, those that are systematically absent not counted (the d_min of the header of
            # the .fcf)
            d_min = min(d_min, float(refinement.hklf5.d_min(present_only=True)))
        grid = grids.automatic_grid(xs.space_group(), xs.unit_cell(), d_min)
    if min(grid.count) < 3:
        return None
    h, f = limit_plane_indices(h, f, indices, xs.space_group(), grid)
    f = layer_axial(h, f, grid, listed_operators(model.ins))
    f = twisted(h, f, grid)
    volume = xs.unit_cell().volume()
    values = density_on_grid(h, f, volume, grid)
    density = lambda frac: density_at(h, f, volume, frac)
    display = output_structure(model)
    result = extrema(values, grid, display, density)
    if result is not None:
        result.peaks = peak_list(values, grid, display, setting.peaks, density, setting.signed, maxima=result.maxima)
        result.sigma = sigma_level(values)
    return result
