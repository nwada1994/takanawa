"""The searches for the image of a point nearest to the atoms (fourier.near_atom_copy, nearest_atom, within_distance,
peaks_listing.nearest_atoms) leave out the images that cannot be the nearest by a bound; they give what the search over every
image gives (docs/findings/qpeaks.md, section 24).  The reference is that search, written here."""

import numpy as np
import pytest
from cctbx import crystal, xray

from takanawa import fourier, peaks_listing

CELLS = [
    ("P 1", (9, 11, 13, 90, 90, 90)),
    ("P 1", (7.2, 8.8, 10.1, 93, 95, 111.5)),               # triclinic
    ("P 21/c", (13.7, 20.5, 8.4, 90, 101.5, 90)),
    ("C 2/c", (30, 14, 18, 90, 117.6, 90)),                 # a long axis
    ("R -3", (13.7, 13.7, 16.1, 90, 90, 120)),              # 18 operators
    ("P 63", (10, 10, 23, 90, 90, 120)),
    ("F m -3 m", (12, 12, 12, 90, 90, 90)),                 # 192 operators
]


def structure(group, cell, n=14, seed=5):
    rng = np.random.default_rng(seed)
    xs = xray.structure(crystal_symmetry=crystal.symmetry(cell, space_group_symbol=group))
    for i in range(n):
        xs.add_scatterer(xray.scatterer(label="C%d" % i, site=tuple(rng.uniform(0, 1, 3)), u=0.03, scattering_type="C"))
    # one on a special position of the group (an atom at the origin, which every group has) and a pair of atoms that a lattice
    # translation apart would be a tie
    xs.add_scatterer(xray.scatterer(label="O1", site=(0.0, 0.0, 0.0), u=0.03, scattering_type="O"))
    return xs


def points(xs, rng, n=60):
    special = [0.0, 0.5, 0.25, 0.75, 1 / 3, 2 / 3, 1.0, -0.5]
    sites = np.array([s.site for s in xs.scatterers()])
    out = [tuple(rng.uniform(-1.5, 1.5, 3)) for _ in range(n)]
    out += [tuple(sites[rng.integers(len(sites))] + rng.normal(0, 0.03, 3)) for _ in range(n)]
    out += [tuple(rng.choice(special, 3)) for _ in range(n)]
    out += [tuple(sites[rng.integers(len(sites))]) for _ in range(5)]
    return [np.array(p) for p in out]


def all_images(xs):
    operators = list(xs.space_group().all_ops())
    rotations = np.array([op.r().as_double() for op in operators]).reshape(-1, 3, 3)
    translations = np.array([op.t().as_double() for op in operators]).reshape(-1, 3)
    sites = np.array([s.site for s in xs.scatterers()]).reshape(-1, 3)
    images = np.einsum("oij,aj->aoi", rotations, sites) + translations[None, :, :]
    return operators, rotations, translations, images


def near_atom_copy_of_every_image(frac, xs):
    """near_atom_copy as it was: shortest_vectors of every image of every atom."""
    operators, rotations, translations, images = all_images(xs)
    delta = (frac[None, None, :] - images).reshape(-1, 3)
    length, shift = fourier.shortest_vectors(delta, xs.unit_cell())
    row = int(np.flatnonzero(length <= length.min() + fourier.NEAR_TOLERANCE)[0])
    atom, operator = divmod(row, len(operators))
    copy = np.linalg.solve(rotations[operator], frac - translations[operator] + shift[row])
    return tuple(float(x) for x in copy), float(length[row]), xs.scatterers()[atom].label


def nearest_atoms_of_every_image(xs, point, labels, count=peaks_listing.N_NEAREST):
    """peaks_listing.nearest_atoms as it was."""
    unit_cell = xs.unit_cell()
    operators, rotations, translations, images = all_images(xs)
    ortho = np.array(unit_cell.orthogonalization_matrix()).reshape(3, 3)
    site = peaks_listing.site_symmetry(xs, point, rotations, translations)
    delta = (point[None, None, :] - images).reshape(-1, 3)
    length, shift = fourier.shortest_vectors(delta, unit_cell)
    copy = point[None, :] - (delta + shift)
    kept = []
    for row in np.argsort(length, kind="stable"):
        atom = int(row) // len(operators)
        duplicate = False
        for _, other, where in kept:
            if other == atom and any(np.linalg.norm(((r @ copy[row] + t) - where) @ ortho.T) < peaks_listing.SAME_POSITION
                                     for r, t in site):
                duplicate = True
                break
        if not duplicate:
            kept.append((float(length[row]), atom, copy[row]))
        if len(kept) == count:
            break
    return [(distance, labels[atom]) for distance, atom, _ in kept]


@pytest.mark.parametrize("group,cell", CELLS)
def test_the_bound_is_not_above_the_shortest_length(group, cell):
    xs = structure(group, cell)
    rng = np.random.default_rng(1)
    delta = rng.uniform(-3, 3, (4000, 3))
    delta[:200] = np.round(delta[:200] * 2) / 2            # on the borders of the cells too
    length, _ = fourier.shortest_vectors(delta, xs.unit_cell())
    assert np.all(fourier.length_bounds(delta, xs.unit_cell()) <= length)


@pytest.mark.parametrize("group,cell", CELLS)
def test_near_atom_copy_is_that_of_every_image(group, cell):
    xs = structure(group, cell)
    for frac in points(xs, np.random.default_rng(2)):
        assert fourier.near_atom_copy(frac, xs) == near_atom_copy_of_every_image(frac, xs)


@pytest.mark.parametrize("group,cell", CELLS)
def test_nearest_atoms_are_those_of_every_image(group, cell):
    xs = structure(group, cell)
    labels = [s.label.upper() for s in xs.scatterers()]
    for frac in points(xs, np.random.default_rng(3)):
        assert peaks_listing.nearest_atoms(xs, frac, labels) == nearest_atoms_of_every_image(xs, frac, labels)


def test_nearest_atoms_of_a_point_far_from_every_atom_look_further():
    xs = structure("P 1", (40, 45, 50, 90, 90, 90), n=3)       # a cell with few atoms: the four nearest are not within 3.5 A
    labels = [s.label.upper() for s in xs.scatterers()]
    reached = []
    for frac in points(xs, np.random.default_rng(4), 20):
        found = peaks_listing.nearest_atoms(xs, frac, labels)
        assert found == nearest_atoms_of_every_image(xs, frac, labels)
        reached.append(found[-1][0])
    assert max(reached) > 2 * peaks_listing.FIRST_REACH         # (the search was made again, twice)


@pytest.mark.parametrize("group,cell", CELLS)
def test_nearest_atom_is_that_of_every_site(group, cell):
    xs = structure(group, cell)
    for frac in points(xs, np.random.default_rng(6), 20):
        distances = fourier.image_distances(frac, [s.site for s in xs.scatterers()], xs.space_group(), xs.unit_cell())
        k = int(np.argmin(distances))
        assert fourier.nearest_atom(frac, xs) == (float(distances[k]), xs.scatterers()[k].label)


@pytest.mark.parametrize("group,cell", CELLS)
@pytest.mark.parametrize("limit", [fourier.MERGE_DISTANCE, 0.8, 2.5])
def test_within_distance_is_the_least_distance_not_above_the_limit(group, cell, limit):
    xs = structure(group, cell)
    rng = np.random.default_rng(7)
    sites = np.array([s.site for s in xs.scatterers()])
    for frac in points(xs, rng, 20):
        chosen = sites[rng.choice(len(sites), size=int(rng.integers(1, len(sites) + 1)), replace=False)]
        expected = bool(fourier.image_distances(frac, chosen, xs.space_group(), xs.unit_cell()).min() <= limit)
        assert fourier.within_distance(frac, chosen, xs.space_group(), xs.unit_cell(), limit) == expected
    assert fourier.within_distance(sites[0], [], xs.space_group(), xs.unit_cell(), limit) is False


def test_the_images_are_made_again_when_an_atom_moves():
    xs = structure("P 21/c", (13.7, 20.5, 8.4, 90, 101.5, 90))
    before = fourier.images_of(xs).images.copy()
    assert fourier.images_of(xs) is fourier.images_of(xs)
    sc = xs.scatterers()
    moved = sc[0].site
    sc[0].site = (moved[0] + 0.1, moved[1], moved[2])
    after = fourier.images_of(xs).images
    assert not np.array_equal(before, after)
    assert np.array_equal(after, all_images(xs)[3].reshape(-1, 3))
