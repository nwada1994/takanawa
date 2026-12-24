"""The tables of the Q peaks in SHELXL's name.lst (step L-6e, docs/findings/listing-diagnostics.md, section 2.2):
`Fourier peaks appended to .res file` (each peak with the four nearest atoms, symmetry equivalents included) and
`Shortest distances between peaks` (every distance of two peaks, or of a peak and an image of itself or of another,
that is not more than 3.00 A).  The peaks are those of the .res (`fourier.QPeak`)."""

from __future__ import annotations

import itertools

import numpy as np

from . import fourier, listing

N_NEAREST = 4
PEAK_LIMIT = 3.0            # the pairs of the second table (the largest listed is 3.00 A in every SHELXL listing)
BORDER = 0.01               # pairs this close to the limit may differ from SHELXL's (the peaks are rounded to 4 decimals)
SITE_TOLERANCE = 2e-3       # fractional: how close a peak is to its image to be counted on the symmetry element
SAME_POSITION = 0.02        # Angstrom: two images that are one position
NO_PAIRS = " No peaks closer than 4 Angstroms to each other"


def _operators(xs):
    ops = list(xs.space_group().all_ops())
    rotations = np.array([op.r().as_double() for op in ops]).reshape(-1, 3, 3)
    translations = np.array([op.t().as_double() for op in ops]).reshape(-1, 3)
    return rotations, translations


def site_symmetry(xs, point, rotations=None, translations=None):
    """The operators (R, t) with R point + t = point, as a list of pairs (matrix, vector)."""
    if rotations is None:
        rotations, translations = _operators(xs)
    point = np.asarray(point, dtype=float)
    out = []
    for r, t in zip(rotations, translations):
        d = point - (r @ point + t)
        n = np.round(d)
        if np.all(np.abs(d - n) < SITE_TOLERANCE):
            out.append((r, t + n))
    return out


# the length (Angstrom) within which `nearest_atoms` first looks for the images of the atoms; the search is made again over a
# distance twice as long where the nearest atoms are not all inside it
FIRST_REACH = 3.5


def nearest_atoms(xs, point, labels, count=N_NEAREST):
    """[(distance, label)] of the `count` nearest atoms to `point`, H atoms included, each image of an atom
    (symmetry equivalent and lattice translation) counted, two images that the site symmetry of the point makes one
    counted once.  `labels` are the names that the table shows.

    Only the images that can be within a reach of the point are searched (`fourier.length_bounds`), and the reach is doubled
    until the last of the atoms that are listed is inside it: the images that are left out are all farther than that."""
    scatterers = xs.scatterers()
    if len(scatterers) == 0:
        return []
    unit_cell = xs.unit_cell()
    table = fourier.images_of(xs)
    rotations, translations = table.rotations, table.translations
    ortho = np.array(unit_cell.orthogonalization_matrix()).reshape(3, 3)
    point = np.asarray(point, dtype=float)
    site = site_symmetry(xs, point, rotations, translations)
    delta = point[None, :] - table.images
    bound = fourier.length_bounds(delta, unit_cell)
    n_ops = len(rotations)
    reach = FIRST_REACH
    while True:
        rows = np.flatnonzero(bound <= reach) if reach < bound.max() else np.arange(len(delta))
        if not len(rows):
            reach *= 2
            continue
        length, shift = fourier.shortest_vectors(delta[rows], unit_cell)
        copy = point[None, :] - (delta[rows] + shift)      # the image of the atom nearest the point
        kept = []
        for i in np.argsort(length, kind="stable"):
            atom = int(rows[i]) // n_ops
            position = copy[i]
            duplicate = False
            for _, other, where in kept:
                if other != atom:
                    continue
                for r, t in site:
                    if np.linalg.norm(((r @ position + t) - where) @ ortho.T) < SAME_POSITION:
                        duplicate = True
                        break
                if duplicate:
                    break
            if not duplicate:
                kept.append((float(length[i]), atom, position))
            if len(kept) == count:
                break
        if len(rows) == len(delta) or (len(kept) == count and kept[-1][0] <= reach):
            break
        reach *= 2
    return [(distance, labels[atom]) for distance, atom, _ in kept]


def peak_pairs(xs, points, limit=PEAK_LIMIT):
    """(listed, border): the pairs that are not more than `limit` apart and those within BORDER of it either way
    (the peaks are rounded to 4 decimals, so SHELXL may list one of them or not); see `all_pairs`."""
    pairs = all_pairs(xs, points, limit + BORDER)
    return ([p for p in pairs if p[2] <= limit + 1e-9],
            [p for p in pairs if abs(p[2] - limit) <= BORDER])


def _near_images(points, i, rotations, translations, ortho, shifts, limit):
    """For the peak `i` and the peaks `i` and up: [(j, o, shift, where, length)] of every image `where` of the peak j
    (operator o and lattice translation `shift`) that is more than 1e-3 and not more than `limit` from the peak i, in
    the order of j, o and the translation.  The difference of the two positions is first wrapped to the nearest
    lattice point (as `fourier.shortest_vectors` does), so the coordinates of a peak may lie anywhere (1.3, -0.4)
    and the translations to try are the few around that; one array holds the peaks, the operators and the
    translations of a block."""
    p = points[i]
    found = []
    block = max(1, 2_000_000 // (len(rotations) * len(shifts)))        # peaks per block: bounds the memory
    for first in range(i, len(points), block):
        q = points[first:first + block]
        images = np.einsum("oab,jb->joa", rotations, q) + translations[None, :, :]          # (J, O, 3)
        delta = p[None, None, :] - images
        nearest = np.round(delta)
        wrapped = delta - nearest
        vector = wrapped[:, :, None, :] + shifts[None, None, :, :]                          # (J, O, S, 3)
        length = np.sqrt(((vector @ ortho.T) ** 2).sum(axis=-1))
        for j, o, k in zip(*np.nonzero((length <= limit + 1e-9) & (length > 1e-3))):
            translation = nearest[j, o] - shifts[k]          # images[j, o] + translation is the image near the peak i
            found.append((first + int(j), int(o), translation, images[j, o] + translation, float(length[j, o, k])))
    return found


def all_pairs(xs, points, limit=PEAK_LIMIT):
    """[(i, j, distance)] of the pairs (i <= j, numbers from 1) of peaks and the distances between them: every
    distance from the peak i to an image of the peak j (symmetry equivalent, lattice translation) that is more than
    0 and not more than `limit`; images that the site symmetry of the peak i makes one are counted once, and for
    i = j an image and its inverse are one pair.  Sorted by the distance."""
    unit_cell = xs.unit_cell()
    rotations, translations = _operators(xs)
    ortho = np.array(unit_cell.orthogonalization_matrix()).reshape(3, 3)
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    reach = np.floor(np.array(unit_cell.reciprocal_parameters()[:3]) * limit + 1).astype(int)
    shifts = np.array(list(itertools.product(*[range(-r, r + 1) for r in reach])), dtype=float)
    out = []
    for i, p in enumerate(points):
        site = site_symmetry(xs, p, rotations, translations)
        by_peak = {}
        for j, o, shift, where, length in _near_images(points, i, rotations, translations, ortho, shifts, limit):
            by_peak.setdefault(j, []).append((length, where, o, shift))
        for j, candidates in by_peak.items():
            q = points[j]
            candidates.sort(key=lambda c: c[0])
            kept = []
            for length, where, o, shift in candidates:
                duplicate = False
                for other, position, o2, shift2 in kept:
                    if abs(other - length) > BORDER:
                        continue
                    if i == j:
                        # the inverse of this image of the peak is the image that gives the same distance
                        inverse = np.linalg.solve(rotations[o], q - translations[o] - shift)
                        for r, t in site:
                            if (np.linalg.norm(((r @ where + t) - position) @ ortho.T) < SAME_POSITION
                                    or np.linalg.norm(((r @ inverse + t) - position) @ ortho.T) < SAME_POSITION):
                                duplicate = True
                                break
                    else:
                        for r, t in site:
                            if np.linalg.norm(((r @ where + t) - position) @ ortho.T) < SAME_POSITION:
                                duplicate = True
                                break
                    if duplicate:
                        break
                if not duplicate:
                    kept.append((length, where, o, shift))
            out.extend((i + 1, j + 1, length) for length, _, _, _ in kept)
    out.sort(key=lambda t: (t[2], t[0], t[1]))
    return out


UNVERIFIED_SPECIAL = ("Warning: Fourier peaks: the nearest atoms of a peak on a special position (%s) may differ from "
                      "SHELXL's: images that the site symmetry makes equal are listed once, as SHELXL does in most but "
                      "not every case")
UNVERIFIED_MARKS = ("Warning: Fourier peaks: the marks ^a, ^b of the nearest atoms follow the PART of the atom; SHELXL "
                    "writes the same marks for 93 % of the entries of its past listings and its own rule was not found")
UNVERIFIED_BORDER = ("Warning: Shortest distances between peaks: %d pair(s) within %.2f A of the limit of 3.00 A "
                     "(%s) may be listed or not as in SHELXL")


mark = listing.part_mark     # the mark that follows a name in the table (^a for PART 1 and -1, none for PART 0)


def warnings(xs, points, occupancies, border, marked=False):
    """The warnings for the forms of the two tables that were not verified (D-116, 4): the marks of SHELXL's
    symmetry equivalents (written without), the peaks on special positions, the pairs at the limit."""
    out = [UNVERIFIED_MARKS] if marked else []
    special = ["Q%d" % (k + 1) for k, occupancy in enumerate(occupancies) if occupancy < 1 - 1e-6]
    if special:
        out.append(UNVERIFIED_SPECIAL % ", ".join(special[:3] + (["+%d more" % (len(special) - 3)]
                                                                   if len(special) > 3 else [])))
    if border:
        shown = ", ".join("%d-%d" % (i, j) for i, j, _ in border[:3])
        out.append(UNVERIFIED_BORDER % (len(border), BORDER, shown))
    return out
