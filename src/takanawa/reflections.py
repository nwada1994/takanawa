"""Turn an HKLF 4 file into the Fo^2 set SHELXL refines against.

The order follows the SHELXL manual (MERG, OMIT, SHEL):

1. read; scale by the HKLF `s` factor (sigma also by `sm`); sigma is taken as
   its absolute value, and a sigma of 0 becomes 0.1 (spec §7, D-32)
2. drop reflections beyond the OMIT 2-theta limit or outside SHEL
3. map to the asymmetric unit (MERG 2: Friedel opposites are kept apart in
   non-centrosymmetric space groups); systematic absences are removed
4. OMIT h k l removes the class of the index written (its symmetry
   equivalents, but not its Friedel opposite) if that index is the
   representative of the class, the largest (l, k, h); otherwise it removes
   nothing (before merging, so that the counts and R(int), R(sigma) are those
   of the rest)
5. merge equivalents the SHELX way (see shelx_merge)
6. OMIT s with s <= 0 (default s = -2): Fo^2 < 0.5*s*sigma is replaced by
   0.5*s*sigma, i.e. Fo^2 below -sigma becomes -sigma by default
"""

from __future__ import annotations

import io
import math
from dataclasses import dataclass, field

import iotbx.shelx.hklf
import numpy as np
from cctbx import miller
from cctbx.array_family import flex


# the matrix of HKLF (docs/findings/hklf-matrix.md): SHELXL stops with ` ** HKLF MATRIX SINGULAR **` where |det| is below this, and
# rejects a reflection where the distances of the three transformed indices from their nearest integers add up to more than
# NON_INTEGRAL_LIMIT (single precision: 1000 is added and taken away again)
HKLF_SINGULAR = np.float32(0.01)
NON_INTEGRAL_LIMIT = np.float32(0.2)
_INDEX_OFFSET = np.float32(1000.0)
# SHELXL also counts as not integral a transformed index whose nearest integer is -1000 or below, or so large that the offset
# leaves single precision no fraction (2^23); an element of the matrix in the billions would otherwise overflow the integers
_INDEX_RANGE = (-1000.0, 2.0 ** 23 - 1000.0)


def hklf_determinant(matrix):
    """The determinant of the nine numbers of HKLF (r11 r12 r13, r21 ..., r33), in single precision as SHELXL holds them."""
    a, b, c, d, e, f, g, h, i = (np.float32(v) for v in matrix)
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def transform_indices(hkl, matrix):
    """h' = R h, R the matrix of HKLF (its first three numbers are the first row), for the integer rows `hkl`, as SHELXL makes
    them: (h' in single precision (n x 3), the bool array of the rows that SHELXL keeps, the nearest integers of h' (n x 3)).
    A row is kept when |h' - nint(h')| + |k' - nint(k')| + |l' - nint(l')| is not above 0.2 (the findings: each h' is taken to
    single precision with an offset of 1000 first, which is what puts the limit at 0.19998 for one index; the only one of
    72000 random rows next to the limit that differs is not reproduced) and every nint is in _INDEX_RANGE, and then it has the
    nearest integers (the others are 0)."""
    r = np.array(matrix, dtype=np.float32).reshape(3, 3)
    h = np.asarray(hkl).reshape(-1, 3).astype(np.float32)
    with np.errstate(over="ignore", invalid="ignore"):      # (elements near the limit of single precision)
        unrounded = np.stack([r[j, 0] * h[:, 0] + (r[j, 1] * h[:, 1] + r[j, 2] * h[:, 2]) for j in range(3)], axis=1)
        held = (unrounded + _INDEX_OFFSET) - _INDEX_OFFSET
        nearest = np.rint(held)
        off = np.abs(held - nearest)
        kept = (off[:, 0] + off[:, 1]) + off[:, 2] <= NON_INTEGRAL_LIMIT
        kept &= np.all((nearest > _INDEX_RANGE[0]) & (nearest < _INDEX_RANGE[1]), axis=1)
    return unrounded, kept, np.where(kept[:, None], nearest, 0).astype(np.int64)


def beyond_limit(hkl, unit_cell_parameters, wavelength):
    """The bool array of the rows of `hkl` (integers, n x 3) with sin(theta) > 1 at `wavelength` for the cell of
    `unit_cell_parameters`: SHELXL does not read them as reflections and says so only in name.lst
    (docs/findings/hklf-matrix.md section 4).  It works in single precision and so does this: a reflection with
    sin(theta) = 1 exactly stays or goes as the rounding has it, the same as SHELXL's in the cases tried
    (cos 90 degrees is not 0 there); within 5e-7 of 1 SHELXL's own rounding is not reproduced."""
    single = np.float32
    a, b, c = (single(x) for x in unit_cell_parameters[:3])
    degree = single(math.pi) / single(180)
    cosines, sines = zip(*((np.cos(single(x) * degree), np.sin(single(x) * degree))
                           for x in unit_cell_parameters[3:]))
    (ca, cb, cg), (sa, sb, sg) = cosines, sines
    volume = a * b * c * np.sqrt(single(1) - ca * ca - cb * cb - cg * cg + single(2) * ca * cb * cg)
    # the reciprocal cell, and 1/d^2 = h*h* A + k*k* B + l*l* C + k*l* D + h*l* E + h*k* F
    ar, br, cr = b * c * sa / volume, a * c * sb / volume, a * b * sg / volume
    A, B, C = ar * ar, br * br, cr * cr
    D = single(2) * br * cr * ((cb * cg - ca) / (sb * sg))
    E = single(2) * ar * cr * ((ca * cg - cb) / (sa * sg))
    F = single(2) * ar * br * ((ca * cb - cg) / (sa * sb))
    h, k, l = (np.asarray(hkl).reshape(-1, 3)[:, j].astype(single) for j in range(3))
    q = h * (A * h + F * k + E * l) + k * (B * k + D * l) + C * l * l
    w = single(wavelength)
    return q * w * w > single(4)


def beyond_rows(array, wavelength, matrix):
    """beyond_limit of the measurements of the miller.array `array`, whose indices the matrix of HKLF `matrix` has made
    (None: no matrix, they are those of the file).  An index of a file has four figures at most, and the d spacings, which
    cost little, tell which rows are near the limit at all: in real data there are none.  A matrix can make an index so
    large that cctbx's d spacings overflow (it squares the index in int32), so then every row is looked at."""
    if matrix is not None:
        return beyond_limit(index_array(array.indices()), array.unit_cell().parameters(), wavelength)
    near = np.flatnonzero(wavelength / 2 / array.d_spacings().data().as_numpy_array() > 1 - 1e-4)
    beyond = np.zeros(array.size(), dtype=bool)
    if near.size:
        hkl = index_array(array.indices().select(flex.size_t(near.tolist())))
        beyond[near] = beyond_limit(hkl, array.unit_cell().parameters(), wavelength)
    return beyond


def read_array(raw, wavelength, matrix):
    """(array, places) of the measurements `raw` that SHELXL reads as reflections: those that the matrix of HKLF (None: no
    matrix) leaves (transform_array) without the ones with sin(theta) > 1, and the place of each of them in `raw`.  The
    batch numbers of R_free go with these."""
    if matrix is None:
        array, places = raw, np.arange(raw.size())
    else:
        array, places, _ = transform_array(raw, matrix)
    beyond = beyond_rows(array, wavelength, matrix)
    if beyond.any():
        array, places = array.select(flex.bool((~beyond).tolist())), places[~beyond]
    return array, places


def transform_array(raw, matrix):
    """(array, positions, unrounded) of the measurements `raw` (read_hklf4) under the matrix of HKLF: the measurements that
    are kept, with their transformed indices, the place of each of them in `raw`, and h' of every row of `raw` (the rows not
    in `positions` are the rejected ones).  The one place where HKLF 4 data are transformed: everything that reads them goes
    through here (`prepare`, and the batch numbers of R_free)."""
    unrounded, kept, nearest = transform_indices(index_array(raw.indices()), matrix)
    positions = np.flatnonzero(kept)
    keep = flex.bool(kept.tolist())
    miller_set = miller.set(crystal_symmetry=raw.crystal_symmetry(), indices=miller_indices(nearest[positions]),
                            anomalous_flag=raw.anomalous_flag())
    array = miller.array(miller_set=miller_set, data=raw.data().select(keep), sigmas=raw.sigmas().select(keep))
    return array.set_observation_type_xray_intensity(), positions, unrounded


@dataclass
class Options:
    merg: int = 2
    omit_s: float = -2.0
    omit_two_theta: float = 180.0
    omit_hkl: list[tuple[int, int, int]] = field(default_factory=list)
    shel: tuple[float, float] | None = None     # (d_max, d_min) in Angstrom
    hklf_scale: float = 1.0
    hklf_sigma_scale: float = 1.0       # HKLF sm: multiplies all sigmas
    hklf_matrix: tuple | None = None    # HKLF r11 ... r33 where it is not the identity
    # 'shelx': shelx_merge below (SHELXL's numbers, docs/findings/merging.md)
    # 'gaussian': cctbx's weighted mean; its sigma is the larger of the
    #   internal (spread) and external (counting) estimates when
    #   merge_internal_variance is True, the counting estimate otherwise
    merge_algorithm: str = "shelx"
    merge_internal_variance: bool = True
    # where the OMIT s clipping of negative intensities happens
    clip_before_merging: bool = False
    # a TWIN with a law other than the inversion: SHELXL does not reject the absent reflections before
    # merging (they are in R(int) and the inconsistent equivalents, are not counted as rejected or as
    # violations) and drops them after it (docs/findings/listing-reflections.md, section 2.5)
    twin_composite: bool = False
    # the matrices of the components of that TWIN (reflections.twin_laws, the identity first): after merging a reflection is dropped
    # as a systematic absence only when the index of every component is absent (shelxl keeps one that another component makes
    # present: an absent reflection of the first component that has intensity from the second)
    twin_laws: tuple | None = None


@dataclass
class Report:
    n_read: int = 0
    n_outside_resolution: int = 0
    n_systematic_absences: int = 0
    # the absent reflections with I > 3 sigma(I), before merging: shelxl's 'Systematic absence
    # violations' (docs/findings/listing-basics.md)
    n_absence_violations: int = 0
    n_merged: int = 0
    # MERG 0 and 1: nothing is merged (`n_merged` is then the number of the measurements that are used), and the unique reflections
    # of the data, for `Reflection statistics`
    unmerged: bool = False
    unique: object = None
    # a general twin (reflections of the merged data before the ones whose every component is a systematic absence are left out, and
    # so the free reflections of R_free too): the lines that a matrix with numbers that are not integers makes in a way that is not verified
    # (twin.uncertain_lines) and those within twin.TIE_DISTANCE of a half (twin.noisy_ties)
    uncertain_twin_lines: int = 0
    noisy_twin_ties: int = 0
    r_int: float | None = None
    n_omitted_hkl: int = 0
    # sum sigma / sum I of the merged reflections, with the intensities as OMIT s leaves them (_r_sigma)
    r_sigma: float | None = None
    omit_hkl_not_found: list[tuple[int, int, int]] = field(default_factory=list)
    n_clipped: int = 0
    anomalous_flag: bool = False
    # the .lst's reflection sections (docs/findings/listing-reflections.md): the reflections
    # rejected for their resolution (SHEL, and OMIT's 2-theta limit) are counted apart, the
    # measurements that an OMIT h k l took out (its class, as read) are counted too
    n_outside_shel: int = 0
    n_outside_omit_limit: int = 0
    # the rows of h' that are not integers (only with a matrix of HKLF), and the measurements with sin(theta) > 1
    n_non_integral: int = 0
    n_beyond_limit: int = 0
    zero_index: bool = False        # a matrix of HKLF takes a reflection to 0 0 0 (takanawa stops)
    n_omitted_measurements: int = 0
    # the ranges of h, k, l (hmin, hmax, kmin, kmax, lmin, lmax) and Max. 2-theta of the reflections
    # inside the resolution limits, absences and OMIT h k l not yet taken out
    index_range: tuple | None = None
    max_two_theta: float | None = None
    min_two_theta: float | None = None     # the smallest of the reflections refined (name.cif)
    # in the file's order: (position, 'shel' or 'omit', h, k, l, Fo^2, sigma) of the first LIST_LIMIT
    # reflections outside SHEL and of the first LIST_LIMIT outside OMIT's limit (the index as read),
    # and (position, h, k, l, Fo^2, sigma) of every absent reflection with I >= 3 sigma (the index of
    # its class, `representative`); the position is the place of the reflection in the file
    resolution_rows: list = field(default_factory=list)
    violation_rows: list = field(default_factory=list)
    # the inconsistent equivalents: (h, k, l, mean Fo^2, sigma, N, esd of mean), by (l, k, h) of the
    # index of the class (None for a merging that is not SHELXL's)
    inconsistent: list | None = None

    # the numbers of `Reflection statistics` for the listing (job.refine_files, which computes them
    # only when the listing is written), their heading, whether the TWST component has no reflection (the heading
    # stands alone then and the run stops: job.TwstStop), and why they could not be made
    statistics: object = None
    statistics_heading: str | None = None
    twst_stop: bool = False
    statistics_error: str | None = None

    # HKLF 5 data (hklf5.py): nothing is merged, and the `rejected` of `Reflections read` counts the groups
    # of lines that were dropped, not the lines of the counts of the resolution limits
    hklf5: bool = False
    n_rejected_groups: int = 0
    merg_message: bool = False      # the line `MERG code changed to 0 ...` stands before `Reflections read` (name.lst)

    @property
    def n_rejected(self):
        """The `rejected` of `Reflections read, of which N rejected`."""
        if self.hklf5:
            return self.n_rejected_groups
        return (self.n_non_integral + self.n_beyond_limit + self.n_outside_resolution + self.n_systematic_absences
                + self.n_omitted_measurements)

    @property
    def n_inconsistent(self):
        return len(self.inconsistent or ())


def representative(hkl, space_group, friedel):
    """The index that shelxl writes for the class of hkl: the largest (l, k, h)
    among the members of the class (the symmetry equivalents, and their Friedel
    opposites when `friedel`).  shelxl matches an OMIT h k l only with this
    index, and writes it in the .fcf (docs/findings/omit.md, fcf.md)."""
    members = {tuple(int(v) for v in e.h())
               for e in miller.sym_equiv_indices(space_group, tuple(int(v) for v in hkl)).indices()}
    if friedel:
        members |= {tuple(-v for v in m) for m in members}
    return max(members, key=lambda m: (m[2], m[1], m[0]))


def representatives(hkl, space_group, friedel):
    """`representative` for the rows of an integer array (n x 3), made at once: the largest (l, k, h) among the symmetry
    equivalents of each row (and their Friedel opposites when `friedel`)."""
    hkl = np.asarray(hkl, dtype=np.int64).reshape(-1, 3)
    best = None
    members = [np.array(op.r().num(), dtype=np.int64).reshape(3, 3).T for op in space_group.smx()]
    if friedel or space_group.is_centric():
        members += [-m for m in members]
    for matrix in members:
        candidate = hkl @ matrix.T
        if best is None:
            best = candidate
            continue
        better = ((candidate[:, 2] > best[:, 2])
                  | ((candidate[:, 2] == best[:, 2]) & ((candidate[:, 1] > best[:, 1])
                  | ((candidate[:, 1] == best[:, 1]) & (candidate[:, 0] > best[:, 0])))))
        best = np.where(better[:, None], candidate, best)
    return best


def index_array(indices):
    """The indices (a flex.miller_index, or a list or an array of triples) as an integer array (n x 3)."""
    if isinstance(indices, flex.miller_index):
        return np.rint(indices.as_vec3_double().as_double().as_numpy_array()).astype(np.int64).reshape(-1, 3)
    return np.asarray(indices, dtype=np.int64).reshape(-1, 3)


def miller_indices(indices):
    """A flex.miller_index of the rows of `indices` (an integer array n x 3, or a list of triples), made in one call."""
    array = np.asarray(indices, dtype=np.int64).reshape(-1, 3)
    return flex.miller_index(*(flex.int(np.ascontiguousarray(array[:, k], dtype=np.int32)) for k in range(3)))


def unique_rows(rows, return_inverse=False):
    """np.unique(rows, axis=0, return_inverse=...) of an integer array n x 3 (or a flex.miller_index): the distinct rows in the
    order of (h, k, l), made on one integer of the three (the unique of rows sorts them as bytes of a structured type, which is
    ten times slower)."""
    rows = index_array(rows)
    if not len(rows):
        return (rows, np.zeros(0, dtype=np.int64)) if return_inverse else rows
    low = rows.min(axis=0)
    span = rows.max(axis=0) - low + 1
    key = (rows[:, 0] - low[0]) * (span[1] * span[2]) + (rows[:, 1] - low[1]) * span[2] + (rows[:, 2] - low[2])
    found = np.unique(key, return_inverse=return_inverse)
    unique_key = found[0] if return_inverse else found
    unique = np.stack([unique_key // (span[1] * span[2]) + low[0], unique_key // span[2] % span[1] + low[1],
                       unique_key % span[2] + low[2]], axis=1)
    return (unique, np.asarray(found[1]).reshape(-1)) if return_inverse else unique


def representative_tuples(indices, space_group, friedel):
    """`representative` of every index of `indices` (see `index_array`), as a list of tuples of ints: the same as a loop of
    `representative`, made at once (`representatives`)."""
    return [tuple(row) for row in representatives(index_array(indices), space_group, friedel).tolist()]


def representative_rows(indices, space_group, friedel):
    """(the representatives as an integer array n x 3, the same as a list of tuples of ints), see `representative_tuples`."""
    rows = representatives(index_array(indices), space_group, friedel)
    return rows, [tuple(row) for row in rows.tolist()]


SIGMA_ZERO = 0.1       # shelxl's sigma for a reflection read with sigma 0 (D-32)
LIST_LIMIT = 50        # `Why rejected (first 50 of each listed)`, `Inconsistent equivalents (first 50 only)`
# an equivalent is inconsistent when the esd of its mean (the internal sigma) exceeds this many times
# the sigma of its measurements (the external one); the Bad equivalents of shelxl's standard output
INCONSISTENT_RATIO = 5.0


def _shelx_sigmas(array, scale):
    """The sigmas as SHELXL uses them: the absolute value of the sigma as read,
    times the HKLF scale factors (`scale`), and then a sigma of 0 is SIGMA_ZERO.
    The order matters: with HKLF 4 2 a sigma of 0 comes out as 0.1, not 0.2
    (docs/findings/ls0-and-sigma0.md)."""
    sigmas = np.abs(array.sigmas().as_numpy_array()) * scale
    return flex.double(np.where(sigmas == 0, SIGMA_ZERO, sigmas))


def _inconsistent_groups(hkl, i_obs, s_obs, starts, n):
    """The classes of n > 1 whose esd of the mean (the internal sigma) is more than
    INCONSISTENT_RATIO times the sigma of the measurements (the external one), as
    (index, mean, sigma_ext, n, sigma_int).  Worked in single precision, as shelxl holds the data:
    the esd of the mean then agrees with the listing in the last printed digit where the double
    precision value differs in 4% of the rows (docs/findings/listing-reflections.md)."""
    i32 = i_obs.astype(np.float32)
    s32 = s_obs.astype(np.float32)
    w = np.where(i32 > 3 * s32, i32 / s32**2, np.float32(3) / s32).astype(np.float32)
    mean = (np.add.reduceat(w * i32, starts) / np.add.reduceat(w, starts)).astype(np.float32)
    abs_dev = np.add.reduceat(np.abs(i32 - np.repeat(mean, n)), starts)
    sigma_ext = np.sqrt(1 / np.add.reduceat(1 / s32**2, starts)).astype(np.float32)
    multiple = n > 1
    count = n[multiple].astype(np.float32)
    sigma_int = np.zeros_like(mean)
    sigma_int[multiple] = abs_dev[multiple] / (count * np.sqrt(count - 1))
    flagged = multiple & (sigma_int > np.float32(INCONSISTENT_RATIO) * sigma_ext)
    return [(tuple(int(v) for v in hkl[starts[g]]), float(mean[g]), float(sigma_ext[g]), int(n[g]),
             float(sigma_int[g])) for g in np.flatnonzero(flagged)]


def shelx_merge(array, inconsistent=None):
    """Merge equivalents (indices already in the asymmetric unit).

    The SHELX rules as published in the mergehklf5 documentation
    (http://www.crystal.chem.uu.nl/distr/mergehklf5/mergehklf5.html):
      mean    sum(w I) / sum(w),  w = I/sigma^2 if I > 3 sigma, else 3/sigma
      sigma   max(sigma_int, sigma_ext) for n > 1, the measured sigma for n = 1
              sigma_ext = sqrt(1 / sum(1/sigma^2))
              sigma_int = sum|I - mean| / (n sqrt(n - 1))
    A reflection measured once keeps its values exactly.  Returns the merged
    array and R(int) = sum|I - mean| / sum I over reflections with n > 1.
    SHELXL reports 0 when that total intensity is nonpositive, including
    mixtures of positive and negative classes (findings/small-statistics.md).

    `inconsistent`, a list, gets the inconsistent equivalents of SHELXL's listing: the classes of
    n > 1 whose internal sigma is more than INCONSISTENT_RATIO times the external one, as
    (h, k, l, mean, sigma_ext, n, sigma_int) (docs/findings/listing-reflections.md).
    """
    perm = array.sort_permutation(by_value="packed_indices")
    array = array.select(perm)
    hkl = index_array(array.indices())
    i_obs = array.data().as_numpy_array()
    s_obs = array.sigmas().as_numpy_array()
    starts = np.flatnonzero(np.r_[True, np.any(hkl[1:] != hkl[:-1], axis=1)])
    n = np.diff(np.r_[starts, len(i_obs)])
    w = np.where(i_obs > 3 * s_obs, i_obs / s_obs**2, 3 / s_obs)
    mean = np.add.reduceat(w * i_obs, starts) / np.add.reduceat(w, starts)
    abs_dev = np.add.reduceat(np.abs(i_obs - np.repeat(mean, n)), starts)
    sigma_ext = np.sqrt(1 / np.add.reduceat(1 / s_obs**2, starts))
    multiple = n > 1
    sigma_int = np.zeros_like(mean)
    sigma_int[multiple] = abs_dev[multiple] / (n[multiple] * np.sqrt(n[multiple] - 1))
    sigma = np.maximum(sigma_int, sigma_ext)
    if inconsistent is not None:
        inconsistent.extend(_inconsistent_groups(hkl, i_obs, s_obs, starts, n))
    single = ~multiple
    mean[single] = i_obs[starts[single]]
    sigma[single] = s_obs[starts[single]]
    sum_i = np.add.reduceat(i_obs, starts)
    r_int = None
    if multiple.any():
        total = sum_i[multiple].sum()
        r_int = abs_dev[multiple].sum() / total if total > 0 else 0.0
    merged = miller.array(
        miller.set(array.crystal_symmetry(),
                   array.indices().select(flex.size_t(starts.tolist())),
                   anomalous_flag=array.anomalous_flag()),
        data=flex.double(mean), sigmas=flex.double(sigma))
    return merged.set_observation_type_xray_intensity(), r_int


def unique_set(array):
    """The unique reflections (a miller set) of data that are not merged: the indices of the asymmetric unit, once each, the Friedel
    opposites apart where `array` has them apart."""
    rows = unique_rows(miller.set(array.crystal_symmetry(), array.indices(),
                                  anomalous_flag=array.anomalous_flag()).map_to_asu().indices())
    return miller.set(array.crystal_symmetry(), miller_indices(rows), anomalous_flag=array.anomalous_flag())


def friedel_classes(array):
    """The number of classes of the indices of `array` with the Friedel opposites in one class."""
    return len(unique_rows(miller.set(array.crystal_symmetry(), array.indices(), anomalous_flag=False).map_to_asu().indices()))


class NoData(ValueError):
    """The .hkl has no reflections: SHELXL stops with ' ** NO REFLECTION DATA **'."""


def ends_data(line):
    """Whether a line of name.hkl ends the data: the line of h = k = l = 0, or a blank line.  A field of the three of four
    columns that has no figure is 0, as iotbx and SHELXL read it."""
    try:
        return all(int("".join(line[k:k + 4].split()) or "0") == 0 for k in (0, 4, 8))
    except ValueError:
        return False


def read_hklf4(text, crystal_symmetry):
    """Unmerged Fo^2 with sigmas, as written in the file (indices not mapped)."""
    from . import native_tables
    fast = native_tables.read_hklf4(text)
    if fast is not None:
        # (the lines of 28 characters that SHELX writes, made by the C++ kernel into the numbers iotbx makes of them)
        indices, data, sigmas = fast
        miller_set = miller.set(crystal_symmetry=crystal_symmetry, indices=miller_indices(indices), anomalous_flag=True)
        array = miller.array(miller_set=miller_set, data=flex.double(data), sigmas=flex.double(sigmas)).set_info(
            miller.array_info(source_type="shelx_hklf", labels=["obs", "sigmas"]))
        return array.set_observation_type_xray_intensity()
    try:
        reader = iotbx.shelx.hklf.reader(file_object=io.StringIO(text))
        array = reader.as_miller_arrays(crystal_symmetry=crystal_symmetry,
                                        anomalous=True)[0]
    except RuntimeError as e:
        # iotbx's words for a file with no reflection in it (docs/findings/unit.md)
        if "No data" in str(e):
            raise NoData("NO REFLECTION DATA") from None
        raise
    return array.set_observation_type_xray_intensity()


def read_batch_numbers(text):
    """The batch numbers of the lines of an HKLF 4 file (the I4 after the sigma, columns 29 to 32, as iotbx and SHELXL read
    them: blanks are ignored and an unreadable field is no number), in the order of the array that `read_hklf4` gives; None
    when no line has one."""
    reader = iotbx.shelx.hklf.reader(file_object=io.StringIO(text))
    numbers = reader.batch_numbers()
    return None if numbers is None else np.asarray(numbers.as_numpy_array(), dtype=int)


def _clip(array, s):
    if s > 0:
        raise NotImplementedError(
            "OMIT with positive s (flagging weak data as unobserved)")
    limit = 0.5 * s * array.sigmas()
    data = array.data().deep_copy()
    low = data < limit
    data.set_selected(low, limit.select(low))
    return array.customized_copy(data=data), low.count(True)


def _r_sigma(array, s):
    """SHELXL's R(sigma) of the merged reflections `array` (before the OMIT s clipping of the refinement
    data): sum sigma / sum I, with I as OMIT s `s` leaves it (a reflection below s sigma / 2 stands at that
    value), that is the sum over the data the refinement uses.  Without the clipping the value differs from
    SHELXL's wherever many intensities are negative (docs/findings/listing-reflections.md, section 11).
    None when the sum of the intensities is zero."""
    clipped, _ = _clip(array, s)
    total = flex.sum(clipped.data())
    if not total:
        return None
    return flex.sum(clipped.sigmas()) / total


def _absence_violation_mask(array):
    """Which of the systematically absent reflections have I >= 3 sigma(I), on the data as shelxl holds
    them (single precision: the count is 61 for the survey's Uppu42 run, where the double-precision
    test '>' gives 48; docs/findings/listing-basics.md, section 5)."""
    absent = np.asarray(array.sys_absent_flags().data().as_numpy_array(), dtype=bool)
    intensity = np.asarray(array.data().as_numpy_array(), dtype=np.float32)
    sigma = np.asarray(array.sigmas().as_numpy_array(), dtype=np.float32)
    return absent & (intensity >= np.float32(3) * sigma)


def _absence_violations(array):
    return int(np.count_nonzero(_absence_violation_mask(array)))


def _rows(array, selection, hkl=None, limit=None):
    """(position, h, k, l, Fo^2, sigma) of the reflections of `array` where the numpy bool array
    `selection` is true, in the order of the array (at most `limit`), with the index `hkl` (a
    function of the index as read) when given; the values as the listing prints them (single
    precision, as shelxl holds them)."""
    where = np.flatnonzero(selection)
    if limit is not None:
        where = where[:limit]
    data = array.data().as_numpy_array()
    sigmas = array.sigmas().as_numpy_array()
    rows = []
    for i in where:
        h = tuple(int(v) for v in array.indices()[int(i)])
        rows.append((int(i), *(hkl(h) if hkl else h), float(np.float32(data[int(i)])),
                     float(np.float32(sigmas[int(i)]))))
    return rows

def _inconsistent_rows(groups, space_group, friedel):
    """The inconsistent equivalents as listed: the index is the representative of the class, in the
    order of its (l, k, h)."""
    rows = []
    for hkl, mean, sigma_ext, n, sigma_int in groups:
        rows.append((*representative(hkl, space_group, friedel), mean, sigma_ext, n, sigma_int))
    rows.sort(key=lambda r: (r[2], r[1], r[0]))
    return rows


def _apply_matrix(array, matrix, report, rows):
    """(array, places) of the scaled measurements `array` under the matrix of HKLF: the rows of h' that are not integers are
    taken out (SHELXL counts them before anything else and lists them with MORE 3; docs/findings/hklf-matrix.md).  `report`
    gets the count and `rows` the rows of `Why rejected`."""
    data = array.data().as_numpy_array()
    sigmas = array.sigmas().as_numpy_array()
    moved, places, unrounded = transform_array(array, matrix)
    rejected = np.ones(array.size(), dtype=bool)
    rejected[places] = False
    report.n_non_integral = int(rejected.sum())
    report.zero_index = bool(np.any(np.all(index_array(moved.indices()) == 0, axis=1)))
    for i in np.flatnonzero(rejected)[:LIST_LIMIT]:
        rows.append((int(i), "nonint", *(float(v) for v in unrounded[i]), float(np.float32(data[i])),
                     float(np.float32(sigmas[i]))))
    return moved, places


def _reject_beyond_limit(array, places, wavelength, matrix, report, rows):
    """(array, places) without the measurements with sin(theta) > 1 (SHELXL counts them before the SHEL and OMIT limits,
    whether or not there is a matrix of HKLF, and lists them with MORE 3).  `report` gets the count and `rows` the rows of
    `Why rejected`."""
    beyond = beyond_rows(array, wavelength, matrix)
    report.n_beyond_limit = int(beyond.sum())
    if not report.n_beyond_limit:
        return array, places
    for row in _rows(array, beyond, limit=LIST_LIMIT):
        rows.append((int(places[row[0]]), "sintheta", *row[1:]))
    return array.select(flex.bool((~beyond).tolist())), places[~beyond]


def prepare(raw, wavelength, options=None):
    """Merged Fo^2 (a miller.array) and a Report of what was done."""
    if options is None:
        options = Options()
    report = Report(n_read=raw.size())
    # the HKLF scales (Fo^2 and sigma by s, sigma by sm), then SHELXL's sigmas (|sigma|,
    # and 0 becomes 0.1 after the scales: _shelx_sigmas)
    array = raw.customized_copy(
        data=raw.data() * options.hklf_scale,
        sigmas=_shelx_sigmas(raw, options.hklf_scale * options.hklf_sigma_scale))
    places = np.arange(array.size())        # the place in the file of each reflection of `array`
    rejected_rows = []                      # (position, reason, h, k, l, Fo^2, sigma) of the rows of `Why rejected`
    if options.hklf_matrix is not None:
        array, places = _apply_matrix(array, options.hklf_matrix, report, rejected_rows)
    array, places = _reject_beyond_limit(array, places, wavelength, options.hklf_matrix, report, rejected_rows)

    d = array.d_spacings().data()
    outside_shel = np.zeros(array.size(), dtype=bool)
    outside_omit = np.zeros(array.size(), dtype=bool)
    if options.shel is not None:
        d_max, d_min = options.shel
        outside_shel = np.asarray(((d > d_max) | (d < d_min)).as_numpy_array(), dtype=bool)
    if options.omit_two_theta < 180:
        d_lim = wavelength / (2 * math.sin(math.radians(options.omit_two_theta / 2)))
        outside_omit = np.asarray((d < d_lim).as_numpy_array(), dtype=bool) & ~outside_shel
    report.n_outside_shel = int(outside_shel.sum())
    report.n_outside_omit_limit = int(outside_omit.sum())
    report.n_outside_resolution = report.n_outside_shel + report.n_outside_omit_limit
    # the first LIST_LIMIT of each reason, together in the order of the file
    report.resolution_rows = sorted(
        rejected_rows
        + [(int(places[row[0]]), "shel", *row[1:]) for row in _rows(array, outside_shel, limit=LIST_LIMIT)]
        + [(int(places[row[0]]), "omit", *row[1:]) for row in _rows(array, outside_omit, limit=LIST_LIMIT)])
    kept = ~(outside_shel | outside_omit)
    position_of = places[kept]               # the place in the file of the reflections that stay
    keep = flex.bool(kept.tolist())
    array = array.select(keep)
    if array.size():
        indices = index_array(array.indices())
        report.index_range = tuple(int(v) for pair in zip(indices.min(axis=0), indices.max(axis=0))
                                   for v in pair)
        d = array.d_spacings().data()
        report.max_two_theta = 2 * math.degrees(math.asin(min(1.0, wavelength / (2 * flex.min(d)))))

    if options.merg not in (0, 1, 2, 3, 4):
        raise NotImplementedError("MERG %d" % options.merg)
    centric = array.space_group().is_centric()
    # MERG 0 and 1 merge nothing: the measurements stay as they are (MERG 0 under their own indices, MERG 1 under the representative
    # of their class, Friedel opposites apart), MERG 2 merges the equivalents, MERG 3 and 4 the Friedel opposites as well
    unmerged = options.merg < 2
    anomalous = options.merg <= 2 and not centric
    report.anomalous_flag = anomalous
    report.unmerged = unmerged
    array = array.customized_copy(anomalous_flag=anomalous)
    if options.merg != 0:
        array = array.map_to_asu()
    n = array.size()
    group = array.space_group()
    if not options.twin_composite:
        violations = _absence_violation_mask(array)
        report.n_absence_violations = int(np.count_nonzero(violations))
        report.violation_rows = [(int(position_of[row[0]]), *row[1:]) for row in _rows(
            array, violations, hkl=None if options.merg == 0 else
            lambda h: representative(h, group, friedel=not anomalous))]
        array = array.remove_systematic_absences()
        report.n_systematic_absences = n - array.size()

    # OMIT h k l drops the class of the index (its symmetry equivalents, but not
    # its Friedel opposite) before merging, so that the unique count, R(int) and
    # R(sigma) are those of the rest (shelxl counts them as rejected, with the
    # SHEL cut).  shelxl matches the index as written only with the representative
    # of its class (the largest (l, k, h)); any other index removes nothing
    # (docs/findings/omit.md).
    if options.omit_hkl and options.merg == 0:
        # MERG 0: the index of a measurement as it is written, and every measurement of that index
        written = [tuple(int(v) for v in h) for h in options.omit_hkl]
        indices = index_array(array.indices())
        hit = np.zeros(array.size(), dtype=bool)
        matched = set()
        for h in written:
            same = np.all(indices == h, axis=1)
            if same.any():
                matched.add(h)
                hit |= same
        report.n_omitted_hkl = len(matched)
        report.n_omitted_measurements = int(hit.sum())
        report.omit_hkl_not_found = [h for h in written if h not in matched]
        array = array.select(flex.bool((~hit).tolist()))
    elif options.omit_hkl:
        cs = array.crystal_symmetry()
        written = [tuple(int(v) for v in h) for h in options.omit_hkl]
        listed = [h for h in written
                  if representative(h, cs.space_group(), friedel=not anomalous) == h]
        keep = flex.bool(array.size(), True)
        omitted = set()
        matched = set()
        if listed:
            omit = miller.set(cs, flex.miller_index(listed),
                              anomalous_flag=anomalous).map_to_asu()
            indices = array.indices()
            for i_array, i_omit in miller.match_indices(indices, omit.indices()).pairs():
                keep[i_array] = False
                matched.add(listed[i_omit])
                omitted.add(tuple(indices[i_array]))
        report.n_omitted_hkl = len(omitted)
        report.n_omitted_measurements = keep.count(False)
        report.omit_hkl_not_found = [h for h in written if h not in matched]
        array = array.select(keep)
    if not array.size():
        # SHEL, OMIT's limit, the absences and OMIT h k l took every reflection: SHELXL stops as for an empty file
        raise NoData("NO REFLECTION DATA")

    if options.clip_before_merging:
        array, report.n_clipped = _clip(array, options.omit_s)
    if unmerged:
        if options.merg == 1:
            reps = representatives(index_array(array.indices()), array.space_group(), not anomalous)
            array = array.customized_copy(indices=miller_indices(reps))
        report.unique = unique_set(array)
    elif options.merge_algorithm == "shelx":
        groups = []
        array, report.r_int = shelx_merge(array, inconsistent=groups)
        report.inconsistent = _inconsistent_rows(groups, array.space_group(), not anomalous)
    else:
        merging = array.merge_equivalents(
            algorithm=options.merge_algorithm,
            use_internal_variance=options.merge_internal_variance)
        report.r_int = merging.r_int()
        array = merging.array()
    if options.twin_composite:
        if options.twin_laws:
            from . import twin as twin_module
            reps = representatives(np.array(list(array.indices()), dtype=np.int64).reshape(-1, 3), array.space_group(), not array.anomalous_flag())
            report.uncertain_twin_lines = twin_module.uncertain_lines(array.space_group(), reps, options.twin_laws[1:])
            report.noisy_twin_ties = twin_module.noisy_ties(reps, options.twin_laws[1:])
        array = _remove_absent_composites(array, options.twin_laws)
    report.n_merged = array.size()
    report.r_sigma = _r_sigma(array, options.omit_s)
    # name.cif: of the reflections that are refined (no absent ones, none of OMIT h k l)
    if array.size():
        report.min_two_theta = 2 * math.degrees(math.asin(min(1.0, wavelength / (2 * flex.max(array.d_spacings().data())))))

    if not options.clip_before_merging:
        array, report.n_clipped = _clip(array, options.omit_s)
    return array.set_observation_type_xray_intensity(), report


# `Reflection statistics`: the second column counts the reflections with d > CIF_FULL_D (the
# "CIF: full" limit, sin(theta)/lambda 0.6; the heading prints it as 0.833).  The limits are inclusive
# to within the rounding of the double precision value: SHELXL counts about every second reflection
# whose d is that value to the last digit and leaves the others out, which is not reproduced
# (docs/findings/listing-reflections.md)
CIF_FULL_D = 5.0 / 6.0
LIMIT_SLACK = 1e-9
# the first column's possible reflections go down to the data's d_min less this relative margin
# (SHELXL's limit there is empirical: 2.5e-6 reproduces 284 of 285 distinct cases)
DATA_LIMIT_SLACK = 2.5e-6
# a reflection below d_min by less than this is the data's own d_min reflection (rounding), not one of
# the band between that and the margin
_BAND_ROUNDING = 1e-9
# SHELXL does not count the reflections at the 0.833 limit as the double precision comparison does:
# those with d = 5/6 to the last digit are counted about every second time, and one 1.3e-7 (relative)
# below it was counted too.  The listing names the reflections within this relative distance of 5/6
CIF_LIMIT_WARNING = 1e-6


@dataclass
class Statistics:
    """The numbers of `Reflection statistics` (found and possible unique reflections, for all the
    data and for d > 0.833 A, or the d of an ACTA's full data; the Friedel pair rows are None unless the lattice is
    non-centrosymmetric)."""
    d_min: float                    # the data's resolution (the heading's first d)
    found_point: tuple              # (all data, d > 0.833)
    possible_point: tuple
    found_laue: tuple
    possible_laue: tuple
    friedel_found: tuple | None
    friedel_possible: tuple | None
    # where takanawa's counting of the possible reflections is not SHELXL's by construction
    # (docs/findings/listing-reflections.md, sections 2.4 and 4): the possible reflections in the band
    # between d_min and its margin, (point group, Laue group), which SHELXL may count or not; and the
    # possible reflections (Laue group) whose d is 5/6 A to within `CIF_LIMIT_WARNING`, of which SHELXL
    # counts only some
    band_possible: tuple = (0, 0)
    n_at_cif_limit: int = 0
    # the d of the second column, as the heading prints it: 0.833 A without an ACTA; with one the d of its 2 theta (or 0.833
    # A without a number), and the data's own d(min) where the data do not reach it (then the columns are the same)
    d_full: float = CIF_FULL_D


def _band_count(possible, d_min):
    """The reflections of the set `possible` that lie below the data's d_min (not the data's own
    d_min reflection) within the margin."""
    d = np.asarray(possible.d_spacings().data().as_numpy_array())
    return int(np.count_nonzero(d < d_min * (1 - _BAND_ROUNDING)))


def cif_full_d(ins):
    """The d of the full data of the CIF that an ACTA before HKLF asks for, or None without an ACTA (`Reflection statistics`
    then counts down to 0.833 A whatever the data reach): sin(theta)/lambda 0.6 for a bare ACTA, and for `ACTA 2theta` the d of
    that angle at the wavelength of CELL (docs/findings/acta.md)."""
    acta = ins.acta
    if acta is None:
        return None
    if acta.two_theta_full is None or not ins.wavelength:
        return CIF_FULL_D
    if acta.two_theta_full >= 180.0:
        return 0.0              # beyond any data (SHELXL: the data's own limit for 180, 181, 360 and 1000 alike)
    return ins.wavelength / (2.0 * math.sin(math.radians(acta.two_theta_full / 2.0)))


def _counts(d, d_min, limit=CIF_FULL_D):
    return (len(d), int(np.count_nonzero(d >= limit * (1 - LIMIT_SLACK))))


def reflection_statistics(fo, noncentrosymmetric_lattice, full_d=None):
    """Found and possible unique reflections of the merged data `fo` (a miller.array from `prepare`).

    point group: the unique reflections as merged (Friedel opposites apart for MERG 2 in a
    non-centrosymmetric group); Laue group: with the Friedel opposites together; the possible ones
    are those of the cell (cctbx's `miller.build_set`) down to the data's d_min, and down to
    d = 0.833 whatever the data reach.  `noncentrosymmetric_lattice` (LATT < 0) adds the rows of the
    Friedel pairs, found - found and possible - possible of the two groups.  `fo` may be any miller set or
    array, so also the set of indices that the components of a twin make (`twin_statistics_set`: SHELXL counts
    those for a TWIN with TWST 0).  `full_d` is the d that an ACTA gives the second column (`cif_full_d`; None without
    one): the columns are the same where the data do not reach it (their d(min) is then the limit)."""
    cs = fo.crystal_symmetry()
    d = np.asarray(fo.d_spacings().data().as_numpy_array())
    d_min = float(d.min())
    centric = cs.space_group().is_centric()
    anomalous = fo.anomalous_flag()
    # the d of the second column: 0.833 A, or the ACTA's; where the data stop short of it (d(min) above it) the second
    # column is the first (SHELXL, with an ACTA: docs/findings/acta.md) and the limit is d(min)
    limit = CIF_FULL_D if full_d is None else full_d
    data_limited = full_d is not None and limit <= d_min * (1 + LIMIT_SLACK)
    if data_limited:
        limit = d_min
    found_point = _counts(d, d_min, limit)
    if anomalous:
        unique = miller.set(cs, fo.indices(), anomalous_flag=False).map_to_asu()
        laue_indices = unique_rows(unique.indices())
        laue_set = miller.set(cs, miller_indices(laue_indices), anomalous_flag=False)
        laue_d = np.asarray(laue_set.d_spacings().data().as_numpy_array())
        found_laue = _counts(laue_d, d_min, limit)
    else:
        found_laue = found_point
    slack_d = d_min * (1 - DATA_LIMIT_SLACK)
    counted_d = limit * (1 - LIMIT_SLACK)
    wide_d = limit * (1 - CIF_LIMIT_WARNING)
    possible = {}
    band = {}
    sets = {}
    for name, flag in (("point", not centric), ("laue", False)):
        if flag not in sets:            # a centric group: the same set for both
            to_d_min = miller.build_set(cs, anomalous_flag=flag, d_min=slack_d)
            to_wide = (to_d_min if data_limited
                       else miller.build_set(cs, anomalous_flag=flag, d_min=wide_d))
            sets[flag] = to_d_min, np.asarray(to_wide.d_spacings().data().as_numpy_array())
        to_d_min, d_wide = sets[flag]
        possible[name] = (to_d_min.size(), to_d_min.size() if data_limited else int(np.count_nonzero(d_wide >= counted_d)))
        band[name] = _band_count(to_d_min, d_min)
    d_wide = sets[False][1]
    at_cif_limit = (0 if data_limited
                    else int(np.count_nonzero(np.abs(d_wide - limit) <= limit * CIF_LIMIT_WARNING)))
    friedel_found = friedel_possible = None
    if noncentrosymmetric_lattice:
        friedel_found = tuple(a - b for a, b in zip(found_point, found_laue))
        friedel_possible = tuple(a - b for a, b in zip(possible["point"], possible["laue"]))
    return Statistics(d_min, found_point, possible["point"], found_laue, possible["laue"],
                      friedel_found, friedel_possible, (band["point"], band["laue"]), at_cif_limit, limit)


# ---- TWST: which reflections `Reflection statistics` count (step T-2, docs/findings/hklf5-abin-twst.md) ----------------------

TWST_STOP = "No reflections with given TWST component number"


def twst_number(ins):
    """The number of the last TWST before HKLF as SHELXL reads it: the number rounded to an integer (a half goes away from
    zero: 0.5 is 1, 1.5 is 2) without its sign (TWST -2 is 2); None without TWST."""
    if ins.twst is None:
        return None
    return int(math.floor(abs(ins.twst) + 0.5))


def twst_selection(ins, n_components):
    """The twin component that `Reflection statistics` counts: None for all of them (`all twin components combined (TWST 0
    set)`), or the number k >= 1 of the one component (`twin component k only (TWST k set)`).

    `n_components` is the number of components when there is a BASF to count them with (the n > 0 of a TWIN with a BASF
    line, the domains of HKLF 5 data with one), else None: SHELXL leaves TWST out then and counts them all, whatever the
    number (also a number beyond the components, which stops the run with a BASF).  Without a TWST the first component is
    counted; TWST 0 counts all."""
    if not n_components:
        return None
    number = twst_number(ins)
    number = 1 if number is None else number
    return number or None


def _is_number(word):
    from .shelx import insfile
    return insfile.is_number(word)


def _words_of_twin(ins):
    after = {id(record) for record in ins.after_hklf}
    twins = [record for record in ins.by_keyword("TWIN") if id(record) not in after]
    return twins[0].words if twins else None


def twin_laws(ins):
    """(laws, n) of the TWIN of the instructions: the matrices of its components in SHELXL's order (the identity
    first; for n > 0 the powers of the matrix, for a negative n the first |n|/2 powers and then the same with the sign
    changed) as numpy arrays that make the index of the component from h as `law @ h` (and `twin.nint` of it, where the matrix has
    numbers that are not integers: only where the matrix is used once, n = 2, -2 and -4), and the n written (2 when there is
    none).  None without a TWIN, and for a TWIN that is not nine numbers and an integer n, and a power of a matrix with
    numbers that are not integers (the policy refuses it; a development tool that skips the policy meets it in
    `job.refine_files`)."""
    words = _words_of_twin(ins)
    if words is None:
        return None
    identity = np.eye(3, dtype=np.int64)
    if not words:
        return [identity, -identity], 2
    if len(words) not in (9, 10) or not all(_is_number(word) for word in words):
        return None
    numbers = [float(word.replace("D", "E").replace("d", "e")) for word in words]
    matrix = np.array(numbers[:9])
    if len(numbers) == 10 and numbers[9] != int(numbers[9]):
        return None
    integral = bool(np.array_equal(matrix, np.rint(matrix)))
    matrix = (matrix.astype(np.int64) if integral else matrix).reshape(3, 3)
    n = int(numbers[9]) if len(numbers) == 10 else 2
    if abs(n) < 2:
        return None
    count = abs(n)
    ordinary = count if n > 0 else count // 2
    if not integral and ordinary > 2:
        return None
    powers = [identity]
    for _ in range(1, ordinary):
        powers.append(powers[-1] @ matrix)
    return (powers if n > 0 else powers + [-power for power in powers]), n


def has_basf(ins):
    """Whether the instructions have a BASF before HKLF."""
    after = {id(record) for record in ins.after_hklf}
    return any(id(record) not in after for record in ins.by_keyword("BASF"))


def hklf4_twst(ins):
    """(component, stop) of an HKLF 4 input for `Reflection statistics`: `twst_selection` of its TWIN (the components are
    counted by a BASF with n > 0), and whether the component is beyond them (SHELXL stops: `TWST_STOP`)."""
    twin = twin_laws(ins)
    n_components = twin[1] if twin is not None and twin[1] > 0 and has_basf(ins) else None
    component = twst_selection(ins, n_components)
    return component, component is not None and component > n_components


def laue_count(reflection_set):
    """The number of the unique reflections of a miller set with the Friedel opposites taken as one (the Laue group)."""
    unique = miller.set(reflection_set.crystal_symmetry(), reflection_set.indices(), anomalous_flag=False).map_to_asu()
    return len(unique_rows(unique.indices()))


def twin_statistics_set(fo, ins, component):
    """The unique reflections that `Reflection statistics` count of the merged data `fo` (HKLF 4) of an input with a TWIN: the
    indices of all the components together (`component` None: `law @ h` for each law of the twin, so also -h for the
    inversion twin) or of the one component (`component` k >= 1, the k-th law).  Without a TWIN, and for the first component,
    the data's own set; the indices that a law makes are put in the asymmetric unit (the Friedel opposites apart where `fo` has
    them apart) and the systematic absences among them are left out, as SHELXL's `(ignoring systematic absences)`."""
    twin = twin_laws(ins)
    from . import twin as twin_module
    if twin is None:
        return fo
    if component == 1:
        # the data's own set, without the reflections that are systematic absences of the first component (the merged data of a
        # twin keep one that another component makes present)
        indices = np.array(list(fo.indices()), dtype=np.int64).reshape(-1, 3)
        absent = twin_module.absent_real(fo.space_group(), indices)
        return fo.select(flex.bool((~absent).tolist())) if absent.any() else fo
    laws = twin[0] if component is None else [twin[0][component - 1]]
    indices = np.array(list(fo.indices()), dtype=np.int64).reshape(-1, 3)
    # (the matrices act on the representative of the class, the largest (l, k, h): where a matrix does not keep the point group the index
    # that it makes depends on which equivalent it is given, and the least squares and the .fcf give it that one)
    indices = representatives(indices, fo.space_group(), not fo.anomalous_flag())
    parts = [twin_module.component_indices(indices, law) for law in laws]
    made = np.concatenate([rounded for rounded, _ in parts])
    cs = fo.crystal_symmetry()
    anomalous = fo.anomalous_flag()
    lines = miller.set(cs, flex.miller_index([tuple(int(v) for v in h) for h in made]), anomalous_flag=anomalous)
    # (the absence is that of the index before it is rounded, which matters for a matrix with numbers that are not integers)
    present = ~twin_module.absent_real(cs.space_group(), np.concatenate([exact for _, exact in parts]))
    unique = lines.select(flex.bool(present.tolist())).map_to_asu()
    rows = unique_rows(unique.indices())
    return miller.set(cs, miller_indices(rows), anomalous_flag=anomalous)


def _remove_absent_composites(array, laws):
    """`array` without the reflections whose every component has a systematically absent index (the first component's is the
    reflection's own); with no `laws` the reflections whose own index is absent."""
    if not laws:
        return array.remove_systematic_absences()
    from . import twin as twin_module
    group = array.space_group()
    indices = np.array(list(array.indices()), dtype=np.int64).reshape(-1, 3)
    base = representatives(indices, group, not array.anomalous_flag())
    absent = np.ones(len(indices), dtype=bool)
    for law in laws:
        _, exact = twin_module.component_indices(base, law)
        absent &= twin_module.absent_real(group, exact)
    return array.select(flex.bool((~absent).tolist()))


def twin_composite_of(ins):
    """Whether the instructions have a TWIN (before HKLF) with a law other than the inversion."""
    from .shelx import policy
    after = {id(record) for record in ins.after_hklf}
    twins = [record for record in ins.by_keyword("TWIN") if id(record) not in after]
    return bool(twins) and not policy.is_inversion_twin(twins[0].words)


def _laws_of_composite(ins):
    """The matrices of the components of a TWIN other than the inversion (twin_laws), or None."""
    if ins is None or not twin_composite_of(ins):
        return None
    laws = twin_laws(ins)
    return None if laws is None else tuple(laws[0])


def options_for(model, **overrides):
    """Options from the reflection settings of a built model (HKLF, OMIT,
    MERG, SHEL), with `overrides` set on top."""
    rs = model.reflection_settings
    if rs["hklf_format"] not in (4, 5):
        raise NotImplementedError("HKLF %s" % rs["hklf_format"])
    options = Options(
        merg=rs["merg"],
        omit_s=rs["omit_s"],
        omit_two_theta=rs["omit_two_theta"],
        omit_hkl=list(rs["omit_hkl"]),
        shel=rs["shel"],
        hklf_scale=rs["hklf_scale"],
        hklf_sigma_scale=rs.get("hklf_sigma_scale", 1.0),
        hklf_matrix=rs["hklf_matrix"],
        twin_composite=model.ins is not None and twin_composite_of(model.ins),
        twin_laws=_laws_of_composite(model.ins))
    for k, v in overrides.items():
        setattr(options, k, v)
    return options
