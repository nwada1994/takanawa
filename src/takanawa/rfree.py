"""R_free reflections: `L.S. n -m`, `CGLS n -m` and `L.S. n -1`, the second number nrf of the instruction (docs/findings/rfree.md).

A negative nrf = -m of 2 or more leaves out of the refinement the m-th, 2m-th, 3m-th ... of the merged reflections, counted in
the order of the .fcf (ascending (l, k, h) of the index that the .fcf writes: the largest of the class).  nrf = -1 leaves out the
reflections whose measurements all have a negative batch number in the .hkl.  The refinement, wR2, GooF, R1, the weights, the
suggestion of WGHT, the analysis of variance and the Fourier calculations use the rest (the work set); the reflections left out (the
free set) have R1(Free), a status `x` in the .fcf (LIST 4; LIST 6 has none of them), a star in the table of the most disagreeable
reflections, and the weighted squared residuals of the table are normalised with the mean of the work set.  Sigma-A of the two sets
is written after the principal displacements.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from cctbx import miller
from cctbx.array_family import flex

from .reflections import representative


def flags_from_batches(ins):
    """Whether `L.S. n -1` takes the free reflections from the batch numbers of the reflection file (nrf = -1)."""
    return ins.nrf == -1


def batch_free_mask(raw, batch_numbers, fo_sq):
    """The merged reflections `fo_sq` whose measurements all have a negative batch number in the file: a numpy boolean array
    over `fo_sq`.  `raw` is the array of the measurements as read (hkl.read_hklf4) and `batch_numbers` their batch numbers
    (reflections.read_batch_numbers; None: no line has one, so none is free).  A reflection with one measurement of a
    positive batch number is not free, nor is one whose other equivalents carry no negative number (docs/findings/rfree.md)."""
    mask = np.zeros(fo_sq.size(), dtype=bool)
    if batch_numbers is None or not len(batch_numbers):
        return mask
    placed = miller.set(fo_sq.crystal_symmetry(), raw.indices(), anomalous_flag=fo_sq.anomalous_flag()).map_to_asu()
    total, negative = {}, {}
    for index, number in zip(placed.indices(), batch_numbers):
        key = tuple(index)
        total[key] = total.get(key, 0) + 1
        if number < 0:
            negative[key] = negative.get(key, 0) + 1
    for i, index in enumerate(fo_sq.indices()):
        key = tuple(index)
        mask[i] = total.get(key, 0) > 0 and negative.get(key, 0) == total[key]
    return mask


def free_every(ins):
    """m of `L.S. n -m` (nrf = -m, m of 2 or more), 0 when no reflection is left out by position.  nrf = -1 takes the
    batch numbers of the reflection file (`flags_from_batches`), and a positive nrf is the number of cycles that
    ANIS does not act in (not here)."""
    nrf = ins.nrf
    if nrf <= -2:
        return int(-nrf)
    return 0


def order_of_the_fcf(fo_sq):
    """The positions of the reflections of the merged array `fo_sq` in the order of the .fcf: ascending (l, k, h) of the
    index that the .fcf writes (fcf.representative: the largest (l, k, h) of the class, with the Friedel opposite in it
    only when the data are merged over it)."""
    space_group = fo_sq.space_group()
    friedel = not fo_sq.anomalous_flag()
    keys = [representative(tuple(int(v) for v in h), space_group, friedel) for h in fo_sq.indices()]
    return sorted(range(len(keys)), key=lambda i: (keys[i][2], keys[i][1], keys[i][0])), keys


def free_mask(fo_sq, m):
    """The reflections left out for `m`: a numpy boolean array over `fo_sq`, true for the m-th, 2m-th, ... in the order of
    the .fcf."""
    order, _ = order_of_the_fcf(fo_sq)
    mask = np.zeros(fo_sq.size(), dtype=bool)
    mask[np.asarray(order[m - 1::m], dtype=int)] = True
    return mask


@dataclass
class FreeSet:
    """The merged reflections as read (`all`, a miller array), which of them are free (`mask`), and the arrays of the two parts."""
    all: object
    mask: np.ndarray
    work: object = field(init=False)
    free: object = field(init=False)

    def __post_init__(self):
        selection = flex.bool(self.mask.tolist())
        self.work = self.all.select(~selection)
        self.free = self.all.select(selection)

    @property
    def n_free(self):
        return int(self.mask.sum())


def split(fo_sq, m):
    """The FreeSet of the merged reflections `fo_sq` for every m-th reflection."""
    return FreeSet(fo_sq, free_mask(fo_sq, m))


# ---------------------------------------------------------------- R1(Free)

@dataclass
class FreeStatistics:
    """What SHELXL prints for the free reflections: the numbers and the sums of R1 (Fo > 4 sigma(Fo), the first, and all)."""
    n_gt: int
    sum_diff_gt: float
    sum_fo_gt: float
    n_all: int
    sum_diff_all: float
    sum_fo_all: float

    @property
    def r1_gt(self):
        return self.sum_diff_gt / self.sum_fo_gt if self.sum_fo_gt else 0.0

    @property
    def r1_all(self):
        return self.sum_diff_all / self.sum_fo_all if self.sum_fo_all else 0.0


def statistics(fo_sq, sigma, fc_sq, scale, multiplier=1.0):
    """The FreeStatistics of free reflections with Fo^2 `fo_sq` and sigma `sigma`, Fc^2 `fc_sq` (before the scale and
    before the extinction correction) and the multiplier m of the extinction (1 without EXTI).  R1 takes |Fo| from
    Fo^2/m and |Fc| from K Fc^2 as Statistics does (a negative one is zero); the sums that name.lst prints are on the scale
    of Fc, as the .fcf's Fo^2 is (Fo^2/(K m) against Fc^2)."""
    fo_sq = np.asarray(fo_sq, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    multiplier = np.broadcast_to(np.asarray(multiplier, dtype=float), fo_sq.shape)
    gt = (fo_sq - 2 * sigma) > 1e-9 * np.abs(fo_sq)
    fo = np.sqrt(np.maximum(fo_sq / (multiplier * scale), 0.0))
    fc = np.sqrt(np.maximum(np.asarray(fc_sq, dtype=float), 0.0))
    diff = np.abs(fo - fc)
    return FreeStatistics(
        n_gt=int(gt.sum()), sum_diff_gt=float(diff[gt].sum()), sum_fo_gt=float(fo[gt].sum()),
        n_all=int(len(fo_sq)), sum_diff_all=float(diff.sum()), sum_fo_all=float(fo.sum()))


def fortran_e(value, digits=6):
    """The value as Fortran's E format with a leading 0: 0.123456E+03 (0.000000E+00 for 0)."""
    if value == 0:
        return "0." + "0" * digits + "E+00"
    exponent = int(math.floor(math.log10(abs(value)))) + 1
    mantissa = value / 10.0 ** exponent
    text = "%.*f" % (digits, mantissa)
    if abs(float(text)) >= 1.0:
        exponent += 1
        text = "%.*f" % (digits, value / 10.0 ** exponent)
    return "%sE%+03d" % (text, exponent)


def nfree_lines(free):
    """The two lines of the sums (name.lst only), in front of R1(Free)."""
    return (" Nfree(I>2sig)%7d   Sum|Fo-Fc| %s   Sum(Fo) %s"
            % (free.n_gt, fortran_e(free.sum_diff_gt), fortran_e(free.sum_fo_gt)),
            " Nfree(all)%10d   Sum|Fo-Fc| %s   Sum(Fo) %s"
            % (free.n_all, fortran_e(free.sum_diff_all), fortran_e(free.sum_fo_all)))


def r1_free_line(free):
    """` R1(Free) = ...` of the standard output and name.lst (and, without the blank in front, the REM line of the .res)."""
    return ("R1(Free) = %6.4f for %d Fo > 4sig(Fo) and %6.4f for all %d data"
            % (free.r1_gt, free.n_gt, free.r1_all, free.n_all))


# ---------------------------------------------------------------- Sigma-A

# SHELXL writes `Sigma-A = x for reference set and y for working set, ratio = z` after the principal displacements when a free
# reflection has I > 2 sigma (without one the line is missing).  The value is the square root of the correlation of the
# normalised intensities Eo^2 - 1 and Ec^2 - 1 over the reference (free) or the working set, with the shell means taken over all
# the reflections and weight 1; NaN where the correlation is negative (docs/findings/rfree.md, section 1.8).  The resolution
# shells were not found: fifteen shells of equal numbers of reflections come nearest to SHELXL's values, and the values differ
# from them by 0.0001 in the median and by 0.001 or more with poor data.
SIGMA_A_SHELLS = 15


def sigma_a_shells(d, shells=SIGMA_A_SHELLS):
    """The shell (0, 1, ...) of each reflection of spacing `d`: at most `shells` shells (a shell holds two reflections at least),
    of equal numbers of reflections, in order of 1/d."""
    d = np.asarray(d, dtype=float)
    n = len(d)
    shell = np.zeros(n, dtype=int)
    if n == 0:
        return shell
    order = np.argsort(1.0 / d, kind="stable")
    for k, members in enumerate(np.array_split(order, max(1, min(shells, n // 2)))):
        shell[members] = k
    return shell


def sigma_a(fo_sq, fc_sq, d, is_free):
    """(reference, working): the two values of Sigma-A for the reflections with Fo^2 `fo_sq` and Fc^2 `fc_sq` (on any scale each,
    with the extinction as the .fcf has it), spacings `d`, and `is_free` true for the free ones.  The value of a set is
    sqrt(S(ab) / sqrt(S(aa) S(bb))) with a = Eo^2 - 1 and b = Ec^2 - 1, E^2 the intensity over the mean of its shell (all the
    reflections of the shell, free or not); NaN (as SHELXL writes it) where the root is of a negative number or the sums vanish
    (a set of no reflection, or of one at the mean of its shell)."""
    fo_sq = np.asarray(fo_sq, dtype=float)
    fc_sq = np.asarray(fc_sq, dtype=float)
    is_free = np.asarray(is_free, dtype=bool)
    shell = sigma_a_shells(d)
    normalised = []
    for intensity in (fo_sq, fc_sq):
        e = np.zeros(len(intensity))
        for k in range(int(shell.max(initial=-1)) + 1):
            members = shell == k
            mean = intensity[members].mean()
            if mean > 0:
                e[members] = intensity[members] / mean - 1.0
        normalised.append(e)
    values = []
    for part in (is_free, ~is_free):
        a, b = normalised[0][part], normalised[1][part]
        denominator = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
        correlation = float((a * b).sum()) / denominator if denominator > 0 else math.nan
        values.append(math.sqrt(correlation) if correlation >= 0 else math.nan)
    return values[0], values[1]


def sigma_a_line(reference, working):
    """`Sigma-A = ...` of the standard output and name.lst (a blank in front of it is the caller's)."""
    ratio = reference / working if working > 0 and not math.isnan(reference) else math.nan
    printed = lambda value: "   NaN" if math.isnan(value) else "%6.4f" % value
    return "Sigma-A = %s for reference set and %s for working set, ratio = %s" % (printed(reference), printed(working), printed(ratio))


# the shells are not SHELXL's (docs/findings/rfree.md, section 1.8)
SIGMA_A_WARNING = ("Warning: Sigma-A of R_free: SHELXL's resolution shells were not found (%d shells of equal numbers of reflections "
                   "are used), so the values can differ from SHELXL's by 0.001 or more" % SIGMA_A_SHELLS)

# SHELXL calculates the free reflections without the A + iB of the .fab (R1(Free) of a run with ABIN is that of a model that lacks
# what the .fab adds), and so does takanawa
ABIN_WARNING = ("Warning: the free reflections of R_free have no A + iB of the .fab in R1(Free), the .fcf and the table of the "
                "most disagreeable reflections, as in SHELXL, so R1(Free) is no measure of a model with ABIN (its free reflections "
                "lack what the .fab adds)")
