"""R_free reflections: `L.S. n -m` and `CGLS n -m`, the second number nrf of the instruction (docs/findings/rfree.md).

A negative nrf = -m of 2 or more leaves out of the refinement the m-th, 2m-th, 3m-th ... of the merged reflections, counted in
the order of the .fcf (ascending (l, k, h) of the index that the .fcf writes: the largest of the class).  The refinement,
wR2, GooF, R1, the weights, the suggestion of WGHT, the analysis of variance and the Fourier calculations use the rest (the
work set); the reflections left out (the free set) have R1(Free), a status `x` in the .fcf (LIST 4; LIST 6 has none of them),
a star in the table of the most disagreeable reflections, and the weighted squared residuals of the table are normalised with
the mean of the work set.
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
    """The value as Fortran's E format with a leading 0: 0.160237E+03 (0.000000E+00 for 0)."""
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


# SHELXL writes `Sigma-A = x for reference set and y for working set, ratio = z` after the principal displacements when there
# are free reflections.  Its formula was looked for in amplitudes and in the normalised amplitudes of resolution shells, as
# correlations (centred or not, weighted or not) and as one minus a normalised residual, against 10 of its listings, and
# was not found (docs/findings/rfree.md); the line is named and not written (D-106, D-107, D-116)
SIGMA_A_WARNING = ("Warning: the Sigma-A line for the reference and working sets of R_free is not written "
                   "(SHELXL's formula for it was not found)")

# SHELXL calculates the free reflections without the A + iB of the .fab (R1(Free) of a run with ABIN is that of a model that lacks
# what the .fab adds), and so does takanawa
ABIN_WARNING = ("Warning: the free reflections of R_free have no A + iB of the .fab in R1(Free), the .fcf and the table of the "
                "most disagreeable reflections, as in SHELXL")
