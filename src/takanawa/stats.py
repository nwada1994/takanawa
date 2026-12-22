"""Agreement statistics as SHELXL defines them.

R1   = sum| |Fo| - |Fc| | / sum |Fo|, for Fo > 4 sigma(Fo) and for all data;
       Fo > 4 sigma(Fo) is tested as Fo^2 > 2 sigma(Fo^2)
wR2  = sqrt( sum w (Fo^2 - Fc^2)^2 / sum w (Fo^2)^2 )
GooF = sqrt( sum w (Fo^2 - Fc^2)^2 / (n - p - nextra) ), p including the scale factor, nextra the third number of
       L.S. or CGLS (docs/findings/lsx-nextra.md)
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from cctbx.array_family import flex


@dataclass
class Statistics:
    r1_gt: float
    n_gt: int
    r1_all: float
    n_all: int
    wr2: float
    wr2_gt: float
    goof: float
    n_parameters: int
    scale: float
    # the scale that Fc^2 was put on for R1 (the scale of the least squares, or k_res at L.S. 0
    # with an osf of the input, decisions D-63); None where it is not recorded
    r1_scale: float | None = None
    # nextra of L.S. or CGLS: the parameters that GooF, Restrained GooF, the su and the WGHT suggestion count beyond p
    # (n_parameters is the number that the cycle lines and the REM line print)
    n_extra: float = 0.0
    # R_free (rfree.FreeStatistics): the numbers and sums of the reflections left out of the refinement, None without them
    free: object = None


def gt_mask(fo_sq, sigmas):
    """Fo > 4 sigma(Fo), as Fo^2 > 2 sigma(Fo^2) (see compute)."""
    return (fo_sq - 2 * sigmas) > 1e-9 * flex.abs(fo_sq)


def _r1(fo, fc):
    return flex.sum(flex.abs(fo - fc)) / flex.sum(fo)


def _wr2(fo_sq, fc_sq, w):
    return math.sqrt(flex.sum(w * flex.pow2(fo_sq - fc_sq))
                     / flex.sum(w * flex.pow2(fo_sq)))


def compute(fo_sq, sigmas, fc_sq, weights, n_parameters, scale=1.0, n_extra=0.0):
    """fc_sq is on its own scale; `scale` brings it to the Fo^2 scale."""
    fc_sq = fc_sq * scale
    fo = flex.sqrt(fo_sq.deep_copy().set_selected(fo_sq < 0, 0))
    # a twin whose BASF went below 0 has reflections with Fc^2 < 0: |Fc| = sqrt(max(Fc^2, 0)), as in
    # SHELXL's R1 (docs/findings/differential-stage34-fixes.md)
    fc = flex.sqrt(fc_sq.deep_copy().set_selected(fc_sq < 0, 0))
    # Fo > 4 sigma(Fo) is Fo^2 > 2 sigma(Fo^2).  A reflection exactly at the
    # threshold (e.g. 1.12 / 0.56 as read) is not counted, as by SHELXL; the
    # tolerance keeps rounding in the last bit from deciding it.
    gt = gt_mask(fo_sq, sigmas)
    n = fo_sq.size()
    sum_w_delta_sq = flex.sum(weights * flex.pow2(fo_sq - fc_sq))
    return Statistics(
        r1_gt=_r1(fo.select(gt), fc.select(gt)),
        n_gt=gt.count(True),
        r1_all=_r1(fo, fc),
        n_all=n,
        wr2=_wr2(fo_sq, fc_sq, weights),
        wr2_gt=_wr2(fo_sq.select(gt), fc_sq.select(gt), weights.select(gt)),
        goof=math.sqrt(sum_w_delta_sq / (n - n_parameters - n_extra)),
        n_parameters=n_parameters,
        scale=scale,
        r1_scale=scale,
        n_extra=n_extra)
