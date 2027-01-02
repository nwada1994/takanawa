"""SHELXL's extinction correction as the least squares sees it (step 27a, docs/findings/exti.md).

smtbx multiplies the calculated intensity I by m = (1 + 0.001 x I lambda^3 / sin 2 theta)^(-1/2)
and weighs the reflection with the corrected value m I.  SHELXL works on Fo^2/(K m) and the
uncorrected Fc^2 = I, so its weight 1/[s^2 + (aP)^2 + b P] on that scale is, on the scale of Fo^2,

    w = 1 / [s^2 + (aP)^2 + b K m P],    P = [max(Fo^2, 0) + 2 K m I] / 3

(b K P in smtbx).  The b term is the one that carries m.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from .shelx.write_res import WGHT_F_TOLERANCE


def multipliers(extinction, unit_cell, wavelength, indices, corrected):
    """m of every reflection from the corrected intensities m I (smtbx's observables).

    m satisfies m^2 + q (m I) m - 1 = 0 with q = x lambda^3 / (1000 sin 2 theta) (the
    factor of cctbx's shelx_extinction_correction); the root is taken in the form that
    does not lose digits for a large q m I.
    """
    corrected = np.asarray(corrected, dtype=float)
    sin_two_theta = np.array([unit_cell.sin_two_theta(h, wavelength) for h in indices])
    q = extinction.value * wavelength ** 3 / (1000.0 * sin_two_theta)
    y = q * corrected
    return 2.0 / (y + np.sqrt(y * y + 4.0))


def multipliers_of_intensity(extinction, unit_cell, wavelength, indices, intensity):
    """m = (1 + 0.001 x I lambda^3 / sin 2 theta)^(-1/2) of the intensities I before the correction at `indices` (NaN where
    1 + 0.001 x I lambda^3 / sin 2 theta is not positive)."""
    intensity = np.asarray(intensity, dtype=float)
    sin_two_theta = np.array([unit_cell.sin_two_theta(tuple(int(v) for v in h), wavelength) for h in indices])
    q = extinction.value * wavelength ** 3 / (1000.0 * sin_two_theta)
    with np.errstate(invalid="ignore"):
        return (1.0 + q * intensity) ** -0.5


class Terms(NamedTuple):
    """The terms of WGHT a b c d e f beyond a and b (docs/findings/reflections-weights-0-6.md):

        w = q / [sigma^2(Fo^2) + (a P)^2 + b P + d + e sin(theta)/lambda],    P = f max(Fo^2, 0) + (1 - f) Fc^2

    with q = 1 (c = 0), exp[c (sin(theta)/lambda)^2] (c > 0) or 1 - exp[c (sin(theta)/lambda)^2] (c < 0); `q` and `added`
    (d + e sin(theta)/lambda) have one value for each reflection."""

    q: np.ndarray
    added: np.ndarray
    f: float

    def __getitem__(self, selection):
        return Terms(self.q[selection], self.added[selection], self.f)


def terms(weighting, unit_cell, indices):
    """The Terms of the WGHT of a model (`weighting`: a dict of a b c d e f) at `indices`, None where c, d, e are 0 and f is 1/3."""
    c, d, e, f = (weighting.get(name, default) for name, default in (("c", 0.0), ("d", 0.0), ("e", 0.0), ("f", 1 / 3)))
    if abs(f - 1 / 3) <= WGHT_F_TOLERANCE:
        f = 1 / 3
        if c == 0 and d == 0 and e == 0:
            return None
    stol = np.sqrt(np.array([unit_cell.d_star_sq(tuple(int(v) for v in h)) for h in indices], dtype=float)) / 2
    q = np.ones_like(stol)
    if c > 0:
        q = np.exp(c * stol ** 2)
    elif c < 0:
        q = 1.0 - np.exp(c * stol ** 2)
    return Terms(q, d + e * stol, f)


def weights(fo_sq, sigmas, corrected, m, scale, a, b, extra=None):
    """SHELXL's weights on the scale of Fo^2 for an extinction-corrected Fc^2 = m I (m = 1 without EXTI); `extra` the Terms of
    WGHT c d e f of these reflections.  d and e are on the scale of Fc^2, as b is."""
    fo_sq = np.asarray(fo_sq, dtype=float)
    sigmas = np.asarray(sigmas, dtype=float)
    calculated = scale * np.asarray(corrected, dtype=float)
    if extra is None:
        p = (np.maximum(fo_sq, 0.0) + 2.0 * calculated) / 3.0
        return 1.0 / (sigmas ** 2 + (a * p) ** 2 + b * scale * m * p)
    p = extra.f * np.maximum(fo_sq, 0.0) + (1.0 - extra.f) * calculated
    return extra.q / (sigmas ** 2 + (a * p) ** 2 + b * scale * m * p + extra.added * (scale * m) ** 2)


def b_multipliers(refinement):
    """The m of the b term of the weights (b K m P) of the last build of a refinement, 1 without
    EXTI."""
    if refinement.extinction is None or refinement.ls.extinction_multipliers is None:
        return 1.0
    return refinement.ls.extinction_multipliers
