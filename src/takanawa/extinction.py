"""SHELXL's extinction correction as the least squares sees it (step 27a, docs/findings/exti.md).

smtbx multiplies the calculated intensity I by m = (1 + 0.001 x I lambda^3 / sin 2 theta)^(-1/2)
and weighs the reflection with the corrected value m I.  SHELXL works on Fo^2/(K m) and the
uncorrected Fc^2 = I, so its weight 1/[s^2 + (aP)^2 + b P] on that scale is, on the scale of Fo^2,

    w = 1 / [s^2 + (aP)^2 + b K m P],    P = [max(Fo^2, 0) + 2 K m I] / 3

(b K P in smtbx).  The b term is the one that carries m.
"""

from __future__ import annotations

import numpy as np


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


def weights(fo_sq, sigmas, corrected, m, scale, a, b):
    """SHELXL's weights on the scale of Fo^2 for an extinction-corrected Fc^2 = m I."""
    fo_sq = np.asarray(fo_sq, dtype=float)
    p = (np.maximum(fo_sq, 0.0) + 2.0 * scale * np.asarray(corrected, dtype=float)) / 3.0
    return 1.0 / (np.asarray(sigmas, dtype=float) ** 2 + (a * p) ** 2 + b * scale * m * p)


def b_multipliers(refinement):
    """The m of the b term of the weights (b K m P) of the last build of a refinement, 1 without
    EXTI."""
    if refinement.extinction is None or refinement.ls.extinction_multipliers is None:
        return 1.0
    return refinement.ls.extinction_multipliers
