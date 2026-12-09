"""SHELXL's `Analysis of variance for reflections employed in refinement` (step L-6e,
docs/findings/listing-diagnostics.md, section 2.1).

The reflections are sorted into 10 groups twice, by Fc/Fc(max) and by resolution; each group has about a tenth of
the reflections.  The boundaries lie on a grid of 0.001 (Fc/Fc(max) and sin(theta)/lambda = 1/2d), and a reflection
belongs to the group of its grid cell, so the numbers in the groups are not equal.  Where on the grid SHELXL puts a
boundary was found for about nine boundaries in ten (`BOUNDARY_SHIFT`); the groups can differ from SHELXL's by a
grid cell, or more with few reflections, at the other boundaries (named in a warning).  Per group: the number, GooF, K and (resolution) R1.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

GRID = 1000
# The count a boundary has to reach is i N / 10 less BOUNDARY_SHIFT N: a constant that fits the boundaries of the
# listings of SHELXL 2025/1 best (the boundaries of 92 % of 1262 resolution edges of 150 listings and of 89 % of
# 31464 Fc/Fc(max) edges of 3496 listings agree with it; findings/listing-diagnostics.md section 2.1).
BOUNDARY_SHIFT = 0.00075
N_GROUPS = 10

# the boundaries of the groups in SHELXL's listings are not reproduced exactly; this is said in a warning.  A boundary
# that differs is usually one step of 0.001 off (the groups then have a few more or fewer reflections); with few
# reflections (an input of a few hundred) it can be several steps off, where the cells hold few reflections and the
# count has a gap to the next boundary (findings/listing-diagnostics.md, sections 2.1 and 13)
BOUNDARY_WARNING = ("Warning: Analysis of variance: the boundaries of the groups follow a rule found for about nine "
                    "boundaries in ten (SHELXL's own rule was not found), so a group can differ from SHELXL's, usually "
                    "by a step of 0.001 in Fc/Fc(max) or in sin(theta)/lambda and by more with few reflections")
# with EXTI the K of the groups was not reproduced: the K of the lowest resolution group was 1.25 where SHELXL's was
# 1.34 in the one saved input (findings/listing-diagnostics.md, sections 2.1 and 13); named whenever there is EXTI
EXTI_WARNING = ("Warning: Analysis of variance: with EXTI the K of the groups is not verified against SHELXL "
                "(the K of the lowest resolution group differed by about 6 % in the one input compared)")


@dataclass
class Table:
    """One table of the analysis: `edges` (11 values: the lower limit of the first group, the 9 boundaries, the
    upper limit), per group the number `n`, `goof`, `k` and (resolution only) `r1`."""
    edges: list
    n: list
    goof: list
    k: list
    r1: list | None = None


@dataclass
class Analysis:
    fc: Table
    resolution: Table


def _cells(values):
    """The grid cell of each value (float precision, as the digits SHELXL prints are the 0.001 steps)."""
    return np.floor(values * GRID + 1e-7).astype(np.int64)


def boundaries(cells, n, ascending):
    """The 9 boundaries (grid cells) of the 10 groups of `cells`: ascending (Fc/Fc(max)) the group i holds the cells
    below boundary i, descending (sin(theta)/lambda, the first group is the highest resolution) the cells from boundary
    i up.  Boundary i is the first one at which the count reaches i N / 10 less BOUNDARY_SHIFT N."""
    hist = np.bincount(cells, minlength=GRID + 2)
    out = []
    if ascending:
        below = np.concatenate([[0], np.cumsum(hist)])        # below[j]: the cells < j
        for i in range(1, N_GROUPS):
            target = i * n / N_GROUPS - BOUNDARY_SHIFT * n
            out.append(int(np.nonzero(below >= target)[0].min()))
    else:
        above = np.concatenate([np.cumsum(hist[::-1])[::-1], [0]])      # above[j]: the cells >= j
        for i in range(1, N_GROUPS):
            target = i * n / N_GROUPS - BOUNDARY_SHIFT * n
            reached = np.nonzero(above >= target)[0]
            out.append(int(reached.max()) if len(reached) else 0)
    return out


def _group_of(cells, edges, ascending):
    """The index (0 to 9) of the group of each cell."""
    if ascending:
        return np.searchsorted(np.array(edges), cells, side="right")
    # descending: group 0 holds the cells >= edges[0]
    return np.searchsorted(-np.array(edges), -cells, side="left")


def _statistics(group, wd2, fo_scaled, fc_sq, fo_amp, fc_amp, n_total, n_parameters, with_r1):
    n, goof, k, r1 = [], [], [], []
    scale = (n_total - n_parameters) / n_total
    for g in range(N_GROUPS):
        sel = group == g
        count = int(sel.sum())
        n.append(count)
        if not count:
            goof.append(0.0)
            k.append(0.0)
            r1.append(0.0)
            continue
        goof.append(math.sqrt(wd2[sel].sum() / (count * scale)))
        denominator = fc_sq[sel].sum()
        k.append(float(fo_scaled[sel].sum() / denominator) if denominator else 0.0)
        total = fo_amp[sel].sum()
        r1.append(float(np.abs(fo_amp[sel] - fc_amp[sel]).sum() / total) if total else 0.0)
    return n, goof, k, (r1 if with_r1 else None)


def analyse(arrays, n_parameters):
    """The two tables (`Analysis`) from `Refinement.variance_arrays()` and the number of parameters."""
    fo_scaled, fc_sq, wd2 = arrays["fo_scaled"], arrays["fc_sq"], arrays["wd2"]
    fo_amp, fc_amp, d = arrays["fo_amp"], arrays["fc_amp"], arrays["d"]
    n_total = len(fo_scaled)
    fc = np.sqrt(np.abs(fc_sq))
    fc_max = float(fc.max()) if n_total else 0.0
    ratio = fc / fc_max if fc_max > 0 else np.zeros(n_total)
    sl = 1.0 / (2.0 * d)
    tables = []
    for values, ascending in ((ratio, True), (sl, False)):
        cells = _cells(values)
        edges = boundaries(cells, n_total, ascending)
        group = _group_of(cells, edges, ascending)
        n, goof, k, r1 = _statistics(group, wd2, fo_scaled, fc_sq, fo_amp, fc_amp, n_total, n_parameters,
                                     not ascending)
        if ascending:
            shown = [0.0] + [cell / GRID for cell in edges] + [1.0]
        else:
            # the lowest d, then the d of each boundary (the high-resolution end of the next group); no limit at the end
            shown = [float(d.min())] + [(GRID / (2.0 * cell) if cell > 0 else float("inf")) for cell in edges] + [float("inf")]
        tables.append(Table(shown, n, goof, k, r1))
    return Analysis(*tables)
