"""The WGHT a b that SHELXL suggests at the end of a refinement (spec §8.5).

SHELXL's way of finding it is not documented beyond "a flat analysis of
variance in terms of Fc^2"; what is used here was worked out from its output
(docs/findings/wght-suggestion.md).  The search follows the grid search of
smtbx's `optimise_parameters` (refinement/weighting_schemes.py, BSD; it says
its starting values come from SHELXL, decision D-17), with the objective and
the details changed to what reproduces SHELXL's printed four decimals:

- Fo^2 and sigma are divided by the scale factor (Fo^2 = K Fc^2, the
  least-squares K for the WGHT of the run, kept fixed during the search), so
  that b is on the scale of Fc^2 as in SHELXL; P = f max(Fo^2, 0) + (1 - f) Fc^2
  with the f of WGHT (1/3 by default); c, d and e of WGHT are not in the weights
  of the search (docs/findings/reflections-weights-0-6.md);
- the reflections are put into 10 groups by Fc/Fc(max), counted in cells of
  0.001: group i ends at the first cell by which at least 0.999 i n / 10
  reflections are counted (the first block of SHELXL's analysis of variance);
- a group has the goodness of fit G^2 = n/(n - p) <w (Fo^2 - Fc^2)^2>, p the
  number of refined parameters including the scale factor;
- the objective is the sum over the groups of (G - 1)^2, ten times that for a
  group with G < 1 (weights too small count ten times more than weights too
  large);
- start: a = sqrt(max(0.0001, 0.64 x / y)), b = 0.5 a^2 <P>, with
  x = sum (Delta^2 - sigma^2) P^2 / sigma^2 and y = sum P^4 / sigma^2
  (Fo^2 < 0 taken as 0 here);
- a 9 x 9 grid of steps 0.2 a and 0.4 b (from 3 steps below to 5 above the
  current point, not below 0) moves to its best point; a step whose best
  point is on the upper edge of the grid is doubled (and the other step is
  left for that round), one inside the grid is divided by 4, one on the
  lower edge is kept, and a step whose value has reached 0 is divided by 4;
  the search ends when the step of a is at most 0.0001 and that of b at
  most 0.005;
- if a ends above 0.2 the answer is (0.2, 0).

The answer is that of a search, not an exact minimum: the objective is flat
along a valley in (a, b), and where the search stops in it depends on the
starting values; that is why it has to be followed step by step.  When the
search stops is not fully known: on some structures SHELXL evaluates one more
grid than the rule above, and with a = 0 on the lower edge it ends elsewhere
(docs/findings/wght-suggestion.md, section 4); the answer is then a step or
two of the last grid away from SHELXL's.
"""

from __future__ import annotations

import math

import numpy as np

from . import extinction

N_GROUPS = 10
CELLS = 1000            # Fc/Fc(max) is counted in cells of 0.001
EDGE_FRACTION = 0.999   # group i ends where 0.999 i n / 10 reflections are counted
KAPPA = 10.0            # weight of a group with G < 1
A_MAX = 0.2
GRID = 9
GRID_LOW = -3           # the grid runs from 3 steps below the current point
A_STEP, B_STEP = 0.2, 0.4
A_STOP, B_STOP = 1e-4, 5e-3
MAX_ITERATIONS = 1000
WHOLE_ARRAY_LIMIT = 100_000   # (a, b) pairs times reflections: up to this the grid is evaluated as one array; beyond it one pair at a time,
                             # which is 2.4 times faster for the 81 pairs of a grid and 7700 reflections (the arrays stay in the cache) and has the same bits
A_STEP_MAX, B_STEP_MAX = 1.0, 1000.0   # flat, degenerate data: keep steps finite


def fc_groups(fc_sq, n_groups=N_GROUPS):
    """Group number (0 = weakest Fc) of each reflection.

    The edges of the groups are cell boundaries of Fc/Fc(max), in cells of
    0.001: group i ends at the first cell by which at least
    0.999 i n / n_groups reflections are counted.  Reflections in one cell
    are never split, which is why SHELXL's groups are of about, not exactly,
    equal size.
    """
    fc_sq = np.asarray(fc_sq, dtype=float)
    n = fc_sq.size
    x = np.sqrt(np.maximum(fc_sq, 0.0))
    top = x.max() if n else 0.0
    if top <= 0:
        return np.zeros(n, dtype=int)
    cell = np.clip(np.ceil(x / top * CELLS - 1e-9).astype(int), 0, CELLS)
    cumulative = np.cumsum(np.bincount(cell, minlength=CELLS + 1))
    group = np.zeros(n, dtype=int)
    for i in range(1, n_groups):
        edge = int(np.searchsorted(cumulative, EDGE_FRACTION * i * n / n_groups,
                                   side="left"))
        group += cell > edge
    return group


class _Groups:
    """Reflections sorted by group, for fast group sums."""

    def __init__(self, group, fo_sq, sigma, fc_sq, n_parameters, f=1 / 3):
        order = np.argsort(group, kind="stable")
        g = group[order]
        self.starts = np.flatnonzero(np.concatenate([[True], g[1:] != g[:-1]]))
        self.counts = np.diff(np.concatenate([self.starts, [g.size]]))
        self.fo_sq = fo_sq[order]
        self.fc_sq = fc_sq[order]
        self.sigma_sq = sigma[order] ** 2
        self.f = f
        self.p = self._partition(self.fo_sq)
        self.p_sq = self.p ** 2
        self.d_sq = (self.fo_sq - self.fc_sq) ** 2
        n = g.size
        self.factor = n / (n - n_parameters)

    def _partition(self, fo_sq):
        """P of the reflections; the default f = 1/3 as (max(Fo^2, 0) + 2 Fc^2)/3, which has the bits of the search as before."""
        if self.f == 1 / 3:
            return (np.maximum(fo_sq, 0.0) + 2 * self.fc_sq) / 3
        return self.f * np.maximum(fo_sq, 0.0) + (1 - self.f) * self.fc_sq

    def goof_sq(self, a, b):
        """G^2 of every group, for every (a, b) of two arrays of one shape:
        shape (len(a), number of groups).  A weight with nothing in its
        denominator (sigma = 0 at a = b = 0) is infinite, and so is G^2."""
        a = np.atleast_1d(np.asarray(a, float))
        b = np.atleast_1d(np.asarray(b, float))
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            if len(a) * self.p.size <= WHOLE_ARRAY_LIMIT:
                a, b = a[:, None], b[:, None]
                v = self.sigma_sq + a * a * self.p_sq + b * self.p
                w = 1.0 / v
                return np.add.reduceat(w * self.d_sq, self.starts, axis=1) / self.counts * self.factor
            # one (a, b) at a time: the arrays of the reflections stay in the cache, and the arithmetic is that of the
            # whole array at once (sigma^2 + (a a) p^2 + b p, 1 / that, times (Fo^2 - Fc^2)^2, each group summed in order)
            out = np.empty((len(a), len(self.starts)))
            for i in range(len(a)):
                v = (a[i] * a[i]) * self.p_sq
                v += self.sigma_sq
                v += b[i] * self.p
                np.divide(1.0, v, out=v)
                v *= self.d_sq
                out[i] = np.add.reduceat(v, self.starts) / self.counts * self.factor
        return out

    def objective(self, a, b):
        with np.errstate(over="ignore", invalid="ignore"):
            g = np.sqrt(self.goof_sq(a, b))
            f = np.sum(np.where(g < 1, KAPPA, 1.0) * (g - 1) ** 2, axis=1)
        return np.where(np.isnan(f), np.inf, f)

    def start(self):
        """SHELXL's starting values (smtbx: 'formulae taken from shelxl code').

        A sigma of 0 does not reach here from a .hkl (shelxl, and so the
        reflections read for takanawa, make it 0.1); should one come, it is
        left out of the sums that divide by sigma^2."""
        fo = np.maximum(self.fo_sq, 0.0)
        p = self._partition(fo)
        p_sq = p * p
        ok = self.sigma_sq > 0
        x = np.sum(((fo - self.fc_sq) ** 2 - self.sigma_sq)[ok] * (p_sq[ok] / self.sigma_sq[ok]))
        y = np.sum(p_sq[ok] ** 2 / self.sigma_sq[ok])
        a = math.sqrt(max(0.0001, 0.64 * x / max(1e-8, y)))
        b = 0.5 * float(np.sum(p)) * a * a / p.size
        return a, b


def next_steps(j, k, a, b, a_step, b_step):
    """The steps for the next grid, given the best point (a, b) in row j (b)
    and column k (a) of the grid, 0..8, the current point being 3.  A step whose best point is on the upper edge is
    doubled, and then the other is left as it is; inside the grid it is
    divided by 4; on the lower edge it is kept (the grid moves down), and a
    step whose value has reached 0 is divided by 4."""
    if k == GRID - 1:
        return min(2 * a_step, A_STEP_MAX), b_step
    if k != 0:
        a_step /= 4
    if j == GRID - 1:
        return a_step, min(2 * b_step, B_STEP_MAX)
    if j != 0:
        b_step /= 4
    if a <= 1e-4:
        a_step /= 4
    if b <= 1e-3:
        b_step /= 4
    return a_step, b_step


def search(groups: _Groups):
    """(a, b, a_step, b_step) by SHELXL's grid search (see the module
    docstring): the answer and the steps of the last grid that was
    evaluated, which is how far the answer can be from SHELXL's when the two
    stop in different places."""
    a, b = groups.start()
    a_step, b_step = A_STEP * a, B_STEP * b
    last = (a_step, b_step)
    offsets = np.arange(GRID)
    for _ in range(MAX_ITERATIONS):
        if not (a_step > A_STOP or b_step > B_STOP):
            break
        a0 = max(a + GRID_LOW * a_step, 0.0)
        b0 = max(b + GRID_LOW * b_step, 0.0)
        a_values = a0 + offsets * a_step
        b_values = b0 + offsets * b_step
        # b in the outer loop, a in the inner; of equal values the last wins
        bb, aa = np.meshgrid(b_values, a_values, indexing="ij")
        f = groups.objective(aa.ravel(), bb.ravel())
        best = len(f) - 1 - int(np.argmin(f[::-1]))
        j, k = divmod(best, GRID)
        a, b = float(a_values[k]), float(b_values[j])
        last = (a_step, b_step)
        a_step, b_step = next_steps(j, k, a, b, a_step, b_step)
    return a, b, last[0], last[1]


def _suggest_details(fo_sq, sigma, fc_sq, scale, n_parameters, f=1 / 3):
    """((a, b), (a_step, b_step)): the next WGHT rounded to the four decimals
    SHELXL writes, and the steps of the last grid of the search.

    fo_sq, sigma: Fo^2 and sigma(Fo^2) of the reflections used; fc_sq: Fc^2
    as calculated (not scaled); scale: Fo^2 = scale * Fc^2, the least-squares
    scale for the WGHT of the run; n_parameters: refined parameters including
    the scale factor and nextra of L.S. or CGLS (docs/findings/lsx-nextra.md).
    """
    fo_sq = np.asarray(fo_sq, float) / scale
    sigma = np.asarray(sigma, float) / scale
    fc_sq = np.asarray(fc_sq, float)
    n = fo_sq.size
    if n <= n_parameters:
        raise ValueError("not more reflections than parameters")
    groups = _Groups(fc_groups(fc_sq), fo_sq, sigma, fc_sq, n_parameters, f)
    a, b, a_step, b_step = search(groups)
    limited = a > A_MAX
    if limited:
        a, b = A_MAX, 0.0
    return (round(a, 4), round(b, 4)), (a_step, b_step), limited


def suggest_with_steps(fo_sq, sigma, fc_sq, scale, n_parameters, f=1 / 3):
    suggestion, steps, _ = _suggest_details(fo_sq, sigma, fc_sq, scale, n_parameters, f)
    return suggestion, steps


def suggest(fo_sq, sigma, fc_sq, scale, n_parameters):
    """The next WGHT (a, b), rounded to the four decimals SHELXL writes
    (arguments as for suggest_with_steps)."""
    return suggest_with_steps(fo_sq, sigma, fc_sq, scale, n_parameters)[0]


def _data(refinement):
    ls = refinement.ls
    fo = ls.observations.fo_sq
    fo_sq, sigma = fo.data().as_numpy_array(), fo.sigmas().as_numpy_array()
    fc_sq = ls.fc_sq.data().as_numpy_array()
    if getattr(refinement, 'extinction', None) is not None:
        # with EXTI SHELXL searches on Fo^2/(K m), sigma/(K m) and the uncorrected Fc^2
        # (docs/findings/exti.md); fc_sq here is m I
        m = extinction.multipliers(refinement.extinction,
                                   refinement.model.xray_structure.unit_cell(),
                                   refinement.model.wavelength, refinement.extinction_indices(), fc_sq)
        fo_sq, sigma, fc_sq = fo_sq / m, sigma / m, fc_sq / m
    return fo_sq, sigma, fc_sq, ls.scale_factor(), refinement.n_parameters_counted


def _partition_f(refinement):
    """The f of WGHT, for P in the search."""
    terms = getattr(refinement, "wght_terms", None)
    return 1 / 3 if terms is None else terms.f


def suggest_for(refinement):
    """The next WGHT of a Refinement whose last evaluate() was of the final
    model; the WGHT it was run with if there are too few reflections to
    suggest one, or if finding one fails (noted in the model's notes): the
    refined model must still be written."""
    return suggest_for_with_limit(refinement)[0]


def suggest_for_with_limit(refinement):
    """Return the suggestion and whether the unrounded search exceeded the limit."""
    try:
        suggestion, _, limited = _suggest_details(*_data(refinement), f=_partition_f(refinement))
        return suggestion, limited
    except Exception as e:      # noqa: BLE001 - see above
        notes = getattr(getattr(refinement, "model", None), "notes", None)
        if notes is not None:
            notes.append("no WGHT suggested (%s: %s); the WGHT of the run is "
                         "written instead" % (type(e).__name__, e))
        return (refinement.a, refinement.b), False


def steps_for(refinement):
    """The steps of the last grid of the search for suggest_for (development
    tools: how far takanawa's suggestion may be from shelxl's)."""
    return suggest_with_steps(*_data(refinement), f=_partition_f(refinement))[1]
