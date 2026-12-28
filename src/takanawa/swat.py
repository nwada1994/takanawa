"""SHELXL's SWAT (diffuse solvent, Babinet) correction as the least squares sees it (step 27b,
docs/findings/swat.md).

SWAT g U multiplies the structure factor of every reflection by

    A(s) = 1 - g exp(-8 pi^2 U s^2),    s = sin(theta)/lambda = 1/(2 d),

so the calculated intensity is A^2 |F|^2 (the manual gives the formula for the intensity; the
observation is that it is applied to F).  Two forms of it are observed:

- the least-squares cycles use it as it stands (the converged g and U of a refinement are
  stationary points of that function and of its derivatives, to five digits);
- the calculation after them (the statistics of the final structure factor calculation, the Fc^2
  of the .fcf, the table of the most disagreeable reflections, the next WGHT) and a run
  with L.S. 0 limit the spacing to D_MAX: a reflection with a longer spacing gets the multiplier
  of D_MAX (observed with four U, three g, two wavelengths, an orthogonal and a monoclinic cell).

g and U are two independent parameters, listed after the free variables (numbers 2 and 3 when the
.ins has no free variables).

The range (docs/findings/swat.md, "The range"): a negative g of the input is 0, g may be above 1
(A is then negative at low angles; SHELXL warns of a g of 1.2 or more in the input, and of a
negative U), and a cycle that takes g or U below 0 ends at 0 and goes on (not one that takes
both: `after_cycle`).  SHELXL solves the
overall scale factor with g and U in one matrix, takanawa separately (smtbx): where the column of
g or U is all but parallel to that of the scale factor (U at or near 0), the damping that SHELXL
applies to that matrix is added here (`scale_damping`).

smtbx has no part for it (its f_mask is a fixed addition to F, not a multiple of it), so the
objective is made from smtbx's |F|^2 of the atoms (refine.py) and the rows of the normal equations
carry A^2 and the two columns of g and U (normal_eqns.py).
"""

from __future__ import annotations

import math

import numpy as np

# the longest spacing the correction distinguishes, in Angstrom
D_MAX = 6.5
# the starting values of `SWAT` without numbers (g) and of a `SWAT g` (U), observed on L.S. 0 runs
DEFAULT_G = 0.8
DEFAULT_U = 5.0

EIGHT_PI_SQ = 8.0 * math.pi ** 2
# a g of the input from which SHELXL warns (compared in single precision; 1.19999 has no warning, 1.2 has one)
UNUSUAL_G = 1.2
UNUSUAL_WARNING = "Warning: unusual EXTI or SWAT parameter"
# the su that SHELXL lists for a parameter whose column is nothing (U where g is 0)
NO_SU = 9.99999
# `scale_damping`: the column of g or U is taken as parallel to that of the scale factor where this
# much of its diagonal is left after the scale factor is taken out
ALIASED = 1e-2
# `Swat.undetermined`: a g or U that was set to 0 in one of this many cycles at the end counts
ZERO_WINDOW = 5
# takanawa's own words for a run whose end shows that the data did not determine g and U (or that the start was too far)
UNDETERMINED_WARNING = ("Warning: SWAT g and U are not determined (0, or not refined, in the last cycles): try other "
                        "starting values or take SWAT out")


def read_words(words):
    """(g, U) of the numbers of a SWAT instruction: `SWAT`, `SWAT g` or `SWAT g U`; a negative g is 0."""
    numbers = [float(w.upper().replace("D", "E")) for w in words]
    g = numbers[0] if numbers else DEFAULT_G
    u = numbers[1] if len(numbers) > 1 else DEFAULT_U
    return max(g, 0.0), u


def unusual(g, u):
    """Whether SHELXL writes ` ** Warning: unusual EXTI or SWAT parameter ** ` for the g and U of
    the input (compared in single precision)."""
    return bool(np.float32(g) >= np.float32(UNUSUAL_G) or u < 0)


def scale_damping(diagonal, scale_cross, norm, indices, damping):
    """What SHELXL's damping does to g and U that takanawa's separate scale factor leaves out.

    SHELXL refines the overall scale factor k in the same matrix as g and U, and multiplies the
    diagonal (with that of k) by 1 + damp/1000.  smtbx takes k out of the matrix first, so that
    where g or U is all but parallel to k (U = 0: A is the same for every reflection) the column
    that is left is nothing, and the damping of it too: the step would be enormous or the column
    dropped.  The damping of SHELXL's matrix after k is taken out is, with v the cross terms with
    k (`scale_cross` = (v, sum w yc^2) in the units of the matrix before `norm`), l = damp/1000
    and S the matrix that smtbx made:

        S_gg + (v_g^2 / c) (1 - (1 + l)^-2),  S_gU + (v_g v_U / c) l / (1 + l),  c = sum w yc^2 norm

    (S_gg is then damped by scitbx as every diagonal is, S_gU is not.)  It is added only where one of the two
    columns is all but parallel to k (less than ALIASED of the diagonal before the elimination is
    left), so that a refinement away from there is the same to the last bit as without it.
    Returns [(i, j, value)] with i <= j; nothing where no column is parallel.  `diagonal` is the
    diagonal of S."""
    v, yc2 = scale_cross
    c = yc2 * norm
    if not (c > 0 and damping > 0):
        return []
    share = {i: float(v[i]) ** 2 / c for i in indices}
    if not any(share[i] > 0 and diagonal[i] < ALIASED * (diagonal[i] + share[i]) for i in indices):
        return []
    lost = 1.0 - (1.0 + damping) ** -2
    i, j = sorted(indices)
    return [(i, i, share[i] * lost), (j, j, share[j] * lost),
            (i, j, float(v[i]) * float(v[j]) / c * damping / (1.0 + damping))]


def s_squared(unit_cell, indices, clamp):
    """(sin(theta)/lambda)^2 of the reflections; with `clamp`, for a spacing limited to D_MAX."""
    h = np.asarray([tuple(index) for index in indices], dtype=float).reshape(-1, 3)
    g11, g22, g33, g12, g13, g23 = unit_cell.reciprocal_metrical_matrix()
    d_star_sq = (g11 * h[:, 0] ** 2 + g22 * h[:, 1] ** 2 + g33 * h[:, 2] ** 2
                 + 2 * g12 * h[:, 0] * h[:, 1] + 2 * g13 * h[:, 0] * h[:, 2]
                 + 2 * g23 * h[:, 1] * h[:, 2])
    s_sq = d_star_sq / 4.0
    return np.maximum(s_sq, 1.0 / (4.0 * D_MAX ** 2)) if clamp else s_sq


def multipliers(s_sq, g, u):
    """(A, dA/dg, dA/dU) of the reflections."""
    e = np.exp(-EIGHT_PI_SQ * u * s_sq)
    return 1.0 - g * e, -e, g * EIGHT_PI_SQ * s_sq * e


def weights(fo_sq, sigmas, corrected, scale, a, b):
    """SHELXL's weights 1 / [s^2 + (aP)^2 + b K P], P = [max(Fo^2, 0) + 2 K Fc^2] / 3, on the
    scale of Fo^2, with the Fc^2 of the correction (A^2 |F|^2)."""
    fo_sq = np.asarray(fo_sq, dtype=float)
    p = (np.maximum(fo_sq, 0.0) + 2.0 * scale * np.asarray(corrected, dtype=float)) / 3.0
    return 1.0 / (np.asarray(sigmas, dtype=float) ** 2 + (a * p) ** 2 + b * scale * p)


class Swat:
    """The two parameters g and U in smtbx's independent parameter vector (as FreeScalar is for
    a free variable that only a restraint uses).  `add_to` makes them when the reparametrisation
    is made; the value of the parameter stays the value across the new objects of every cycle."""

    constrained_parameters = ()

    def __init__(self, g, u):
        self.initial = (g, u)
        self.parameters = [None, None]
        # the values that a cycle ended with where its step left the range (`after_cycle`): the
        # parameters of the reparametrisation have no setter
        self.override = None
        # the spacing limit of the final calculation (refine.py sets it for evaluate(), not for the
        # cycles of the least squares)
        self.clamp = False
        # for `undetermined`: the last cycle whose step took g or U below 0, and whether the last cycle could not refine one of them
        self.zeroed_cycle = None
        self.unrefined = False

    @property
    def g(self):
        return self.values[0]

    @property
    def u(self):
        return self.values[1]

    @property
    def values(self):
        if self.override is not None:
            return self.override
        return tuple(self.initial[k] if self.parameters[k] is None else self.parameters[k].value
                     for k in (0, 1))

    @property
    def grad_indices(self):
        """The places of g and U in the independent parameters."""
        return tuple(p.index for p in self.parameters)

    def after_cycle(self, cycle):
        """After the step of cycle `cycle`: as SHELXL, g or U that fell below 0 is 0 and the cycles
        go on (SHELXL lists the shift of the step, with the value 0).  g has no upper limit.

        A step that takes both to 0 or below stops the run.  SHELXL goes on from g = U = 0: its scale
        factor is not at the least-squares value there, so that g moves.  With the scale factor solved
        apart (smtbx) g = U = 0 is a stationary point (the column of g is that of the scale factor,
        that of U is nothing), and going on with one of the two at its value before the step ends at
        other values than SHELXL's, without a sign (docs/findings/swat.md)."""
        g, u = self.values
        if g > 0 and u > 0:
            return
        if g <= 0 and u <= 0:
            raise ValueError("SWAT: g and U would both fall to 0 or below in cycle %d (g = %.4f, U = %.4f), from where "
                             "takanawa cannot follow SHELXL (g and U are not well determined by the data, or the start "
                             "is too far from them)" % (cycle, g, u))
        if g < 0 or u < 0:
            self.override = (max(g, 0.0), max(u, 0.0))
            self.zeroed_cycle = cycle

    def note_columns(self, dropped, g_at_start):
        """The independent parameters `dropped` that the matrix of the cycle that began at `g_at_start` could not refine
        (refine._regularize_unidentifiable_columns).  The column of U is nothing by definition where g is 0, so that the
        first step from there says nothing about the data."""
        g_column, u_column = self.grad_indices
        self.unrefined = g_column in dropped or (u_column in dropped and g_at_start > 0)

    def undetermined(self, n_cycles):
        """Whether the end of `n_cycles` cycles shows that g and U are not determined: a value of 0 (A is then the same for every
        reflection, or 1), a column that the last cycle could not refine, or a value set to 0 within the last ZERO_WINDOW
        cycles (the cycles oscillate, or have not settled).  Such a run ends without an error, at values that can be far from
        SHELXL's (docs/findings/swat.md)."""
        if not n_cycles:
            return False
        return (min(self.values) <= 0 or self.unrefined
                or (self.zeroed_cycle is not None and n_cycles - self.zeroed_cycle < ZERO_WINDOW))

    def add_to(self, reparametrisation):
        from smtbx.refinement import constraints
        values = self.values
        self.parameters = [reparametrisation.add(constraints.independent_scalar_parameter, v)
                           for v in values]
        self.override = None
