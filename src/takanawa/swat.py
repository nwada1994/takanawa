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


def read_words(words):
    """(g, U) of the numbers of a SWAT instruction: `SWAT`, `SWAT g` or `SWAT g U`."""
    numbers = [float(w.upper().replace("D", "E")) for w in words]
    g = numbers[0] if numbers else DEFAULT_G
    u = numbers[1] if len(numbers) > 1 else DEFAULT_U
    return g, u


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
        # the spacing limit of the final calculation (refine.py sets it for evaluate(), not for the
        # cycles of the least squares)
        self.clamp = False

    @property
    def g(self):
        return self.initial[0] if self.parameters[0] is None else self.parameters[0].value

    @property
    def u(self):
        return self.initial[1] if self.parameters[1] is None else self.parameters[1].value

    @property
    def values(self):
        return (self.g, self.u)

    @property
    def grad_indices(self):
        """The places of g and U in the independent parameters."""
        return tuple(p.index for p in self.parameters)

    def check_cycle(self, cycle, g_before, regularized):
        """The stops after the step of a cycle (the parameters hold the values after it).

        - g and U may not fall below 0 in a cycle.  SHELXL lists 0 for such a step (with the shift
          of the step) and goes on; the cycles after it were not reproduced (the first cycles of
          takanawa and SHELXL differ in how the overall scale is solved with the others, and a
          refinement that is pushed to the bound goes different ways), so the run stops there with
          the numbers.
        - g may not rise above 1: the multiplier 1 - g exp(-8 pi^2 U s^2) is then zero or negative
          for the reflections of the lowest angles (SHELXL warns of a g above 1 in the input,
          `unusual EXTI or SWAT parameter`, and the policy refuses it).
        - the columns of g and U may not be among those that the normal equations dropped
          (`regularized`, the indices of the independent parameters: refine.py projects a column
          whose diagonal is numerically zero out of the step).  That is a refinement whose data
          do not see the correction: U has run so far that exp(-8 pi^2 U s^2) is nothing for every
          reflection, or g is 0 and the column of U with it.  The U column of a cycle that starts
          from g = 0 is the exception: it is zero by the definition, and the step of g takes the
          refinement away from it.  The step of such a cycle is not one SHELXL's run is known to
          share (it ends at U = 851 and su 9.99999 for such data), so the run stops with the
          cycle instead of going on silently."""
        for name, parameter in zip(("g", "U"), self.parameters):
            if parameter.value < 0:
                raise ValueError(
                    "SWAT: %s would become %.4f in cycle %d, below 0 where shelxl stops it; "
                    "the refinement that follows is not verified (g and U are not well "
                    "determined by the data, or the start is too far from them)"
                    % (name, parameter.value, cycle))
        if self.g > 1:
            raise ValueError(
                "SWAT: g would become %.4f in cycle %d, above 1 where the multiplier "
                "1 - g exp(-8 pi^2 U s^2) can be zero or negative; not verified (g and U are "
                "not well determined by the data, or the start is too far from them)"
                % (self.g, cycle))
        regularized = set(regularized)
        for name, index in zip(("g", "U"), self.grad_indices):
            if index in regularized and not (name == "U" and g_before == 0):
                raise ValueError(
                    "SWAT: the data do not determine %s in cycle %d (its column of the normal "
                    "equations is numerically zero, g = %.4f and U = %.4f after the step); "
                    "not verified" % (name, cycle, self.g, self.u))

    def add_to(self, reparametrisation):
        from smtbx.refinement import constraints
        values = self.values
        self.parameters = [reparametrisation.add(constraints.independent_scalar_parameter, v)
                           for v in values]
