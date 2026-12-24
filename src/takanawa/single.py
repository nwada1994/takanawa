"""Single precision of the normal equations (issue #7, docs/findings/fp32.md).

The rows of the least squares (Fc and its derivatives, from the C++ kernel in float, the integer turns of the phase taken
off in double) and the product of each block of rows (sum w g g^T, `ssyrk` on float32 rows) are made in single precision.
Everything else is double: the sum over the blocks, the right-hand side, the restraint rows, the origin row, the
regularisation, the Cholesky factor and the solution, the inverse, the final statistics, the .fcf and the difference
Fourier.  Where the C++ kernel or the BLAS's `ssyrk` is missing, and for the data that the kernel does not take (a twin or HKLF 5
data with the Debye-Waller correction), the route is the double one.

The safeguards, which keep the results of shelxl's criteria (§2):

- the matrix of the final su (one build, after the last cycle) is made in double, rows and product (`for_final_su` of the
  least-squares object, native_rows.build): an L.S. 0 is double throughout.  With `--gpu` (D-158) the card makes it instead, in the
  runs whose cycles it made and in an L.S. 0 that asks for an su of that matrix (the free variables'): its float rows and a product
  with short chains of float additions whose sums are added by TwoSum (`native_rows.final_sums`); it is kept only where it has a
  factor, finite sums and no lost column, and the largest D_i (A^-1)_ii is at most `MAX_FINAL_VIF` (D_i the larger of A_ii and the
  diagonal before the scale factor was taken out: `Refinement.final_diagonal`, `_final_matrix_is_reliable`), else the CPU makes it in
  double as above; the numbers of the reflections that the build leaves on the object (Fc^2, the weights) are double's in any case.
  Where the matrix of the final structure has no factor and the su are those of the last cycle's matrix, that matrix is made again in
  double from the parameters at the start of the cycle (`Refinement._last_cycle_in_double`);
- a refinement whose DAMP (the first number) is below 0.7 is double from the start (the damping of the diagonal is what
  keeps the condition number of the normal matrix where a float product carries it);
- a cycle whose normal matrix has no Cholesky factor is made again in double, and so are the cycles after it
  (`Refinement.cycle`); when double fails too, the run stops as it always did;
- a cycle in which a column of the normal matrix kept less than 1e-4 of its diagonal after the scale factor was taken out
  (or after the linear constraints were applied) has digits of float noise in it (the floor of D-50 is made for double): it
  is made again in double too, and so are the cycles after it (`LostColumn`, `require_identified`);
- a cycle in which a column of the float rows is mostly float noise (the derivative is 0 where the terms of the rows cancel: the
  S atom at the centre of a structure without anomalous scattering, the coordinate along the polar axis of P2_1 where one atom
  has all the intensity) is made again in double too, and so are the cycles after it: the float rows of a sample of the
  reflections are compared with double ones (`native_rows.check_rows`, `require_digits`), and a column with a relative error of
  1e-3 or more (2.3e-6 or less in the structures looked at, 1e7 or more where it is noise) makes it double.  The noise has a
  diagonal of about 1e-15 of the largest, which D-50's floor (eps64 n max diag) does not take out where there are few parameters,
  and the elimination of the scale factor does not see it (the column is noise before it too);
- a block of rows whose values leave float's range, and sums that are not finite, are made again in double
  (`native_rows.normal_sums`, `native_rows.build`).

TAKANAWA_DOUBLE=1 in the environment makes everything double (for comparisons and tests; read at each build).  What happens is written to the
logger "takanawa.single" (DEBUG): nothing of it is in the output of the run.
"""

from __future__ import annotations

import logging
import os

import numpy as np

LOG = logging.getLogger("takanawa.single")

MIN_DAMP = 0.7      # SHELXL's default; below it the matrix is not damped enough for a float product
MIN_KEPT = 1e-4     # of the diagonal of a column that the elimination of the scale factor (and the linear constraints) leave
MAX_FINAL_VIF = 1e3     # the matrix of the final su made on the card is kept up to this D_i (A^-1)_ii (docs/findings/gpu.md)
MAX_ROW_ERROR = 1e-3    # relative error (rms over the reflections of a sample) of a column of float rows against the double ones


def disabled():
    """Whether the environment asks for double precision everywhere (TAKANAWA_DOUBLE)."""
    return os.environ.get("TAKANAWA_DOUBLE", "") not in ("", "0")


class LostColumn(Exception):
    """A column of a float matrix is mostly the noise of the float product (`require_identified`): the cycle is made again
    in double (Refinement.cycle)."""


def require_identified(after, before, what):
    """Raise LostColumn when a column of a matrix made in float lost its digits to a subtraction: `after[j]` is the
    diagonal element of column j after the scale factor was eliminated (or the constraints applied), `before[j]` the size
    that the float noise has (the diagonal before it, or the squared sum of the roots of the diagonals of what the column
    is made of).  The noise of a float product is about 1e-7 of `before`, so a column with `after` below `MIN_KEPT` of
    it has hardly a digit left, where the floor of D-50 (eps64 n max diag, made for double) calls a column unidentifiable
    only when `after` is below 1e-13 of `before`.  Columns with nothing before (`before` 0, no derivative) are exact."""
    lost = after < MIN_KEPT * before
    if lost.any():
        j = int(np.argmin(np.where(lost, after / np.where(before > 0, before, 1.0), np.inf)))
        raise LostColumn("%s: column %d keeps %.1e of its diagonal" % (what, j, after[j] / before[j]))


def require_digits(error, signal, what):
    """Raise LostColumn when a column of the float rows is mostly float noise: `error[j]` is the sum over the reflections of a
    sample of (float row - double row)^2 of column j and `signal[j]` that of the double row's.  Where the derivative of the
    intensity is really 0 in a column (the S atom at the centre of symmetry of a structure with no anomalous scattering, the
    coordinate along the polar axis of P2_1 where one atom has all the intensity) the cancellation that makes it 0 is made by
    the float rows with the error of the terms that cancel (about 1e-7 of them): the column is that noise, and D-50's floor, made
    for double, does not take it out.  The ratio does not depend on the units of the column (a coordinate, a U*, an occupancy)
    nor on the cell.  A column of 0 in both is exact."""
    lost = error > MAX_ROW_ERROR ** 2 * signal
    if lost.any():
        ratio = np.where(lost, error / np.where(signal > 0, signal, np.finfo(float).tiny), 0.0)
        j = int(np.argmax(ratio))
        raise LostColumn("%s: column %d of the float rows has a relative error of %.1e" % (what, j, np.sqrt(ratio[j])))


class Single:
    """Whether the normal matrices of the cycles of one refinement are made in single precision (`on`), and why not."""

    def __init__(self, damping):
        self._reason = None
        if damping < MIN_DAMP:
            self._reason = "DAMP %g is below %g" % (damping, MIN_DAMP)
            LOG.debug("double precision: %s", self._reason)

    @property
    def reason(self):
        """Why it is not on (None when it is); TAKANAWA_DOUBLE is read each time."""
        return "TAKANAWA_DOUBLE is set" if disabled() else self._reason

    @property
    def on(self):
        return self.reason is None

    def give_up(self, reason):
        """Double precision from now on."""
        self._reason = reason
        LOG.debug("double precision from now on: %s", reason)
