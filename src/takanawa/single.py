"""Single precision of the normal equations (issue #7, docs/findings/fp32.md).

The rows of the least squares (Fc and its derivatives, from the C++ kernel in float, the integer turns of the phase taken
off in double) and the product of each block of rows (sum w g g^T, `ssyrk` on float32 rows) are made in single precision.
Everything else is double: the sum over the blocks, the right-hand side, the restraint rows, the origin row, the
regularisation, the Cholesky factor and the solution, the inverse, the final statistics, the .fcf and the difference
Fourier.  Where the C++ kernel or the BLAS's `ssyrk` is missing, and for the data that the kernel does not take (HKLF 5 with
ABIN, ...), the route is the double one.

The safeguards, which keep the results of shelxl's criteria (§2):

- the matrix of the final su (one build, after the last cycle) is made in double, rows and product (`for_final_su` of the
  least-squares object, native_rows.build): L.S. 0 is double throughout;
- a refinement whose DAMP (the first number) is below 0.7 is double from the start (the damping of the diagonal is what
  keeps the condition number of the normal matrix where a float product carries it);
- a cycle whose normal matrix has no Cholesky factor is made again in double, and so are the cycles after it
  (`Refinement.cycle`); when double fails too, the run stops as it always did;
- a block of rows whose values leave float's range, and sums that are not finite, are made again in double
  (`native_rows.normal_sums`, `native_rows.build`).

TAKANAWA_DOUBLE=1 in the environment makes everything double (for comparisons and tests; read at each build).  What happens is written to the
logger "takanawa.single" (DEBUG): nothing of it is in the output of the run.
"""

from __future__ import annotations

import logging
import os

LOG = logging.getLogger("takanawa.single")

MIN_DAMP = 0.7      # SHELXL's default; below it the matrix is not damped enough for a float product


def disabled():
    """Whether the environment asks for double precision everywhere (TAKANAWA_DOUBLE)."""
    return os.environ.get("TAKANAWA_DOUBLE", "") not in ("", "0")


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
