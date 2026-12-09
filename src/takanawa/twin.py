"""Construct integer HKLF 4 twin laws for development comparisons."""

import numpy as np
from cctbx import sgtbx, xray


def integer_components(matrix, n, fractions=None):
    """Return components in SHELXL order, with reciprocal-index laws transposed for cctbx.

    A negative n includes the Friedel opposites after the ordinary components;
    its absolute value is the total number of components. The first component
    is implicit in cctbx and therefore omitted from the result.
    """
    matrix = np.asarray(matrix)
    if matrix.size != 9 or not np.all(np.isfinite(matrix)) or not np.all(matrix == np.rint(matrix)):
        raise ValueError("integer 3 by 3 twin matrix required")
    matrix = matrix.astype(np.int64).reshape(3, 3)
    if not isinstance(n, int) or abs(n) < 2 or (n < 0 and n % 2):
        raise ValueError("invalid twin component count")
    count = abs(n)
    refined = fractions is not None
    if fractions is None:
        fractions = [1 / count] * (count - 1)
    if len(fractions) != count - 1:
        raise ValueError("wrong number of twin fractions")
    ordinary = count if n > 0 else count // 2
    powers = [np.eye(3, dtype=np.int64)]
    for _ in range(1, ordinary):
        powers.append(powers[-1] @ matrix)
    laws = powers if n > 0 else powers + [-power for power in powers]
    return tuple(xray.twin_component(sgtbx.rot_mx(tuple(int(v) for v in law.T.flat)),
                                     float(fraction), refined)
                 for law, fraction in zip(laws[1:], fractions))
