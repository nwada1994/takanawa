"""The inverse of the normal matrix from its Cholesky factor, made by LAPACK (step P-2).

smtbx inverts the normal matrix for the su with scitbx's own C++ (`scitbx.linalg.inverse_of_u_transpose_u`),
which does not use BLAS: 6.3 s for 2441 parameters, where LAPACK's dpotri takes 0.1 to 0.3 s from the same
factor (docs/findings/speed.md).  The factor is the one the solver made (scitbx's packed Cholesky), so
the solution and the failure of a singular matrix are those of before; only the inverse comes from
another routine and differs from scitbx's by a few units of 1e-15 (relative, to sqrt(inv_ii inv_jj)).

The packed triangle goes into dpotri's column-major array, and the inverse comes out of it, by copies of
one row at a time (no index arrays, no copy of the whole triangle in numpy), so that what is held at the peak
is that array (n^2 doubles) and the inverse (n (n + 1) / 2) besides what the caller holds.

scipy is imported when the first LAPACK inverse is made, not with the module.  Its import takes
0.12 s, which scitbx's own inverse needs only for a matrix of about 700 parameters, so a matrix of fewer
than LAPACK_MIN_ORDER parameters is inverted by scitbx as before (a small structure does not pay the import).
"""

from __future__ import annotations

import hashlib
import math

import numpy as np
from scitbx import linalg
from scitbx.array_family import flex

# scitbx's inverse takes 0.009 s at 280 parameters and 0.06 s at 515 (P^3); a run makes one per cycle
# and two at the end.  From this order on, LAPACK's gain over the cycles is more than the import
LAPACK_MIN_ORDER = 400

# the elements of a packed triangle that are hashed at a time (a row slice of 2441 parameters is 2441 doubles)
_HASH_CHUNK = 1 << 16


def packed_size_to_n(size):
    """The order n of the matrix whose packed upper triangle has `size` = n (n + 1) / 2 elements."""
    n = (math.isqrt(8 * size + 1) - 1) // 2
    if n * (n + 1) // 2 != size:
        raise ValueError("%d is not the size of a packed triangle" % size)
    return n


def unpack_upper(packed, n):
    """The n x n column-major numpy array whose upper triangle is `packed` (a flex.double: the upper
    triangle by rows), the rest zero.  It is copied row by row from slices of `packed`, so that no
    array of the size of the triangle or of an index of it is made besides the result."""
    dense = np.zeros((n, n), order="F")         # column-major, so that dpotri works in place on it
    start = 0
    for i in range(n):
        end = start + n - i
        dense[i, i:] = packed[start:end].as_numpy_array()
        start = end
    return dense


def pack_upper(dense):
    """The upper triangle of the square numpy array `dense`, by rows, as a flex.double (the reverse of
    unpack_upper), appended to the result row by row."""
    n = dense.shape[0]
    packed = flex.double()
    packed.reserve(n * (n + 1) // 2)
    for i in range(n):
        packed.extend(flex.double(np.ascontiguousarray(dense[i, i:])))
    return packed


def inverse_of_packed_u(factor):
    """The packed upper triangle (by rows, a flex.double) of (U^T U)^-1, for the packed upper triangle
    `factor` (by rows, a flex.double) of U, by dpotri; None where dpotri refuses the factor (a zero on its
    diagonal: its `info` is not 0)."""
    from scipy.linalg import lapack
    dense = unpack_upper(factor, packed_size_to_n(factor.size()))
    inverse, info = lapack.dpotri(dense, lower=0, overwrite_c=1)
    if info != 0:
        return None
    return pack_upper(inverse)


def inverse_of_u_transpose_u(packed_u):
    """What `scitbx.linalg.inverse_of_u_transpose_u(packed_u)` gives (a flex.double: the packed upper
    triangle of the inverse of U^T U), made by dpotri for a matrix of LAPACK_MIN_ORDER parameters or more.
    A factor that dpotri refuses goes to scitbx's function, as every factor did before."""
    if packed_size_to_n(packed_u.size()) >= LAPACK_MIN_ORDER:
        inverse = inverse_of_packed_u(packed_u)
        if inverse is not None:
            return inverse
    return linalg.inverse_of_u_transpose_u(packed_u)


def _key_of(packed_u):
    """(the size, a 128-bit hash of the bytes) of a packed factor, hashed a piece at a time."""
    size = packed_u.size()
    digest = hashlib.blake2b(digest_size=16)
    for start in range(0, size, _HASH_CHUNK):
        digest.update(packed_u[start:min(start + _HASH_CHUNK, size)].as_numpy_array())
    return size, digest.digest()


class KeptInverse:
    """`inverse_of_u_transpose_u` that keeps the last inverse it made: a factor of the same bytes (its size and a
    128-bit hash of them tell it) gives a new copy of the one made before, so a covariance matrix and a su asked
    for from one normal matrix invert it once.  The hash takes 0.04 s at 2441 parameters, the inverse 6 s
    by scitbx and 0.15 s by LAPACK.  What is kept is one more triangle in memory (24 MB at 2441 parameters)."""

    def __init__(self):
        self._kept = None

    def __call__(self, packed_u):
        key = _key_of(packed_u)
        if self._kept is None or self._kept[0] != key:
            self._kept = None                   # not both the old and the new one at once
            self._kept = (key, inverse_of_u_transpose_u(packed_u))
        return self._kept[1].deep_copy()
