"""The inverse of a cycle is handed over to the one that makes the covariance matrix, not copied (docs/findings/gpu.md, "Using all the
cores").  `inverse(take=True)` gives the matrix that the factor kept, once; the copy of `inverse()` stays for a caller that is not the last."""

import numpy as np
import pytest
from scitbx.array_family import flex

from takanawa import gpu, gpu_solve, lapack
from test_gpu_run import needs_cpu_kernel
from test_gpu_solve import fake, matrix     # noqa: F401  (`fake` is a fixture)

pytestmark = needs_cpu_kernel


def test_the_card_hands_over_the_inverse_it_brought_once(fake):
    packed, dense, rhs = matrix(150)
    factor = gpu_solve.factorise(gpu.product(150, 256), packed, 150)
    factor.fetch_inverse()
    copy = np.array(factor.inverse().as_numpy_array())
    taken = factor.inverse(take=True)
    assert np.array_equal(np.array(taken.as_numpy_array()), copy)
    with pytest.raises(RuntimeError, match="handed over"):
        factor.inverse()
    with pytest.raises(RuntimeError, match="handed over"):
        factor.inverse(take=True)
    taken *= 2.0                                # (it is the caller's: the factor holds nothing of it)
    assert factor._inverse is None


def test_the_cpu_factor_hands_over_the_inverse_once():
    n = max(lapack.MIN_ORDER, 40) + 10
    rng = np.random.default_rng(3)
    a = rng.standard_normal((n, n))
    dense = a @ a.T + n * np.eye(n)
    packed = flex.double(dense[np.triu_indices(n)])
    first, second = lapack.factorise(packed, n), lapack.factorise(packed, n)
    if first is None:
        pytest.skip("no LAPACK of the process")
    copy = np.array(first.inverse().as_numpy_array())
    taken = np.array(second.inverse(take=True).as_numpy_array())
    assert np.array_equal(taken, copy)
    with pytest.raises(RuntimeError, match="handed over"):
        second.inverse()
    assert np.array_equal(np.array(first.inverse().as_numpy_array()), copy)      # (a factor that was not handed over still copies)
