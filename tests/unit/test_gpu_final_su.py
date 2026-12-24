"""The matrix of the final su on the card (spec D-158, docs/findings/gpu.md, "The matrix of the final su on the card"): with `--gpu` the
rows of the matrix are the card's (float) and its product is the card's `exact` one; the matrix is kept only where it is good
enough for its su (`Refinement._final_matrix_is_reliable`: a Cholesky factor, finite sums, and A_ii (A^-1)_ii below
`single.MAX_FINAL_VIF`), and is made in double on the CPU otherwise.  The fake driver of gpu_fake.py runs the kernels on the CPU (the
`exact` product in double), which checks everything around them: which matrix is made where, the guard, the way back to the CPU,
what the card holds and when it gives it back."""

import numpy as np
import pytest
from test_fork_blocks import refinement_of
from test_native_paths import state

import gpu_fake
from takanawa import blas, gpu, native_rows, single

needs_cpu_kernel = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None,
                                      reason="the C++ kernel or the BLAS's ssyrk is missing")
pytestmark = needs_cpu_kernel


@pytest.fixture(autouse=True)
def plan(monkeypatch):
    gpu.cancel_start()
    gpu.release()
    monkeypatch.delenv("TAKANAWA_GPU", raising=False)
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    yield
    gpu.enable()


@pytest.fixture
def fake(monkeypatch):
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    yield driver
    gpu_fake.close(driver)
    assert not driver.violations


def after_a_cycle_on_the_card():
    """A refinement whose first cycle was made on the card (`Refinement.run` then tells `gpu.cycle_made`), so that its final su is the
    card's to make."""
    r = refinement_of("2243923")
    state(r, True)
    gpu.cycle_made(True)
    assert gpu.PLAN.state == "gpu"
    return r


def the_final_matrix(r):
    """(the matrix, the least-squares object) of the final su of `r`, as `Refinement._build_covariance_of` makes it: the matrix that the
    guard looked at where the card made it (a matrix of fewer than 100 parameters is factorised by scitbx in place), the one that was
    made again in double otherwise."""
    from takanawa import refine
    seen = []
    original = refine.Refinement._final_matrix_is_reliable

    def watch(self, ls):
        seen.append(np.array(ls.normal_matrix_packed_u()))
        return original(self, ls)
    refine.Refinement._final_matrix_is_reliable = watch
    try:
        r._setup()
        r._set_weighting()
        r.build_covariance()
    finally:
        refine.Refinement._final_matrix_is_reliable = original
    ls = r.covariance_ls()
    return (seen[0] if ls.final_card else np.array(ls.normal_matrix_packed_u())), ls


def same_in_double(matrix, expected):
    """The matrix of the CPU's double route, to the last bits (the build of another object with another history may differ by one in
    the last digit of a few elements: the intensities kept from an earlier build)."""
    assert np.max(np.abs(matrix - expected)) <= 1e-13 * np.max(np.abs(expected))


def in_double(r):
    r._setup()
    r._set_weighting()
    r.ls.for_final_su, r.ls.final_double = True, True
    r.ls.build_up()
    r._damp_covariance(r.ls)
    return np.array(r.ls.normal_matrix_packed_u())


def test_the_matrix_of_the_final_su_is_made_on_the_card_and_is_that_of_the_cpu(fake):
    r = after_a_cycle_on_the_card()
    before = gpu.USED["rows sums"]
    matrix, ls = the_final_matrix(r)
    assert ls.final_card and gpu.USED["rows sums"] - before == 1 and ls.final_inflation is not None
    expected = in_double(refinement_of("2243923"))
    # the rows are float, the damping is the same: the matrices are the same to float's digits
    assert np.max(np.abs(matrix - expected)) < 1e-5 * np.max(np.abs(expected))
    assert gpu.PLAN.state == "gpu"


def test_the_rows_stay_on_the_card_after_the_cycles_for_the_final_su_and_are_given_back_after_it(fake):
    r = after_a_cycle_on_the_card()
    rows = r.ls.native["gpu_rows"]
    gpu.end_cycles(None)
    assert not rows.closed
    the_final_matrix(r)
    assert rows.closed


def test_a_matrix_with_a_large_inflation_is_made_again_in_double(fake, monkeypatch):
    """The guard: A_ii (A^-1)_ii of the matrix above the line (the matrix of a structure whose parameters are nearly dependent):
    the CPU makes it in double, and the su are those of the double matrix, bit for bit."""
    r = after_a_cycle_on_the_card()
    monkeypatch.setattr(single, "MAX_FINAL_VIF", 1.0001)
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and ls.final_double
    same_in_double(matrix, in_double(refinement_of("2243923")))
    assert ls.final_inflation > 1.0001


def test_a_matrix_with_no_cholesky_factor_is_made_again_in_double(fake):
    r = after_a_cycle_on_the_card()
    fake.poison = lambda sums: sums.__setitem__((0, 0), -1e30)
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and ls.final_double
    fake.poison = None
    same_in_double(matrix, in_double(refinement_of("2243923")))


@pytest.mark.parametrize("bad", [float("nan"), float("inf")])
def test_sums_of_the_card_that_are_not_finite_are_made_again_in_double(fake, bad):
    r = after_a_cycle_on_the_card()
    fake.poison = lambda sums: sums.__setitem__((0, 1), bad)
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card
    fake.poison = None
    same_in_double(matrix, in_double(refinement_of("2243923")))


def test_a_failure_of_the_card_in_the_final_su_is_one_warning_and_the_matrix_is_the_cpu_s(fake):
    from test_gpu import Say
    r = after_a_cycle_on_the_card()
    say = Say().configure(always=True)
    gpu.PLAN.state = "gpu"
    fake.fail("cuLaunchKernel", after=0, code=719)
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and len(say.warned) == 1 and "failed in the product of the final su" in say.warned[0]
    assert gpu.PLAN.state == "cpu"
    fake.failures.clear()
    same_in_double(matrix, in_double(refinement_of("2243923")))      # (the card is given up: the CPU's matrix)


def test_without_the_card_the_final_su_is_made_in_double_and_the_card_is_not_touched(monkeypatch):
    r = refinement_of("2243923")
    state(r, True)
    launched = gpu.USED["rows sums"]
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and gpu.USED["rows sums"] == launched
    same_in_double(matrix, in_double(refinement_of("2243923")))


def test_a_run_whose_cycles_did_not_use_the_card_makes_its_final_su_in_double(fake):
    """The first cycle went on in double precision (`cycle_made(False)`): the card is not used for the final su either."""
    r = refinement_of("2243923")
    state(r, True)
    gpu.cycle_made(False)
    gpu.end_cycles("the rows had to be made again in double")
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card
