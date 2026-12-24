"""The matrix of the final su on the card (spec D-158, docs/findings/gpu.md, "The matrix of the final su on the card"): with `--gpu` the
rows of the matrix are the card's (float) and its product is the card's `exact` one; the matrix is kept only where it is good
enough for its su (`Refinement._final_matrix_is_reliable`: a Cholesky factor, finite sums, and D_i (A^-1)_ii below
`single.MAX_FINAL_VIF`, D_i the larger of A_ii and the diagonal before the scale factor was taken out), and is made in double on the CPU
otherwise.  The fake driver of gpu_fake.py runs the kernels on the CPU (the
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
    other = refinement_of("2243923")
    expected = in_double(other)
    # the rows are float, the damping is the same: the matrices are the same to float's digits
    assert np.max(np.abs(matrix - expected)) < 1e-5 * np.max(np.abs(expected))
    assert gpu.PLAN.state == "gpu"
    # the diagonal before the scale factor was taken out (what the guard looks at too), the card's and the CPU's
    assert ls.final_noise.shape == other.ls.final_noise.shape == (r.reparametrisation.n_independents,)
    assert np.max(np.abs(ls.final_noise - other.ls.final_noise)) < 1e-5 * np.max(other.ls.final_noise)
    assert np.all(ls.final_noise > 0)


def test_what_the_build_of_the_matrix_leaves_on_the_least_squares_object_is_double_s_not_the_card_s(fake, monkeypatch):
    """The rows of the card are float, and so are the numbers of the reflections that it makes with them (Fc^2, the weights).  The
    elimination of the scale factor takes them (it subtracts sums of the same numbers that the matrix is made of: a column that is nearly
    parallel to the scale factor's keeps 1e-4 of itself, and numbers that are not those of the sums turn a relative difference of 1e-9
    into one of 1e-5 in what is left), and the .lst goes on after the su with the reflections that disagree, the analysis of variance and
    the absolute structure, which take them from `ls.fc_sq` and `ls.weights`: these are those of the CPU's matrix (the same model, the
    same scale) to the rounding of the intensities, and so are the sums of the residuals that follow from them."""
    from takanawa import native_rows as rows
    seen = []
    real = rows.reduced_equations

    def look(ls):
        if ls.final_card:
            seen.append((np.array(ls.fc_sq.data()), np.array(ls.weights)))
        return real(ls)
    monkeypatch.setattr(rows, "reduced_equations", look)
    r = after_a_cycle_on_the_card()
    matrix, ls = the_final_matrix(r)
    assert ls.final_card and len(seen) == 1
    other = refinement_of("2243923")
    in_double(other)
    expected = other.ls
    for name in ("fc_sq", "weights"):
        card, cpu = (np.array(getattr(o, name).data() if name == "fc_sq" else getattr(o, name)) for o in (ls, expected))
        assert np.max(np.abs(card - cpu)) <= 1e-12 * np.max(np.abs(cpu)), name
    for name in ("scale_factor", "sum_w_yo_sq", "objective", "chi_sq", "goof"):
        assert getattr(ls, name)() == pytest.approx(getattr(expected, name)(), rel=1e-12), name
    assert ls.objective_data_only == pytest.approx(expected.objective_data_only, rel=1e-12)
    # what the elimination took are the card's numbers (float, as the sums were made of), not those of the object after it
    float_fc, float_weights = seen[0]
    assert np.max(np.abs(float_fc - np.array(expected.fc_sq.data()))) > 1e-9 * np.max(float_fc)
    assert np.max(np.abs(float_weights - np.array(expected.weights))) > 1e-9 * np.max(float_weights)
    assert "double_numbers" not in ls.native


def test_the_rows_stay_on_the_card_after_the_cycles_for_the_final_su_and_are_given_back_after_it(fake):
    r = after_a_cycle_on_the_card()
    rows = r.ls.native["gpu_rows"]
    gpu.end_cycles(None)
    assert not rows.closed
    the_final_matrix(r)
    assert rows.closed


def test_the_rows_are_given_back_where_the_cpu_makes_the_matrix_too(fake, monkeypatch):
    """The rows were kept after the last cycle for the matrix of the final su, and the CPU's matrix (where the card cannot make it: the
    matrix after linear constraints, sums that are not finite, rows that are float noise) is the last use of them as well: they are not
    kept to the end of the run."""
    r = after_a_cycle_on_the_card()
    rows = r.ls.native["gpu_rows"]
    gpu.end_cycles(None)
    assert not rows.closed
    in_double(r)                    # (the matrix that `_build_covariance_of` makes for the final su after linear constraints: final_double)
    assert rows.closed
    r = after_a_cycle_on_the_card()
    rows = r.ls.native["gpu_rows"]
    fake.poison = lambda sums: sums.__setitem__((0, 1), float("nan"))
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and rows.closed
    fake.poison = None


def test_an_error_in_the_build_of_the_matrix_does_not_leave_the_scale_of_its_weights(fake, monkeypatch):
    """`final_scale` (the scale that a second build of the matrix takes) is forgotten whatever happens in the builds."""
    from takanawa import refine
    r = after_a_cycle_on_the_card()
    r._setup()
    r._set_weighting()

    def broken(self, ls):
        assert ls.final_scale is not None           # (the build kept it for a second one)
        raise RuntimeError("the guard failed")
    monkeypatch.setattr(refine.Refinement, "_final_matrix_is_reliable", broken)
    with pytest.raises(RuntimeError, match="the guard failed"):
        r._build_covariance_of(r.ls)
    assert r.ls.final_scale is None


def test_a_matrix_with_a_large_inflation_is_made_again_in_double(fake, monkeypatch):
    """The guard: A_ii (A^-1)_ii of the matrix above the line (the matrix of a structure whose parameters are nearly dependent):
    the CPU makes it in double, and the su are those of the double matrix, bit for bit."""
    r = after_a_cycle_on_the_card()
    monkeypatch.setattr(single, "MAX_FINAL_VIF", 1.0001)
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and ls.final_double
    same_in_double(matrix, in_double(refinement_of("2243923")))
    assert ls.final_inflation > 1.0001


class PackedMatrix:
    """The least-squares object of a matrix of the final su that is given (`Refinement._final_matrix_is_reliable` asks it for the packed
    matrix, the packed covariance matrix (the inverse over `sum_w_yo_sq`) and the diagonal before the scale factor was taken out)."""

    def __init__(self, matrix, noise, norm=2.0):
        from scitbx.array_family import flex
        order = len(matrix)
        self.matrix = flex.double(np.concatenate([matrix[i, i:] for i in range(order)]))
        inverse = np.linalg.inv(matrix) / norm
        self.inverse = flex.double(np.concatenate([inverse[i, i:] for i in range(order)]))
        self.final_noise, self.norm, self.final_inflation = noise, norm, None

    def normal_matrix_packed_u(self):
        return self.matrix

    def covariance_matrix(self, normalised_by_goof=True):
        assert not normalised_by_goof
        return self.inverse

    def sum_w_yo_sq(self):
        return self.norm


def parallel_columns(order, spread, seed=7, reflections=6000):
    """(the matrix with the scale factor taken out, the diagonal before that) of `order` columns of random numbers, two of which are
    the column of the scale factor (Fc^2) plus a noise of `spread` of it that they share (the occupancies of all the atoms tied to a
    free variable, say: the elimination leaves them 1e-3 of their diagonal or less, and a correlation of 0.998 with each other)."""
    rng = np.random.default_rng(seed)
    scale = rng.uniform(0.5, 2.0, reflections)
    columns = rng.standard_normal((reflections, order)) * rng.uniform(0.5, 2.0, (reflections, 1))
    shared = rng.standard_normal(reflections)
    for j, sign in ((0, 1), (1, -1)):
        columns[:, j] = scale + spread * (shared + sign * 0.05 * rng.standard_normal(reflections))
    sums = columns.T @ columns
    cross = columns.T @ scale
    return sums - np.outer(cross, cross) / (scale @ scale), np.diag(sums).copy()


@pytest.mark.parametrize("order", [30, 150])       # (below lapack.MIN_ORDER the guard factorises a copy with numpy)
def test_the_guard_looks_at_the_diagonal_before_the_scale_factor_was_taken_out(order, monkeypatch):
    """Two columns that are parallel to the scale factor's and correlated with each other: the elimination leaves them 5e-4 of their
    diagonal, and A_ii (A^-1)_ii of what is left is only about 200 (below the line), but the card's error is that of the diagonal before
    it (about 8e-9 sqrt(d_i d_j)), 2000 times that of what is left: D_i (A^-1)_ii is 4e5.  The matrix goes back to the CPU; the guard
    that looked at the matrix alone (`final_noise` None) kept it."""
    r = refinement_of("2243923")
    matrix, before = parallel_columns(order, 0.03)
    inflation = np.max(np.diag(matrix) * np.diag(np.linalg.inv(matrix)))
    assert inflation < 0.3 * single.MAX_FINAL_VIF
    assert np.max(before[:2] / np.diag(matrix)[:2]) > 1e3
    assert r._final_matrix_is_reliable(PackedMatrix(matrix, None))          # (as the guard was: kept)
    ls = PackedMatrix(matrix, before / (1 + r.damping / 1000))              # (made before DAMP was added to the diagonal)
    assert not r._final_matrix_is_reliable(ls)
    assert ls.final_inflation > 100 * single.MAX_FINAL_VIF
    # a matrix that lost nothing to the elimination has the same value as before: the diagonal before is the one that is looked at where it is larger
    well = np.diag(np.random.default_rng(3).uniform(1.0, 4.0, order)) + 0.1
    plain = PackedMatrix(well, None)
    assert r._final_matrix_is_reliable(plain)
    kept = PackedMatrix(well, np.diag(well) / (1 + r.damping / 1000))
    assert r._final_matrix_is_reliable(kept) and kept.final_inflation == pytest.approx(plain.final_inflation, rel=1e-9)


def test_a_matrix_whose_diagonal_before_the_scale_factor_is_large_is_made_again_in_double(fake, monkeypatch):
    """The same through `_build_covariance_of`: the sums of the card say a diagonal before the elimination that is 1e5 times that of
    the matrix after it for a column, and the matrix is made again in double (bit for bit that of the CPU)."""
    r = after_a_cycle_on_the_card()
    real = native_rows.reduced_equations

    def swollen(ls):
        packed, rhs = real(ls)
        if ls.final_card:
            ls.final_noise = ls.final_noise.copy()
            ls.final_noise[3] *= 1e5 * single.MAX_FINAL_VIF
        return packed, rhs
    monkeypatch.setattr(native_rows, "reduced_equations", swollen)
    matrix, ls = the_final_matrix(r)
    assert not ls.final_card and ls.final_double
    same_in_double(matrix, in_double(refinement_of("2243923")))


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


# ---- the kernels on a real card (skipped where there is none)

needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())


def correlated(n, p, noise=1e-3, seed=3):
    """n x p float32 rows with a pair of columns that differ by `noise` and a column that is the sum of two others plus noise."""
    rng = np.random.default_rng(seed)
    rows = rng.standard_normal((n, p))
    rows[:, 1] = rows[:, 0] + noise * rng.standard_normal(n)
    rows[:, -1] = rows[:, 2] + rows[:, 3] + noise * rng.standard_normal(n)
    return rows.astype(np.float32)


def product_on_the_card(rows, exact):
    """The packed upper triangle of the product of `rows` and the product made in double on the CPU, in the same packed form."""
    n, p = rows.shape
    made = gpu.product(p, n)
    slot = made.take()
    slot.host[:n] = rows
    made.start()
    made.add(slot, n, exact=exact)
    packed = np.empty(p * (p + 1) // 2)
    made.finish(packed)
    reference = rows.astype(float).T @ rows.astype(float)
    return packed, np.concatenate([reference[i, i:] for i in range(p)])


@needs_gpu
@pytest.mark.parametrize("p", [64, 300, 515])
def test_the_exact_product_is_the_cycles_product_with_a_much_smaller_error_in_bands_of_d(p):
    """D is the upper triangle in bands of 128 rows (a p that is not a multiple of 128 has a last band that is short); the packed sum
    is the product of the rows (the elements that matter: every i <= j), and the kernel of the final su has a rounding error 10 times
    smaller than the cycles' (chains of 4 rows whose sums are added by TwoSum, against chains of 256 rows in a float total)."""
    rows = correlated(2048, p)
    cycle, reference = product_on_the_card(rows, False)
    exact, _ = product_on_the_card(rows, True)
    rows_of = np.concatenate([np.full(p - i, i) for i in range(p)])
    cols_of = np.concatenate([np.arange(i, p) for i in range(p)])
    scale = np.sqrt(np.abs(reference[np.concatenate([[0], np.cumsum(np.arange(p, 1, -1))])]))      # the diagonal
    norm = scale[rows_of] * scale[cols_of]
    error_cycle = np.max(np.abs(cycle - reference) / norm)
    error_exact = np.max(np.abs(exact - reference) / norm)
    assert error_cycle < 1e-6 and error_exact < 3e-8 and error_exact < error_cycle / 5
    again, _ = product_on_the_card(rows, True)
    assert again.tobytes() == exact.tobytes()               # (the same bits from run to run)
    gpu.release()


@needs_gpu
def test_a_block_made_in_double_is_added_to_the_bands_a_band_at_a_time():
    p = 300
    rows = correlated(256, p)
    made = gpu.product(p, 256)
    slot = made.take()
    double = np.random.default_rng(5).standard_normal((p, p))
    upper = np.concatenate([double[i, i:] for i in range(p)])
    results = []
    for add in (False, True):
        slot.host[:256] = rows
        made.start()
        made.add(slot, 256, exact=True)
        if add:
            made.add_double(double)
        packed = np.empty(p * (p + 1) // 2)
        made.finish(packed)
        results.append(packed)
    assert np.max(np.abs(results[1] - results[0] - upper)) < 1e-12 * np.max(np.abs(results[1]))
    gpu.release()
