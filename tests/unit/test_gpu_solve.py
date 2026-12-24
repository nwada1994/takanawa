"""The solution of the normal equations of a cycle on the card (spec D-158, docs/findings/gpu.md, "The solution on the card"): the card makes
the inverse of the matrix in single precision (the kernels of solve.cu: a block Gauss-Jordan sweep) and the host corrects the shift in
double.  The fake driver of gpu_fake.py runs the kernels on the CPU (gpu_solve_fake.py), which checks everything around them: the layout
of the matrix on the card, the order of the launches, the way the shift is corrected and when it is given up, the failures of the card
and the way back to the CPU; the real card is tried by the tests of test_gpu_real_solve below (skipped without one) and by the
comparison of whole runs on the Linux machine that has one."""

import numpy as np
import pytest
from scitbx.array_family import flex

import gpu_fake
from test_gpu_run import GPU_LINE, needs_cpu_kernel, plan, run, same_res        # noqa: F401  (`plan` is a fixture)
from takanawa import gpu, gpu_solve

pytestmark = needs_cpu_kernel
needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())


@pytest.fixture
def fake(monkeypatch):
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, solve=True))
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    monkeypatch.setattr(gpu_solve, "MIN_ORDER", 2)          # (the matrices of the tests are small)
    monkeypatch.setattr(gpu_solve, "REFERENCE_ORDER", 1)
    yield driver
    gpu_fake.close(driver)
    assert not driver.violations


def matrix(n, seed=5, condition=1e3):
    """(the packed upper triangle as a flex.double, the dense matrix, a right-hand side): a positive definite matrix of order n whose
    scaled form (a unit diagonal) has about that condition number."""
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    values = np.geomspace(1.0, condition, n)
    dense = (q * values) @ q.T
    scale = 10.0 ** rng.uniform(-1, 2, n)
    dense = dense * np.outer(scale, scale)
    dense = (dense + dense.T) / 2
    return flex.double(dense[np.triu_indices(n)]), dense, rng.standard_normal(n)


def packed_of(vector, n):
    full = np.zeros((n, n))
    full[np.triu_indices(n)] = np.array(vector.as_numpy_array())
    return np.triu(full) + np.triu(full, 1).T


def test_the_solution_and_the_inverse_of_the_card_are_the_cpu_s_to_the_precision_of_a_float(fake):
    for n in (130, 200, 333):                   # (two blocks of the sweep and a part of a third; bands of 128 rows and a part of one)
        packed, dense, rhs = matrix(n, seed=n)
        product = gpu.product(n, 256)
        factor = gpu_solve.factorise(product, packed, n)
        assert factor is not None
        step = np.array(factor.solve(flex.double(rhs)).as_numpy_array())
        assert factor.residuals[-1] <= gpu_solve.TOLERANCE and len(factor.residuals) <= 3
        expected = np.linalg.solve(dense, rhs)
        assert np.max(np.abs(step - expected)) <= 1e-6 * np.max(np.abs(expected))
        factor.fetch_inverse()
        inverse = packed_of(factor.inverse(), n)
        reference = np.linalg.inv(dense)
        scale = np.sqrt(np.outer(np.diag(reference), np.diag(reference)))
        assert np.max(np.abs(inverse - reference) / scale) <= 1e-4          # (the float matrix: 1e-4 of sqrt(ref_ii ref_jj))
        # the largest A_ii (A^-1)_ii that the guard looked at is the matrix's (to the error of the float inverse)
        assert factor.vif == pytest.approx(np.max(np.diag(dense) * np.diag(reference)), rel=1e-3)
        again = factor.inverse()
        assert np.array_equal(np.array(again.as_numpy_array()), np.array(factor.inverse().as_numpy_array()))
        assert gpu.USED["sums"] >= 0


def test_the_inverse_is_a_copy_each_time(fake):
    packed, dense, rhs = matrix(150)
    factor = gpu_solve.factorise(gpu.product(150, 256), packed, 150)
    factor.fetch_inverse()
    first = factor.inverse()
    first *= 3.0
    second = factor.inverse()
    np.testing.assert_allclose(np.array(first.as_numpy_array()), 3.0 * np.array(second.as_numpy_array()))


def test_the_matrix_of_the_card_has_the_layout_of_the_bands_of_floats_with_the_rows_padded_to_4(fake):
    n = 131
    packed, dense, rhs = matrix(n)
    product = gpu.product(n, 256)
    solver = gpu_solve.solver_of(product)
    scale = 1.0 / np.sqrt(np.diag(dense))
    solver.upload(gpu_solve.HostMatrix(packed, n), n, scale)
    import gpu_solve_fake
    _, square = gpu_solve_fake.read_matrix(product.d_pointer, n)
    expected = np.triu(dense * np.outer(scale, scale)).astype(np.float32)
    assert np.array_equal(square, expected)
    assert gpu_solve.pad4(131) == 132 and gpu_solve.pad4(132) == 132 and gpu_solve.band_offset(1, 131) == 128 * 132
    # the matrix takes the first half of the memory of D, which has 8 bytes for each of its elements
    need = 4 * (gpu_solve.band_offset(-(-n // 128) - 1, n) + gpu.TILE_ROWS * (gpu_solve.pad4(n) - 128 * (-(-n // 128) - 1)))
    assert need <= 8 * gpu.band_elements(n)


def test_a_large_triangle_is_taken_a_piece_at_a_time_and_the_answers_are_the_same(fake, monkeypatch):
    n = 333
    packed, dense, rhs = matrix(n)
    whole = gpu_solve.factorise(gpu.product(n, 256), packed, n)
    a = np.array(whole.solve(flex.double(rhs)).as_numpy_array())
    whole.fetch_inverse()
    monkeypatch.setattr(gpu_solve, "HOST_COPY_LIMIT", 1000)
    host = gpu_solve.HostMatrix(packed, n)
    assert host.whole is None
    in_pieces = gpu_solve.factorise(gpu.product(n, 256), packed, n)
    b = np.array(in_pieces.solve(flex.double(rhs)).as_numpy_array())
    in_pieces.fetch_inverse()
    assert np.array_equal(a, b)
    assert np.array_equal(np.array(whole.inverse().as_numpy_array()), np.array(in_pieces.inverse().as_numpy_array()))


def test_a_matrix_that_is_not_positive_definite_is_left_to_the_cpu(fake):
    n = 150
    packed, dense, rhs = matrix(n)
    dense[40, 40] = -1.0
    bad = flex.double(dense[np.triu_indices(n)])
    assert gpu_solve.factorise(gpu.product(n, 256), bad, n) is None
    # a matrix with a zero or negative diagonal is not sent at all
    dense[40, 40] = 0.0
    zero = flex.double(dense[np.triu_indices(n)])
    before = fake.count("cuLaunchKernel")
    assert gpu_solve.factorise(gpu.product(n, 256), zero, n) is None and fake.count("cuLaunchKernel") == before
    # and a matrix that is positive definite but not for single precision (a pivot of the sweep that is not positive)
    good, _, _ = matrix(n)
    assert gpu_solve.factorise(gpu.product(n, 256), good, n) is not None


def test_a_shift_that_does_not_converge_is_given_up(fake, monkeypatch):
    packed, dense, rhs = matrix(150)
    factor = gpu_solve.factorise(gpu.product(150, 256), packed, 150)
    monkeypatch.setattr(gpu_solve, "TOLERANCE", 1e-30)       # (a residual that cannot get that small)
    with pytest.raises(ArithmeticError, match="does not converge|is not corrected"):
        factor.solve(flex.double(rhs))
    factor = gpu_solve.factorise(gpu.product(150, 256), packed, 150)
    monkeypatch.setattr(gpu_solve, "MAX_STEPS", 0)
    monkeypatch.setattr(gpu_solve, "TOLERANCE", 1e-9)
    with pytest.raises(ArithmeticError):
        factor.solve(flex.double(rhs))


def test_a_right_hand_side_of_zero_has_no_shift(fake):
    packed, dense, rhs = matrix(150)
    factor = gpu_solve.factorise(gpu.product(150, 256), packed, 150)
    assert list(factor.solve(flex.double(150, 0.0))) == [0.0] * 150


def test_the_line_of_the_order_depends_on_the_card_and_the_cpu():
    assert gpu_solve.minimum_order(gpu.REF_GFLOPS, gpu.REF_RATE) == pytest.approx(gpu_solve.REFERENCE_ORDER)
    assert gpu_solve.minimum_order(gpu.REF_GFLOPS, None) == pytest.approx(gpu_solve.REFERENCE_ORDER)
    assert gpu_solve.minimum_order(2 * gpu.REF_GFLOPS, gpu.REF_RATE) < gpu_solve.REFERENCE_ORDER
    assert gpu_solve.minimum_order(0.5 * gpu.REF_GFLOPS, gpu.REF_RATE) > gpu_solve.REFERENCE_ORDER
    assert gpu_solve.minimum_order(gpu.REF_GFLOPS, 2 * gpu.REF_RATE) > gpu_solve.REFERENCE_ORDER           # (a faster CPU)
    assert gpu_solve.minimum_order(0.3 * gpu.REF_GFLOPS, gpu.REF_RATE) == float("inf")                    # (the card is the slower)
    # (a card of no time at all still has the launches and the copies to pay for)
    assert gpu_solve.minimum_order(1e12, gpu.REF_RATE) == pytest.approx(
        gpu_solve.REFERENCE_ORDER * (1 - gpu_solve.REFERENCE_RATIO) ** (1 / 3), rel=1e-3)


def test_below_the_line_the_cpu_solves_and_the_card_is_not_asked(fake, monkeypatch):
    monkeypatch.setattr(gpu_solve, "REFERENCE_ORDER", 400)
    monkeypatch.setattr(gpu_solve, "MIN_ORDER", 100)
    packed, dense, rhs = matrix(150)
    product = gpu.product(150, 256)
    before = fake.count("cuLaunchKernel")
    assert gpu_solve.factorise(product, packed, 150) is None and fake.count("cuLaunchKernel") == before


def test_a_card_without_the_kernels_leaves_the_solution_to_the_cpu(monkeypatch):
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, solve=False))
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    monkeypatch.setattr(gpu_solve, "MIN_ORDER", 2)
    monkeypatch.setattr(gpu_solve, "REFERENCE_ORDER", 1)
    packed, dense, rhs = matrix(150)
    product = gpu.product(150, 256)
    assert product.device.solve_kernels is None
    assert gpu_solve.factorise(product, packed, 150) is None
    gpu_fake.close(driver)


def test_no_memory_on_the_card_for_the_solution_leaves_the_cycles_to_the_cpu_and_the_card_goes_on(fake):
    """The memory of the solution (the blocks X and W, the vectors) is asked for when the first cycle is solved; where the card has no more
    of it the CPU solves (without a word: the card makes the sums all the same) and the card is not asked again."""
    packed, dense, rhs = matrix(150)
    product = gpu.product(150, 256)
    fake.fail("cuMemAlloc_v2", after=0, code=2)
    class Stub:
        def normal_matrix_packed_u(self):
            return packed
        def opposite_of_gradient(self):
            return flex.double(rhs)
    assert gpu_solve.on_card(Stub(), product, 150) is None
    assert product.no_solver and gpu.PLAN.state != "cpu" and gpu._device is not None
    allocated = fake.count("cuMemAlloc_v2")
    assert gpu_solve.on_card(Stub(), product, 150) is None and fake.count("cuMemAlloc_v2") == allocated      # (not asked again)


def test_a_failure_of_the_card_in_the_solution_gives_the_run_to_the_cpu_with_one_warning(fake):
    packed, dense, rhs = matrix(150)
    warned = []
    gpu.configure(True, True, warn=warned.append)
    gpu.PLAN.sums = 3
    product = gpu.product(150, 256)

    class Stub:
        def normal_matrix_packed_u(self):
            return packed

        def opposite_of_gradient(self):
            return flex.double(rhs)
    fake.fail("cuLaunchKernel", after=2, code=719, sticky=True)
    fake.leaks = True                       # (nothing is freed under a broken context: that is the card's)
    assert gpu_solve.on_card(Stub(), product, 150) is None
    assert gpu.PLAN.state == "cpu" and gpu._device is None
    assert len(warned) == 1 and warned[0].startswith("--gpu: the GPU failed in the solution of cycle 3 (") and warned[0].endswith(
        "); the CPU does the rest of the work")


@pytest.mark.parametrize("call, after", [("cuMemAlloc_v2", 3), ("cuMemHostAlloc", 1), ("cuMemcpyHtoDAsync_v2", 2), ("cuMemcpyDtoHAsync_v2", 0),
                                         ("cuLaunchKernel", 0), ("cuLaunchKernel", 12), ("cuLaunchKernel", 20), ("cuMemsetD32Async", 0), ("cuEventCreate", 1)])
def test_a_card_that_fails_in_any_call_of_the_solution_gives_the_cycle_to_the_cpu_and_the_run_with_it(fake, call, after):
    """An allocation, a copy, a launch, a memset or an event that fails (an error other than the lack of memory): the CPU solves, the
    card is given up with one warning, nothing is left on it."""
    packed, dense, rhs = matrix(300)
    warned = []
    gpu.configure(True, True, warn=warned.append)
    product = gpu.product(300, 256)

    class Stub:
        def normal_matrix_packed_u(self):
            return packed

        def opposite_of_gradient(self):
            return flex.double(rhs)
    fake.fail(call, after=after, code=719)
    fake.leaks = True
    assert gpu_solve.on_card(Stub(), product, 300) is None
    assert gpu.PLAN.state == "cpu" and gpu._device is None
    assert len(warned) == 1 and warned[0].startswith("--gpu: the GPU failed in the solution of cycle") and "CUDA_ERROR_LAUNCH_FAILED" in warned[0]


def test_a_card_that_does_not_answer_in_time_gives_the_cycle_to_the_cpu(fake, monkeypatch):
    packed, dense, rhs = matrix(300)
    warned = []
    gpu.configure(True, True, warn=warned.append)
    product = gpu.product(300, 256)

    class Stub:
        def normal_matrix_packed_u(self):
            return packed

        def opposite_of_gradient(self):
            return flex.double(rhs)
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.05)
    fake.stuck("cuStreamQuery")
    fake.leaks = True
    assert gpu_solve.on_card(Stub(), product, 300) is None
    assert gpu.PLAN.state == "cpu" and len(warned) == 1 and "did not finish" in warned[0]


def stub_of(packed, rhs):
    """What `on_card` asks of the least squares: the packed matrix and the right-hand side."""
    class Stub:
        def normal_matrix_packed_u(self):
            return packed

        def opposite_of_gradient(self):
            return flex.double(rhs)
    return Stub()


def downloads_before_the_inverse(fake, packed, rhs, n):
    """The calls of cuMemcpyDtoHAsync_v2 that a cycle makes before the inverse is brought back (the flag of the sweep, the products of the
    shift), found by making one cycle that goes well and taking from its calls those of the bands."""
    product = gpu.product(n, 256)
    before = fake.count("cuMemcpyDtoHAsync_v2")
    assert gpu_solve.on_card(stub_of(packed, rhs), product, n) is not None
    return fake.count("cuMemcpyDtoHAsync_v2") - before - (-(-n // gpu.TILE_ROWS))


@pytest.mark.parametrize("band", [0, 1, 2])
def test_a_card_that_fails_in_the_bands_of_the_inverse_gives_the_cycle_to_the_cpu_and_the_run_with_it(fake, band):
    """The inverse comes back inside the `try` of the cycle (it was fetched later, by the table of the cycle, and a failure there stopped the
    run with a GpuError): the first band, a band in the middle and the last one (p = 300: three bands of 128 rows)."""
    n = 300
    packed, dense, rhs = matrix(n)
    before_the_bands = downloads_before_the_inverse(fake, packed, rhs, n)
    kept = np.array(packed.as_numpy_array())
    warned = []
    gpu.configure(True, True, warn=warned.append)
    gpu.PLAN.sums = 4
    fake.fail("cuMemcpyDtoHAsync_v2", after=before_the_bands + band, code=719)
    assert gpu_solve.on_card(stub_of(packed, rhs), gpu.product(n, 256), n) is None
    assert gpu.PLAN.state == "cpu" and gpu._device is None and fake.bytes_held() == 0
    assert len(warned) == 1 and warned[0].startswith("--gpu: the GPU failed in the solution of cycle 4 (") and "CUDA_ERROR_LAUNCH_FAILED" in warned[0]
    assert np.array_equal(np.array(packed.as_numpy_array()), kept)              # (the matrix is as it was: the CPU solves it)


def test_a_card_that_does_not_answer_while_the_inverse_comes_back_gives_the_cycle_to_the_cpu(fake, monkeypatch):
    n = 300
    packed, dense, rhs = matrix(n)
    warned = []
    gpu.configure(True, True, warn=warned.append)
    product = gpu.product(n, 256)
    original = gpu_solve.Solver.download

    def stuck_download(self, *arguments):
        fake.stuck("cuEventQuery")              # (the card has answered all the way to here: the bands do not come)
        return original(self, *arguments)
    monkeypatch.setattr(gpu_solve.Solver, "download", stuck_download)
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.05)
    fake.leaks = True
    assert gpu_solve.on_card(stub_of(packed, rhs), product, n) is None
    assert gpu.PLAN.state == "cpu" and len(warned) == 1 and "did not finish" in warned[0]


def test_an_inverse_whose_diagonal_is_far_from_that_of_the_matrix_is_left_to_the_cpu_without_a_word(fake, monkeypatch):
    """The residual of the shift sees only the directions of the right-hand side: the largest A_ii (A^-1)_ii of the inverse that came back
    is looked at, and a matrix above the line goes to the CPU (DEBUG), the card is not given up and the next cycle asks it again."""
    n = 150
    packed, dense, rhs = matrix(n, condition=1e3)
    warned = []
    gpu.configure(True, True, warn=warned.append)
    product = gpu.product(n, 256)
    largest = float(np.max(np.diag(dense) * np.diag(np.linalg.inv(dense))))
    assert 10.0 < largest < gpu_solve.MAX_VIF
    monkeypatch.setattr(gpu_solve, "MAX_VIF", 0.9 * largest)
    assert gpu_solve.on_card(stub_of(packed, rhs), product, n) is None
    assert not warned and gpu.PLAN.state != "cpu" and gpu._device is not None
    monkeypatch.setattr(gpu_solve, "MAX_VIF", 1.1 * largest)
    factor, shift = gpu_solve.on_card(stub_of(packed, rhs), product, n)
    assert factor.vif == pytest.approx(largest, rel=1e-3) and not warned
    assert factor.inverse().size() == n * (n + 1) // 2


@pytest.mark.parametrize("damage", ["nan", "negative", "zero"])
def test_an_inverse_with_a_diagonal_that_is_not_finite_or_not_positive_is_left_to_the_cpu_without_a_word(fake, monkeypatch, damage):
    n = 150
    packed, dense, rhs = matrix(n)
    warned = []
    gpu.configure(True, True, warn=warned.append)
    original = gpu_solve.Solver.download

    def damaged(self, *arguments):
        inverse = original(self, *arguments)
        inverse[gpu_solve._start(70, n)] = {"nan": float("nan"), "negative": -1.0, "zero": 0.0}[damage]      # (the diagonal element 70)
        return inverse
    monkeypatch.setattr(gpu_solve.Solver, "download", damaged)
    assert gpu_solve.on_card(stub_of(packed, rhs), gpu.product(n, 256), n) is None
    assert not warned and gpu.PLAN.state != "cpu" and gpu._device is not None


def test_the_inverse_is_not_asked_for_before_it_is_brought(fake):
    packed, dense, rhs = matrix(150)
    factor = gpu_solve.factorise(gpu.product(150, 256), packed, 150)
    with pytest.raises(RuntimeError, match="not brought"):
        factor.inverse()


def test_the_solver_is_given_back_with_the_rows_and_made_again_when_it_is_asked_for(fake):
    packed, dense, rhs = matrix(150)
    product = gpu.product(150, 256)
    assert gpu_solve.factorise(product, packed, 150) is not None
    held = fake.bytes_held()
    solver = product.solver
    gpu.release_rows()
    assert solver.closed and product.solver is None and fake.bytes_held() < held
    assert gpu_solve.factorise(product, packed, 150) is not None and product.solver is not solver
    gpu.release()
    assert fake.bytes_held() == 0


# -- whole runs

@needs_cpu_kernel
def test_a_run_whose_cycles_are_solved_on_the_card_is_the_same_refinement(tmp_path, monkeypatch, fake):
    base = run(tmp_path / "plain")
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    before = fake.count("cuLaunchKernel")
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and "** Warning: --gpu" not in lst and "** Warning: --gpu" not in screen
    assert len(GPU_LINE.findall(lst)) == 1 and "GPU: not used" not in lst
    assert fake.count("cuLaunchKernel") - before >= 10 * 4 * 1 and gpu.USED["sums"] >= 10
    # the sweep of every cycle (the matrix of 67 parameters: one block of the sweep), and the shift of every cycle
    assert fake.solve_launches["tk_sweep_update"] >= 10 and fake.solve_launches["tk_symv_rows"] >= 10
    assert len(res.splitlines()) == len(base[3].splitlines())
    # the numbers of the cycles' tables are those of the CPU's to the digits that are printed, but for a few in the last one
    import re
    number = re.compile(r"-?\d+\.\d+")
    cycles = [(a, b) for a, b in zip(lst.splitlines(), base[2].splitlines()) if "shift/su" in a or "Mean shift/esd" in a or "Max. shift" in a]
    assert cycles
    for mine, theirs in cycles:
        np.testing.assert_allclose([float(x) for x in number.findall(mine)], [float(x) for x in number.findall(theirs)], rtol=0, atol=2e-3)


@needs_cpu_kernel
def test_a_run_whose_card_fails_in_the_solution_goes_on_with_the_cpu(tmp_path, monkeypatch, fake):
    base = run(tmp_path / "plain")
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    fake.fail("cuLaunchKernel", after=60, code=719, sticky=True)
    fake.leaks = True
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0
    assert screen.count("--gpu: the GPU failed in the") == 1 and lst.count("--gpu: the GPU failed in the") == 1
    assert same_res(res, base[3]) or len(res.splitlines()) == len(base[3].splitlines())


@needs_cpu_kernel
def test_a_run_whose_card_fails_while_the_inverse_comes_back_goes_on_with_the_cpu(tmp_path, monkeypatch, fake):
    """The command line's way: the card fails in the third cycle in the copy of the inverse (the cycle's table asks for it as soon as the
    cycle is solved): one warning on the screen and in the .lst, the run ends as it does without the card (code 0, no `GpuError` line)."""
    base = run(tmp_path / "plain")
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    original = gpu_solve.Solver.download
    asked = []

    def download(self, n, scale):
        asked.append(n)
        if len(asked) == 3:
            fake.fail("cuMemcpyDtoHAsync_v2", after=0, code=719)
        return original(self, n, scale)
    monkeypatch.setattr(gpu_solve.Solver, "download", download)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and "GpuError" not in screen and "GpuError" not in lst
    assert len(asked) == 3                                                       # (the card was not asked for another inverse)
    assert screen.count("--gpu: the GPU failed in the solution of cycle") == 1 and lst.count("--gpu: the GPU failed in the solution of cycle") == 1
    assert len(res.splitlines()) == len(base[3].splitlines())
    assert lst.count("shift/su") == base[2].count("shift/su")                   # (the cycles are all done)
    statistics = lambda text: [line for line in text.splitlines() if " R1 = " in line or " wR2 = " in line]       # noqa: E731
    assert statistics(lst) and statistics(lst) == statistics(base[2])           # (the same refinement: the R factors of the CPU's run)


# -- the real card

@needs_gpu
def test_the_real_card_solves_a_matrix_to_the_precision_of_a_float(monkeypatch):
    gpu.release()
    monkeypatch.setattr(gpu_solve, "MIN_ORDER", 2)
    monkeypatch.setattr(gpu_solve, "REFERENCE_ORDER", 1)
    for n in (130, 777, 1500):
        packed, dense, rhs = matrix(n, seed=n, condition=1e3)
        product = gpu.product(n, 256)
        if getattr(product.device, "solve_kernels", None) is None:
            pytest.skip("the card does not take the kernels of the solution")
        factor = gpu_solve.factorise(product, packed, n)
        assert factor is not None
        step = np.array(factor.solve(flex.double(rhs)).as_numpy_array())
        expected = np.linalg.solve(dense, rhs)
        assert np.max(np.abs(step - expected)) <= 1e-6 * np.max(np.abs(expected))
        factor.fetch_inverse()
        inverse = packed_of(factor.inverse(), n)
        reference = np.linalg.inv(dense)
        scale = np.sqrt(np.outer(np.diag(reference), np.diag(reference)))
        assert np.max(np.abs(inverse - reference) / scale) <= 3e-4
        # the same bits the second time (nothing is atomic, the order of every sum is fixed)
        again = gpu_solve.factorise(product, packed, n)
        again.fetch_inverse()
        assert np.array_equal(np.array(again.inverse().as_numpy_array()), np.array(factor.inverse().as_numpy_array()))
    gpu.release()
