"""`takanawa --gpu` as a whole (job.run, the .lst and the screen; spec D-156, docs/findings/gpu.md), on a structure of the COD with
the fake driver of gpu_fake.py (the real card is tried by the tests of test_gpu.py and by the comparison with shelxl on the Linux
machine that has one).  What is checked: without `--gpu` nothing of the GPU is in the output and the driver is not looked at;
with it, the lines that the .lst and the screen get in each case, the same refinement in every case, and the exit code."""

import io
import os
import re
from pathlib import Path

import numpy as np
import pytest

import gpu_fake
from takanawa import blas, gpu, job, native_rows
from takanawa.dev import cifref

COD = Path(__file__).parents[1] / "data" / "cod"
needs_cpu_kernel = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None,
                                      reason="the C++ kernel or the BLAS's ssyrk is missing")
GPU_LINE = re.compile(r"^ GPU: ", re.M)
VARYING = re.compile(r"started at|finished at|elapsed time|Memory required|Maximum memory|created by|^ \+  x  |Running +\d+ threads|"
                     r"Command line parameters|CPU|Time|Seconds|time|seconds|Total|^ +\d+\.\d\d: ", re.I)
CLOCK = re.compile(r"at \d\d:\d\d:\d\d")           # (the time of a cycle, on the screen: the rest of its line is compared)


@pytest.fixture(autouse=True)
def plan(monkeypatch):
    gpu.cancel_start()          # (a thread that opens the card, left by a test that ran a refinement without job.run)
    gpu.release()
    monkeypatch.delenv("TAKANAWA_GPU", raising=False)
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    yield
    gpu.enable()


def inputs(folder, name="2243923", edit=None):
    """x.ins and x.hkl of a COD structure in `folder`; `edit` changes the text of the .ins."""
    deposit = cifref.read_deposit(COD / (name + ".cif"))
    ins = deposit.res_text if edit is None else edit(deposit.res_text)
    (folder / "x.ins").write_text(ins, encoding="latin-1")
    (folder / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
    return folder / "x"


def run(folder, flags=None, threads=2, edit=None):
    """(exit code, screen, .lst, .res) of a run in a folder of its own."""
    folder.mkdir(parents=True, exist_ok=True)
    inputs(folder, edit=edit)
    stream = io.StringIO()
    here = os.getcwd()
    os.chdir(folder)            # (the command line of the .lst has the name: x, not the name of the folder of a test)
    try:
        code = job.run("x", threads=threads, stream=stream, flags=flags)
    finally:
        os.chdir(here)
    return code, stream.getvalue(), (folder / "x.lst").read_text(encoding="latin-1"), (folder / "x.res").read_text(encoding="latin-1")


def same_res(a, b):
    """Two .res files that are the same but for the time of the TITL line."""
    clock = re.compile(r" at \d\d:\d\d:\d\d on \d\d-\w\w\w-\d{4}")
    return [clock.sub("", line) for line in a.splitlines()] == [clock.sub("", line) for line in b.splitlines()]


def steady(text):
    """The lines of a listing or a screen that are the same from run to run (no time, no memory, no command line); a line with the
    time of a cycle (the screen's 'Mean shift/esd') without the time."""
    return [CLOCK.sub("at", line) for line in text.splitlines() if line.strip() and not VARYING.search(line)]


def test_without_gpu_nothing_of_it_is_in_the_output_and_the_driver_is_not_looked_at(tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the GPU was looked at")
    for name in ("library", "driver", "device", "product", "begin"):
        monkeypatch.setattr(gpu, name, refuse)
    monkeypatch.setattr(gpu, "_thread", None)       # (a test before this one in the process may have left its thread, ended)
    code, screen, lst, res = run(tmp_path)
    assert code == 0
    assert "GPU" not in screen and "gpu" not in screen and not GPU_LINE.search(lst) and "--gpu" not in lst
    assert gpu._thread is None


def test_where_there_is_no_driver_it_is_one_warning_on_the_screen_and_in_the_lst_and_the_same_refinement(tmp_path, monkeypatch):
    base = run(tmp_path / "plain")
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(gpu, "_open_library", lambda: (_ for _ in ()).throw(OSError("the NVIDIA driver (libcuda.so.1) is not installed")))
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == base[0] == 0
    warning = " ** Warning: --gpu: no GPU used (the NVIDIA driver (libcuda.so.1) is not installed); the CPU does the work **"
    assert screen.count(warning) == 1 and lst.count(warning) == 1
    assert " Command line parameters: x -a50000 -b3000 -c624 -g0 -m0 -t2 --gpu" in lst.splitlines()
    assert same_res(res, base[3])
    assert [l for l in steady(lst) if "--gpu" not in l] == steady(base[2])
    assert [l for l in steady(screen) if "--gpu" not in l] == steady(base[1])
    # the warning stands above the first cycle of the .lst, and before the first cycle on the screen
    assert lst.index(warning) < lst.index(" Least-squares cycle   1")
    assert screen.index(warning) < screen.index("before cycle   1")


def test_on_a_mac_it_is_the_same_as_no_gpu_with_its_reason(tmp_path, monkeypatch):
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(gpu, "_open_library", lambda: (_ for _ in ()).throw(OSError("macOS has no CUDA driver")))
    code, screen, lst, res = run(tmp_path, flags={"gpu": True})
    assert code == 0 and "no GPU used (macOS has no CUDA driver)" in screen and "no GPU used (macOS has no CUDA driver)" in lst


@needs_cpu_kernel
def test_a_small_structure_is_left_to_the_cpu_with_one_line_in_the_lst_only(tmp_path, monkeypatch):
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and same_res(res, base[3])
    assert lst.count(" GPU: not used, the CPU is faster for a structure of this size") == 1
    assert "GPU" not in screen.replace("--gpu", "")
    assert fake.count("cuLaunchKernel") == 0 and fake.bytes_held() == 0
    assert lst.index(" GPU: not used") < lst.index(" Least-squares cycle   1")
    # a paragraph of its own: a blank line before it and a blank line after it, which is one of the two blank lines that the heading
    # after it has (the blank lines between the two lines that shelxl writes next to each other are as many as shelxl's, 2, which the
    # format check counts)
    lines = lst.splitlines()
    i = next(n for n, line in enumerate(lines) if line.startswith(" GPU: not used"))
    assert lines[i - 1] == "" and lines[i - 2].strip() != "" and lines[i + 1] == "" and lines[i + 2].startswith(" Least-squares cycle   1")
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_a_structure_that_is_big_enough_is_on_the_card_and_the_lst_says_which(tmp_path, monkeypatch):
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver([gpu_fake.card("NVIDIA GeForce Fake 9")]))
    monkeypatch.setattr(gpu, "SMALL", 1.0)                  # (a structure of 67 parameters is as big as it needs to be)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0
    assert lst.count(" GPU: NVIDIA GeForce Fake 9 (product of the normal equations)") == 1
    assert "NVIDIA GeForce Fake 9" not in screen
    assert fake.launched >= 10 and gpu.USED["sums"] >= 10
    assert "** Warning: --gpu" not in lst and "** Warning: --gpu" not in screen
    # the same refinement: the fake card makes the product in float, as the CPU does, but not with the same additions, so the
    # numbers of the .res are those of the CPU's to a small difference (a few units of the last digit that is printed)
    assert len(res.splitlines()) == len(base[3].splitlines())
    clock = re.compile(r" at \d\d:\d\d:\d\d on \d\d-\w\w\w-\d{4}")
    number = re.compile(r"-?\d+\.\d+")
    for mine, theirs in zip(res.splitlines(), base[3].splitlines()):
        mine, theirs = clock.sub("", mine), clock.sub("", theirs)
        assert number.sub("#", mine) == number.sub("#", theirs)
        np.testing.assert_allclose([float(x) for x in number.findall(mine)], [float(x) for x in number.findall(theirs)],
                                   rtol=0, atol=2e-4)
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_the_rows_on_the_card_are_the_same_refinement_and_the_lst_says_the_card_was_used(tmp_path, monkeypatch):
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    before = gpu.USED["rows sums"]
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and gpu.USED["rows sums"] - before >= 10
    assert lst.count(" GPU: NVIDIA Fake 1 (product of the normal equations)") == 1 and "GPU: not used" not in lst
    assert "** Warning: --gpu" not in lst and "** Warning: --gpu" not in screen
    assert len(res.splitlines()) == len(base[3].splitlines())
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_a_first_cycle_that_goes_on_in_double_precision_is_not_said_to_have_used_the_card(tmp_path, monkeypatch):
    """The rows of the first cycle are found to have lost a column (single.LostColumn): the run goes on in double precision, the card
    made no sum, and the .lst says that it was not used (it did not say that it was before the first sum was made)."""
    from takanawa import single
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)

    def lost(make_rows, n, p, float_rows=None):
        raise single.LostColumn("a column of the float rows is lost (the test)")
    monkeypatch.setattr(native_rows, "check_rows", lost)
    before = {key: gpu.USED[key] for key in ("sums", "rows sums")}
    code, screen, lst, res = run(tmp_path, flags={"gpu": True, "t": 2})
    assert code == 0 and {key: gpu.USED[key] for key in before} == before          # (the card made no sum)
    assert "(product of the normal equations)" not in lst
    assert lst.count(" GPU: not used, the product was made in double precision") == 1
    assert "** Warning: --gpu" not in lst
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_a_first_sum_of_the_card_that_is_thrown_away_leaves_no_line_that_says_the_card_was_used(tmp_path, monkeypatch):
    """The card made the sum of the first cycle, and `reduced_equations` found a column of it lost (`require_identified`:
    `LostColumn`, which also the linear constraints can raise): the cycle is made again in double precision and the run goes on in
    it.  The values are the CPU's, and the .lst says that the card was not used, once, above the first cycle's heading."""
    from takanawa import single
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    real = native_rows.reduced_equations
    calls = []

    def lost(ls):
        calls.append(ls.built_single)
        if ls.built_single:
            raise single.LostColumn("after the scale factor was taken out: column 3 keeps 1e-5 of its diagonal (the test)")
        return real(ls)
    monkeypatch.setattr(native_rows, "reduced_equations", lost)
    before = {key: gpu.USED[key] for key in ("rows sums",)}
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and calls[0] is True and not any(calls[1:]) and gpu.USED["rows sums"] - before["rows sums"] == 1  # (the card made one sum)
    assert same_res(res, base[3])
    assert "(product of the normal equations)" not in lst
    assert lst.count(" GPU: not used, the product was made in double precision (cycle 1, ") == 1
    assert "** Warning: --gpu" not in lst and "** Warning: --gpu" not in screen
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_no_cholesky_factor_in_the_first_cycle_leaves_no_line_that_says_the_card_was_used(tmp_path, monkeypatch):
    """The same for a normal matrix of the first cycle that has no Cholesky factor (`cycle` makes the cycle again in double)."""
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    real = native_rows.reduced_equations

    def no_factor(ls):
        if ls.built_single:
            raise RuntimeError("cholesky.failure: the matrix is not positive definite (the test)")
        return real(ls)
    monkeypatch.setattr(native_rows, "reduced_equations", no_factor)
    from takanawa import refine
    monkeypatch.setattr(refine, "_cholesky_failure", lambda error: "cholesky.failure" in str(error))
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and same_res(res, base[3])
    assert "(product of the normal equations)" not in lst
    assert lst.count(" GPU: not used, the product was made in double precision (no Cholesky factor of the normal matrix of cycle 1)") == 1
    gpu_fake.close(fake)


def l_s_0(text):
    """The input with no cycle (and no ACTA, which takanawa does not write)."""
    return re.sub(r"(?m)^L\.S\. +\d+.*$", "L.S. 0", text.replace("ACTA\n", ""))


def l_s_0_with_a_free_variable(text):
    """An L.S. 0 whose .lst has an su that only the matrix of the final structure gives: the occupancy of O1 is the second free variable."""
    text = re.sub(r"(?m)^FVAR +(\S+)", r"FVAR \1 0.9", l_s_0(text))
    return re.sub(r"(?m)^(O1 +4 +\S+ +\S+ +\S+ +)11\.00000", r"\g<1>21.00000", text)


def counting_the_matrices(monkeypatch):
    """The list of the least-squares objects whose matrix of the final su is built (`Refinement._build_covariance_of`)."""
    from takanawa import refine
    built = []
    original = refine.Refinement._build_covariance_of

    def count(self, ls):
        built.append(ls)
        return original(self, ls)
    monkeypatch.setattr(refine.Refinement, "_build_covariance_of", count)
    return built


@needs_cpu_kernel
def test_an_l_s_0_with_a_free_variable_makes_the_matrix_of_the_final_su_once_on_the_card_and_the_lst_says_so_above_the_final_calculation(
        tmp_path, monkeypatch):
    """No cycle, and an su that only the matrix of the final su gives (that of a free variable): the matrix is all that the card has to
    do (`gpu.choose_final`), and it is asked for right after the (empty) cycles, so that the paragraph of the .lst stands where it stands
    in a run with cycles, above the final calculation; it is made once, and the listing takes its su from that."""
    base = run(tmp_path / "plain", edit=l_s_0_with_a_free_variable)
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    before = gpu.USED["rows sums"]
    built = counting_the_matrices(monkeypatch)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2}, edit=l_s_0_with_a_free_variable)
    assert code == 0 and gpu.USED["rows sums"] - before == 1            # (one matrix, on the card)
    assert len(built) == 1 and built[0].final_card
    assert lst.count(" GPU: NVIDIA Fake 1 (product of the normal equations)") == 1 and "GPU: not used" not in lst
    assert lst.index(" GPU: ") < lst.index(" Final Structure Factor Calculation")
    assert "** Warning: --gpu" not in lst and same_res(res, base[3])
    assert [l for l in steady(lst) if "--gpu" not in l and " GPU: " not in l] == steady(base[2])
    assert " FVAR 2 0.90000 0.00870" in lst            # (the su of the free variable, as the CPU's matrix gives it)
    gpu_fake.close(fake)


@needs_cpu_kernel
@pytest.mark.parametrize("edit", [l_s_0, lambda text: re.sub(r"(?m)^L\.S\. +\d+.*$", "CGLS 0", l_s_0_with_a_free_variable(text))],
                         ids=["no free variable", "CGLS 0"])
def test_an_l_s_0_that_asks_for_no_su_of_the_final_matrix_makes_none_and_the_card_is_not_touched(tmp_path, monkeypatch, edit):
    """No free variable (the atoms and the geometry have no su without a cycle), or CGLS (no su of the free variables either): the matrix
    is not made, as it is not without `--gpu`, and the .lst says what it said before the matrix could be made on the card."""
    base = run(tmp_path / "plain", edit=edit)
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    built = counting_the_matrices(monkeypatch)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2}, edit=edit)
    assert code == 0 and not built and same_res(res, base[3])
    assert lst.count(" GPU: not used, there is no least-squares cycle (L.S. 0)") == 1 and lst.count(" GPU: ") == 1
    assert fake.launched == 0 and fake.count("cuMemAlloc_v2") == 0 and "GPU" not in screen.replace("--gpu", "")
    assert lst.index(" GPU: ") < lst.index(" Final Structure Factor Calculation")
    assert [l for l in steady(lst) if "--gpu" not in l and " GPU: " not in l] == steady(base[2])
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_an_l_s_0_without_gpu_makes_the_matrix_of_the_final_su_once_for_a_free_variable_and_never_without(tmp_path, monkeypatch):
    built = counting_the_matrices(monkeypatch)
    run(tmp_path / "without", edit=l_s_0)
    assert not built
    run(tmp_path / "with", edit=l_s_0_with_a_free_variable)
    assert len(built) == 1


@needs_cpu_kernel
def test_an_l_s_0_whose_matrix_the_guard_sends_back_to_the_cpu_says_that_the_card_was_not_used(tmp_path, monkeypatch):
    from takanawa import single
    base = run(tmp_path / "plain", edit=l_s_0_with_a_free_variable)
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True))
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    monkeypatch.setattr(single, "MAX_FINAL_VIF", 1.0001)
    built = counting_the_matrices(monkeypatch)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2}, edit=l_s_0_with_a_free_variable)
    assert code == 0 and "(product of the normal equations)" not in lst and len(built) == 1
    assert lst.count(" GPU: not used, the matrix of the final su was made in double precision") == 1
    assert [l for l in steady(lst) if "--gpu" not in l and " GPU: " not in l] == steady(base[2])
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_the_environment_asks_for_the_card_as_gpu_does_and_a_small_structure_goes_to_it(tmp_path, monkeypatch):
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    code, screen, lst, res = run(tmp_path, flags=None)
    assert code == 0
    assert lst.count(" GPU: NVIDIA Fake 1 (product of the normal equations)") == 1
    assert "--gpu" not in lst                          # (the command line is what was typed)
    assert fake.launched >= 10
    gpu_fake.close(fake)


@needs_cpu_kernel
@pytest.mark.parametrize("edit, reason", [
    (lambda text: l_s_0_with_a_free_variable(text).replace("L.S. 0", "L.S. 0\nDAMP 0.5 15"),
     "GPU: not used, the product is made in double precision (DAMP 0.5 is below 0.7)"),
    (lambda text: re.sub(r"(?m)^L\.S\. +\d+.*$", "L.S. 3\nDAMP 0.5 15", text),
     "GPU: not used, the product is made in double precision (DAMP 0.5 is below 0.7)"),
])
def test_a_run_that_makes_no_single_precision_product_does_not_touch_the_card(tmp_path, monkeypatch, edit, reason):
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    code, screen, lst, res = run(tmp_path, flags={"gpu": True}, edit=edit)
    assert code == 0 and lst.count(" " + reason) == 1
    assert fake.launched == 0 and fake.count("cuMemAlloc_v2") == 0
    assert "GPU" not in screen.replace("--gpu", "")
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_cgls_on_a_card_without_its_kernels_is_the_cpus_and_the_lst_says_so(tmp_path, monkeypatch):
    """CGLS is solved by conjugate gradients without the normal matrix (cg.py): the product of the full matrix is not made, and a
    card that does not take the kernels of the conjugate gradients (the fake) leaves the run to the CPU."""
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    monkeypatch.setattr(gpu, "SMALL_CG", 1.0)
    edit = lambda text: re.sub(r"(?m)^L\.S\. +\d+.*$", "CGLS 4", text.replace("ACTA\n", ""))      # noqa: E731
    base = run(tmp_path / "plain", edit=edit)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True}, edit=edit)
    assert code == 0 and same_res(res, base[3]) and fake.launched == 0
    assert lst.count(" GPU: not used, CGLS is solved on the CPU here") == 1
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_taknawa_double_is_a_run_in_double_and_the_lst_says_so(tmp_path, monkeypatch):
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")
    code, screen, lst, res = run(tmp_path, flags={"gpu": True})
    assert code == 0 and " GPU: not used, the product is made in double precision (TAKANAWA_DOUBLE is set)" in lst
    assert fake.launched == 0
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_a_failure_of_the_card_in_the_first_cycle_is_one_warning_and_the_refinement_of_the_cpu(tmp_path, monkeypatch):
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    fake.fail("cuLaunchKernel", after=0, code=719)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and same_res(res, base[3])
    text = "** Warning: --gpu: the GPU failed in the product of cycle 1 (cuLaunchKernel: CUDA_ERROR_LAUNCH_FAILED "
    assert screen.count(text) == 1 and lst.count(text) == 1
    assert "the CPU does the rest of the work **" in screen
    assert fake.bytes_held() == 0 and fake.retained.get(0, 0) == 0          # the card was given back
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_a_failure_in_a_later_cycle_leaves_the_rest_to_the_cpu(tmp_path, monkeypatch):
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    run(tmp_path / "count", flags={"gpu": True, "t": 2})
    per_cycle = fake.launched // 10                       # (L.S. 10: ten sums, the blocks of each launched one by one)
    assert per_cycle >= 1 and fake.launched == 10 * per_cycle
    fake.fail("cuLaunchKernel", after=3 * per_cycle + 1, code=719)       # the 4th sum fails after its first block
    code, screen, lst, res = run(tmp_path / "fail", flags={"gpu": True, "t": 2})
    assert code == 0
    assert screen.count("** Warning: --gpu: the GPU failed in the product of cycle 4 (") == 1
    assert lst.count(" GPU: NVIDIA Fake 1 (product of the normal equations)") == 1       # it was on the card first
    assert len(re.findall(r"before cycle +\d+", screen)) >= 10
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_a_card_that_gives_nan_is_given_up_with_one_line_and_the_cpu_makes_the_cycle(tmp_path, monkeypatch):
    """The sums of the card are not finite where the CPU's sums of the same rows are: that is the card's doing (D-154: whoever made
    them, they are not used).  The CPU's sums are the cycle's, the card is given back, one line says so, and the refinement is the
    CPU's, to the last digit."""
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    fake.poison = lambda sums: sums.__setitem__((0, 0), float("nan"))
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and same_res(res, base[3])
    text = ("** Warning: --gpu: the GPU failed in the product of cycle 1 (the sums of the GPU were not finite, those of the CPU "
            "are); the CPU does the rest of the work **")
    assert screen.count(text) == 1 and lst.count(text) == 1
    assert fake.retained.get(0, 0) == 0 and fake.launched >= 1
    assert re.search(r"R1 = +([0-9.]+) for", lst).group(1) == re.search(r"R1 = +([0-9.]+) for", base[2]).group(1)
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_sums_that_are_not_finite_whoever_makes_them_do_not_put_the_blame_on_the_card(tmp_path, monkeypatch):
    """An input whose float sums are not finite on the CPU either (a column of EXTI beyond float's range): the cycle is made in
    double as it is without `--gpu`, the card is not blamed (no warning), and the rest of the run is the CPU's, so that its sums
    are not thrown away in every cycle."""
    real = native_rows.normal_sums

    def not_finite(p, fo, make_rows, workers, block, float32=False, card=True, product=gpu.NOT_CHOSEN):
        sums = real(p, fo, make_rows, workers, block, float32, card, product)
        if float32:
            sums[0][0] = float("inf")
        return sums
    monkeypatch.setattr(native_rows, "normal_sums", not_finite)
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and same_res(res, base[3])
    assert "Warning: --gpu" not in lst and "Warning: --gpu" not in screen
    # the card made the sum of the first cycle, and it was thrown away: the .lst does not say that the card was used
    assert "(product of the normal equations)" not in lst
    assert lst.count(" GPU: not used, the product was made in double precision (the sums in single precision are not finite)") == 1
    assert lst.index(" GPU: not used") < lst.index(" Least-squares cycle   1")
    assert fake.launched >= 1 and fake.launched < 10 * 2 and fake.retained.get(0, 0) == 0     # (the card made the first cycle only)
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_an_input_that_the_cpp_kernel_does_not_take_is_left_to_the_cpu_and_the_lst_says_so(tmp_path, monkeypatch):
    """`gpu.plan` is given what `native_rows.usable` says of the least-squares object, as well as whether the kernel is there."""
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(native_rows, "usable", lambda ls: False)
    code, screen, lst, res = run(tmp_path, flags={"gpu": True})
    assert code == 0 and " GPU: not used, the product is made in double precision (no C++ kernel for this input)" in lst
    assert fake.launched == 0 and fake.count("cuModuleLoadDataEx") == 0
    gpu_fake.close(fake)


@needs_cpu_kernel
def test_two_runs_in_one_process_and_gpu_given_twice(tmp_path, monkeypatch):
    """The card that the first run opened is used by the second (no new context); `--gpu` twice is once."""
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    run(tmp_path / "a", flags={"gpu": True})
    run(tmp_path / "b", flags={"gpu": True})
    assert fake.retained[0] == 1
    gpu_fake.close(fake)


# ---- the blank lines of the .lst round a note (`Listing.lst_note`)

def the_lst(out, tmp_path):
    out.close()
    return (tmp_path / "x.lst").read_text(encoding="latin-1").split("\n")


def blanks_between(lines, first, second):
    """The blank lines between the lines that start with `first` and `second`, not counting a GPU line."""
    i = next(n for n, line in enumerate(lines) if line.lstrip().startswith(first))
    j = next(n for n, line in enumerate(lines) if n > i and line.lstrip().startswith(second))
    return sum(1 for line in lines[i + 1:j] if not line.strip())


def test_a_note_takes_one_of_the_blank_lines_of_the_next_heading_when_it_wrote_a_blank_line_before_it(tmp_path):
    out = job.Listing(tmp_path / "x.lst", io.StringIO())
    out.line("Table of the atoms")
    out.lst_note(" GPU: NVIDIA Fake (product of the normal equations)")
    out.gap(2)
    out.line("Least-squares cycle 1")
    lines = the_lst(out, tmp_path)
    assert blanks_between(lines, "Table", "Least") == 2             # as many as shelxl's, with the note between them
    assert lines.index(" GPU: NVIDIA Fake (product of the normal equations)") == 2 and lines[1] == "" and lines[3] == ""


def test_after_a_warning_the_note_has_no_blank_line_before_it_and_the_heading_keeps_all_of_its_own(tmp_path):
    out = job.Listing(tmp_path / "x.lst", io.StringIO())
    out.line("Table of the atoms")
    out.lst_stars("Some warning")
    out.lst_note(" GPU: NVIDIA Fake (product of the normal equations)")
    out.gap(2)
    out.line("Least-squares cycle 1")
    lines = the_lst(out, tmp_path)
    assert blanks_between(lines, "** Some", "Least") == 2
    assert lines[lines.index(" GPU: NVIDIA Fake (product of the normal equations)") - 1].strip().startswith("**")


def test_a_run_that_stops_after_the_note_gives_the_borrowed_blank_line_back_to_the_closing_frame(tmp_path):
    out = job.Listing(tmp_path / "x.lst", io.StringIO())
    out.line("Table of the atoms")
    out.lst_note(" GPU: NVIDIA Fake (product of the normal equations)")
    out.stars("RuntimeError: the first cycle stops")      # (no heading came: nothing took the blank line)
    out.end_borrowing()
    out.gap(1)
    out.line("Closing frame")
    lines = the_lst(out, tmp_path)
    assert blanks_between(lines, "** RuntimeError", "Closing") == 1


@needs_cpu_kernel
def test_a_run_that_stops_after_the_gpu_line_ends_as_it_does_without_it(tmp_path, monkeypatch):
    """The error of the second cycle (the line is written after the first cycle has been made) is written, and the closing frame has the one blank line before it that it has without `--gpu`."""
    real = native_rows.build
    builds = []

    def stops(ls, objective_only):
        result = real(ls, objective_only)
        if not objective_only:
            builds.append(1)
            if len(builds) == 2:
                raise RuntimeError("the first cycle stops")
        return result
    monkeypatch.setattr(native_rows, "build", stops)
    base = run(tmp_path / "plain")
    builds.clear()
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True})
    assert code == 0 and GPU_LINE.search(lst) and "RuntimeError: the first cycle stops" in lst
    tail = lambda text: text[text.index("RuntimeError: the first cycle stops"):].splitlines()[:6]       # noqa: E731
    assert [line for line in tail(lst) if "elapsed" not in line and "at " not in line][:3] == [
        line for line in tail(base[2]) if "elapsed" not in line and "at " not in line][:3]
    assert tail(lst)[1] == "" == tail(base[2])[1] and tail(lst)[2] != "" and tail(base[2])[2] != ""
    gpu_fake.close(fake)
