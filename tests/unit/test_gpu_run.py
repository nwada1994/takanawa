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
                     r"Command line parameters|at \d\d:\d\d:\d\d|CPU|Time|Seconds|time|seconds|Total|^ +\d+\.\d\d: ", re.I)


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
    """The lines of a listing or a screen that are the same from run to run (no time, no memory, no command line)."""
    return [line for line in text.splitlines() if line.strip() and not VARYING.search(line)]


def test_without_gpu_nothing_of_it_is_in_the_output_and_the_driver_is_not_looked_at(tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the GPU was looked at")
    for name in ("library", "driver", "device", "product", "begin"):
        monkeypatch.setattr(gpu, name, refuse)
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
    # the same refinement: the .res is that of the CPU's (the fake card makes the product in float too), to the last digit
    assert len(res.splitlines()) == len(base[3].splitlines())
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
    (lambda text: re.sub(r"(?m)^L\.S\. +\d+.*$", "L.S. 0", text.replace("ACTA\n", "")),
     "GPU: not used, there is no least-squares cycle (L.S. 0)"),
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
def test_cgls_cycles_make_the_same_single_precision_product_and_go_to_the_card(tmp_path, monkeypatch):
    """A CGLS cycle is solved by the full matrix as an L.S. cycle is (spec §8.1), so the product is made in single precision and
    the card makes it too: CGLS is not one of the runs that leave the card alone."""
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    code, screen, lst, res = run(tmp_path, flags={"gpu": True},
                                 edit=lambda text: re.sub(r"(?m)^L\.S\. +\d+.*$", "CGLS 4", text.replace("ACTA\n", "")))
    assert code == 0 and fake.launched >= 4
    assert lst.count(" GPU: NVIDIA Fake 1 (product of the normal equations)") == 1 and "GPU: not used" not in lst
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
def test_a_card_that_gives_nan_is_the_double_route_and_the_same_refinement(tmp_path, monkeypatch):
    """The sums that are not finite are made again in double (D-154) whoever made them: a card that answers NaN gives the same
    structure as the CPU, to the print of the .res."""
    base = run(tmp_path / "plain")
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver())
    monkeypatch.setattr(gpu, "SMALL", 1.0)
    real = type(fake)._cuLaunchKernel

    def nan(self, *args):
        code = real(self, *args)
        a, d = args[8], None
        params = args[9]
        import ctypes
        sums = ctypes.c_uint64.from_address(params[1]).value
        p = ctypes.c_int.from_address(params[3]).value
        np.ctypeslib.as_array((ctypes.c_double * (p * p)).from_address(sums)).reshape(p, p)[0, 0] = float("nan")
        return code
    monkeypatch.setattr(type(fake), "_cuLaunchKernel", nan)
    code, screen, lst, res = run(tmp_path / "gpu", flags={"gpu": True, "t": 2})
    assert code == 0 and "nan" not in res.lower()
    r_gpu = re.search(r"R1 = +([0-9.]+) for", lst).group(1)
    r_cpu = re.search(r"R1 = +([0-9.]+) for", base[2]).group(1)
    assert r_gpu == r_cpu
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
