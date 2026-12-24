"""The product of the normal equations on the GPU (gpu.py, native/product.cu, native_rows.normal_sums_gpu; `takanawa --gpu`,
spec D-156, docs/findings/gpu.md).

Three kinds of tests.  Those with the fake driver of gpu_fake.py run on every machine (the unit tests of GitHub's runners too,
where there is no NVIDIA card): the choice of the card, the memory, the errors of the driver, the waits, the thread that opens the
card, the way back to the CPU.  Those marked `needs_gpu` run where the driver and a card are there: the real kernel against the
double product, the same bits for every number of threads and every run, giving the memory back.  The first part of all needs
neither."""

import ctypes
import os
import sys
import threading
import time

import numpy as np
import pytest

import gpu_fake
from takanawa import blas, gpu, gpu_solve, native_rows

needs_cpu_kernel = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None,
                                      reason="the C++ kernel or the BLAS's ssyrk is missing")
needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())


def synthetic(n, p, seed=3):
    """A fake refinement of n measurements and p parameters: the rows of `make_rows` are random float32 numbers, and the weights
    and the calculated values are positive numbers (the blocks are of 64 rows)."""
    rng = np.random.default_rng(seed)
    rows = rng.standard_normal((n, p)).astype(np.float32)
    rows *= (10.0 ** rng.uniform(-1, 1, size=p)).astype(np.float32)        # columns of different sizes
    w, c, fo = rng.uniform(0.5, 2.0, size=n), rng.uniform(1.0, 5.0, size=n), rng.uniform(1.0, 5.0, size=n)

    def make_rows(start, end, design):
        design[:] = rows[start:end]
        return w[start:end], c[start:end]
    return fo, make_rows


def scaled_error(x, reference):
    """The largest difference of two packed upper triangles (by rows: the sums that `normal_sums` gives), in units of
    sqrt(ref_ii ref_jj)."""
    p = int((np.sqrt(8 * len(reference) + 1) - 1) / 2)
    assert len(x) == len(reference) == p * (p + 1) // 2
    rows, columns = np.triu_indices(p)
    diagonal = np.arange(p) * p - np.arange(p) * (np.arange(p) - 1) // 2
    scale = np.sqrt(np.abs(reference[diagonal]))
    return float(np.max(np.abs(x - reference) / np.maximum(scale[rows] * scale[columns], 1e-300)))


@pytest.fixture(autouse=True)
def plan(monkeypatch):
    """What `--gpu` asks for is not left over from a test to the next, and the environment is not asking for the GPU.  (With
    TAKANAWA_GPU=always in the environment, the whole suite on the card, a test that runs a refinement without `job.run` leaves the
    thread that opens the card behind: it is ended, and the card given back, before the test.)"""
    gpu.cancel_start()
    gpu.release()
    monkeypatch.delenv("TAKANAWA_GPU", raising=False)
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    yield
    gpu.enable()


class Say:
    """The callbacks of the plan: what the run would write to the .lst (`informed`) and to the screen and the .lst (`warned`)."""

    def __init__(self):
        self.informed, self.warned = [], []

    def configure(self, wanted=True, always=False):
        gpu.configure(wanted, always, inform=self.informed.append, warn=self.warned.append)
        return self


@pytest.fixture(params=[False, True], ids=["eager", "lazy"])
def fake(monkeypatch, request):
    """The fake driver, as a card that does the work at once and as one that is slow to start (`lazy`: it runs the copies and the
    kernels when something asks for the stream or the event, and no sooner)."""
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(lazy=request.param))
    yield driver
    gpu_fake.close(driver)
    assert driver.violations == []


# ---- no driver, no card: nothing is needed

def test_the_module_imports_and_gives_a_reason(monkeypatch):
    """Without a driver the reason is a sentence for the user, not an exception."""
    assert gpu.unavailable() is None or isinstance(gpu.unavailable(), str)
    gpu_fake.reset_module(monkeypatch)

    def missing(name, *args, **kwargs):
        raise OSError("%s: cannot open shared object file" % name)
    monkeypatch.setattr(ctypes, "CDLL", missing)
    monkeypatch.setattr(ctypes, "WinDLL", missing, raising=False)
    monkeypatch.setattr(sys, "platform", "linux")
    assert gpu.unavailable() == "the NVIDIA driver (libcuda.so.1) is not installed"
    with pytest.raises(gpu.GpuError):
        gpu.driver()
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(sys, "platform", "darwin")
    assert gpu.unavailable() == "macOS has no CUDA driver"
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(gpu, "_system_directory", lambda: "C:\\Windows\\System32")
    assert gpu.unavailable() == "the NVIDIA driver (nvcuda.dll) is not installed"


def test_nvcuda_is_opened_from_system32_only(monkeypatch):
    """On Windows the driver is `nvcuda.dll` of System32 by its full path, and what it needs is looked for in System32 only
    (LOAD_LIBRARY_SEARCH_SYSTEM32, 0x800): never a file of that name in the working folder, beside the executable or on the PATH."""
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(gpu, "_system_directory", lambda: "C:\\Windows\\System32")
    opened = []

    def WinDLL(name, mode=0, handle=None, use_errno=False, use_last_error=False, winmode=None):
        opened.append((name, winmode))
        return gpu_fake.FakeDriver()
    monkeypatch.setattr(ctypes, "WinDLL", WinDLL, raising=False)
    monkeypatch.setattr(ctypes, "CDLL", lambda *a, **k: pytest.fail("the driver is not opened with CDLL on Windows"))
    assert gpu.unavailable() is None or "kernel" in gpu.unavailable()
    assert len(opened) == 1
    name, winmode = opened[0]
    assert name.startswith("C:\\Windows\\System32") and name.endswith("nvcuda.dll")
    assert winmode == gpu.LOAD_LIBRARY_SEARCH_SYSTEM32 == 0x800


def test_the_system_directory_is_asked_of_windows_and_not_of_the_environment(monkeypatch):
    """GetSystemDirectoryW, as the folder where nvcuda.dll is looked for: a SystemRoot of the environment is not read."""
    source = open(gpu.__file__).read()
    assert "GetSystemDirectoryW" in source
    assert 'environ["SystemRoot"]' not in source and "environ.get(\"SystemRoot\"" not in source


def test_the_cuda_functions_are_declared_with_their_types():
    """Every function of the driver has argument types (a 64-bit pointer is never cut to an int): the table is complete."""
    assert all(isinstance(types, list) for types in gpu._FUNCTIONS.values())
    assert gpu._dev_ptr is ctypes.c_uint64
    for name in ("cuMemAlloc_v2", "cuMemFree_v2", "cuMemcpyHtoDAsync_v2", "cuDeviceTotalMem_v2", "cuMemGetInfo_v2",
                 "cuDevicePrimaryCtxRelease_v2", "cuStreamDestroy_v2", "cuEventDestroy_v2", "cuStreamQuery", "cuEventQuery"):
        assert name in gpu._FUNCTIONS            # the versioned names of the symbols (cuda.h), not the macros' short ones


@needs_cpu_kernel
def test_without_the_gpu_nothing_of_it_is_looked_at(monkeypatch):
    """Without `--gpu` and TAKANAWA_GPU=always `normal_sums` does not look at the card (no driver is opened), for any precision."""
    fo, make_rows = synthetic(300, 40)

    looked = []

    def refuse(*args, **kwargs):
        looked.append(args)
        raise AssertionError("the GPU was looked at")      # (a failure of the card is the CPU's work: the call is what counts)
    for name in ("product", "device", "library", "driver"):
        monkeypatch.setattr(gpu, name, refuse)
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    native_rows.normal_sums(40, fo, make_rows, 2, 64, False)
    monkeypatch.setenv("TAKANAWA_GPU", "0")
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    monkeypatch.setenv("TAKANAWA_GPU", "yes")        # only `always` is a value
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    assert not looked
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    assert looked
    looked.clear()
    native_rows.normal_sums(40, fo, make_rows, 2, 64, False)       # double precision: never on the GPU
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True, card=False)     # nor where the caller says no card
    assert not looked


def test_a_failure_in_the_middle_is_not_tried_again(monkeypatch):
    """After a failure of the driver the card is not used again in the process (`disable`), and the reason is what
    `unavailable()` says; `enable` takes it back."""
    gpu.release()               # (a card that an earlier test opened would be returned as it is)
    monkeypatch.setattr(gpu, "_disabled", None)
    gpu.disable("the card went away")
    assert gpu.unavailable() == "the card went away"
    with pytest.raises(gpu.GpuError, match="went away"):
        gpu.device()
    gpu.enable()
    assert gpu.unavailable() != "the card went away"


# ---- the choice of the card (a fake driver with several)

def names(device):
    return device.info.name


def test_the_best_card_is_taken_and_the_driver_s_order_is_not_changed(monkeypatch, fake):
    """The card with the highest peak FP32 first, whatever its number; CUDA_VISIBLE_DEVICES and CUDA_DEVICE_ORDER are the user's:
    takanawa does not set them."""
    fake.devices[:] = [gpu_fake.card("Slow", sms=10), gpu_fake.card("Fast", sms=40), gpu_fake.card("Middle", sms=20)]
    before = {k: v for k, v in os.environ.items() if k.startswith("CUDA")}
    assert [i.name for i in gpu.ranked()] == ["Fast", "Middle", "Slow"]
    assert names(gpu.device()) == "Fast"
    assert {k: v for k, v in os.environ.items() if k.startswith("CUDA")} == before


def test_equal_speed_goes_by_memory_and_then_by_number(fake):
    fake.devices[:] = [gpu_fake.card("A", total=8 * 2 ** 30), gpu_fake.card("B", total=11 * 2 ** 30),
                       gpu_fake.card("C", total=11 * 2 ** 30)]
    assert [i.name for i in gpu.ranked()] == ["B", "C", "A"]


def test_a_card_that_cannot_run_the_kernel_is_not_taken(fake):
    """Compute capability below 6.1 (the PTX is for it and newer), compute mode prohibited, an integrated GPU."""
    fake.devices[:] = [gpu_fake.card("Maxwell", capability=(5, 2), sms=60), gpu_fake.card("Prohibited", compute_mode=2, sms=50),
                       gpu_fake.card("Integrated", integrated=1, sms=45), gpu_fake.card("Pascal", sms=5, capability=(6, 1))]
    assert [i.name for i in gpu.ranked()] == ["Pascal"]
    fake.devices[:] = fake.devices[:3]
    assert gpu.ranked() == []
    with pytest.raises(gpu.GpuError, match="no NVIDIA GPU that can run the kernel"):
        gpu.device()


def test_the_next_card_is_taken_when_the_first_cannot_be_opened(fake):
    """The best card is held by another process (its context cannot be made): the next one is used."""
    fake.devices[:] = [gpu_fake.card("Best", sms=40, retain_error=304), gpu_fake.card("Second", sms=20)]
    assert names(gpu.device()) == "Second"


def test_no_card_opens_and_the_reason_says_what_each_said(fake):
    fake.devices[:] = [gpu_fake.card("Best", sms=40, retain_error=304), gpu_fake.card("Second", sms=20, retain_error=304)]
    with pytest.raises(gpu.GpuError) as caught:
        gpu.device()
    assert "Best" in str(caught.value) and "Second" in str(caught.value)


def test_the_next_card_is_taken_when_the_first_has_not_the_memory(fake):
    """The best card is nearly full (another program): the product goes to the second; the memory that it takes is returned."""
    fake.devices[:] = [gpu_fake.card("Best", sms=40, free=100 * 2 ** 20), gpu_fake.card("Second", sms=20)]
    made = gpu.product(500, 256, 4)
    assert names(made.device) == "Second"
    assert fake.bytes_held(0) == 0 and fake.bytes_held(1) >= 8 * gpu.band_elements(500)


def test_the_first_card_is_given_back_when_the_second_is_taken(fake):
    fake.devices[:] = [gpu_fake.card("Best", sms=40, free=100 * 2 ** 20), gpu_fake.card("Second", sms=20)]
    gpu.product(500, 256, 4)
    assert fake.retained[0] == 0 and fake.retained[1] == 1


def test_no_card_has_the_memory_and_the_reason_is_in_mib(fake):
    fake.devices[:] = [gpu_fake.card("Best", sms=40, free=100 * 2 ** 20), gpu_fake.card("Second", sms=20, free=50 * 2 ** 20)]
    with pytest.raises(gpu.GpuError) as caught:
        gpu.product(500, 256, 4)
    text = str(caught.value)
    assert "Best: 100 MiB" in text and "Second: 50 MiB" in text and "MiB are needed" in text
    assert fake.bytes_held() == 0


def test_the_memory_that_a_product_asks_for():
    """D (the upper triangle in bands: 4 p^2 bytes and a little more), the scratch of a band for a block made again in double, two slots of
    float32 rows, and the headroom: about 180 MiB without it at p = 4884 (docs/findings/gpu.md)."""
    p, rows, workers = 4884, 2048, 6
    without = gpu.memory_needed(p, rows, workers) - gpu.HEADROOM
    assert without == 8 * gpu.band_elements(p) + 8 * 128 * p + 2 * 4 * 2048 * p + gpu_solve.scratch_needed(p)
    assert 4 * p * p < 8 * gpu.band_elements(p) < 4 * p * p + 600 * p
    assert 170 < without / 2 ** 20 < 200
    assert gpu.memory_needed(p, rows, workers) - without == 256 * 2 ** 20


def test_a_driver_that_is_too_old_for_the_kernel_says_which_one_it_needs(fake):
    """PTX 8.0 (CUDA 12.0) is read by r525 and newer: an older driver answers CUDA_ERROR_UNSUPPORTED_PTX_VERSION, and the reason
    names the driver (the run goes on with the CPU)."""
    fake.max_ptx = (7, 8)
    with pytest.raises(gpu.GpuError) as caught:
        gpu.device()
    assert "too old" in str(caught.value) and "r525" in str(caught.value) and "PTX 8.0" in str(caught.value)
    assert fake.retained[0] == 0                       # the context was given back
    assert gpu.unavailable() == str(caught.value)       # and it is not tried again in this process


def test_the_driver_does_not_start_or_sees_no_card(monkeypatch):
    for fake_driver, text in ((gpu_fake.FakeDriver(init_error=100), "does not start: CUDA_ERROR_NO_DEVICE"),
                              (gpu_fake.FakeDriver(devices=[]), "sees no NVIDIA GPU")):
        gpu_fake.install(monkeypatch, fake_driver)
        assert text in gpu.unavailable()


def test_a_forked_child_does_not_touch_the_card(fake):
    """A process that was forked from the one that opened the card does not call the driver when `close` runs there."""
    device = gpu.device()
    calls = fake.count("cuStreamQuery") + fake.count("cuDevicePrimaryCtxRelease_v2")
    device.pid += 1
    device.close()
    assert fake.count("cuStreamQuery") + fake.count("cuDevicePrimaryCtxRelease_v2") == calls
    device.pid -= 1
    gpu.release()


# ---- the waits have a limit

def test_a_card_that_does_not_answer_is_given_up(monkeypatch, fake):
    """The queries of the driver never say that the work is done: the wait ends with GpuError after WAIT_LIMIT, the card is marked
    as not answering and nothing more is asked of it (no call of the driver when it is given back)."""
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.3)
    made = gpu.product(60, 64, 2)
    made.start()
    slot = made.take()
    slot.host[:10] = 1.0
    made.add(slot, 10)
    fake.stuck("cuEventQuery", "cuStreamQuery")
    fake.leaks = True
    started = time.perf_counter()
    with pytest.raises(gpu.GpuError, match="did not finish"):
        made.reuse(slot)
    assert 0.25 < time.perf_counter() - started < 2.0
    assert made.device.hung
    calls = len(fake.log)
    gpu.release()                                       # does not ask the card for anything (it may hang for ever)
    assert len(fake.log) == calls
    assert gpu._device is None


# ---- the thread that opens the card

def test_the_card_is_opened_in_a_thread_and_the_first_call_waits_for_it(monkeypatch, fake):
    """`begin` returns at once while the card is opened (the PTX takes a while to load, here 0.3 s); the first `product` waits."""
    real = fake._cuModuleLoadDataEx

    def slow(self, *args):
        time.sleep(0.3)
        return real(*args)
    monkeypatch.setattr(type(fake), "_cuModuleLoadDataEx", slow)
    started = time.perf_counter()
    gpu.begin("card")
    assert time.perf_counter() - started < 0.1
    assert gpu._thread.is_alive()
    made = gpu.product(60, 64, 2)
    assert time.perf_counter() - started >= 0.3
    assert made.device is gpu._device
    assert not gpu._thread.is_alive()


def test_a_small_structure_does_not_wait_for_the_card_and_gives_it_back(monkeypatch, fake):
    """The run decides that the structure is small before the card is open: the steps that are not made yet are not made (the
    module is not loaded), the thread ends soon, and no context is left."""
    real = fake._cuDevicePrimaryCtxRetain

    def slow(self, *args):
        time.sleep(0.3)
        return real(*args)
    monkeypatch.setattr(type(fake), "_cuDevicePrimaryCtxRetain", slow)
    say = Say().configure()
    gpu.begin("card")
    started = time.perf_counter()
    gpu.plan(10, None, True, 67, 1051, 6)
    assert time.perf_counter() - started < 0.7           # (the step that was running ends; no more are made)
    assert gpu.choose(67, 1051, 256, 6) is None
    assert say.informed == [gpu.SMALL_LINE] and say.warned == []
    assert fake.count("cuModuleLoadDataEx") == 0
    assert gpu._device is None
    assert fake.retained.get(0, 0) == 0


def test_by_default_nothing_of_the_card_is_started_before_the_structure_is_known(fake):
    """`begin` looks for the driver's library only (a small structure then costs the card nothing: nothing is open at the end of
    the run); `plan` for a small structure leaves it so, and for a big one makes the context and the kernel in the background."""
    say = Say().configure()
    gpu.begin()
    assert gpu._thread is None and fake.count("cuInit") == 0
    gpu.plan(10, None, True, 67, 1051, 6)
    assert fake.count("cuInit") == 0 and gpu._thread is None and say.informed == [gpu.SMALL_LINE]
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 2442, 90000, 6)
    assert gpu._thread is not None
    made = gpu.choose(2442, 90000, 2048, 6)
    assert made is not None and fake.count("cuInit") == 1 and fake.retained[0] == 1
    assert say.informed == []                       # (the line that says that the card was used waits for its first cycle)
    gpu.made_on_card(made)
    assert say.informed == []
    gpu.cycle_made(True)
    assert say.informed == ["GPU: NVIDIA Fake 1 (product of the normal equations)"]


def test_the_driver_can_be_started_early_and_the_context_waits_for_the_structure(fake):
    gpu.configure(True)
    gpu.begin("driver")
    time.sleep(0.3)
    assert gpu._thread.is_alive()                                       # (it waits for `plan`)
    assert fake.count("cuInit") == 1 and fake.count("cuDevicePrimaryCtxRetain") == 0
    gpu.plan(10, None, True, 67, 1051, 6)                    # small: the thread ends without a context
    assert not gpu._thread.is_alive() and fake.count("cuDevicePrimaryCtxRetain") == 0
    gpu.configure(True)
    gpu.begin("driver")
    gpu.plan(10, None, True, 2442, 90000, 6)
    assert gpu.choose(2442, 90000, 2048, 6) is not None
    assert fake.retained[0] == 1 and fake.count("cuInit") == 1


def test_without_a_driver_the_thread_is_not_started_and_the_reason_is_known(monkeypatch):
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(gpu, "_open_library", lambda: (_ for _ in ()).throw(OSError("the NVIDIA driver (libcuda.so.1) is not installed")))
    say = Say().configure()
    threads = threading.active_count()
    gpu.begin("card")
    assert threading.active_count() == threads
    assert gpu.PLAN.early == "the NVIDIA driver (libcuda.so.1) is not installed"
    assert gpu.choose(5000, 100000, 2048, 6) is None
    assert say.warned == ["--gpu: no GPU used (the NVIDIA driver (libcuda.so.1) is not installed); the CPU does the work"]
    assert gpu.choose(5000, 100000, 2048, 6) is None and len(say.warned) == 1       # said once


# ---- what the plan decides and says

def test_the_small_structure_line_and_its_threshold(fake):
    """W = cycles x n x p x (p + 1700) below 1.2e11 x (threads / 6)^0.6 is small (the card does not pay for its start): the
    structures of docs/findings/gpu.md that were measured, on each side of the line."""
    assert gpu.is_small(10, 7726, 515, 6)           # 8.9e10: the card loses 0.03 s (measured)
    assert not gpu.is_small(10, 7726, 515, 2) and not gpu.is_small(10, 7726, 515, 1)      # fewer threads: the line is lower
    assert gpu.is_small(10, 4420, 344, 6) and gpu.is_small(10, 4420, 344, 1)               # 3.1e10 (a loss of 0.11 s and 0.00 s)
    assert not gpu.is_small(10, 30000, 1529, 6) and not gpu.is_small(10, 100000, 1529, 6)  # 1.5e12 and more: the card gains seconds
    assert gpu.is_small(10, 4000, 1000, 6) and not gpu.is_small(10, 5000, 1000, 6)          # 1.2e11 at 6 threads (p + 1700 = 2700)
    gain = 6 ** gpu.THREADS_EXPONENT - gpu.CARD_FRACTION            # what the card gains per unit of W at one thread (the card's part costs)
    line = gpu.SMALL * (1 - gpu.CARD_FRACTION) / gain / (10 * 1000 * 2700)                 # the number of measurements at one thread
    assert gpu.is_small(10, int(line) - 5, 1000, 1) and not gpu.is_small(10, int(line) + 5, 1000, 1)
    say = Say().configure()
    gpu.PLAN.cycles = 10
    assert gpu.choose(515, 8000, 2048, 6) is None
    assert say.informed == [gpu.SMALL_LINE]
    assert gpu.choose(2442, 200000, 2048, 6) is None        # (decided: not asked again; the CPU is the run's)
    assert say.informed == [gpu.SMALL_LINE]


def test_a_slow_card_and_a_fast_cpu_are_not_a_pair_for_any_structure(fake, monkeypatch):
    """The card is chosen only where it is the faster (D-158: not slower than the CPU alone): the same structure that the machine of
    the measurements gives to the card stays with the CPU when the card is of 2 TFLOPS and the CPU 2.5 times faster, and a slow
    card with the CPU of the measurements gets the big ones only."""
    assert not gpu.is_small(10, 30000, 1529, 6)                                        # (the machine of the measurements)
    assert gpu.is_small(10, 10 ** 9, 1529, 6, 2000.0, 2.5 * gpu.REF_RATE)             # (slower than the CPU: nothing is big enough)
    assert not gpu.is_small(10, 30000, 1529, 6, 2000.0, gpu.REF_RATE)                  # (a slow card does gain on a big structure)
    assert not gpu.is_small(10, 12000, 515, 6) and gpu.is_small(10, 12000, 515, 6, 2000.0, gpu.REF_RATE)       # (on a smaller one it does not)
    assert gpu.is_small(10, 30000, 1529, 6, 11340.0, 8 * gpu.REF_RATE)                 # (a CPU 8 times faster takes this one, too)
    # `plan` asks the card for its speed and the CPU for its rate, and says that the structure is small for this machine
    fake.devices[:] = [gpu_fake.card("Slow", sms=4, cores_clock_khz=1_000_000)]       # (4 x 128 x 2 x 1.0 GHz: about 1 TFLOPS)
    monkeypatch.setattr(gpu, "cpu_rate", lambda workers: 2.5 * gpu.REF_RATE)
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 1529, 30000, 6)
    assert say.informed == [gpu.SMALL_LINE] and gpu._thread is None and gpu.PLAN.state == "cpu"
    # the same structure, the card of the measurements, the CPU of the measurements: the card
    fake.devices[:] = [gpu_fake.card()]
    monkeypatch.setattr(gpu, "cpu_rate", lambda workers: gpu.REF_RATE)
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 1529, 30000, 6)
    assert say.informed == [] and gpu._thread is not None and gpu.PLAN.sized


def test_the_cpu_is_timed_only_where_the_choice_depends_on_it(fake, monkeypatch):
    """A structure that is big for the card of the measurements even if the CPU were 8 times faster, or small even if it were 8 times
    slower, does not ask for the rate of the CPU (10 ms); the rate that is asked for is rounded to a power of the square root of 2, so
    that the noise of the timing does not change what is chosen."""
    asked = []
    monkeypatch.setattr(gpu, "cpu_rate", lambda workers: asked.append(workers) or gpu.REF_RATE)
    assert gpu.too_small_for_this_machine(10, 90000, 2442, 6, 11340.0) is False and asked == []        # (9e12: big)
    assert gpu.too_small_for_this_machine(10, 1000, 100, 6, 11340.0) is True and asked == []           # (tiny)
    assert gpu.too_small_for_this_machine(10, 5000, 1000, 6, 11340.0) is False and asked == [6]        # (1.35e11: near the line)
    assert gpu.too_small_for_this_machine(10, 4000, 1000, 6, 11340.0) is True and asked == [6, 6]      # (1.08e11)


@pytest.mark.parametrize("gflops", [0.0, -1.0, float("nan")])
def test_a_card_that_says_nothing_of_its_speed_is_taken_for_the_card_of_the_measurements(fake, monkeypatch, gflops):
    """A driver that answers 0 for the clock of a card (a virtual one: not seen, guessed from the code) is no reason for a division by
    zero in the choice (`is_small`), and the card is the one of the measurements for it, in `plan` too."""
    for cycles, n, p in ((10, 30000, 1529), (10, 1000, 100), (10, 12000, 515)):
        assert gpu.is_small(cycles, n, p, 6, gflops) == gpu.is_small(cycles, n, p, 6)
        assert gpu.too_small_for_this_machine(cycles, n, p, 6, gflops) == gpu.too_small_for_this_machine(cycles, n, p, 6, gpu.REF_GFLOPS)
    monkeypatch.setattr(gpu, "cpu_rate", lambda workers: gpu.REF_RATE)
    fake.devices[:] = [gpu_fake.card("Virtual", cores_clock_khz=0)]
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 1529, 30000, 6)
    assert say.informed == [] and say.warned == [] and gpu._thread is not None and gpu.PLAN.sized
    gpu.finish()
    say = Say().configure()
    gpu.plan(10, None, True, 67, 1051, 6)
    assert say.informed == [gpu.SMALL_LINE]


def test_a_rate_of_the_cpu_that_cannot_be_timed_is_none_and_the_run_goes_on(monkeypatch):
    """The timing of `ssyrk` (the threads, the clock) failing does not stop the run: the rate is None, which `too_small_for_this_machine`
    reads as that of the measurements, and it is not tried again."""
    import threading
    from takanawa import blas
    if blas.ssyrk() is None:
        pytest.skip("no ssyrk")
    gpu._rates.clear()
    try:
        with monkeypatch.context() as patch:        # (a time of 0: a clock that does not tick)
            patch.setattr(gpu.time, "perf_counter", lambda: 1.0)
            assert gpu.cpu_rate(2) is None and gpu._rates[2] is None
        started = []

        def refuse(self):
            started.append(self)
            raise RuntimeError("can't start new thread")
        with monkeypatch.context() as patch:        # (threads that cannot be started)
            patch.setattr(threading.Thread, "start", refuse)
            assert gpu.cpu_rate(3) is None and len(started) == 1
            assert gpu.cpu_rate(3) is None and len(started) == 1            # (once)
        with monkeypatch.context() as patch:        # (a call of ssyrk that raises in a thread)
            patch.setattr(blas, "ssyrk", lambda: (lambda *args: (_ for _ in ()).throw(OSError("the library is gone"))))
            assert gpu.cpu_rate(4) is None
        with monkeypatch.context() as patch:
            patch.setattr(gpu, "cpu_rate", lambda workers: None)
            assert gpu.too_small_for_this_machine(10, 5000, 1000, 6, 11340.0) is False          # (the rate of the measurements)
        assert gpu.is_small(10, 5000, 1000, 6, 11340.0, 0.0) == gpu.is_small(10, 5000, 1000, 6, 11340.0)
    finally:
        gpu._rates.clear()


def test_a_structure_that_even_an_infinitely_fast_card_would_not_pay_for_does_not_start_the_driver(fake, monkeypatch):
    """The driver is started (cuInit) only for a structure that the card might serve: a tiny one asks for nothing (no timing of the CPU
    either), one near the line has the CPU timed (5 to 15 ms) and, small for it, is left to the CPU with the driver unopened; a big one
    asks the card for its speed."""
    asked = []
    monkeypatch.setattr(gpu, "cpu_rate", lambda workers: asked.append(workers) or gpu.REF_RATE)
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 67, 1051, 6)                                  # (tiny)
    assert say.informed == [gpu.SMALL_LINE] and asked == [] and fake.count("cuInit") == 0
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 400, 8000, 6)                                 # (1.1e11 / 11.3 cycles: small, but not tiny)
    assert say.informed == [gpu.SMALL_LINE] and asked == [6] and fake.count("cuInit") == 0
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 2442, 90000, 6)                               # (big: the card is asked)
    assert say.informed == [] and fake.count("cuInit") == 1 and gpu._thread is not None


def test_the_measured_rate_of_the_cpu_is_on_a_grid(monkeypatch):
    import math
    from takanawa import blas
    if blas.ssyrk() is None:
        pytest.skip("no ssyrk")
    gpu._rates.clear()
    rate = gpu.cpu_rate(2)
    assert rate is not None and abs(math.log(rate / gpu.REF_RATE, gpu.RATE_STEP) - round(math.log(rate / gpu.REF_RATE, gpu.RATE_STEP))) < 1e-9
    assert gpu.cpu_rate(2) == rate                  # (once for each number of threads)
    gpu._rates.clear()


def test_a_big_structure_gets_the_card_and_one_line(fake):
    say = Say().configure()
    gpu.PLAN.cycles = 10
    made = gpu.choose(2442, 200000, 2048, 6)
    assert made is not None and say.informed == [] and say.warned == []        # (the line waits for the first cycle that the card made)
    gpu.made_on_card(made)
    assert say.informed == []
    gpu.cycle_made(True)
    assert say.informed == ["GPU: NVIDIA Fake 1 (product of the normal equations)"] and say.warned == []
    assert gpu.choose(2442, 200000, 2048, 6) is made        # the later sums: the same, and nothing more is said
    gpu.made_on_card(made)
    gpu.cycle_made(True)
    assert len(say.informed) == 1


def test_the_line_is_not_written_for_a_first_sum_that_the_card_did_not_make(fake):
    """A first cycle that goes on in double precision (single.LostColumn) never reaches the card's sum: `end_cycles` says that the
    card was not used, and there is no line that says that it was."""
    say = Say().configure()
    gpu.PLAN.cycles = 10
    assert gpu.choose(2442, 200000, 2048, 6) is not None
    gpu.end_cycles("the rows had to be made again in double")
    assert say.informed == ["GPU: not used, the product was made in double precision (the rows had to be made again in double)"]
    assert gpu.PLAN.state == "cpu" and not any("(product of the normal equations)" in line for line in say.informed)


def test_the_line_is_not_written_for_a_sum_of_the_first_cycle_that_was_thrown_away(fake):
    """The card made the sum of the first cycle, and the cycle went on in double precision all the same (`LostColumn` of
    `reduced_equations`, no Cholesky factor of the matrix): `cycle_made` is told that the matrix was not kept in single precision, and
    the .lst never says that the card was used; `end_cycles` says that it was not."""
    say = Say().configure()
    gpu.PLAN.cycles = 10
    made = gpu.choose(2442, 200000, 2048, 6)
    assert made is not None
    gpu.made_on_card(made)
    gpu.cycle_made(False)                           # (the cycle was made again in double precision: `ls.built_single` is False)
    assert say.informed == [] and gpu.PLAN.state is None
    gpu.cycle_made(False)                           # (and a stale `on_card` of the thrown-away sum does not count in the cycles after it)
    assert say.informed == []
    gpu.end_cycles("cycle 1, column 3 of the float rows has a relative error of 1e-2")
    assert say.informed == ["GPU: not used, the product was made in double precision (cycle 1, column 3 of the float rows has "
                            "a relative error of 1e-2)"] and gpu.PLAN.state == "cpu"
    gpu.cycle_made(True)                            # (nothing is said later)
    assert len(say.informed) == 1


def test_always_is_a_small_structure_on_the_card_too(fake, monkeypatch):
    say = Say().configure(wanted=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    gpu.PLAN.cycles = 10
    made = gpu.choose(67, 1051, 256, 6)
    assert made is not None
    gpu.made_on_card(made)
    gpu.cycle_made(True)
    assert say.informed == ["GPU: NVIDIA Fake 1 (product of the normal equations)"]


def test_the_cycles_say_when_the_card_has_nothing_to_do(fake):
    """DAMP below 0.7, TAKANAWA_DOUBLE, a missing C++ kernel (also in an L.S. 0): no sum is made in single precision, the card is not
    touched, and the .lst says so (and why)."""
    for cycles, reason, native, text in (
            (0, "TAKANAWA_DOUBLE is set", True, "GPU: not used, the product is made in double precision (TAKANAWA_DOUBLE is set)"),
            (10, "DAMP 0.5 is below 0.7", True, "GPU: not used, the product is made in double precision (DAMP 0.5 is below 0.7)"),
            (10, "TAKANAWA_DOUBLE is set", True, "GPU: not used, the product is made in double precision (TAKANAWA_DOUBLE is set)"),
            (10, None, False, "GPU: not used, the product is made in double precision (no C++ kernel for this input)")):
        say = Say().configure()
        gpu.begin()
        gpu.plan(cycles, reason, native, 5000, 10 ** 6, 6)
        assert say.informed == [text] and say.warned == []
        assert gpu.choose(5000, 10 ** 6, 2048, 6) is None
        gpu.finish()
    assert fake.count("cuInit") == 0 and fake.count("cuModuleLoadDataEx") == 0


def test_an_l_s_0_is_the_matrix_of_the_final_su_alone_and_the_line_waits_for_it(fake):
    """No cycle: the card is for the matrix of the final su (`choose_final`), and is opened for a structure that is big enough
    for that; the .lst says that it was used when the matrix is made (`final_done`), not when the run ends."""
    say = Say().configure()
    gpu.begin()
    gpu.plan(0, None, True, 5000, 10 ** 6, 6)
    assert gpu._thread is not None and say.informed == [] and gpu.PLAN.state is None
    made = gpu.choose_final(5000, 10 ** 6, 2048, 6)
    assert made is not None and gpu.PLAN.name == "NVIDIA Fake 1"
    gpu.end_cycles(None)
    assert say.informed == [] and gpu.PLAN.state is None            # (not "not used": the matrix is yet to come)
    gpu.final_done(True)
    assert say.informed == ["GPU: NVIDIA Fake 1 (product of the normal equations)"] and gpu.PLAN.state == "gpu"
    gpu.final_done(False)
    assert len(say.informed) == 1
    say = Say().configure()
    gpu.plan(0, None, True, 67, 1051, 6)                            # (small: the final su is made by the CPU)
    assert say.informed == [gpu.SMALL_LINE] and gpu.choose_final(67, 1051, 256, 6) is None
    say = Say().configure()
    gpu.plan(0, None, True, 5000, 10 ** 6, 6)
    gpu.final_done(False)                                           # (the matrix was made in double precision: said so)
    assert say.informed == ["GPU: not used, the matrix of the final su was made in double precision"]


def test_an_l_s_0_that_asks_for_no_su_of_the_final_matrix_has_nothing_for_the_card(fake):
    """No cycle and no su that only the matrix of the final structure gives (job._final_su_is_asked): the matrix is not made at all, the
    card is not asked and the .lst says what it said before the card could make that matrix; with cycles the argument is not looked at."""
    say = Say().configure()
    gpu.begin()
    gpu.plan(0, None, True, 5000, 10 ** 6, 6, final_su=False)
    assert say.informed == ["GPU: not used, there is no least-squares cycle (L.S. 0)"] and gpu.PLAN.state == "cpu" and say.warned == []
    assert gpu._thread is None and gpu.choose_final(5000, 10 ** 6, 2048, 6) is None
    assert fake.count("cuInit") == 0 and fake.count("cuModuleLoadDataEx") == 0
    gpu.finish()
    say = Say().configure()
    gpu.plan(10, None, True, 5000, 10 ** 6, 6, final_su=False)
    assert say.informed == [] and gpu.PLAN.state is None and gpu._thread is not None
    gpu.finish()


def test_the_final_su_of_a_run_with_cycles_uses_the_card_of_the_cycles_only(fake):
    say = Say().configure()
    gpu.plan(10, None, True, 5000, 10 ** 6, 6)
    assert gpu.choose_final(5000, 10 ** 6, 2048, 6) is None        # (the cycles have not used the card: the final su is double)
    gpu.PLAN.state = "gpu"
    made = gpu.choose_final(5000, 10 ** 6, 2048, 6)
    assert made is not None and gpu.choose_final(5000, 10 ** 6, 2048, 6) is made
    gpu.final_done(True)
    assert say.informed == [] and say.warned == []


def test_every_cycle_made_again_in_double_is_said_at_the_end(fake):
    say = Say().configure(always=True)
    gpu.end_cycles("cycle 1, column 3 of the float rows has a relative error of 1e-2")
    assert say.informed == ["GPU: not used, the product was made in double precision (cycle 1, column 3 of the float rows has "
                            "a relative error of 1e-2)"]
    say = Say().configure()
    gpu.plan(10, None, True, 2442, 200000, 6)
    gpu.choose(2442, 200000, 2048, 6)
    gpu.end_cycles("whatever")                      # the card made sums: nothing more to say
    assert len(say.informed) == 1


def test_where_there_is_no_card_even_l_s_0_says_so(monkeypatch):
    gpu_fake.reset_module(monkeypatch)
    monkeypatch.setattr(gpu, "_open_library", lambda: (_ for _ in ()).throw(OSError("macOS has no CUDA driver")))
    say = Say().configure()
    gpu.begin()
    gpu.plan(0, None, True, 5000, 10 ** 6, 6)
    assert say.informed == [] and say.warned == ["--gpu: no GPU used (macOS has no CUDA driver); the CPU does the work"]


def test_a_card_that_cannot_be_used_is_one_warning_and_the_cpu(fake):
    fake.max_ptx = (7, 0)
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 2442, 200000, 6)
    assert gpu.choose(2442, 200000, 2048, 6) is None
    assert len(say.warned) == 1 and "r525" in say.warned[0] and say.warned[0].startswith("--gpu: no GPU used (")
    assert say.warned[0].endswith("); the CPU does the work") and say.informed == []


# ---- the sums on the fake card, and the way back to the CPU

def cpu_sums(p, fo, make_rows, workers=3, block=64):
    return native_rows.normal_sums(p, fo, make_rows, workers, block, True)


@needs_cpu_kernel
@pytest.mark.parametrize("n, p, block", [(600, 130, 100), (257, 515, 128), (2048, 70, 2048), (37, 5, 16), (130, 1, 64)])
def test_the_sums_on_the_fake_card_are_the_cpus(monkeypatch, fake, n, p, block):
    """Whatever the numbers of rows and columns, the card's route is the CPU's: the sum of the products (to float's rounding)
    and yo and yc (the same bits: the CPU makes them in both routes); every block went to the card."""
    fo, make_rows = synthetic(n, p)
    cpu = cpu_sums(p, fo, make_rows, 2, block)
    reference = native_rows.normal_sums(p, fo, make_rows, 2, block, False)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    before = gpu.USED["blocks"]
    on_gpu = native_rows.normal_sums(p, fo, make_rows, 3, block, True)
    assert gpu.USED["blocks"] - before == (n + block - 1) // block
    assert on_gpu[0].shape == cpu[0].shape == (p * (p + 1) // 2,)        # the packed upper triangle, as on the CPU
    assert scaled_error(on_gpu[0], reference[0]) < 1e-5 and scaled_error(cpu[0], reference[0]) < 1e-5
    for a, b in zip(on_gpu[1:], cpu[1:]):
        assert a.tobytes() == b.tobytes()


@needs_cpu_kernel
def test_a_block_beyond_floats_range_is_added_in_double_on_the_fake_card(monkeypatch, fake):
    fo, base = synthetic(900, 90)
    state = {"raised": 0}

    def make_rows(start, end, design):
        if start == 300 and design.dtype == np.float32:
            state["raised"] += 1
            raise native_rows.FloatRange(end - start)
        return base(start, end, design)
    cpu = cpu_sums(90, fo, make_rows, 2, 100)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    runs = [native_rows.normal_sums(90, fo, make_rows, workers, 100, True) for workers in (1, 4, 4)]
    assert state["raised"] == 1 + 3
    assert runs[0][0].tobytes() == runs[1][0].tobytes() == runs[2][0].tobytes()
    assert scaled_error(runs[0][0], cpu[0]) < 1e-5
    assert gpu.USED["blocks in double"] >= 3


@needs_cpu_kernel
def test_the_card_that_fails_at_the_start_leaves_the_cpu_result_as_it_was(monkeypatch, fake):
    """No memory for the sum D (the first allocation of the card fails): one warning, the card is not used again, and the sums are
    those of the CPU, bit for bit."""
    fo, make_rows = synthetic(300, 40)
    expected = cpu_sums(40, fo, make_rows, 3, 64)
    fake.fail("cuMemAlloc_v2", after=0, code=2)
    say = Say().configure(always=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    got = native_rows.normal_sums(40, fo, make_rows, 3, 64, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and "out of memory" in say.warned[0] and say.warned[0].startswith("--gpu: no GPU used (")
    again = native_rows.normal_sums(40, fo, make_rows, 3, 64, True)      # (the next cycle: no second warning, the CPU)
    assert again[0].tobytes() == expected[0].tobytes() and len(say.warned) == 1
    assert fake.bytes_held() == 0


@needs_cpu_kernel
@pytest.mark.parametrize("name, after, code", [("cuMemAlloc_v2", 1, 2), ("cuMemHostAlloc", 0, 2), ("cuLaunchKernel", 3, 719),
                                               ("cuMemcpyHtoDAsync_v2", 4, 719), ("cuEventRecord", 7, 719),
                                               ("cuMemcpyDtoHAsync_v2", 0, 719), ("cuMemcpyDtoHAsync_v2", 1, 719)])
def test_a_failure_in_the_middle_of_a_sum_is_the_cpu_result_and_one_line(monkeypatch, fake, name, after, code):
    """A command of the driver that fails when some blocks are done (an allocation of a slot, a copy, a launch, the copy of the
    sum back): the card is given back, one line says what happened (and in which cycle), and the sum is the CPU's, bit for bit."""
    fo, make_rows = synthetic(1200, 40)
    expected = cpu_sums(40, fo, make_rows, 3, 100)
    # (`cuMemcpyDtoH_v2` is also what reads the launch shape of the kernel, once: that call is let through)
    fake.fail(name, after=after + (1 if name == "cuMemcpyDtoH_v2" else 0), code=code)
    say = Say().configure(always=True)
    gpu.PLAN.sums = 3                                   # (the third cycle)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    got = native_rows.normal_sums(40, fo, make_rows, 3, 100, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and "failed in the product of cycle 4" in say.warned[0]
    assert say.warned[0].endswith("; the CPU does the rest of the work")
    assert fake.bytes_held() == 0 and gpu._device is None
    assert gpu.unavailable() is not None and gpu.unavailable() in say.warned[0]       # not tried again in this process


@needs_cpu_kernel
def test_no_memory_for_the_scratch_of_a_block_made_again_in_double_is_the_cpu_result(monkeypatch, fake):
    """The sum D and the first slot are made (two allocations of the card), and then a block leaves float's range: the card has
    no memory for its double product (the third allocation fails): the card is given back and the sum is the CPU's, bit for bit.
    One thread, so that the allocations are in this order whatever the machine does."""
    fo, base = synthetic(900, 90)

    def make_rows(start, end, design):
        if start == 300 and design.dtype == np.float32:
            raise native_rows.FloatRange(end - start)
        return base(start, end, design)
    expected = cpu_sums(90, fo, make_rows, 1, 100)
    fake.fail("cuMemAlloc_v2", after=2, code=2)
    say = Say().configure(always=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    got = native_rows.normal_sums(90, fo, make_rows, 1, 100, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and "cuMemAlloc" in say.warned[0] and "out of memory" in say.warned[0]
    assert fake.bytes_held() == 0


@needs_cpu_kernel
def test_a_card_that_stops_answering_in_the_middle_leaves_the_cpu_result(monkeypatch, fake):
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.3)
    fo, make_rows = synthetic(1200, 40)
    expected = cpu_sums(40, fo, make_rows, 3, 100)
    fake.stuck("cuStreamQuery")                          # the end of the sum is never reached
    fake.leaks = True
    say = Say().configure(always=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    started = time.perf_counter()
    got = native_rows.normal_sums(40, fo, make_rows, 3, 100, True)
    assert time.perf_counter() - started < 5
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and "did not finish" in say.warned[0]


@needs_cpu_kernel
@pytest.mark.parametrize("error", [KeyboardInterrupt, ValueError])
def test_an_exception_in_a_block_gives_the_card_back_in_a_usable_state_on_the_fake_card(monkeypatch, fake, error):
    """Ctrl-C (KeyboardInterrupt in the thread that is making a block) or any error of the rows stops the sum: the exception
    comes out, the slots are free again, nothing is left running, and the next sum is right."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    fo, base = synthetic(900, 90)

    def make_rows(start, end, design):
        if start == 500:
            raise error("a block that fails")
        return base(start, end, design)
    with pytest.raises(error):
        native_rows.normal_sums(90, fo, make_rows, 3, 100, True)
    good = native_rows.normal_sums(90, fo, base, 3, 100, True)
    again = native_rows.normal_sums(90, fo, base, 1, 100, True)
    assert good[0].tobytes() == again[0].tobytes()


def test_an_existing_product_is_kept_and_a_different_one_replaces_it(fake):
    first = gpu.product(60, 64, 2)
    assert gpu.product(60, 64, 2) is first
    second = gpu.product(70, 64, 2)
    assert second is not first and first.closed and len(gpu.device().products) == 1


# ---- the review of the product: the memory of a product that is replaced, the cards after one that cannot be opened, what is
# ---- given back after an error, exceptions that are not the driver's answers, the sums that are not finite, a card that is slow

def test_a_product_that_cannot_be_used_again_is_closed_before_the_free_memory_is_measured(fake):
    """L.S. n nrf with a late ANIS: p grows in the middle of a run, and the card has room for the new product only when the old one
    has been given back (the free memory is what the old product leaves)."""
    rows, workers, p1, p2 = 256, 2, 2000, 2200
    fake.devices[:] = [gpu_fake.card("Tight", free=gpu.memory_needed(p2, rows, workers) + 10 * 2 ** 20)]
    first = gpu.product(p1, rows, workers)
    assert fake.devices[0]["free"] - fake.bytes_held() < gpu.memory_needed(p2, rows, workers)       # (with the old one kept: not enough)
    second = gpu.product(p2, rows, workers)
    assert second.p == p2 and first.closed and gpu.device().products == [second]
    assert fake.bytes_held() == 8 * gpu.band_elements(p2)


def test_a_card_that_does_not_answer_when_an_old_product_is_given_back_gets_no_new_one(monkeypatch, fake):
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.2)
    gpu.product(60, 64, 2).start()
    fake.stuck("cuStreamQuery")
    fake.leaks = True
    asked = fake.count("cuMemAlloc_v2"), fake.count("cuMemGetInfo_v2")
    with pytest.raises(gpu.GpuError, match="did not answer"):
        gpu.product(90, 64, 2)
    assert (fake.count("cuMemAlloc_v2"), fake.count("cuMemGetInfo_v2")) == asked


def test_a_card_that_stops_to_answer_while_it_is_given_back_is_asked_nothing_more(monkeypatch, fake):
    """The queues end with an error (no wait), and then a product does not get an answer: the calls that may hang are left out."""
    made = gpu.product(60, 64, 2)
    device = made.device
    monkeypatch.setattr(device, "wait_for_the_queues", lambda: None)
    monkeypatch.setattr(made, "close", lambda: setattr(device, "hung", True))
    fake.leaks = True
    device.close()
    for name in ("cuStreamDestroy_v2", "cuModuleUnload", "cuDevicePrimaryCtxRelease_v2"):
        assert fake.count(name) == 0


def test_the_slots_that_are_counted_are_no_more_than_the_blocks(fake):
    """A block takes one slot at most: a structure of one block asks for one slot, not for two."""
    p, rows = 500, 256
    sum_and_scratch = 8 * gpu.band_elements(p) + 8 * 128 * p + gpu_solve.scratch_needed(p)
    assert gpu.memory_needed(p, rows, 6, 3) == gpu.memory_needed(p, rows, 6, 2) == sum_and_scratch + 2 * 4 * rows * p + gpu.HEADROOM
    assert gpu.memory_needed(p, rows, 6, 100) == gpu.memory_needed(p, rows, 6) == sum_and_scratch + 2 * 4 * rows * p + gpu.HEADROOM
    assert gpu.memory_needed(p, rows, 6, 1) == sum_and_scratch + 4 * rows * p + gpu.HEADROOM
    assert gpu.memory_needed(p, rows, 6, 0) == gpu.memory_needed(p, rows, 6, 1)
    # `choose` gives the number of blocks of the structure: 200 measurements are one block of 2048 rows, 3000 are two
    rows = 2048
    fake.devices[:] = [gpu_fake.card("Tight", free=gpu.memory_needed(p, rows, 6, 1) + 2 ** 20)]
    say = Say().configure(always=True)
    assert gpu.choose(p, 200, rows, 6) is not None and say.warned == []
    gpu.release()
    assert gpu.choose(p, 3000, rows, 6) is None and "MiB are needed" in say.warned[0]


def test_a_third_card_is_tried_when_the_second_cannot_be_opened(fake):
    """The first card has not the memory, the second cannot be opened (another program holds it): the third is the one, and the card
    is not given up for good because one of the cards failed."""
    fake.devices[:] = [gpu_fake.card("Best", sms=40, free=100 * 2 ** 20), gpu_fake.card("Second", sms=30, retain_error=304),
                       gpu_fake.card("Third", sms=20)]
    made = gpu.product(500, 256, 4)
    assert names(made.device) == "Third" and gpu.unavailable() is None
    assert fake.retained[0] == 0 and fake.retained[2] == 1
    fake.devices[2]["free"] = 50 * 2 ** 20
    gpu.release()
    with pytest.raises(gpu.GpuError) as caught:
        gpu.product(500, 256, 4)
    assert all(name in str(caught.value) for name in ("Best", "Second", "Third"))
    assert gpu.unavailable() is None


def test_the_queue_is_not_waited_for_after_an_error_and_everything_is_given_back(fake):
    """The query of a stream answers an error (the card is not running its queue): the wait ends, the buffers, the streams, the
    module and the primary context are given back all the same."""
    made = gpu.product(60, 64, 2)
    made.start()
    slot = made.take()
    slot.host[:10] = 1.0
    made.add(slot, 10)
    fake.fail("cuStreamQuery", after=0, code=719)
    gpu.release()
    fake.queues.clear()                     # (a card that answers an error runs nothing of what is queued)
    fake.violations.clear()
    assert fake.bytes_held() == 0 and fake.retained[0] == 0 and gpu._device is None
    assert fake.count("cuStreamDestroy_v2") == 2 and fake.count("cuModuleUnload") == 1


def test_after_an_error_that_fails_every_call_each_buffer_and_the_context_are_still_given_back_one_call_at_a_time(fake):
    """A launch failure breaks the context: every call that follows answers it.  `close` must not stop at the first answer: each
    free, each destroy, the unload and the release of the primary context are called (the last one always)."""
    made = gpu.product(60, 64, 2)
    made.start()
    for _ in range(3):
        slot = made.take()
        slot.host[:10] = 1.0
        made.add(slot, 10)
    fake.fail("cuLaunchKernel", after=0, code=719, sticky=True)
    slot = made.take()
    with pytest.raises(gpu.GpuError, match="CUDA_ERROR_LAUNCH_FAILED"):
        made.add(slot, 10)
    fake.leaks = True                       # (nothing is freed under a broken context: that is the card's)
    before = {name: fake.count(name) for name in ("cuMemFree_v2", "cuMemFreeHost", "cuEventDestroy_v2", "cuStreamDestroy_v2",
                                                 "cuModuleUnload", "cuDevicePrimaryCtxRelease_v2")}
    gpu.release()
    assert gpu._device is None and made.closed
    after = {name: fake.count(name) - before[name] for name in before}
    assert after["cuMemFree_v2"] == fake.count("cuMemAlloc_v2") and after["cuMemFreeHost"] == fake.count("cuMemHostAlloc")
    assert after["cuEventDestroy_v2"] == fake.count("cuEventCreate") and after["cuStreamDestroy_v2"] == 2
    assert after["cuModuleUnload"] == 1 and after["cuDevicePrimaryCtxRelease_v2"] == 1
    fake.violations.clear()


def test_a_call_that_raises_while_giving_back_does_not_stop_the_rest(fake):
    made = gpu.product(60, 64, 2)
    made.start()
    slot = made.take()
    fake.raises("cuMemFree_v2", OSError("bad address"), after=0)
    gpu.release()
    assert fake.count("cuMemFree_v2") == 2 and fake.count("cuMemFreeHost") == 1 and fake.retained[0] == 0
    fake.leaks = True


def test_a_failed_wait_of_the_product_alone_gives_the_buffers_back_too(fake):
    made = gpu.product(60, 64, 2)
    slot = made.take()
    fake.fail("cuStreamQuery", after=0, code=719)
    made.close()
    assert made.closed and fake.count("cuMemFree_v2") == 2 and fake.count("cuMemFreeHost") == 1 and gpu.device().products == []
    fake.fail("cuStreamQuery", after=10 ** 6)


def test_an_abandoned_product_does_not_wait_for_a_card_that_did_not_answer(fake):
    made = gpu.product(60, 64, 2)
    slot = made.take()
    slot.busy = True
    made.device.hung = True
    queries = fake.count("cuStreamQuery")
    made.abandon()
    assert fake.count("cuStreamQuery") == queries and not slot.busy and slot in made.idle
    made.device.hung = False
    made.abandon()
    assert fake.count("cuStreamQuery") == queries + 2


# ---- what is not the driver's answer is a reason not to use the card too

def test_a_driver_that_has_not_the_functions_is_too_old(monkeypatch):
    """"undefined symbol": a driver older than CUDA 11 has no cuDevicePrimaryCtxSetFlags_v2: the reason says that the driver is too
    old, not the name of a symbol of a library."""
    gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(missing=("cuDevicePrimaryCtxSetFlags_v2",)))
    reason = gpu.unavailable()
    assert "too old" in reason and "cuDevicePrimaryCtxSetFlags_v2" in reason and "r525" in reason and "\n" not in reason
    say = Say().configure()
    gpu.begin()
    gpu.plan(10, None, True, 2442, 200000, 6)
    assert len(say.warned) == 1 and "too old" in say.warned[0]


def test_a_name_that_is_not_utf8_is_shown_with_a_replacement(fake):
    fake.devices[:] = [gpu_fake.card(b"NVIDIA \xff\xfe Card")]
    say = Say().configure(always=True)
    made = gpu.choose(2442, 200000, 2048, 6)
    assert made is not None
    gpu.made_on_card(made)
    gpu.cycle_made(True)
    assert say.informed == ["GPU: NVIDIA \ufffd\ufffd Card (product of the normal equations)"] and say.warned == []


def test_the_log_of_the_jit_is_one_line_of_limited_length(monkeypatch, fake):
    def refuses(self, out, image, count, options, values):
        log = b"ptxas error   : Entry function 'tk_product_upper' uses too much shared data\nptxas fatal   : aborted \xff" + b" x" * 400
        ctypes.memmove(values[2], log, len(log))
        return gpu.CUDA_ERROR_INVALID_PTX
    monkeypatch.setattr(type(fake), "_cuModuleLoadDataEx", refuses)
    reason = gpu.unavailable()
    assert reason is None
    with pytest.raises(gpu.GpuError) as caught:
        gpu.device()
    text = str(caught.value)
    assert "\n" not in text and "CUDA_ERROR_INVALID_PTX" in text and "ptxas error" in text and len(text) < 350
    assert text.endswith("...") and fake.retained[0] == 0


def test_a_kernel_file_that_cannot_be_read_is_a_reason_and_the_cpu(monkeypatch, fake):
    real = gpu.Path.read_bytes

    def refuses(self):
        if self.name == "product.ptx":
            raise PermissionError(13, "Permission denied")
        return real(self)
    monkeypatch.setattr(gpu.Path, "read_bytes", refuses)
    say = Say().configure(always=True)
    assert gpu.choose(2442, 200000, 2048, 6) is None
    assert len(say.warned) == 1 and "the kernel (product.ptx) cannot be read: Permission denied" in say.warned[0]
    assert fake.retained[0] == 0


def test_a_thread_that_cannot_be_made_is_no_reason_not_to_use_the_card(monkeypatch, fake):
    """The system has no thread for the start of the card: the first sum opens it, in its own thread, and waits."""
    real = threading.Thread.start

    def refuses(self):
        if self.name == "takanawa-gpu-start":
            raise RuntimeError("can't start new thread")
        return real(self)
    monkeypatch.setattr(threading.Thread, "start", refuses)
    say = Say().configure()
    gpu.begin("card")
    gpu.plan(10, None, True, 2442, 200000, 6)
    assert gpu._thread is None
    assert gpu.choose(2442, 200000, 2048, 6) is not None and say.warned == []


@needs_cpu_kernel
@pytest.mark.parametrize("name, after, error", [
    ("cuMemAlloc_v2", 1, ctypes.ArgumentError("argument 2: OverflowError: int too long to convert")),
    ("cuMemHostAlloc", 0, MemoryError()),
    ("cuLaunchKernel", 2, OSError("exception: access violation reading 0x0000000000000008")),
    ("cuMemcpyHtoDAsync_v2", 3, UnicodeDecodeError("utf-8", b"\xff", 0, 1, "invalid start byte")),
    ("cuEventRecord", 5, ValueError("ctypes object is deleted")),
    ("cuStreamQuery", 0, OSError("the driver went away")),
    ("cuMemcpyDtoHAsync_v2", 1, TypeError("wrong type")),
    ("cuGetErrorName", 0, UnicodeDecodeError("utf-8", b"\xff", 0, 1, "invalid start byte"))])
def test_an_exception_of_the_driver_side_that_is_not_a_gpu_error_is_the_cpu_result_and_one_line(monkeypatch, fake, name, after, error):
    """The calls of the driver can raise what ctypes raises (a bad argument, an access violation), and what decoding a text of the
    driver raises: the sum is the CPU's, bit for bit, and one line says what happened."""
    fo, make_rows = synthetic(1200, 40)
    expected = cpu_sums(40, fo, make_rows, 3, 100)
    if name == "cuGetErrorName":            # (the text of an error of the driver that cannot be decoded)
        fake.fail("cuLaunchKernel", after=2, code=719)
    fake.raises(name, error, after=after)
    say = Say().configure(always=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    got = native_rows.normal_sums(40, fo, make_rows, 3, 100, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and say.warned[0].endswith("; the CPU does the rest of the work")
    assert type(error).__name__ in say.warned[0]
    assert gpu._device is None and gpu.unavailable() is not None
    fake.queues.clear()
    fake.violations.clear()
    fake.leaks = True


@needs_cpu_kernel
def test_an_exception_while_the_card_is_opened_is_one_warning_and_the_cpu(monkeypatch, fake):
    fo, make_rows = synthetic(300, 40)
    expected = cpu_sums(40, fo, make_rows, 3, 64)
    fake.raises("cuModuleLoadDataEx", OSError("bad address"))
    say = Say().configure(always=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    got = native_rows.normal_sums(40, fo, make_rows, 3, 64, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and say.warned[0].startswith("--gpu: no GPU used (") and "OSError: bad address" in say.warned[0]
    assert fake.retained.get(0, 0) == 0


# ---- the sums of the card that are not finite

def test_sums_of_the_card_that_are_not_finite_where_those_of_the_cpu_are_finite_are_the_cards_doing(fake):
    say = Say().configure(always=True)
    gpu.PLAN.sums = 2
    assert gpu.choose(60, 3000, 64, 2) is not None
    gpu.not_finite(True)
    assert len(say.warned) == 1 and say.warned[0] == (
        "--gpu: the GPU failed in the product of cycle 3 (the sums of the GPU were not finite, those of the CPU are); "
        "the CPU does the rest of the work")
    assert gpu._device is None and gpu.choose(60, 3000, 64, 2) is None and len(say.warned) == 1


def test_sums_that_are_not_finite_on_the_cpu_either_are_the_inputs_and_the_card_is_not_blamed(fake):
    """In the first cycle the .lst says that the card was not used (it was not said to have been); in a later one, where it was said,
    nothing more is said."""
    say = Say().configure(always=True)
    made = gpu.choose(60, 3000, 64, 2)
    assert made is not None
    gpu.made_on_card(made)
    gpu.not_finite(False)
    assert say.warned == [] and gpu._device is None and gpu.PLAN.state == "cpu"
    assert say.informed == ["GPU: not used, the product was made in double precision (the sums in single precision are not finite)"]
    gpu.cycle_made(False)
    assert gpu.choose(60, 3000, 64, 2) is None and say.warned == [] and len(say.informed) == 1
    say = Say().configure(always=True)
    made = gpu.choose(60, 3000, 64, 2)
    gpu.made_on_card(made)
    gpu.cycle_made(True)
    assert gpu.PLAN.state == "gpu"
    gpu.not_finite(False)                           # (a later cycle: the line that says that the card was used stays)
    assert say.warned == [] and say.informed == ["GPU: NVIDIA Fake 1 (product of the normal equations)"] and gpu.PLAN.state == "cpu"


@needs_cpu_kernel
def test_the_card_that_answers_nan_is_told_by_the_cpu_s_sums(monkeypatch, fake):
    """native_rows.build compares: the card's sums are not finite, the CPU's are: that is the card's, and the CPU's are the cycle's
    (`gpu.not_finite`); here the same call of `build` is the helper `finite`."""
    fo, make_rows = synthetic(400, 30)
    expected = cpu_sums(30, fo, make_rows, 3, 100)
    fake.poison = lambda sums: sums.__setitem__((0, 0), float("nan"))
    say = Say().configure(always=True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    on_card = native_rows.normal_sums(30, fo, make_rows, 3, 100, True)
    assert gpu.PLAN.on_card and not native_rows._finite(on_card)
    again = native_rows.normal_sums(30, fo, make_rows, 3, 100, True, card=False)
    assert native_rows._finite(again) and all(a.tobytes() == b.tobytes() for a, b in zip(again, expected))
    gpu.not_finite(native_rows._finite(again))
    assert len(say.warned) == 1 and "the sums of the GPU were not finite" in say.warned[0]


def test_the_lazy_card_runs_nothing_until_it_is_asked(monkeypatch):
    """The fake that is slow to start is slow: the copy, the kernel and the memset are queued, and `finish` (a query of the streams)
    is what runs them, in the order of the events; the fake itself is guarded here, so that the tests that use it can be trusted."""
    fake = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(lazy=True))
    made = gpu.product(8, 16, 2)
    made.start()
    slot = made.take()
    slot.host[:4] = 1.0
    made.add(slot, 4)
    assert fake.launched == 0 and any(fake.queues.values())
    slot.host[:4] = 2.0                         # written again before the copy ran: the card reads this
    out = np.empty((8, 8))
    made.finish(out)
    assert fake.launched == 1 and out[0, 0] == 16.0 and not any(fake.queues.values())
    gpu_fake.close(fake)


@pytest.mark.parametrize("p, rows, band", [(37, 32, 0), (37, 4, 0), (1, 32, 0), (64, 32, 0), (50, 33, 0), (37, 2, 1), (37, 2, 8 * 37 * 5),
                                          (37, 3, 8 * 37 * 37), (1, 2, 8)])
def test_the_sum_comes_from_the_card_in_bands_of_rows_as_the_packed_triangle_of_the_whole(monkeypatch, fake, p, rows, band):
    """`finish` into a packed array (the CPU's form: no p x p matrix on the host) takes D in bands of rows: the same numbers as the
    whole of D, upper triangle by rows.  A slot of 4 or more rows has two bands of rows / 4 rows in its page-locked memory, one is
    copied while the one before is packed (5 bands of 8 rows here, with a last band that is shorter, and one band); a smaller slot
    leaves it to bands of BAND_BYTES of pageable memory (`band` bytes: a row at a time, five rows, all of D)."""
    made = gpu.product(p, rows, 2)
    made.start()
    slot = made.take()
    slot.host[:] = np.random.default_rng(5).standard_normal((rows, p)).astype(np.float32)
    made.add(slot, rows)
    dense = np.empty((p, p))
    made.finish(dense)
    assert dense[0, 0] != 0.0
    if band:
        monkeypatch.setattr(gpu, "BAND_BYTES", band)
    packed = np.full(p * (p + 1) // 2, np.nan)
    before = fake.count("cuMemcpyDtoHAsync_v2")
    made.finish(packed)
    assert np.array_equal(packed, dense[np.triu_indices(p)])
    assert fake.count("cuMemcpyDtoHAsync_v2") - before == (-(-p // (rows // 4)) if rows >= 4 else 0)      # (the bands of the slot's memory)


# ---- the card itself (where there is one)

@needs_gpu
@needs_cpu_kernel
@pytest.mark.parametrize("n, p, block", [(600, 130, 100), (257, 515, 128), (2048, 70, 2048), (37, 5, 16), (130, 1, 64)])
def test_the_product_on_the_gpu_is_that_of_the_cpu(monkeypatch, n, p, block):
    """Odd numbers of rows and columns (a tile reaches over the edge), a block of 2048 rows, one column: the sums are those of
    the CPU's float32 route to a few float rounding errors (1e-5 of sqrt(ref_ii ref_jj)), and the double product is the reference."""
    fo, make_rows = synthetic(n, p)
    cpu = native_rows.normal_sums(p, fo, make_rows, 2, block, True)
    reference = native_rows.normal_sums(p, fo, make_rows, 2, block, False)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    before = gpu.USED["blocks"]
    on_gpu = native_rows.normal_sums(p, fo, make_rows, 3, block, True)
    assert gpu.USED["blocks"] - before == (n + block - 1) // block          # the blocks went to the card
    assert on_gpu[0].shape == cpu[0].shape == (p * (p + 1) // 2,)           # the packed upper triangle, as on the CPU
    assert scaled_error(on_gpu[0], reference[0]) < 1e-5
    assert scaled_error(on_gpu[0], reference[0]) < 4 * max(scaled_error(cpu[0], reference[0]), 1e-7)
    for a, b in zip(on_gpu[1:], cpu[1:]):
        assert a.tobytes() == b.tobytes()           # yo and yc are made by the CPU in both routes


@needs_gpu
@needs_cpu_kernel
def test_the_same_bits_for_any_number_of_threads_and_every_run(monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    fo, make_rows = synthetic(1500, 300)
    first = native_rows.normal_sums(300, fo, make_rows, 1, 128, True)
    for workers in (1, 2, 3, 6, 6):
        again = native_rows.normal_sums(300, fo, make_rows, workers, 128, True)
        for a, b in zip(again, first):
            assert a.tobytes() == b.tobytes()


@needs_gpu
@needs_cpu_kernel
def test_a_block_beyond_floats_range_is_added_in_double_in_its_place(monkeypatch):
    """One block is made again in double (FloatRange): its product is added to the sum on the card, in the order of the blocks,
    and the result is deterministic and close to the CPU's."""
    fo, base = synthetic(900, 90)
    state = {"raised": 0}

    def make_rows(start, end, design):
        if start == 300 and design.dtype == np.float32:
            state["raised"] += 1
            raise native_rows.FloatRange(end - start)
        return base(start, end, design)
    cpu = native_rows.normal_sums(90, fo, make_rows, 2, 100, True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    runs = [native_rows.normal_sums(90, fo, make_rows, workers, 100, True) for workers in (1, 4, 4)]
    assert state["raised"] == 1 + 3                 # once in the CPU's run, once in each of the three of the GPU
    assert runs[0][0].tobytes() == runs[1][0].tobytes() == runs[2][0].tobytes()
    assert scaled_error(runs[0][0], cpu[0]) < 1e-5


def add_double_before(self, matrix):
    """`Product.add_double` as it was: each band of the matrix is copied by `cuMemcpyHtoD`, in the legacy stream."""
    d, drv, p = self.device, self.device.drv, self.p
    d.bind()
    if not self.scratch:
        self.scratch = d.alloc(8 * gpu.TILE_ROWS * p)
    for first in range(0, p, gpu.TILE_ROWS):
        count = min(gpu.TILE_ROWS, p - first)
        drv.check(drv.cuMemcpyHtoD_v2(self.scratch, gpu._address(matrix[first:first + count]), 8 * count * p), "cuMemcpyHtoD")
        d.launch(d.add_band_double, ((count * p + 255) // 256, 1, 1), (256, 1, 1),
                 [gpu._dev_ptr(self.d_pointer), gpu._dev_ptr(self.scratch), gpu._c_int(first), gpu._c_int(count), gpu._c_int(p)],
                 d.compute_stream)
        d.synchronize(d.compute_stream)


def sum_of_a_double_block(monkeypatch, method=None):
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(lazy=True, delay_pageable=True))
    if method is not None:
        monkeypatch.setattr(gpu.Product, "add_double", method)
    made = gpu.product(60, 64, 2)
    matrix = np.arange(3600.0).reshape(60, 60) + 1.0
    made.start()
    made.add_double(matrix)
    out = np.empty((60, 60))
    made.finish(out)
    gpu_fake.close(driver)
    return driver, out, np.triu(matrix)


def test_a_block_made_in_double_is_copied_in_the_stream_of_its_kernel(monkeypatch):
    """A copy from pageable memory (`cuMemcpyHtoD`) returns when the bytes are in the driver's staging memory and is not ordered with a
    stream made with CU_STREAM_NON_BLOCKING (Driver API, "API synchronization behavior"): `add_double` queues the copy in the stream of
    its kernel (a driver whose DMA lands late shows it)."""
    driver, out, expected = sum_of_a_double_block(monkeypatch)
    assert driver.count("cuMemcpyHtoD_v2") == 0 and np.array_equal(out, expected)


def test_the_driver_that_lands_a_copy_late_shows_the_form_of_add_double_that_was(monkeypatch):
    driver, out, expected = sum_of_a_double_block(monkeypatch, add_double_before)
    assert driver.count("cuMemcpyHtoD_v2") == 1 and not np.array_equal(out, expected)


@needs_gpu
@needs_cpu_kernel
def test_an_exception_in_a_block_gives_the_card_back_in_a_usable_state(monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    fo, base = synthetic(900, 90)

    def make_rows(start, end, design):
        if start == 500:
            raise ValueError("a block that fails")
        return base(start, end, design)
    with pytest.raises(ValueError):
        native_rows.normal_sums(90, fo, make_rows, 3, 100, True)
    good = native_rows.normal_sums(90, fo, base, 3, 100, True)
    again = native_rows.normal_sums(90, fo, base, 1, 100, True)
    assert good[0].tobytes() == again[0].tobytes()


@needs_gpu
@needs_cpu_kernel
@pytest.mark.parametrize("name, after", [("cuMemAlloc_v2", 1), ("cuLaunchKernel", 4), ("cuMemHostAlloc", 0)])
def test_a_command_of_the_real_driver_that_fails_is_the_cpu_result(monkeypatch, name, after):
    """The same as with the fake card, on the real one: the function of the driver is replaced by one that answers
    CUDA_ERROR_OUT_OF_MEMORY / a launch failure after a number of calls (the sums that follow are the CPU's)."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    fo, make_rows = synthetic(1200, 40)
    monkeypatch.delenv("TAKANAWA_GPU")
    expected = native_rows.normal_sums(40, fo, make_rows, 3, 100, True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    gpu.release()
    drv = gpu.driver()
    real = getattr(drv, name)
    counter = {"n": 0}

    def flaky(*args):
        counter["n"] += 1
        return 2 if counter["n"] > after else real(*args)
    monkeypatch.setattr(drv, name, flaky)
    say = Say().configure(always=True)
    got = native_rows.normal_sums(40, fo, make_rows, 3, 100, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()
    assert len(say.warned) == 1 and "failed in the product" in say.warned[0]
    monkeypatch.setattr(drv, name, real)
    gpu.enable()
    free_after = gpu.device().memory()[0]
    gpu.release()
    assert free_after > 2 ** 30


@needs_gpu
def test_release_returns_the_memory_and_the_context():
    """Everything that the card was given is taken back by `release`: the free memory is the same after a second start."""
    gpu.release()
    device = gpu.device()
    free_at_start = device.memory()[0]
    product = gpu.product(2000, 512)
    slots = [product.take() for _ in range(3)]
    assert device.memory()[0] < free_at_start - 3 * 4 * 512 * 2000
    assert all(slot.host.shape == (512, 2000) for slot in slots)
    gpu.release()
    assert device.closed and device.products == []
    second = gpu.device()
    assert second is not device
    assert abs(second.memory()[0] - free_at_start) < 16 * 2 ** 20       # the context is the same size; nothing of the first is left
    gpu.release()


@needs_gpu
def test_the_kernel_says_how_to_launch_it_and_the_best_device_is_chosen():
    device = gpu.device()
    assert device.threads in (256, 512) and device.tile_rows == 128 and device.tile_columns in (64, 128)
    best = gpu.best_device()
    assert best is not None and best.capability >= (6, 1)
    assert best.gflops > 0 and best.total_memory > 2 ** 30
    gpu.release()
