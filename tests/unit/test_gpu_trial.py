"""The product of the normal equations on the GPU (gpu.py, native/product.cu, native_rows.normal_sums_gpu; the trial of
docs/findings/gpu.md, switched on by TAKANAWA_GPU_TRIAL).

The first part runs where there is no GPU: the module imports, says why a GPU cannot be used, and the trial is not entered
without the environment variable (and not when the GPU cannot be used).  The second part runs only where the driver and the
kernel (scripts/build_ptx.sh) are there: the product against the double product, the same bits for any number of threads and
for every run, a block of rows beyond float's range, and giving the memory back."""

import ctypes
import sys

import numpy as np
import pytest

from takanawa import blas, gpu, native_rows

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
    """The largest difference over the upper triangle, in units of sqrt(ref_ii ref_jj)."""
    scale = np.sqrt(np.abs(np.diag(reference)))
    return float(np.max(np.triu(np.abs(x - reference) / np.maximum(np.outer(scale, scale), 1e-300))))


def test_the_module_imports_and_gives_a_reason(monkeypatch):
    """Without a driver the reason is a sentence for the user, not an exception."""
    assert gpu.unavailable() is None or isinstance(gpu.unavailable(), str)
    monkeypatch.setattr(gpu, "_driver", None)
    monkeypatch.setattr(gpu, "_driver_reason", None)

    def missing(name, *args, **kwargs):
        raise OSError("%s: cannot open shared object file" % name)
    monkeypatch.setattr(ctypes, "CDLL", missing)
    monkeypatch.setattr(sys, "platform", "linux")
    reason = gpu.unavailable()
    assert "NVIDIA driver" in reason and "libcuda.so.1" in reason
    with pytest.raises(gpu.GpuError):
        gpu.driver()
    monkeypatch.setattr(gpu, "_driver_reason", None)
    monkeypatch.setattr(sys, "platform", "darwin")
    assert "macOS" in gpu.unavailable()
    monkeypatch.setattr(gpu, "_driver_reason", None)
    monkeypatch.setattr(sys, "platform", "win32")
    assert "nvcuda.dll" in gpu.unavailable()


def test_the_cuda_functions_are_declared_with_their_types():
    """Every function of the driver has argument types (a 64-bit pointer is never cut to an int): the table is complete."""
    assert all(isinstance(types, list) for types in gpu._FUNCTIONS.values())
    assert gpu._dev_ptr is ctypes.c_uint64
    for name in ("cuMemAlloc_v2", "cuMemFree_v2", "cuMemcpyHtoDAsync_v2", "cuDeviceTotalMem_v2", "cuMemGetInfo_v2",
                 "cuDevicePrimaryCtxRelease_v2", "cuStreamDestroy_v2", "cuEventDestroy_v2"):
        assert name in gpu._FUNCTIONS            # the versioned names of the symbols (cuda.h), not the macros' short ones


@needs_cpu_kernel
def test_the_trial_is_not_entered_without_the_variable(monkeypatch):
    fo, make_rows = synthetic(300, 40)

    def refuse(*args, **kwargs):
        raise AssertionError("the GPU path was entered")
    monkeypatch.setattr(native_rows, "normal_sums_gpu", refuse)
    monkeypatch.delenv("TAKANAWA_GPU_TRIAL", raising=False)
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "0")
    native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "1")
    with pytest.raises(AssertionError):
        native_rows.normal_sums(40, fo, make_rows, 2, 64, True)
    native_rows.normal_sums(40, fo, make_rows, 2, 64, False)       # double precision: never on the GPU


def test_a_failure_in_the_middle_is_not_tried_again(monkeypatch):
    """After a failure of the driver the card is not used again in the process (`disable`), and the reason is what
    `unavailable()` says; `enable` takes it back."""
    monkeypatch.setattr(gpu, "_disabled", None)
    gpu.disable("the card went away")
    assert gpu.unavailable() == "the card went away"
    with pytest.raises(gpu.GpuError, match="went away"):
        gpu.device()
    gpu.enable()
    assert gpu.unavailable() != "the card went away"


@needs_cpu_kernel
def test_a_gpu_that_cannot_be_used_leaves_the_cpu_result_as_it_was(monkeypatch):
    fo, make_rows = synthetic(300, 40)
    monkeypatch.delenv("TAKANAWA_GPU_TRIAL", raising=False)
    expected = native_rows.normal_sums(40, fo, make_rows, 3, 64, True)

    def broken(*args, **kwargs):
        raise gpu.GpuError("no GPU for this test")
    monkeypatch.setattr(gpu, "product", broken)
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "1")
    got = native_rows.normal_sums(40, fo, make_rows, 3, 64, True)
    for a, b in zip(got, expected):
        assert a.tobytes() == b.tobytes()


@needs_gpu
@needs_cpu_kernel
@pytest.mark.parametrize("n, p, block", [(600, 130, 100), (257, 515, 128), (2048, 70, 2048), (37, 5, 16), (130, 1, 64)])
def test_the_product_on_the_gpu_is_that_of_the_cpu(monkeypatch, n, p, block):
    """Odd numbers of rows and columns (a tile reaches over the edge), a block of 2048 rows, one column: the sums are those of
    the CPU's float32 route to a few float rounding errors (1e-5 of sqrt(ref_ii ref_jj)), and the double product is the reference."""
    fo, make_rows = synthetic(n, p)
    monkeypatch.delenv("TAKANAWA_GPU_TRIAL", raising=False)
    cpu = native_rows.normal_sums(p, fo, make_rows, 2, block, True)
    reference = native_rows.normal_sums(p, fo, make_rows, 2, block, False)
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "1")
    before = gpu.USED["blocks"]
    on_gpu = native_rows.normal_sums(p, fo, make_rows, 3, block, True)
    assert gpu.USED["blocks"] - before == (n + block - 1) // block          # the blocks went to the card
    assert np.array_equal(np.tril(on_gpu[0], -1), np.zeros((p, p)))         # nothing below the diagonal, as on the CPU
    assert scaled_error(on_gpu[0], reference[0]) < 1e-5
    assert scaled_error(on_gpu[0], reference[0]) < 4 * max(scaled_error(cpu[0], reference[0]), 1e-7)
    for a, b in zip(on_gpu[1:], cpu[1:]):
        assert a.tobytes() == b.tobytes()           # yo and yc are made by the CPU in both routes


@needs_gpu
@needs_cpu_kernel
def test_the_same_bits_for_any_number_of_threads_and_every_run(monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "1")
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
    monkeypatch.delenv("TAKANAWA_GPU_TRIAL", raising=False)
    cpu = native_rows.normal_sums(90, fo, make_rows, 2, 100, True)
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "1")
    runs = [native_rows.normal_sums(90, fo, make_rows, workers, 100, True) for workers in (1, 4, 4)]
    assert state["raised"] == 1 + 3                 # once in the CPU's run, once in each of the three of the GPU
    assert runs[0][0].tobytes() == runs[1][0].tobytes() == runs[2][0].tobytes()
    assert scaled_error(runs[0][0], cpu[0]) < 1e-5


@needs_gpu
@needs_cpu_kernel
def test_an_exception_in_a_block_gives_the_card_back_in_a_usable_state(monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU_TRIAL", "1")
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
