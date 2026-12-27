"""F of the structure on the card in double precision (spec D-158, docs/findings/gpu.md, "The structure factors on the card"): with `--gpu`,
after the cycles of the card, `native_rows.intensities` asks the card (`tk_fc_double` of solve.cu: the operations of the C++ kernel in
double, in the same order, none fused), and the numbers are those of the C++ kernel bit for bit.  The fake driver of gpu_fake.py makes them
with the C++ kernel itself, which checks the buffers, the layout, the arguments and the way back to the CPU; the real card is checked
bit for bit against the C++ kernel in the last tests (skipped without one)."""

import numpy as np
import pytest

import gpu_fake
from test_factor_store import structure
from test_gpu_run import plan, needs_cpu_kernel      # noqa: F401  (`plan` is a fixture)
from takanawa import gpu, gpu_fc, native_rows
from takanawa.reflections import miller_indices

pytestmark = needs_cpu_kernel
needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())


@pytest.fixture
def fake(monkeypatch):
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, solve=True))
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    monkeypatch.setattr(gpu_fc, "FORCE", True)
    monkeypatch.setattr(gpu_fc, "USED", dict.fromkeys(gpu_fc.USED, 0))      # (other tests of the process count in it too)
    yield driver
    gpu_fake.close(driver)
    assert not driver.violations


def kernel_of(xs, hkl):
    return native_rows.Kernel(native_rows.Structure(xs, miller_indices(hkl)), xs, None)


def cpu(kernel, n, add=None):
    return native_rows.intensities(kernel, n, 2, add)


def use_the_card():
    gpu.PLAN.state = "gpu"          # (the card made the cycles of the run)
    gpu.device()


def test_the_card_makes_f_when_it_made_the_cycles_and_the_numbers_are_the_cpu_s_bit_for_bit(fake):
    xs = structure()
    hkl = np.random.default_rng(7).integers(-8, 9, (3000, 3))
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl))                         # (before the card is in use: the CPU)
    assert gpu_fc.USED["calls"] == 0
    use_the_card()
    made = native_rows.intensities(kernel, len(hkl), 2)
    assert gpu_fc.USED["calls"] == 1 and gpu_fc.USED["reflections"] == len(hkl)
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()
    assert fake.solve_launches["tk_fc_double"] == 1


def test_a_list_that_is_longer_than_a_chunk_is_made_in_pieces(fake, monkeypatch):
    xs = structure()
    hkl = np.random.default_rng(8).integers(-8, 9, (1000, 3))
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl))
    use_the_card()
    monkeypatch.setattr(gpu_fc, "CHUNK", 300)
    made = native_rows.intensities(kernel, len(hkl), 2)
    assert fake.solve_launches["tk_fc_double"] == 4
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()


def test_a_launch_is_limited_by_its_work_too_and_the_numbers_are_the_same(fake, monkeypatch):
    """The work of a launch (reflections x atoms x operations) is at most WORK (a launch that runs for seconds is stopped by Windows' TDR on a
    slow card): the same numbers in more launches."""
    xs = structure()
    hkl = np.random.default_rng(16).integers(-8, 9, (1000, 3))
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl))
    use_the_card()
    atoms, operations = kernel.model.n_atoms, kernel.model.n_ops
    # a structure whose reflection alone is more than the work of a launch: a block of the kernel at least; and the limit of the reflections stays
    assert gpu_fc.chunk_of(10 ** 6, 8) == gpu_fc.THREADS
    assert gpu_fc.chunk_of(1, 1) == gpu_fc.CHUNK and gpu_fc.chunk_of(0, 0) == gpu_fc.CHUNK
    assert gpu_fc.chunk_of(500, 4) * 500 * 4 <= gpu_fc.WORK
    monkeypatch.setattr(gpu_fc, "WORK", 300 * atoms * operations)          # (300 reflections of this structure)
    assert gpu_fc.chunk_of(atoms, operations) == 300
    made = native_rows.intensities(kernel, len(hkl), 2)
    assert fake.solve_launches["tk_fc_double"] == 4                         # (1000 reflections in pieces of 300)
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()


def test_the_launch_that_is_made_for_a_large_structure_is_short_on_a_card_a_tenth_as_fast(monkeypatch):
    """The measured speed of the kernel on the GTX 1080 Ti, 8e-10 s a unit of work (`CARD_SECONDS`), a tenth of it on the slow card: a launch
    of WORK units is below a second (the limit that docs/findings/gpu.md takes for the TDR of Windows)."""
    assert gpu_fc.WORK * gpu_fc.CARD_SECONDS * 10 < 1.0


def test_no_memory_on_the_card_for_f_gives_this_f_to_the_cpu_and_the_card_goes_on(fake):
    """An allocation that fails for lack of memory (the card is shared, or the cycles took what they needed): the CPU makes this F, no warning,
    the card is not given up, nothing is held, and the next call asks the card again."""
    xs = structure()
    hkl = np.random.default_rng(17).integers(-6, 7, (500, 3))
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl))
    warned = []
    gpu.configure(True, True, warn=warned.append)
    use_the_card()
    gpu.PLAN.state = "gpu"
    held, calls = fake.bytes_held(), gpu_fc.USED["calls"]
    fake.fail("cuMemAlloc_v2", after=0, code=gpu.CUDA_ERROR_OUT_OF_MEMORY, once=True)
    made = native_rows.intensities(kernel, len(hkl), 2)
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()
    assert not warned and gpu.PLAN.state == "gpu" and gpu._device is not None and fake.bytes_held() == held
    assert gpu_fc.USED["calls"] == calls and "tk_fc_double" not in fake.solve_launches
    again = native_rows.intensities(kernel, len(hkl), 2)
    assert gpu_fc.USED["calls"] == calls + 1 and fake.solve_launches["tk_fc_double"] == 1
    assert again[0].tobytes() == expected[0].tobytes() and not warned


def test_no_page_locked_memory_for_f_is_the_same_as_no_memory_on_the_card(fake):
    xs = structure()
    hkl = np.random.default_rng(18).integers(-6, 7, (500, 3))
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl))
    warned = []
    gpu.configure(True, True, warn=warned.append)
    use_the_card()
    gpu.PLAN.state = "gpu"
    fake.fail("cuMemHostAlloc", after=0, code=gpu.CUDA_ERROR_OUT_OF_MEMORY, once=True)
    made = native_rows.intensities(kernel, len(hkl), 2)
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()
    assert not warned and gpu.PLAN.state == "gpu" and gpu._device is not None and "tk_fc_double" not in fake.solve_launches


def test_the_complex_number_that_is_added_to_f_is_added_on_the_card(fake):
    xs = structure()
    hkl = np.random.default_rng(9).integers(-6, 7, (500, 3))
    add = np.random.default_rng(10).standard_normal(500) + 1j * np.random.default_rng(11).standard_normal(500)
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl), add)
    use_the_card()
    made = native_rows.intensities(kernel, len(hkl), 2, add)
    assert fake.solve_launches["tk_fc_double"] == 1
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()


def test_without_a_card_that_made_the_cycles_or_with_little_work_the_cpu_makes_f(fake, monkeypatch):
    xs = structure()
    hkl = np.random.default_rng(12).integers(-6, 7, (500, 3))
    kernel = kernel_of(xs, hkl)
    gpu.PLAN.state = None
    native_rows.intensities(kernel, len(hkl), 2)
    gpu.PLAN.state = "cpu"
    native_rows.intensities(kernel, len(hkl), 2)
    use_the_card()
    monkeypatch.setattr(gpu_fc, "FORCE", False)             # (500 reflections of 9 atoms: the CPU is the faster)
    native_rows.intensities(kernel, len(hkl), 2)
    assert "tk_fc_double" not in fake.solve_launches
    monkeypatch.setattr(gpu_fc, "FORCE", True)
    monkeypatch.setenv("TAKANAWA_GPU", "")
    gpu.PLAN.wanted = False
    native_rows.intensities(kernel, len(hkl), 2)
    assert "tk_fc_double" not in fake.solve_launches


def test_a_failure_of_the_card_gives_f_to_the_cpu_and_the_run_with_it(fake):
    xs = structure()
    hkl = np.random.default_rng(13).integers(-6, 7, (500, 3))
    kernel = kernel_of(xs, hkl)
    expected = cpu(kernel, len(hkl))
    warned = []
    gpu.configure(True, True, warn=warned.append)
    use_the_card()
    gpu.PLAN.state = "gpu"
    fake.fail("cuLaunchKernel", after=0, code=719, sticky=True)
    fake.leaks = True
    made = native_rows.intensities(kernel, len(hkl), 2)
    assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()
    assert gpu.PLAN.state == "cpu" and gpu._device is None
    assert len(warned) == 1 and warned[0].startswith("--gpu: the GPU failed in the structure factors (")


def test_the_buffers_are_given_back(fake):
    xs = structure()
    hkl = np.random.default_rng(14).integers(-6, 7, (500, 3))
    kernel = kernel_of(xs, hkl)
    use_the_card()
    held = fake.bytes_held()
    native_rows.intensities(kernel, len(hkl), 2)
    assert fake.bytes_held() == held


def test_the_work_that_pays_for_the_card_depends_on_the_threads_the_cpu_and_the_card():
    assert gpu_fc.worth(120000, 700, 4, 6) and not gpu_fc.worth(1000, 40, 4, 6)
    assert gpu_fc.worth(30000, 400, 4, 1)
    assert not gpu_fc.worth(2000, 100, 2, 24) and gpu_fc.worth(120000, 700, 4, 12) and not gpu_fc.worth(120000, 700, 4, 48)
    assert gpu_fc.worth(30000, 300, 2, 6, gpu.REF_GFLOPS, gpu.REF_RATE) and not gpu_fc.worth(30000, 300, 2, 6, gpu.REF_GFLOPS / 8, gpu.REF_RATE)
    assert not gpu_fc.worth(30000, 300, 2, 6, gpu.REF_GFLOPS, gpu.REF_RATE * 8)               # (a CPU that is eight times faster)


@needs_gpu
def test_the_real_card_makes_f_bit_for_bit_as_the_cpu_does(monkeypatch):
    gpu.release()
    monkeypatch.setattr(gpu_fc, "FORCE", True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    gpu.configure(True, True)
    for seed in (1, 2):
        xs = structure(seed)
        hkl = np.random.default_rng(seed).integers(-12, 13, (20000, 3))
        kernel = kernel_of(xs, hkl)
        gpu.PLAN.state = None
        expected = cpu(kernel, len(hkl))
        gpu.device()
        if getattr(gpu._device, "solve_kernels", None) is None:
            pytest.skip("the card does not take the kernels of the solution")
        gpu.PLAN.state = "gpu"
        before = gpu_fc.USED["calls"]
        made = native_rows.intensities(kernel, len(hkl), 2)
        assert gpu_fc.USED["calls"] == before + 1
        assert made[0].tobytes() == expected[0].tobytes() and made[1].tobytes() == expected[1].tobytes()
    gpu.release()
