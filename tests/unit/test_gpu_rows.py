"""The rows of the normal equations made on the card (gpu_rows.py, native/rows.cu; `takanawa --gpu`, docs/findings/gpu.md "The rows on
the card").  The kernels run on the CPU in the fake driver (gpu_fake.py `rows=True`, gpu_rows_fake.py: the rows of the C++ kernel in
double, in the arrangement of the card), which checks everything around them on every machine: the Jacobian by independent
parameter, the arrangement of the derivatives of the atoms, the numbers of the least squares, the order of the launches, the
corrections of the extinction and of SWAT, the sample of `check_rows`, the way back to the CPU when the card fails or a value leaves
float's range.  Those marked `needs_gpu` run the real kernels where the driver and a card are there, against the CPU's rows in
single precision (each part to 1e-5 of the largest, as the tests of test_native_paths.py)."""

import ctypes
import time
from pathlib import Path

import numpy as np
import pytest
from test_fork_blocks import PATHS, _model_of, hklf5_structure, refinement_of      # noqa: F401 (a fixture)
from test_native_paths import state, with_abin

import gpu_fake
import gpu_rows_fake
from takanawa import blas, gpu, gpu_matrix, gpu_rows, native_rows, single

needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())
needs_cpu_kernel = pytest.mark.skipif(native_rows.LIB is None or blas.ssyrk() is None,
                                      reason="the C++ kernel or the BLAS's ssyrk is missing")
pytestmark = needs_cpu_kernel

# the paths whose rows the card makes, and those that it does not (the card then does the product of the rows of the CPU)
ON_THE_CARD = ["plain", "exti", "swat", "abin", "abin+exti", "twin1", "exti+twin1"]
NOT_ON_THE_CARD = ["dw", "dw+exti"]


@pytest.fixture(autouse=True)
def plan(monkeypatch):
    gpu.cancel_start()
    gpu.release()
    monkeypatch.delenv("TAKANAWA_GPU", raising=False)
    monkeypatch.delenv("TAKANAWA_DOUBLE", raising=False)
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    yield
    gpu.enable()


@pytest.fixture(params=["eager", "lazy"])
def fake(request, monkeypatch):
    """The fake driver with the kernels of the rows: eager (the work is done when it is queued) or lazy (it is done when the host
    waits for it, and a copy from pageable memory lands late: the driver's own behaviour that the code must not rely on)."""
    lazy = request.param == "lazy"
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, lazy=lazy, delay_pageable=lazy))
    yield driver
    gpu_fake.close(driver)
    assert not driver.violations


def refinement(kind):
    if kind == "plain":
        return refinement_of("2243923")
    if kind == "abin":
        return with_abin("2243923")
    if kind == "abin+exti":
        cod_id, arguments, setup = PATHS["exti"]
        r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
        r.abin_f = with_abin(cod_id).abin_f
        return r
    cod_id, arguments, setup = PATHS[kind]
    return refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))


def close_to(got, expected, tolerance=1e-5):
    """Each part of the normal equations to `tolerance` of the largest value of the expected (single.py's rows and product)."""
    assert got.keys() == expected.keys()
    for name, value in expected.items():
        size = np.max(np.abs(value))
        if name == "rhs":       # the difference of two large vectors
            size = max(size, expected["scale"][0] * np.max(np.abs(expected["cross"])) / expected["sum w Fo^4"][0])
        assert np.max(np.abs(got[name] - value)) <= tolerance * size, name


def fresh_counts():
    return {key: gpu.USED[key] for key in ("blocks", "sums", "rows sums", "blocks in double")}


# ---- the host's side of the arrangement, without any card

def test_fixed_point_numbers_are_turns_modulo_one():
    turns = np.array([0.0, 0.25, 0.5, 0.75, 1.0, -0.25, 3.125, -2.875, 1.0 - 1e-12, -1e-12, 1.0 / 12])
    fixed = gpu_rows.fixed_point(turns)
    assert fixed.dtype == np.uint32
    assert list(fixed[:6]) == [0, 2 ** 30, 2 ** 31, 3 * 2 ** 30, 0, 3 * 2 ** 30]
    back = fixed.astype(float) / 2 ** 32
    expected = turns - np.floor(turns)
    assert np.max(np.abs(((back - expected + 0.5) % 1.0) - 0.5)) <= 2.0 ** -33      # (modulo 1: a value just below 1 is 0 here)
    # the sums wrap around: 3 / 4 + 1 / 2 is 1 / 4 turns
    assert (int(fixed[3]) + int(fixed[2])) % 2 ** 32 == 2 ** 30
    # the same turns as float turns in [-1/2, 1/2): what the kernel makes of the wrapped sum
    assert (float(np.int32(np.uint32(fixed[3]))) * 2.0 ** -32) == -0.25


def test_the_derivatives_of_an_atom_are_twelve_floats_and_a_column_has_one_place():
    assert gpu_rows.BLOCK == 12
    r = refinement("plain")
    r._setup()
    kernel = native_rows._kernel(r.ls, True)
    place = gpu_rows.block_columns(kernel)
    found = place[place >= 0]
    assert len(found) == len(set(found.tolist()))           # a place is the one of a single column
    assert found.max() < gpu_rows.BLOCK * kernel.model.n_atoms
    keep = kernel.keep
    for j in range(kernel.model.n_atoms):
        if keep["c_site"][j] >= 0:
            assert list(place[keep["c_site"][j]:keep["c_site"][j] + 3]) == [12 * j, 12 * j + 1, 12 * j + 2]
        if keep["c_uaniso"][j] >= 0:
            assert list(place[keep["c_uaniso"][j]:keep["c_uaniso"][j] + 6]) == [12 * j + 5 + d for d in range(6)]
        if keep["c_uiso"][j] >= 0:
            assert place[keep["c_uiso"][j]] == 12 * j + 3
        if keep["c_occ"][j] >= 0:
            assert place[keep["c_occ"][j]] == 12 * j + 4


@pytest.mark.parametrize("kind", ["plain", "dw"])
def test_the_jacobian_by_independent_parameter_makes_the_cpus_columns_from_the_blocks(kind):
    """sum over the entries of a row of the Jacobian, in the arrangement of the card, is J^T grad of the full parameters."""
    r = refinement(kind)
    r._setup()
    kernel = native_rows._kernel(r.ls, True)
    pointers, places, values = gpu_rows.gather_form(kernel)
    assert pointers[0] == 0 and pointers[-1] == len(places) == len(values) and len(pointers) == kernel.n_rows + 1
    assert places.dtype == np.int32 and values.dtype == np.float32
    rng = np.random.default_rng(2)
    full = rng.normal(size=kernel.n_grad)
    place = gpu_rows.block_columns(kernel)
    blocks = np.zeros(gpu_rows.BLOCK * kernel.model.n_atoms)
    blocks[place[place >= 0]] = full[place >= 0]
    mine = np.array([blocks[places[pointers[i]:pointers[i + 1]]] @ values[pointers[i]:pointers[i + 1]].astype(float)
                     for i in range(kernel.n_rows)])
    jacobian = native_rows.dense_matrix(r.ls.reparametrisation.jacobian_transpose_matching_grad_fc())
    # (a parameter that no atom owns, a column of the Jacobian that is not in the blocks, has no entry: the CPU has 0 for it)
    expected = jacobian @ np.where(place >= 0, full, 0.0)
    assert np.max(np.abs(mine - expected)) <= 1e-6 * np.max(np.abs(expected))
    assert (np.diff(pointers) <= gpu_rows.LIGHT).all() or kind == "plain"      # (the riding hydrogens: few entries)


@pytest.mark.parametrize("cod_id", ["2023298", "2023092", "2023478"])
def test_hklf5_rows_on_the_card_are_the_normal_equations_of_the_cpu(card, monkeypatch, hklf5_structure, cod_id):      # noqa: F811
    r = hklf5_structure[cod_id]
    expected = state(r, True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    before = fresh_counts()
    got = state(r, True)
    assert fresh_counts()["rows sums"] - before["rows sums"] >= 1, "the card did not make the rows"
    close_to(got, expected)


def test_what_the_card_does_not_take_has_its_reason():
    r = refinement("dw")
    r._setup()
    r._set_weighting()
    r.ls.build_up()
    kernel = native_rows._kernel(r.ls, True)
    lines = r.ls.native["lines"]
    structure = r.ls.native["structure"]
    assert "Debye-Waller" in gpu_rows.unsupported(r.ls, lines, kernel, structure)
    r = refinement("twin1")
    r._setup()
    r.ls.build_up()
    kernel = native_rows._kernel(r.ls, True)
    assert gpu_rows.unsupported(r.ls, r.ls.native["lines"], kernel, r.ls.native["structure"]) is None
    assert "more than 16 domains" in gpu_rows.unsupported(r.ls, r.ls.native["lines"], kernel, r.ls.native["structure"], np.ones(17))
    r = refinement("plain")
    r._setup()
    r.ls.build_up()
    kernel = native_rows._kernel(r.ls, True)
    assert gpu_rows.unsupported(r.ls, r.ls.native["lines"], kernel, r.ls.native["structure"]) is None


def test_a_group_of_more_operations_than_the_kernel_takes_and_a_rotation_that_is_not_integer_are_left_to_the_cpu():
    from types import SimpleNamespace as NS
    ls, lines = NS(dw_correction=None), NS(single=True)
    kernel = NS(n_rows=10, n_grad=12, model=NS(n_atoms=3))
    ok = NS(rot=np.tile(np.eye(3).reshape(1, 9), (4, 1)), fp=np.zeros(2))
    assert gpu_rows.unsupported(ls, lines, kernel, ok) is None
    many = NS(rot=np.tile(np.eye(3).reshape(1, 9), (gpu_rows.MAX_OPS + 1, 1)), fp=np.zeros(2))
    assert "more than 16 operations" in gpu_rows.unsupported(ls, lines, kernel, many)
    half = NS(rot=np.full((2, 9), 0.5), fp=np.zeros(2))
    assert "not made of integers" in gpu_rows.unsupported(ls, lines, kernel, half)
    assert "no parameters" in gpu_rows.unsupported(ls, lines, NS(n_rows=0, n_grad=0, model=NS(n_atoms=3)), ok)
    assert "Debye-Waller" in gpu_rows.unsupported(NS(dw_correction=object()), lines, kernel, ok)


def test_the_launch_arguments_are_what_the_kernels_are_compiled_to_read():
    """RowsParams of rows.cu: the sizes that the ptxas of the PTX reports (1032 bytes of constant bank with the 320 of the driver's own
    are 712 of arguments), and the places of the integers that the kernels count by."""
    names = [name for name, _ in gpu_rows.Params._fields_]
    assert names.index("n_atoms") > names.index("x_ext") and names.index("flag") < names.index("scale")
    assert ctypes.sizeof(gpu_rows.Params) == 712 and ctypes.sizeof(gpu_rows.Params) % 8 == 0
    assert ctypes.sizeof(gpu_rows.Params().t_inv) == 16


# ---- the rows on the card (the fake one, and the real one where there is one)

@pytest.fixture(params=["fake", "lazy", pytest.param("real", marks=needs_gpu)])
def card(request, monkeypatch):
    if request.param in ("fake", "lazy"):
        lazy = request.param == "lazy"
        driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, lazy=lazy, delay_pageable=lazy))
        yield request.param
        gpu_fake.close(driver)
        assert not driver.violations
    else:
        gpu.release()
        gpu.enable()
        yield "real"
        gpu.release()


@pytest.mark.parametrize("kind", ON_THE_CARD)
def test_the_rows_on_the_card_are_the_normal_equations_of_the_cpu(card, monkeypatch, kind):
    expected = state(refinement(kind), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    before = fresh_counts()
    got = state(refinement(kind), True)
    after = fresh_counts()
    assert after["rows sums"] - before["rows sums"] >= 1, "the card did not make the rows"
    assert after["sums"] - before["sums"] >= 1
    close_to(got, expected)


@pytest.mark.parametrize("kind", NOT_ON_THE_CARD)
def test_what_the_card_does_not_take_is_made_as_before(card, monkeypatch, kind):
    expected = state(refinement(kind), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    before = fresh_counts()
    got = state(refinement(kind), True)
    after = fresh_counts()
    assert after["rows sums"] == before["rows sums"], "the card made the rows of a path that it does not take"
    assert after["sums"] - before["sums"] >= 1                  # (the product of the CPU's rows is on the card)
    close_to(got, expected)


def test_the_rows_from_the_card_are_the_same_in_every_run_and_for_any_number_of_threads(card, monkeypatch):
    from takanawa import fork_blocks
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    runs, workers_before = [], fork_blocks.SETTINGS.workers
    try:
        for workers in (1, 6, 6, 2):
            fork_blocks.configure(workers)
            runs.append(state(refinement("plain"), True))
    finally:
        fork_blocks.configure(workers_before)
    for other in runs[1:]:
        for name, value in runs[0].items():
            assert value.tobytes() == other[name].tobytes(), name


def test_the_sample_of_check_rows_is_the_cards_rows(card, monkeypatch):
    """`check_rows` is given the float rows of the card for the sample (and compares them with double rows)."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    seen = []
    original = native_rows.check_rows

    def check_rows(make_rows, n, p, float_rows=None):
        seen.append(float_rows)
        return original(make_rows, n, p, float_rows)
    monkeypatch.setattr(native_rows, "check_rows", check_rows)
    state(refinement("plain"), True)
    assert seen and all(f is not None for f in seen)


def test_a_column_that_is_mostly_noise_in_the_cards_rows_is_found_by_the_check(monkeypatch, fake):
    """The rows that `check_rows` compares are the card's: a card whose rows are wrong in a column makes the cycle double."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    original = gpu_rows.Rows.sample

    def sample(self, start, end):
        rows = original(self, start, end)
        rows[:, 3] += 1.0 + np.abs(rows[:, 3]).max()            # a column that is not the derivative at all
        return rows
    r = refinement("plain")
    monkeypatch.setattr(gpu_rows.Rows, "sample", sample)
    r._setup()
    with pytest.raises(single.LostColumn):
        r.ls.build_up()


def test_what_the_card_leaves_the_refinement_with_is_the_cpus(card, monkeypatch):
    """After the cycle: Fc^2 and the weights of every reflection come from the card (calculated, weights, m)."""
    expected = state(refinement("exti"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    got = state(refinement("exti"), True)
    for name in ("Fc^2", "weights", "m", "objective", "scale"):
        assert np.max(np.abs(got[name] - expected[name])) <= 1e-5 * np.max(np.abs(expected[name])), name


# ---- failures: the CPU does the rest, with one line

@pytest.mark.parametrize("name, after, code", [("cuLaunchKernel", 2, 719), ("cuLaunchKernel", 9, 719), ("cuMemAlloc_v2", 3, 2),
                                               ("cuMemHostAlloc", 0, 2), ("cuMemcpyHtoDAsync_v2", 0, 719),
                                               ("cuMemsetD32Async", 1, 719), ("cuMemcpyDtoH_v2", 3, 719)])
def test_a_failure_of_the_card_in_the_rows_is_the_cpu_result_and_one_line(fake, monkeypatch, name, after, code):
    expected = state(refinement("plain"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    fake.fail(name, after=after, code=code)
    r = refinement("plain")
    got = state(r, True)
    assert len(warned) == 1 and warned[0].startswith("--gpu: ")
    close_to(got, expected, 1e-12)               # (the CPU's rows and product: the same bits as the CPU route)
    for key, value in expected.items():
        assert got[key].tobytes() == value.tobytes(), key
    assert fake.bytes_held() == 0 and gpu._device is None


def test_a_value_beyond_floats_range_in_the_rows_makes_the_cycle_the_way_it_was_made_before(fake, monkeypatch):
    """The card raises its flag: the sums of the cycle are made by the CPU's rows and the card's product (what `--gpu` did before the
    rows were on the card), with no warning."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    original = gpu_rows_fake.f_and_derivatives
    count = []

    def flagged(p):
        original(p)
        if p.start > 0:
            ctypes.c_int.from_address(p.flag).value = 1
            count.append(p.start)
    expected = state(refinement("plain"), True)
    r = refinement("plain")
    monkeypatch.setattr(gpu_rows_fake, "f_and_derivatives", flagged)
    before = fresh_counts()
    got = state(r, True)
    after = fresh_counts()
    assert count and after["rows sums"] == before["rows sums"]          # (no sum of the rows was made)
    assert after["sums"] - before["sums"] == 1      # (the sum that was thrown away is not copied back: only the product of the CPU's rows)
    assert warned == []
    close_to(got, expected, 1e-5)


def test_an_interrupt_in_the_middle_of_the_rows_leaves_the_card_usable(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    original = gpu_rows.Rows._launch_block
    calls = []

    def launch(self, start, count, weigh, which=0):
        calls.append(start)
        if weigh and len(calls) > 2:
            raise KeyboardInterrupt
        return original(self, start, count, weigh, which)
    r = refinement("plain")
    monkeypatch.setattr(gpu_rows.Rows, "_launch_block", launch)
    with pytest.raises(KeyboardInterrupt):
        state(r, True)
    monkeypatch.setattr(gpu_rows.Rows, "_launch_block", original)
    before = fresh_counts()
    got = state(refinement("plain"), True)
    assert fresh_counts()["rows sums"] - before["rows sums"] >= 1
    assert np.all(np.isfinite(got["matrix"]))


def test_the_memory_of_the_rows_is_given_back_at_the_end_of_the_run(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    held = fake.bytes_held()
    assert held > 0 and any(isinstance(x, gpu_rows.Rows) for x in gpu._device.extras)
    gpu.finish()
    assert not any(not x.closed for x in gpu._device.extras)
    assert fake.bytes_held() < held
    gpu.release()
    assert fake.bytes_held() == 0


def test_a_card_that_has_not_the_memory_for_the_rows_does_the_product_only(fake, monkeypatch):
    """The card has the memory for the sum but not for the rows (an allocation of the rows fails): the rows are the CPU's, the card
    does the product, and nothing is said (a reason in the DEBUG log), and it is not tried again in the run."""
    expected = state(refinement("plain"), True)
    r = refinement("plain")
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)

    def no_memory(self, *args, **kwargs):               # (an allocation of the rows that the card cannot make)
        raise gpu.GpuError("cuMemAlloc (1 MB): CUDA_ERROR_OUT_OF_MEMORY (out of memory)", 2)
    monkeypatch.setattr(gpu_rows.Rows, "__init__", no_memory)
    before = fresh_counts()
    got = state(r, True)
    after = fresh_counts()
    assert after["rows sums"] == before["rows sums"] and after["sums"] > before["sums"]
    assert warned == [] and gpu.unavailable() is None
    close_to(got, expected)


def test_a_card_without_the_kernels_of_the_rows_does_the_product_only(monkeypatch):
    plain = gpu_fake.FakeDriver()
    gpu_fake.install(monkeypatch, plain)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    before = fresh_counts()
    got = state(r, True)
    after = fresh_counts()
    assert after["rows sums"] == before["rows sums"] and after["sums"] - before["sums"] == 1
    assert gpu._device.rows_kernels is None
    assert np.all(np.isfinite(got["matrix"]))
    gpu_fake.close(plain)


# ---- what goes to the card does not rely on when a copy from pageable memory lands (Driver API, "API synchronization behavior")

def matches(got, expected, tolerance=1e-5):
    try:
        close_to(got, expected, tolerance)
    except AssertionError:
        return False
    return True


def put_before(self, arrays, stream):
    """`Packed.put` as it was: `cuMemcpyHtoD`, a copy from pageable memory in the legacy stream."""
    offsets, total = {}, 0
    for name, array in arrays.items():
        total = -(-total // gpu_rows.ALIGN) * gpu_rows.ALIGN
        offsets[name] = total
        total += array.nbytes
    total = max(-(-total // gpu_rows.ALIGN) * gpu_rows.ALIGN, gpu_rows.ALIGN)
    d = self.device
    if total > self.capacity:
        d.free(self.pointer)
        self.pointer = 0
        self.pointer = d.alloc(total + total // 8)
        self.capacity = total + total // 8
    host = np.zeros(total, dtype=np.uint8)
    for name, array in arrays.items():
        host[offsets[name]:offsets[name] + array.nbytes] = np.ascontiguousarray(array).view(np.uint8).reshape(-1)
    d.bind()
    d.drv.check(d.drv.cuMemcpyHtoD_v2(self.pointer, host.ctypes.data, total), "cuMemcpyHtoD")
    self.at = {name: self.pointer + offset for name, offset in offsets.items()}


def first_sample(monkeypatch):
    """What the card's sample of the first range of reflections is, against the CPU's rows of them (float32): [(card's, CPU's)]."""
    seen, original = [], native_rows.check_rows

    def check_rows(make_rows, n, p, float_rows=None):
        if float_rows is not None and not seen:
            start, end = native_rows.sample_ranges(n)[0]
            theirs = np.empty((end - start, p), dtype=np.float32)
            make_rows(start, end, theirs)
            seen.append((float_rows(start, end), theirs))
        return original(make_rows, n, p, float_rows)
    monkeypatch.setattr(native_rows, "check_rows", check_rows)
    return seen


def test_the_atoms_and_the_jacobian_go_to_the_card_in_the_stream_of_the_rows(monkeypatch):
    """The driver returns from a copy out of pageable memory when the bytes are in its staging memory, and the legacy stream that it is
    made in does not order with the stream of the rows: the copy is made in that stream (`cuMemcpyHtoDAsync`), from memory that stays
    until the stream is waited for.  A driver whose DMA lands late (FakeDriver(delay_pageable=True)) shows what the other form does."""
    expected = state(refinement("plain"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, lazy=True, delay_pageable=True))
    seen = first_sample(monkeypatch)
    got = state(refinement("plain"), True)
    assert driver.count("cuMemcpyHtoD_v2") == 0 and driver.count("cuMemcpyHtoDAsync_v2") >= 2
    assert seen and seen[0][0] is not None and np.max(np.abs(seen[0][0] - seen[0][1])) <= 1e-5 * np.max(np.abs(seen[0][1]))
    close_to(got, expected)
    gpu_fake.close(driver)
    assert not driver.violations


@pytest.mark.filterwarnings("ignore:invalid value")
def test_the_fake_driver_with_a_late_dma_shows_the_synchronous_form(monkeypatch):
    """The test above can fail: with `put_before` (a copy that returns before it has landed, then the kernels of another stream) the
    first rows that the card makes are made from what the card held before."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, lazy=True, delay_pageable=True))
    monkeypatch.setattr(gpu_rows.Packed, "put", put_before)
    seen = first_sample(monkeypatch)
    try:
        state(refinement("plain"), True)
    except (single.LostColumn, gpu.GpuError, FloatingPointError):
        pass
    assert driver.count("cuMemcpyHtoD_v2") >= 2 and seen
    card_rows, cpu_rows = seen[0]
    assert card_rows is None or not np.all(np.isfinite(card_rows)) or np.max(np.abs(card_rows - cpu_rows)) > 1e-3 * np.max(np.abs(cpu_rows))
    gpu_fake.close(driver)


def test_a_copy_that_nobody_waited_for_is_waited_for_before_its_source_and_place_change(fake):
    """`Packed.put` twice in the stream, with nothing waited for between: the first copy has landed before the second goes."""
    gpu.enable()
    d = gpu.device()
    packed = gpu_rows.Packed(d)
    stream = _c_stream(d)
    packed.put({"a": np.arange(4, dtype=np.int32)}, stream)
    assert packed.host is not None
    packed.put({"a": np.arange(8, dtype=np.int32), "b": np.ones(100000, dtype=np.float64)}, stream)     # (it grows: a new place)
    d.synchronize(stream)
    out = np.empty(8, dtype=np.int32)
    d.drv.check(d.drv.cuMemcpyDtoH_v2(out.ctypes.data, packed.at["a"], 32), "cuMemcpyDtoH")
    assert list(out) == list(range(8))
    packed.done()
    assert packed.host is None
    packed.free()


def _c_stream(d):
    stream = gpu._c_void()
    d.drv.check(d.drv.cuStreamCreate(ctypes.byref(stream), gpu.CU_STREAM_NON_BLOCKING), "cuStreamCreate")
    return stream


@pytest.mark.parametrize("missing, first", [(None, "compute"), (None, None), ("ready", "compute"), ("done", None)])
def test_the_rows_and_the_product_wait_for_each_other(monkeypatch, missing, first):
    """The product waits for the rows of its block (`ready`) and the rows of a block two further on wait for that product (`done`): a
    card that runs the stream of the product before the stream of the rows when the host waits (`run_first`) and a card that runs the
    rows ahead show the wait that is missing."""
    expected = state(refinement("plain"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, lazy=True, delay_pageable=True))
    if first:
        driver.run_first = gpu.device().compute_stream.value
    original = gpu_rows.Rows.sums

    def sums(self, **kwargs):
        if missing:
            driver.ignore_waits.update(event.value for event in getattr(self, missing))
        return original(self, **kwargs)
    monkeypatch.setattr(gpu_rows.Rows, "sums", sums)
    try:
        same = matches(state(refinement("plain"), True), expected)
    except (single.LostColumn, gpu.GpuError, FloatingPointError):
        same = False
    assert same == (missing is None)
    gpu_fake.close(driver)


# ---- the sum comes back as the packed triangle through a little page-locked memory, and is given back at the end of the cycles

def the_rows_of(r):
    return r.ls.native["gpu_rows"]


def test_the_sum_of_the_rows_is_the_packed_triangle_and_the_host_holds_no_p_by_p_matrix(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    monkeypatch.setattr(gpu_matrix, "keeper", lambda ls, product: None)       # (the route where the sum comes back to the host)
    seen, original = [], gpu_rows.Rows.sums

    def sums(self, **kwargs):
        made = original(self, **kwargs)
        seen.append((self.p, made[0].shape, made[0].dtype))
        return made
    monkeypatch.setattr(gpu_rows.Rows, "sums", sums)
    r = refinement("plain")
    state(r, True)
    p = the_rows_of(r).p
    assert seen and all(entry == (p, (p * (p + 1) // 2,), np.dtype(float)) for entry in seen)
    pinned = [array.size for array, device in fake.memory.values() if device is None]
    assert pinned and max(pinned) == 2 * gpu_rows.STAGE         # (the page-locked memory is the two halves of the stage, whatever p is)


def test_the_bands_of_the_sum_are_the_same_whatever_their_size(fake, monkeypatch):
    """D comes back in bands of rows (two halves of the stage, one copied while the other is packed): any size of a band, down to a
    single row, makes the same triangle."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    wholes = []
    for stage in (gpu_rows.STAGE, 8 * 70 * 4, 8 * 70 * 3 + 5, 1):       # (rows of 8 p bytes: 4 of them, 3 and a bit, none that fits)
        monkeypatch.setattr(gpu_rows, "STAGE", stage)
        wholes.append(state(refinement("plain"), True))
        gpu.release()
    for other in wholes[1:]:
        for name, value in wholes[0].items():
            assert value.tobytes() == other[name].tobytes(), name


def test_the_rows_stay_for_the_final_su_and_are_given_back_after_it_and_a_later_run_makes_them_again(fake, monkeypatch):
    """`end_cycles` keeps what the rows hold on the card (the matrix of the final su is made from them: `native_rows.final_sums`),
    and `release_rows` (called after that matrix is made, and by `gpu.finish`) gives it back, with the page-locked memory."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    gpu.cycle_made(True)            # (what `Refinement.run` does after the first cycle: the card was used)
    rows = the_rows_of(r)
    held = fake.bytes_held()
    assert not rows.closed and fake.memory and any(device is None for _, device in fake.memory.values())
    gpu.end_cycles(None)
    assert not rows.closed and fake.bytes_held() == held
    gpu.release_rows()
    assert rows.closed
    assert fake.bytes_held() < held and not any(device is None for _, device in fake.memory.values())
    gpu.release_rows()              # (again: nothing to do)
    r2 = refinement("plain")
    before = fresh_counts()
    state(r2, True)
    assert fresh_counts()["rows sums"] - before["rows sums"] >= 1


def test_rows_that_the_collector_closes_wait_for_their_own_stream(fake, monkeypatch):
    """`Device.extras` is a weak set: the rows that the garbage collector is closing (a cycle of references, `__del__`) may be gone
    from it, and `close` must wait for the work in the rows' own stream all the same, before it gives the buffers back."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    d = gpu.device()
    stream = rows.stream.value
    assert stream
    d.extras.discard(rows)
    queried, original = [], d.drv.cuStreamQuery

    def query(handle):
        queried.append(getattr(handle, "value", handle))
        return original(handle)
    monkeypatch.setattr(d.drv, "cuStreamQuery", query)
    d.wait_for_the_queues()
    assert stream not in queried                    # (not in the set: not waited for without being named)
    rows.close()
    assert stream in queried and rows.closed


def test_a_product_for_another_p_does_not_leave_the_rows_of_the_old_one_on_the_card(fake, monkeypatch):
    """`gpu.product` gives the card's memory of the old product back before it measures what is free: the rows of the old p go first."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    d = gpu.device()
    again = gpu.product(rows.p, rows.block, 6, 1)
    assert again is rows.product and not rows.closed         # (the same p and rows: the same product, and the rows stay)
    bigger = gpu.product(rows.p + 10, rows.block, 6, 1)
    assert rows.closed and bigger.p == rows.p + 10 and d.products == [bigger]
    assert fake.bytes_held() == 8 * gpu.band_elements(bigger.p)


def test_the_memory_that_is_asked_for_is_what_the_rows_take_and_a_bit_more(fake, monkeypatch):
    """`memory_needed`: two sets of the rows, the derivatives, the numbers of each reflection, what is copied once and in each cycle:
    never less than what `Rows` holds, and not much more (the card is refused the rows on its free memory)."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    asked = []
    original = gpu_rows.memory_needed

    def memory_needed(*args):
        asked.append((args, original(*args)))
        return asked[-1][1]
    monkeypatch.setattr(gpu_rows, "memory_needed", memory_needed)
    for kind in ("plain", "exti", "twin1"):
        asked.clear()
        r = refinement(kind)
        state(r, True)
        rows = the_rows_of(r)
        held = fake.bytes_held() - 8 * rows.p * rows.p              # (what the rows hold: not D of the product)
        need = asked[0][1] - gpu_rows.HEADROOM
        assert held <= need <= 1.3 * held + 2 ** 16, (kind, held, need)
        gpu.release()
    args = asked[0][0]
    p, n, block = args[0], args[1], args[2]
    assert gpu_rows.memory_needed(2 * p, n, block, *args[3:]) - gpu_rows.memory_needed(p, n, block, *args[3:]) \
        >= 2 * 4 * min(block, n) * p                    # (two sets of the rows of a block grow with p)


def test_no_memory_for_a_buffer_of_the_cycle_is_the_product_alone_and_the_rows_are_given_back(fake, monkeypatch):
    """The buffer that is made in the first `prepare` (the packed arrays of the cycle) cannot be made: the rows that were made are
    given back, the card does the product of the CPU's rows, nothing is said, and the rows are not asked for again in the run."""
    expected = state(refinement("plain"), True)
    r = refinement("plain")
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    gpu.device()
    # (D of the product, the rows' own buffers and the fixed arrays are 8 allocations: the 9th, the arrays of the cycle, fails)
    fake.fail("cuMemAlloc_v2", after=1 + 7, code=2, once=True)
    before = fresh_counts()
    got = state(r, True)
    after = fresh_counts()
    assert after["rows sums"] == before["rows sums"] and after["sums"] > before["sums"]
    assert warned == [] and gpu.unavailable() is None and r.ls.native["gpu_rows"] is None and "gpu_rows_refused" in r.ls.native
    close_to(got, expected)
    assert not any(isinstance(x, gpu_rows.Rows) and not x.closed for x in gpu.device().extras)


def test_what_fails_in_the_rows_that_is_not_the_drivers_answer_is_the_cpu_result_and_one_line(fake, monkeypatch):
    """An OSError (a bad address in ctypes), as the product's calls give: one failure for the callers of the card."""
    expected = state(refinement("plain"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    fake.raises("cuMemcpyHtoDAsync_v2", OSError("bad address"), after=0)
    got = state(refinement("plain"), True)
    assert len(warned) == 1 and warned[0].startswith("--gpu: ") and "OSError" in warned[0]
    for key, value in expected.items():
        assert got[key].tobytes() == value.tobytes(), key
    assert fake.bytes_held() == 0 and gpu._device is None


def test_a_card_whose_sums_are_not_finite_is_given_up_and_the_cpu_makes_the_cycle(fake, monkeypatch):
    """The rows of the card make sums that are not finite: the CPU makes them again from its own rows, and since those are finite the
    card is blamed (one line), as for the product alone."""
    expected = state(refinement("plain"), True)
    monkeypatch.setattr(gpu_matrix, "keeper", lambda ls, product: None)       # (the sum comes back to the host, where the test spoils it)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    original = gpu_rows.Rows.sums

    def sums(self, **kwargs):
        made = original(self, **kwargs)
        made[0][0] = np.inf
        return made
    monkeypatch.setattr(gpu_rows.Rows, "sums", sums)
    got = state(refinement("plain"), True)
    assert len(warned) == 1 and "not finite" in warned[0]
    for key, value in expected.items():
        assert got[key].tobytes() == value.tobytes(), key
    assert fake.bytes_held() == 0 and gpu._device is None


# ---- giving back: every buffer by a call of its own, a card that does not answer is not asked, a child of a fork does nothing

COUNTED = ("cuMemFree_v2", "cuMemFreeHost", "cuEventDestroy_v2", "cuStreamDestroy_v2", "cuModuleUnload", "cuDevicePrimaryCtxRelease_v2")


def given_back(fake, run):
    before = {name: fake.count(name) for name in COUNTED}
    run()
    return {name: fake.count(name) - before[name] for name in COUNTED}


def test_the_queue_is_not_waited_for_after_an_error_and_everything_of_the_rows_is_given_back(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    state(refinement("plain"), True)
    fake.fail("cuStreamQuery", after=0, code=719)
    gpu.release()
    fake.queues.clear()
    fake.violations.clear()
    assert fake.bytes_held() == 0 and fake.retained[0] == 0 and gpu._device is None
    assert fake.count("cuStreamDestroy_v2") == 3 and fake.count("cuModuleUnload") == 4          # (copy, kernel, rows; product, rows, solve, matrix)
    assert fake.count("cuMemFreeHost") == fake.count("cuMemHostAlloc") and fake.count("cuEventDestroy_v2") == fake.count("cuEventCreate")


def test_after_an_error_that_fails_every_call_each_buffer_of_the_rows_is_still_given_back_one_call_at_a_time(fake, monkeypatch):
    expected = state(refinement("plain"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    fake.fail("cuLaunchKernel", after=3, code=719, sticky=True)
    got = state(refinement("plain"), True)         # (the card fails in the middle: `failed` gives everything back)
    assert len(warned) == 1 and gpu._device is None
    for key, value in expected.items():
        assert got[key].tobytes() == value.tobytes(), key
    assert fake.count("cuMemFree_v2") == fake.count("cuMemAlloc_v2") and fake.count("cuMemFreeHost") == fake.count("cuMemHostAlloc")
    assert fake.count("cuEventDestroy_v2") == fake.count("cuEventCreate") and fake.count("cuStreamDestroy_v2") == 3
    assert fake.count("cuModuleUnload") == 4 and fake.count("cuDevicePrimaryCtxRelease_v2") == 1
    fake.leaks = True                       # (nothing is freed under a broken context: that is the card's)
    fake.violations.clear()


def test_a_call_that_raises_while_the_rows_are_given_back_does_not_stop_the_rest(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    state(refinement("plain"), True)
    allocated = fake.count("cuMemAlloc_v2")
    fake.raises("cuMemFree_v2", OSError("bad address"), after=0)
    fake.raises("cuStreamDestroy_v2", OSError("bad address"), after=0)
    gpu.release()
    assert fake.count("cuMemFree_v2") == allocated and fake.count("cuStreamDestroy_v2") == 3 and fake.retained[0] == 0
    assert fake.count("cuMemFreeHost") == fake.count("cuMemHostAlloc")
    fake.leaks = True


def test_a_card_that_stops_answering_in_the_rows_is_given_up_in_a_moment_and_asked_for_nothing_more(fake, monkeypatch):
    expected = state(refinement("plain"), True)
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.3)
    informed, warned = [], []
    gpu.configure(True, True, inform=informed.append, warn=warned.append)
    fake.stuck("cuStreamQuery")
    fake.leaks = True
    started = time.perf_counter()
    got = state(refinement("plain"), True)
    assert time.perf_counter() - started < 5
    assert len(warned) == 1 and "did not finish" in warned[0] and gpu._device is None
    for key, value in expected.items():
        assert got[key].tobytes() == value.tobytes(), key
    for name in ("cuStreamDestroy_v2", "cuModuleUnload", "cuDevicePrimaryCtxRelease_v2", "cuMemFree_v2", "cuMemFreeHost"):
        assert fake.count(name) == 0, name


def test_what_is_abandoned_on_a_card_that_did_not_answer_is_not_waited_for_again(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.2)
    rows.device.hung = True
    queries = fake.count("cuStreamQuery")
    rows.abandon()
    assert fake.count("cuStreamQuery") == queries
    rows.device.hung = False
    rows.abandon()
    assert fake.count("cuStreamQuery") > queries


def test_the_wait_for_the_bands_of_the_sum_is_not_repeated_on_a_card_that_did_not_answer(fake, monkeypatch):
    """`Product._packed`: when the wait for a band ends in `hung`, what the `finally` does is not another wait of WAIT_LIMIT."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    d = rows.device
    monkeypatch.setattr(gpu, "WAIT_LIMIT", 0.2)
    monkeypatch.setattr(gpu_rows, "STAGE", 8 * rows.p * 2)       # (bands of two rows: several)
    original = gpu.Device.wait_event

    def hang(self, event):
        self.hung = True
        raise gpu.GpuError("the GPU did not finish the work of a block in 0 seconds")
    monkeypatch.setattr(gpu.Device, "wait_event", hang)
    queries = fake.count("cuStreamQuery")
    out = np.empty(rows.p * (rows.p + 1) // 2)
    with pytest.raises(gpu.GpuError):
        rows.product.finish(out, (rows.stage_pointer, 2 * 8 * rows.p * 2))
    assert d.hung and fake.count("cuStreamQuery") - queries <= 2          # (the one wait of `finish` before the bands)
    monkeypatch.setattr(gpu.Device, "wait_event", original)
    d.hung = False


def test_a_child_that_was_forked_does_not_call_the_driver_for_the_rows(fake, monkeypatch):
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    d = rows.device
    calls = len(fake.log)
    monkeypatch.setattr(d, "pid", d.pid + 1)                # (this process is a child of the one that opened the card)
    rows.__del__()
    assert rows.closed and len(fake.log) == calls
    r2 = refinement("plain")
    state(r2, True)                                         # (the child's own refinement: made on the same card object, nothing asked)
    monkeypatch.undo()
    fake.leaks = True
    gpu.release()


def test_the_rows_that_are_queued_are_waited_for_before_the_memory_is_freed(fake, monkeypatch):
    """`Device.close` waits for the stream of the rows too: a lazy card has queued kernels that read the memory that is given back."""
    if not fake.lazy:
        pytest.skip("work is done when it is queued on the eager fake")
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    rows._launch_block(0, min(rows.block, rows.n), True)         # (queued in the stream of the rows and not waited for)
    assert fake.queues.get(rows.stream.value)
    gpu.release()
    assert not fake.violations and fake.bytes_held() == 0


def test_a_card_that_cannot_load_the_kernels_of_the_rows_in_any_way_does_the_product_only(monkeypatch):
    """The module of the rows does not load (the driver's answer), the file cannot be read, or its log is not text: the rows are not
    made on the card, and the card is still the card of the product."""
    for kind in ("driver", "unreadable", "log"):
        driver = gpu_fake.FakeDriver(rows=True)
        gpu_fake.install(monkeypatch, driver)
        monkeypatch.setenv("TAKANAWA_GPU", "always")
        if kind == "driver":
            driver.fail("cuModuleLoadDataEx", after=1, code=218)       # (the second module: the rows')
        elif kind == "unreadable":
            original = type(gpu_rows.PTX).read_bytes

            def read_bytes(path):
                if path == gpu_rows.PTX:
                    raise OSError(5, "input/output error")
                return original(path)
            monkeypatch.setattr(type(gpu_rows.PTX), "read_bytes", read_bytes)
        else:
            real = type(driver)._cuModuleLoadDataEx

            def refuses(self, out, image, count, options, values):
                if b"tk_rows_f" not in image:
                    return real(self, out, image, count, options, values)
                log = b"ptxas fatal   : aborted \xff\n" + b" x" * 400
                ctypes.memmove(values[2], log, len(log))
                return gpu.CUDA_ERROR_INVALID_PTX
            monkeypatch.setattr(type(driver), "_cuModuleLoadDataEx", refuses)
        before = fresh_counts()
        r = refinement("plain")
        got = state(r, True)
        assert gpu._device.rows_kernels is None and fresh_counts()["rows sums"] == before["rows sums"], kind
        assert fresh_counts()["sums"] > before["sums"] and np.all(np.isfinite(got["matrix"])), kind
        gpu_fake.close(driver)
        monkeypatch.undo()


def test_giving_the_rows_back_never_raises_whatever_one_of_them_does(fake, monkeypatch):
    """`Device.release_extras` (the end of the cycles, `finish`, the exit of the process) goes on to the next one and to the product
    and the context when a `Rows` raises."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    r = refinement("plain")
    state(r, True)
    rows = the_rows_of(r)
    d = rows.device

    def broken():
        raise RuntimeError("the rows cannot be closed")
    monkeypatch.setattr(rows, "close", broken)
    d.release_extras()
    gpu.finish()
    fake.leaks = True
    gpu.release()
    assert gpu._device is None and fake.retained[0] == 0
