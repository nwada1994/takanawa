"""The normal matrix that stays on the card (`takanawa --gpu`, gpu_matrix.py, docs/findings/gpu.md, "Restraints and damping on the
card").  It must be the matrix of the host to the last bit, so every run is compared with the same run whose sum comes back to the host
(`gpu_matrix.keeper` taken out), with the card that is faked (gpu_fake.py, gpu_matrix_fake.py: the kernels on the CPU) and, where there
is one, with the real card, whose kernels are also compared one by one with the steps of the host.  The ways back to the host (a matrix
that single precision cannot factorise, a residual that does not shrink, an inverse that is not trusted, no memory, no kernels), the
projection of D-50, the failures of the card in each step and a matrix that is gone are tried as well."""

import io
import os
import re

import numpy as np
import pytest
from scitbx.array_family import flex
from scitbx.lstbx import normal_eqns

import gpu_fake
from test_gpu_run import needs_cpu_kernel, plan, same_res, steady, inputs        # noqa: F401  (`plan` is a fixture)
from takanawa import gpu, gpu_matrix, gpu_rows, gpu_solve, job, native_rows, refine, single, sparse_rows

pytestmark = needs_cpu_kernel
needs_gpu = pytest.mark.skipif(gpu.unavailable() is not None, reason="no usable NVIDIA GPU: %s" % gpu.unavailable())


def small(monkeypatch):
    """The card solves matrices of any order."""
    monkeypatch.setenv("TAKANAWA_GPU", "always")
    monkeypatch.setattr(gpu_solve, "MIN_ORDER", 2)
    monkeypatch.setattr(gpu_solve, "REFERENCE_ORDER", 1)


@pytest.fixture
def fake(monkeypatch):
    driver = gpu_fake.install(monkeypatch, gpu_fake.FakeDriver(rows=True, solve=True))
    small(monkeypatch)
    yield driver
    gpu_fake.close(driver)
    assert not driver.violations


def restrained(text):
    """Restraints of several kinds on every atom that can take them, and 4 cycles."""
    return re.sub(r"(?m)^L\.S\..*$", "L.S. 4\nSIMU\nRIGU\nDELU\nISOR 0.05", text, count=1)


def unrestrained(text):
    return re.sub(r"(?m)^L\.S\..*$", "L.S. 4", text, count=1)


def with_line(line):
    """`restrained`, and `line` among the instructions (EXTI, SWAT, TWIN and BASF)."""
    return lambda text: restrained(text).replace("L.S. 4", line + "\nL.S. 4", 1)


# 2243923: R-3, atoms on special positions.  1571068 (Pca2_1) and 2243787 (Cc): polar.  2244034 (P1): three polar directions.
STRUCTURES = [("2243923", unrestrained), ("1571068", restrained), ("2244034", restrained), ("2243787", restrained),
              ("1566848", restrained)]


def outputs(folder, name, edit, monkeypatch, card):
    """(exit code, screen, .lst, .res) of a run of a COD structure, with the matrix that stays on the card or (card False) with the
    sum that comes back."""
    folder.mkdir(parents=True, exist_ok=True)
    inputs(folder, name=name, edit=edit)
    stream = io.StringIO()
    here = os.getcwd()
    with monkeypatch.context() as patch:
        if not card:
            patch.setattr(gpu_matrix, "keeper", lambda ls, product: None)
        os.chdir(folder)
        try:
            code = job.run("x", threads=2, stream=stream)
        finally:
            os.chdir(here)
    return code, stream.getvalue(), (folder / "x.lst").read_text(encoding="latin-1"), (folder / "x.res").read_text(encoding="latin-1")


def same(a, b):
    assert a[0] == b[0] == 0
    assert steady(a[1]) == steady(b[1])
    assert steady(a[2]) == steady(b[2])
    assert same_res(a[3], b[3])


def kept(monkeypatch):
    """A list that gets 'kept' for each matrix that stayed on the card and 'back' for each that was brought back."""
    seen = []
    keep, back = gpu_matrix._keep, gpu_matrix.CardMatrix.bring_back

    def spy_keep(*args):
        made = keep(*args)
        if made is not None:
            seen.append("kept")
        return made

    def spy_back(self, ls):
        seen.append("back")
        return back(self, ls)
    monkeypatch.setattr(gpu_matrix, "_keep", spy_keep)
    monkeypatch.setattr(gpu_matrix.CardMatrix, "bring_back", spy_back)
    return seen


def cycles_made(monkeypatch):
    """A list with an entry for each time a cycle is made (a cycle that is made again is two entries)."""
    made, original = [], refine.Refinement._cycle

    def cycle(self):
        made.append(len(self.cycles) + 1)
        return original(self)
    monkeypatch.setattr(refine.Refinement, "_cycle", cycle)
    return made


@pytest.mark.parametrize("name, edit", STRUCTURES)
def test_the_matrix_that_stays_on_the_card_gives_the_output_of_the_matrix_of_the_host(fake, tmp_path, monkeypatch, name, edit):
    seen = kept(monkeypatch)
    before = outputs(tmp_path / "a", name, edit, monkeypatch, False)
    assert seen == [] and not fake.matrix_launches
    after = outputs(tmp_path / "b", name, edit, monkeypatch, True)
    same(before, after)
    assert seen == ["kept"] * 4
    assert fake.matrix_launches["tk_d_reduce"] == 4 and fake.matrix_launches["tk_d_float"] == 4


@pytest.mark.parametrize("name, edit", [("1571068", restrained), ("2244034", restrained)])
def test_nothing_reads_the_matrix_of_the_host_but_its_diagonal(fake, tmp_path, monkeypatch, name, edit):
    # a permanent guard: with the matrix on the card, the elements of the host's triangle off the diagonal are not those of the
    # matrix, so they are NaN here before the damping and the solution
    original = gpu_matrix.CardMatrix.project
    calls = []

    def project(self, ls, columns, floor):
        done = original(self, ls, columns, floor)
        host = ls.normal_matrix_packed_u()
        diagonal = host.matrix_packed_u_diagonal().deep_copy()
        host.fill(float("nan"))
        host.set_selected(flex.size_t(np.ascontiguousarray(gpu_matrix.packed_starts(self.p), dtype=np.uint64)), diagonal)
        calls.append(1)
        return done
    before = outputs(tmp_path / "a", name, edit, monkeypatch, False)
    monkeypatch.setattr(gpu_matrix.CardMatrix, "project", project)
    after = outputs(tmp_path / "b", name, edit, monkeypatch, True)
    assert len(calls) == 4
    same(before, after)


def test_restraint_rows_in_many_chunks_give_the_output_of_one(fake, tmp_path, monkeypatch):
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    monkeypatch.setattr(sparse_rows, "PAIRS_AT_ONCE", 500)          # (both the places and the products, many chunks of rows)
    chunks, original = [], sparse_rows.Rows.places

    def places(self):
        for made in original(self):
            chunks.append(len(made))
            yield made
    monkeypatch.setattr(sparse_rows.Rows, "places", places)
    after = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    same(before, after)
    assert len(chunks) > 8


def test_restraints_without_a_derivative_send_nothing_to_the_card(fake, tmp_path, monkeypatch):
    atom = r"(?m)^(?!UNIT|MERG|FVAR|WGHT)(%s\s+\d+)(\s+-?\d*\.\d+)(\s+-?\d*\.\d+)(\s+-?\d*\.\d+)"

    def fixed(text):          # every coordinate of the two first atoms fixed, and a distance restraint between them
        text = unrestrained(text)
        text = re.sub(r"(?ms)^AFIX\s+[1-9].*?^AFIX\s+0[^\n]*\n", "", text)          # (no riding H)
        names = [m[1].split()[0] for m in re.finditer(atom % r"[A-Z]\w{0,3}", text)][:2]
        for name in names:
            text = re.sub(atom % name, lambda m: m[1] + "".join(" %.6f" % (10 + float(m[k])) for k in (2, 3, 4)), text)
        return text.replace("L.S. 4", "L.S. 4\nDFIX 2.0 %s %s" % tuple(names))
    before = outputs(tmp_path / "a", "1571068", fixed, monkeypatch, False)
    after = outputs(tmp_path / "b", "1571068", fixed, monkeypatch, True)
    same(before, after)
    # (the diagonal is gathered 4 times a cycle and set once; nothing is gathered or scattered for the restraint)
    assert fake.matrix_launches["tk_d_reduce"] == 4
    assert fake.matrix_launches["tk_d_gather"] == 16 and fake.matrix_launches["tk_d_scatter"] == 4


def never_factorises(monkeypatch):
    monkeypatch.setattr(gpu_solve.Solver, "invert", lambda self, n: False)


def never_converges(monkeypatch):
    monkeypatch.setattr(gpu_solve, "TOLERANCE", 1e-30)


def never_trusted(monkeypatch):
    monkeypatch.setattr(gpu_solve, "MAX_VIF", 0.5)


@pytest.mark.parametrize("spoil", [never_factorises, never_converges, never_trusted])
def test_a_solution_that_the_card_does_not_give_brings_the_matrix_back_to_the_host(fake, tmp_path, monkeypatch, spoil):
    spoil(monkeypatch)
    seen = kept(monkeypatch)
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    after = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    same(before, after)
    assert seen == ["kept", "back"] * 4


def two_columns(diagonal):
    # (no structure of the tests has a column below the floor of D-50 in its float cycles: the floor is moved, for both routes, so
    # that two columns are projected out)
    return np.array([3, 7]), float(np.max(diagonal)) * 1e-3


def test_a_column_that_is_projected_out_is_projected_on_the_card(fake, tmp_path, monkeypatch):
    monkeypatch.setattr(refine, "_unidentifiable", two_columns)
    seen = kept(monkeypatch)
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    after = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    same(before, after)
    assert seen == ["kept"] * 4
    # (the diagonal is set twice a cycle, for the projection and for DAMP, and the restraints go back once)
    assert fake.matrix_launches["tk_d_scatter"] == 3 * 4


def test_a_column_that_lost_its_digits_makes_the_cycle_double(fake, tmp_path, monkeypatch):
    monkeypatch.setattr(single, "MIN_KEPT", 1e9)
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    after = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    same(before, after)


@pytest.mark.parametrize("name, edit", [("1571068", restrained)])
def test_without_the_kernels_or_memory_for_the_matrix_the_route_of_the_host_is_taken(tmp_path, monkeypatch, name, edit):
    small(monkeypatch)
    runs = []
    for driver in (gpu_fake.FakeDriver(rows=True, solve=True, matrix=False), gpu_fake.FakeDriver(rows=True, solve=True)):
        gpu.release()
        monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
        gpu_fake.install(monkeypatch, driver)
        if driver.matrix:
            def no_memory(self, product):
                raise gpu.GpuError("out of memory", gpu.CUDA_ERROR_OUT_OF_MEMORY)
            monkeypatch.setattr(gpu_matrix.Work, "__init__", no_memory)
        seen = kept(monkeypatch)
        runs.append(outputs(tmp_path / ("m%d" % driver.matrix), name, edit, monkeypatch, True))
        assert seen == [] and not driver.matrix_launches
        gpu_fake.close(driver)
    same(runs[0], runs[1])


def test_the_memory_for_the_matrix_is_taken_only_where_the_headroom_stays_free(fake, tmp_path, monkeypatch):
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    monkeypatch.setattr(gpu_matrix, "work_bytes", lambda p: 2 ** 50)
    seen = kept(monkeypatch)
    after = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    same(before, after)
    assert seen == [] and not fake.matrix_launches and "** Warning: --gpu" not in after[2]


def refused(self, nbytes):
    raise gpu.GpuError("out of memory", gpu.CUDA_ERROR_OUT_OF_MEMORY)


def none_free(self):
    return 0, 0


@pytest.mark.parametrize("step, attribute, stand_in", [("place", "alloc", refused), ("place", "memory", none_free),
                                                       ("put", "alloc", refused)])
def test_no_memory_for_the_places_brings_the_matrix_back_and_the_cpu_route_is_not_warned_of(fake, tmp_path, monkeypatch, step,
                                                                                            attribute, stand_in):
    monkeypatch.setattr(refine, "_unidentifiable", two_columns)
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    original = getattr(gpu_matrix.CardMatrix, step)

    def without_memory(self, *args):
        with monkeypatch.context() as patch:            # (the memory of the card is out from here to the end of the step)
            patch.setattr(gpu.Device, attribute, stand_in)
            return original(self, *args)
    monkeypatch.setattr(gpu_matrix.CardMatrix, step, without_memory)
    seen = kept(monkeypatch)
    after = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    same(before, after)
    assert seen == ["kept", "back"]         # (the matrix is not kept in the cycles after it)
    assert "** Warning: --gpu" not in after[2] and "** Warning: --gpu" not in after[1]


def numbers(res):
    out = []
    for line in res.splitlines():
        if line.startswith(("TITL", "REM")):
            continue
        for word in line.split():
            try:
                out.append(float(word))
            except ValueError:
                pass
    return np.array(out)


def fail_on(calls, at):
    """A stand-in for a function that works but for its call number `at`, where the card is broken."""
    def stand_in(original):
        def call(self, *args, **kwargs):
            calls.append(1)
            if len(calls) == at:
                raise gpu.GpuError("a test breaks the card", 719)
            return original(self, *args, **kwargs)
        return call
    return stand_in


def break_step(monkeypatch, name, calls, at):
    """The step `name` of CardMatrix fails at its call number `at`, where the step's own failures are (`gpu_matrix._on_card`)."""
    original = getattr(gpu_matrix.CardMatrix, name)
    monkeypatch.setattr(gpu_matrix.CardMatrix, name, gpu_matrix._on_card(fail_on(calls, at)(original.__wrapped__)))


@pytest.mark.parametrize("what, at", [("reduce", 2), ("diagonal", 2), ("rank1", 2), ("set_diagonal", 2), ("make_float", 2),
                                      ("times", 2), ("place", 1), ("gather", 2), ("scatter", 2), ("put", 2), ("read", 2),
                                      ("invert", 2), ("fetch_inverse", 2)])
def test_a_card_that_fails_while_the_matrix_is_on_it_gives_the_cycle_to_the_cpu_with_one_warning(fake, tmp_path, monkeypatch, what,
                                                                                                 at):
    if what == "put":
        monkeypatch.setattr(refine, "_unidentifiable", two_columns)
    if what == "read":
        never_factorises(monkeypatch)
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    calls = []
    if what == "invert":
        monkeypatch.setattr(gpu_solve.Solver, "invert", fail_on(calls, at)(gpu_solve.Solver.invert))
    elif what == "fetch_inverse":
        monkeypatch.setattr(gpu_solve.CardFactor, "fetch_inverse", fail_on(calls, at)(gpu_solve.CardFactor.fetch_inverse))
    else:
        break_step(monkeypatch, what, calls, at)
    made = cycles_made(monkeypatch)
    code, screen, lst, res = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    assert len(calls) >= at and code == 0
    assert screen.count("** Warning: --gpu") == 1 and lst.count("** Warning: --gpu") == 1
    assert len(made) == 5 and len(set(made)) == 4           # (the cycle of the failure was made again, once)
    # the cycles after the failure are the CPU's: the values are those of the card to the precision of the .res
    a, b = numbers(before[3]), numbers(res)
    assert a.shape == b.shape and np.max(np.abs(a - b) / np.maximum(np.abs(a), 1.0)) < 1e-4


def gone_by_a_sum(matrix):
    matrix.product.sum_number += 1


def gone_by_the_card(matrix):
    gpu.release()


@pytest.mark.parametrize("gone", [gone_by_a_sum, gone_by_the_card])
def test_a_matrix_that_is_gone_is_not_read_and_the_cycle_is_made_again(fake, tmp_path, monkeypatch, gone):
    before = outputs(tmp_path / "a", "1571068", restrained, monkeypatch, False)
    original = gpu_matrix.solve
    calls = []

    def solve(ls, matrix, n):
        calls.append(1)
        if len(calls) == 2:
            gone(matrix)
        return original(ls, matrix, n)
    monkeypatch.setattr(gpu_matrix, "solve", solve)
    made = cycles_made(monkeypatch)
    code, screen, lst, res = outputs(tmp_path / "b", "1571068", restrained, monkeypatch, True)
    assert code == 0 and len(made) == 5
    assert screen.count("** Warning: --gpu") == 1 and "is not on the card any more" in lst
    a, b = numbers(before[3]), numbers(res)
    assert a.shape == b.shape and np.max(np.abs(a - b) / np.maximum(np.abs(a), 1.0)) < 1e-4


def without_the_card_s_words(text):
    return [line for line in steady(text) if "--gpu" not in line]


# (SWAT from 0.1 1: from 0 g goes below 0 in the first cycle of these structures, where the run stops)
@pytest.mark.parametrize("name, edit", [("1571068", with_line("EXTI 0.001")), ("1571068", with_line("SWAT 0.1 1")),
                                        ("1571068", with_line("TWIN\nBASF 0.2"))], ids=["EXTI", "SWAT", "BASF"])
def test_a_cycle_made_again_after_the_card_failed_in_it_is_the_cycle_of_a_card_that_failed_before_it(fake, tmp_path, monkeypatch,
                                                                                                     name, edit):
    # the card fails in the solution of the second cycle, with the matrix on it, in one run; in the sum of the second cycle (before
    # anything of the cycle is made) in the other: the cycle that is made again carries nothing of the one that was thrown away
    calls = []
    with monkeypatch.context() as patch:
        patch.setattr(gpu_rows.Rows, "sums", fail_on(calls, 2)(gpu_rows.Rows.sums))
        before = outputs(tmp_path / "a", name, edit, patch, True)
    assert len(calls) == 2
    gpu.release()
    gpu.enable()
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    seen, failures = kept(monkeypatch), []
    break_step(monkeypatch, "make_float", failures, 2)
    after = outputs(tmp_path / "b", name, edit, monkeypatch, True)
    assert seen == ["kept", "kept"] and len(failures) == 2
    assert before[0] == after[0] == 0 and same_res(before[3], after[3])
    assert without_the_card_s_words(before[1]) == without_the_card_s_words(after[1])
    assert without_the_card_s_words(before[2]) == without_the_card_s_words(after[2])


@needs_gpu
@pytest.mark.parametrize("name, edit", STRUCTURES)
def test_the_real_card_gives_the_same_output_with_the_matrix_on_it(tmp_path, monkeypatch, name, edit):
    small(monkeypatch)
    seen = kept(monkeypatch)
    before = outputs(tmp_path / "a", name, edit, monkeypatch, False)
    gpu.release()
    monkeypatch.setattr(gpu, "PLAN", gpu.Plan())
    after = outputs(tmp_path / "b", name, edit, monkeypatch, True)
    same(before, after)
    assert seen == ["kept"] * 4


def bits(a):
    return np.ascontiguousarray(a).tobytes()


@needs_gpu
@pytest.mark.parametrize("p", [1, 127, 128, 129, 257, 1000])
def test_the_kernels_of_the_matrix_are_the_steps_of_the_host_to_the_last_bit(p):
    rng = np.random.default_rng(p)
    d = gpu.device()
    if d.matrix_kernels is None:
        pytest.skip("the card does not take matrix.ptx")
    product = gpu.product(p, 256)
    work = gpu_matrix.Work(product)
    try:
        d.bind()
        square = np.triu(rng.standard_normal((p, p)) * 10.0 ** rng.integers(-6, 6, (p, p)))
        square += np.triu(square, 1).T
        upper = np.triu_indices(p)
        packed = square[upper]
        diagonal = np.diag(square).copy()
        flat = np.zeros(gpu.band_elements(p))

        def load():
            gpu_fake.write_bands(flat, np.triu(square), p)
            work.upload(product.d_pointer, flat)
            d.synchronize(d.compute_stream)

        def stored():
            out = np.empty_like(flat)
            work.download(product.d_pointer, out)
            _, matrix = gpu_fake.read_bands(out.ctypes.data, p)
            return matrix[upper]

        load()
        matrix = gpu_matrix.CardMatrix(work, None)
        assert bits(matrix.diagonal()) == bits(diagonal)

        # gather and scatter: any places of the upper triangle, the diagonal among them
        chosen = rng.permutation(len(packed))[:min(len(packed), 3000)]
        rows, columns = upper[0][chosen], upper[1][chosen]
        work.places, work.values = d.alloc(8 * len(chosen)), d.alloc(8 * len(chosen))
        work.capacity = work.count = len(chosen)
        work.upload(work.places, np.ascontiguousarray(gpu_matrix.d_places(rows, columns, p), dtype=np.int64))
        d.synchronize(d.compute_stream)
        assert bits(matrix.gather()) == bits(packed[chosen])
        values = rng.standard_normal(len(chosen))
        matrix.scatter(values)
        expected = packed.copy()
        expected[chosen] = values
        assert bits(stored()) == bits(expected)

        # the elimination of the scale factor, with the + 0.0 that the host's addition to zeros makes
        load()
        yc, g = rng.standard_normal(p), rng.standard_normal(p)
        yc[0] = g[0] = 0.0
        k, yc2, norm = 1.3, 0.7, 11.0
        expected = packed.copy()
        native_rows.LIB.tk_reduce_packed(p, expected.ctypes.data, yc.ctypes.data, g.ctypes.data, k, yc2, norm)
        matrix.reduce(yc, g, k, yc2, norm)
        assert bits(stored()) == bits(expected + 0.0)

        # an origin-fixing row, as scitbx adds it
        load()
        row, weight = rng.standard_normal(p), 0.031
        host = normal_eqns.linear_ls(p)
        triangle = host.normal_matrix_packed_u()
        triangle += flex.double(packed)
        host.add_equation(0, flex.double(row), weight)
        matrix.rank1(row, weight)
        assert bits(stored()) == bits(host.normal_matrix_packed_u().as_numpy_array())

        # the float matrix of the sweep
        load()
        scale = rng.uniform(0.01, 3.0, p)
        matrix.make_float(scale)
        floats = np.empty(gpu.band_elements(gpu_solve.pad4(p)), dtype=np.float32)
        work.download(work.float_matrix, floats)
        for band in range(-(-p // gpu.TILE_ROWS)):
            first = band * gpu.TILE_ROWS
            count = min(gpu.TILE_ROWS, p - first)
            size = count * (gpu_solve.pad4(p) - first)
            piece = packed[gpu_solve._start(first, p):gpu_solve._start(first + count, p)].copy()
            expected = np.empty(size, dtype=np.float32)
            native_rows.LIB.tk_band_to_float(p, first, count, piece.ctypes.data, scale.ctypes.data, expected.ctypes.data)
            assert bits(floats[gpu_solve.band_offset(band, p):][:size]) == bits(expected), band

        # A x, in the order of the additions of the host
        load()
        x, expected = rng.standard_normal(p), np.zeros(p)
        native_rows.LIB.tk_symv_rows(p, 0, p, packed.ctypes.data, x.ctypes.data, expected.ctypes.data)
        assert bits(matrix.times(x)) == bits(expected)

        # the flag of a sum that is not finite: in the upper triangle only, not in what the bands hold below the diagonal
        def finite():
            d.drv.cuMemsetD32Async(work.flag, 0, 1, d.compute_stream)
            work.launch(gpu_matrix.FINITE, p, [gpu._dev_ptr(product.d_pointer), gpu._c_int(p), gpu._dev_ptr(work.flag)])
            flag = np.zeros(1, dtype=np.int32)
            work.download(work.flag, flag)
            return not flag[0]

        load()
        assert finite()
        below = [(i, j) for i in range(p) for j in range(i // gpu.TILE_ROWS * gpu.TILE_ROWS, i)]
        if below:
            rows, columns = np.array(below).T
            flat[gpu_matrix.d_places(rows, columns, p)] = np.nan
            work.upload(product.d_pointer, flat)
            d.synchronize(d.compute_stream)
            assert finite()
        for i, j, value in [(0, 0, np.inf), (0, p - 1, -np.inf), (p // 2, p // 2, np.nan), (p - 1, p - 1, np.inf)]:
            load()
            flat[gpu_matrix.d_places(np.array([i]), np.array([j]), p)] = value
            work.upload(product.d_pointer, flat)
            d.synchronize(d.compute_stream)
            assert not finite(), (i, j)
    finally:
        work.close()
        gpu.release()
