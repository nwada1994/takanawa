"""Steps P-4a and P-4b: the blocks of reflections of the normal equations in forked workers (takanawa/fork_blocks.py,
docs/findings/fork-normal.md).  Nothing here needs shelxl or the CCDC data: the structures are those of
tests/data/cod, which are in git.  The tests of the workers are skipped where os.fork does not exist (Windows)."""

import ctypes
import io
import os
import signal
import subprocess
import sys
import textwrap
import threading
import time
import warnings
from pathlib import Path

import numpy as np
import pytest
from cctbx import adptbx, xray
from cctbx.array_family import flex

from takanawa import dwcut, fork_blocks, job, native_rows, normal_eqns, reflections
from takanawa import swat as swat_module
from takanawa.dev import cifref, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build
from takanawa.twin import integer_components

COD = Path(__file__).parents[1] / "data" / "cod"
forks = pytest.mark.skipif(not hasattr(os, "fork"), reason="os.fork does not exist here")
openblas = pytest.mark.skipif(not fork_blocks._thread_functions(),
                              reason="no OpenBLAS library with openblas_set_num_threads is loaded")


@pytest.fixture(autouse=True)
def clean(monkeypatch):
    """Every test starts with no record, the workers asked for = 1 and the BLAS not known to be broken.  A process
    that was started in the background (nohup, `&` in a shell without job control) has SIGINT ignored; the tests
    of the signals are written for Python's own handler (as a terminal has it), so it is put in for the test and the
    ignore is put back (P-4b: with SIG_IGN the parent does not touch SIGINT, which the tests of `put_back` and of
    the fork loop are about)."""
    fork_blocks.COUNTS.clear()
    fork_blocks.LAST.clear()
    monkeypatch.setattr(fork_blocks, "_blas_broken", False)
    monkeypatch.setattr(fork_blocks, "_functions", None)
    monkeypatch.setattr(fork_blocks.SETTINGS, "workers", 1)
    monkeypatch.setattr(fork_blocks.SETTINGS, "flush", ())
    sigint = signal.getsignal(signal.SIGINT)
    if sigint == signal.SIG_IGN:
        signal.signal(signal.SIGINT, signal.default_int_handler)
    yield
    if sigint == signal.SIG_IGN:
        signal.signal(signal.SIGINT, signal.SIG_IGN)
    fork_blocks.COUNTS.clear()
    fork_blocks.LAST.clear()


# ---------------------------------------------------------------------------------------------------------
# The workers, with a toy work function

N = 7


def toy_work(starts, normal):
    """What the real work does in the small: the blocks (random rows made from the start) added into `normal`
    as products, and the sums of the right-hand side."""
    yo, yc = np.zeros(N), np.zeros(N)
    yc2 = yoyc = 0.0
    for start in starts:
        block = np.random.default_rng(start).normal(size=(40, N))
        normal += block.T @ block
        for row in block:
            yo += row * 0.5
            yc += row * 0.25
            yc2 += float(row @ row)
            yoyc += float(row.sum())
    return yo, yc, yc2, yoyc


def quiet_fork(real_fork):
    """The fork of a test that wraps os.fork: this module is not takanawa.fork_blocks, so the warning of a fork from a
    process with threads is not filtered out for it."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        return real_fork()


def runs_of(starts, workers):
    return [starts[w * len(starts) // workers:(w + 1) * len(starts) // workers] for w in range(workers)]


def close(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return np.max(np.abs(a - b)) <= 1e-13 * max(np.max(np.abs(b)), 1.0)


@forks
@openblas
@pytest.mark.parametrize("workers", [2, 3, 8])
def test_the_parts_of_the_workers_add_up_to_the_serial_sums(workers):
    starts = list(range(0, 24 * 100, 100))
    normal, yo, yc, yc2, yoyc = fork_blocks.compute(toy_work, N, runs_of(starts, workers))
    serial = np.zeros((N, N))
    expected = toy_work(starts, serial)
    assert close(normal, serial)
    assert close(yo, expected[0]) and close(yc, expected[1])
    assert abs(yc2 - expected[2]) <= 1e-13 * abs(expected[2]) and abs(yoyc - expected[3]) <= 1e-12 * 40 * 24
    assert fork_blocks.LAST["blas_threads"] == [1] * workers
    assert len(fork_blocks.LAST["worker_peak_mib"]) == workers and min(fork_blocks.LAST["worker_peak_mib"]) > 10


@forks
@openblas
def test_the_parts_are_added_in_the_order_of_the_runs():
    # a part that is not the same for each run: run w adds 10**w; the order of the additions is that of the runs
    def work(starts, normal):
        normal += 10.0 ** starts[0]
        return np.full(N, float(starts[0])), np.zeros(N), 1.0, 0.0
    normal, yo, _, yc2, _ = fork_blocks.compute(work, N, [[0], [1], [2], [3]])
    assert normal[0, 0] == ((10.0 ** 0 + 10.0 ** 1) + 10.0 ** 2) + 10.0 ** 3
    assert yo[0] == 6.0 and yc2 == 4.0


@forks
@openblas
def test_more_workers_than_blocks_make_one_worker_for_each_block(monkeypatch):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)
    fork_blocks.configure(16)
    starts = list(range(0, 5 * 100, 100))
    normal, yo, yc, yc2, yoyc = fork_blocks.blocks(toy_work, N, starts, 5 * 40, 100)
    assert fork_blocks.LAST["workers"] == 5 and fork_blocks.LAST["reason"] is None
    assert fork_blocks.COUNTS["forked"] == 1
    serial = np.zeros((N, N))
    toy_work(starts, serial)
    assert close(normal, serial)


@forks
@openblas
def test_the_workers_have_one_blas_thread_and_the_parent_keeps_its_own():
    before = [getter() for _, _, getter in fork_blocks._thread_functions()]
    fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 3))
    assert fork_blocks.LAST["blas_threads"] == [1, 1, 1]
    assert [getter() for _, _, getter in fork_blocks._thread_functions()] == before


# ---------------------------------------------------------------------------------------------------------
# Why the work is serial

def serial_reason(**kwargs):
    arguments = dict(reflections=100000, parameters=300, blocks=49, block_size=2048)
    arguments.update(kwargs)
    return fork_blocks.plan(**arguments)


@forks
def test_one_worker_is_serial():
    assert serial_reason(requested=1) == (1, "one-worker")


def test_without_os_fork_the_work_is_serial(monkeypatch):
    monkeypatch.delattr(os, "fork", raising=False)
    assert serial_reason(requested=8) == (1, "no-fork")


@forks
def test_fewer_than_two_blocks_are_serial():
    assert serial_reason(requested=8, blocks=1) == (1, "few-blocks")
    assert serial_reason(requested=8, blocks=0, reflections=0) == (1, "few-blocks")


@forks
def test_a_small_input_is_serial(monkeypatch):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 100000 * 300 + 1)
    assert serial_reason(requested=8) == (1, "small")
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 100000 * 300)
    assert serial_reason(requested=8).reason != "small"


@forks
@openblas
def test_workers_are_lowered_to_what_the_memory_holds_and_below_two_the_work_is_serial(monkeypatch):
    p = 300
    for workers in (2, 3, 8):
        monkeypatch.setattr(fork_blocks, "memory_limit",
                            lambda workers=workers: fork_blocks.memory_needed(workers, p, 2048))
        assert serial_reason(requested=16, parameters=p) == (workers, None)
        assert fork_blocks.memory_needed(workers + 1, p, 2048) > fork_blocks.memory_needed(workers, p, 2048)
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: fork_blocks.memory_needed(2, p, 2048) - 1)
    assert serial_reason(requested=16, parameters=p) == (1, "memory")
    monkeypatch.setattr(fork_blocks, "memory_limit", lambda: None)
    assert serial_reason(requested=16, parameters=p) == (1, "memory")


def test_the_memory_of_the_workers_is_that_of_the_blocks_the_products_and_the_shared_sums():
    p, w, block = 2441, 8, 2048
    # the children: W (2 P^2 + block P) doubles; the parent: the W shared parts it maps and its own P^2
    assert fork_blocks.memory_needed(w, p, block) == 8 * (w * (2 * p * p + block * p) + w * p * p + p * p)
    assert 1.4e9 < fork_blocks.memory_needed(w, p, block) < 1.6e9      # P-3 measured about 1.0 GiB of workers


def test_the_memory_limit_is_a_fraction_of_the_physical_memory():
    if not hasattr(os, "sysconf") or "SC_PHYS_PAGES" not in os.sysconf_names:
        pytest.skip("the physical memory is not known")
    physical = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    assert 0 < fork_blocks.memory_limit() <= fork_blocks.MEMORY_FRACTION * physical


@forks
def test_without_an_openblas_library_the_work_is_serial(monkeypatch):
    monkeypatch.setattr(fork_blocks, "openblas_libraries", lambda: [])
    assert serial_reason(requested=8) == (1, "blas")


@forks
@openblas
def test_a_worker_that_cannot_limit_its_blas_threads_leaves_the_work_to_the_parent_once(monkeypatch):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)
    fork_blocks.configure(3)

    def refused(count):
        raise fork_blocks.Fallback("blas")
    monkeypatch.setattr(fork_blocks, "limit_blas_threads", refused)
    starts = list(range(0, 800, 100))
    normal, *_ = fork_blocks.blocks(toy_work, N, starts, 320, 100)
    serial = np.zeros((N, N))
    toy_work(starts, serial)
    assert np.array_equal(normal, serial)                   # done by the parent, in order: the serial bits
    assert fork_blocks.COUNTS["blas"] == 1 and fork_blocks.LAST["reason"] == "blas"
    assert fork_blocks._blas_broken
    fork_blocks.blocks(toy_work, N, starts, 320, 100)       # not tried again
    assert fork_blocks.COUNTS["blas"] == 2 and not fork_blocks.COUNTS["forked"]
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_a_failed_fork_leaves_the_work_to_the_parent_after_reaping_the_workers_it_made(monkeypatch):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)
    fork_blocks.configure(4)
    real_fork = os.fork
    calls = []

    def fork_that_fails_the_third_time():
        calls.append(1)
        if len(calls) == 3:
            raise OSError("Resource temporarily unavailable")
        return quiet_fork(real_fork)
    monkeypatch.setattr(os, "fork", fork_that_fails_the_third_time)
    starts = list(range(0, 800, 100))
    normal, *_ = fork_blocks.blocks(toy_work, N, starts, 320, 100)
    assert fork_blocks.COUNTS["fork"] == 1 and fork_blocks.LAST["reason"] == "fork"
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_a_shared_memory_that_cannot_be_made_leaves_the_work_to_the_parent(monkeypatch):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)
    fork_blocks.configure(3)

    def refused(*args, **kwargs):
        raise OSError("Cannot allocate memory")
    monkeypatch.setattr(fork_blocks.mmap, "mmap", refused)
    starts = list(range(0, 800, 100))
    normal, *_ = fork_blocks.blocks(toy_work, N, starts, 320, 100)
    serial = np.zeros((N, N))
    toy_work(starts, serial)
    assert np.array_equal(normal, serial)
    assert fork_blocks.COUNTS["memory"] == 1 and not fork_blocks.COUNTS["forked"]


@forks
@openblas
def test_the_signal_mask_of_the_parent_is_as_it_was_after_the_workers():
    before = signal.pthread_sigmask(signal.SIG_BLOCK, [])
    fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 3))
    assert signal.pthread_sigmask(signal.SIG_BLOCK, []) == before


# ---------------------------------------------------------------------------------------------------------
# Failure, interruption, termination

class Sleepers:
    """A work function whose workers write their pid into `folder` and wait; `act(starts)` is called by them once
    every worker has written its pid."""

    def __init__(self, folder, count, act=None):
        self.folder, self.count, self.act = folder, count, act

    def pids(self):
        return [int(p.name) for p in self.folder.iterdir()]

    def __call__(self, starts, normal):
        (self.folder / str(os.getpid())).write_text("")
        limit = time.time() + 20
        while len(list(self.folder.iterdir())) < self.count and time.time() < limit:
            time.sleep(0.01)
        if self.act is not None:
            self.act(starts)
        time.sleep(60)
        return np.zeros(N), np.zeros(N), 0.0, 0.0


def assert_no_worker_is_left(pids):
    with pytest.raises(ChildProcessError):                  # neither running nor zombie
        os.waitpid(-1, os.WNOHANG)
    for pid in pids:
        with pytest.raises(ProcessLookupError):
            os.kill(pid, 0)


@forks
@openblas
def test_a_worker_that_raised_stops_the_others_and_leaves_the_work_to_the_caller(tmp_path, capfd):
    # (changed in the review of step P-4a: the parent used to raise a RuntimeError here and the worker printed its
    # traceback; now `compute` gives the work back as a Fallback('failed') and the worker prints nothing.  What the
    # parent raises is tested below with `blocks`.)
    def fail(starts):
        if starts == [1]:
            raise ValueError("a worker has failed")
    work = Sleepers(tmp_path, 4, fail)
    began = time.time()
    with pytest.raises(fork_blocks.Fallback) as given_back:
        fork_blocks.compute(work, N, [[0], [1], [2], [3]])
    assert given_back.value.reason == "failed"
    assert time.time() - began < 30
    assert len(work.pids()) == 4
    assert_no_worker_is_left(work.pids())
    assert capfd.readouterr().err == ""                         # no traceback of the worker


@forks
@openblas
def test_a_worker_that_dies_of_a_signal_is_a_failure_too(tmp_path):
    def die(starts):
        if starts == [2]:
            os.kill(os.getpid(), signal.SIGKILL)
    work = Sleepers(tmp_path, 3, die)
    with pytest.raises(RuntimeError, match="failed"):
        fork_blocks.compute(work, N, [[0], [1], [2]])
    assert_no_worker_is_left(work.pids())


@forks
@openblas
def test_an_interrupt_of_the_parent_stops_the_workers(tmp_path):
    if signal.getsignal(signal.SIGINT) is not signal.default_int_handler:
        pytest.skip("SIGINT is not Python's default here")
    work = Sleepers(tmp_path, 3)
    timer = threading.Timer(1.0, os.kill, (os.getpid(), signal.SIGINT))
    timer.start()
    try:
        with pytest.raises(KeyboardInterrupt):
            fork_blocks.compute(work, N, [[0], [1], [2]])
    finally:
        timer.cancel()
    assert len(work.pids()) == 3
    assert_no_worker_is_left(work.pids())


@forks
@openblas
def test_sigterm_of_the_parent_stops_the_workers_and_leaves_the_handler_as_it_was(tmp_path):
    before = signal.getsignal(signal.SIGTERM)
    work = Sleepers(tmp_path, 3)
    timer = threading.Timer(1.0, os.kill, (os.getpid(), signal.SIGTERM))
    timer.start()
    try:
        with pytest.raises(SystemExit) as stopped:
            fork_blocks.compute(work, N, [[0], [1], [2]])
    finally:
        timer.cancel()
    assert stopped.value.code == 128 + signal.SIGTERM
    assert len(work.pids()) == 3
    assert_no_worker_is_left(work.pids())
    assert signal.getsignal(signal.SIGTERM) == before


@forks
@openblas
@pytest.mark.parametrize("signum, error", [(signal.SIGINT, KeyboardInterrupt), (signal.SIGTERM, SystemExit)])
def test_a_signal_between_the_fork_and_the_list_is_raised_after_every_worker_is_on_the_list(
        tmp_path, monkeypatch, signum, error):
    # The window: a signal that another thread of the parent receives is handled (in the main thread) as soon as os.fork
    # has returned, before the pid is on the list.  The handler must only remember it then; the signal is raised
    # after the loop, when every pid is on the list, and then every worker is killed and reaped.
    if signum == signal.SIGINT and signal.getsignal(signum) == signal.SIG_IGN:
        pytest.skip("SIGINT is ignored here")
    originals = {s: signal.getsignal(s) for s in fork_blocks.SIGNALS}
    handlers_seen, forked = [], []
    real_fork = os.fork

    def fork_and_receive_a_signal():
        pid = quiet_fork(real_fork)
        if pid != 0:
            forked.append(pid)
            handlers_seen.append({s: signal.getsignal(s) for s in fork_blocks.SIGNALS})
            if len(forked) == 2:
                sender = threading.Thread(target=os.kill, args=(os.getpid(), signum))
                sender.start()
                sender.join()
                time.sleep(0.2)             # the handler runs here (the main thread) with the pid not on the list
        return pid
    monkeypatch.setattr(os, "fork", fork_and_receive_a_signal)
    work = Sleepers(tmp_path, 3)
    with pytest.raises(error) as stopped:
        fork_blocks.compute(work, N, [[0], [1], [2]])
    if error is SystemExit:
        assert stopped.value.code == 128 + signal.SIGTERM
    assert len(forked) == 3                                 # the loop did not stop at the signal
    for seen in handlers_seen:                              # in the loop the handlers only remember
        assert all(isinstance(getattr(h, "__self__", None), fork_blocks._Handlers) for h in seen.values())
    assert_no_worker_is_left(forked)                        # every worker, the second included
    assert {s: signal.getsignal(s) for s in fork_blocks.SIGNALS} == originals


@forks
@openblas
def test_an_ignored_sigint_that_comes_in_the_fork_loop_stays_ignored(monkeypatch):
    previous = signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        real_fork = os.fork
        count = []

        def fork_and_receive_sigint():
            pid = quiet_fork(real_fork)
            if pid != 0:
                count.append(pid)
                if len(count) == 1:
                    sender = threading.Thread(target=os.kill, args=(os.getpid(), signal.SIGINT))
                    sender.start()
                    sender.join()
                    time.sleep(0.1)
            return pid
        monkeypatch.setattr(os, "fork", fork_and_receive_sigint)
        normal, *_ = fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 3))
        assert normal.shape == (N, N) and len(count) == 3
        assert signal.getsignal(signal.SIGINT) == signal.SIG_IGN
    finally:
        signal.signal(signal.SIGINT, previous)


@forks
@openblas
def test_the_workers_can_be_made_in_a_thread_that_is_not_the_main_one():
    # signal handlers cannot be set there: nothing is changed, the signal mask is all that guards the fork
    done = {}

    def run():
        try:
            done["result"] = fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 3))
        except BaseException as error:      # noqa: BLE001
            done["error"] = error
    thread = threading.Thread(target=run)
    thread.start()
    thread.join()
    assert "error" not in done, done.get("error")
    serial = np.zeros((N, N))
    toy_work(list(range(0, 800, 100)), serial)
    assert close(done["result"][0], serial)
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
@pytest.mark.parametrize("signum, error", [(signal.SIGINT, KeyboardInterrupt), (signal.SIGTERM, SystemExit)])
@pytest.mark.parametrize("when", ["before", "after"])
def test_both_handlers_are_put_back_when_putting_one_back_raises(monkeypatch, signum, error, when):
    # `signal.signal` runs the handler of a signal that has come in and has not been handled, before it changes the
    # handler: what that raises comes out of the call.  Here the call that puts `signum`'s handler back raises once,
    # without having set it ("before"), or after (`after`).  For SIGINT the first call that sets the original handler
    # is `release()` (after every worker is on the list), so these two cases raise there, not in `put_back`; the SIGTERM
    # cases go through the retries of `put_back`.  Both paths must leave the two handlers put back.
    originals = {s: signal.getsignal(s) for s in fork_blocks.SIGNALS}
    real = signal.signal
    raised = []

    def signal_that_raises_once_when_it_puts_one_back(number, handler):
        if number == signum and handler == fork_blocks._installed(originals[signum]) and not raised:
            raised.append(number)
            if when == "after":
                real(number, handler)
            raise error(143) if error is SystemExit else error()
        return real(number, handler)
    monkeypatch.setattr(signal, "signal", signal_that_raises_once_when_it_puts_one_back)
    with pytest.raises(error):
        fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 2))
    monkeypatch.undo()
    assert raised == [signum]
    assert {s: signal.getsignal(s) for s in fork_blocks.SIGNALS} == originals
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
@pytest.mark.parametrize("signum, error", [(signal.SIGINT, KeyboardInterrupt), (signal.SIGTERM, SystemExit)])
def test_the_handlers_are_put_back_however_often_putting_one_back_raises(monkeypatch, signum, error):
    # (step P-4b, L1: `put_back` tried each handler 4 times and then left it as it was; now it tries until the call
    # does not raise.  Every call that raises has used up a signal that had come in.)  The call that puts `signum`'s
    # handler back raises 6 times, without having set it, and the 7th call sets it.
    originals = {s: signal.getsignal(s) for s in fork_blocks.SIGNALS}
    real = signal.signal
    raised = []

    def signal_that_raises_six_times(number, handler):
        if number == signum and handler == fork_blocks._installed(originals[signum]) and len(raised) < 6:
            raised.append(number)
            raise error(143) if error is SystemExit else error()
        return real(number, handler)
    monkeypatch.setattr(signal, "signal", signal_that_raises_six_times)
    with pytest.raises(error):
        fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 2))
    monkeypatch.undo()
    assert raised == [signum] * 6
    assert {s: signal.getsignal(s) for s in fork_blocks.SIGNALS} == originals
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


class Stop(Exception):
    """What the handler of a test raises."""


@pytest.fixture
def handler_of(request):
    """Sets the handler of a signal for the test and puts the one it found back."""
    saved = {}

    def install(signum, handler):
        saved.setdefault(signum, signal.getsignal(signum))
        signal.signal(signum, handler)
    yield install
    for signum, handler in saved.items():
        signal.signal(signum, handler)


def disposition_of_the_workers(starts, normal):
    """A work function that reports what a worker has as the handlers of SIGINT and SIGTERM: normal[0, 0] is 1 for an
    ignored SIGINT, normal[0, 1] is 1 for an ignored SIGTERM, normal[0, 2] is 1 for SIGTERM at its default."""
    normal[0, 0] += signal.getsignal(signal.SIGINT) == signal.SIG_IGN
    normal[0, 1] += signal.getsignal(signal.SIGTERM) == signal.SIG_IGN
    normal[0, 2] += signal.getsignal(signal.SIGTERM) == signal.SIG_DFL
    return np.zeros(N), np.zeros(N), 0.0, 0.0


@forks
@openblas
def test_a_sigterm_that_the_parent_ignores_stays_ignored_for_the_parent_and_the_workers(handler_of, tmp_path):
    # (step P-4b, L4) the parent does not set a handler for it, and a worker does not take the default for it
    handler_of(signal.SIGTERM, signal.SIG_IGN)
    seen = []
    real_fork = os.fork

    def fork_and_look():
        pid = quiet_fork(real_fork)
        if pid != 0:
            seen.append(signal.getsignal(signal.SIGTERM))
        return pid
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(os, "fork", fork_and_look)
        normal, *_ = fork_blocks.compute(disposition_of_the_workers, N, [[0], [1], [2]])
    assert seen == [signal.SIG_IGN] * 3                    # in the fork loop
    assert normal[0, 0] == 3 and normal[0, 1] == 3 and normal[0, 2] == 0      # the workers: SIGINT and SIGTERM ignored
    assert signal.getsignal(signal.SIGTERM) == signal.SIG_IGN


@forks
@openblas
def test_a_sigterm_that_the_parent_ignores_does_not_stop_the_work(handler_of, tmp_path):
    handler_of(signal.SIGTERM, signal.SIG_IGN)
    def work(starts, normal):
        time.sleep(1.0)
        normal += 1.0
        return np.zeros(N), np.zeros(N), 1.0, 0.0
    timer = threading.Timer(0.4, os.kill, (os.getpid(), signal.SIGTERM))
    timer.start()
    try:
        normal, *_ = fork_blocks.compute(work, N, [[0], [1], [2]])
    finally:
        timer.cancel()
    assert normal[0, 0] == 3.0                              # all three workers did their part
    assert signal.getsignal(signal.SIGTERM) == signal.SIG_IGN
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
@pytest.mark.parametrize("signum", [signal.SIGINT, signal.SIGTERM])
def test_the_handler_that_the_parent_has_is_the_one_that_runs_for_a_signal_while_the_workers_run(
        handler_of, tmp_path, signum):
    # (step P-4b, L4) the parent's own handler raises its own exception: not KeyboardInterrupt or SystemExit(143)
    calls = []

    def own(number, frame):
        calls.append(number)
        raise Stop("own handler")
    handler_of(signum, own)
    work = Sleepers(tmp_path, 3)
    timer = threading.Timer(1.0, os.kill, (os.getpid(), signum))
    timer.start()
    try:
        with pytest.raises(Stop):
            fork_blocks.compute(work, N, [[0], [1], [2]])
    finally:
        timer.cancel()
    assert calls == [signum]
    assert len(work.pids()) == 3
    assert_no_worker_is_left(work.pids())                   # the workers are killed and reaped as for the defaults
    assert signal.getsignal(signum) is own                  # and it is the handler again


@forks
@openblas
@pytest.mark.parametrize("signum", [signal.SIGINT, signal.SIGTERM])
def test_a_handler_that_does_not_raise_lets_the_work_go_on(handler_of, signum):
    # a parent that takes the signal in its own way (it sets a flag) is not stopped by the workers' code
    calls = []
    handler_of(signum, lambda number, frame: calls.append(number))

    def work(starts, normal):
        time.sleep(1.0)
        normal += 1.0
        return np.zeros(N), np.zeros(N), 1.0, 0.0
    timer = threading.Timer(0.4, os.kill, (os.getpid(), signum))
    timer.start()
    try:
        normal, *_ = fork_blocks.compute(work, N, [[0], [1], [2]])
    finally:
        timer.cancel()
    assert calls == [signum] and normal[0, 0] == 3.0
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
@pytest.mark.parametrize("signum", [signal.SIGINT, signal.SIGTERM])
def test_the_handler_of_the_parent_runs_for_a_signal_that_came_in_the_fork_loop(handler_of, monkeypatch, tmp_path, signum):
    # the signal is only remembered in the loop, and then the parent's handler is called, once, with every worker on the
    # list: it raises its own exception and the workers are killed and reaped
    calls, forked = [], []

    def own(number, frame):
        calls.append((number, len(forked)))
        raise Stop("own handler")
    handler_of(signum, own)
    real_fork = os.fork

    def fork_and_receive_a_signal():
        pid = quiet_fork(real_fork)
        if pid != 0:
            forked.append(pid)
            if len(forked) == 2:
                sender = threading.Thread(target=os.kill, args=(os.getpid(), signum))
                sender.start()
                sender.join()
                time.sleep(0.2)
        return pid
    monkeypatch.setattr(os, "fork", fork_and_receive_a_signal)
    work = Sleepers(tmp_path, 3)
    with pytest.raises(Stop):
        fork_blocks.compute(work, N, [[0], [1], [2]])
    assert calls == [(signum, 3)]                           # once, after the third worker was made
    assert_no_worker_is_left(forked)
    assert signal.getsignal(signum) is own


@forks
def test_every_worker_is_killed_before_any_is_waited_for(monkeypatch):
    sleepers = [subprocess.Popen(["sleep", "60"]) for _ in range(3)]
    calls = []
    real_kill, real_waitpid = os.kill, os.waitpid
    monkeypatch.setattr(os, "kill", lambda pid, number: (calls.append("kill"), real_kill(pid, number))[1])
    monkeypatch.setattr(os, "waitpid", lambda pid, flags: (calls.append("wait"), real_waitpid(pid, flags))[1])
    reaped = set()
    fork_blocks._kill_and_reap([p.pid for p in sleepers], reaped)
    monkeypatch.undo()
    assert calls == ["kill"] * 3 + ["wait"] * 3
    assert reaped == {p.pid for p in sleepers}
    for p in sleepers:
        p.returncode = 0                # reaped here, not by Popen
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_a_worker_with_an_exception_before_its_own_try_does_not_go_on_in_the_code_of_the_parent():
    # an exception that is raised in the worker between the return of os.fork and the try of `_child`: the parent's
    # code (its except and finally, and the code that called `compute`) must not run in the worker
    script = textwrap.dedent("""
        import numpy as np
        from takanawa import fork_blocks
        def broken(*args):
            raise RuntimeError("an exception right after the fork")
        fork_blocks._child = broken
        def work(starts, normal):
            normal += 1.0
            return np.zeros(3), np.zeros(3), 0.0, 0.0
        try:
            fork_blocks.compute(work, 3, [[0], [1], [2]])
        except BaseException as error:
            print("raised", type(error).__name__, getattr(error, "reason", ""))
        print("end")
        """)
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=120,
                          env=dict(os.environ, PYTHONPATH=str(Path(fork_blocks.__file__).parents[1])))
    assert done.returncode == 0, done.stderr
    assert done.stdout.splitlines() == ["raised Fallback failed", "end"]      # once: the parent's lines
    assert done.stderr == ""


@forks
@openblas
def test_an_exception_in_a_worker_is_raised_by_the_parent_as_the_serial_loop_raises_it(capfd):
    fork_blocks.configure(3)
    starts = list(range(0, 800, 100))

    def work(starts, normal):
        raise ValueError("a value that is wrong: 3.14")
    with pytest.raises(ValueError) as serial:
        work(starts, np.zeros((N, N)))
    with pytest.raises(ValueError) as forked, pytest.MonkeyPatch.context() as patch:
        patch.setattr(fork_blocks, "MIN_WORK", 0)
        fork_blocks.blocks(work, N, starts, 320, 100)
    assert type(forked.value) is type(serial.value) and str(forked.value) == str(serial.value)
    assert fork_blocks.COUNTS["failed"] == 1 and fork_blocks.LAST["reason"] == "failed"
    assert capfd.readouterr().err == ""                     # no traceback of a worker: nothing differs from -t1
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_a_failure_that_only_a_worker_has_leaves_the_serial_sums(monkeypatch, capfd):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)
    fork_blocks.configure(3)
    parent = os.getpid()
    starts = list(range(0, 800, 100))

    def work(run, normal):
        if os.getpid() != parent:
            raise MemoryError("only in a worker")
        return toy_work(run, normal)
    normal, *rest = fork_blocks.blocks(work, N, starts, 320, 100)
    serial = np.zeros((N, N))
    expected = toy_work(starts, serial)
    assert np.array_equal(normal, serial) and np.array_equal(rest[0], expected[0])     # the serial bits
    assert fork_blocks.COUNTS["failed"] == 1 and not fork_blocks.COUNTS["forked"]
    assert capfd.readouterr().err == ""
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_a_worker_that_dies_of_a_signal_is_a_runtime_error_of_the_parent_not_a_second_try(monkeypatch):
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)
    fork_blocks.configure(3)
    parent = os.getpid()

    def work(run, normal):
        if os.getpid() != parent and run[0] == 200:
            os.kill(os.getpid(), signal.SIGKILL)
        return toy_work(run, normal)
    with pytest.raises(RuntimeError, match="worker process of the normal equations failed"):
        fork_blocks.blocks(work, N, list(range(0, 600, 100)), 240, 100)
    assert not fork_blocks.COUNTS["failed"]
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_a_worker_does_not_look_for_the_blas_libraries(monkeypatch):
    # the parent finds the functions that set and read the BLAS thread count; a worker only calls them
    parent = os.getpid()

    def only_in_the_parent(real):
        def guarded(*args, **kwargs):
            if os.getpid() != parent:
                raise RuntimeError("a worker looked for the libraries")
            return real(*args, **kwargs)
        return guarded
    for owner, name in ((fork_blocks, "openblas_libraries"), (fork_blocks, "_thread_functions"),
                        (ctypes, "CDLL")):
        monkeypatch.setattr(owner, name, only_in_the_parent(getattr(owner, name)))
    original_open = open
    monkeypatch.setattr("builtins.open", only_in_the_parent(original_open))        # /proc/self/maps
    fork_blocks.compute(toy_work, N, runs_of(list(range(0, 800, 100)), 3))
    monkeypatch.undo()
    assert fork_blocks.LAST["blas_threads"] == [1, 1, 1]
    assert fork_blocks.LAST["blas_libraries"] and all(os.path.exists(path) for path in fork_blocks.LAST["blas_libraries"])


# ---------------------------------------------------------------------------------------------------------
# The workers' end, the output, the warning

@forks
@openblas
def test_a_worker_ends_with_os_exit_so_that_what_the_parent_has_not_flushed_is_written_once(tmp_path):
    # the parent's buffered line (not flushed: no flush function is given) must not be written again by a worker
    path = tmp_path / "out.txt"
    script = textwrap.dedent("""
        import sys
        import numpy as np
        from takanawa import fork_blocks
        f = open(sys.argv[1], "w")
        f.write("a line of the parent\\n")
        print("a line of the terminal")             # sys.stdout (a pipe: block-buffered) is flushed by compute
        def work(starts, normal):
            normal += 1.0
            return np.zeros(3), np.zeros(3), 0.0, 0.0
        fork_blocks.compute(work, 3, [[0], [1], [2]])
        f.write("the next line\\n")
        f.close()
        """)
    done = subprocess.run([sys.executable, "-c", script, str(path)], capture_output=True, text=True, timeout=120,
                          env=dict(os.environ, PYTHONPATH=str(Path(fork_blocks.__file__).parents[1])))
    assert done.returncode == 0, done.stderr
    assert path.read_text() == "a line of the parent\nthe next line\n"
    assert done.stdout == "a line of the terminal\n"
    assert done.stderr == ""


@forks
@openblas
def test_the_functions_to_flush_are_called_before_the_fork(tmp_path):
    seen = []

    def work(starts, normal):
        return np.zeros(3), np.zeros(3), 0.0, 0.0
    fork_blocks.configure(2, flush=(lambda: seen.append("flushed"),))
    fork_blocks.compute(work, 3, [[0], [1]])
    assert seen == ["flushed"]


@forks
@openblas
def test_the_fork_does_not_warn_of_the_threads_of_the_parent():
    # (changed in the review of step P-4a: the warning is filtered once, when the module is read, so that a
    # `simplefilter("always")` in this process would put it back; a process of its own, started with
    # `-W always`, is the test: the real warning, from the real module name.  The control is the same fork made by
    # the script itself, whose module has another name.)
    script = textwrap.dedent("""
        import os, threading, warnings
        import numpy as np
        from takanawa import fork_blocks
        seen = []
        warnings.showwarning = lambda message, category, filename, lineno, file=None, line=None: seen.append(
            (category.__name__, str(message)))
        stop = threading.Event()
        thread = threading.Thread(target=stop.wait, daemon=True)
        thread.start()
        def work(starts, normal):
            normal += 1.0
            return np.zeros(3), np.zeros(3), 0.0, 0.0
        normal, *_ = fork_blocks.compute(work, 3, [[0], [1]])
        assert normal[0, 0] == 2.0 and fork_blocks.LAST["blas_threads"] == [1, 1]
        assert seen == [], seen
        pid = os.fork()
        if pid == 0:
            os._exit(0)
        os.waitpid(pid, 0)
        print(len(seen), seen[0][0] if seen else "")
        stop.set()
        thread.join()
        """)
    done = subprocess.run([sys.executable, "-W", "always::DeprecationWarning", "-c", script], capture_output=True,
                          text=True, timeout=120,
                          env=dict(os.environ, PYTHONPATH=str(Path(fork_blocks.__file__).parents[1])))
    assert done.returncode == 0, done.stderr
    assert done.stderr == ""
    if done.stdout == "0 \n":
        pytest.skip("this Python does not warn of a fork from a process with threads")
    assert done.stdout == "1 DeprecationWarning\n"      # the control: the same fork from another module warns


@forks
@openblas
def test_the_fork_does_not_clear_the_once_per_place_of_the_other_warnings():
    # `warnings.catch_warnings()` changes the version of the filters when it is left and so empties every
    # `__warningregistry__`: a warning of the default kind that was shown once is shown again.  It is not used.
    script = textwrap.dedent("""
        import threading, warnings
        import numpy as np
        from takanawa import fork_blocks
        shown = []
        warnings.showwarning = lambda message, *args, **kwargs: shown.append(str(message))
        registry = {}
        def emit():
            warnings.warn_explicit("a warning of the default kind", UserWarning, "place.py", 7, registry=registry)
        emit()
        emit()
        assert shown == ["a warning of the default kind"], shown
        stop = threading.Event()
        thread = threading.Thread(target=stop.wait, daemon=True)
        thread.start()
        def work(starts, normal):
            normal += 1.0
            return np.zeros(3), np.zeros(3), 0.0, 0.0
        for _ in range(3):
            fork_blocks.compute(work, 3, [[0], [1]])
        emit()
        stop.set()
        thread.join()
        assert shown == ["a warning of the default kind"], shown
        print("once")
        """)
    done = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=120,
                          env=dict(os.environ, PYTHONPATH=str(Path(fork_blocks.__file__).parents[1])))
    assert done.returncode == 0, done.stderr
    assert done.stdout == "once\n" and done.stderr == ""


@forks
def test_the_warning_that_is_kept_back_exists():
    # the control of the test above: this Python warns of a fork from a process with a thread
    stop = threading.Event()
    thread = threading.Thread(target=stop.wait, daemon=True)
    thread.start()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            pid = os.fork()
            if pid == 0:
                os._exit(0)
        os.waitpid(pid, 0)
    finally:
        stop.set()
        thread.join()
    if not any(issubclass(w.category, DeprecationWarning) for w in caught):
        pytest.skip("this Python does not warn of a fork from a process with threads")


# ---------------------------------------------------------------------------------------------------------
# The normal equations of a structure

def written(cod_id, tmp_path, add=()):
    d = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    (tmp_path / "x.ins").write_text(shelxl.edited(d.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"}, add=add),
                                    encoding="latin-1")
    (tmp_path / "x.hkl").write_text(d.hkl_text, encoding="latin-1")


def equations(ls):
    packed, rhs = normal_eqns.data_normal_equations(ls)
    return packed.as_numpy_array(), rhs.as_numpy_array(), np.array(ls.scale_cross[0]), ls.scale_cross[1]


def serial_equations_of_before(ls):
    """data_normal_equations of a plain input as it was before step P-4a (the one loop, in this process)."""
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    indices = ls.observations.fo_sq.indices()
    fo = ls.observations.fo_sq.data().as_numpy_array()
    fc = ls.fc_sq.data().as_numpy_array()
    weights = ls.weights.as_numpy_array()
    n = jac.n_rows
    normal = np.zeros((n, n))
    yo_grad = flex.double(n, 0)
    yc_grad = flex.double(n, 0)
    yc2 = yoyc = 0.0
    linearisation = ls.one_h_linearisation
    for start in range(0, len(indices), normal_eqns.BLOCK_SIZE):
        end = min(start + normal_eqns.BLOCK_SIZE, len(indices))
        design = np.empty((end - start, n))
        for row, index in enumerate(range(start, end)):
            linearisation.linearise(indices[index])
            grad = jac * linearisation.grad_observable
            design[row] = grad.as_numpy_array()
            w, o, c = float(weights[index]), float(fo[index]), float(fc[index])
            yo_grad += grad * (w * o)
            yc_grad += grad * (w * c)
            yc2 += w * c * c
            yoyc += w * o * c
        sw = np.sqrt(weights[start:end])
        design *= sw[:, None]
        normal += design.T @ design
    yo_grad = yo_grad.as_numpy_array()
    yc_grad = yc_grad.as_numpy_array()
    k = ls.scale_factor()
    grad_k = (yo_grad - 2 * k * yc_grad) / yc2
    rhs = k * (yo_grad - k * yc_grad) + grad_k * (yoyc - k * yc2)
    normal *= k * k
    normal += k * (np.outer(yc_grad, grad_k) + np.outer(grad_k, yc_grad))
    normal += yc2 * np.outer(grad_k, grad_k)
    normal /= ls.sum_w_yo_sq()
    rhs /= ls.sum_w_yo_sq()
    return normal[np.triu_indices(n)], rhs, k * yc_grad, yc2


@pytest.fixture(scope="module")
def structure():
    """The refinement of a COD structure (2243923: 67 parameters) with its objective built.  The observed
    intensities are changed as tests/test_blas3_product.py does, so that the right-hand side, which is the small
    difference of two large vectors, is not near zero."""
    deposit = cifref.read_deposit(COD / "2243923.cif")
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    fo = fo.customized_copy(data=fo.data() * flex.double(1.1 + 0.2 * np.sin(np.arange(fo.size()))))
    r = Refinement(model, fo, damping=3, limse=0.05, riding_u="shelxl", weighting_b="smtbx",
                   may_parallelise=False)
    r._set_weighting()
    r.ls.build_up()
    return r


@pytest.fixture
def small_blocks(monkeypatch):
    """Blocks of 100 reflections: 28 blocks of this structure, as the tests of the blocks do not need 100000 rows.
    The C++ kernel (native_rows), which takes the plain path from the forked blocks, is put away."""
    monkeypatch.setattr(native_rows, "LIB", None)
    monkeypatch.setattr(normal_eqns, "BLOCK_SIZE", 100)
    monkeypatch.setattr(fork_blocks, "MIN_WORK", 0)


@forks
@pytest.mark.parametrize("condition", ["one-worker", "memory"])
def test_the_serial_path_has_the_bits_of_the_loop_of_before(structure, small_blocks, monkeypatch, condition):
    ls = structure.ls
    packed, rhs, cross, yc2 = serial_equations_of_before(ls)
    if condition == "one-worker":
        fork_blocks.configure(1)                            # -t1
    else:
        fork_blocks.configure(8)
        monkeypatch.setattr(fork_blocks, "memory_limit", lambda: 1)
    mine = equations(ls)
    assert np.array_equal(mine[0], packed) and np.array_equal(mine[1], rhs)
    assert np.array_equal(mine[2], cross) and mine[3] == yc2
    assert fork_blocks.COUNTS[condition] == 1


@forks
@openblas
@pytest.mark.parametrize("workers", [2, 3, 8, 40])
def test_the_forked_normal_equations_are_those_of_the_serial_loop(structure, small_blocks, workers):
    ls = structure.ls
    packed, rhs, cross, yc2 = serial_equations_of_before(ls)
    fork_blocks.configure(workers)
    mine = equations(ls)
    blocks = -(-len(ls.observations.fo_sq.indices()) // 100)
    assert fork_blocks.LAST["workers"] == min(workers, blocks) and fork_blocks.LAST["reason"] is None
    assert fork_blocks.LAST["blas_threads"] == [1] * min(workers, blocks)
    assert np.max(np.abs(mine[0] - packed)) <= 1e-13 * np.max(np.abs(packed))
    # The right-hand side is the small difference of two large vectors (k yo and k^2 yc, which the product adds in
    # smtbx's order), and the workers add the blocks in another association: its difference is measured against
    # the size of the vectors it is the difference of (scale_cross holds k yc).
    terms = ls.scale_factor() * np.max(np.abs(cross)) / ls.sum_w_yo_sq()
    assert np.max(np.abs(mine[1] - rhs)) <= 1e-13 * terms
    assert np.max(np.abs(mine[2] - cross)) <= 1e-13 * np.max(np.abs(cross))
    assert abs(mine[3] - yc2) <= 1e-13 * abs(yc2)


@forks
@openblas
def test_the_forked_run_is_the_same_each_time(structure, small_blocks):
    fork_blocks.configure(4)
    first, second = equations(structure.ls), equations(structure.ls)
    assert all(np.array_equal(a, b) for a, b in zip(first[:3], second[:3]))


@pytest.mark.parametrize("condition", ["no-fork", "small", "few-blocks", "memory", "blas"])
def test_each_serial_condition_gives_the_bits_of_the_serial_loop(structure, small_blocks, monkeypatch, condition):
    if condition != "no-fork" and not hasattr(os, "fork"):
        pytest.skip("without os.fork the reason is always no-fork")
    ls = structure.ls
    fork_blocks.configure(4)
    if condition == "no-fork":
        monkeypatch.delattr(os, "fork", raising=False)
    elif condition == "small":
        monkeypatch.setattr(fork_blocks, "MIN_WORK", 10 ** 12)
    elif condition == "few-blocks":
        monkeypatch.setattr(normal_eqns, "BLOCK_SIZE", 10 ** 6)
    elif condition == "memory":
        monkeypatch.setattr(fork_blocks, "memory_limit", lambda: 1)
    elif condition == "blas":
        monkeypatch.setattr(fork_blocks, "openblas_libraries", lambda: [])
    packed, rhs, cross, yc2 = serial_equations_of_before(ls)
    mine = equations(ls)
    assert np.array_equal(mine[0], packed) and np.array_equal(mine[1], rhs)
    assert np.array_equal(mine[2], cross) and mine[3] == yc2
    assert fork_blocks.LAST["reason"] == condition
    assert fork_blocks.COUNTS[condition] >= 1 and not fork_blocks.COUNTS["forked"]


# ---------------------------------------------------------------------------------------------------------
# The paths of the rows that the workers carry since step P-4b: Debye-Waller correction, SWAT, EXTI, merohedral twins

def refinement_of(cod_id, setup=None, **arguments):
    """The refinement of a COD structure with its objective built, as the `structure` fixture makes it, with the
    correction of `arguments` (extinction, swat, twin_components) and `setup(model)` called before the refinement
    is made (it can set an atom's U)."""
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    text = shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    fo = fo.customized_copy(data=fo.data() * flex.double(1.1 + 0.2 * np.sin(np.arange(fo.size()))))
    if setup is not None:
        setup(model)
    r = Refinement(model, fo, damping=3, limse=0.05, riding_u="shelxl", weighting_b="smtbx", may_parallelise=False,
                   **arguments)
    r._set_weighting()
    r.ls.build_up()
    return r


def extinction_of(model):
    extinction = xray.shelx_extinction_correction(model.xray_structure.unit_cell(), model.wavelength, 0.01)
    extinction.grad = True
    return extinction


def negative_u_atom(model):
    """The first anisotropic carbon gets a principal value of -0.2, below the calculation floor: its U is held and
    the Debye-Waller correction (dwcut.py) is on."""
    xs = model.xray_structure
    for scatterer in xs.scatterers():
        if scatterer.flags.use_u_aniso() and scatterer.scattering_type[0] == "C":
            scatterer.u_star = adptbx.u_cart_as_u_star(xs.unit_cell(), (0.03, 0.03, -0.2, 0, 0, 0))
            return
    raise AssertionError("no anisotropic carbon")


def carried(ls):
    """The corrections that the rows of `ls` carry, as the names the tests give the paths."""
    names = []
    if getattr(ls, "dw_correction", None) is not None:
        names.append("dw")
    if getattr(ls, "swat", None) is not None:
        names.append("swat")
    if isinstance(ls.reparametrisation.extinction, xray.shelx_extinction_correction):
        names.append("exti")
    if len(ls.observations.merohedral_components):
        names.append("twin%d" % len(ls.observations.merohedral_components))
    return "+".join(names)


def _model_of(cod_id):
    deposit = cifref.read_deposit(COD / ("%s.cif" % cod_id))
    return build.build(shelxl.edited(deposit.res_text, drop={"ACTA", "EXTI", "TWIN", "BASF"}),
                       disp_defaults=deposit.reference.dispersion)


PATHS = {
    # name: (the COD structure, the arguments of the refinement made from the model, setup of the model)
    "dw": ("2243923", lambda model: {}, negative_u_atom),
    "exti": ("2243923", lambda model: {"extinction": extinction_of(model)}, None),
    "swat": ("2243923", lambda model: {"swat": swat_module.Swat(0.3, 3.0)}, None),
    # the inversion twin of the command (2022948 has no centre), and a twin of three components (the 3-fold axis of 2243923
    # that keeps its lattice: the form factors of a component are those of the measured index in the kernel, so a law that
    # does not keep the metric differs from smtbx's route, and one that makes an index that the centring extinguishes does
    # too, as shelxl has it: tests/unit/test_twin_rules.py)
    "twin1": ("2022948", lambda model: {"twin_components": integer_components([-1, 0, 0, 0, -1, 0, 0, 0, -1], 2, [0.3])},
              None),
    "twin2": ("2243923", lambda model: {"twin_components": integer_components([0, 1, 0, -1, -1, 0, 0, 0, 1], 3,
                                                                            [0.2, 0.3])}, None),
    "dw+exti": ("2243923", lambda model: {"extinction": extinction_of(model)}, negative_u_atom),
    "exti+twin1": ("2022948", lambda model: {"extinction": extinction_of(model),
                                             "twin_components": integer_components([-1, 0, 0, 0, -1, 0, 0, 0, -1], 2,
                                                                                   [0.3])}, None),
}


@pytest.fixture(scope="module", params=sorted(PATHS))
def path_structure(request):
    """(name, the refinement of the structure with that path's rows built)."""
    cod_id, arguments, setup = PATHS[request.param]
    # (the extinction object holds the unit cell and the wavelength only: those of a model of the same structure)
    r = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
    assert carried(r.ls) == request.param, (request.param, carried(r.ls))
    return request.param, r


@forks
@openblas
@pytest.mark.parametrize("workers", [2, 3])
def test_the_forked_normal_equations_of_each_path_are_those_of_the_serial_loop(path_structure, small_blocks, workers):
    ls = path_structure[1].ls
    fork_blocks.configure(1)
    serial = equations(ls)
    assert fork_blocks.LAST["reason"] == "one-worker"
    fork_blocks.configure(workers)
    mine = equations(ls)
    blocks = -(-len(ls.observations.fo_sq.indices()) // 100)
    assert fork_blocks.LAST["workers"] == min(workers, blocks) == workers and fork_blocks.LAST["reason"] is None
    assert fork_blocks.LAST["blas_threads"] == [1] * workers
    assert fork_blocks.COUNTS["forked"] == 1 and not fork_blocks.COUNTS["failed"]
    # the same measures as for the plain path: the right-hand side against the size of the vectors it is the
    # difference of (scale_cross holds k yc)
    assert np.max(np.abs(mine[0] - serial[0])) <= 1e-13 * np.max(np.abs(serial[0]))
    terms = ls.scale_factor() * np.max(np.abs(serial[2])) / ls.sum_w_yo_sq()
    assert np.max(np.abs(mine[1] - serial[1])) <= 1e-13 * terms
    assert np.max(np.abs(mine[2] - serial[2])) <= 1e-13 * np.max(np.abs(serial[2]))
    assert abs(mine[3] - serial[3]) <= 1e-13 * abs(serial[3])


@forks
@openblas
def test_a_forked_path_is_the_same_each_time(path_structure, small_blocks):
    fork_blocks.configure(3)
    first, second = equations(path_structure[1].ls), equations(path_structure[1].ls)
    assert all(np.array_equal(a, b) for a, b in zip(first[:3], second[:3]))


@pytest.fixture(scope="module")
def hklf5_structure(tmp_path_factory):
    """The refinement of an HKLF 5 COD structure (2023298: two domains, 2745 measurements, 49 parameters) with its
    objective built, of another one with a group of components of a dropped group (2023092: three domains) and of one with EXTI (2023478:
    two domains; the rows carry the extinction of the mixed intensity, T-1c)."""
    made = {}
    for cod_id in ("2023298", "2023092", "2023478"):
        d = tmp_path_factory.mktemp("hklf5_" + cod_id)
        deposit = cifref.read_deposit(COD / "hklf5" / ("%s.cif" % cod_id))
        (d / "x.ins").write_text(shelxl.edited(deposit.res_text, drop={"ACTA"}, ls_cycles=0), encoding="latin-1")
        (d / "x.hkl").write_text(deposit.hkl_text, encoding="latin-1")
        r = job.refine_files(d / "x.ins", d / "x.hkl", d / "x.res", strict=True).refinement
        assert r.hklf5 is not None and r.twin_fractions[0].grad
        r._setup()
        r._set_weighting()
        r.ls.build_up()
        made[cod_id] = r
    return made


@forks
@openblas
@pytest.mark.parametrize("cod_id", ["2023298", "2023092", "2023478"])
@pytest.mark.parametrize("workers", [2, 3])
def test_the_forked_normal_equations_of_hklf5_data_are_those_of_the_serial_loop(hklf5_structure, small_blocks, cod_id, workers):
    """The rows of the measurements with the lines of their components (normal_eqns.hklf5_rows) go to the workers like
    any other path: the closure holds the components, the workers read it."""
    ls = hklf5_structure[cod_id].ls
    assert len(ls.observations.twin_fractions) and ls.hklf5 is not None
    assert (hklf5_structure[cod_id].extinction is not None) == (cod_id == "2023478")
    fork_blocks.configure(1)
    serial = equations(ls)
    assert fork_blocks.LAST["reason"] == "one-worker"
    fork_blocks.configure(workers)
    mine = equations(ls)
    blocks = -(-len(ls.observations.fo_sq.indices()) // 100)
    assert fork_blocks.LAST["workers"] == min(workers, blocks) == workers and fork_blocks.LAST["reason"] is None
    assert fork_blocks.COUNTS["forked"] == 1 and not fork_blocks.COUNTS["failed"]
    assert np.max(np.abs(mine[0] - serial[0])) <= 1e-13 * np.max(np.abs(serial[0]))
    terms = ls.scale_factor() * np.max(np.abs(serial[2])) / ls.sum_w_yo_sq()
    assert np.max(np.abs(mine[1] - serial[1])) <= 1e-13 * terms
    assert np.max(np.abs(mine[2] - serial[2])) <= 1e-13 * np.max(np.abs(serial[2]))
    assert abs(mine[3] - serial[3]) <= 1e-13 * abs(serial[3])


@forks
@openblas
def test_the_forked_hklf5_run_is_the_same_each_time(hklf5_structure, small_blocks):
    fork_blocks.configure(3)
    ls = hklf5_structure["2023298"].ls
    first, second = equations(ls), equations(ls)
    assert all(np.array_equal(a, b) for a, b in zip(first[:3], second[:3]))


def test_twin_fractions_without_the_hklf5_set_do_not_reach_the_blocks(structure, small_blocks, monkeypatch):
    # (the rows of twin fractions are the HKLF 5 rows: without the set that holds the lines of the components,
    # `_refuse_unsupported_corrections` stops before any block is made, so no worker is made for it)
    class Observations:
        """The observations of the refinement, with one HKLF 5 twin fraction (batch scale) added."""
        def __init__(self, real):
            self.real = real
            self.twin_fractions = [object()]

        def __getattr__(self, name):
            return getattr(self.real, name)
    monkeypatch.setattr(structure.ls, "observations", Observations(structure.ls.observations))
    fork_blocks.configure(3)
    with pytest.raises(NotImplementedError, match="twin fractions without the HKLF 5 set"):
        normal_eqns.data_normal_equations(structure.ls)
    assert not fork_blocks.COUNTS and not fork_blocks.LAST


class FailsEvery:
    """The one_h_linearisation of a test: the real one, but its `linearise` raises at every `every`-th call (counted
    from the process's first call: a worker inherits the count of the parent, so the same call is not the failing one
    in each process; the message is the same)."""

    def __init__(self, real, every):
        self.real, self.every, self.calls = real, every, 0

    def linearise(self, h):
        self.calls += 1
        if self.calls % self.every == 0:
            raise ValueError("the structure factor cannot be linearised: 2.5")
        return self.real.linearise(h)

    def __getattr__(self, name):
        return getattr(self.real, name)


def raise_value_error(*args, **kwargs):
    raise ValueError("a value of the correction that is wrong: 3.14")


@forks
@openblas
@pytest.mark.parametrize("name, patch", [
    ("dw", lambda monkeypatch, ls: monkeypatch.setattr(dwcut.Correction, "differences", raise_value_error)),
    ("exti", lambda monkeypatch, ls: monkeypatch.setattr(normal_eqns, "extinction_gradient", raise_value_error)),
    ("swat", lambda monkeypatch, ls: monkeypatch.setattr(normal_eqns, "swat_gradient", raise_value_error)),
    ("twin1", lambda monkeypatch, ls: monkeypatch.setattr(ls, "one_h_linearisation",
                                                          FailsEvery(ls.one_h_linearisation, 150))),
    ("twin2", lambda monkeypatch, ls: monkeypatch.setattr(ls, "one_h_linearisation",
                                                          FailsEvery(ls.one_h_linearisation, 150))),
])
def test_an_exception_in_a_worker_of_each_path_is_raised_by_the_parent_as_t1_raises_it(
        path_structure_named, small_blocks, monkeypatch, capfd, name, patch):
    # an exception of the correction (differences of the Debye-Waller correction, the extinction or SWAT chain
    # rule, the linearisation of a twin component) inside a worker: the parent does the work again, and what it
    # raises is what `-t1` raises, with no traceback of the worker on the standard error
    ls = path_structure_named(name).ls
    patch(monkeypatch, ls)
    fork_blocks.configure(1)
    with pytest.raises(ValueError) as serial:
        equations(ls)
    fork_blocks.configure(3)
    capfd.readouterr()
    with pytest.raises(ValueError) as forked:
        equations(ls)
    assert type(forked.value) is type(serial.value) and str(forked.value) == str(serial.value)
    assert fork_blocks.COUNTS["failed"] == 1 and fork_blocks.LAST["reason"] == "failed"
    assert capfd.readouterr().err == ""
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@pytest.fixture(scope="module")
def path_structure_named():
    """A function that gives the refinement of a path by its name (made once for each)."""
    made = {}

    def get(name):
        if name not in made:
            cod_id, arguments, setup = PATHS[name]
            made[name] = refinement_of(cod_id, setup, **arguments(_model_of(cod_id)))
        return made[name]
    return get


@forks
@openblas
def test_a_run_of_the_command_with_workers_writes_its_lines_once(tmp_path, small_blocks, capfd):
    texts = {}
    for threads in (1, 3):
        folder = tmp_path / ("t%d" % threads)
        folder.mkdir()
        written("2243923", folder)
        stream = io.StringIO()
        assert job.run(str(folder / "x"), threads=threads, stream=stream) == 0
        texts[threads] = (stream.getvalue(), (folder / "x.lst").read_text(encoding="latin-1"))
    assert fork_blocks.COUNTS["one-worker"] >= 2 and fork_blocks.COUNTS["forked"] >= 2
    assert fork_blocks.SETTINGS.workers == 1 and fork_blocks.SETTINGS.flush == ()    # the run's setting is undone
    for position in (0, 1):                                  # the terminal's lines, name.lst's lines
        serial, forked = texts[1][position], texts[3][position]
        assert len(forked.splitlines()) == len(serial.splitlines())
        for line in ("Command line parameters", "threads on", "Total elapsed time"):
            assert forked.count(line) == 1, line
    assert capfd.readouterr().err == ""
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_an_exception_of_the_blocks_is_the_same_line_of_the_run_with_workers_and_without(
        tmp_path, small_blocks, monkeypatch, capfd):
    class Numpy:
        """numpy, but the square root of the weights (which only the blocks of the normal equations take) fails."""
        def __getattr__(self, name):
            return getattr(np, name)

        def sqrt(self, *args, **kwargs):
            raise ValueError("the weights cannot be used")
    monkeypatch.setattr(normal_eqns, "np", Numpy())
    lines = {}
    for threads in (1, 3):
        folder = tmp_path / ("t%d" % threads)
        folder.mkdir()
        written("2243923", folder)
        stream = io.StringIO()
        job.run(str(folder / "x"), threads=threads, stream=stream)
        lines[threads] = ([l for l in stream.getvalue().splitlines() if "ValueError" in l],
                          [l for l in (folder / "x.lst").read_text(encoding="latin-1").splitlines()
                           if "ValueError" in l])
    assert lines[1][0] and lines[1][1] and "the weights cannot be used" in lines[1][0][0]
    assert lines[3] == lines[1]                             # the same ' ** ValueError: ... **' line, not a RuntimeError
    assert fork_blocks.COUNTS["one-worker"] >= 1 and fork_blocks.COUNTS["failed"] >= 1
    assert capfd.readouterr().err == ""
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)


@forks
@openblas
def test_an_exception_of_a_correction_is_the_same_line_of_the_run_with_workers_and_without(
        tmp_path, small_blocks, monkeypatch, capfd):
    # an input with EXTI: the chain rule of the extinction fails (inside a worker with -t3)
    monkeypatch.setattr(normal_eqns, "extinction_gradient", raise_value_error)
    lines = {}
    for threads in (1, 3):
        folder = tmp_path / ("t%d" % threads)
        folder.mkdir()
        written("2243923", folder, add=["EXTI 0.01"])
        stream = io.StringIO()
        job.run(str(folder / "x"), threads=threads, stream=stream)
        lines[threads] = ([l for l in stream.getvalue().splitlines() if "ValueError" in l],
                          [l for l in (folder / "x.lst").read_text(encoding="latin-1").splitlines()
                           if "ValueError" in l])
    assert lines[1][0] and lines[1][1] and "a value of the correction that is wrong: 3.14" in lines[1][0][0]
    assert lines[3] == lines[1]
    assert fork_blocks.COUNTS["one-worker"] >= 1 and fork_blocks.COUNTS["failed"] >= 1
    assert capfd.readouterr().err == ""
    with pytest.raises(ChildProcessError):
        os.waitpid(-1, os.WNOHANG)
