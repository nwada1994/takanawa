"""The reflection blocks of the data normal equations, shared out over forked processes (steps P-4a and P-4b, D-128).

`blocks` runs a function over the blocks of reflections.  With W >= 2 workers (`configure`: the value of `-t`, the
number of cores without it) it forks W processes, each takes a run of consecutive blocks, builds its design matrix
block by block, and writes its part of the normal matrix and of the right-hand side into an anonymous shared memory
(`mmap`); the parent adds the parts in the order of the runs.  All the paths of the rows go to the workers (plain,
Debye-Waller correction, SWAT, extinction, merohedral twin components, HKLF 5 measurements with the lines of their
components: a worker only reads what the parent made and changes nothing that another block needs;
docs/findings/fork-normal.md, P-4b).  The BLAS of a worker has one thread (the parent's keeps its own count).
The sum of the blocks is associated in another order than the serial loop's, so the last digits of the values depend
on W (as they depend on `-t` already).

The work is done serially, as the serial loop does it and with the same bits, when
    no-fork     os.fork does not exist (Windows)
    one-worker  W = 1 (`-t1`)
    few-blocks  fewer than two blocks of reflections
    small       too little work for the cost of the processes (MIN_WORK)
    memory      the workers and their shared sums would not fit in MEMORY_FRACTION of the physical memory
                (W is lowered first; this is the reason when fewer than two workers fit)
    blas        the BLAS threads of a worker cannot be limited to one (no OpenBLAS library that has
                openblas_set_num_threads is loaded, or it keeps more threads)
    fork        os.fork failed
    failed      a worker raised an exception (the work is done again here, which raises the exception itself, as
                `-t1` does, or gives the right sums)
The switch is silent: the values are right.  `COUNTS` (a Counter by 'forked' or the reason) and `LAST` (the last
decision) say what was done.

A worker ends with os._exit (nothing it holds is flushed twice), ignores SIGINT and has the default SIGTERM (or
ignores it, when the parent does); it prints nothing of an exception (the parent does the work again and raises it).
The parent finds the BLAS thread functions before it forks (a worker only calls them).  A worker that died of a
signal (a status other than 0, 1 or 3), a KeyboardInterrupt and a SIGTERM of the parent kill (SIGKILL) all the other
workers, then reap (waitpid) them, close the shared memory, and raise in the parent: a RuntimeError for a dead
worker; for SIGINT and SIGTERM what the parent's own handler raises (KeyboardInterrupt and SystemExit(143) for the
defaults).  While the workers are forked (the main thread only) the Python handlers of SIGINT and SIGTERM only
remember the signal, as a handler that raised between the return of os.fork and the pid on the list would leave a
worker that nobody kills; the parent's handler is run once all the pids are on the list.  A signal that the parent
ignores (SIG_IGN) is not touched.  Whatever the handlers raise when they are put back, they are all put back.
"""

from __future__ import annotations

import collections
import contextlib
import ctypes
import mmap
import os
import re
import signal
import sys
import time
import warnings

import numpy as np

MIN_WORK = 300000          # reflections x parameters below which the work is serial (docs/findings/fork-normal.md)
MEMORY_FRACTION = 0.5       # of the physical memory (of the control group's limit if that is smaller)
BLOCK_BYTES = 8             # float64

OK, FAILED, BLAS_UNAVAILABLE = 0, 1, 3      # the exit statuses of a worker
SIGNALS = (signal.SIGINT, signal.SIGTERM)   # held back around a fork
TAIL = 5                    # the slots after the sums of a worker: yc2, yoyc, BLAS threads, seconds, peak MiB

COUNTS = collections.Counter()
LAST = {}

# Python 3.12 and later warn of os.fork() in a process that has threads (the BLAS and OpenMP threads of the parent).
# A worker takes no lock of these threads (it sets the thread count of the BLAS and calls it with one thread), so
# the warning is of no use here.  It is filtered once, for this module and this text, and not with
# `warnings.catch_warnings()`, which on leaving changes the version of the filters and so clears the "once per
# place" of every warning registry.
warnings.filterwarnings("ignore", category=DeprecationWarning, message=r".*use of fork\(\) may lead to deadlocks",
                        module=r"takanawa\.fork_blocks")


class Settings:
    workers = 1             # the number of workers asked for (W); 1: serial
    flush = ()              # called before every fork: what the parent still holds in its output buffers


SETTINGS = Settings()


def configure(workers=1, flush=()):
    """Set W and the functions to call before a fork (flush the output files); `configure()` sets the serial state."""
    SETTINGS.workers = max(int(workers), 1)
    SETTINGS.flush = tuple(flush)


class Fallback(Exception):
    """The workers cannot be used; the caller does the work serially.  `reason` is as in the module's text."""

    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


# ---------------------------------------------------------------------------------------------------------
# The BLAS threads of a worker

def openblas_libraries():
    """The paths of the OpenBLAS libraries the process has loaded (macOS: the dyld image list; Linux:
    /proc/self/maps)."""
    names = []
    if sys.platform == "darwin":
        dyld = ctypes.CDLL(None)
        dyld._dyld_image_count.restype = ctypes.c_uint32
        dyld._dyld_get_image_name.restype = ctypes.c_char_p
        dyld._dyld_get_image_name.argtypes = [ctypes.c_uint32]
        for i in range(dyld._dyld_image_count()):
            name = dyld._dyld_get_image_name(i)
            if name:
                names.append(name.decode())
    elif os.path.exists("/proc/self/maps"):
        with open("/proc/self/maps") as maps:
            for line in maps:
                parts = line.split(None, 5)
                if len(parts) == 6:
                    names.append(re.sub(r" \(deleted\)$", "", parts[5].strip()))
    found = []
    for name in names:
        if "openblas" in os.path.basename(name).lower() and name not in found:
            found.append(name)
    return found


def _thread_functions():
    """[(path, set_num_threads, get_num_threads)] of the loaded OpenBLAS libraries that have both."""
    functions = []
    for path in openblas_libraries():
        try:
            lib = ctypes.CDLL(path)
            setter, getter = lib.openblas_set_num_threads, lib.openblas_get_num_threads
        except (OSError, AttributeError):
            continue
        getter.restype = ctypes.c_int
        functions.append((path, setter, getter))
    return functions


_functions = None       # what _thread_functions found when the parent last looked (plan, compute); a worker uses it


def _find_thread_functions():
    """Look for the BLAS thread functions (in the parent, before it forks: a worker reads no list of the loaded
    libraries and opens no library) and keep them for `limit_blas_threads`."""
    global _functions
    _functions = _thread_functions()
    return _functions


def limit_blas_threads(count):
    """Set the thread count of every loaded OpenBLAS library (those that the parent found) to `count` and check it;
    returns the smallest count read back.  Raises Fallback('blas') when no library can be set or one keeps more
    threads."""
    counts = []
    for path, setter, getter in (_functions if _functions is not None else _find_thread_functions()):
        setter(count)
        got = getter()
        if got != count:
            raise Fallback("blas")
        counts.append(got)
    if not counts:
        raise Fallback("blas")
    return min(counts)


# ---------------------------------------------------------------------------------------------------------
# What the machine allows

def _windows_memory():
    """The bytes of physical memory on Windows, or None."""
    if sys.platform != "win32":
        return None

    class Status(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (name, ctypes.c_ulonglong) for name in ("total", "free", "page_total", "page_free", "virtual_total",
                                                    "virtual_free", "extended_free")]
    status = Status(length=ctypes.sizeof(Status))
    return status.total if ctypes.WinDLL("kernel32").GlobalMemoryStatusEx(ctypes.byref(status)) else None


def memory_limit():
    """The bytes that the workers may use: MEMORY_FRACTION of the physical memory, or of the limit of the
    control group (Linux containers) when that is smaller; None when the physical memory is not known."""
    try:
        physical = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except AttributeError:
        physical = _windows_memory()
        if physical is None:
            return None
    except (ValueError, OSError):
        return None
    for path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            with open(path) as f:
                limit = int(f.read().strip())
        except (OSError, ValueError):       # not there, or "max"
            continue
        if 0 < limit < physical:
            physical = limit
    return int(MEMORY_FRACTION * physical)


def memory_needed(workers, parameters, block_size):
    """The bytes of W workers: each its own block of the design matrix (block_size x P) and the temporary of the
    product (P x P) and its part of the normal matrix in the shared memory (P x P); the parent: the same shared
    parts as it maps them (counted again, the same physical pages) and its own normal matrix (P x P)."""
    p = parameters
    return BLOCK_BYTES * (workers * (2 * p * p + block_size * p) + workers * p * p + p * p)


Plan = collections.namedtuple("Plan", "workers reason")


def plan(reflections, parameters, blocks, block_size, requested=None):
    """The number of workers (W) for `blocks` blocks of `reflections` reflections and `parameters` parameters, and
    why not when W < 2: Plan(W, None) or Plan(1, reason)."""
    workers = SETTINGS.workers if requested is None else requested
    if not hasattr(os, "fork"):
        return Plan(1, "no-fork")
    if workers < 2:
        return Plan(1, "one-worker")
    if blocks < 2:
        return Plan(1, "few-blocks")
    if reflections * parameters < MIN_WORK:
        return Plan(1, "small")
    workers = min(workers, blocks)
    limit = memory_limit()
    if limit is None:
        return Plan(1, "memory")
    while workers >= 2 and memory_needed(workers, parameters, block_size) > limit:
        workers -= 1
    if workers < 2:
        return Plan(1, "memory")
    if not _blas_limitable():
        return Plan(1, "blas")
    return Plan(workers, None)


_blas_broken = False        # a worker found that it cannot limit its BLAS threads: do not try again


def _blas_limitable():
    """Whether a loaded OpenBLAS library has the functions that set and read its thread count (the workers check
    that the count is 1).  The parent finds them here and in `compute`; the workers use what it found."""
    return not _blas_broken and bool(_find_thread_functions())


# ---------------------------------------------------------------------------------------------------------
# The workers

def _child(work, shared, w, n, starts, size, mask):
    """The body of worker `w`; never returns.  `mask` is the signal mask of the parent before the fork."""
    status = FAILED
    try:
        try:
            signal.signal(signal.SIGINT, signal.SIG_IGN)
            if signal.getsignal(signal.SIGTERM) != signal.SIG_IGN:      # as the parent has it when it ignores it
                signal.signal(signal.SIGTERM, signal.SIG_DFL)
            signal.pthread_sigmask(signal.SIG_SETMASK, mask)
            begun = time.perf_counter()
            threads = limit_blas_threads(1)
            part = np.frombuffer(shared, dtype=np.float64, count=size, offset=w * size * 8)
            yo, yc, yc2, yoyc = work(starts, part[:n * n].reshape(n, n))
            part[n * n:n * n + n] = yo
            part[n * n + n:n * n + 2 * n] = yc
            tail = part[n * n + 2 * n:]
            tail[0], tail[1], tail[2], tail[3] = yc2, yoyc, threads, time.perf_counter() - begun
            tail[4] = _peak_mib()
            status = OK
        except Fallback:
            status = BLAS_UNAVAILABLE
        except BaseException:           # noqa: BLE001 - whatever it is, the parent hears of it by the status; it
            pass                        # does the work again and raises the exception itself, as `-t1` does
    finally:
        try:
            sys.stderr.flush()
        except Exception:               # noqa: BLE001
            pass
        os._exit(status)


def _peak_mib():
    """The peak resident memory of this process in MiB (ru_maxrss is in bytes on macOS and in KiB on Linux)."""
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 2 ** 20 if sys.platform == "darwin" else peak / 2 ** 10


def _raise_terminated(signum, frame):
    raise SystemExit(128 + signum)


def _installed(handler):
    """What `signal.signal` takes for the handler it returned (None: not set from Python, so the default)."""
    return signal.SIG_DFL if handler is None else handler


class _Handlers:
    """The Python handlers of SIGINT and SIGTERM of the parent while the workers are made and while they run.  In the
    main thread only (elsewhere signal handlers cannot be set, and nothing is done).  A signal that the parent
    ignores (SIG_IGN) is left alone: the parent goes on ignoring it, and a worker inherits that.

        note()       both only remember the signal (while the workers are forked: a handler that raised between the
                     return of os.fork and the pid on the list would leave a worker that nobody kills)
        release()    each is as it was, the workers run; but a SIGTERM that the parent had at its default (which
                     ends the process) raises SystemExit(143), so that the workers are killed and the files are closed
        raise_noted()  runs the handler that the parent had for a signal that was remembered (a callable handler is
                     called, as Python would have called it; the default action of SIGINT is KeyboardInterrupt and
                     that of SIGTERM is SystemExit(143))
        put_back()   both as they were, whatever raises on the way"""

    def __init__(self):
        self.previous = {}          # signal -> the handler it had (those that are not ignored)
        self.noted = []             # the signals received while they were only remembered

    def _remember(self, signum, frame):
        self.noted.append(signum)

    def note(self):
        for signum in SIGNALS:
            try:
                if signal.getsignal(signum) == signal.SIG_IGN:
                    continue
                self.previous[signum] = signal.signal(signum, self._remember)
            except ValueError:      # not the main thread
                return

    def release(self):
        for signum, handler in self.previous.items():
            if signum == signal.SIGTERM and _installed(handler) == signal.SIG_DFL:
                signal.signal(signum, _raise_terminated)
            else:
                signal.signal(signum, _installed(handler))

    def raise_noted(self):
        for signum in self.noted:
            handler = _installed(self.previous.get(signum))
            if callable(handler):
                handler(signum, sys._getframe())
            elif signum == signal.SIGTERM:
                raise SystemExit(128 + signum)
            else:
                raise KeyboardInterrupt

    def put_back(self):
        """`signal.signal` first runs the handler of a signal that has come in and not been handled, and what that
        handler raises (SystemExit of `_raise_terminated`) is raised by the call before the handler is changed.  So
        each handler is set again when the call raised, the first exception is kept, all the handlers are put back,
        and then the exception is raised.  Every call that raises has used up a signal that had come in, so the
        loop ends (no count: a count could leave a handler that is not the parent's)."""
        error = None
        for signum, handler in self.previous.items():
            while True:
                try:
                    signal.signal(signum, _installed(handler))
                except BaseException as e:      # noqa: BLE001
                    error = error or e
                else:
                    break
        self.previous.clear()
        if error is not None:
            raise error


def _wait(pids, reaped):
    """Wait until every worker has ended or one has failed; returns {pid: exit code} of those reaped (added to
    `reaped` as they are)."""
    codes = {}
    while len(codes) < len(pids):
        for pid in pids:
            if pid in codes:
                continue
            done, status = os.waitpid(pid, os.WNOHANG)
            if done:
                reaped.add(pid)
                codes[pid] = os.waitstatus_to_exitcode(status)
                if codes[pid] != OK:
                    return codes
        if len(codes) < len(pids):
            time.sleep(0.002)
    return codes


def _kill_and_reap(pids, reaped):
    """SIGKILL every worker not yet reaped, all of them first, then wait for each (a second Ctrl-C can only
    interrupt the waiting, and the workers are already dying)."""
    alive = [pid for pid in pids if pid not in reaped]
    for pid in alive:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    for pid in alive:
        try:
            os.waitpid(pid, 0)
        except ChildProcessError:
            pass
        reaped.add(pid)


def _leave_if_child(parent):
    """A worker that is in the parent's code (an exception between the return of os.fork and the `try` of
    `_child`) must not go on in it."""
    if os.getpid() != parent:
        os._exit(FAILED)


def _sum_parts(shared, workers, n, size):
    """(normal, yo, yc, yc2, yoyc, BLAS threads, seconds and peak MiB of the workers) of the parts in the
    order of the workers; no view of the shared memory is left."""
    normal = np.zeros((n, n))
    yo, yc = np.zeros(n), np.zeros(n)
    yc2 = yoyc = 0.0
    threads, seconds, peaks = [], [], []
    for w in range(workers):
        part = np.frombuffer(shared, dtype=np.float64, count=size, offset=w * size * 8)
        normal += part[:n * n].reshape(n, n)
        yo += part[n * n:n * n + n]
        yc += part[n * n + n:n * n + 2 * n]
        tail = part[n * n + 2 * n:]
        yc2 += float(tail[0])
        yoyc += float(tail[1])
        threads.append(int(tail[2]))
        seconds.append(float(tail[3]))
        peaks.append(float(tail[4]))
    return normal, yo, yc, yc2, yoyc, threads, seconds, peaks


def compute(work, n, runs):
    """`work(starts, normal)` for every run of `runs` (lists of the starts of blocks) in a worker of its own;
    `work` adds into `normal` (an n x n float64 array of zeros) and returns the sums (yo, yc, yc2, yoyc) of the
    right-hand side.  Returns (normal, yo, yc, yc2, yoyc) added in the order of the runs, and puts the BLAS
    threads, the seconds and the peak memory (MiB) of the workers into LAST.  Raises Fallback when the work is left
    to the caller (the BLAS of a worker, os.fork, a worker that raised an exception: its reason is 'blas', 'fork',
    'failed'), RuntimeError when a worker died of a signal or was killed."""
    workers = len(runs)
    size = n * n + 2 * n + TAIL
    functions = _find_thread_functions()        # the workers call what the parent found and look for nothing
    if not functions:
        raise Fallback("blas")
    try:
        shared = mmap.mmap(-1, workers * size * 8)
    except (OSError, ValueError, OverflowError):
        raise Fallback("memory") from None
    pids, reaped = [], set()
    parent = os.getpid()
    handlers = _Handlers()
    try:
        try:
            for stream in (sys.stdout, sys.stderr):
                with contextlib.suppress(Exception):
                    stream.flush()
            for flush in SETTINGS.flush:
                flush()
            handlers.note()
            for w, starts in enumerate(runs):
                # The signals wait in this thread until the pid is on the list; the handlers (above) take the signals
                # that another thread receives: a worker that is not on the list would not be killed
                before = signal.pthread_sigmask(signal.SIG_BLOCK, SIGNALS)
                try:
                    try:
                        pid = os.fork()
                    except OSError:
                        raise Fallback("fork") from None
                    if pid == 0:
                        _child(work, shared, w, n, starts, size, before)
                    pids.append(pid)
                finally:
                    _leave_if_child(parent)
                    signal.pthread_sigmask(signal.SIG_SETMASK, before)
            handlers.release()
            handlers.raise_noted()          # all the pids are on the list: the except below kills and reaps
            codes = _wait(pids, reaped)
            failed = {pid: code for pid, code in codes.items() if code != OK}
            if failed:
                _kill_and_reap(pids, reaped)
                if all(code == BLAS_UNAVAILABLE for code in failed.values()):
                    raise Fallback("blas")
                if all(code == FAILED for code in failed.values()):
                    raise Fallback("failed")
                raise RuntimeError("a worker process of the normal equations failed (exit status %s)" % (
                    ", ".join(str(code) for code in failed.values())))
            normal, yo, yc, yc2, yoyc, threads, seconds, peaks = _sum_parts(shared, workers, n, size)
            LAST.update(blas_threads=threads, worker_seconds=seconds, worker_peak_mib=peaks,
                        blas_libraries=[path for path, _, _ in functions])
            return normal, yo, yc, yc2, yoyc
        except BaseException:
            _leave_if_child(parent)
            _kill_and_reap(pids, reaped)
            raise
        finally:
            _leave_if_child(parent)
            handlers.put_back()
    finally:
        try:
            shared.close()
        except BufferError:         # a view is still alive: the memory goes with it
            pass


def blocks(work, n, starts, reflections, block_size):
    """`work(starts, normal)` over all the `starts` of the blocks: in W workers when `plan` says so, else (and when
    the workers cannot be used, or one of them raised an exception) in this process alone: then the exception is
    raised here, as the serial loop raises it, and without one the sums are the serial ones.  Returns (normal, yo,
    yc, yc2, yoyc); the serial result is that of `work(starts, zeros)` itself."""
    global _blas_broken
    decision = plan(reflections, n, len(starts), block_size)
    reason = decision.reason
    if decision.workers >= 2:
        workers = decision.workers
        runs = [starts[w * len(starts) // workers:(w + 1) * len(starts) // workers] for w in range(workers)]
        began = time.perf_counter()
        try:
            result = compute(work, n, runs)
        except Fallback as fallback:
            reason = fallback.reason
            if reason == "blas":
                _blas_broken = True
        else:
            COUNTS["forked"] += 1
            LAST.update(workers=workers, reason=None, reflections=reflections, parameters=n, blocks=len(starts),
                        seconds=time.perf_counter() - began)
            return result
    COUNTS[reason] += 1
    LAST.clear()
    LAST.update(workers=1, reason=reason, reflections=reflections, parameters=n, blocks=len(starts))
    normal = np.zeros((n, n))
    yo, yc, yc2, yoyc = work(starts, normal)
    return normal, yo, yc, yc2, yoyc
