"""Where the resident memory of a takanawa run goes (issue #10, D-159, docs/findings/memory-use.md).

    PYTHONPATH=src python scripts/dev/probe_memory.py OUT.json [--trace] [--interval SECONDS] [--inventory STAGE:CALL[:leave]] ...
                                                       -- <takanawa arguments>

runs `takanawa <arguments>` (for example `-t6 name`, in the folder of name.ins) in this process, with the functions of the stages
below wrapped, and writes OUT.json and a table (OUT.txt, and the standard error):

* a timeline of the resident memory (a thread samples it every INTERVAL seconds, default 0.05);
* for each stage as it was entered (the path of nested stages), the resident memory at the start and at the end and the peak
  inside it, the peak without the peaks of the stages inside it as well (`self`).  On Linux the peak is exact: the high-water
  mark of the process (VmHWM) is read and reset (/proc/self/clear_refs) at every boundary of a stage; elsewhere it is the
  highest sample;
* with --trace, tracemalloc (numpy's arrays, 4 MB and larger; not the flex arrays of cctbx nor what C++ allocates itself) is read
  at each new height of the traced memory and the arrays that make it up are kept with the line that made them: `big arrays`;
* with --inventory STAGE:CALL (or STAGE:CALL:leave), at the entry (or the end) of the CALLth call of the stage (the label in the
  table, `normal_sums:3`) the numpy and flex arrays of 8 MB and more that are alive, with what holds each, and the memory that
  `malloc_trim(0)` gives back (Linux); the arrays that C++ holds itself (the two triangles that smtbx's least-squares object makes
  when it is made) are not seen by it;
* the rises of the resident memory by 16 MB or more between two samples, and where the main thread was.

Neither the numbers of the run nor its output change (the wrapped functions only note the memory before and after), but --trace
makes it slower, and the `/usr/bin/time` maximum of a run is lower than its true one (the high-water mark is reset at each stage).
"""
from __future__ import annotations

import importlib
import json
import os
import sys
import threading
import time

PAGE = os.sysconf("SC_PAGE_SIZE")
LINUX = sys.platform.startswith("linux")


def rss_bytes():
    if LINUX:
        with open("/proc/self/statm") as f:
            return int(f.read().split()[1]) * PAGE
    try:
        import psutil
        return psutil.Process().memory_info().rss
    except ImportError:
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def swap_bytes():
    """Memory of the process that the system has written out (Linux): when it is not 0, the resident sizes are too small."""
    if LINUX:
        with open("/proc/self/status") as f:
            for line in f:
                if line.startswith("VmSwap:"):
                    return int(line.split()[1]) * 1024
    return 0


def hwm_bytes():
    """The high-water mark of the resident memory since the last reset (Linux)."""
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) * 1024
    return rss_bytes()


def reset_hwm():
    try:
        with open("/proc/self/clear_refs", "w") as f:
            f.write("5")
    except OSError:
        pass


# (module, qualified name): the stages.  A name that does not exist is skipped (the sources of different dates are run by this).
TARGETS = [
    ("takanawa.job", "refine_files"), ("takanawa.job", "_fcf_document"), ("takanawa.job", "_final"),
    ("takanawa.job", "_difference_map"), ("takanawa.job", "_htab_for_res"), ("takanawa.job", "_bond_tables"),
    ("takanawa.job", "_geometry_tables"), ("takanawa.job", "_print_atoms"), ("takanawa.job", "_RestraintTables.show"),
    ("takanawa.reflections", "read_hklf4"), ("takanawa.shelx.build", "build"),
    ("takanawa.refine", "Refinement.__init__"), ("takanawa.refine", "Refinement._setup"),
    ("takanawa.refine", "Refinement._set_weighting"), ("takanawa.refine", "Refinement.evaluate"),
    ("takanawa.refine", "Refinement.run"), ("takanawa.refine", "Refinement.cycle"),
    ("takanawa.refine", "Refinement._cycle"), ("takanawa.refine", "Refinement._make_cycle_tables"),
    ("takanawa.refine", "Refinement._build_covariance_of"), ("takanawa.refine", "Refinement.build_covariance"),
    ("takanawa.refine", "Refinement.full_covariance"), ("takanawa.refine", "Refinement._last_cycle_in_double"),
    ("takanawa.refine", "Refinement.statistics_at_osf"), ("takanawa.refine", "Refinement.free_statistics"),
    ("takanawa.refine", "Refinement.most_disagreeable"), ("takanawa.refine", "Refinement.fourier_data"),
    ("takanawa.native_rows", "build"), ("takanawa.native_rows", "normal_sums"), ("takanawa.native_rows", "check_rows"),
    ("takanawa.native_rows", "reduced_equations"), ("takanawa.native_rows", "normal_sums_gpu"),
    ("takanawa.lapack", "factorise"), ("takanawa.lapack", "Factor.solve"), ("takanawa.lapack", "Factor.inverse"),
    ("takanawa.inverse", "KeptInverse.__call__"),
    ("takanawa.cycle_tables", "cycle_tables"),
    ("takanawa.restraints", "evaluate_distances"), ("takanawa.restraints", "evaluate_delu"),
    ("takanawa.restraints", "evaluate_rigu"), ("takanawa.restraints", "evaluate_similar_adp"),
    ("takanawa.restraints", "evaluate_flat"), ("takanawa.restraints", "evaluate_equivalent_distances"),
    ("takanawa.restraints", "Rows.add_to"),
    ("takanawa.fourier", "difference_map"), ("takanawa.fourier", "fourier_data_at"),
    ("takanawa.fcf", "document"), ("takanawa.fcf", "write"), ("takanawa.fcf", "calculated_intensities"),
    ("takanawa.weighting", "suggest_for_with_limit"),
    ("takanawa.absolute_structure", "ordinary"),
]


class Stages:
    def __init__(self):
        self.events = []        # one per stage as it was entered: dict
        self.stack = []         # [event, running peak (bytes) of the stage and what is inside it, peak of the stage alone]
        self.clock = time.perf_counter()
        self.start_rss = rss_bytes()

    def enter(self, label):
        CALLS[label] = CALLS.get(label, 0) + 1
        if (label, "enter", CALLS[label]) in WANTED:
            INVENTORY.append((label, "enter", CALLS[label], rss_bytes(), inventory()))
            trim((label, "enter", CALLS[label]))
        now = time.perf_counter() - self.clock
        peak = hwm_bytes() if LINUX else rss_bytes()
        if self.stack:                       # the peak so far belongs to the stage that this one interrupts
            top = self.stack[-1]
            top[1] = max(top[1], peak)
            top[2] = max(top[2], peak)
        if LINUX:
            reset_hwm()
        path = "/".join([s[0]["label"] for s in self.stack] + [label])
        event = {"label": label, "path": path, "depth": len(self.stack), "t0": now, "rss0": rss_bytes(), "swap0": swap_bytes()}
        self.events.append(event)
        self.stack.append([event, 0, 0])

    def leave(self):
        label = self.stack[-1][0]["label"]
        if (label, "leave", CALLS[label]) in WANTED:
            INVENTORY.append((label, "leave", CALLS[label], rss_bytes(), inventory()))
            trim((label, "leave", CALLS[label]))
        event, whole, alone = self.stack.pop()
        peak = hwm_bytes() if LINUX else rss_bytes()
        whole, alone = max(whole, peak), max(alone, peak)
        event.update(t1=time.perf_counter() - self.clock, rss1=rss_bytes(), peak=whole, self_peak=alone, swap1=swap_bytes())
        if LINUX:
            reset_hwm()
        if self.stack:
            top = self.stack[-1]
            top[1] = max(top[1], whole)


STAGES = Stages()
SAMPLES = []
BIG = []
JUMP = 16 << 20         # a rise of the resident memory that report() names
interval_used = 0.05
TRIMMED = {}            # {(label, when, call): the bytes that malloc_trim(0) gave back}
INVENTORY = []          # [(label of the stage, "enter" or "leave", count, [(size, description)])]
WANTED = set()          # {(stage label, "enter" or "leave", number of the call)} at which the inventory is made
CALLS = {}


def describe_owner(obj, depth=2):
    """Who holds `obj`: the attribute names of the objects whose dictionary has it, or the type of the container."""
    import gc
    holders = []
    for referrer in gc.get_referrers(obj):
        if referrer is obj or type(referrer).__name__ in ("frame", "function") and False:
            continue
        if isinstance(referrer, dict):
            keys = [k for k, v in referrer.items() if v is obj]
            owners = [type(o).__name__ for o in gc.get_referrers(referrer) if hasattr(o, "__dict__") and o.__dict__ is referrer]
            holders.append("%s.%s" % ("/".join(owners) or "dict", ",".join(str(k) for k in keys[:2])))
        elif hasattr(referrer, "__dict__") and any(v is obj for v in vars(referrer).values()):
            holders.append("%s.%s" % (type(referrer).__name__, ",".join(k for k, v in vars(referrer).items() if v is obj)))
        elif isinstance(referrer, (list, tuple, set)):
            holders.append(type(referrer).__name__ + "[%d]" % len(referrer))
        elif type(referrer).__name__ == "frame":
            holders.append("frame:" + referrer.f_code.co_name)
        elif type(referrer).__name__ == "cell":
            holders.append("closure")
        else:
            holders.append(type(referrer).__name__)
    return ", ".join(sorted(set(holders))[:4])


def trim(key):
    """What the glibc gives back to the system when it is asked to (Linux)."""
    if not LINUX:
        return
    import ctypes
    before = rss_bytes()
    ctypes.CDLL("libc.so.6").malloc_trim(0)
    TRIMMED[key] = max(0, before - rss_bytes())


def inventory(minimum=8 << 20):
    """The numpy arrays and the flex arrays of `minimum` bytes or more that are alive and are held by an object (a view is left out,
    memory that C++ holds is not seen), with what holds them."""
    import gc
    import numpy as np
    from scitbx.array_family import flex
    flex_types = tuple(getattr(flex, name) for name in ("double", "int", "size_t", "bool", "float", "complex_double", "vec3_double")
                       if hasattr(flex, name))
    found = {}
    for obj in gc.get_objects():
        try:
            if isinstance(obj, flex_types):
                size = obj.size() * obj.element_size()
                if size >= minimum:
                    found[id(obj)] = (size, "flex.%s(%d)" % (type(obj).__name__, obj.size()), obj)
            for referent in gc.get_referents(obj):
                if isinstance(referent, np.ndarray) and referent.base is None and referent.nbytes >= minimum:
                    found[id(referent)] = (referent.nbytes, "ndarray %s %s" % (referent.dtype, referent.shape), referent)
        except Exception:       # noqa: BLE001
            continue
    ordered = sorted(found.values(), key=lambda f: -f[0])
    return [(size, "%s  held by %s" % (what, describe_owner(obj))) for size, what, obj in ordered[:40]]


def wrap(owner, name, label):
    original = getattr(owner, name)

    def wrapper(*args, **kwargs):
        STAGES.enter(label)
        try:
            return original(*args, **kwargs)
        finally:
            STAGES.leave()
    wrapper.__name__ = getattr(original, "__name__", name)
    wrapper.__wrapped__ = original
    setattr(owner, name, wrapper)


def install():
    done = []
    for module_name, qualified in TARGETS:
        try:
            owner = importlib.import_module(module_name)
        except ImportError:
            continue
        *classes, name = qualified.split(".")
        try:
            for c in classes:
                owner = getattr(owner, c)
            wrap(owner, name, qualified.split(".")[-1] if not classes else ".".join(classes + [name]))
        except AttributeError:
            continue
        done.append("%s.%s" % (module_name.split(".")[-1], qualified))
    return done


def where_is_main(main_id, depth=4):
    """The innermost lines of the main thread: file:line function, outward."""
    frame = sys._current_frames().get(main_id)
    out = []
    while frame is not None and len(out) < depth:
        name = frame.f_code.co_filename
        out.append("%s:%d %s" % (os.path.basename(name), frame.f_lineno, frame.f_code.co_name))
        frame = frame.f_back
    return " < ".join(out)


def sampler(interval, stop, main_id):
    t0 = STAGES.clock
    while not stop.is_set():
        SAMPLES.append((round(time.perf_counter() - t0, 3), rss_bytes(), swap_bytes(), where_is_main(main_id)))
        stop.wait(interval)


def tracer(stop, minimum=4 << 20):
    """Takes tracemalloc's snapshot when the traced memory has grown by 3 % over the largest one so far (and not more often than
    every 2 seconds); keeps the traced blocks of `minimum` bytes or more by the line that made them."""
    import tracemalloc
    best, last = 0, 0.0
    while not stop.is_set():
        current, _ = tracemalloc.get_traced_memory()
        now = time.perf_counter()
        if current > best * 1.03 and now - last > 2.0:
            best, last = current, now
            take(tracemalloc, current, minimum)
        stop.wait(0.05)


def take(tracemalloc, current, minimum):
    snapshot = tracemalloc.take_snapshot()
    sizes = {}
    for statistic in snapshot.statistics("traceback"):
        if statistic.size >= minimum:
            frames = statistic.traceback
            where = " <- ".join("%s:%d" % (os.path.basename(f.filename), f.lineno) for f in frames[:4])
            sizes[where] = sizes.get(where, 0) + statistic.size
    BIG.append({"t": round(time.perf_counter() - STAGES.clock, 2), "traced": current,
                "stage": "/".join(s[0]["label"] for s in STAGES.stack),
                "arrays": sorted(sizes.items(), key=lambda kv: -kv[1])[:25]})


def mib(n):
    return n / 1048576.0


def report(out, status, wall, wrapped):
    peak_sample = max(r for _, r, _, _ in SAMPLES) if SAMPLES else 0
    swapped = max((w for _, _, w, _ in SAMPLES), default=0)
    result = {"argv": sys.argv[1:], "wall": wall, "status": status, "wrapped": wrapped,
              "start_rss": STAGES.start_rss, "peak_sample": peak_sample, "max_swap": swapped,
              "maxrss": __import__("resource").getrusage(__import__("resource").RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024),
              "stages": STAGES.events, "samples": SAMPLES, "big": BIG,
              "inventory": [(l, w, c, r, i) for l, w, c, r, i in INVENTORY]}
    with open(out, "w") as f:
        json.dump(result, f)
    lines = ["run %s: wall %.1f s, ru_maxrss %.0f MiB, highest sample %.0f MiB, at the start %.0f MiB, most swapped out %.0f MiB"
             % (" ".join(sys.argv[1:]), wall, mib(result["maxrss"]), mib(peak_sample), mib(STAGES.start_rss), mib(swapped)), ""]
    lines.append("%-62s %8s %8s %9s %9s %9s %9s" % ("stage (path)", "t0", "seconds", "rss0 MiB", "rss1 MiB", "peak MiB", "self MiB"))
    # the same stage called many times in the same place: one row with the count, the largest peak
    rows = {}
    order = []
    for e in STAGES.events:
        if "peak" not in e:
            continue
        r = rows.get(e["path"])
        if r is None:
            rows[e["path"]] = r = {"path": e["path"], "depth": e["depth"], "t0": e["t0"], "count": 0, "seconds": 0.0,
                                   "rss0": e["rss0"], "rss1": e["rss1"], "peak": 0, "self": 0}
            order.append(r)
        r["count"] += 1
        r["seconds"] += e["t1"] - e["t0"]
        r["rss1"] = e["rss1"]
        r["peak"] = max(r["peak"], e["peak"])
        r["self"] = max(r["self"], e["self_peak"])
        r["rss0"] = max(r["rss0"], e["rss0"]) if r["count"] > 1 else r["rss0"]
    for r in order:
        name = ("  " * r["depth"] + r["path"].split("/")[-1] + (" x%d" % r["count"] if r["count"] > 1 else ""))
        lines.append("%-62s %8.1f %8.2f %9.0f %9.0f %9.0f %9.0f" % (name[:62], r["t0"], r["seconds"], mib(r["rss0"]), mib(r["rss1"]),
                                                                   mib(r["peak"]), mib(r["self"])))
    jumps = [(t, r - SAMPLES[k - 1][1], where) for k, (t, r, _, where) in enumerate(SAMPLES) if k and r - SAMPLES[k - 1][1] >= JUMP]
    if jumps:
        lines += ["", "rises of the resident memory by %d MiB or more between two samples (%.2f s apart), and where the main thread was:" % (
            mib(JUMP), interval_used)]
        lines += ["  t=%7.2f s  +%6.0f MiB  %s" % (t, mib(d), where) for t, d, where in jumps[:60]]
    for label, when, call, rss, items in INVENTORY:
        lines += ["", "inventory at the %s of %s (call %d): resident %.0f MiB, the arrays below %.0f MiB; malloc_trim(0) then gave back %.0f MiB" % (
            when, label, call, mib(rss), mib(sum(size for size, _ in items if not size < 0)), mib(TRIMMED.get((label, when, call), 0)))]
        lines += ["  %8.1f MiB  %s" % (mib(size), what) for size, what in items[:25]]
    for snapshot in BIG[-2:]:
        lines += ["", "big arrays at t=%.1f s in %s: traced %.0f MiB" % (snapshot["t"], snapshot["stage"] or "-", mib(snapshot["traced"]))]
        for where, size in snapshot["arrays"][:14]:
            lines.append("  %8.1f MiB  %s" % (mib(size), where))
    text = "\n".join(lines)
    with open(os.path.splitext(out)[0] + ".txt", "w") as f:
        f.write(text + "\n")
    print(text, file=sys.stderr)


def main():
    argv = sys.argv[1:]
    if "--" not in argv:
        print(__doc__)
        return 2
    cut = argv.index("--")
    options, rest = argv[:cut], argv[cut + 1:]
    out = options[0]
    trace = "--trace" in options
    for k, option in enumerate(options):
        if option == "--inventory":         # --inventory LABEL:CALL[:leave]  (the numbered call of the stage, at its entry or its end)
            parts = options[k + 1].split(":")
            WANTED.add((parts[0], "leave" if parts[2:3] == ["leave"] else "enter", int(parts[1])))
    interval = float(options[options.index("--interval") + 1]) if "--interval" in options else 0.05
    global interval_used
    interval_used = interval
    sys.argv = ["takanawa"] + rest
    stop = threading.Event()
    threads = [threading.Thread(target=sampler, args=(interval, stop, threading.get_ident()), daemon=True)]
    if trace:
        import tracemalloc
        tracemalloc.start(4)
        threads.append(threading.Thread(target=tracer, args=(stop,), daemon=True))
    from takanawa import cli
    threads_asked = cli.parse([a for a in rest if a.startswith("-")])[1].get("t")
    if threads_asked:           # as cli.main does it, before numpy and cctbx are loaded (install loads them)
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[var] = str(threads_asked)
    wrapped = install()
    for t in threads:
        t.start()
    started = time.perf_counter()
    status = 0
    try:
        status = cli.main(rest)
    except SystemExit as e:
        status = e.code
    wall = time.perf_counter() - started
    stop.set()
    if trace:
        import tracemalloc
        take(tracemalloc, tracemalloc.get_traced_memory()[0], 4 << 20)
    report(out, status, wall, wrapped)
    return 0


if __name__ == "__main__":
    sys.exit(main())
