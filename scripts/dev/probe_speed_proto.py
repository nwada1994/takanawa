"""Prototypes of two speed changes, applied to the product by monkeypatching (steps P-0 and P-3).

    PYTHONPATH=src env/bin/python scripts/dev/probe_speed_proto.py [options] NAME -tN

Run in a folder that holds NAME.ins and NAME.hkl.  The arguments are those of the `takanawa` command (NAME,
-tN), so that probe_speed_run.py can time it with `--cmd`.  The product's code is not changed: the options
replace `data_normal_equations` in the running process, then `job.run` makes NAME.res, NAME.lst, NAME.fcf and
the listing on the standard output as the takanawa command does.  Compare the outputs with
probe_speed_compare.py.  A summary of the prototype (calls, seconds of its parts, the BLAS threads of the
workers, the fork warning) is written to the JSON file of --info (default `proto_info.json` in the folder).

Options (any combination; none = the product's own function, with the thread settings of the command)
    --copy             the prototype's copy of data_normal_equations (serial, numpy's `design.T @ design`), to check
                       that the copy makes the product's numbers (it is the product's loop, statement for statement)
    --numpy-sums       the sums of the right-hand side are made for a whole block by numpy (`np.add.accumulate`, the
                       same additions in the same order) instead of one reflection at a time by flex as the product
                       does: the form of step P-0's prototype, 3 to 6 times slower in the sums (step P-3 measured)
    --syrk accelerate  the block product `design.T @ design` is made by Apple's cblas_dsyrk (macOS; ctypes), added
                       into the upper triangle of the normal matrix (idea 3 (a))
    --fork W           the blocks of reflections are shared out over W forked processes (POSIX only; each builds
                       its design blocks and its part of the sums, the parent adds the parts in the order of the
                       workers; the BLAS of a worker has one thread: idea 2)
    --info FILE        where the JSON summary goes

--lapack-inverse, --sparse-occupancy and --fc-cache of the step P-0 are the product's since step P-2: they are
refused here (they would be done twice).

The prototype copies the *plain* path of normal_eqns.data_normal_equations (no Debye-Waller correction, SWAT,
extinction or twin component); any other input is made by the product's function, and counted as such.
`origin.OriginRows.add_to` (the origin-fixing rows of step R-4) does not go through this function: it adds its
rows with the normal equations' own `add_equation`.
"""

from __future__ import annotations

import ctypes
import json
import mmap
import os
import re
import sys
import time
import traceback
import warnings

REFUSED = ("--lapack-inverse", "--sparse-occupancy", "--fc-cache")
EXTRA = 8       # the slots after the sums of one worker: yc2, yoyc, seconds (rows, sums, product, total), BLAS threads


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


def limit_blas_threads(count):
    """Set the thread count of every loaded OpenBLAS library to `count` and check it; returns [(path, count)].
    Raises RuntimeError when there is no OpenBLAS library to set, or when one keeps more threads."""
    done = []
    for path in openblas_libraries():
        try:
            lib = ctypes.CDLL(path)
            setter, getter = lib.openblas_set_num_threads, lib.openblas_get_num_threads
        except (OSError, AttributeError):
            continue
        getter.restype = ctypes.c_int
        setter(count)
        got = getter()
        if got != count:
            raise RuntimeError("OpenBLAS %s keeps %d threads after openblas_set_num_threads(%d)" % (path, got, count))
        done.append((path, got))
    if not done:
        raise RuntimeError("no OpenBLAS library with openblas_set_num_threads in this process (%s): "
                           "the BLAS threads of a forked worker cannot be limited" % ", ".join(openblas_libraries()))
    return done


def make_data_normal_equations(np, flex, syrk, workers, info, numpy_sums=False):
    from takanawa import normal_eqns
    original = normal_eqns.data_normal_equations
    accelerate = None
    c_double_p = ctypes.POINTER(ctypes.c_double)
    if syrk == "accelerate":
        if sys.platform != "darwin":
            raise SystemExit("--syrk accelerate: macOS only")
        accelerate = ctypes.CDLL("/System/Library/Frameworks/Accelerate.framework/Accelerate")
        accelerate.cblas_dsyrk.argtypes = [ctypes.c_int] * 5 + [ctypes.c_double, c_double_p, ctypes.c_int,
                                                               ctypes.c_double, c_double_p, ctypes.c_int]
    if workers > 1 and not hasattr(os, "fork"):
        raise SystemExit("--fork: there is no os.fork on this platform")
    stats = info.setdefault("dne", {"forked": 0, "serial_copy": 0, "product": 0, "seconds": 0.0, "wait": 0.0,
                                    "sum": 0.0, "final": 0.0, "rows_max": 0.0, "sums_max": 0.0, "product_max": 0.0,
                                    "worker_total_max": 0.0, "worker_total_min": 0.0, "worker_total_mean": 0.0,
                                    "worker_maxrss_max_mib": 0.0, "worker_maxrss_sum_mib": 0.0})

    def one_run(ls, jac, indices, fo, fc, weights, n, starts, normal):
        """The blocks that begin at `starts`: add their products into `normal`; returns (yo, yc, yc2, yoyc, seconds)
        with the sums of the right-hand side (numpy arrays) and the seconds (rows, numpy sums, block products)."""
        clock = time.perf_counter
        linearisation = ls.one_h_linearisation
        yo_grad = flex.double(n, 0)
        yc_grad = flex.double(n, 0)
        yo, yc = np.zeros(n), np.zeros(n)
        yc2 = yoyc = 0.0
        t_rows = t_sums = t_product = 0.0
        for start in starts:
            end = min(start + normal_eqns.BLOCK_SIZE, len(indices))
            a = clock()
            design = np.empty((end - start, n))
            w_block, o_block, c_block = weights[start:end], fo[start:end], fc[start:end]
            if numpy_sums:
                for row, index in enumerate(range(start, end)):
                    linearisation.linearise(indices[index])
                    design[row] = (jac * linearisation.grad_observable).as_numpy_array()
                b = clock()
                stacked = np.empty((end - start + 1, n))
                stacked[0] = yo
                np.multiply(design, (w_block * o_block)[:, None], out=stacked[1:])
                yo[:] = np.add.accumulate(stacked, axis=0)[-1]
                stacked[0] = yc
                np.multiply(design, (w_block * c_block)[:, None], out=stacked[1:])
                yc[:] = np.add.accumulate(stacked, axis=0)[-1]
                for w, o, c in zip(w_block.tolist(), o_block.tolist(), c_block.tolist()):
                    yc2 += w * c * c
                    yoyc += w * o * c
            else:
                # the product's loop, statement for statement: the sums of the right-hand side are made one
                # reflection at a time by flex (the same additions in the same order)
                for row, index in enumerate(range(start, end)):
                    linearisation.linearise(indices[index])
                    grad = jac * linearisation.grad_observable
                    design[row] = grad.as_numpy_array()
                    w, o, c = float(weights[index]), float(fo[index]), float(fc[index])
                    yo_grad += grad * (w * o)
                    yc_grad += grad * (w * c)
                    yc2 += w * c * c
                    yoyc += w * o * c
                b = clock()
            design *= np.sqrt(w_block)[:, None]
            c_ = clock()
            if accelerate is not None:
                accelerate.cblas_dsyrk(101, 121, 112, n, end - start, 1.0,
                                       design.ctypes.data_as(c_double_p), n, 1.0,
                                       normal.ctypes.data_as(c_double_p), n)
            else:
                normal += design.T @ design
            d = clock()
            t_rows += b - a
            t_sums += c_ - b
            t_product += d - c_
        if not numpy_sums:
            yo, yc = yo_grad.as_numpy_array(), yc_grad.as_numpy_array()
        return yo, yc, yc2, yoyc, (t_rows, t_sums, t_product)

    def forked(ls, jac, indices, fo, fc, weights, n):
        clock = time.perf_counter
        blocks = list(range(0, len(indices), normal_eqns.BLOCK_SIZE))
        runs = [blocks[w * len(blocks) // workers:(w + 1) * len(blocks) // workers] for w in range(workers)]
        count = n * n + 2 * n + EXTRA
        maps = [mmap.mmap(-1, count * 8) for _ in range(workers)]
        info["blas_libraries_parent"] = openblas_libraries()
        if not info["blas_libraries_parent"]:
            raise RuntimeError("no OpenBLAS library is loaded: the BLAS of the workers cannot be limited to one thread")
        started = clock()
        pids = []
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for w in range(workers):
                pid = os.fork()
                if pid == 0:
                    status = 1
                    try:
                        try:
                            begun = clock()
                            libs = limit_blas_threads(1)
                            part = np.frombuffer(maps[w], dtype=np.float64, count=count)
                            normal = part[:n * n].reshape(n, n)
                            tail = part[n * n + 2 * n:]
                            yo, yc, yc2, yoyc, seconds = one_run(ls, jac, indices, fo, fc, weights, n, runs[w], normal)
                            part[n * n:n * n + n], part[n * n + n:n * n + 2 * n] = yo, yc
                            tail[0], tail[1] = yc2, yoyc
                            tail[2:5] = seconds
                            tail[5] = clock() - begun
                            tail[6] = min(c for _, c in libs)
                            status = 0
                        except BaseException:
                            traceback.print_exc()
                    finally:
                        os._exit(status)
                pids.append(pid)
        for warning in caught:
            info.setdefault("fork_warnings", [])
            text = str(warning.message)[:160]
            if text not in info["fork_warnings"]:
                info["fork_warnings"].append(text)
        rusages = []
        for pid in pids:
            _, status, usage = os.wait4(pid, 0)
            rusages.append(usage)
            if status != 0:
                raise RuntimeError("a worker of the design matrix failed (status %d)" % status)
        waited = clock()
        stats["wait"] += waited - started
        normal = np.zeros((n, n))
        yo, yc = np.zeros(n), np.zeros(n)
        yc2 = yoyc = 0.0
        totals, rows, sums, products, threads = [], [], [], [], []
        for w in range(workers):
            part = np.frombuffer(maps[w], dtype=np.float64, count=count)
            normal += part[:n * n].reshape(n, n)
            yo += part[n * n:n * n + n]
            yc += part[n * n + n:n * n + 2 * n]
            tail = part[n * n + 2 * n:]
            yc2 += tail[0]
            yoyc += tail[1]
            rows.append(tail[2])
            sums.append(tail[3])
            products.append(tail[4])
            totals.append(tail[5])
            threads.append(int(tail[6]))
        stats["sum"] += clock() - waited
        stats["rows_max"] += max(rows)
        stats["sums_max"] += max(sums)
        stats["product_max"] += max(products)
        stats["worker_total_max"] += max(totals)
        stats["worker_total_min"] += min(totals)
        stats["worker_total_mean"] += sum(totals) / len(totals)
        scale = 2 ** 20 if sys.platform == "darwin" else 2 ** 10      # ru_maxrss: bytes (macOS) or KiB
        peaks = [u.ru_maxrss / scale for u in rusages]
        stats["worker_maxrss_max_mib"] = max(stats["worker_maxrss_max_mib"], max(peaks))
        stats["worker_maxrss_sum_mib"] = max(stats["worker_maxrss_sum_mib"], sum(peaks))
        info["worker_blas_threads"] = sorted(set(threads))
        return normal, yo, yc, yc2, yoyc

    def data_normal_equations(ls):
        started = time.perf_counter()
        plain = (getattr(ls, "dw_correction", None) is None and getattr(ls, "swat", None) is None
                 and ls.reparametrisation.extinction is None
                 and not len(ls.observations.merohedral_components)
                 and not len(ls.observations.twin_fractions))
        if not plain:
            stats["product"] += 1
            result = original(ls)
            stats["seconds"] += time.perf_counter() - started
            return result
        normal_eqns._refuse_unsupported_corrections(ls)
        jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
        indices = ls.observations.fo_sq.indices()
        fo = ls.observations.fo_sq.data().as_numpy_array()
        fc = ls.fc_sq.data().as_numpy_array()
        weights = ls.weights.as_numpy_array()
        n = jac.n_rows
        if workers > 1:
            stats["forked"] += 1
            normal, yo, yc, yc2, yoyc = forked(ls, jac, indices, fo, fc, weights, n)
        else:
            stats["serial_copy"] += 1
            normal = np.zeros((n, n))
            yo, yc, yc2, yoyc, seconds = one_run(ls, jac, indices, fo, fc, weights, n,
                                                 list(range(0, len(indices), normal_eqns.BLOCK_SIZE)), normal)
            stats["rows_max"] += seconds[0]
            stats["sums_max"] += seconds[1]
            stats["product_max"] += seconds[2]
        final = time.perf_counter()
        k = ls.scale_factor()
        ls.scale_cross = (k * yc.copy(), yc2)
        grad_k = (yo - 2 * k * yc) / yc2
        rhs = k * (yo - k * yc) + grad_k * (yoyc - k * yc2)
        normal *= k * k
        normal += k * (np.outer(yc, grad_k) + np.outer(grad_k, yc))
        normal += yc2 * np.outer(grad_k, grad_k)
        normal /= ls.sum_w_yo_sq()
        rhs /= ls.sum_w_yo_sq()
        result = flex.double(normal[np.triu_indices(n)]), flex.double(rhs)
        stats["final"] += time.perf_counter() - final
        stats["seconds"] += time.perf_counter() - started
        return result

    return data_normal_equations


def parse(argv):
    name = threads = None
    options = {"copy": False, "syrk": "numpy", "fork": 1, "info": "proto_info.json", "numpy_sums": False}
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg in REFUSED:
            raise SystemExit("%s is in the product since step P-2 (it would be done twice); not used here" % arg)
        if arg == "--copy":
            options["copy"] = True
        elif arg == "--numpy-sums":
            options["numpy_sums"] = True
        elif arg == "--vector-sums":
            raise SystemExit("--vector-sums of step P-0 is --numpy-sums here")
        elif arg in ("--syrk", "--fork", "--info"):
            i += 1
            options[arg[2:]] = int(argv[i]) if arg == "--fork" else argv[i]
        elif re.fullmatch(r"-t\d+", arg):
            threads = int(arg[2:])
        elif arg.startswith("-"):
            raise SystemExit("unknown option " + arg)
        else:
            name = arg
        i += 1
    if name is None or options["syrk"] not in ("numpy", "accelerate"):
        raise SystemExit(__doc__)
    return name, threads, options


def main(argv):
    name, threads, options = parse(argv)
    workers = options["fork"]
    if threads:
        # as takanawa.cli: before numpy and cctbx are loaded
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[var] = str(threads)
        os.environ["VECLIB_MAXIMUM_THREADS"] = "1" if workers > 1 else str(threads)
    import numpy as np
    from cctbx.array_family import flex
    from takanawa import job, refine
    info = {"name": name, "threads": threads, "options": {k: v for k, v in options.items() if k != "info"}}
    if options["copy"] or options["numpy_sums"] or options["syrk"] != "numpy" or workers > 1:
        refine.data_normal_equations = make_data_normal_equations(np, flex, options["syrk"], workers, info,
                                                                       options["numpy_sums"])
    flags = {"t": threads} if threads else {}
    started = time.perf_counter()
    status = job.run(name, threads=threads, flags=flags)
    info["job_run"] = round(time.perf_counter() - started, 3)
    with open(options["info"], "w") as f:
        json.dump(info, f, indent=1)
    if os.environ.get("PROTO_VERBOSE"):
        print(json.dumps(info), file=sys.stderr)
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
