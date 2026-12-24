"""Measure the product of the normal equations on the GPU (docs/findings/gpu.md): takanawa's own kernel (native/product.cu)
against cuBLAS and against the CPU's `ssyrk`, for speed and accuracy, and the start-up of the driver.

Run on a machine with an NVIDIA GPU, with the project Python and PYTHONPATH=src, after scripts/build_native.sh and
scripts/build_ptx.sh:

    probe_gpu_product.py product --p 515 1529 2442 4884 10000 --n 2048   # random rows: time, TFLOPS, memory, accuracy
    probe_gpu_product.py startup                                         # cuInit, context, the JIT of the PTX (1st, 2nd)
    probe_gpu_product.py split WORKDIR NAME [-t6]                         # a run of takanawa with the walls of its parts
    probe_gpu_product.py capture WORKDIR NAME                             # real rows of the first cycle: accuracy of the products

cuBLAS is used from the conda environment of the CUDA toolchain (CUDA_TOOLS, default .tools/cuda129 of the checkout or of the
main checkout); the product of takanawa does not need it.  One flop count for every product: n p^2 (a syrk of n rows of p
columns, upper triangle).  Nothing of CCDC's data is written out: the real rows are used in memory only.
"""

from __future__ import annotations

import argparse
import ctypes
import os
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np

from takanawa import blas, gpu


def tools_folder():
    here = Path(__file__).resolve().parents[2]
    for candidate in (os.environ.get("CUDA_TOOLS"), here / ".tools" / "cuda129", here.parents[2] / ".tools" / "cuda129"):
        if candidate and (Path(candidate) / "lib" / "libcublas.so.12").exists():
            return Path(candidate)
    return None


class Cublas:
    """cublasSsyrk and cublasSgemm through ctypes, on the primary context of takanawa's device."""

    def __init__(self):
        folder = tools_folder()
        if folder is None:
            raise gpu.GpuError("no cuBLAS (CUDA_TOOLS)")
        for name in ("libcudart.so.12", "libcublasLt.so.12"):
            ctypes.CDLL(str(folder / "lib" / name), mode=ctypes.RTLD_GLOBAL)
        self.lib = lib = ctypes.CDLL(str(folder / "lib" / "libcublas.so.12"))
        v, i, f = ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(ctypes.c_float)
        lib.cublasCreate_v2.argtypes = [ctypes.POINTER(v)]
        lib.cublasSetStream_v2.argtypes = [v, v]
        lib.cublasSsyrk_v2.argtypes = [v, i, i, i, i, f, v, i, f, v, i]
        lib.cublasSgemm_v2.argtypes = [v, i, i, i, i, i, f, v, i, v, i, f, v, i]
        lib.cublasDestroy_v2.argtypes = [v]
        self.handle = v()
        code = lib.cublasCreate_v2(ctypes.byref(self.handle))
        if code:
            raise gpu.GpuError("cublasCreate failed: %d" % code)
        self.one, self.zero = ctypes.c_float(1.0), ctypes.c_float(0.0)

    def stream(self, stream):
        self.lib.cublasSetStream_v2(self.handle, stream)

    def ssyrk(self, a, c, n, p):
        """C (p x p, column-major = symmetric) = A A^T for the p x n column-major A (= n x p row-major rows)."""
        code = self.lib.cublasSsyrk_v2(self.handle, 1, 0, p, n, ctypes.byref(self.one), a, p, ctypes.byref(self.zero), c, p)
        if code:
            raise gpu.GpuError("cublasSsyrk failed: %d" % code)

    def sgemm(self, a, c, n, p):
        """C = A A^T with the general product (both operands the same matrix)."""
        code = self.lib.cublasSgemm_v2(self.handle, 0, 1, p, p, n, ctypes.byref(self.one), a, p, a, p,
                                       ctypes.byref(self.zero), c, p)
        if code:
            raise gpu.GpuError("cublasSgemm failed: %d" % code)

    def close(self):
        self.lib.cublasDestroy_v2(self.handle)


def timed_stream(dev, stream, work, reps):
    """Milliseconds per call of work() (queued `reps` times into `stream`), by events."""
    start, end = dev.event(timing=True), dev.event(timing=True)
    dev.drv.cuEventRecord(start, stream)
    for _ in range(reps):
        work()
    dev.drv.cuEventRecord(end, stream)
    dev.drv.check(dev.drv.cuEventSynchronize(end), "cuEventSynchronize")
    milliseconds = ctypes.c_float()
    dev.drv.check(dev.drv.cuEventElapsedTime(ctypes.byref(milliseconds), start, end), "cuEventElapsedTime")
    dev.destroy_event(start)
    dev.destroy_event(end)
    return milliseconds.value / reps


def upper_error(c, reference):
    """(Frobenius relative error, largest |error| / sqrt(ref_ii ref_jj)) over the upper triangle of two p x p matrices."""
    p = len(reference)
    upper = np.triu(np.ones((p, p), dtype=bool))
    difference = (c.astype(float) - reference)[upper]
    scale = np.sqrt(np.abs(np.diag(reference)))
    scaled = np.abs((c.astype(float) - reference) / np.maximum(np.outer(scale, scale), 1e-300))[upper]
    return float(np.linalg.norm(difference) / np.linalg.norm(reference[upper])), float(scaled.max())


def reference_product(rows):
    """sum A^T A in double of the (float32) rows, the upper triangle (the dsyrk of the BLAS)."""
    n, p = rows.shape
    a = rows.astype(float)
    out = np.zeros((p, p))
    blas.dsyrk()(101, 121, 112, p, n, 1.0, a.ctypes.data, p, 0.0, out.ctypes.data, p)
    return out


def cpu_ssyrk(rows, out):
    n, p = rows.shape
    blas.ssyrk()(101, 121, 112, p, n, 1.0, rows.ctypes.data, p, 0.0, out.ctypes.data, p)


def cpu_times(rows, threads=6, reps=3):
    """Seconds of one ssyrk with one BLAS thread, and the seconds per product when `threads` threads make one each."""
    n, p = rows.shape
    out = np.empty((p, p), dtype=np.float32)
    with blas.threads(1):
        cpu_ssyrk(rows, out)
        started = time.perf_counter()
        for _ in range(reps):
            cpu_ssyrk(rows, out)
        single = (time.perf_counter() - started) / reps
        outs = [np.empty((p, p), dtype=np.float32) for _ in range(threads)]

        def loop(k):
            for _ in range(reps):
                cpu_ssyrk(rows, outs[k])
        pool = [threading.Thread(target=loop, args=(k,)) for k in range(threads)]
        started = time.perf_counter()
        for t in pool:
            t.start()
        for t in pool:
            t.join()
        parallel = (time.perf_counter() - started) / (reps * threads)
    return single, parallel


def command_product(args):
    dev = gpu.device()
    drv = dev.drv
    cublas = Cublas()
    cublas.stream(dev.compute_stream)
    print("device:", dev.info)
    print("startup: context %.3f s, PTX load %.3f s, all %.3f s" % (dev.context_seconds, dev.jit_seconds, dev.start_seconds))
    rng = np.random.default_rng(1)
    header = ("p", "n", "own ms", "own TF", "syrk ms", "syrk TF", "gemm ms", "gemm TF", "H2D ms", "H2D GB/s", "sum ms",
              "cpu1 ms", "cpu6 ms", "VRAM MB", "err own", "err cublas", "err cpu")
    print(" ".join("%9s" % h for h in header))
    for p in args.p:
        n = args.n
        for kept in list(dev.products):
            kept.close()
        free0, _ = dev.memory()
        rows = rng.standard_normal((n, p)).astype(np.float32)
        product = gpu.product(p, n)
        slot = product.take()
        slot.host[:n] = rows
        flops = n * p * p
        # transfer
        h2d = timed_stream(dev, dev.copy_stream, lambda: drv.cuMemcpyHtoDAsync_v2(slot.pointer, slot.host_pointer, 4 * n * p, dev.copy_stream), 5)
        # own kernel (D accumulates: the time does not depend on it)
        product.start()
        product.add(slot, n)
        dev.synchronize()
        own = timed_stream(dev, dev.compute_stream, lambda: product.add_kernel_only(slot, n), args.reps)
        # the sum alone: a block of no rows
        empty = timed_stream(dev, dev.compute_stream, lambda: product.add_kernel_only(slot, 0), args.reps)
        # accuracy of the own kernel: one block from D = 0
        product.start()
        product.add(slot, n)
        d_host = np.empty((p, p))
        product.finish(d_host)
        free1, _ = dev.memory()
        used = (free0 - free1) / 2 ** 20
        # the buffers of a real run (8 slots for 6 threads, and the scratch for a block made again in double): measured
        slots = [slot] + [product.take() for _ in range(7)]
        scratch = dev.alloc(8 * p * p)
        free2, total = dev.memory()
        used_full = (free0 - free2) / 2 ** 20
        smi = subprocess.run(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"], capture_output=True,
                             text=True).stdout.split()
        dev.free(scratch)
        # cuBLAS
        c_pointer = dev.alloc(4 * p * p)
        syrk = timed_stream(dev, dev.compute_stream, lambda: cublas.ssyrk(slot.pointer, c_pointer, n, p), args.reps)
        gemm = timed_stream(dev, dev.compute_stream, lambda: cublas.sgemm(slot.pointer, c_pointer, n, p), max(1, args.reps // 2))
        cublas.ssyrk(slot.pointer, c_pointer, n, p)
        dev.synchronize()
        c_host = np.empty((p, p), dtype=np.float32)
        drv.check(drv.cuMemcpyDtoH_v2(c_host.ctypes.data, c_pointer, 4 * p * p), "dtoh")
        dev.free(c_pointer)
        # the CPU
        reference = reference_product(rows) if p <= args.reference_limit else None
        cpu = np.empty((p, p), dtype=np.float32)
        cpu_ssyrk(rows, cpu)
        cpu1, cpu6 = cpu_times(rows, reps=1 if p > 3000 else 3) if args.cpu else (float("nan"),) * 2
        if reference is not None:
            err_own = upper_error(d_host, reference)[1]
            err_cublas = upper_error(c_host.T, reference)[1]       # column-major: the upper triangle of the transpose
            err_cpu = upper_error(cpu, reference)[1]
        else:
            err_own = err_cublas = err_cpu = float("nan")
        row = (p, n, own, flops / own / 1e9, syrk, flops / syrk / 1e9, gemm, 2 * flops / gemm / 1e9, h2d,
               4 * n * p / h2d / 1e6, empty, cpu1 * 1e3, cpu6 * 1e3, used, err_own, err_cublas, err_cpu)
        print(" ".join(("%9d" % v if isinstance(v, int) else "%9.3g" % v) for v in row), flush=True)
        print("          memory of a real run (D, 8 slots, scratch): %.0f MB allocated (%.0f MB of %.0f MB); nvidia-smi says %s MB "
              "with the context" % (used_full, used_full, total / 2 ** 20, smi[0] if smi else "?"), flush=True)
        for kept in slots[1:]:
            product.idle.append(kept)
    cublas.close()
    gpu.release()


def add_kernel_only(self, slot, n):
    """The kernel of `Product.add` without the copy (the rows are on the card already)."""
    d = self.device
    d.launch(d.product, self.grid, (d.threads, 1, 1),
             [gpu._dev_ptr(slot.pointer), gpu._dev_ptr(self.d_pointer), gpu._c_int(n), gpu._c_int(self.p)], d.compute_stream)


gpu.Product.add_kernel_only = add_kernel_only


def command_startup(args):
    """Seconds of the start of the driver in a fresh process: cuInit, the context, the load of the PTX.  Run it with
    CUDA_CACHE_PATH on a new empty folder for the first load (the JIT compiles), and again for the second (the cache)."""
    started = time.perf_counter()
    reason = gpu.unavailable()
    t_init = time.perf_counter() - started
    dev = gpu.device()
    total = time.perf_counter() - started
    print("unavailable() %s; cuInit and the device count %.3f s; context %.3f s; PTX load %.3f s; all %.3f s; cache %s" % (
        reason, t_init, dev.context_seconds, dev.jit_seconds, total, os.environ.get("CUDA_CACHE_PATH", "default")))
    gpu.release()


def command_split(args):
    """Run takanawa (cli.main) in WORKDIR on the input NAME.ins/.hkl there, in this process, with walls of the parts of the cycles
    (normal_sums, build, the GPU's copy and kernel submissions and waits, the CPU's product).  Set TAKANAWA_GPU=always for the GPU (as `takanawa --gpu`, and a small structure too)."""
    from collections import defaultdict
    from takanawa import cli, native_rows as nr, product_tiles
    totals, counts, lock, begin = defaultdict(float), defaultdict(int), threading.Lock(), time.perf_counter()

    def wrap(obj, name, key):
        original = getattr(obj, name)

        def timed(*a, **k):
            t = time.perf_counter()
            try:
                return original(*a, **k)
            finally:
                with lock:
                    totals[key] += time.perf_counter() - t
                    counts[key] += 1
        setattr(obj, name, timed)
    wrap(product_tiles, "product", "thread: product of a tile (CPU)")
    wrap(nr, "check_rows", "wall: check_rows")
    wrap(nr, "reduced_equations", "wall: reduced_equations")
    wrap(nr, "normal_sums", "wall: normal_sums")
    wrap(nr, "normal_sums_gpu", "wall: normal_sums_gpu")
    wrap(nr, "build", "wall: build")
    wrap(nr.InOrder, "put", "thread: put (the sum in order)")
    wrap(nr.InOrder, "buffer", "thread: buffer (waiting for a free part)")
    wrap(nr.Kernel, "rows", "thread: rows")
    wrap(gpu.Product, "add", "thread: submit a block (copy + kernel)")
    wrap(gpu.Product, "reuse", "thread: wait for the card (slot in use)")
    wrap(gpu.Product, "take", "thread: make a slot")
    wrap(gpu.Product, "finish", "wall: finish (wait + copy back D)")
    wrap(gpu.Product, "start", "wall: start (D = 0)")
    wrap(gpu, "product", "wall: gpu.product (the buffers)")
    wrap(gpu.Device, "__init__", "wall: Device() start-up")
    os.chdir(args.workdir)
    sys.argv = ["takanawa", args.name, "-t%d" % args.threads]
    code = 0
    try:
        code = cli.main()
    except SystemExit as e:
        code = e.code
    print("total since import %.2f s (exit %s)" % (time.perf_counter() - begin, code), file=sys.stderr)
    for key in sorted(totals):
        print("%9.3f s %6d  %s" % (totals[key], counts[key], key), file=sys.stderr)


def command_capture(args):
    """Refine NAME (the .ins and .hkl in WORKDIR, one cycle, one thread) on the CPU's float32 route, keep some blocks of rows of the
    first cycle (the rows as they go into `ssyrk`: float32, multiplied by sqrt(w)), and make their product four ways: the double
    product of the same float32 rows (the reference), the CPU's `ssyrk`, cuBLAS's `ssyrk`, and takanawa's kernel.  The rows stay in
    memory and are not written out."""
    from takanawa import cli, native_rows as nr, product_tiles
    wanted, kept, state = set(args.blocks), {}, {"calls": 0, "done": False, "last": None}
    original, original_sums = product_tiles.product, nr.normal_sums

    def block_product(design, i0, i1, j0, j1, out):
        original(design, i0, i1, j0, j1, out)
        if design.dtype == np.float32 and not state["done"] and i0 == j0 == 0:          # (the first tile of a block: one thread)
            if state["calls"] in wanted:
                kept[state["calls"]] = design.copy()
            state["last"] = design.copy()
            state["calls"] += 1

    def normal_sums(*a, **k):
        try:
            return original_sums(*a, **k)
        finally:
            state["done"] = True
    product_tiles.product, nr.normal_sums = block_product, normal_sums
    os.chdir(args.workdir)
    text = Path(args.name + ".ins").read_text(encoding="latin-1")
    import re
    text = re.sub(r"(?im)^L\.S\.\s+\d+", "L.S. 1", text)
    Path(args.name + ".ins").write_text(text, encoding="latin-1")
    sys.argv = ["takanawa", args.name, "-t1"]
    try:
        cli.main()
    except SystemExit:
        pass
    kept["last (%d rows)" % len(state["last"])] = state["last"]
    dev = gpu.device()
    cublas = Cublas()
    cublas.stream(dev.compute_stream)
    print("blocks of %s: %d in the first cycle" % (args.name, state["calls"]))
    print("%-18s %6s %6s | %-34s | %-34s | %-34s" % ("block", "n", "p", "own (Frobenius, max/sqrt(CiiCjj))", "cuBLAS ssyrk", "CPU ssyrk"))
    for key, rows in kept.items():
        n, p = rows.shape
        reference = reference_product(rows)
        product = gpu.product(p, max(n, 1))
        slot = product.take()
        slot.host[:n] = rows
        product.start()
        product.add(slot, n)
        own = np.empty((p, p))
        product.finish(own)
        c_pointer = dev.alloc(4 * p * p)
        cublas.ssyrk(slot.pointer, c_pointer, n, p)
        dev.synchronize()
        theirs = np.empty((p, p), dtype=np.float32)
        dev.drv.check(dev.drv.cuMemcpyDtoH_v2(theirs.ctypes.data, c_pointer, 4 * p * p), "dtoh")
        dev.free(c_pointer)
        cpu = np.empty((p, p), dtype=np.float32)
        cpu_ssyrk(rows, cpu)
        errors = [upper_error(own, reference), upper_error(theirs.T, reference), upper_error(cpu, reference)]
        print("%-18s %6d %6d | %-34s | %-34s | %-34s" % (key, n, p, *("%.2e %.2e" % e for e in errors)), flush=True)
    cublas.close()
    gpu.release()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    product = sub.add_parser("product")
    product.add_argument("--p", type=int, nargs="+", default=[515, 1529, 2442, 4884, 10000])
    product.add_argument("--n", type=int, default=2048)
    product.add_argument("--reps", type=int, default=10)
    product.add_argument("--cpu", action="store_true")
    product.add_argument("--reference-limit", type=int, default=5000)
    product.add_argument("--ptx")
    startup = sub.add_parser("startup")
    capture = sub.add_parser("capture")
    capture.add_argument("workdir")
    capture.add_argument("name")
    capture.add_argument("--blocks", type=int, nargs="+", default=[0, 10, 20])
    split = sub.add_parser("split")
    split.add_argument("workdir")
    split.add_argument("name")
    split.add_argument("-t", "--threads", type=int, default=6)
    args = parser.parse_args()
    if getattr(args, "ptx", None):
        gpu.PTX = Path(args.ptx)
    {"product": command_product, "startup": command_startup, "split": command_split, "capture": command_capture}[args.command](args)


if __name__ == "__main__":
    main()
