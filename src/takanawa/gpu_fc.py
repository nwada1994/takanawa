"""F of the structure for a list of reflections on the card, in double precision (docs/findings/gpu.md, "The structure factors on the card").

After the cycles the run asks the C++ kernel for F of the final structure (the last R, the Fourier map, the .fcf, the absolute structure:
`native_rows.intensities`; 0.6 s each for 120 000 reflections and 700 atoms).  With `--gpu`, when the card made the cycles and the work is
big enough to pay for the copies, the card makes them: `tk_fc_double` of solve.cu does what the C++ kernel does for F, in double, with the
same operations in the same order and none of them fused, so that **F is the CPU's to the last bit** (the .fcf, the maps and every number
that is made from F are those of the CPU, not only to the digits that are printed), and the double precision of the card (1/32 of its
single) is enough: the sums are over the atoms, 700 of them, and not over the reflections.  Where the card cannot (no kernel, an error, too
little work, no cycle on the card) the CPU makes F as it did.
"""

from __future__ import annotations

import ctypes
import logging
import os
import time

import numpy as np

from . import gpu
from .gpu import GpuError, _c_int, _dev_ptr

LOG = logging.getLogger("takanawa.gpu")

# The time of F for work = reflections x atoms x operations of the group (docs/findings/gpu.md): on the CPU CPU_SECONDS per unit of the 6 threads
# of the machine of the measurements (a Ryzen 5 3500: the speed of its `ssyrk` is `gpu.REF_RATE`), on the card FIXED seconds for the
# buffers and the copies and CARD_SECONDS per unit on its GTX 1080 Ti (`gpu.REF_GFLOPS`; the double precision of a card of this kind is a
# fixed fraction of its single).  For another card and another CPU the two are scaled by the speeds, as in `gpu.is_small`; the card makes F
# where it is the faster, and where it is not (a slow card, a fast CPU, a short list) the CPU does.
CPU_SECONDS = 1.9e-9
CARD_SECONDS = 8e-10
FIXED = 0.014
CHUNK = 1 << 18             # reflections that go to the card in one launch (the buffers do not grow with the reflections of a large input)
# ... and at most WORK of them for the work (reflections x atoms x operations) of one launch.  The kernel makes about 1.2e9 units of work a second on
# the GTX 1080 Ti, so that 5e7 take 0.04 s on it and 0.4 s on a card whose double precision is a tenth of that.  A launch that runs long is
# stopped by Windows (its display driver resets a card that does not answer in about 2 seconds: TDR) and the run goes to the CPU; a short one
# costs only the few microseconds of its start (docs/findings/gpu.md).
WORK = 50_000_000
THREADS = 128
FORCE = False               # for the tests: the card makes F whatever the size
USED = {"calls": 0, "reflections": 0, "seconds": 0.0}


def worth(n, atoms, operations, workers=6, gflops=None, rate=None):
    """Whether the card is the faster for n reflections, `atoms` atoms and `operations` operations of the group, with the CPU's `workers`
    threads (`rate`: the GFLOPS of one of them in `gpu.cpu_rate`, None: those of the measurements) and a card of `gflops` (its nominal FP32)."""
    work = n * atoms * max(operations, 1)
    cpu = work * CPU_SECONDS * (max(workers, 1) / 6) ** -gpu.THREADS_EXPONENT * (gpu.REF_RATE / (rate or gpu.REF_RATE))
    card = FIXED + work * CARD_SECONDS * (gpu.REF_GFLOPS / (gflops or gpu.REF_GFLOPS))
    return cpu > card


def available():
    """The open card, if it made the cycles of this run and has the kernel, else None."""
    d = gpu._device
    if (d is None or d.closed or d.hung or os.getpid() != d.pid or gpu.PLAN.state != "gpu" or not gpu.wanted()
            or len(getattr(d, "solve_kernels", None) or ()) < 8):
        return None
    return d


def chunk_of(atoms, operations):
    """The reflections of one launch: at most CHUNK and at most WORK / (atoms x operations) (but not fewer than a block of the kernel)."""
    return max(THREADS, min(CHUNK, WORK // max(atoms * max(operations, 1), 1)))


def _layout(arrays):
    """(offsets, total) of the arrays in one buffer, each 16 bytes from the one before."""
    offsets, total = [], 0
    for array in arrays:
        offsets.append(total)
        total += (array.nbytes + 15) // 16 * 16
    return offsets, total


def factors(kernel, n, add=None):
    """(F, I) for the first `n` reflections of the kernel's structure (what `native_rows.intensities` gives), or None where the CPU makes
    them.  Raises nothing: a failure of the card gives it up (`gpu.failed`) and the CPU makes F."""
    d = available()
    if d is None:
        return None
    m, keep, s = kernel.model, kernel.keep, kernel.s
    workers = _workers()
    if not FORCE and not worth(n, m.n_atoms, m.n_ops, workers, d.info.gflops, gpu.cpu_rate(max(workers, 1))):
        return None
    try:
        started = time.perf_counter()
        result = _factors(d, kernel, n, add)
        USED["calls"] += 1
        USED["reflections"] += n
        USED["seconds"] += time.perf_counter() - started
        return result
    except GpuError as e:
        if e.code == gpu.CUDA_ERROR_OUT_OF_MEMORY:
            # no memory now for the buffers (a card that other programs share, or that the cycles took what they needed of): the CPU makes this F, the card
            # is not given up (`_factors` has given back what it had, and the next call asks again)
            LOG.debug("F is made by the CPU: no memory on the card for it (%s)", e)
            return None
        gpu.failed(e, what="the structure factors")
        return None


def _workers():
    from . import fork_blocks
    return fork_blocks.SETTINGS.workers


def _factors(d, kernel, n, add):
    drv = d.drv
    m, keep, s = kernel.model, kernel.keep, kernel.s
    na, ns, nt = m.n_atoms, m.n_ops, m.n_types
    atoms = [np.ascontiguousarray(keep[name], dtype=float) for name in ("x", "y", "z", "u", "u_iso", "occ", "weight")]
    tables = [np.ascontiguousarray(keep["type_start"], dtype=np.int64), np.ascontiguousarray(keep["fp"], dtype=float),
              np.ascontiguousarray(keep["fdp"], dtype=float), np.ascontiguousarray(keep["rot"], dtype=float),
              np.ascontiguousarray(keep["trans"], dtype=float), np.ascontiguousarray(keep["t_inv"], dtype=float)]
    f_all, i_all = np.empty(n, dtype=complex), np.empty(n)
    chunk = chunk_of(na, ns)
    d.bind()
    for start in range(0, n, chunk):
        end = min(start + chunk, n)
        count = end - start
        per = [np.ascontiguousarray(s.hkl[start:end], dtype=np.int32), np.ascontiguousarray(s.f0[start:end], dtype=float),
               np.ascontiguousarray(s.d_star_sq[start:end], dtype=float)]
        if add is not None:
            per.append(np.ascontiguousarray(add[start:end], dtype=complex))
        inputs = per + atoms + tables
        outputs = [np.empty(count, dtype=complex), np.empty(count)]
        offsets, total = _layout(inputs + outputs)
        host, device = 0, 0
        try:
            host = d.alloc_host(total)
            device = d.alloc(total)
            for array, offset in zip(inputs, offsets):
                np.ctypeslib.as_array((ctypes.c_uint8 * array.nbytes).from_address(host + offset))[:] = array.view(np.uint8).reshape(-1)
            in_bytes = offsets[len(inputs)]
            drv.check(drv.cuMemcpyHtoDAsync_v2(device, host, in_bytes, d.compute_stream), "cuMemcpyHtoDAsync")
            pointers = [_dev_ptr(device + offset) for offset in offsets]
            names = len(per)
            hkl, f0, d_star = pointers[0], pointers[1], pointers[2]
            added = pointers[3] if add is not None else _dev_ptr(0)
            x, y, z, u, u_iso, occ, weight = pointers[names:names + 7]
            type_start, fp, fdp, rot, trans, t_inv = pointers[names + 7:names + 13]
            f_out, i_out = pointers[len(inputs)], pointers[len(inputs) + 1]
            d.launch(d.solve_kernels[7], (-(-count // THREADS), 1, 1), (THREADS, 1, 1),
                     [hkl, f0, d_star, added, x, y, z, u, u_iso, occ, weight, type_start, fp, fdp, rot, trans, t_inv, f_out, i_out,
                      _c_int(count), _c_int(na), _c_int(ns), _c_int(nt), _c_int(m.centric), _c_int(m.n_ltr), _c_int(m.any_iso)],
                     d.compute_stream)
            drv.check(drv.cuMemcpyDtoHAsync_v2(host + in_bytes, device + in_bytes, total - in_bytes, d.compute_stream), "cuMemcpyDtoHAsync")
            d.synchronize(d.compute_stream)
            f_all[start:end] = np.frombuffer(ctypes.string_at(host + offsets[len(inputs)], 16 * count), dtype=complex)
            i_all[start:end] = np.frombuffer(ctypes.string_at(host + offsets[len(inputs) + 1], 8 * count), dtype=float)
        finally:
            if device:
                d.free(device)
            if host:
                d.free_host(host)
    return f_all, i_all
