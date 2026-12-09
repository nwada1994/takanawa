"""Do os.fork, the BLAS thread limit and ctypes' Accelerate work in a PyInstaller executable? (step P-3)

    python scripts/dev/probe_speed_frozen.py [--load-in-child]            # as a script
    dist/probe_speed_frozen/probe_speed_frozen          # the same, frozen by PyInstaller (--paths scripts/dev)

Four forked children each find the OpenBLAS library of numpy (probe_speed_proto.openblas_libraries), limit it to
one thread, make `A.T @ A` with numpy and (macOS) with Apple's cblas_dsyrk through ctypes, and report; the
parent prints what they said and whether the two products agree.  No takanawa code is used: the point is the
mechanism, in the executable that PyInstaller makes from this file.  The parent loads the Accelerate framework
before it forks (as probe_speed_proto.py does); `--load-in-child` leaves the first load to the children
(on macOS that aborted the children of the script run: the Objective-C runtime of a forked child).
"""

from __future__ import annotations

import ctypes
import json
import os
import sys

import numpy as np

import probe_speed_proto as proto


ACCELERATE = "/System/Library/Frameworks/Accelerate.framework/Accelerate"


def child(write, accelerate):
    report = {"pid": os.getpid()}
    try:
        report["openblas"] = proto.openblas_libraries()
        report["limited"] = proto.limit_blas_threads(1)
        rng = np.random.default_rng(os.getpid())
        a = rng.standard_normal((600, 300))
        reference = a.T @ a
        report["numpy_ok"] = bool(np.allclose(reference, reference.T))
        if sys.platform == "darwin":
            accelerate = accelerate or ctypes.CDLL(ACCELERATE)
            c_double_p = ctypes.POINTER(ctypes.c_double)
            accelerate.cblas_dsyrk.argtypes = [ctypes.c_int] * 5 + [ctypes.c_double, c_double_p, ctypes.c_int,
                                                                   ctypes.c_double, c_double_p, ctypes.c_int]
            c = np.zeros((300, 300))
            accelerate.cblas_dsyrk(101, 121, 112, 300, 600, 1.0, a.ctypes.data_as(c_double_p), 300, 1.0,
                                   c.ctypes.data_as(c_double_p), 300)
            iu = np.triu_indices(300)
            report["accelerate_max_rel_diff"] = float(np.max(np.abs(c[iu] - reference[iu])) / np.max(np.abs(reference)))
        report["ok"] = True
    except BaseException as e:
        report["ok"] = False
        report["error"] = repr(e)
    write(json.dumps(report))


def main():
    print("frozen: %s, platform %s, numpy %s, Accelerate loaded by the parent: %s" % (
        getattr(sys, "frozen", False), sys.platform, np.__version__, "--load-in-child" not in sys.argv))
    # the parent has used a multi-threaded BLAS before it forks
    big = np.ones((1500, 1500))
    big.T @ big
    accelerate = None
    if sys.platform == "darwin" and "--load-in-child" not in sys.argv:
        accelerate = ctypes.CDLL(ACCELERATE)
    pipes, pids = [], []
    for _ in range(4):
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:
            os.close(r)
            try:
                child(lambda text: os.write(w, text.encode()), accelerate)
            finally:
                os._exit(0)
        os.close(w)
        pipes.append(r)
        pids.append(pid)
    status = 0
    for r, pid in zip(pipes, pids):
        text = b""
        while True:
            piece = os.read(r, 65536)
            if not piece:
                break
            text += piece
        _, code = os.waitpid(pid, 0)
        report = json.loads(text.decode()) if text else {"ok": False, "error": "no report"}
        print(pid, "exit", os.waitstatus_to_exitcode(code), report)
        status |= 0 if report.get("ok") and code == 0 else 1
    print("all four workers worked" if status == 0 else "FAILED")
    return status


if __name__ == "__main__":
    sys.exit(main())
