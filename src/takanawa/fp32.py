"""Which parts of the least squares are made in single precision: a development switch (issue #7, docs/findings/fp32.md).

The default is double precision everywhere, bit for bit as before.  The environment variable TAKANAWA_FP32 (no command
line argument, no instruction) is a comma-separated list of parts:

  P       the product of each block of rows (sum w g g^T, `ssyrk`); the sum over the blocks stays double
  T1      the product of the rows rounded to TF32 (10 bits of mantissa) in float32 `ssyrk` (a study of the tensor cores)
  T3      TF32x3: H = the TF32 rounding of a row, L = that of what is left; HtH + HtL + LtH in float32 (LtL is dropped)
  F16, F16raw, F16x2, B16, B16x3   the product of rows rounded to 16 bits (a study of FP16 and BF16 tensor cores), see
          native_rows.lowprec_product
  C       the Cholesky factor and the solution of the step in single precision, on the matrix scaled to a unit diagonal
  Cr      the same, and the solution is improved in double (iterative refinement); a failure goes back to double
  I       the inverse (su and correlations) from the single precision factor (`spotri`)
  Ir      the same, and the inverse is improved in double (a Newton-Schulz step)
  J       the rows of the kernel (Fc and its derivatives) in single precision
  Jp      J with the phase 2 pi (h x + k y + l z) reduced to [-1/2, 1/2] turns in double before it becomes single
  Ja      with J: the sums over the atoms of a scattering type in float (otherwise in double)
  Js      a simulation: the rows made in double are rounded to float32 (and so is Fc^2)
  Jd      with J, Jp or Js: Fc^2 of the weights and of the right-hand side from a pass of its own in double
  final64 the build of the final su (the matrix of the structure after the last cycle) in double
  time    add up the seconds of the parts in TIMES (the time of every thread added: a measure of the work, not of the
          wall time); `report` writes them to the log

`log=<path>` appends a line of JSON for every refinement of a solution, fall back and so on.  Which parts are on is read
from the environment each time (it is cheap, and a test can change it).
"""

from __future__ import annotations

import contextlib
import json
import os
import threading
import time

LOWPREC = ("F16", "F16raw", "F16x2", "B16", "B16x3")
NAMES = ("P", "T1", "T3", *LOWPREC, "C", "Cr", "I", "Ir", "J", "Jp", "Ja", "Js", "Jd", "final64", "time")


def settings():
    """(set of the parts that are on, the path of the log or None)."""
    on, log = set(), None
    for word in os.environ.get("TAKANAWA_FP32", "").replace(" ", "").split(","):
        if word.startswith("log="):
            log = word[4:]
        elif word:
            if word not in NAMES:
                raise ValueError("TAKANAWA_FP32: %r is not one of %s" % (word, ", ".join(NAMES)))
            on.add(word)
    return on, log


def parts():
    return settings()[0]


def on(name, final=False):
    """Whether the part `name` is on; `final`: this is the build of the final su, which `final64` keeps in double."""
    names = parts()
    if final and "final64" in names:
        return False
    if name == "C":
        return "C" in names or "Cr" in names
    if name == "I":
        return "I" in names or "Ir" in names
    if name == "J":
        return bool(names & {"J", "Jp"})
    return name in names


def log(event, **data):
    path = settings()[1]
    if path:
        with open(path, "a") as out:
            out.write(json.dumps({"event": event, **data}) + "\n")


TIMES = {}
_lock = threading.Lock()


@contextlib.contextmanager
def timed(name):
    """Add the seconds of the block to TIMES[name] when `time` is on (the sum over threads)."""
    if "time" not in parts():
        yield
        return
    started = time.perf_counter()
    try:
        yield
    finally:
        with _lock:
            TIMES[name] = TIMES.get(name, 0.0) + time.perf_counter() - started


COUNTS = {}


def count(mode, counts):
    """Add the counts of one block of a 16-bit product (elements that became zero, subnormal or infinite, elements) to COUNTS."""
    with _lock:
        total = COUNTS.setdefault(mode, [0, 0, 0, 0])
        for k in range(4):
            total[k] += int(counts[k])


def report():
    """The seconds of TIMES and the counts of the 16-bit rounding into the log (once, at the end of a run)."""
    if TIMES:
        log("times", seconds=dict(TIMES))
    if COUNTS:
        log("lowprec", counts=dict(COUNTS))        # per mode: [became zero, subnormal, infinite, elements]
