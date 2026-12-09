"""pytest plugin of step R-2: installs the prototype of probe_r2_prototype.py (variant in R2_VARIANT, weight in
R2_WEIGHT) and runs SHELXL through a cache (out/r2/shelxl-cache, every real run counted in out/r2/shelxl-runs.log).

    R2_VARIANT=diag+damp PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python -m pytest -p r2_plugin tests/shelxl/test_cod.py
"""
import hashlib
import os
import shutil
import subprocess
import time
from pathlib import Path

import probe_r2_prototype as proto
from takanawa.dev import shelxl

OUT = Path(__file__).resolve().parents[2] / "out" / "r2"
CACHE = OUT / "shelxl-cache"
SUFFIXES = (".res", ".lst", ".fcf", ".cif", ".mat")
_real_run = shelxl.run


def cached_run(directory, name, flags=(), mem=None, timeout=None):
    d = Path(directory)
    h = hashlib.sha1()
    for suffix in (".ins", ".hkl"):
        h.update((d / (name + suffix)).read_bytes())
    h.update(" ".join(flags).encode())
    entry = CACHE / h.hexdigest()[:16]
    if (entry / "stdout.txt").exists():
        for suffix in SUFFIXES:
            (d / (name + suffix)).unlink(missing_ok=True)
            if (entry / ("out" + suffix)).exists():
                shutil.copy(entry / ("out" + suffix), d / (name + suffix))
        return subprocess.CompletedProcess([], 0, (entry / "stdout.txt").read_text(encoding="latin-1"), "")
    started = time.time()
    proc = _real_run(directory, name, flags=flags, mem=mem, timeout=timeout)
    entry.mkdir(parents=True, exist_ok=True)
    for suffix in SUFFIXES:
        if (d / (name + suffix)).exists():
            shutil.copy(d / (name + suffix), entry / ("out" + suffix))
    (entry / "stdout.txt").write_text(proc.stdout, encoding="latin-1")
    with (OUT / "shelxl-runs.log").open("a") as log:
        log.write("%s key=%s dir=%s name=%s %.0fs\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), entry.name, d, name,
                                                         time.time() - started))
    return proc


shelxl.run = cached_run
proto.install(os.environ.get("R2_VARIANT", "none"), float(os.environ.get("R2_WEIGHT", "1.0")))
