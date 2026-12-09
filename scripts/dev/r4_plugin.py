"""Step R-4: SHELXL through a cache (out/r4/shelxl-cache, keyed by the .ins, the .hkl and the flags; the cache of step R-2,
out/r2/shelxl-cache, is read when an input is not in it) for the comparison scripts and for pytest:

    PYTHONPATH=src:scripts/dev:tests/shelxl env/bin/python -m pytest -p r4_plugin ...

Every real run of SHELXL is counted in out/r4/shelxl-runs.log.  Unlike r2_plugin.py it installs no prototype: the origin
rows are the product's (src/takanawa/origin.py).
"""
import hashlib
import shutil
import subprocess
import time
from pathlib import Path

from takanawa.dev import shelxl

OUT = Path(__file__).resolve().parents[2] / "out" / "r4"
CACHE = OUT / "shelxl-cache"
READ_ONLY = (Path(__file__).resolve().parents[2] / "out" / "r2" / "shelxl-cache",)
SUFFIXES = (".res", ".lst", ".fcf", ".cif", ".mat")
_real_run = shelxl.run


def cached_run(directory, name, flags=(), mem=None, timeout=None):
    d = Path(directory)
    h = hashlib.sha1()
    for suffix in (".ins", ".hkl"):
        h.update((d / (name + suffix)).read_bytes())
    h.update(" ".join(flags).encode())
    key = h.hexdigest()[:16]
    for root in (CACHE, *READ_ONLY):
        entry = root / key
        if (entry / "stdout.txt").exists():
            for suffix in SUFFIXES:
                (d / (name + suffix)).unlink(missing_ok=True)
                if (entry / ("out" + suffix)).exists():
                    shutil.copy(entry / ("out" + suffix), d / (name + suffix))
            return subprocess.CompletedProcess([], 0, (entry / "stdout.txt").read_text(encoding="latin-1"), "")
    started = time.time()
    proc = _real_run(directory, name, flags=flags, mem=mem, timeout=timeout)
    entry = CACHE / key
    entry.mkdir(parents=True, exist_ok=True)
    for suffix in SUFFIXES:
        if (d / (name + suffix)).exists():
            shutil.copy(d / (name + suffix), entry / ("out" + suffix))
    (entry / "stdout.txt").write_text(proc.stdout, encoding="latin-1")
    with (OUT / "shelxl-runs.log").open("a") as log:
        log.write("%s key=%s dir=%s name=%s %.0fs\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), key, d, name,
                                                         time.time() - started))
    return proc


shelxl.run = cached_run
