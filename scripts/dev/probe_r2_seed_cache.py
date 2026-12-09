"""Step R-2: put SHELXL outputs that earlier steps left in the main checkout's out/ into the cache of r2_plugin.py
(out/r2/shelxl-cache), under the key the plugin computes (sha1 of the .ins, the .hkl and the flags), so that a test
that writes the same input does not run SHELXL again.  Nothing is run.

    python scripts/dev/probe_r2_seed_cache.py DIR [DIR ...]      (a DIR holds NAME.ins, NAME.hkl, NAME.lst, NAME.res ...)
"""
import hashlib
import shutil
import sys
from pathlib import Path

CACHE = Path(__file__).resolve().parents[2] / "out" / "r2" / "shelxl-cache"
SUFFIXES = (".res", ".lst", ".fcf", ".cif", ".mat")


def seed(d, flags=("-t1",)):
    d = Path(d)
    n = 0
    for ins in d.glob("*.ins"):
        name = ins.stem
        if not (d / (name + ".hkl")).exists() or not (d / (name + ".lst")).exists():
            continue
        h = hashlib.sha1()
        for suffix in (".ins", ".hkl"):
            h.update((d / (name + suffix)).read_bytes())
        h.update(" ".join(flags).encode())
        entry = CACHE / h.hexdigest()[:16]
        if (entry / "stdout.txt").exists():
            continue
        entry.mkdir(parents=True, exist_ok=True)
        for suffix in SUFFIXES:
            if (d / (name + suffix)).exists():
                shutil.copy(d / (name + suffix), entry / ("out" + suffix))
        (entry / "stdout.txt").write_text("", encoding="latin-1")
        n += 1
    return n


if __name__ == "__main__":
    print(sum(seed(d) for d in sys.argv[1:]), "entries added")
