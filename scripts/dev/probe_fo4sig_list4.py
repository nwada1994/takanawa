"""Run shelxl once with LIST 4 on COD 1572657 (the input of the comparison, L.S. 10).

LIST 4 writes the .fcf with Fo^2 and sigma(Fo^2) that still contain f' and f'' (LIST 6
removes the anomalous part from Fo), which is what the Fo > 4 sigma count is built on.
Output goes to out/i1-count/list4/ (not in git); the run is shelxl.run, locked and -t1.

    PYTHONPATH=src env/bin/python scripts/dev/probe_fo4sig_list4.py [workdir]
"""

import sys
from pathlib import Path

from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "out" / "i1-count" / "compare" / "shelxl"   # the .ins with DISP, as compared
NAME = "1572657"


def main(argv):
    workdir = Path(argv[1]) if len(argv) > 1 else ROOT / "out" / "i1-count" / "list4"
    workdir.mkdir(parents=True, exist_ok=True)
    text = shelxl.edited((SOURCE / (NAME + ".ins")).read_text(encoding="latin-1"),
                         add=["LIST 4"])
    (workdir / (NAME + ".ins")).write_text(text, encoding="latin-1")
    (workdir / (NAME + ".hkl")).write_bytes((SOURCE / (NAME + ".hkl")).read_bytes())
    for suffix in (".res", ".lst", ".fcf"):
        (workdir / (NAME + suffix)).unlink(missing_ok=True)
    r = shelxl.run(workdir, NAME, flags=("-t1",), mem="2g")
    print("returncode", r.returncode)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
