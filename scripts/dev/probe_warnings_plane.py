"""Probe split-site ordering for six axes lying in Cartesian planes."""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, "tests/shelxl")
import probe
from takanawa.dev import shelxl


def main():
    distinct = "--distinct" in sys.argv
    path = Path("out/warnings/split_planes_distinct" if distinct else
                "out/warnings/split_planes").resolve()
    path.mkdir(parents=True, exist_ok=True)
    axes = {"C1": (0.98, -0.2, 0), "C2": (-0.2, 0.98, 0),
            "C3": (0, 0.98, -0.2), "C4": (0, -0.2, 0.98),
            "C5": (0.98, 0, -0.2), "GP1": (-0.2, 0, 0.98)}
    lines = probe.npd_axis_ins_text(ls_cycles=0, physical=True).splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] in axes:
            v = np.array(axes[words[0]], float)
            v /= np.linalg.norm(v)
            if distinct:
                indices = np.flatnonzero(v)
                w = np.zeros(3)
                w[indices[0]], w[indices[1]] = -v[indices[1]], v[indices[0]]
                m = 0.02 * np.eye(3) + 0.28 * np.outer(v, v) + 0.03 * np.outer(w, w)
            else:
                m = 0.05 * np.eye(3) + 0.25 * np.outer(v, v)
            lines[i] = " ".join(words[:6]) + " %.7f %.7f =" % (m[0, 0], m[1, 1])
            lines[i + 1] = " %.7f %.7f %.7f %.7f" % (m[2, 2], m[1, 2], m[0, 2], m[0, 1])
    (path / "t.ins").write_text("\n".join(lines) + "\n")
    (path / "t.hkl").write_text(probe.npd_axis_hkl_text())
    proc = shelxl.run(path, "t", flags=("-t1",), mem="2g")
    (path / "stdout.txt").write_text(proc.stdout)
    print("return code", proc.returncode)
    for line in (path / "t.lst").read_text(encoding="latin-1").splitlines():
        if "may be split" in line:
            print(line)


if __name__ == "__main__":
    main()
