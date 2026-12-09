"""Inspect SHELXL split positions for three orthogonal principal axes."""

from pathlib import Path
import sys

import numpy as np
from cctbx import adptbx, uctbx

sys.path.insert(0, "tests/shelxl")
import probe
from takanawa.dev import shelxl


def main():
    path = Path("out/warnings/split_axes").resolve()
    path.mkdir(parents=True, exist_ok=True)
    lines = probe.npd_axis_ins_text(ls_cycles=0, physical=True).splitlines()
    axes = {"C1": (0.3, 0.05, 0.02, 0, 0, 0),
            "C2": (0.05, 0.3, 0.02, 0, 0, 0),
            "C3": (0.05, 0.02, 0.3, 0, 0, 0),
            "C4": (0.175, 0.175, 0.02, 0, 0, 0.125),
            "C5": (0.175, 0.175, 0.02, 0, 0, -0.125),
            "GP1": (0.175, 0.02, 0.175, 0, -0.125, 0)}
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] in axes:
            u = axes[words[0]]
            lines[i] = " ".join(words[:6]) + " %.5f %.5f =" % u[:2]
            lines[i + 1] = " %.5f %.5f %.5f %.5f" % u[2:]
    (path / "t.ins").write_text("\n".join(lines) + "\n")
    (path / "t.hkl").write_text(probe.npd_axis_hkl_text())
    proc = shelxl.run(path, "t", flags=("-t1",), mem="2g")
    (path / "stdout.txt").write_text(proc.stdout)
    print("return code", proc.returncode)
    for line in (path / "t.lst").read_text(encoding="latin-1").splitlines():
        if "may be split" in line:
            print(line)

    # A monoclinic cell and unequal Cartesian components distinguish sign rules.
    path = Path("out/warnings/split_skew").resolve()
    path.mkdir(parents=True, exist_ok=True)
    cell = uctbx.unit_cell((10, 11, 12, 90, 100, 90))
    vectors = {"C1": (0.8, -0.4, 0.44), "C2": (-0.8, 0.5, 0.33),
               "C3": (0.2, -0.9, 0.38), "C4": (0.2, 0.3, -0.93),
               "C5": (-0.2, 0.9, -0.38), "GP1": (0.8, 0.4, -0.44)}
    lines = probe.npd_axis_ins_text(ls_cycles=0, physical=True).splitlines()
    lines[1] = "CELL 0.71073 10 11 12 90 100 90"
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] in vectors:
            v = np.array(vectors[words[0]], float)
            v /= np.linalg.norm(v)
            m = 0.05 * np.eye(3) + 0.25 * np.outer(v, v)
            cart = (m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2])
            cif = adptbx.u_star_as_u_cif(cell, adptbx.u_cart_as_u_star(cell, cart))
            lines[i] = " ".join(words[:6]) + " %.7f %.7f =" % cif[:2]
            lines[i + 1] = " %.7f %.7f %.7f %.7f" % (cif[2], cif[5], cif[4], cif[3])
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
