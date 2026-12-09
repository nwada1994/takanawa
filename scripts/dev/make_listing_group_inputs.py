"""The inputs of the shelxl runs of the step L-6c fixes (docs/findings/listing-atoms.md, section 8): written to a directory, one
subdirectory for each input, with the .ins and the .hkl.  shelxl is not run here (`takanawa.dev.shelxl.run` runs it).

  more/       COD 1573263 (the saved listing-survey input) with its atoms moved by a random 0.001 of a cell edge and
              MORE %MORE%, L.S. 2: run with MORE 3, 0, -2 and 2.5, the rows that each MORE writes in the two cycles are
              found by laying the tables over the MORE 3 one (probe_listing_atoms_rules.py --pairs)
  groups/     a made-up P2(1)/c structure with AFIX 6 and AFIX 9 groups (m = 0) of four carbons with their own U, a
              hydroxyl group AFIX 7 and one AFIX 8 (m = 0), whose H atoms have their own U; the data are those of the true
              structure, the start has the groups turned and sized wrongly (MORE 3, L.S. 3)
  riding/     the methyl group of tests/shelxl/probe.py with its C-H distance refined (AFIX 138), H atoms at 0.96 A
              (MORE 3, L.S. 2)

usage: make_listing_group_inputs.py OUTDIR
"""
import io
import math
import random
import re
import sys
from pathlib import Path

import numpy as np
from cctbx import crystal, uctbx, xray

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "shelxl"))
import probe  # noqa: E402

CELL = (10.0, 11.0, 12.0, 90.0, 100.0, 90.0)
uc = uctbx.unit_cell(CELL)
MAIN = Path(str(Path.home()) + "/claude/takanawa")


def rot(axis, angle):
    axis = np.asarray(axis, float)
    axis = axis / np.linalg.norm(axis)
    a = math.radians(angle)
    c, s = math.cos(a), math.sin(a)
    x, y, z = axis
    return np.array([[c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
                     [y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s],
                     [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])


def frac(cart):
    return tuple(uc.fractionalize(tuple(cart)))


def cart(f):
    return np.array(uc.orthogonalize(tuple(f)))


# true structure (Cartesian, A): a random placement with no contact below 2.3 A other than the bonds
def chain(start, direction, n):
    """n atoms of a bent chain (1.50 A, 112 degrees)."""
    direction = np.asarray(direction, float); direction /= np.linalg.norm(direction)
    side = np.cross(direction, [0.3, 0.2, 1.0]); side /= np.linalg.norm(side)
    pts = [np.asarray(start, float)]
    sign = 1.0
    for k in range(n - 1):
        step = 1.5 * (direction * math.cos(math.radians(34)) + sign * side * math.sin(math.radians(34)))
        pts.append(pts[-1] + step)
        sign = -sign
    return pts

def place(seed):
    rng = random.Random(seed)
    def r3(): return np.array([rng.uniform(0, 1), rng.uniform(0, 1), rng.uniform(0, 1)])
    def nrm():
        v = np.array([rng.gauss(0, 1) for _ in range(3)]); return v / np.linalg.norm(v)
    groupA = chain(cart(r3()), nrm(), 4)
    groupB = chain(cart(r3()), nrm(), 4)
    c7 = cart(r3()); d7 = nrm(); o1 = c7 + 1.43 * d7
    c8 = cart(r3()); d8 = nrm(); o2 = c8 + 1.43 * d8
    return groupA, groupB, c7, o1, c8, o2

def hydrogen(o, c, dist, angle_deg, torsion_deg):
    axis = (o - c) / np.linalg.norm(o - c)
    p = np.cross(axis, [0.3, 0.2, 1.0]); p /= np.linalg.norm(p)
    a = math.radians(180 - angle_deg)
    d = axis*math.cos(a) + p*math.sin(a)
    return o + dist * (rot(axis, torsion_deg) @ d)

def contacts_ok(groupA, groupB, c7, o1, h1, c8, o2, h2):
    sym = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21/c 1")
    pts = groupA + groupB + [c7, o1, h1, c8, o2, h2]
    xs = xray.structure(crystal_symmetry=sym)
    for k, p in enumerate(pts):
        xs.add_scatterer(xray.scatterer(label="A%d" % k, site=frac(p), u=0.03, scattering_type="C"))
    table = xs.pair_asu_table(distance_cutoff=2.3)
    pairs = set()
    for i, d in enumerate(table.table()):
        for j, ops in d.items():
            for op in ops:
                pairs.add((min(i, j), max(i, j)))
    intended = {(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7), (8, 9), (9, 10), (8, 10), (11, 12), (12, 13), (11, 13)}
    return pairs <= intended

def lines(groupA, groupB, c7, o1, h1, c8, o2, h2, ls, more):
    L = []
    L += ["TITL rigid groups", "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % CELL, "ZERR 4 0.001 0.001 0.001 0 0.01 0",
          "LATT 1", "SYMM -X,0.5+Y,0.5-Z", "SFAC C H O", "DISP $C 0.0033 0.0016 0", "DISP $H 0 0 0", "DISP $O 0.0106 0.0060 0",
          "UNIT 52 24 8", "L.S. %d" % ls, "WGHT 0.03 0.5", "MORE %d" % more, "FVAR 1.0"]
    def xyz(p): return "%.5f %.5f %.5f" % frac(p)
    L += ["AFIX 6"] + ["C%d 1 %s 11.0 0.04" % (k+1, xyz(p)) for k, p in enumerate(groupA)] + ["AFIX 0"]
    L += ["AFIX 9"] + ["C%d 1 %s 11.0 0.045" % (k+11, xyz(p)) for k, p in enumerate(groupB)] + ["AFIX 0"]
    L += ["C7 1 %s 11.0 0.030 0.034 0.032 0.002 0.004 0.001" % xyz(c7),
          "O1 3 %s 11.0 0.035 0.040 0.038 0.003 0.006 -0.002" % xyz(o1),
          "AFIX 7", "H1 2 %s 11.0 0.05" % xyz(h1), "AFIX 0",
          "C8 1 %s 11.0 0.032 0.033 0.031 0.001 0.005 0.002" % xyz(c8),
          "O2 3 %s 11.0 0.036 0.041 0.037 0.002 0.007 -0.001" % xyz(o2),
          "AFIX 8", "H2 2 %s 11.0 0.055" % xyz(h2), "AFIX 0", "HKLF 4", "END", ""]
    return "\n".join(L)



def write_groups(directory):
    """The groups input: the true structure for the data, the start turned and sized wrongly."""
    directory.mkdir(parents=True, exist_ok=True)
    for seed in range(1, 5000):
        groupA, groupB, c7, o1, c8, o2 = place(seed)
        h1 = hydrogen(o1, c7, 0.82, 109.5, 40.0)
        h2 = hydrogen(o2, c8, 0.82, 109.5, 70.0)
        if contacts_ok(groupA, groupB, c7, o1, h1, c8, o2, h2):
            break
    else:
        raise SystemExit("no placement")
    true_ins = lines(groupA, groupB, c7, o1, h1, c8, o2, h2, 2, 3)
    (directory / "true.ins").write_text(true_ins)
    (directory / "t.hkl").write_text(probe.hkl_text(true_ins, d_min=0.8, seed=3))
    cA = np.mean(groupA, axis=0)
    nA = np.cross(groupA[1] - groupA[0], groupA[2] - groupA[1])
    tA = [cA + rot(nA, 4.0) @ (p - cA) + np.array([0.02, -0.01, 0.015]) for p in groupA]
    cB = np.mean(groupB, axis=0)
    tB = [cB + 1.02 * (p - cB) + np.array([-0.015, 0.01, 0.0]) for p in groupB]
    th1 = hydrogen(o1, c7, 0.82, 109.5, 55.0)
    th2 = hydrogen(o2, c8, 0.84, 109.5, 80.0)
    (directory / "t.ins").write_text(lines(tA, tB, c7, o1, th1, c8, o2, th2, 3, 3))


def write_moved(directory):
    """COD 1573263 with its atoms moved: `base.ins` has MORE %MORE%, which the runs fill in."""
    directory.mkdir(parents=True, exist_ok=True)
    source = MAIN / "out" / "listing-survey" / "more3" / "shelxl"
    random.seed(5)
    out = []
    for line in (source / "t.ins").read_text().split("\n"):
        m = re.match(r"^(\w+)\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(11\.00000)(.*)$", line)
        if m and m.group(1)[0] not in "HQ":
            name, sf, x, y, z, sof, rest = m.groups()
            x, y, z = (float(v) + random.gauss(0, 0.0012) for v in (x, y, z))
            line = "%-5s %s %.6f %.6f %.6f %s%s" % (name, sf, x, y, z, sof, rest)
        out.append(line)
    (directory / "base.ins").write_text("\n".join(out).replace("MORE 3", "MORE %MORE%"))
    (directory / "t.hkl").write_bytes((source / "t.hkl").read_bytes())


def write_riding(directory):
    """The probe's methyl group with AFIX 138 and its H atoms at 0.96 A from C3."""
    directory.mkdir(parents=True, exist_ok=True)
    base = probe.ins_text(ls_cycles=2)
    c3 = np.array([float(v) for v in next(l for l in base.split("\n") if l.startswith("C3 ")).split()[2:5]])
    out = []
    for line in base.split("\n"):
        if re.match(r"H3[ABC] ", line):
            w = line.split()
            d = np.array(uc.orthogonalize(tuple(np.array([float(v) for v in w[2:5]]) - c3)))
            d *= 0.96 / np.linalg.norm(d)
            line = "%s 2 %.5f %.5f %.5f 11.0 -1.5" % (w[0], *(c3 + np.array(uc.fractionalize(tuple(d)))))
        out.append(line)
    true = "\n".join(out)
    (directory / "t.hkl").write_text(probe.hkl_text(true))
    (directory / "t.ins").write_text(true.replace("AFIX 137", "AFIX 138").replace("HKLF 4", "MORE 3\nHKLF 4"))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    write_moved(out / "more")
    write_groups(out / "groups")
    write_riding(out / "riding")
