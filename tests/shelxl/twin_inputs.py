"""Made-up HKLF 4 twins in many space groups for runs against shelxl (docs/findings/twin.md, 0.4.0 part).

The cell is made so that the lattice keeps its metric under the twin law (the law and the point group of the space group
generate a finite group of integer matrices, and the metric is averaged over it), the atoms are those of
`groups_synth.make`, and the data are k * sum_j x_j |F(L_j h)|^2 with Gaussian noise, where L_j are the laws of the
components.  The laws are written here again, from the manual's wording (the matrix is read in rows; component k has the
index M^(k-1) h; a negative n has the first |n|/2 and then the same with the sign changed), so that the inputs do not
depend on takanawa's own reading of TWIN.  Everything comes from the seed.
"""

from __future__ import annotations

import itertools
import random

import numpy as np
from cctbx import sgtbx, uctbx
from cctbx.array_family import flex

import fourier_synth
import groups_synth
from takanawa import fourier_data
from takanawa import twin as twin_module
from takanawa.shelx import build

# f' and f'' written in the .ins, so that both programs use the same values (the numbers are made up)
DISP = {"C": (0.0033, 0.0016, 0.5), "N": (0.0061, 0.0033, 0.8), "O": (0.0106, 0.0060, 1.1), "S": (0.3331, 0.5567, 9.0)}
LATT_CODE = fourier_synth.LATT


def component_laws(matrix, n):
    """The integer matrices L_j with which the index of component j is L_j h (the first is the identity)."""
    matrix = np.asarray(matrix).reshape(3, 3)
    if np.array_equal(matrix, np.rint(matrix)):
        matrix = matrix.astype(np.int64)
    ordinary = n if n > 0 else abs(n) // 2
    powers = [np.eye(3, dtype=np.int64)]
    for _ in range(1, ordinary):
        powers.append(powers[-1] @ matrix)
    return powers if n > 0 else powers + [-p for p in powers]


def reciprocal_operations(group):
    """The matrices P (h -> P h) of the point-group operations of a space group."""
    return [np.array(op.r().num(), dtype=np.int64).reshape(3, 3).T for op in group.smx()]


def generated_group(matrices, limit=400):
    """The closure under products of integer matrices, or None where it is beyond `limit` elements (an infinite group)."""
    found = {tuple(m.flat): m for m in matrices}
    todo = list(found.values())
    while todo:
        new = []
        for a in todo:
            for b in list(found.values()):
                for c in (a @ b, b @ a):
                    key = tuple(c.flat)
                    if key not in found:
                        if len(found) >= limit or np.abs(c).max() > 6:
                            return None
                        found[key] = c
                        new.append(c)
        todo = new
    return list(found.values())


def cell_for(cell, group, matrix, n):
    """`cell` with its metric averaged over the point group of `group` and the law, so that the law keeps the lattice.  None
    where the law and the group generate an infinite group (no such cell)."""
    laws = component_laws(matrix, n)
    elements = generated_group(reciprocal_operations(group) + laws + [-np.eye(3, dtype=np.int64)])
    if elements is None:
        return None
    unit_cell = uctbx.unit_cell(cell)
    m = unit_cell.reciprocal_metrical_matrix()      # g00 g11 g22 g01 g02 g12
    g_star = np.array([[m[0], m[3], m[4]], [m[3], m[1], m[5]], [m[4], m[5], m[2]]])
    average = sum(p.T @ g_star @ p for p in elements) / len(elements)
    direct = np.linalg.inv(average)
    a, b, c = (float(np.sqrt(direct[i, i])) for i in range(3))
    angles = [float(np.degrees(np.arccos(direct[j, k] / np.sqrt(direct[j, j] * direct[k, k]))))
              for j, k in ((1, 2), (0, 2), (0, 1))]
    return tuple(round(x, 3) for x in (a, b, c, *angles))


def anisotropic(text, seed, atoms_from=1):
    """`text` with the U of the atoms (all of them but the first `atoms_from` - 1) made anisotropic: three diagonal values of 0.02 to
    0.06 and three off-diagonal ones of up to 0.008 (positive definite), from the seed."""
    rng = random.Random(seed * 7 + 1)
    out = []
    for line in text.split("\n"):
        words = line.split()
        if (len(words) == 7 and words[0][0].isalpha() and words[1].isdigit() and words[0] not in ("TITL", "CELL", "ZERR", "LATT", "SYMM")
                and "." in words[2] and words[6] == "0.03"):
            u = [rng.uniform(0.02, 0.06) for _ in range(3)] + [rng.uniform(-0.008, 0.008) for _ in range(3)]
            # (U11 U22 U33 U23 U13 U12)
            line = "%s %s %s %s %s %s %.5f %.5f =\n  %.5f %.5f %.5f %.5f" % (
                words[0], words[1], words[2], words[3], words[4], words[5], u[0], u[1], u[2], u[3], u[4], u[5])
        out.append(line)
    return "\n".join(out)


def ins_for(cell, group, atoms, matrix, n, start, cycles, extra=()):
    """The .ins of a twin: TWIN, BASF (None: fixed) and the lines of `extra` (put before TWIN)."""
    text = fourier_synth.ins_text(cell, group, atoms, False, ls=cycles)
    text = text.replace("FMAP 2\nPLAN 20\n", "")
    for element, (f1, f2, mu) in DISP.items():
        text = text.replace("DISP $%s 0 0 0" % element, "DISP $%s %.4f %.4f %.1f" % (element, f1, f2, mu))
    twin = "TWIN " + " ".join("%g" % v for v in matrix) + (" %d" % n if n != 2 else "")
    lines = list(extra) + [twin]
    if start:
        lines.append("BASF " + " ".join("%.4f" % v for v in start))
    return text.replace("FVAR 1.0", "\n".join(lines) + "\nFVAR 1.0")


def hkl_for(ins, matrix, n, fractions, seed, d_min=1.0, scale=3000.0, noise=True, anomalous=True, absent=False):
    """The HKLF 4 text: `fractions` are the fractions of all the components (the first included; they sum to 1)."""
    laws = component_laws(matrix, n)
    assert len(laws) == len(fractions)
    xs = build.build(ins).xray_structure
    indices = list(xs.build_miller_set(anomalous_flag=anomalous and not xs.space_group().is_centric(), d_min=d_min).indices())
    h = np.array(indices, dtype=np.int64).reshape(-1, 3)
    mixed = np.zeros(len(h))
    group = xs.space_group()
    for fraction, law in zip(fractions, laws):
        # (the index of a component is the nearest integer to the product, and an index that the symmetry extinguishes, tested
        # before it is rounded, has F = 0: shelxl's rules for a matrix with numbers that are not integers; the direct sum
        # has the centring factor of an index that the lattice extinguishes, not 0)
        rounded, exact = twin_module.component_indices(h, law)
        indices = [tuple(int(v) for v in row) for row in rounded]
        factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
        present = ~twin_module.absent_real(group, exact)
        mixed += fraction * np.abs(np.asarray(factors)) ** 2 * present
    mixed *= scale / mixed.max()
    rng = random.Random(seed)
    lines = []
    for row, value in zip(h, mixed):
        sigma = .03 * abs(value) + 2
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*row, value + (rng.gauss(0, sigma) if noise else 0.0), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return "\n".join(lines) + "\n"


def make(symbol, seed, matrix, n=2, fractions=None, start=None, cycles=40, d_min=1.0, extra=(), cell=None, fixed=False,
         noise=True, aniso=False, modify=None, omit_atom=None):
    """(ins, hkl, info) of a twin of the structure of `seed` in `symbol`.  `fractions`: the fractions of the components
    (default: the first 0.5, the others share the rest unequally); `start`: the starting BASF (default: the true values
    changed a little; None with `fixed` for no BASF).  `info` has the cell and the fractions."""
    cell0, group, atoms = groups_synth.make(symbol, seed, special=False)
    atoms[0] = ("S", atoms[0][1], atoms[0][2])
    cell = cell if cell is not None else cell_for(cell0, group, matrix, n)
    if cell is None:
        raise ValueError("the law and the group generate no finite group")
    count = abs(n)
    if fractions is None:
        rest = [1.0 + 0.7 * k for k in range(count - 1)]
        fractions = [0.5] + [0.5 * r / sum(rest) for r in rest]
    if start is None and not fixed:
        start = [round(f * 0.7 + 0.04, 4) for f in fractions[1:]]
    ins = ins_for(cell, group, atoms, matrix, n, None if fixed else start, cycles, extra)
    if aniso:
        ins = anisotropic(ins, seed)
    if modify is not None:
        ins = modify(ins)       # (what the model has and the data are made from: the occupancies, for instance)
    hkl = hkl_for(ins, matrix, n, fractions, seed, d_min=d_min, noise=noise)
    if omit_atom is not None:
        # the model lacks an atom that the data have (the difference map has a strong peak where it was)
        lines = ins.split("\n")
        names = [l.split()[0] for l in lines if len(l.split()) >= 7 and l.split()[0][0].isalpha() and l.split()[1].isdigit() and "." in l.split()[2]]
        target = names[omit_atom]
        ins = "\n".join(l for l in lines if not (l.split() and l.split()[0] == target))
    return ins, hkl, {"cell": cell, "fractions": list(fractions), "symbol": symbol}


def component_overlap(ins, hkl, matrix, n):
    """The share of the reflections whose component indices are not equivalent to the reflection's own in the Laue group
    (the reflections on which the law changes anything) and the share where some component index is a systematic absence."""
    model = build.build(ins)
    xs = model.xray_structure
    group = xs.space_group()
    laue = [np.array(op.r().num(), dtype=np.int64).reshape(3, 3).T for op in group.smx()]
    laue += [-m for m in laue]
    laws = component_laws(matrix, n)
    rows = [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    different = 0
    absent = 0
    for row in rows:
        h = np.array(row)
        own = {tuple(p @ h) for p in laue}
        if any(tuple(law @ h) not in own for law in laws[1:]):
            different += 1
        if any(group.is_sys_absent(tuple(int(v) for v in law @ h)) for law in laws[1:]):
            absent += 1
    return different / len(rows), absent / len(rows), len(rows)
