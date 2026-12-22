"""Synthetic structures for the single-precision study (scripts/dev/probe_fp32.py): random atoms in P1 and data made from
them with noise, so that the size and the conditioning of the normal matrix can be chosen.

    big<atoms>          the atoms of a cell of 17 A^3 each, anisotropic: 555 atoms are about 5000 parameters
    pair<d>             15 anisotropic atoms, two of them (the same element) d Angstrom apart, both refined
    occ<d_min>          a bromine atom of free occupancy and an isotropic U among 10 light ones, the data up to d_min
    pairocc<d>          both: the pair of atoms d apart and the data cut at 1.2 A (ill-conditioned in the occupancy too)
    shell<w>            a bromine atom of free occupancy and an isotropic U with three light atoms, the data only from a shell of
                        w Angstrom in d (1.6 A and up): the occupancy, U and the scale factor become correlated as w goes to 0

Nothing here is a real structure: the atoms are random, the data are |Fc|^2 of them plus noise (3% and a floor).
"""

from __future__ import annotations

import math
import random

import numpy as np


def _cell(volume, angle=100.0):
    a = (volume / math.sin(math.radians(angle))) ** (1 / 3)
    return (a, a * 1.07, a * 0.95, 90.0, angle, 90.0)


def _orthogonalise(cell):
    from cctbx import uctbx
    return uctbx.unit_cell(cell)


def _atoms(n, cell, seed, elements=("C", "N", "O"), weights=(0.7, 0.15, 0.15), min_distance=1.35, aniso=True):
    """[(element, (x, y, z), u)] with distances of at least `min_distance` A between any two (periodic)."""
    rng = random.Random(seed)
    uc = _orthogonalise(cell)
    ortho = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
    sites = []
    out = []
    while len(out) < n:
        site = np.array([rng.random(), rng.random(), rng.random()])
        if sites:
            diff = np.array(sites) - site
            diff -= np.round(diff)
            if np.min(np.linalg.norm(diff @ ortho.T, axis=1)) < min_distance:
                continue
        sites.append(site)
        element = rng.choices(elements, weights)[0]
        if aniso:
            u = [rng.uniform(0.025, 0.06) for _ in range(3)] + [rng.uniform(-0.008, 0.008) for _ in range(3)]
        else:
            u = rng.uniform(0.025, 0.05)
        out.append((element, tuple(site), u))
    return out


def _ins(title, cell, atoms, cycles=10, free=None, extra=(), osf=1.0):
    """The .ins: atoms as (element, site, u, sof) with u a 6-list (U11 U22 U33 U23 U13 U12) or a number."""
    elements = []
    for atom in atoms:
        if atom[0] not in elements:
            elements.append(atom[0])
    counts = {e: sum(1 for a in atoms if a[0] == e) for e in elements}
    lines = ["TITL " + title, "CELL 0.71073 %.4f %.4f %.4f %.3f %.3f %.3f" % cell, "ZERR 1 0 0 0 0 0 0", "LATT -1" if False else "LATT 1",
             "SFAC " + " ".join(elements), "UNIT " + " ".join(str(counts[e] * 1) for e in elements), "MERG 2", *extra,
             "L.S. %d" % cycles, "WGHT 0.05 0.0",
             "FVAR %.6f" % osf + ("" if free is None else " " + " ".join("%.4f" % v for v in free))]
    count = {}
    for atom in atoms:
        element, site, u = atom[:3]
        sof = atom[3] if len(atom) > 3 else "11.0"
        count[element] = count.get(element, 0) + 1
        label = "%s%d" % (element, count[element])
        sfac = elements.index(element) + 1
        if isinstance(u, (list, tuple)):
            lines.append("%-6s %d %.6f %.6f %.6f %s %.5f %.5f =" % (label, sfac, *site, sof, u[0], u[1]))
            lines.append("      %.5f %.5f %.5f %.5f" % (u[2], u[3], u[4], u[5]))
        else:
            lines.append("%-6s %d %.6f %.6f %.6f %s %.5f" % (label, sfac, *site, sof, u))
    lines += ["HKLF 4", "END"]
    return "\n".join(lines) + "\n"


def _hkl(ins_text, d_min, seed, relative=0.03, floor=2.0, scale=3000.0, d_max=None):
    from cctbx.array_family import flex
    from takanawa.shelx import build
    xs = build.build(ins_text).xray_structure
    from cctbx import miller
    indices = xs.build_miller_set(anomalous_flag=True, d_min=d_min).indices()
    if d_max is not None:
        unit_cell = xs.unit_cell()
        indices = flex.miller_index([h for h in indices if unit_cell.d(h) <= d_max])
    f = miller.set(xs.crystal_symmetry(), indices, anomalous_flag=True).structure_factors_from_scatterers(
        xs, algorithm="direct").f_calc().norm().data()
    k = scale / max(f)
    rng = random.Random(seed + 1)
    lines = []
    for h, value in zip(indices, f):
        value *= k
        sigma = relative * abs(value) + floor
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return "\n".join(lines) + "\n", math.sqrt(k)


def _disturbed(atoms, rng, amount=0.012):
    """The starting model: every site moved by about `amount` (fractional units of 1 / 10 cell) and every U scaled."""
    out = []
    for atom in atoms:
        element, site, u = atom[:3]
        site = tuple(s + rng.gauss(0, amount * 0.1) for s in site)
        if isinstance(u, (list, tuple)):
            u = [v * rng.uniform(0.9, 1.1) for v in u]
        else:
            u = u * rng.uniform(0.9, 1.1)
        out.append((element, site, u) + tuple(atom[3:]))
    return out


def build(spec):
    """(.ins text, .hkl text) of a synthetic case."""
    seed = 7
    rng = random.Random(seed)
    if spec.startswith("big"):
        n = int(spec[3:])
        cell = _cell(17.0 * n)
        atoms = _atoms(n, cell, seed)
        truth = _ins("synthetic big", cell, atoms)
        hkl, osf = _hkl(truth, 0.85, seed)
        return _ins("synthetic big", cell, _disturbed(atoms, rng), osf=osf), hkl
    if spec.startswith("pairocc"):
        delta, d_min = float(spec[7:]), 1.2
        return _pair(delta, d_min, seed, rng, free_occ=True)
    if spec.startswith("pair"):
        return _pair(float(spec[4:]), 0.8, seed, rng, free_occ=False)
    if spec.startswith("shell"):
        width = float(spec[5:])
        cell = _cell(5000.0)
        light = _atoms(3, cell, seed, aniso=False, min_distance=1.45)
        rng2 = random.Random(seed + 5)
        uc = _orthogonalise(cell)
        while True:
            site = (rng2.random(), rng2.random(), rng2.random())
            if min(uc.distance(site, a[1]) for a in light) > 2.0:
                break
        truth = [("BR", site, 0.04, "21.0")] + light
        d_lo = 1.6
        hkl, osf = _hkl(_ins("synthetic shell", cell, truth, free=[0.85]), d_lo, seed, d_max=d_lo + width)
        return _ins("synthetic shell", cell, [truth[0]] + _disturbed(light, rng), free=[0.85], osf=osf), hkl
    if spec.startswith("occ"):
        d_min = float(spec[3:])
        cell = _cell(1100.0)
        light = _atoms(10, cell, seed, aniso=False, min_distance=1.45)
        rng2 = random.Random(seed + 5)
        while True:                          # the bromine atom where it is at least 2 A from the others
            site = (rng2.random(), rng2.random(), rng2.random())
            uc = _orthogonalise(cell)
            if min(uc.distance(site, a[1]) for a in light) > 2.0:
                break
        truth = [("BR", site, 0.04, "21.0")] + light
        ins_true = _ins("synthetic occupancy", cell, truth, free=[0.85])
        hkl, osf = _hkl(ins_true, d_min, seed)
        return _ins("synthetic occupancy", cell, [truth[0]] + _disturbed(light, rng), free=[0.85], osf=osf), hkl
    raise ValueError(spec)


def _pair(delta, d_min, seed, rng, free_occ):
    cell = _cell(900.0)
    atoms = _atoms(14, cell, seed, min_distance=1.45)
    element, site, u = atoms[0]
    uc = _orthogonalise(cell)
    ortho = np.array(uc.orthogonalization_matrix()).reshape(3, 3)
    direction = np.array([0.6, 0.64, 0.48])
    shift = np.linalg.solve(ortho, direction / np.linalg.norm(direction) * delta)
    twin = (element, tuple(np.array(site) + shift), list(u))
    atoms = atoms + [twin]
    extra = []
    free = None
    if free_occ:
        atoms[0] = atoms[0] + ("21.0",)
        free = [0.9]
    truth = _ins("synthetic pair", cell, atoms, free=free)
    hkl, osf = _hkl(truth, d_min, seed)
    # the starting model: the true one with the pair a little moved
    # (the pair itself is not moved: its distance is what the conditioning is made of; the other atoms are)
    start = [atoms[0]] + _disturbed(atoms[1:-1], rng) + [twin]
    return _ins("synthetic pair", cell, start, free=free, osf=osf), hkl
