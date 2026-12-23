"""Made-up polar structures with heavy atoms, for the comparisons of the rows that fix the origin with shelxl (step R-4,
docs/findings/origin-rows.md): the su of the heavy atoms along a polar direction are the ones that the row decides.

`case(symbol, seed, ...)` is a structure in a polar space group (the rhombohedral axes of R3, the mirrors of P3m1, ...): a few
Br atoms and light atoms at random positions, an atom on a special position when the group has one, and the data of that
model with the noise of `relative` of Fo^2 plus `floor` counts.  `ring_case` is a P2_1 structure with an AFIX 66 phenyl group.
`twin_case` is an inversion twin with anomalous scattering of Br.  Everything comes from the seed; nothing of any deposited
structure is used."""

from __future__ import annotations

import math
import random
from pathlib import Path

from cctbx import miller, sgtbx, uctbx
from cctbx.array_family import flex

import fourier_synth
import groups_synth
from takanawa.shelx import build

# f', f'' of Mo K-alpha (the values shelxl gives for the elements; scripts/dev/eadp_synth.py)
DISP = {"C": (0.0033, 0.0016), "N": (0.0061, 0.0033), "O": (0.0106, 0.0060), "S": (0.1246, 0.1234),
        "Br": (-0.2901, 2.4595)}


def with_disp(ins):
    lines = []
    for line in ins.split("\n"):
        words = line.split()
        if words[:1] == ["DISP"] and words[1].lstrip("$") in DISP:
            line = "DISP %s %.4f %.4f 0" % (words[1], *DISP[words[1].lstrip("$")])
        lines.append(line)
    return "\n".join(lines)


def converged(ins, hkl, directory, name="pre", mem="2g"):
    """SHELXL's own converged structure (its .res) of the model of `ins`, to start both programs from.  The data are those of a
    model with noise, so the refined structure is a little off the model's; the origin along a polar direction is then fixed
    by the row of each program, and the two final structures differ in a common translation of the order of the shifts of the
    first cycle.  From SHELXL's converged structure the shifts are 0, as in the comparisons with the deposited structures
    (tests/shelxl/test_cod.py), and the coordinates are compared at the precision of their su."""
    from takanawa.dev import shelxl
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    (d / (name + ".ins")).write_text(ins, encoding="latin-1")
    (d / (name + ".hkl")).write_text(hkl, encoding="latin-1")
    shelxl.run_finished(d, name, flags=("-t1",), mem=mem)
    return (d / (name + ".res")).read_text(encoding="latin-1")


def hkl_of(ins, d_min, seed, relative=0.03, floor=2.0):
    """Fo^2 of the model of `ins` with sigma = relative Fo^2 + floor and noise of that size, the largest 3000."""
    xs = build.build(ins).xray_structure
    i = xs.structure_factors(d_min=d_min, algorithm="direct").f_calc().as_intensity_array()
    k = 3000.0 / flex.max(i.data())
    rng = random.Random(seed)
    lines = []
    for h, v in zip(i.indices(), i.data()):
        value = v * k
        sigma = relative * abs(value) + floor
        lines.append("%4d%4d%4d%8.2f%8.2f%4d" % (*h, value + rng.gauss(0, sigma), sigma, 1))
    lines.append("   0   0   0    0.00    0.00   0")
    return "\n".join(lines) + "\n"


def crowded(ins, cutoff=1.2):
    """True when two atoms of the model are closer than `cutoff` (A), a symmetry equivalent too."""
    table = build.build(ins).xray_structure.pair_asu_table(distance_cutoff=cutoff).table()
    return any(len(pairs) for pairs in table)


def make(symbol, seed, special, scale=0.75, n_general=7):
    """(cell, space group, atoms) of groups_synth.make with the cell scaled (the su in fractions are larger in a smaller cell), only
    `n_general` of its seven general atoms, and the seed changed until no two atoms are closer than 1.2 A."""
    for attempt in range(300):
        cell, sg, atoms = groups_synth.make(symbol, seed + 1000 * attempt, special)
        atoms = atoms[:n_general] + atoms[7:]
        cell = tuple(round(c * scale, 4) if i < 3 else c for i, c in enumerate(cell))
        if not crowded(fourier_synth.ins_text(cell, sg, atoms, False, ls=0)):
            return cell, sg, atoms
    raise RuntimeError("no structure without close atoms for " + symbol)


def case(symbol, seed=1, heavy=2, ls=10, d_min=0.85, relative=0.04, floor=4.0, n_general=7, scale=0.75):
    """(.ins, .hkl) of a made-up structure in the polar space group `symbol`, refined for `ls` cycles from the true model.

    heavy: the number of Br among the `n_general` atoms at random positions (the atom on a special position is Br too)."""
    cell, sg, atoms = make(symbol, seed, True, scale, n_general)
    atoms = [("Br" if k < heavy or k >= n_general else a[0], a[1], a[2]) for k, a in enumerate(atoms)]
    ins = with_disp(fourier_synth.ins_text(cell, sg, atoms, False, ls=ls).replace("FMAP 2\nPLAN 20\n", ""))
    return ins, hkl_of(ins, d_min, seed, relative, floor)


def ring_case(seed=1, ls=10, d_min=0.85, relative=0.04, floor=4.0):
    """(.ins, .hkl) of P2_1 (the axis along b): two Br atoms, five light atoms and a phenyl ring of six C refined as the
    rigid group AFIX 66 (its origin, three rotations and the size are parameters of its own)."""
    cell, sg, atoms = make("P 1 21 1", seed, False)
    atoms = [("Br" if k < 2 else a[0], a[1], a[2]) for k, a in enumerate(atoms)][:7]
    ins = fourier_synth.ins_text(cell, sg, atoms, False, ls=ls).replace("FMAP 2\nPLAN 20\n", "")
    rng = random.Random(seed)
    centre = [rng.random() for _ in range(3)]
    uc = uctbx.unit_cell(cell)
    ring = ["AFIX 66"]
    for i in range(6):
        angle = math.pi / 3 * i
        site = uc.fractionalize(tuple(a + b for a, b in zip(uc.orthogonalize(centre),
                                                            (1.45 * math.cos(angle), 1.45 * math.sin(angle), 0.0))))
        ring.append("C%d 1 %.5f %.5f %.5f 11.0 0.03" % (11 + i, *site))
    ring.append("AFIX 0")
    ins = with_disp(ins.replace("HKLF 4", "\n".join(ring) + "\nHKLF 4"))
    return ins, hkl_of(ins, d_min, seed, relative, floor)


def twin_case(symbol="P 1 21 1", seed=1, fraction=0.35, heavy=1, ls=40, d_min=0.9, relative=0.03, floor=2.0):
    """(.ins, .hkl) of an inversion twin of the polar space group `symbol`: `heavy` Br atoms, light atoms, the intensities
    (1 - fraction) |F(h)|^2 + fraction |F(-h)|^2 with the anomalous scattering of Br, TWIN and BASF 0.2 to refine."""
    cell, sg, atoms = make(symbol, seed, False)
    atoms = [("Br" if k < heavy else a[0], a[1], a[2]) for k, a in enumerate(atoms)]
    ins = with_disp(fourier_synth.ins_text(cell, sg, atoms, False, ls=ls).replace("FMAP 2\nPLAN 20\n", ""))
    xs = build.build(ins).xray_structure
    indices = xs.build_miller_set(anomalous_flag=True, d_min=d_min).indices()
    both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
    ms = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True)
    fc = ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().norm().data()
    n = len(indices)
    intensities = [(1 - fraction) * fc[i] + fraction * fc[n + i] for i in range(n)]
    scale = 3000.0 / max(intensities)
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, intensities):
        value *= scale
        sigma = relative * abs(value) + floor
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return ins.replace("FVAR 1.0", "TWIN\nBASF 0.2\nFVAR 1.0"), "\n".join(lines) + "\n"


# ---- what a comparison may differ in -----------------------------------------------------------------------------------

def excess(row):
    """The difference of a row in units of its tolerance (of the last printed digit for 'n digits')."""
    if row.tolerance.endswith("digits"):
        return abs(row.shelxl - row.takanawa) * 10 ** int(row.tolerance.split()[0])
    try:
        return abs(row.shelxl - row.takanawa) / float(row.tolerance.split()[0])
    except (TypeError, ValueError):
        return float("inf")


def unexpected(result, known):
    """(the rows outside the criteria that `known` does not allow, the entries of `known` that matched no row).  `known` is a list
    of (pattern of the item, reason, limit in units of the tolerance): the difference may be up to `limit` times the tolerance."""
    import re
    rows, used = [], set()
    for row in result.failures:
        match = next((k for k in known if re.search(k[0], row.item)), None)
        if match is None or excess(row) > match[2] + 1e-9:
            rows.append((row.item, row.shelxl, row.takanawa, row.tolerance))
        else:
            used.add(match[0])
    return rows, [k for k in known if k[0] not in used]
