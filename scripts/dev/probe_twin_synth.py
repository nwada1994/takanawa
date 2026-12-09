"""Reproducible anomalous inversion-twin inputs for development comparisons."""

import random
import sys
from pathlib import Path

from cctbx import miller
from cctbx.array_family import flex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tests/shelxl'))
import groups_synth
import fourier_synth
from takanawa.shelx import build


def case(seed, fraction, cycles=40, symbol="P 21 21 21"):
    cell, sg, atoms = groups_synth.make(symbol, seed, special=False)
    atoms[0] = ('S', atoms[0][1], atoms[0][2])
    ins = fourier_synth.ins_text(cell, sg, atoms, False, ls=cycles)
    ins = ins.replace('DISP $S 0 0 0', 'DISP $S 0.3 0.8 0')
    ins = ins.replace('FMAP 2\nPLAN 20\n', '')
    xs = build.build(ins).xray_structure
    indices = xs.build_miller_set(anomalous_flag=True, d_min=1.0).indices()
    both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
    ms = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True)
    fc = ms.structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data()
    n = len(indices)
    intensities = [(1 - fraction) * fc[i] + fraction * fc[n + i] for i in range(n)]
    scale = 3000.0 / max(intensities)
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, intensities):
        value *= scale
        sigma = .03 * abs(value) + 2
        lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append('   0   0   0    0.00    0.00')
    ins = ins.replace('FVAR 1.0', 'TWIN\nBASF 0.2\nFVAR 1.0')
    return ins, '\n'.join(lines) + '\n'
