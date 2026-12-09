"""Synthetic AFIX comparisons with independent noisy observations."""
from __future__ import annotations

import math
import random
import sys
from pathlib import Path

from cctbx import sgtbx, uctbx
from smtbx.refinement.constraints.rigid import idealised_fragment

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eadp_synth as synth


def case(m, n, symbol, seed, distortion, cycles=60, d=None):
    rng = random.Random(seed)
    cell = (18, 20, 22, 90, 101, 90)
    sg = sgtbx.space_group_info(symbol).group()
    uc = uctbx.unit_cell(cell)
    length = d or (1.42 if m in (5, 10) else 1.39)
    if m in (5, 6):
        radius = length / (2 * math.sin(math.pi / m))
        points = [(7 + radius * math.cos(2 * math.pi * i / m),
                   8 + radius * math.sin(2 * math.pi * i / m), 10) for i in range(m)]
    else:
        fragment = idealised_fragment()
        shape = fragment.generate_fragment(
            {10: 'Cp*', 11: 'Naphthalene'}[m],
            (length, length * 1.063) if m == 10 else (length,))
        points = [(7 + p.x, 8 + p.y, 10) for p in shape]
    count = len(points)
    extra = [(2.1, 3.4, 4.8), (12.2, 15.7, 14.8), (6.1, 14.4, 5.3),
             (13.6, 5.9, 16.2), (3.6, 12.3, 17.9)]
    ideal = [uc.fractionalize(x) for x in points + extra]
    perturbed = [uc.fractionalize(tuple(x + rng.uniform(-distortion, distortion) for x in p))
                 for p in points] + ideal[count:]
    header = synth.header(cell, sg, ['C'], ls=cycles, units={'C': len(ideal) * len(sg.all_ops())})

    def atom(k, xyz):
        return synth.atom_line('C%d' % (k + 1), 1, xyz, iso=.04)

    plain = '\n'.join(header + [atom(k, xyz) for k, xyz in enumerate(ideal)] + ['HKLF 4', 'END', ''])
    afix = 'AFIX %d%s' % (10 * m + n, '' if d is None else ' %.4f' % d)
    text = '\n'.join(header + [afix] + [atom(k, xyz) for k, xyz in enumerate(perturbed[:count])]
                     + ['AFIX 0'] + [atom(k, xyz) for k, xyz in enumerate(perturbed[count:], count)]
                     + ['HKLF 4', 'END', ''])
    return text, synth.hkl(plain, d_min=1.0, seed=seed)
