"""Adjustment input for a metric-preserving three-component twin."""

from pathlib import Path
import random
import sys

import numpy as np
from probe_twin_synth import case
from takanawa import fourier_data
from takanawa.dev import compare
from takanawa.shelx import build


def make_input(variant='plain'):
    ins, hkl = case(79, .3, cycles=60)
    ins = ins.replace('6.308 8.146 6.466 90.0 90.0 90.0',
                      '6.308 6.308 6.466 90.0 90.0 60.0')
    ins = ins.replace('LATT -1', 'LATT 1')
    ins = '\n'.join(line for line in ins.split('\n') if not line.startswith('SYMM '))
    ins = ins.replace('TWIN\nBASF 0.2', 'TWIN 0 -1 0 1 -1 0 0 0 1 3\nBASF 0.15 0.2')
    if variant == 'sump':
        ins = ins.replace('TWIN ', 'SUMP 0.45 0.1 1 2 1 3\nTWIN ')
    elif variant == 'dfix':
        ins = ins.replace('TWIN ', 'DFIX 2.9 0.02 S1 O2\nTWIN ')
    elif variant == 'fixed':
        ins = ins.replace('BASF 0.15 0.2\n', '')
    elif variant != 'plain':
        raise ValueError(variant)
    xs = build.build(ins).xray_structure
    indices = [tuple(int(line[i:i+4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    intensity = np.zeros(len(indices))
    for fraction, law in ((.55, np.eye(3, dtype=int)), (.18, matrix), (.27, matrix @ matrix)):
        factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices],
                                                     xs.crystal_symmetry(), xs)
        intensity += fraction * np.abs(np.asarray(factors)) ** 2
    intensity *= 3000 / max(intensity)
    rng = random.Random(79)
    lines = []
    for h, value in zip(indices, intensity):
        sigma = .03 * abs(value) + 2
        lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append('   0   0   0    0.00    0.00')
    return ins, '\n'.join(lines) + '\n'


def main():
    variant = sys.argv[1] if len(sys.argv) > 1 else 'plain'
    ins, hkl = make_input(variant)
    result = compare.compare(ins, hkl, Path('out/twin/three-compare') / variant,
                             mem='2g', experimental_twin=True)
    print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main()
