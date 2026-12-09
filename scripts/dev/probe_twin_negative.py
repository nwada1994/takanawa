"""Adjustment input for a four-component twin including Friedel opposites."""

from pathlib import Path
import random

import numpy as np
from probe_twin_synth import case
from takanawa import fourier_data
from takanawa.dev import compare
from takanawa.shelx import build


def make_input():
    ins, hkl = case(79, .3, cycles=60)
    ins = ins.replace('6.308 8.146 6.466', '6.308 6.308 6.466')
    ins = ins.replace('TWIN\nBASF 0.2',
                      'TWIN 0 1 0 1 0 0 0 0 -1 -4\nBASF 0.15 0.15 0.15')
    xs = build.build(ins).xray_structure
    indices = [tuple(int(line[i:i+4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    matrix = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    unit = np.eye(3, dtype=int)
    intensity = np.zeros(len(indices))
    for fraction, law in ((.4, unit), (.25, matrix), (.2, -unit), (.15, -matrix)):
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
    ins, hkl = make_input()
    result = compare.compare(ins, hkl, Path('out/twin/negative-compare'),
                             mem='2g', experimental_twin=True)
    print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main()
