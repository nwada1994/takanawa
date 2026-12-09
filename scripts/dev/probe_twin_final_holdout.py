"""Run the four preregistered final synthetic holdouts once."""
from pathlib import Path
import random
import sys

import numpy as np
from cctbx import xray
from probe_twin_synth import case
from takanawa import fourier_data
from takanawa.dev import compare
from takanawa.shelx import build

CASES = {
    149: (2, False, (.7, .3)),
    151: (3, False, (.55, .18, .27)),
    157: (-4, False, (.4, .25, .2, .15)),
    163: (3, True, (.55, .18, .27)),
}


def main(seed):
    n, extinction, fractions = CASES[seed]
    ins, hkl = case(seed, .3, cycles=100)
    lines = ins.splitlines()
    for i, line in enumerate(lines):
        if line.startswith('CELL '):
            words = line.split()
            words[3] = words[2]
            if n == 3:
                words[7] = '60.0'
            lines[i] = ' '.join(words)
    ins = '\n'.join(lines) + '\n'
    if n == 3:
        ins = ins.replace('LATT -1', 'LATT 1')
        ins = '\n'.join(line for line in ins.split('\n') if not line.startswith('SYMM '))
        matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
        basf = '0.15 0.2'
    else:
        matrix = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
        basf = '0.15 0.15 0.15' if n == -4 else '0.2'
    text = ' '.join(str(int(v)) for v in matrix.flat)
    ins = ins.replace('TWIN\nBASF 0.2', f'TWIN {text} {n}\nBASF {basf}')
    if extinction:
        ins = ins.replace('TWIN ', 'EXTI 0.005\nTWIN ')
    model = build.build(ins)
    xs = model.xray_structure
    indices = [tuple(int(line[i:i + 4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    unit = np.eye(3, dtype=int)
    laws = [unit, matrix, matrix @ matrix] if n == 3 else [unit, matrix]
    if n == -4:
        laws += [-unit, -matrix]
    intensity = np.zeros(len(indices))
    for fraction, law in zip(fractions, laws):
        factors, _ = fourier_data.structure_factors(
            [tuple(law @ h) for h in indices], xs.crystal_symmetry(), xs)
        intensity += fraction * np.abs(np.asarray(factors)) ** 2
    if extinction:
        exti = xray.shelx_extinction_correction(xs.unit_cell(), model.wavelength, .01)
        intensity = np.asarray([value * exti.compute(h, value, False)[0]
                                for h, value in zip(indices, intensity)])
    intensity *= 3000 / max(intensity)
    rng = random.Random(seed)
    rows = []
    for h, value in zip(indices, intensity):
        sigma = .03 * abs(value) + 2
        rows.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    rows.append('   0   0   0    0.00    0.00')
    result = compare.compare(ins, '\n'.join(rows) + '\n',
                             Path('out/twin/final-holdout') / str(seed), mem='2g')
    print(compare.format_comparison(result), flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
