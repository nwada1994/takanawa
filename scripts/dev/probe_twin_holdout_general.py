"""Run the preregistered general-twin holdouts without using them for tuning."""

from pathlib import Path
import random
import sys

import numpy as np
from probe_twin_synth import case
from takanawa import fourier_data
from takanawa.dev import cifref, compare, shelxl
from takanawa.shelx import build


def synthetic(seed):
    matrix = (np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]]) if seed == 113
              else np.diag([1, -1, -1]))
    ins, hkl = case(seed, .3, cycles=60)
    if seed == 113:
        lines = ins.splitlines()
        for i, line in enumerate(lines):
            if line.startswith('CELL '):
                words = line.split()
                words[3] = words[2]
                lines[i] = ' '.join(words)
        ins = '\n'.join(lines) + '\n'
    text = ' '.join(str(int(v)) for v in matrix.flat)
    ins = ins.replace('TWIN\nBASF 0.2', 'TWIN ' + text + ' 2\nBASF 0.2')
    xs = build.build(ins).xray_structure
    indices = [tuple(int(line[i:i+4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
    factors, _ = fourier_data.structure_factors(indices, xs.crystal_symmetry(), xs)
    twins, _ = fourier_data.structure_factors([tuple(matrix @ h) for h in indices], xs.crystal_symmetry(), xs)
    intensity = .7 * np.abs(np.asarray(factors)) ** 2 + .3 * np.abs(np.asarray(twins)) ** 2
    intensity *= 3000 / max(intensity)
    rng = random.Random(seed)
    lines = []
    for h, value in zip(indices, intensity):
        sigma = .03 * abs(value) + 2
        lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append('   0   0   0    0.00    0.00')
    return ins, '\n'.join(lines) + '\n'


def main():
    name = sys.argv[1]
    if name in ('113', '127'):
        ins, hkl = synthetic(int(name))
    else:
        path = Path('tests/data/cod') / ('stage4' if name == '2023013' else 'stage3') / (name + '.cif')
        deposit = cifref.read_deposit(path)
        ins = shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=100)
        hkl = deposit.hkl_text
    report = compare.compare(ins, hkl, Path('out/twin/holdout') / name,
                             mem='2g', experimental_twin=True)
    print(compare.format_comparison(report), flush=True)


if __name__ == '__main__':
    main()
