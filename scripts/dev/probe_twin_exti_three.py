from pathlib import Path
import random
import sys
import numpy as np
from cctbx import xray
sys.path.insert(0, 'scripts/dev')
from probe_twin_three import make_input
from takanawa import fourier_data
from takanawa.dev import compare
from takanawa.shelx import build

ins, hkl = make_input()
ins = ins.replace('TWIN ', 'EXTI 0.005\nTWIN ').replace('L.S. 60', 'L.S. 100')
model = build.build(ins)
xs = model.xray_structure
indices = [tuple(int(line[i:i+4]) for i in (0, 4, 8)) for line in hkl.splitlines()[:-1]]
matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
intensity = np.zeros(len(indices))
for fraction, law in ((.55, np.eye(3, dtype=int)), (.18, matrix), (.27, matrix @ matrix)):
    factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices], xs.crystal_symmetry(), xs)
    intensity += fraction * np.abs(np.asarray(factors)) ** 2
exti = xray.shelx_extinction_correction(xs.unit_cell(), model.wavelength, .01)
intensity = np.asarray([value * exti.compute(h, value, False)[0] for h, value in zip(indices, intensity)])
intensity *= 3000 / max(intensity)
rng = random.Random(79)
lines = []
for h, value in zip(indices, intensity):
    sigma = .03 * abs(value) + 2
    lines.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + rng.gauss(0, sigma), sigma))
lines.append('   0   0   0    0.00    0.00')
report = compare.compare(ins, '\n'.join(lines) + '\n', Path('out/twin/exti-experiment/three'),
                         mem='2g', experimental_twin=True)
print(compare.format_comparison(report), flush=True)
