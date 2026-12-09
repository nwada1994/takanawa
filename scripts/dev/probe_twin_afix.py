"""Adjustment-only inversion twin with aromatic riding hydrogens."""
import math
import random
from pathlib import Path
from cctbx import miller
from cctbx.array_family import flex
from takanawa.dev import compare
from takanawa.shelx import build

lines = ['TITL twin afix', 'CELL 0.71073 12 13 14 90 90 90',
         'ZERR 1 0 0 0 0 0 0', 'LATT -1',
         'SYMM X+1/2,-Y+1/2,-Z', 'SYMM -X,Y+1/2,-Z+1/2',
         'SYMM -X+1/2,-Y,Z+1/2', 'SFAC C H O S',
         'DISP $C 0 0 0', 'DISP $H 0 0 0', 'DISP $O 0 0 0',
         'DISP $S 0.3 0.8 0', 'UNIT 24 24 4 4', 'L.S. 40',
         'TWIN', 'BASF 0.2', 'FVAR 1']
for k in range(6):
    angle = math.radians(60*k)
    x, y = .25 + 1.4*math.cos(angle)/12, .25 + 1.4*math.sin(angle)/13
    lines += ['C%d 1 %.6f %.6f .3 11 .03' % (k+1, x, y), 'AFIX 43',
              'H%d 2 %.6f %.6f .3 11 -1.2' % (k+1, x + .075*math.cos(angle), y + .075*math.sin(angle)), 'AFIX 0']
lines += ['S1 4 .65 .61 .64 11 .03', 'O1 3 .45 .58 .79 11 .035', 'HKLF 4', 'END', '']
ins = '\n'.join(lines)
model = build.build(ins)
xs = model.xray_structure
indices = xs.build_miller_set(anomalous_flag=True, d_min=1.1).indices()
both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
fc = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True).structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data()
n = len(indices)
intensities = [0.7*fc[i]+0.3*fc[n+i] for i in range(n)]
scale = 3000/max(intensities)
rng = random.Random(79)
hkl = []
for h, value in zip(indices, intensities):
    value *= scale
    sigma = .03*abs(value)+2
    hkl.append('%4d%4d%4d%8.2f%8.2f' % (*h, value+rng.gauss(0,sigma), sigma))
hkl.append('   0   0   0    0.00    0.00')
result = compare.compare(ins, '\n'.join(hkl)+'\n', Path('out/inversion-twin/afix'), mem='2g')
print(compare.format_comparison(result))
