"""Adjustment-only HFIX-generated riding groups with an inversion twin."""
import argparse
import random
import sys
from pathlib import Path
from cctbx import miller
from cctbx.array_family import flex
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tests/shelxl'))
import hinputs
from takanawa.dev import compare
from takanawa.shelx import build, policy

parser = argparse.ArgumentParser()
parser.add_argument('--rigu-map', action='store_true')
parser.add_argument('--seed', type=int, default=71)
parser.add_argument('group', choices=('C13', 'C23', 'C33', 'C137', 'O147', 'C43', 'C93'))
args = parser.parse_args()
ins, _ = hinputs.synthetic([args.group])
ins = ins.replace('SFAC ', 'SFAC S ').replace('L.S. 0', 'L.S. 30')
# Prefixing SFAC changes all atom indices.
lines = ins.splitlines()
for i, line in enumerate(lines):
    if line.startswith(('C1 ', 'O1 ', 'Z0')):
        words = line.split()
        words[1] = str(int(words[1]) + 1)
        lines[i] = ' '.join(words)
ins = '\n'.join(lines) + '\n'
ins = ins.replace('LATT -1\n', 'LATT -1\nSYMM X+1/2,-Y+1/2,-Z\nSYMM -X,Y+1/2,-Z+1/2\nSYMM -X+1/2,-Y,Z+1/2\n')
ins = ins.replace('UNIT ', 'DISP $S 0.3 0.8 0\nUNIT 4 ')
ins = ins.replace('FVAR 0.9', 'TWIN\nBASF 0.2\nFVAR 0.9')
ins = ins.replace('HKLF 4', 'S1 1 0.34 0.35 0.37 11 0.03\nHKLF 4')
if args.rigu_map:
    ins = ins.replace('TWIN\n', 'RIGU 0.04 0.08 C1 Z001 Z002\nFMAP 2\nPLAN 20\nTWIN\n')
    for atom in ('C1', 'Z001', 'Z002'):
        ins = __import__('re').sub(r'(^' + atom + r' .* 0\.0300)$', r'\1 0.03 0.03 0 0 0', ins, flags=__import__('re').M)
policy._check_twin = lambda *args: None
xs = build.build(ins).xray_structure
indices = xs.build_miller_set(anomalous_flag=True, d_min=2.0).indices()
both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
fc = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True).structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data()
n = len(indices)
values = [.7 * fc[i] + .3 * fc[n+i] for i in range(n)]
scale = 3000 / max(values)
rng = random.Random(args.seed)
hkl = []
for h, value in zip(indices, values):
    value *= scale
    sigma = .03 * abs(value) + 2
    hkl.append('%4d%4d%4d%8.2f%8.2f' % (*h, value+rng.gauss(0, sigma), sigma))
hkl.append('   0   0   0    0.00    0.00')
result = compare.compare(ins, '\n'.join(hkl)+'\n', Path('out/inversion-twin/riding-rigu-map' if args.rigu_map else 'out/inversion-twin/riding') / (args.group + '-' + str(args.seed) if args.seed != 71 else args.group), mem='2g')
print(compare.format_comparison(result), flush=True)
