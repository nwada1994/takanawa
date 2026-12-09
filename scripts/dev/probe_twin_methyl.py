"""Adjustment-only polar (P 21) inversion twin with a heavy atom and rotating methyl groups.

Built to see whether the sign-alternating torsion shift of a methyl group (COD 2020017, a
holdout) shows up in a synthetic input with the same ingredients: a heavy atom with a large
f'', HFIX 137 groups, a large BASF and an origin that is free along y.
"""
import argparse
import math
import random
import sys
from pathlib import Path

from cctbx import miller
from cctbx.array_family import flex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tests/shelxl'))
from takanawa.dev import compare
from takanawa.shelx import build

parser = argparse.ArgumentParser()
parser.add_argument('--seed', type=int, default=11)
parser.add_argument('--fraction', type=float, default=.38)
parser.add_argument('--methyls', type=int, default=3)
parser.add_argument('--dmin', type=float, default=1.1)
parser.add_argument('--cycles', type=int, default=40)
parser.add_argument('--group', choices=('p21', 'cc'), default='p21')
parser.add_argument('--untwinned', action='store_true')
parser.add_argument('--only-generate', action='store_true')
parser.add_argument('--out', default='out/inversion-twin/methyl')
args = parser.parse_args()

CELL = (11.0, 13.0, 15.0) if args.group == 'p21' else (16.0, 12.0, 18.0)
rng = random.Random(args.seed)
if args.group == 'p21':
    IMAGES = [lambda p: (-p[0], p[1] + .5, -p[2])]
    SYMMETRY = ['LATT -1', 'SYMM -X,Y+1/2,-Z']
    Z = 2
else:
    IMAGES = [lambda p: (p[0], -p[1], p[2] + .5), lambda p: (p[0] + .5, p[1] + .5, p[2]),
              lambda p: (p[0] + .5, -p[1] + .5, p[2] + .5)]
    SYMMETRY = ['LATT -7', 'SYMM X,-Y,Z+1/2']
    Z = 4


def cart_distance(p, q):
    return math.sqrt(sum(((a - b) * c) ** 2 for a, b, c in zip(p, q, CELL)))


def frac_distance_images(p, q):
    best = 1e9
    for image in [q] + [f(q) for f in IMAGES]:
        d = [(a - b) - round(a - b) for a, b in zip(p, image)]
        best = min(best, math.sqrt(sum((x * c) ** 2 for x, c in zip(d, CELL))))
    return best


def unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return tuple(x / n for x in v)


placed = []            # fractional positions of the heavy atoms of other groups
def free_spot(minimum=3.4):
    for _ in range(2000):
        p = tuple(rng.random() for _ in range(3))
        own_image = min(math.sqrt(sum(((a - b) - round(a - b)) ** 2 * c ** 2
                                      for a, b, c in zip(p, f(p), CELL))) for f in IMAGES)
        if own_image > minimum and all(frac_distance_images(p, q) > minimum for q in placed):
            return p
    raise RuntimeError('no free spot')


atoms = []             # (name, sfac index, fractional, u)
ir = free_spot()
placed.append(ir)
atoms.append(('IR1', 3, ir, .02))
hfix = []
for k in range(args.methyls):
    # Z-C-CH3 chain: parent (methyl C) with one neighbour, which has one more neighbour
    for _ in range(500):
        c0 = free_spot(3.4)
        d1 = unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
        d2 = unit((rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)))
        pos = [c0]
        pos.append(tuple(a + b * 1.52 / c for a, b, c in zip(pos[0], d1, CELL)))
        # third atom bonded to the second at ~tetrahedral angle
        trial = unit(tuple(x + y for x, y in zip(d1, d2)))
        pos.append(tuple(a + b * 1.50 / c for a, b, c in zip(pos[1], trial, CELL)))
        ok = (110 < math.degrees(math.acos(max(-1, min(1, sum(
            x * y for x, y in zip(unit(tuple((a - b) * c for a, b, c in zip(pos[0], pos[1], CELL))),
                                  unit(tuple((a - b) * c for a, b, c in zip(pos[2], pos[1], CELL))))))))) < 125)
        if ok and all(frac_distance_images(pos[2], q) > 3.0 for q in placed):
            break
    else:
        raise RuntimeError('no methyl chain')
    placed.extend(pos)
    atoms.append(('C%d' % (3 * k + 1), 1, pos[0], .04))      # methyl C (parent)
    atoms.append(('C%d' % (3 * k + 2), 1, pos[1], .035))
    atoms.append(('N%d' % (3 * k + 3), 2, pos[2], .03))
    hfix.append('HFIX 137 C%d' % (3 * k + 1))
lines = ['TITL methyl twin', 'CELL 0.71073 %.3f %.3f %.3f 90 90 90' % CELL, 'ZERR %d 0 0 0 0 0 0' % Z,
         *SYMMETRY, 'SFAC C N Ir H',
         'DISP $C 0.0033 0.0016 0', 'DISP $N 0.0061 0.0033 0', 'DISP $Ir -1.4442 7.9887 0', 'DISP $H 0 0 0',
         'UNIT %d %d %d %d' % (2 * Z * args.methyls, Z * args.methyls, Z, 3 * Z * args.methyls),
         'L.S. %d' % args.cycles, 'WGHT 0.1']
lines += hfix
if not args.untwinned:
    lines += ['TWIN', 'BASF 0.2']
lines.append('FVAR 1.0')
for name, sfac, p, u in atoms:
    lines.append('%-4s %d %.6f %.6f %.6f 11 %.4f' % (name, sfac, *p, u))
lines += ['HKLF 4', 'END', '']
ins = '\n'.join(lines)

xs = build.build(ins).xray_structure
indices = xs.build_miller_set(anomalous_flag=True, d_min=args.dmin).indices()
both = flex.miller_index(list(indices) + [tuple(-v for v in h) for h in indices])
fc = miller.set(xs.crystal_symmetry(), both, anomalous_flag=True).structure_factors_from_scatterers(
    xs, algorithm='direct').f_calc().norm().data()
n = len(indices)
fraction = 0. if args.untwinned else args.fraction
values = [(1 - fraction) * fc[i] + fraction * fc[n + i] for i in range(n)]
scale = 3000 / max(values)
noise = random.Random(args.seed + 1000)
hkl = []
for h, value in zip(indices, values):
    value *= scale
    sigma = .03 * abs(value) + 2
    hkl.append('%4d%4d%4d%8.2f%8.2f' % (*h, value + noise.gauss(0, sigma), sigma))
hkl.append('   0   0   0    0.00    0.00')
hkl = '\n'.join(hkl) + '\n'
tag = '%s-seed%d%s' % (args.group, args.seed, '-untwinned' if args.untwinned else '')
directory = Path(args.out) / tag
if args.only_generate:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'cmp.ins').write_text(ins)
    (directory / 'cmp.hkl').write_text(hkl)
    print(ins)
    print(n, 'unique h (before Friedel)')
    raise SystemExit
result = compare.compare(ins, hkl, directory, mem='2g')
print(compare.format_comparison(result), flush=True)
