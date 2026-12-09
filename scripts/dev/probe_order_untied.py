"""Collect reproducible untied automatic-connectivity DELU/RIGU observations."""
import itertools
import math
import random
from pathlib import Path
import probe_restraint_order_auto as old
import probe_restraints_survey as p

OUT = Path('out/restraint-order/untied')

def coordinates(shape, variant):
    rng = random.Random(8173 + 101 * list(old.shapes).index(shape) + variant * 37)
    sites = old.shapes[shape]
    for attempt in range(1000):
        xyz = [tuple(x + rng.uniform(-.075, .075) for x in site) for site in sites]
        ds = [round(math.dist(a,b), 3) for a,b in itertools.combinations(xyz,2)]
        if len(ds) == len(set(ds)):
            return xyz
    raise RuntimeError('cannot construct untied coordinates')

def make(shape, variant, selection):
    original = old.shapes[shape]
    old.shapes[shape] = coordinates(shape, variant % 2)
    try:
        ins = old.make(shape, old.orders[variant % 4])
    finally:
        old.shapes[shape] = original
    if selection:
        names = ' '.join('C%d' % i for i in selection)
        ins = ins.replace('DELU .01 .02', 'DELU .01 .02 ' + names)
        ins = ins.replace('RIGU .004 .008', 'RIGU .004 .008 ' + names)
    return ins

def main():
    hkl = p.probe.hkl_text(make('chain', 0, None), d_min=1.0, seed=14)
    for shape in old.shapes:
        for variant in range(4):
            p.run_one(OUT, f'{shape}_{variant}', make(shape, variant, None), hkl, reuse=True)
        for variant in (0, 1):
            count = len(old.shapes[shape])
            selection = [i for i in range(1, count+1) if i != 2]
            p.run_one(OUT, f'{shape}_sel{variant}', make(shape, variant, selection), hkl, reuse=True)

if __name__ == '__main__':
    main()
