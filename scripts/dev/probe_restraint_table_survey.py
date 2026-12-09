"""Probe MORE and SADI display boundaries using the framework micro input."""
from pathlib import Path
from probe_restraints_survey import micro, run_one, probe, shelxl

out = Path('out/restraint-table/survey')
base = micro()
hkl = probe.hkl_text(base, d_min=1.0, seed=14)
for more in (-1, 0, 1, 2, 3):
    ins = shelxl.edited(base, ls_cycles=0, add=[f'MORE {more}'] + [
        f'DFIX {target:.6f} .02 C1 C2' for target in (1.450, 1.470, 1.490, 1.509, 1.510, 1.511)])
    run_one(out, f'more_{more}', ins, hkl, reuse=True)
for sigma in (.04, .06, .08):
    ins = shelxl.edited(base, ls_cycles=0, add=[f'SADI {sigma} C1 C2 C2 C3 C3 C4'])
    run_one(out, f'sadi_{sigma}', ins, hkl, reuse=True)
for name, lines in {
    'mixed': ['SADI .02 C1 C2 C2 C3 C3 C4', 'DANG 3 .03 C1 C3', 'DFIX 2 .04 C3 C4', 'DFIX -2 .05 C1 C2'],
    'many': ['DFIX 2 .02 C1 C2'] * 220,
    'two_groups': ['SADI .02 C1 C2 C2 C3 C3 C4', 'SADI .03 C1 C2 C3 C4'],
    'mixed_sigma': ['DFIX 2 .02 C1 C2', 'DFIX 2 .04 C3 C4'],
}.items():
    ins = shelxl.edited(base, ls_cycles=0, add=['MORE 3'] + lines)
    run_one(out, name, ins, hkl, reuse=True)
import re
sites = {'C1': (.1,.1,.1), 'C2': (.2,.1,.1), 'C3': (.3,.1,.1),
         'C4': (.4,.1,.1), 'C5': (.5,.1,.1), 'C6': (.7,.1,.1)}
tied = base
for atom, xyz in sites.items():
    tied = re.sub(rf'(?m)^({atom} 1) \S+ \S+ \S+',
                  rf'\g<1> {xyz[0]:.9f} {xyz[1]:.9f} {xyz[2]:.9f}', tied)
for name, pairs in [('a', 'C1 C2 C3 C4 C5 C6'),
                    ('b', 'C3 C4 C1 C2 C5 C6'),
                    ('c', 'C5 C6 C3 C4 C1 C2')]:
    ins = shelxl.edited(tied, ls_cycles=0, add=['MORE 3', 'SADI .02 ' + pairs])
    run_one(out, 'tie_' + name, ins, hkl, reuse=True)
# Three unequal distances; permute the position of the intermediate pair.
unequal = re.sub(r'(?m)^(C4 1) \S+ \S+ \S+', r'\g<1> 0.450000000 0.100000000 0.100000000', tied)
for name, pairs in [('first', 'C1 C2 C5 C6 C3 C4'),
                    ('middle', 'C1 C2 C3 C4 C5 C6'),
                    ('lastfirst', 'C5 C6 C1 C2 C3 C4')]:
    ins = shelxl.edited(unequal, ls_cycles=0, add=['MORE 3', 'SADI .02 ' + pairs])
    run_one(out, 'unequal_' + name, ins, hkl, reuse=True)
lines = [f'DFIX {x:.9f} .02 C1 C2' for x in
         (1.5099999, 1.5100000, 1.5100001, 1.5100010, 1.5100100)]
ins = shelxl.edited(base, ls_cycles=0, add=lines)
run_one(out, 'boundary_precision', ins, hkl, reuse=True)
lines = [f'DFIX {x:.9f} .02 C1 C2' for x in
         (1.4499990, 1.4499999, 1.4500000, 1.4500001, 1.4500010, 1.4500100, 1.4501000)]
ins = shelxl.edited(base, ls_cycles=0, add=['MORE 3'] + lines)
run_one(out, 'zero_precision', ins, hkl, reuse=True)
for name, target in [('fine1', 1.450001), ('fine2', 1.450004), ('fine3', 1.450006)]:
    ins = shelxl.edited(base, ls_cycles=0, add=[f'DFIX {target:.6f} .000001 C1 C2'])
    run_one(out, name, ins, hkl, reuse=True)
for name, target in [('cut1', 1.510001), ('cut2', 1.510002), ('cut3', 1.510003)]:
    ins = shelxl.edited(base, ls_cycles=0, add=[f'DFIX {target:.6f} .02 C1 C2'])
    run_one(out, name, ins, hkl, reuse=True)
for name, target in [('long_a', '1.510001000'), ('long_b', '1.510000100'), ('long_c', '1.510010000')]:
    ins = shelxl.edited(base, ls_cycles=0, add=[f'DFIX {target} .02 C1 C2'])
    run_one(out, name, ins, hkl, reuse=True)
