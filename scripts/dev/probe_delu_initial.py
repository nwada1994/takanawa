"""Bounded DELU observations; run sequentially with the SHELXL lock."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from probe_restraints_survey import micro, run_one, probe, shelxl

base = micro()
cases = {
    'default': ['DELU C1 > C5'],
    's12zero': ['DELU .01 0 C1 > C5'],
    's1zero': ['DELU 0 .02 C1 > C5'],
    'bothzero': ['DELU 0 0 C1 > C5'],
    'negative': ['DELU -.01 -.02 C1 > C5'],
    's12': ['DELU .02 .04 C1 > C5'],
    's1only': ['DELU .02 C1 > C5'],
    'selectskip': ['DELU C1 C3 C4 C5'],
    'overlap': ['DELU C1 > C5', 'DELU C1 > C5'],
    'defs': ['DEFS .03 .2 .005 .06', 'DELU C1 > C5'],
    'free': ['FREE C1 C2', 'DELU C1 > C5'],
    'bind': ['BIND C1 C6', 'DELU C1 > C6'],
    'conn': ['CONN 0 C3', 'DELU C1 > C5'],
}
hkl = probe.hkl_text(base, d_min=1.0, seed=14)
for name, commands in cases.items():
    ins = shelxl.edited(base, add=['MORE 3', 'DAMP .7 0.000000001'] + commands, ls_cycles=0)
    run_one(Path('out/delu/initial'), name, ins, hkl)

extra = {
    'small': (base, ['DELU .0001 .0005 C1 > C5']),
    'negative_small': (base, ['DELU -.0001 -.0005 C1 > C5']),
    'iso_middle': (base.replace('11 0.031000 0.039000 =\n 0.041000 0.004000 0.001000 0.001000', '11 0.04'), ['DELU C1 > C5']),
    'overlap_different': (base, ['DELU .02 .04 C1 > C5', 'DELU .005 .006 C1 C2 C3']),
    'default_more0': (base, ['DELU C1 > C5']),
}
for name, (structure, commands) in extra.items():
    more = [] if name == 'default_more0' else ['MORE 3']
    ins = shelxl.edited(structure, add=more + ['DAMP .7 0.000000001'] + commands, ls_cycles=0)
    run_one(Path('out/delu/extra'), name, ins, hkl)
