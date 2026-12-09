"""Probe CHIV listing behavior with bounded, sequential SHELXL cases."""
from pathlib import Path
import re
import sys
import probe_restraints_survey as survey
from takanawa.dev import shelxl

out = Path('out/chiv-table/micro')
base = survey.micro()
hkl = survey.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {}
for more in (-1, 0, 1, 2, 3):
    cases[f'more{more}'] = (base, [f'MORE {more}', 'CHIV .188 .1 C3', 'CHIV .290 .1 C3', 'CHIV .389 .1 C3'])
cases.update({
    'mixed': (base, ['MORE 3', 'CHIV 1 .1 C3', 'DFIX -2 .05 C1 C2', 'DFIX 2 .04 C3 C4', 'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4', 'CHIV 0 .2 C3']),
    'fvar_zero': (base.replace('FVAR .8', 'FVAR .8 0'), ['MORE 3', 'CHIV 21.5 .1 C3']),
    'fvar_complement_zero': (base.replace('FVAR .8', 'FVAR .8 1'), ['MORE 3', 'CHIV -21.5 .1 C3']),
    'centre_order': (base, ['MORE 3', 'BIND C2 C6', 'CHIV 1 .1 C3 C2']),
    'centre_reverse': (base, ['MORE 3', 'BIND C2 C6', 'CHIV 1 .1 C2 C3']),
    'large': (base.replace('C2 1 0.246428571 0.133333333 0.125000000', 'C2 1 0.018 0.213333333 0.136250000').replace('C4 1 0.392857143 0.206666667 0.125000000', 'C4 1 0.303571429 0.480 0.136250000').replace('C5 1 0.303571429 0.306666667 0.156250000', 'C5 1 0.303571429 0.213333333 0.38625'), ['MORE 3', 'BIND C3 C2', 'BIND C3 C4', 'BIND C3 C5', 'CHIV 1 .1 C3']),
    'two': (base, ['MORE 3', 'FREE C3 C5', 'CHIV 1 .1 C3']),
    'four': (base, ['MORE 3', 'BIND C3 C1', 'CHIV 1 .1 C3']),
})
for name, (text, instructions) in cases.items():
    if len(sys.argv) > 1 and name not in sys.argv[1:]:
        continue
    text = shelxl.edited(text, ls_cycles=0, add=instructions)
    survey.run_one(out / 'shelxl', name, text, hkl)
    lst = (out / 'shelxl' / name / 't.lst').read_text(encoding='latin-1')
    match = re.search(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)? Summary of restraints applied in cycle\s+1\n.*?\n\n\n', lst, re.S)
    print(name, '\n', match.group() if match else 'NO TABLE', flush=True)
