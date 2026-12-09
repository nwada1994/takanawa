"""Observe DELU listing rules with sequential, locked SHELXL runs."""
from pathlib import Path
import re
import probe_restraints_survey as p

out = Path('out/delu-table/micro/shelxl')
base = p.micro()
hkl = p.probe.hkl_text(base, d_min=1.0, seed=14)
cases = {}
for more in (0, 2, 3):
    for u in ('.0279990', '.0279999', '.0280000', '.0280001', '.0280010'):
        text = base.replace('11 0.028000 0.037000', '11 ' + u + ' 0.037000')
        cases[f'boundary{more}-{u[1:]}'] = (text, [f'MORE {more}', 'DELU .001 C1 C2'])
for name, args in {
    'all': ['MORE 3', 'DELU'],
    'reversed_atoms': ['MORE 3', 'DELU C5 C4 C3 C2 C1'],
    'mixed': ['MORE 3', 'DELU C1 > C5', 'FLAT C1 C2 C3 C4', 'CHIV 1 .1 C3', 'DFIX -2 .05 C1 C2', 'DFIX 2 .04 C3 C4', 'DANG 3 .03 C1 C3', 'SADI .02 C1 C2 C2 C3 C3 C4'],
    'sigma': ['MORE 3', 'DELU .01 .02 C1 > C5'],
}.items():
    cases[name] = (base, args)
for name, (text, args) in cases.items():
    p.run_one(out, name, p.shelxl.edited(text, ls_cycles=0, add=args), hkl, reuse=True)
    lst = (out / name / 't.lst').read_text(encoding='latin-1')
    match = re.search(r'(?: Disagreeable restraints before cycle\s+1\n.*?\n\n\n)? Summary of restraints applied in cycle\s+1\n.*?\n\n\n', lst, re.S)
    print(name, '\n', match.group() if match else 'NO TABLE', flush=True)
