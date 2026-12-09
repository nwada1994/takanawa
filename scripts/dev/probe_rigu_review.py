"""SHELXL checks for the RIGU review: cell extremes and PART/BIND."""
from pathlib import Path
import re

import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/review')
text, hkl = p.micro_inputs(p.SITES, None, 1)
cases = []
for angle in (40, 45, 50):
    for kind in ('RIGU', 'DELU'):
        cell_text = text.replace('90 90 90', f'{angle} {angle} {angle}', 1)
        cases.append((f'cell_{angle}_{kind}', cell_text, [f'{kind} C1 C2']))
part_text = text.replace('C1 1 ', 'PART 1\nC1 1 ', 1).replace(
    'C2 1 ', 'PART 2\nC2 1 ', 1).replace('C3 1 ', 'PART 0\nC3 1 ', 1)
for kind in ('RIGU', 'DELU'):
    for name, commands in [('named', [f'{kind} C1 C2']),
                           ('bind_named', ['BIND 1 2', f'{kind} C1 C2']),
                           ('bind_global', ['BIND 1 2', kind])]:
        cases.append((f'part_{kind}_{name}', part_text, commands))
for name, ins, commands in cases:
    p.survey.run_one(out, name, shelxl.edited(ins, ls_cycles=0, add=['MORE 3', *commands]), hkl, reuse=True)
    lst = (out / name / 't.lst').read_text(encoding='latin-1')
    print('\n', name, flush=True)
    for line in lst.splitlines():
        if re.search(r'\b(?:RIGU\s+(?:zz|xz|yz)|DELU)\s+\S+\s+\S+\s*$', line) or '**' in line:
            print(line.strip(), flush=True)
