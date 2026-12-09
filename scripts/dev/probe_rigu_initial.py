"""Bounded SHELXL RIGU observations; output remains under out/."""
from pathlib import Path
import re

import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/initial')
u = {0: (.22, .24, .26, .04, .05, .06),
     1: (.34, .16, .16, -.03, -.04, -.05)}
text, hkl = p.micro_inputs(p.SITES, u, 20)
for name, command in [('default', 'RIGU C1 C2'),
                      ('half', 'RIGU .002 .002 C1 C2'),
                      ('small', 'RIGU .0001 .0001 C1 C2'),
                      ('double', 'RIGU .0002 .0002 C1 C2'),
                      ('zero', 'RIGU 0 0 C1 C2')]:
    for cycles in (0, 1):
        tag = f'{name}_{cycles}'
        ins = shelxl.edited(text, ls_cycles=cycles, add=['MORE 3', command])
        p.survey.run_one(out, tag, ins, hkl)
        lst = (out / tag / 't.lst').read_text(encoding='latin-1')
        for line in lst.splitlines():
            if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
                print(tag, line.strip(), flush=True)

a = p.base.printed_shifts((out / 'small_1/t.lst').read_text(encoding='latin-1'))
b = p.base.printed_shifts((out / 'double_1/t.lst').read_text(encoding='latin-1'))
print('paired esds:', p.compare(a, b, ['C1', 'C2']), flush=True)
