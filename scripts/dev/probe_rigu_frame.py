"""Check the fitted transverse reference against cell and origin changes."""
from pathlib import Path
import re
import numpy as np
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out = Path('out/rigu/frame')
for name, cell, shift in [
    ('baseline', (14, 15, 16), (0, 0, 0)),
    ('shift', (14, 15, 16), (1.1, 1.8, .7)),
    ('cubic', (20, 20, 20), (0, 0, 0)),
    ('different', (17, 21, 25), (0, 0, 0)),
]:
    p.CELL = np.array(cell, dtype=float)
    sites = p.SITES.copy() + shift
    sites[1] = sites[0] + (1.45, 0, 0)
    text = p.micro_text(sites, {0: (2, 2, 2, 0, 0, 1.5), 1: (2, 2, 2, 0, 0, 0)})
    text = text.replace('14 15 16 90 90 90', '%s %s %s 90 90 90' % cell)
    hkl, scale = p.make_data(text, 1)
    text = re.sub(r'^FVAR .*$', f'FVAR {np.sqrt(scale):.6f}', text, flags=re.M)
    p.survey.run_one(out, name, shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'RIGU C1 C2']), hkl)
    for line in (out / name / 't.lst').read_text(encoding='latin-1').splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b', line):
            print(name, line.strip(), flush=True)
