"""Observe CHIV with a twofold-axis centre and three symmetry-related bonds."""
from pathlib import Path
import json
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

out = Path('out/special-restraints/chiv-centre').resolve()
out.mkdir(parents=True, exist_ok=True)
text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
for name, site in [('C1', '0 .133333333 0'), ('C2', '.100000 .133333333 .020000'),
                   ('C3', '0 .235000000 0')]:
    text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
text = shelxl.edited(text, ls_cycles=0, add=['MORE 3', 'CHIV C1'])
(out/'t.ins').write_text(text, encoding='latin-1')
(out/'t.hkl').write_text(hkl, encoding='latin-1')
r = shelxl.run(out, 't', flags=('-t1',), mem='2g', timeout=240)
(out/'stdout.txt').write_text(r.stdout+r.stderr)
lst = (out/'t.lst').read_text(encoding='latin-1')
s = shelxl.read_listing(lst)
print(json.dumps({'returncode': r.returncode, 'errors': s.errors, 'n_restraints': s.n_restraints,
                  'lines': [line for line in lst.splitlines() if 'CHIV' in line]}))
