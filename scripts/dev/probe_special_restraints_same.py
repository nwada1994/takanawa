"""Observe SAME correspondence with a special-position atom in each column."""
from pathlib import Path
import json
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl

out = Path('out/special-restraints/same')
out.mkdir(parents=True, exist_ok=True)
results = {}
for special in ('reference', 'target'):
    text = survey.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    sites = {'C1': '0 .133333333 0', 'C2': '.100000 .133333333 .020000',
             'C3': '.190000 .180000 .020000', 'C4': '.4 .4 .4',
             'C5': '.5 .4 .42', 'C6': '.59 .446666667 .42'}
    if special == 'target':
        for a, b in [('C1','C4'),('C2','C5'),('C3','C6')]:
            sites[a], sites[b] = sites[b], sites[a]
    for name, site in sites.items():
        text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    hkl = survey.probe.hkl_text(text, d_min=1.0, seed=14)
    text = shelxl.edited(text, ls_cycles=0, add=['MORE 3'])
    text = text.replace('C4 1 ', 'SAME C1 C2 C3\nC4 1 ', 1)
    d = (out/special).resolve(); d.mkdir(parents=True, exist_ok=True)
    (d/'t.ins').write_text(text, encoding='latin-1')
    (d/'t.hkl').write_text(hkl, encoding='latin-1')
    r = shelxl.run(d, 't', flags=('-t1',), mem='2g', timeout=240)
    (d/'stdout.txt').write_text(r.stdout+r.stderr)
    listing = (d/'t.lst').read_text(encoding='latin-1')
    parsed = shelxl.read_listing(listing)
    results[special] = {'errors': parsed.errors, 'n_restraints': parsed.n_restraints,
                        'lines': [line for line in listing.splitlines() if 'SAME' in line]}
    print(special, json.dumps(results[special]), flush=True)
(out/'results.json').write_text(json.dumps(results, indent=2)+'\n')
