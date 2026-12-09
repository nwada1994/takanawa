"""Summarize recorded comparison rows, using printed precision explicitly."""
import json
import re
from pathlib import Path
from takanawa.shelx import insfile

out = Path('out/delu/final')
for path in sorted(out.glob('[0-9]*.json')):
    p = json.loads(path.read_text())
    rows = {r['item']: r for r in p['rows']}
    groups = {'coordinate': [], 'U': []}
    relative = []
    for name, row in rows.items():
        m = re.fullmatch(r'(\S+) (x|y|z|U|U11|U22|U33|U12|U13|U23)', name)
        if not m or name+' su' not in rows:
            continue
        su = rows[name+' su']
        if not su['shelxl'] or su['takanawa'] is None:
            continue
        kind = 'coordinate' if m.group(2) in ('x', 'y', 'z') else 'U'
        groups[kind].append((abs(row['shelxl']-row['takanawa'])/su['shelxl'],m.group(1)))
        if su['shelxl'] >= .0005:
            relative.append((abs(su['shelxl']-su['takanawa'])/su['shelxl'], name))
    def stats(items):
        return {'max': max(items, default=(0, '')), 'atoms_gt_005': len({atom for d, atom in items if d > .05})}
    ins = insfile.read((out/'shelxl'/p['name']/'t.ins').read_text(encoding='latin-1'))
    print(json.dumps({'name':p['name'], 'cell':ins.cell, 'shifts':[p['shelxl_last_shift'],p['last_shift']],
        'restraints':[p['shelxl']['n_restraints'],p['n_restraints']],
        'restrained_goof':[p['shelxl']['restrained_goof'],p['restrained_goof']],
        'coordinate':stats(groups['coordinate']), 'U':stats(groups['U']),
        'su_relative_max':max(relative, default=(0,'')),
        'statistics':{k:[rows[k]['shelxl'],rows[k]['takanawa']] for k in ('R1(Fo>4sig)','R1(all)','wR2','GooF')},
        'failures':len(p['failures'])}))
