"""Compare printed cycle-1 atomic esds for deposited 2506278."""
from pathlib import Path
from collections import Counter
import json
import sys
import probe_i28_scale as base
import probe_restraints_survey as survey
from takanawa.dev import compare, shelxl

saved = Path('out/simu-isor/ccdc/shelxl/2506278-1')
drop = {'MORE'}
if '--no-rigu' in sys.argv:
    drop.add('RIGU')
if '--no-adp' in sys.argv:
    drop.update({'RIGU', 'SIMU', 'ISOR'})
if '--no-restraints' in sys.argv:
    drop.update({'RIGU', 'SIMU', 'ISOR', 'DFIX', 'DANG', 'SADI', 'FLAT', 'CHIV', 'DELU'})
text = shelxl.edited((saved/'t.ins').read_text(encoding='latin-1'), drop=drop, add=['MORE 3'])
hkl = (saved/'t.hkl').read_text(encoding='latin-1')
out = Path('out/simu-isor/ccdc-su-' + ('none' if '--no-restraints' in sys.argv else 'no-adp' if '--no-adp' in sys.argv else 'no-rigu' if '--no-rigu' in sys.argv else 'all'))
survey.run_one(out, 'full', text, hkl)
root = out/'full'
shell = base.printed_shifts((root/'t.lst').read_text(encoding='latin-1'))
r = base.refinement(text, hkl)
r.scale = r.model.free_variables[0] ** 2
r._setup()
r._set_weighting()
r.ls.build_up()
su = compare.takanawa_su(r)
values = {}
for index, label in enumerate(r._display_labels()):
    for component, value in su[index].items():
        if component != 'occ':
            values[(component + ' ' + label).upper()] = value
keys = [k for k in shell if k in values and shell[k][1] >= .0005]
assert keys, 'No atomic esds compared'
fail = [(k, shell[k][1], values[k]) for k in keys if abs(values[k]-shell[k][1]) > .01*shell[k][1]+.000005]
result = {'compared': len(keys), 'failures': len(fail), 'types': dict(Counter(k.split()[0] for k,_,_ in fail)), 'examples': fail[:10]}
(out/'result.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
