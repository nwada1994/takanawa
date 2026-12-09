"""Review controls for non-orthogonal mixed SIMU and merged features."""
from pathlib import Path
import json
import re
import numpy as np
import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa.dev import cifref, shelxl

out = Path('out/simu-isor/review')
for angles, mixed in [('75 105 80', False), ('75 105 80', True), ('90 110 90', True)]:
    text = p.micro().replace('90 90 90', angles, 1)
    if mixed:
        lines = text.splitlines()
        i = next(i for i, line in enumerate(lines) if line.startswith('C2 1 '))
        lines[i] = ' '.join(lines[i].split()[:6] + ['.035'])
        del lines[i + 1]
        text = '\n'.join(lines) + '\n'
    hkl = p.data(text, dmin=1.1)
    _, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    tag = ('tri' if angles.startswith('75') else 'mono') + ('_mixed' if mixed else '_aniso')
    for cycles in (0, 1):
        case = shelxl.edited(text, ls_cycles=cycles, add=['MORE 3', 'SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C1'])
        result = final.run_case(out, f'{tag}_{cycles}', case, hkl, statistics_only=True)
        print(tag, cycles, 'counts', result['n_restraints'], result['shelxl']['n_restraints'], 'goof', result['restrained_goof'], result['shelxl']['restrained_goof'], 'failures', result['failures'], flush=True)
        if cycles == 0:
            listing = (out/'shelxl'/f'{tag}_{cycles}'/'t.lst').read_text(encoding='latin-1')
            print('\n'.join(x for x in listing.splitlines() if re.search(r'(SIMU U\d|ISOR U\d)', x)), flush=True)

for tag, extra in [('unused', ['SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C1']), ('xnpd', ['XNPD .02', 'SIMU .004 .008 2 C1 C2', 'ISOR .005 .01 C1'])]:
    text = p.micro()
    if tag == 'unused':
        text = text.replace('FVAR .8', 'FVAR .8 .7')
    hkl = p.data(text, dmin=1.1)
    _, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    if tag == 'xnpd':
        text = text.replace('11 0.025000 0.035000', '11 2.700000 0.035000', 1)
    result = final.run_case(out, tag, shelxl.edited(text, ls_cycles=0, add=['MORE 3'] + extra), hkl, statistics_only=True)
    print(tag, result['failures'], result['n_restraints'], result['shelxl']['n_restraints'], flush=True)

dep = cifref.read_deposit(Path('tests/data/2506278.cif'))
text = shelxl.with_disp(shelxl.edited(dep.res_text, drop={'ACTA', 'SIMU', 'ISOR'}, ls_cycles=0), dep.reference.dispersion)
result = final.run_case(out, 'ccdc_rigu', text, dep.hkl_text, statistics_only=True)
print('ccdc_rigu', json.dumps({k: result[k] for k in ('n_restraints', 'restrained_goof', 'shelxl', 'failures')}), flush=True)
