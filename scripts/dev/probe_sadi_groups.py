"""Bounded SADI group and first-cycle weight observations."""
import itertools
import json
from pathlib import Path
import re

import numpy as np
import probe_dfix_weights as p

OUT = Path('out/sadi/groups')
PAIRS = [('C1','C2'), ('C2','C3'), ('C3','C4'), ('C3','C5'), ('C4','C5'), ('C5','C6')]
CASES = {
    **{f'm{m}': ['SADI .002 ' + ' '.join(sum((list(x) for x in PAIRS[:m]), []))] for m in (2,3,4,6)},
    'overlap': ['SADI .002 C1 C2 C2 C3', 'SADI .002 C2 C3 C3 C4'],
    'overlap_reverse': ['SADI .002 C1 C2 C2 C3', 'SADI .002 C3 C2 C3 C4'],
    'different_sigma': ['SADI .002 C1 C2 C2 C3', 'SADI .004 C2 C3 C3 C4'],
    'different_sigma_reverse': ['SADI .004 C2 C3 C3 C4', 'SADI .002 C1 C2 C2 C3'],
    'duplicate': ['SADI .002 C1 C2 C1 C2 C2 C3'],
    'reverse_duplicate': ['SADI .002 C1 C2 C2 C1 C2 C3'],
    'single': ['SADI .002 C1 C2'],
    'default': ['SADI C1 C2 C2 C3'],
    'defs': ['DEFS .03 .2 .005 .06', 'SADI C1 C2 C2 C3'],
    'zero': ['SADI 0 C1 C2 C2 C3'],
    'negative': ['SADI -.02 C1 C2 C2 C3'],
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    text = p.micro()
    hkl = p.data(text)
    r, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1])**2
    r, eq = p.state(text, hkl, k0)
    bonds = [p.bond(r, pair) for pair in PAIRS]
    results = []
    for name, lines in CASES.items():
        current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3','DAMP .7 1000000'] + lines)
        try:
            summary = p.survey.run_one(OUT, name, current, hkl, True)
        except RuntimeError as exc:
            print(name, str(exc), flush=True)
            results.append(dict(case=name, error=str(exc)))
            (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
            continue
        lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
        item = dict(case=name, summary=summary)
        if name.startswith('m'):
            m = int(name[1:])
            rows = [(bonds[i][1]-bonds[j][1], bonds[j][0]-bonds[i][0], .002)
                    for i,j in itertools.combinations(range(m), 2)]
            printed = p.base.printed_shifts(lst)
            initial = p.base.initial_values(r,np.sqrt(k0))
            item['errors'] = {}
            for key, factor in [('Q/n',eq['Q']/eq['n']), ('unit',1), ('Q/(n-p)',eq['Q']/(eq['n']-eq['p'])), ('2Q/mn', 2*eq['Q']/(m*eq['n'])), ('Q/(m-1)n', eq['Q']/((m-1)*eq['n']))]:
                step, _ = p.restrained(eq, rows, factor)
                item['errors'][key] = p.value_errors(r,.75*step,printed,initial)['max_error']
        results.append(item)
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, item.get('errors'), flush=True)


if __name__ == '__main__':
    main()
