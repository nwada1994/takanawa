"""Check SADI weights on balanced distances and overlapping groups."""
import argparse
import itertools
import json
import re
from pathlib import Path

import numpy as np
import probe_dfix_weights as p
import probe_sadi_groups as groups

OUT = Path('out/sadi/balanced')
PAIRS = groups.PAIRS


def main():
    global OUT
    parser = argparse.ArgumentParser()
    parser.add_argument('--group', choices=('centric', 'nonpolar'), default='centric')
    args = parser.parse_args()
    if args.group != 'centric':
        OUT = Path('out/sadi/balanced_nonpolar')
    OUT.mkdir(parents=True, exist_ok=True)
    text = p.micro(args.group).replace('0.303571429 0.306666667 0.156250000', '0.350000000 0.290000000 0.140000000')
    text = text.replace('0.428571429 0.333333333 0.312500000', '0.450000000 0.300000000 0.140000000')
    hkl = p.data(text)
    r, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1])**2
    r, eq = p.state(text, hkl, k0)
    bonds = [p.bond(r, pair) for pair in PAIRS]
    cases = {
        'm5': (['SADI .002 ' + ' '.join(sum((list(x) for x in PAIRS[:5]), []))], [(list(range(5)), .002)]),
        'm6': (['SADI .002 ' + ' '.join(sum((list(x) for x in PAIRS), []))], [(list(range(6)), .002)]),
        'overlap': (groups.CASES['overlap'], [([0, 1, 2], .002)]),
        'different_sigma': (groups.CASES['different_sigma'], [([0, 1], .002), ([1, 2], .004)]),
    }
    results = []
    for name, (lines, sets) in cases.items():
        current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000'] + lines)
        summary = p.survey.run_one(OUT, name, current, hkl, True)
        lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
        printed = p.base.printed_shifts(lst)
        initial = p.base.initial_values(r, np.sqrt(k0))
        errors = {}
        for hypothesis in ('full', 'two_over_m', 'one_over_m_minus_one'):
            rows = []
            for indexes, sigma in sets:
                m = len(indexes)
                factor = {'full': 1, 'two_over_m': 2/m, 'one_over_m_minus_one': 1/(m-1)}[hypothesis]
                rows.extend((bonds[i][1]-bonds[j][1], bonds[j][0]-bonds[i][0], sigma/np.sqrt(factor))
                            for i, j in itertools.combinations(indexes, 2))
            step, inverse = p.restrained(eq, rows, eq['Q']/eq['n'])
            errors[hypothesis] = p.value_errors(r, .75*step, printed, initial)
            if hypothesis == 'two_over_m':
                su = p.su_errors(r, inverse, eq['Q']/(eq['nf']-eq['p']), printed)
        results.append(dict(case=name, distances=[b[0] for b in bonds], summary=summary, errors=errors, su=su))
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, {key: value['max_error'] for key, value in errors.items()}, 'su median', su['median_ratio'], flush=True)


if __name__ == '__main__':
    main()
