"""Observe SADI groups under EQIV and LS 0 statistics."""
import itertools
import json
import re
from pathlib import Path

import numpy as np
import probe_dfix_weights as p

OUT = Path('out/sadi/more')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for group in ('centric', 'nonpolar'):
        text = p.micro(group)
        hkl = p.data(text)
        r, eq = p.state(text, hkl)
        bonds = [p.bond(r, pair) for pair in [('C1', 'C2'), ('C2', 'C3'), ('C3', 'C4')]]
        R = sum(((bonds[i][0]-bonds[j][0])/.02)**2 for i, j in itertools.combinations(range(3), 2))
        for ls in (0,):
            name = f'{group}_ls{ls}'
            current = p.shelxl.edited(text, ls_cycles=ls, add=['MORE 3', 'DAMP .7 0.000000001', 'SADI .02 C1 C2 C2 C3 C3 C4'])
            summary = p.survey.run_one(OUT, name, current, hkl, True)
            n, par = eq['n'], eq['p']
            count = 3 + (r.n_origin_fixing if ls else 0)
            prediction = summary['goof'] * np.sqrt((n-par)*(1+R/n)/(n+count-par))
            results.append(dict(case=name, n=n, p=par, R=R, prediction=prediction, summary=summary))
            print(name, prediction, summary, flush=True)
    text = p.micro()
    hkl = p.data(text)
    cases = {
        'same_inversion': ['EQIV $1 -x,-y,-z', 'SADI .02 C1 C2 C2 C3', 'SADI .02 C1_$1 C2_$1 C3 C4'],
        'reverse_eqiv': ['EQIV $1 -x,-y,-z', 'SADI .02 C1 C2_$1 C2 C3', 'SADI .02 C2 C1_$1 C3 C4'],
        'distinct_eqiv': ['EQIV $1 -x,-y,-z', 'SADI .02 C1 C2 C2 C3', 'SADI .02 C1 C2_$1 C3 C4'],
        'same_eqiv': ['EQIV $1 -x,-y,-z', 'SADI .02 C1 C2_$1 C2 C3', 'SADI .02 C1 C2_$1 C3 C4'],
        'swap_same_eqiv': ['EQIV $1 -x,-y,-z', 'SADI .02 C1 C2_$1 C2 C3', 'SADI .02 C2_$1 C1 C3 C4'],
        'eqiv_alias': ['EQIV $1 -x,-y,-z', 'EQIV $2 -x,-y,-z', 'SADI .02 C1 C2_$1 C2 C3', 'SADI .02 C1 C2_$2 C3 C4'],
    }
    for name, lines in cases.items():
        current = p.shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000'] + lines)
        summary = p.survey.run_one(OUT, name, current, hkl, True)
        lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
        section = lst.split('Sigma and equivalent (non)bonds for SAME, SADI and NCSY', 1)[1].split('\n\n', 1)[0].strip()
        results.append(dict(case=name, summary=summary, groups=section))
        print(name, section, flush=True)
    (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
