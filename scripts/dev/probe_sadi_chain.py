"""Compare SADI first-cycle shifts with the constraint Jacobian."""
import argparse
import json
from pathlib import Path
import re
import numpy as np
import probe_dfix_weights as p

OUT = Path('out/sadi/chain')


def main():
    global OUT
    parser = argparse.ArgumentParser()
    parser.add_argument('--sigma', type=float, default=.02)
    args = parser.parse_args()
    OUT = Path('out/sadi/chain_weak') if args.sigma == .2 else OUT
    OUT.mkdir(parents=True, exist_ok=True)
    riding = p.survey.probe.ins_text(1)
    riding = '\n'.join(line for line in riding.splitlines() if not line.startswith(('O2', 'PART')))
    riding = riding.replace('FVAR 1.0 0.6', 'FVAR .8')+'\n'
    special = p.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    special = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', special, flags=re.M)
    cases = [
        ('riding', riding, [('O1', 'H3A', 'x,y,z'), ('O1', 'C3', 'x,y,z')], ['SADI SIGMA O1 H3A O1 C3']),
        ('special', special, [('C1', 'C2', 'x,y,z'), ('C2', 'C3', 'x,y,z')], ['SADI SIGMA C1 C2 C2 C3']),
        ('eqiv', p.micro(), [('C1', 'C2', '-x,-y,-z'), ('C2', 'C3', 'x,y,z')], ['EQIV $1 -x,-y,-z', 'SADI SIGMA C1 C2_$1 C2 C3']),
    ]
    results = []
    for name, text, pairs, lines in cases:
        hkl = p.data(text, dmin=1.1, seed=143)
        r, eq = p.state(text, hkl)
        text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
        k0 = float(re.search(r'^FVAR\s+(\S+)', text, re.M)[1])**2
        r, eq = p.state(text, hkl, k0)
        bonds = [p.bond(r, labels[:2], labels[2]) for labels in pairs]
        rows = [(bonds[0][1]-bonds[1][1], bonds[1][0]-bonds[0][0], args.sigma)]
        lines = [line.replace('SIGMA', str(args.sigma)) for line in lines]
        current = p.shelxl.edited(text, ls_cycles=1, drop={'DAMP', 'MORE'}, add=['MORE 3', 'DAMP .7 1000000']+lines)
        summary = p.survey.run_one(OUT, name, current, hkl, True)
        lst = (OUT/name/'t.lst').read_text(encoding='latin-1')
        raw, _ = p.restrained(eq, rows, eq['Q']/eq['n'])
        initial = p.base.initial_values(r, np.sqrt(k0))
        errors = p.value_errors(r, .75*raw, p.base.printed_shifts(lst), initial)
        results.append(dict(case=name, distances=[b[0] for b in bonds], errors=errors, summary=summary))
        (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(name, errors['max_error'], flush=True)


if __name__ == '__main__':
    main()
