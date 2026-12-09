"""Finite differences for distance derivatives used by SADI."""
import json
from pathlib import Path
import re
import probe_dfix_weights as p

OUT = Path('out/sadi/derivatives')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    riding = p.survey.probe.ins_text(1)
    riding = '\n'.join(line for line in riding.splitlines() if not line.startswith(('O2', 'PART')))
    riding = riding.replace('FVAR 1.0 0.6', 'FVAR .8')+'\n'
    special = p.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    special = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', special, flags=re.M)
    cases = [('eqiv', p.micro(), ('C1', 'C2'), '-x,-y,-z'),
             ('riding_external', riding, ('O1', 'H3A'), 'x,y,z'),
             ('riding_parent', riding, ('C3', 'H3A'), 'x,y,z'),
             ('special', special, ('C1', 'C2'), 'x,y,z')]
    results = []
    for name, text, labels, operation in cases:
        r, _ = p.state(text, p.data(text, dmin=1.1, seed=143))
        result = p.finite_difference(r, labels, operation)
        results.append(dict(case=name, **result))
        print(name, result['max_error'], flush=True)
    (OUT/'results.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
