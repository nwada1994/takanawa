"""Compare a few BUMP thresholds with published radii; outputs stay in out/bump."""
from pathlib import Path
import re
from takanawa.dev import shelxl
import probe_restraints_survey as survey
import probe

PAIRS = [('C','C'),('C','N'),('C','O'),('N','O'),('O','O'),('C','H'),('H','H'),('C','S'),('C','CL')]
SFAC = ['C','N','O','H','S','CL']

def make_input(distances):
    lines = ['TITL BUMP source probe', 'CELL .71073 100 100 100 90 90 90',
             'ZERR 1 .001 .001 .001 0 0 0', 'LATT -1', 'SFAC ' + ' '.join(SFAC),
             'UNIT 7 2 4 3 1 1', 'L.S. 0', 'MORE 3', 'BUMP', 'FVAR 1',
             'CONN 0 ' + ' '.join('A%d%s' % (i, 'AB'[j]) for i, pair in enumerate(PAIRS) for j, e in enumerate(pair) if e != 'H')]
    for i, ((a,b), d) in enumerate(zip(PAIRS, distances)):
        x = .1 + (i % 3)*.25
        y = .1 + (i // 3)*.25
        for k, (element, pos) in enumerate(((a, x), (b, x+d/100))):
            lines.append('%s%d%s %d %.8f %.8f .17 11 .04' % ('H' if element == 'H' else 'A', i, 'AB'[k], SFAC.index(element)+1, pos, y))
    return '\n'.join(lines + ['HKLF 4', 'END', ''])

def main():
    output = Path('out/bump')
    output.mkdir(parents=True, exist_ok=True)
    hkl = probe.hkl_text(survey.micro(), d_min=1.0, seed=14)
    for name, distances in [('below', [3.29, 2.99, 2.79, 2.49, 1.9, 1.5, 1.0, 3.29, 2.2]), ('above', [3.31, 3.01, 2.81, 2.51, 2.31, 1.5, 1.0, 3.31, 2.2]), ('oxygen_below', [3.31, 3.01, 2.81, 2.51, 2.29, 1.5, 1.0, 3.31, 2.2])]:
        row = survey.run_one(output, name, make_input(distances), hkl)
        lst = (output/name/'t.lst').read_text(encoding='latin-1')
        print('\n'.join(x for x in lst.splitlines() if 'BUMP' in x or 'A0A' in x or ' BUMP ' in x), flush=True)

if __name__ == '__main__':
    main()
