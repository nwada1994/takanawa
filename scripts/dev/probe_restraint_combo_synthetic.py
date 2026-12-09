"""Compare mixed synthetic restraints with SHELXL."""
import argparse
import json
from pathlib import Path
import numpy as np
import probe_dfix_weights as p
import probe_dfix_final as final
from takanawa.dev import shelxl

OUT = Path('out/restraint-combinations')

def case(angles, cycles, group='centric', drop=()):
    text = p.micro(group).replace('90 90 90', angles, 1)
    lines = text.splitlines()
    copies = []
    for i, line in enumerate(lines):
        if line.startswith(tuple('C%d 1 ' % n for n in range(1, 7))):
            fields = line.split()
            fields[0] = 'C%d' % (int(fields[0][1:]) + 6)
            fields[2] = '%.9f' % ((float(fields[2]) + .42) % 1)
            fields[3] = '%.9f' % ((float(fields[3]) + .35) % 1)
            fields[4] = '%.9f' % ((float(fields[4]) + .31) % 1)
            copies.extend([' '.join(fields), lines[i+1]])
    pos = lines.index('HKLF 4')
    lines[pos:pos] = copies
    text = '\n'.join(lines).replace('UNIT 12', 'UNIT 24').replace('UNIT 6\n', 'UNIT 12\n') + '\n'
    hkl = p.data(text, dmin=1.1)
    _, eq = p.state(text, hkl)
    text = p.base.scenarios.with_osf(text, np.sqrt(eq['k']))
    # At (75,105,80), C4--C5 is 2.03053 A, between the two programs'
    # default carbon bond cutoffs. Make the intended graph explicit so the
    # ISOR terminal sigma tests its formula, independently of D-22's radii.
    # --drop BIND reproduces the original automatic-connectivity discrepancy.
    commands = ['MORE 3', 'DEFS .02 .1 .02 .04', 'BIND C4 C5', 'BIND C10 C11', 'DFIX 1.6 .04 C1 C2',
                'DANG 2.5 .08 C1 C3', 'SADI .04 C1 C2 C2 C3',
                'FLAT .1 C1 C2 C3 C4', 'CHIV 0 .1 C3',
                'SIMU .01 .02 2 C1 C2', 'ISOR .02 .04 C5', 'XNPD .001']
    return shelxl.edited(text, ls_cycles=cycles, add=[c for c in commands if c.split()[0] not in drop]), hkl

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('angles')
    parser.add_argument('cycles', type=int)
    parser.add_argument('--group', default='centric')
    parser.add_argument('--drop', nargs='*', default=[])
    args = parser.parse_args()
    text, hkl = case(args.angles, args.cycles, args.group, args.drop)
    name = 'synthetic-%s-%s-%d%s' % (args.group, args.angles.replace(' ', '-'), args.cycles,
                                     '-without-' + '-'.join(args.drop) if args.drop else '')
    result = final.run_case(OUT, name, text, hkl, statistics_only=args.cycles < 2)
    result['compared'] = sum(row.get('ok') is True and not row.get('summary') for row in result['rows'])
    print(json.dumps({k: result[k] for k in ('n_restraints', 'restrained_goof', 'last_shift', 'shelxl_last_shift', 'converged', 'failures', 'compared')}))
    if result['failures'] or result['n_restraints'] != result['shelxl']['n_restraints'] or (args.cycles >= 2 and (not result['converged'] or not result['compared'])):
        raise SystemExit(1)
