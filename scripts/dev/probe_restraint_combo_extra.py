"""Additional mixed-restraint comparisons, retaining each program's outputs."""
import argparse
import json
from pathlib import Path
import re

import probe_restraint_combo_synthetic as base
import probe_dfix_final as final
from takanawa.dev import shelxl

OUT = Path('out/restraint-combinations/extra')


def case(name, cycles):
    text, hkl = base.case('90 90 90', cycles)
    if name == 'disorder':
        text = re.sub(r'(?m)^(FVAR \S+)$', r'\1 .6 .3', text)
        text = text.replace('C7 1 ', 'PART 1 21\nC7 1 ', 1)
        text = text.replace('C8 1 ', 'PART 2 31\nC8 1 ', 1)
        text = text.replace('C9 1 ', 'PART 0\nC9 1 ', 1)
        text = shelxl.edited(text, drop={'CHIV'}, add=['SUMP 1 .01 1 2 1 3'])
        hkl = base.p.data(text, dmin=1.1)
        _, eq = base.p.state(text, hkl)
        text = base.p.base.scenarios.with_osf(text, base.np.sqrt(eq['k']))
    elif name == 'residue_eqiv':
        text = text.replace('C1 1 ', 'RESI 1 LIG\nC1 1 ', 1)
        text = text.replace('C7 1 ', 'RESI 2 LIG\nC7 1 ', 1)
        text = text.replace('BIND C10 C11', 'BIND C4_2 C5_2')
        for i in range(7, 13):
            text = re.sub(r'(?m)^C'+str(i)+r'(?= 1 )', 'C'+str(i-6), text)
        text = shelxl.edited(text, add=['EQIV $1 1-X,1-Y,1-Z',
            'DFIX_* 1.6 .04 C1 C2', 'DFIX 1.6 .04 C1_2 C2_2',
            'DFIX_1 4 .2 C3 C4_$1', 'SADI_1 .2 C3 C4_$1 C4 C5'])
        # Existing unqualified restraints must refer to the first residue.
        for label in ('C1','C2','C3','C4','C5'):
            text = re.sub(r'(?m)^(DFIX 1\.6 \.04|DANG 2\.5 \.08|SADI \.04|FLAT \.1|CHIV 0 \.1|SIMU \.01 \.02 2|ISOR \.02 \.04|BIND) (.*)$',
                          lambda m: m.group(1)+' '+re.sub(r'\b'+label+r'\b(?!_)',label+'_1',m.group(2)), text)
    elif name == 'strong_defs':
        text = text.replace('DFIX 1.6 .04 C1 C2', 'DFIX 1.65 .0001 C1 C2\nDEFS .05 .12 .03 .06\nDANG 2.1 C4 C5')
    elif name == 'multi_simu':
        text = shelxl.edited(text, add=['SIMU .01 .02 2 C7 C8'])
    else:
        raise ValueError(name)
    return text, hkl


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('name')
    parser.add_argument('cycles', type=int)
    args = parser.parse_args()
    text, hkl = case(args.name, args.cycles)
    result = final.run_case(OUT, f'{args.name}-{args.cycles}', text, hkl, statistics_only=args.cycles < 2)
    compared = sum(row.get('ok') is True and not row.get('summary') for row in result['rows'])
    report = {k: result[k] for k in ('n_restraints', 'restrained_goof', 'last_shift', 'shelxl_last_shift', 'converged', 'failures')}
    report.update(shelxl_n=result['shelxl']['n_restraints'], shelxl_goof=result['shelxl']['restrained_goof'], compared=compared)
    print(json.dumps(report), flush=True)
    if result['n_restraints'] != result['shelxl']['n_restraints'] or (args.cycles != 1 and result['failures']) or (args.cycles >= 2 and (not result['converged'] or not compared)):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
