"""Compare tuning restraint, occupancy and riding combinations."""
from pathlib import Path
import sys
from takanawa.dev import compare
sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey
from probe_partly_fixed_compare import check_fixed_columns

def run(case, root):
    # 'afix13_h0' keeps the first hydrogen position of the AFIX 13 probe (the one that did not
    # converge in either program); '_free' leaves the parent coordinate free (a control)
    name, *flags = case.split('_')
    case = name
    if case == 'afix137':
        base = survey.probe.ins_text(1)
        hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
        lines = base.splitlines()
        idx = next(i for i, line in enumerate(lines) if line.startswith('C3 1 '))
    else:
        base = survey.micro()
        if case in ('afix13', 'afix23', 'afix43'):
            base = base.replace('SFAC C\n', 'SFAC C H\nDISP H 0 0 0\n')
            base = base.replace('UNIT 12', 'UNIT 12 4')
            lines = base.splitlines()
            parent = 'C3' if case == 'afix13' else 'C2'
            i = next(i for i, line in enumerate(lines) if line.startswith(parent + ' 1 '))
            h = ['AFIX ' + case[4:], 'H1 2 .24 .19 .15 11 -1.2']
            if case == 'afix13' and 'h0' not in flags:
                h[1] = 'H1 2 .303571429 .213333333 .20 11 -1.2'
            if case == 'afix23':
                h.append('H2 2 .26 .10 .16 11 -1.2')
            h.append('AFIX 0')
            lines[i + 2:i + 2] = h
            base = '\n'.join(lines) + '\n'
        hkl = survey.probe.hkl_text(base, d_min=1., seed=14)
        lines = base.splitlines()
        parent = ('C3' if case == 'afix13' else 'C2' if case in ('afix23', 'afix43') else 'C1')
        idx = next(i for i, line in enumerate(lines) if line.startswith(parent + ' 1 '))
    parts = lines[idx].split()
    if 'free' not in flags:
        parts[2] = str(float(parts[2]) + 10)
    if case == 'part':
        parts[5] = '21'
        lines[idx] = ' '.join(parts)
        lines.insert(idx, 'PART 1')
        lines.insert(idx + 3, 'PART 0')
        lines = [x.replace('FVAR .8', 'FVAR .8 .7') for x in lines]
    else:
        lines[idx] = ' '.join(parts)
    extra = {'dfix': 'DFIX 1.45 .02 C1 C2', 'sadi': 'SADI .02 C1 C2 C3 C4',
             'delu': 'DELU .01 C1 C2', 'rigu': 'RIGU .01 C1 C2',
             'eadp': 'EADP C1 C2'}.get(case)
    text = '\n'.join(lines) + '\n'
    if extra:
        text = text.replace('HKLF 4', extra + '\nHKLF 4')
    text = text.replace('L.S. 1', 'L.S. 40\nDAMP 0.7 15')
    with check_fixed_columns():
        return compare.compare(text, hkl, root / '_'.join([case, *flags]), mem='2g')

if __name__ == '__main__':
    result = run(sys.argv[1], Path('out/partly-fixed/combinations'))
    print(compare.format_comparison(result, all_rows=False), flush=True)
