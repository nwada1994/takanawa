"""Compare tuning twofold and mirror partial coordinate constraints."""
from pathlib import Path
import sys
from takanawa.dev import compare
sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey
from probe_partly_fixed_compare import check_fixed_columns

def run(case, root):
    axis = case.startswith('axis')
    base = survey.micro().replace('LATT 1\n',
        'LATT 1\nSYMM -X,Y,-Z\n' if axis else 'LATT 1\nSYMM X,-Y,Z\n')
    base = base.replace('UNIT 12', 'UNIT 22')
    lines = base.splitlines()
    index = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
    parts = lines[index].split()
    parts[2:6] = (['0', '.133333', '0', '10.5'] if axis else
                  ['.142857', '0', '.125', '10.5'])
    lines[index] = ' '.join(parts)
    base = '\n'.join(lines) + '\n'
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=15)
    index = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
    parts = lines[index].split()
    slot = {'axis_sym': 2, 'axis_free': 3, 'mirror_sym': 3, 'mirror_free': 2}[case]
    parts[slot] = str(float(parts[slot]) + 10)
    lines[index] = ' '.join(parts)
    ins = ('\n'.join(lines) + '\n').replace('L.S. 1', 'L.S. 40\nDAMP 0.7 15')
    with check_fixed_columns():
        return compare.compare(ins, hkl, root / case, mem='2g')

if __name__ == '__main__':
    result = run(sys.argv[1], Path('out/partly-fixed/special'))
    print(compare.format_comparison(result, all_rows=False), flush=True)
