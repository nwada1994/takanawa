"""Predeclared held-out coordinate comparisons, plus a tuning noncentrosymmetric case."""
from pathlib import Path
import sys
from takanawa.dev import compare
sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey
from probe_partly_fixed_compare import check_fixed_columns

def run(case, root):
    base = survey.micro()
    seed = 149
    axis = 0
    if case == 'mono':
        seed, axis = 151, 2
        base = base.replace('14 15 16 90 90 90', '14 15 16 90 105 90')
        base = base.replace('LATT 1\n', 'LATT 1\nSYMM -X,0.5+Y,0.5-Z\n')
    elif case == 'noncentro_tuning':
        seed = 15
        base = base.replace('LATT 1\n', 'LATT -1\nSYMM 0.5-X,-Y,0.5+Z\n'
                            'SYMM -X,0.5+Y,0.5-Z\nSYMM 0.5+X,0.5-Y,-Z\n')
    elif case == 'fourfold':
        seed, axis = 151, 2
        base = base.replace('14 15 16 90 90 90', '14 14 16 90 90 90')
        base = base.replace('LATT 1\n', 'LATT 1\nSYMM -Y,X,Z\n'
                            'SYMM -X,-Y,Z\nSYMM Y,-X,Z\n')
    lines = base.splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
    parts = lines[i].split()
    if case == 'inversion':
        parts[2:6] = ['0', '0', '0', '10.5']
    elif case == 'fourfold':
        parts[2:6] = ['0', '0', '.2', '10.25']
    lines[i] = ' '.join(parts)
    base = '\n'.join(lines) + '\n'
    hkl = survey.probe.hkl_text(base, d_min=1.0, seed=seed)
    parts[2 + axis] = str(float(parts[2 + axis]) + 10)
    lines[i] = ' '.join(parts)
    text = ('\n'.join(lines) + '\n').replace('L.S. 1', 'L.S. 40\nDAMP 0.7 15')
    with check_fixed_columns():
        return compare.compare(text, hkl, root / case, mem='2g')

if __name__ == '__main__':
    result = run(sys.argv[1], Path('out/partly-fixed/heldout'))
    print(compare.format_comparison(result, all_rows=False), flush=True)
