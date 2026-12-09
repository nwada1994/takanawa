"""Observe mirror site classification for fixed y values."""
from pathlib import Path
import sys
from takanawa.dev import shelxl
sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey
root = Path('out/partly-fixed/conflict')
for value in (0.0, 0.005, 0.25):
    base = survey.micro().replace('LATT 1\n', 'LATT 1\nSYMM X,-Y,Z\n').replace('UNIT 12', 'UNIT 22')
    lines = base.splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith('C1 1 '))
    parts = lines[i].split()
    parts[3:6] = [str(10 + value), '.125', '10.5']
    lines[i] = ' '.join(parts)
    text = '\n'.join(lines) + '\n'
    folder = root / str(value)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'cmp.ins').write_text(text)
    (folder / 'cmp.hkl').write_text(survey.probe.hkl_text(survey.micro(), d_min=1., seed=14))
    p = shelxl.run(folder, 'cmp', flags=('-t1',), mem='2g', timeout=120)
    print('value', value, 'rc', p.returncode, flush=True)
    print('\n'.join(line for line in p.stdout.splitlines() if 'parameter' in line or '**' in line), flush=True)
    if (folder / 'cmp.res').exists():
        print('\n'.join(line for line in (folder / 'cmp.res').read_text().splitlines() if line.startswith('C1 ')), flush=True)
