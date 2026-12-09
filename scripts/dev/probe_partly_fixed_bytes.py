"""Compare unchanged inputs against the main checkout's output files."""
from pathlib import Path
import os
import re
import subprocess
import sys
sys.path.insert(0, 'scripts/dev')
import probe_restraints_survey as survey

root = Path('out/partly-fixed/bytes').resolve()
main = Path(str(Path.home()) + '/claude/takanawa')
current = Path.cwd()
python = str(main / 'env/bin/python')
base = survey.micro().replace('L.S. 1', 'L.S. 3\nLIST 4')
hkl = survey.probe.hkl_text(survey.micro(), d_min=1., seed=14)
cases = {
    'plain': base,
    'ls0': base.replace('L.S. 3', 'L.S. 0'),
    'dfix': base.replace('HKLF 4', 'DFIX 1.45 .02 C1 C2\nHKLF 4'),
    'delu': base.replace('HKLF 4', 'DELU .01 C1 C2\nHKLF 4'),
}

def stable(path):
    text = path.read_bytes().decode('latin-1')
    return '\n'.join(line for line in text.splitlines()
        if not re.search(r'created by .* at | started at |finished at |Memory required|'
                         r'Maximum memory for data reduction|Mean shift/esd.* at \d\d:', line))

for name, text in cases.items():
    for label, checkout in [('main', main), ('branch', current)]:
        d = root / name / label
        d.mkdir(parents=True, exist_ok=True)
        (d / 'cmp.ins').write_text(text)
        (d / 'cmp.hkl').write_text(hkl)
        env = dict(os.environ, PYTHONPATH=str(checkout / 'src'), OMP_NUM_THREADS='1',
                   OPENBLAS_NUM_THREADS='1')
        proc = subprocess.run([python, '-m', 'takanawa', 'cmp', '-t1'], cwd=d,
                              env=env, capture_output=True, text=True, timeout=300)
        print(name, label, 'return', proc.returncode, flush=True)
        (d / 'stdout.txt').write_text(proc.stdout)
    for suffix in ('res', 'lst', 'fcf'):
        left, right = (root / name / label / ('cmp.' + suffix) for label in ('main', 'branch'))
        if not left.exists() or not right.exists():
            print(name, suffix, 'MISSING', flush=True)
        else:
            print(name, suffix, 'SAME' if stable(left) == stable(right) else 'DIFFERENT', flush=True)
