"""Compare outputs to the unchanged main worktree on nonnegative PART models."""
from pathlib import Path
import os
import re
import subprocess
import sys
import compare_eadp_exyz as cases

root = Path.cwd()
main = Path(str(Path.home()) + '/claude/takanawa')
out = root / 'out/negative-part/baseline'
for name in ('t_eadp2', 't_restr_all', 't_riding_eadp', 't_disorder_eadp'):
    ins, hkl = cases.CASES[name][1]()
    files = {}
    for label, source in (('main', main), ('branch', root)):
        d = out / name / label
        d.mkdir(parents=True, exist_ok=True)
        (d / 't.ins').write_text(ins)
        (d / 't.hkl').write_text(hkl)
        env = dict(os.environ, PYTHONPATH=str(source / 'src'))
        p = subprocess.run([sys.executable, '-m', 'takanawa', 't', '-t1'], cwd=d, env=env,
                           capture_output=True, text=True)
        if p.returncode:
            raise RuntimeError(f'{name} {label}: {p.stdout} {p.stderr}')
        files[label] = {ext: (d / ('t.' + ext)).read_bytes() for ext in ('res', 'lst', 'fcf')}
    for ext in files['main']:
        a, b = files['main'][ext], files['branch'][ext]
        if ext in ('lst', 'res'):
            def stable(data):
                return b'\n'.join(line for line in data.splitlines() if not re.search(
                    rb'(?i)(elapsed|memory|required|finished at|started at|created by|time:|seconds|date)', line))
            a, b = stable(a), stable(b)
        print(name, ext, 'equal' if a == b else 'DIFFERENT', flush=True)
