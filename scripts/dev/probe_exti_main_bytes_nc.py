"""EXTI-free non-centrosymmetric and L.S. 0 inputs: .res, .lst and .fcf of the branch against main
(main's src must be in out/exti/main-src/src).  Lines that change from run to run are left out."""
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_exti_nc as nc                       # noqa: E402

root = Path('out/exti/bytes-nc').resolve()
VARIABLE = (b'Memory required', b'memory for data reduction', b'Peak memory', b'CPU time',
            b'elapsed time', b'started at', b'finished at', b'threads on', b'Memory used',
            b'created by takanawa')


def stable(path):
    return b'\n'.join(line for line in path.read_bytes().splitlines()
                      if not any(x in line for x in VARIABLE))


CASES = [('ls0-p-1', 't-ls0-p-1-14', 'LIST 6\nFMAP 2\nPLAN 20\n'),
         ('ls0-p212121', 't-ls0-p212121-79', 'LIST 4\n'),
         ('ls0-p212121-fcf6', 't-ls0-p212121-79', 'LIST 6\nFMAP 2\nPLAN 20\n'),
         ('p21', 't-p21-73', 'LIST 6\nFMAP 2\nPLAN 20\n'),
         ('p1-list4', 't-p1-14', 'LIST 4\n')]
for tag, case, extra in CASES:
    ins, hkl, kind = nc.synthetic(nc.CASES[case])
    ins = nc.without_exti(ins)
    if 'ls0' not in tag:
        ins = ins.replace('L.S. 80', 'L.S. 3')
    ins = nc.shelxl.edited(ins, add=extra.strip().splitlines())
    for rev, path in (('branch', Path('src').resolve()), ('main', Path('out/exti/main-src/src').resolve())):
        w = root / tag / rev
        w.mkdir(parents=True, exist_ok=True)
        for suffix in ('.res', '.lst', '.fcf'):
            (w / ('t' + suffix)).unlink(missing_ok=True)
        (w / 't.ins').write_text(ins, encoding='latin-1')
        (w / 't.hkl').write_text(hkl, encoding='latin-1')
        env = os.environ | {'PYTHONPATH': str(path), 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
        with (w / 'stdout').open('w') as out:
            subprocess.run([sys.executable, '-c', "from takanawa import job; job.run('t', threads=1)"],
                           cwd=w, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
    for ext in ('res', 'lst', 'fcf'):
        pair = [root / tag / rev / ('t.' + ext) for rev in ('main', 'branch')]
        if not all(p.exists() for p in pair):
            continue
        a, b = (stable(p) for p in pair)
        print(tag, ext, 'equal', a == b, len(a), flush=True)
