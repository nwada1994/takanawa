"""Compare the outputs of COD deposits without EXTI (2 cycles, LIST 4/6) between main and the branch.
main's src must be in out/exti/main-src/src."""
import os
import re
import subprocess
import sys
from pathlib import Path

from takanawa.dev import cifref, shelxl

root = Path('out/exti/bytes-cod').resolve()
VARIABLE = (b'Memory required', b'memory for data reduction', b'Peak memory', b'CPU time',
            b'elapsed time', b'started at', b'finished at', b'threads on', b'Memory used',
            b'created by takanawa')


def stable(path):
    return b'\n'.join(line for line in path.read_bytes().splitlines()
                      if not any(x in line for x in VARIABLE))


for number, listing in (('2020001', 'LIST 6'), ('2023023', 'LIST 4'), ('2023218', 'LIST 6')):
    d = cifref.read_deposit(Path('tests/data/cod/stage4') / (number + '.cif'))
    ins = shelxl.with_disp(shelxl.edited(d.res_text, drop={'ACTA', 'LIST'}, ls_cycles=2),
                           d.reference.dispersion)
    ins = re.sub(r'(?im)^\s*EXTI\b[^\n]*\n', '', ins)
    ins = ins.replace('HKLF', listing + '\nHKLF', 1)
    for rev, path in (('branch', Path('src').resolve()), ('main', Path('out/exti/main-src/src').resolve())):
        w = root / number / rev
        w.mkdir(parents=True, exist_ok=True)
        (w / 't.ins').write_text(ins, encoding='latin-1')
        (w / 't.hkl').write_text(d.hkl_text, encoding='latin-1')
        env = os.environ | {'PYTHONPATH': str(path), 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
        with (w / 'stdout').open('w') as out:
            subprocess.run([sys.executable, '-c', "from takanawa import job; job.run('t', threads=1)"],
                           cwd=w, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
    for ext in ('res', 'lst', 'fcf'):
        a, b = (stable(root / number / rev / ('t.' + ext)) for rev in ('main', 'branch'))
        print(number, listing, ext, 'equal', a == b, len(a), flush=True)
