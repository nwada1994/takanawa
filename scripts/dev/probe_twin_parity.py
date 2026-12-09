"""Byte-compare non-twin output against the stage 27a baseline."""
import difflib
import os
from pathlib import Path
import subprocess
import sys
from probe_twin_synth import case

root = Path.cwd()
out = root / 'out/inversion-twin/parity'
ins, hkl = case(79, .3)
ins = ins.replace('TWIN\nBASF 0.2\n', '')

def stable(text):
    return '\n'.join(line for line in text.splitlines()
                     if not any(s in line for s in ('created by takanawa', 'started at ',
                         'finished at ', 'Memory required', 'Memory used', 'memory used',
                         ' memory ', 'seconds', ' at 0:', ' at 1:', ' at 2:'))) + '\n'

for name, extra in [('list4', 'LIST 4'), ('list6', 'LIST 6'), ('dfix', 'DFIX 1.6 0.02 S1 O2\nLIST 4')]:
    text = ins.replace('HKLF 4', extra+'\nHKLF 4')
    for variant, source in [('base', root/'out/inversion-twin/baseline/src'), ('new', root/'src')]:
        directory = out/name/variant
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        env = dict(os.environ, PYTHONPATH=str(source), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        subprocess.run([sys.executable, '-m', 'takanawa', 't', '-t1'], cwd=directory, env=env,
                       stdout=subprocess.DEVNULL, check=True)
    for ext in ('res', 'lst', 'fcf'):
        a = (out/name/'base'/('t.'+ext)).read_text(encoding='latin-1')
        b = (out/name/'new'/('t.'+ext)).read_text(encoding='latin-1')
        if ext in ('res', 'lst'):
            a, b = stable(a), stable(b)
        if not a or not b:
            raise RuntimeError('%s %s empty' % (name, ext))
        print(name, ext, 'equal', a == b)
        if a != b:
            print(''.join(difflib.unified_diff(a.splitlines(True),b.splitlines(True)))[:5000])
