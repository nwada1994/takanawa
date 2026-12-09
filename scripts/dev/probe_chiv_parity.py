"""Compare CHIV-free output bytes with a git-archived main checkout."""
import os
from pathlib import Path
import subprocess
import sys
import probe_dfix_weights as p
from takanawa.dev import cifref

root = Path.cwd()
base = p.micro()
hkl = p.data(base, dmin=1.1)
cases = {'none': [], 'dfix': ['DFIX 1.6 .02 C1 C2'],
         'dang': ['DANG 2.6 .07 C1 C3'],
         'sadi': ['SADI .02 C1 C2 C3 C4']}
inputs = [(case, p.shelxl.edited(base, ls_cycles=5, add=commands), hkl)
          for case, commands in cases.items()]
for number in ('2333601', '2506278'):
    deposit = cifref.read_deposit(root/'tests/data'/(number+'.cif'))
    inputs.append((number, p.shelxl.edited(deposit.res_text, ls_cycles=1, drop={'ACTA'}), deposit.hkl_text))
for case, text, hkl in inputs:
    dirs = []
    for version, source in [('main', root/'out/chiv/main/src'), ('chiv', root/'src')]:
        directory = root/'out/chiv/parity'/case/version
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text, encoding='latin-1')
        (directory/'t.hkl').write_text(hkl, encoding='latin-1')
        env = os.environ.copy()
        env['PYTHONPATH'] = str(source)
        subprocess.run([sys.executable, '-c', 'import datetime; from takanawa.shelx import write_res; original=write_res.title_lines; write_res.title_lines=lambda name, now=None: original(name, datetime.datetime(2026, 1, 1)); from takanawa.job import refine_files; refine_files("t.ins", strict=False)'],
                       cwd=directory, env=env, check=True, capture_output=True)
        dirs.append(directory)
    files = ('t.res',)
    for filename in files:
        assert (dirs[0]/filename).read_bytes() == (dirs[1]/filename).read_bytes(), (case, filename)
    print(case, ', '.join(files), 'identical', flush=True)
