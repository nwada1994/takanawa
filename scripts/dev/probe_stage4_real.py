"""Run deposited stage 4 examples through SHELXL and current takanawa."""
from pathlib import Path
import json
import subprocess
import sys
from takanawa.dev import cifref, shelxl

out = Path('out/stage4-survey/real').resolve()
for arg in sys.argv[1:]:
    path = Path(arg)
    deposit = cifref.read_deposit(path)
    directory = out / path.stem
    directory.mkdir(parents=True, exist_ok=True)
    ins = shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=100)
    (directory / 't.ins').write_text(ins, encoding='latin-1')
    (directory / 't.hkl').write_text(deposit.hkl_text, encoding='latin-1')
    result = shelxl.run(directory, 't', flags=('-t1',), mem='2g', timeout=300)
    (directory / 'shelxl.stdout').write_text(result.stdout + result.stderr)
    lst = (directory / 't.lst').read_text(encoding='latin-1') if (directory / 't.lst').exists() else ''
    tkdir = directory / 'takanawa'
    tkdir.mkdir(exist_ok=True)
    (tkdir / 't.ins').write_text(ins, encoding='latin-1')
    (tkdir / 't.hkl').write_text(deposit.hkl_text, encoding='latin-1')
    tk = subprocess.run([sys.executable, '-m', 'takanawa', str(tkdir / 't')], capture_output=True, text=True, timeout=180)
    (directory / 'takanawa.stdout').write_text(tk.stdout + tk.stderr)
    print(json.dumps({'id': path.stem, 'shelxl_return': result.returncode, 'errors': shelxl.read_listing(lst).errors, 'tk_return': tk.returncode}), flush=True)
