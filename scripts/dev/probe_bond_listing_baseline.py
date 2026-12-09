"""Compare BOND-free files against the baseline code in an exported tree."""
from pathlib import Path
import difflib
import os
import re
import subprocess
import sys

root = Path.cwd()
base = root/'out/bond-listing'
inputs = [base/'basic', base/'names/parts/shelxl',
          base/'constraint/t_exyz_same_site/shelxl']
for number, source in enumerate(inputs, 1):
    text = (source/'t.ins').read_text()
    text = '\n'.join(line for line in text.splitlines() if not line.startswith('BOND'))+'\n'
    hkl = (source/'t.hkl').read_text()
    paths = []
    for program in ('main', 'current'):
        directory = base/'baseline'/str(number)/program
        directory.mkdir(parents=True, exist_ok=True)
        (directory/'t.ins').write_text(text)
        (directory/'t.hkl').write_text(hkl)
        env = os.environ.copy()
        env['PYTHONPATH'] = str(base/'main-tree/src' if program == 'main' else root/'src')
        result = subprocess.run([sys.executable, '-c',
            'from takanawa import job; import sys; job.run(sys.argv[1], threads=1)',
            str(directory/'t')], env=env, capture_output=True, text=True, timeout=180)
        print(number, program, result.returncode, result.stdout[-200:], result.stderr[-200:], flush=True)
        paths.append(directory)
    for ext in ('res', 'fcf', 'lst'):
        a,b = [(directory/('t.'+ext)).read_text().splitlines() for directory in paths]
        def keep(line):
            return not re.search(r'started at|finished at|Memory required|Maximum memory for data reduction', line)
        a,b = [list(filter(keep, rows)) for rows in (a,b)]
        diff = list(difflib.unified_diff(a,b,fromfile='main',tofile='current',lineterm=''))
        (base/'baseline'/str(number)/(ext+'.diff')).write_text('\n'.join(diff)+'\n')
        print(number, ext, 'equal' if not diff else 'diff lines %d' % len(diff), flush=True)
