"""Run a parity case with a verified takanawa source tree."""
import os
from pathlib import Path
import subprocess
import sys

from restraint_table_completion import completed


def run(src, dest, *, fixed_time=False):
    src = Path(src).resolve()
    if not (src / 'takanawa' / '__init__.py').is_file():
        raise FileNotFoundError(f'takanawa source tree missing: {src}')
    env = dict(os.environ, PYTHONPATH=str(src))
    code = '''
import datetime
from pathlib import Path
import sys
expected = Path(sys.argv[1]).resolve()
if Path(sys.path[1]).resolve() != expected:
    raise RuntimeError(f"Unexpected sys.path: {sys.path!r}")
import takanawa
actual = Path(takanawa.__file__).resolve()
if not actual.is_relative_to(expected):
    raise RuntimeError(f"Imported takanawa from {actual}, expected inside {expected}")
from takanawa import job
from takanawa.job import run
if sys.argv[3] == 'fixed':
    from types import SimpleNamespace
    job.time = SimpleNamespace(perf_counter=lambda: 0.0, strftime=lambda fmt: '00:00:00 on 01-Jan-2026' if '%d' in fmt else '00:00:00')
from takanawa.shelx import write_res
title = write_res.title_lines
write_res.title_lines = lambda name, now=None: title(name, datetime.datetime(2026, 1, 1))
sys.exit(run(sys.argv[2], threads=1))
'''
    with (dest / 'stdout.txt').open('w') as stdout:
        subprocess.run([sys.executable, '-c', code, str(src), str(dest / 't'), 'fixed' if fixed_time else 'normal'],
                       env=env, check=True, stdout=stdout)
    completed(dest, takanawa=True)
