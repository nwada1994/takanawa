"""Run takanawa on the 40 saved inputs of the listing survey (28 of step L-0 and 12 added in
step L-6-0) and keep its listing and standard output for the comparisons with SHELXL (step L-6a).

usage: probe_listing_format.py LABEL [CASE...]

$L6_SRC: the src directory of the takanawa to run (this checkout's by default).
The inputs (t.ins, t.hkl) are read from the SHELXL directories: out/l6survey/<case>/shelxl of the
main checkout (the added inputs) or out/listing-survey/<case>/shelxl (the saved ones).  The output
goes to out/<LABEL>/<case>/takanawa/ of this checkout.  SHELXL is not run.  The cases are run
four at a time, each in a process of its own.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
MAIN = Path(str(Path.home()) + '/claude/takanawa')
SOURCES = (MAIN / 'out/l6survey', MAIN / 'out/listing-survey')


def shelxl_dir(case):
    for base in SOURCES:
        d = base / case / 'shelxl'
        if (d / 't.ins').exists() and (d / 't.hkl').exists():
            return d
    return None


def all_cases():
    return sorted({p.name for base in SOURCES for p in base.iterdir()
                   if p.is_dir() and shelxl_dir(p.name) is not None})


def run_one(args):
    label, case = args
    src = shelxl_dir(case)
    dest = ROOT / 'out' / label / case / 'takanawa'
    dest.mkdir(parents=True, exist_ok=True)
    (dest / 't.ins').write_bytes((src / 't.ins').read_bytes())
    (dest / 't.hkl').write_bytes((src / 't.hkl').read_bytes())
    for suffix in ('lst', 'res', 'fcf', 'cif'):
        (dest / ('t.' + suffix)).unlink(missing_ok=True)
    # run as `takanawa t -t1` in the directory of the case, as shelxl was run for the saved listings
    code = ('import inspect, io, sys\nfrom takanawa import job\n'
            's = io.StringIO()\n'
            'more = {"flags": {"t": 1}} if "flags" in inspect.signature(job.run).parameters else {}\n'
            'rc = job.run("t", threads=1, stream=s, **more)\n'
            'open("t-stdout.txt", "w").write(s.getvalue())\n')
    started = time.time()
    # this checkout's takanawa, or the one in $L6_SRC (the main checkout's src for the listings
    # of before a change)
    env = dict(os.environ, PYTHONPATH=os.environ.get('L6_SRC', str(ROOT / 'src')))
    p = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True,
                       cwd=str(dest), env=env)
    (dest / 'stdout.txt').write_text((dest / 't-stdout.txt').read_text() if (dest / 't-stdout.txt').exists() else '')
    (dest / 't-stdout.txt').unlink(missing_ok=True)
    if p.returncode:
        (dest / 'error.txt').write_text(p.stderr)
    return case, p.returncode, time.time() - started


def main():
    label = sys.argv[1]
    only = sys.argv[2:]
    cases = [c for c in all_cases() if not only or c in only]
    with ProcessPoolExecutor(4) as pool:
        for case, rc, seconds in pool.map(run_one, [(label, c) for c in cases]):
            print('%-16s rc=%s %.0fs' % (case, rc, seconds), flush=True)


if __name__ == '__main__':
    main()
