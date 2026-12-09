"""Add EXTI .02 to a COD deposit (tuning) and compare, with and without it.
Usage: probe_exti_cod.py NUMBER [control]"""
import re
import sys
from pathlib import Path

from takanawa import job
from takanawa.dev import cifref, compare, shelxl

original = job.refine_files
job.refine_files = lambda *a, **kw: original(*a, **{**kw, 'strict': False})
number = sys.argv[1]
control = len(sys.argv) > 2 and sys.argv[2] == 'control'
path = Path('tests/data/cod/stage4/%s.cif' % number)
if not path.exists():
    path = Path('tests/data/cod/%s.cif' % number)
d = cifref.read_deposit(path)
ins = shelxl.with_disp(shelxl.edited(d.res_text, drop={'ACTA'}, ls_cycles=100),
                       d.reference.dispersion)
ins = re.sub(r'(?im)^\s*EXTI\b[^\n]*\n', '', ins)
if not control:
    ins = ins.replace('FVAR ', 'EXTI .02\nFVAR ', 1)
r = compare.compare(ins, d.hkl_text, 'out/exti/cod/%s%s' % (number, '-control' if control else ''),
                    name='t', mem='2g')
print(compare.format_comparison(r, all_rows=True), flush=True)
