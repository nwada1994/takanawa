"""Compare the seed-14 tuning input at several WGHT b values (shelxl vs takanawa)."""
import re
import sys
from pathlib import Path

from takanawa import job
from takanawa.dev import compare

original = job.refine_files


def internal(*args, **kwargs):
    kwargs['strict'] = False
    return original(*args, **kwargs)


job.refine_files = internal
src = Path('out/exti/compare')
base = (src / 't.ins').read_text()
hkl = (src / 't.hkl').read_text()
for wght in sys.argv[1:]:
    ins = re.sub(r'(?m)^WGHT .*$', 'WGHT ' + wght, base)
    tag = wght.replace(' ', '_')
    print('WGHT', wght, flush=True)
    result = compare.compare(ins, hkl, Path('out/exti/weight') / tag, name='t', mem='2g')
    print(compare.format_comparison(result), flush=True)
    for row in result.rows:
        if row.item in ('wR2', 'GooF', 'EXTI', 'EXTI su'):
            print('RAW', row.item, row.shelxl, repr(row.takanawa), flush=True)
