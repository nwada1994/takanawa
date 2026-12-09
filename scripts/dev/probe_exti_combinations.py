"""Compare tuning EXTI inputs and combinations with SHELXL."""
from pathlib import Path
from takanawa import job
from takanawa.dev import compare

root = Path('out/exti/compare')
base = (root / 't.ins').read_text(encoding='latin-1')
hkl = (root / 't.hkl').read_text(encoding='latin-1')
original = job.refine_files

def internal(*args, **kwargs):
    kwargs['strict'] = False
    return original(*args, **kwargs)
job.refine_files = internal
for name, extra in [('plain', ''), ('damp', 'DAMP 5 10\n'),
                    ('dfix', 'DFIX 1.45 .02 C1 C2\n')]:
    ins = base.replace('EXTI .02', extra + 'EXTI .02')
    print('starting', name, flush=True)
    result = compare.compare(ins, hkl, Path('out/exti/combinations') / name,
                             name='t', mem='2g')
    print(compare.format_comparison(result), flush=True)
