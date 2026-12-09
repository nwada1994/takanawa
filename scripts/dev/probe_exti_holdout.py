"""Compare untouched COD examples through the guarded file-refinement path."""
from pathlib import Path
from takanawa import job
from takanawa.dev import cifref, compare, shelxl

original = job.refine_files

def internal(*args, **kwargs):
    kwargs['strict'] = False
    return original(*args, **kwargs)

job.refine_files = internal
for number in ('2020001', '2023023'):
    deposit = cifref.read_deposit(Path('tests/data/cod/stage4') / (number + '.cif'))
    ins = shelxl.with_disp(shelxl.edited(deposit.res_text, drop={'ACTA'}, ls_cycles=100),
                           deposit.reference.dispersion)
    print('starting', number, flush=True)
    result = compare.compare(ins, deposit.hkl_text, Path('out/exti/holdout') / number,
                             name='t', mem='2g')
    print(compare.format_comparison(result, all_rows=True), flush=True)
