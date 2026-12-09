"""Check AFIX 13 with extinction on a tuning deposit."""
from pathlib import Path
from takanawa import job
from takanawa.dev import cifref, compare, shelxl
original=job.refine_files
def internal(*args,**kwargs):
    kwargs['strict']=False
    return original(*args,**kwargs)
job.refine_files=internal
d=cifref.read_deposit(Path('tests/data/cod/2023085.cif'))
ins=shelxl.with_disp(shelxl.edited(d.res_text,drop={'ACTA'},ls_cycles=100),d.reference.dispersion)
ins=ins.replace('FVAR ', 'EXTI .02\nFVAR ', 1)
print('AFIX 13 count',ins.count('AFIX 13')+ins.count('AFIX  13'),flush=True)
r=compare.compare(ins,d.hkl_text,'out/exti/afix13',name='t',mem='2g')
print(compare.format_comparison(r,all_rows=True),flush=True)
