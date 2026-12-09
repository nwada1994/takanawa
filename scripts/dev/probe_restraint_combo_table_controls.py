import io,re,difflib
import probe_restraint_combo_extra as extra
import probe_dfix_final as final
from takanawa import job
p=extra.OUT
text,hkl=extra.case('residue_eqiv',0)
blocks=re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n',re.S)
for name,drop in [('no-star','DFIX_*'),('no-explicit','DFIX 1.6 .04 C1_2'),('no-eqiv-dfix','DFIX_1 4'),('no-sadi-eqiv','SADI_1'),('no-original-dfix','DFIX 1.6 .04 C1_1')]:
    t='\n'.join(x for x in text.splitlines() if not x.startswith(drop))+'\n'
    try:
        result=final.run_case(p,'table-'+name,t,hkl,statistics_only=True)
        dest=p/'takanawa'/('table-'+name)
        job.run(str(dest/'t'),threads=1,stream=io.StringIO())
        a=blocks.findall((p/'shelxl'/('table-'+name)/'t.lst').read_text(encoding='latin-1'))
        b=blocks.findall((dest/'t.lst').read_text(encoding='latin-1'))
        print(name, 'same', bool(a and b and a[0]==b[0]),flush=True)
        if a and b: print(''.join(difflib.unified_diff(a[0].splitlines(True),b[0].splitlines(True))),flush=True)
    except Exception as e: print(name,type(e).__name__,e,flush=True)
