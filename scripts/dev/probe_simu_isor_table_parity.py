from pathlib import Path
import probe_restraints_survey as survey
from takanawa.dev import shelxl
from restraint_table_parity_runner import run
root=Path.cwd(); out=root/'out/restraint-table-2/simu-isor/parity'; base=survey.micro(); hkl=survey.probe.hkl_text(base,d_min=1,seed=14)
for name,commands in [('none',[]),('dfix',['DFIX 1.6 C1 C2'])]:
 text=shelxl.edited(base,ls_cycles=1,add=commands)
 for variant,src in [('main',root/'out/restraint-table-2/simu-isor/main-baseline/src'),('current',root/'src')]:
  dst=out/name/variant; dst.mkdir(parents=True,exist_ok=True)
  (dst/'t.ins').write_text(text); (dst/'t.hkl').write_text(hkl)
  run(src,dst,fixed_time=True)
 left=(out/name/'main'/'t.lst').read_bytes(); right=(out/name/'current'/'t.lst').read_bytes()
 print(name, 'MATCH' if left==right else 'DIFF',flush=True)
 if left!=right:
  import difflib
  print(''.join(difflib.unified_diff(left.decode('latin-1').splitlines(True),right.decode('latin-1').splitlines(True))))
  raise SystemExit(1)
