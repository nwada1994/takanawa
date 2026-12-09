"""Survey explicit and implicit symmetry in RIGU selections."""
from pathlib import Path
import re
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl
base,hkl=p.micro_inputs(p.SITES,None,1)
special=re.sub(r'^(C1 1) \S+ \S+ \S+',r'\1 0 0 0',base,flags=re.M)
special=re.sub(r'^(C2 1) \S+ \S+ \S+',r'\1 .103571429 0 0',special,flags=re.M)
cases={
 'explicit':(base,['EQIV $1 -X,-Y,-Z','RIGU C1 C2_$1 C3']),
 'bind_symmetry':(base,['EQIV $1 -X+1,-Y,-Z','BIND C1 C2_$1','RIGU C1 C2']),
 'special':(special,['RIGU C1 C2']),
}
for name,(text,cmds) in cases.items():
 out=Path('out/rigu/symmetry');p.survey.run_one(out,name,shelxl.edited(text,ls_cycles=0,add=['MORE 3']+cmds),hkl,reuse=True)
 lst=(out/name/'t.lst').read_text(encoding='latin-1')
 print(name,re.findall(r'^\s*(-?\d+\.\d+)\s+(\d+\.\d+)\s+RIGU\s+(.+)$',lst,re.M),flush=True)
