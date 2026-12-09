"""Observe RIGU for isotropic atoms, hydrogens and PARTs."""
from pathlib import Path
import re
import probe_restraint_weight_rule as p
from takanawa.dev import shelxl

out=Path('out/rigu/selections')
base,hkl=p.micro_inputs(p.SITES,None,1)
def isotropic(text, name):
    pattern=rf'^{name} (\d+) (\S+) (\S+) (\S+) (\S+) .*?=\n [^\n]+'
    return re.sub(pattern,rf'{name} \1 \2 \3 \4 \5 .04',text,flags=re.M)
cases={
    'iso_middle':(isotropic(base,'C2'),'RIGU .003 .009 C1 C2 C3'),
    'iso_end':(isotropic(base,'C1'),'RIGU .003 .009 C1 C2 C3'),
    'positive_parts':(base.replace('C1 1 ','PART 1\nC1 1 ',1).replace('C2 1 ','PART 2\nC2 1 ',1).replace('C3 1 ','PART 0\nC3 1 ',1),'RIGU .003 .009 C1 C2 C3'),
    'negative_part':(base.replace('C1 1 ','PART -1\nC1 1 ',1).replace('C2 1 ','PART 0\nC2 1 ',1),'RIGU .003 .009 C1 C2 C3'),
    'hydrogen_middle':(base.replace('SFAC C\n','SFAC C H\n').replace('UNIT 12','UNIT 10 2').replace('C2 1 ','H2 2 ',1),'RIGU .003 .009 C1 H2 C3'),
}
for name,(text,cmd) in cases.items():
    p.survey.run_one(out,name,shelxl.edited(text,ls_cycles=0,add=['MORE 3',cmd]),hkl,reuse=True)
    lst=(out/name/'t.lst').read_text(encoding='latin-1')
    for line in lst.splitlines():
        if re.search(r'\bRIGU\s+(?:zz|xz|yz)\b',line): print(name,line.strip(),flush=True)
