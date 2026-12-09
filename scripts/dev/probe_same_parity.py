"""Byte parity of output without SAME against branch base 80dc7f7."""
from pathlib import Path
import re
import probe_dfix_weights as p
from restraint_table_parity_runner import run
from takanawa.dev import cifref
root=Path.cwd(); baseline=root/'out/same/baseline/src'; out=root/'out/same/parity'
inputs=[]
for name,angle,cmd in [('none','90 90 90',[]),('dfix','90 90 90',['DFIX 1.6 .02 C1 C2']),
                       ('delu-orth','90 90 90',['DELU C1 C2 C3']),('delu-mono','90 110 90',['DELU C1 C2 C3'])]:
    text=p.micro().replace('90 90 90',angle,1);hkl=p.data(text,dmin=1.1)
    inputs.append((name,p.shelxl.edited(text,ls_cycles=5,add=cmd),hkl))
dep=cifref.read_deposit(Path('tests/data/cod/2023204.cif'))
inputs.append(('cod',p.shelxl.edited(dep.res_text,ls_cycles=2,drop=p.base.scenarios.OUTPUT_ONLY | p.DROP | {'ACTA','EXTI','TWIN','BASF'}),dep.hkl_text))
pattern=re.compile(r'(?: Disagreeable restraints before cycle\s+\d+\n.*?\n\n\n)? Summary of restraints applied in cycle\s+\d+\n.*?\n\n\n',re.S)
for name,text,hkl in inputs:
    for version,src in [('base',baseline),('current',root/'src')]:
        d=out/name/version;d.mkdir(parents=True,exist_ok=True)
        (d/'t.ins').write_text(text,encoding='latin1');(d/'t.hkl').write_text(hkl,encoding='latin1')
        run(src,d)
    a,b=(out/name/v for v in ('base','current'))
    for ext in ('res','fcf'):
        assert (a/('t.'+ext)).stat().st_size and (a/('t.'+ext)).read_bytes()==(b/('t.'+ext)).read_bytes(),(name,ext)
    assert pattern.findall((a/'t.lst').read_text(encoding='latin1'))==pattern.findall((b/'t.lst').read_text(encoding='latin1')),(name,'tables')
    print(name,'res/fcf and tables identical',flush=True)
