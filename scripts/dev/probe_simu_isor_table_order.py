"""Test five simple hypotheses for SIMU pair ordering."""
from pathlib import Path
import re
import probe_restraints_survey as survey
from takanawa.dev import shelxl
from takanawa.shelx import build

OUT=Path('out/restraint-table-2/simu-isor/order')

def main():
    failures=[False]*5
    base=survey.micro()
    hkl=survey.probe.hkl_text(base,d_min=1,seed=14)
    lines=base.splitlines()
    i=next(i for i,x in enumerate(lines) if x.startswith('C4 1 '))
    j=next(i for i,x in enumerate(lines) if x.startswith('C5 1 '))
    lines[i:i+2],lines[j:j+2]=lines[j:j+2],lines[i:i+2]
    shuffled='\n'.join(lines)+'\n'
    for tag,base in [('original',base),('moved',base.replace('C4 1 0.392857143 0.206666667 0.125000000','C4 1 0.414285714 0.206666667 0.125000000')),('shuffled',shuffled),('wide',base)]:
        text=shelxl.edited(base,ls_cycles=0,add=['MORE 3','SIMU .004 .008 '+('3' if tag == 'wide' else '2')])
        survey.run_one(OUT,tag,text,hkl)
        listing=(OUT/tag/'t.lst').read_text(encoding='latin-1')
        actual=re.findall(r'SIMU U11 (C\d+) (C\d+)',listing)
        model=build.build(text); atoms=model.ins.atoms; xs=model.xray_structure
        items=[x for x in model.similar_adp_restraints if x.kind=='SIMU']
        def indices(x): return tuple(a.index for a in x.atoms)
        def distance(x):
            a,b=indices(x); return xs.unit_cell().distance(xs.scatterers()[a].site,xs.scatterers()[b].site)
        keys=[lambda x:indices(x),lambda x:(indices(x)[0],-indices(x)[1]),lambda x:(indices(x)[0],distance(x)),lambda x:(indices(x)[0],-distance(x)),lambda x:(x.sigma,*indices(x))]
        print(tag,'actual',actual,flush=True)
        for k,key in enumerate(keys):
            predicted=[tuple(atoms[i].name for i in indices(x)) for x in sorted(items,key=key)]
            good=predicted==actual; failures[k] |= not good
            print(k+1, 'MATCH' if good else 'DIFF',predicted,flush=True)
    if not all(failures): raise SystemExit('A hypothesis remains consistent; investigate before restricting output')

if __name__=='__main__': main()
