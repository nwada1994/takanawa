"""Measure the long-image distance rounding against an equivalent direct pair."""
import argparse
import json
from pathlib import Path
import re

import numpy as np
import probe_restraint_combo_extra as extra
import probe_restraints_survey as survey
from takanawa import restraints
from takanawa.dev import shelxl

OUT=Path('out/restraint-combinations/distance')


def cases():
    text,hkl=extra.case('residue_eqiv',0)
    text=shelxl.edited(text,drop={'DFIX','DANG','SADI','CHIV','FLAT','SIMU','ISOR','BIND'})
    text=shelxl.edited(text,add=['DFIX_1 4 .2 C3 C4_$1'])
    for step in (-100,-30,-10,-3,-1,0,1,3,10,30,100):
        # The derivative of d with respect to C3 x is negative here.
        value=.303571429+step*1e-6/14
        changed=re.sub(r'(?m)^(C3 1 )\S+',r'\g<1>%.12f'%value,text,count=1)
        yield 'step_%+d'%step,changed,hkl
    direct=text.replace('DFIX_1 4 .2 C3 C4_$1','DFIX_1 4 .2 C3 C4')
    direct=direct.replace('C4 1 0.392857143 0.206666667 0.125000000',
                          'C4 1 0.607142857 0.793333333 0.875000000',1)
    yield 'direct',direct,hkl
    # Distances at other magnitudes expose a systematic image-distance bias.
    for a in (10,12,16,20,30):
        changed=text.replace('14 15 16 90 90 90',f'{a} 15 16 90 90 90')
        yield 'cell_%d'%a,changed,hkl


def run(name,text,hkl,reuse):
    survey.run_one(OUT/'shelxl',name,text,hkl,reuse)
    lst=(OUT/'shelxl'/name/'t.lst').read_text(encoding='latin-1')
    row=re.search(r'^\s*([\d.]+)\s+4.0000\s+([\d.]+)\s+0.2000\s+DFIX ',lst,re.M)
    if row is None:
        raise RuntimeError('Missing distance '+name)
    r=extra.base.p.base.refinement(text,hkl)
    r.evaluate()
    item=r.model.distance_restraints[0]
    distance=restraints.distance_and_gradient(r.model.xray_structure,item.atoms)[0]
    printed=float(row[1])
    report=dict(name=name,distance=distance,printed=printed,error=printed-distance,
                half_boundary_distance=abs(distance*10000%1-.5)/10000,
                rounded=format(distance,'.4f'),shelxl=row[1])
    (OUT/(name+'.json')).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--reuse',action='store_true')
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    reports=[run(n,t,h,args.reuse) for n,t,h in cases()]
    (OUT/'results.json').write_text(json.dumps(reports,indent=2)+'\n')
