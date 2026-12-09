"""Measure DELU angular dependence with one sequential SHELXL process."""
from pathlib import Path
import json
import re
import numpy as np
from cctbx import adptbx, uctbx
import probe_restraints_survey as s
from takanawa.shelx import build

angles = [(80,100,90),(70,110,90),(100,100,90),(80,80,90),
          (80,90,100),(70,90,110),(100,90,100),(80,90,80),
          (90,80,100),(90,70,110),(90,100,100),(90,80,80),
          (80,80,80),(100,100,100),(75,105,80),(70,100,110),
          (100,80,110),(110,110,80)]
pattern = re.compile(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(C\d+)\s+(C\d+)', re.M)
out = Path('out/delu/angles')
results = []
for index, (angle, direction) in enumerate([(a,'a') for a in angles] + [((75,105,80),'b'),((75,105,80),'cstar')]):
    uc = uctbx.unit_cell((14,15,16,*angle))
    orth = np.array(uc.orthogonalization_matrix()).reshape(3,3)
    e = {'a': orth[:,0], 'b': orth[:,1], 'cstar': np.array([0.,0.,1.])}[direction]
    e = e / np.linalg.norm(e)
    center = np.array([.3,.3,.3]); site = center + np.linalg.solve(orth,1.45*e)
    base=s.micro().replace('14 15 16 90 90 90',' '.join(map(str,(14,15,16,*angle))),1)
    base=re.sub(r'C1 1 [^\n]+ =\n [^\n]+', 'C1 1 %s 11 0.050000 0.050000 =\n 0.050000 0 0 0' % ' '.join('%.9f'%v for v in center),base)
    base=re.sub(r'C2 1 [^\n]+ =\n [^\n]+', 'C2 1 %s 11 2.000000 2.000000 =\n 2.000000 0 0 0' % ' '.join('%.9f'%v for v in site),base)
    hkl=s.probe.hkl_text(base,d_min=1.0,seed=14)
    ins=s.shelxl.edited(base,add=['MORE 3','DELU C1 C2'],ls_cycles=0)
    name=f'{index:02d}_{direction}'
    s.run_one(out,name,ins,hkl,reuse=True)
    rows=pattern.findall((out/name/'t.lst').read_text(encoding='latin-1'))
    match=[x for x in rows if set(x[2:])=={'C1','C2'}]
    if len(match)!=1: raise ValueError((name,rows))
    printed,_,a,b=match[0]
    xs=build.build(base).xray_structure; sc=xs.scatterers(); uc=xs.unit_cell(); orth=np.array(uc.orthogonalization_matrix()).reshape(3,3)
    v=orth@(np.array(sc[int(a[1:])-1].site)-np.array(sc[int(b[1:])-1].site)); v/=np.linalg.norm(v)
    def matrix(k):
        x=adptbx.u_star_as_u_cart(uc,sc[k].u_star)
        return np.array([[x[0],x[3],x[4]],[x[3],x[1],x[5]],[x[4],x[5],x[2]]])
    pred=v@(matrix(int(a[1:])-1)-matrix(int(b[1:])-1))@v
    result=dict(angle=angle,direction=direction,printed=float(printed),projection=float(pred),ratio=float(printed)/pred,uncertainty=0.00005/abs(pred))
    results.append(result); print(json.dumps(result),flush=True)
(out/'results.json').write_text(json.dumps(results,indent=2)+'\n')
