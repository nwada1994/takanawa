"""Measure DELU display scale across independently varied cell metrics."""
from pathlib import Path
import argparse
import re
import numpy as np
import probe_restraints_survey as s
from cctbx import adptbx
from takanawa.shelx import build

cases = [('b90',(14,15,16,90,90,90)),('b95',(14,15,16,90,95,90)),('b100',(14,15,16,90,100,90)),('b105',(14,15,16,90,105,90)),('b110',(14,15,16,90,110,90)),('b120',(14,15,16,90,120,90)),('a100',(14,15,16,100,90,90)),('a110',(14,15,16,110,90,90)),('g100',(14,15,16,90,90,100)),('g110',(14,15,16,90,90,110)),('ab',(14,15,16,75,105,90)),('ag',(14,15,16,75,90,80)),('bg',(14,15,16,90,105,80)),('tri',(14,15,16,75,105,80)),('length_b',(10,20,30,90,105,90)),('length_tri',(10,20,30,75,105,80))]
original = 'C2 1 0.246428571 0.133333333 0.125000000 11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000'
atom = 'C2 1 0.246428571 0.133333333 0.125000000 11 0.500000 0.500000 =\n 0.500000 0.000000 0.000000 0.000000'
pattern = re.compile(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(C\d+)\s+(C\d+)', re.M)
parser = argparse.ArgumentParser()
parser.add_argument('--uniform', action='store_true')
args = parser.parse_args()
if args.uniform:
    cases = [case for case in cases if case[0] in ('b90','b105','b120','tri','length_tri')]
for name, cell in cases:
    base=s.micro().replace('14 15 16 90 90 90',' '.join(map(str,cell)),1).replace(original,atom)
    if args.uniform:
        base = re.sub(r'(C[13456] 1 [^\n]+ 11 )[^\n]+ =\n [^\n]+', r'\g<1>0.050000 0.050000 =\n 0.050000 0.000000 0.000000 0.000000', base)
    hkl=s.probe.hkl_text(base,d_min=1.0,seed=14)
    ins=s.shelxl.edited(base,add=['MORE 3','DELU C1 > C5'],ls_cycles=0)
    out=Path('out/delu/scale-uniform' if args.uniform else 'out/delu/scale'); s.run_one(out,name,ins,hkl,reuse=True)
    rows=pattern.findall((out/name/'t.lst').read_text(encoding='latin-1'))
    xs=build.build(base).xray_structure; sc=xs.scatterers(); uc=xs.unit_cell(); orth=np.array(uc.orthogonalization_matrix()).reshape(3,3)
    vals=[]
    for printed,sigma,a,b in rows:
        if 'C2' not in (a,b): continue
        i,j=int(a[1:])-1,int(b[1:])-1
        v=orth@(np.array(sc[i].site)-np.array(sc[j].site)); v/=np.linalg.norm(v)
        def matrix(k):
            x=adptbx.u_star_as_u_cart(uc,sc[k].u_star)
            return np.array([[x[0],x[3],x[4]],[x[3],x[1],x[5]],[x[4],x[5],x[2]]])
        pred=v@(matrix(i)-matrix(j))@v
        vals.append((a,b,float(printed),float(pred),float(printed)/pred))
    print('SCALE',name,cell,vals,flush=True)
