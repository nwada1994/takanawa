"""Measure DELU coefficients from SHELXL listing changes, sequentially."""
from pathlib import Path
import argparse
import re
import numpy as np
import probe_restraints_survey as s
from cctbx import adptbx
from takanawa.shelx import build

parser = argparse.ArgumentParser()
parser.add_argument('--small', action='store_true')
args = parser.parse_args()
out = Path('out/delu/coefficients' if args.small else 'out/delu/coefficients-large')
pattern = re.compile(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(C\d+)\s+(C\d+)', re.M)
original = 'C2 1 0.246428571 0.133333333 0.125000000 11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000'
u = np.array([.028,.037,.043,.003,.002,0.]) if args.small else np.array([.5,.5,.5,0.,0.,0.])
step = .02 if args.small else .2
cells = [('beta90','90 90 90'),('beta91','90 91 90'),('beta95','90 95 90'),('mono','90 105 90'),('tri','75 105 80')] if args.small else [('mono','90 105 90'),('tri','75 105 80')]
for name, angles in cells:
    base = s.micro().replace('90 90 90',angles,1)
    hkl = s.probe.hkl_text(base,d_min=1.0,seed=14)
    measured = []
    for k in range(7 if name in ('mono','tri') else 1):
        vals=u.copy()
        if k: vals[k-1] += step
        matrix=np.array([[vals[0],vals[5],vals[4]],[vals[5],vals[1],vals[3]],[vals[4],vals[3],vals[2]]])
        assert np.linalg.eigvalsh(matrix).min()>0
        atom='C2 1 0.246428571 0.133333333 0.125000000 11 %.6f %.6f =\n %.6f %.6f %.6f %.6f' % tuple(vals)
        assert original in base
        structure=base.replace(original,atom)
        ins=s.shelxl.edited(structure,add=['MORE 3','DELU C1 > C5'],ls_cycles=0)
        case=f'{name}_{k}'
        s.run_one(out,case,ins,hkl)
        rows=pattern.findall((out/case/'t.lst').read_text(encoding='latin-1'))
        assert len(rows)==8
        measured.append({(a,b):float(error) for error,sigma,a,b in rows})
    baseline_atom='C2 1 0.246428571 0.133333333 0.125000000 11 %.6f %.6f =\n %.6f %.6f %.6f %.6f' % tuple(u)
    xs=build.build(base.replace(original, baseline_atom)).xray_structure
    sc=xs.scatterers(); cell=xs.unit_cell(); O=np.array(cell.orthogonalization_matrix()).reshape(3,3)
    print('CELL',name,flush=True)
    for a,b in [('C1','C2'),('C2','C3'),('C2','C4')]:
        i,j=int(a[1:])-1,int(b[1:])-1
        d=O@(np.array(sc[i].site)-np.array(sc[j].site)); d/=np.linalg.norm(d)
        def mat(k):
            x=adptbx.u_star_as_u_cart(cell,sc[k].u_star)
            return np.array([[x[0],x[3],x[4]],[x[3],x[1],x[5]],[x[4],x[5],x[2]]])
        predicted=d@(mat(i)-mat(j))@d
        print('PAIR',a,b,'observed',measured[0][a,b],'physical',predicted,flush=True)
        if len(measured)>1:
            coeff=[(v[a,b]-measured[0][a,b])/step for v in measured[1:]]
            print('COEFFICIENTS C2 U11 U22 U33 U23 U13 U12',coeff,flush=True)
