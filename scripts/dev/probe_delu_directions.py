"""Measure multi-direction DELU coefficients, using sequential SHELXL runs."""
from pathlib import Path
import json
import re
import numpy as np
from cctbx import uctbx
import probe_restraints_survey as s

out = Path('out/delu/directions')
angles = {'tri': (75,105,80), 'mono': (90,120,90), 'two': (75,105,90)}
directions = np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(-1,1,0),(-1,0,1),(0,-1,1),(1,1,1),(-1,1,1),(1,-1,1)],float)
directions /= np.linalg.norm(directions,axis=1)[:,None]
pattern = re.compile(r'^\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+DELU\s+(C\d+)\s+(C\d+)', re.M)
for name, angle in angles.items():
    cell = uctbx.unit_cell((14,15,16,*angle))
    O = np.array(cell.orthogonalization_matrix()).reshape(3,3)
    center = np.array([.4,.4,.4])
    sites = [center] + [center + np.linalg.solve(O,1.5*d) for d in directions]
    def structure(k):
        lines = ['TITL directions', 'CELL .71073 14 15 16 %s' % ' '.join(map(str,angle)), 'ZERR 2 .001 .001 .001 0 0 0', 'LATT 1', 'SFAC C', 'DISP C 0 0 0', 'UNIT 26', 'L.S. 0', 'WGHT .03 .5', 'FVAR .8']
        for i,site in enumerate(sites):
            u = np.array([2.,2.,2.,0.,0.,0.]) if i == 0 else np.array([.05,.05,.05,0.,0.,0.])
            if i == 0 and k: u[k-1] += 1
            lines.append('C%d 1 %s 11 %s =\n %s' % (i+1,' '.join('%.9f'%x for x in site),' '.join('%.6f'%x for x in u[:2]),' '.join('%.6f'%x for x in u[2:])))
        return '\n'.join(lines+['HKLF 4','END',''])
    base = structure(0)
    hkl = s.probe.hkl_text(base,d_min=1.0,seed=14)
    observations=[]
    for k in range(7):
        ins = s.shelxl.edited(structure(k),add=['MORE 3','DELU C1 > C13'],ls_cycles=0)
        case=f'{name}_{k}'
        s.run_one(out,case,ins,hkl,reuse=True)
        rows=pattern.findall((out/case/'t.lst').read_text(encoding='latin-1'))
        observations.append({(a,b):float(v) for v,_,a,b in rows})
    data=[]
    for j,d in enumerate(directions,2):
        pair=next((p for p in observations[0] if set(p)=={'C1',f'C{j}'}),None)
        if pair is None: continue
        sign=1 if pair[0]=='C1' else -1
        c=np.array([(o[pair]-observations[0][pair])*sign for o in observations[1:]])
        matrix=np.array([[c[0],c[5]/2,c[4]/2],[c[5]/2,c[1],c[3]/2],[c[4]/2,c[3]/2,c[2]]])
        vals,vecs=np.linalg.eigh(matrix); w=vecs[:,-1]*np.sqrt(max(vals[-1],0))
        if w @ (O@np.diag(cell.reciprocal().parameters()[:3])).T@d < 0: w=-w
        data.append(dict(atom=j,e=d.tolist(),coeff=c.tolist(),w=w.tolist(),eigenvalues=vals.tolist()))
    E=np.array([x['e'] for x in data]); W=np.array([x['w'] for x in data]); L=np.linalg.lstsq(E,W,rcond=None)[0].T
    M=O@np.diag(cell.reciprocal().parameters()[:3])
    result=dict(cell=name,data=data,L=L.tolist(),residual=(W-E@L.T).tolist(),singular_values=np.linalg.svd(L)[1].tolist(),eigenvalues=[[float(x.real), float(x.imag)] for x in np.linalg.eigvals(L)],L_M_inv_transpose=(L@np.linalg.inv(M.T)).tolist())
    (out/f'{name}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)
