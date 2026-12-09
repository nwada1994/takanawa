"""Fit a common sigma multiplier against first-cycle esd print intervals."""
from pathlib import Path
import re
import numpy as np
from scipy.optimize import minimize_scalar
import probe_dfix_weights as p
from cctbx.array_family import flex
from takanawa import restraints
from takanawa.shelx import insfile, restraints as source

root=Path('out/rigu/precision');v=np.array([1.,1.60869208,1.78260373])
for i in (0,4,9,13,19):
    path=root/f'esd{i:02}';text=(path/'t.ins').read_text();hkl=(path/'t.hkl').read_text()
    r,eq=p.state(text,hkl,float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2)
    xs=r.model.xray_structure;ins=insfile.read(text)
    refs=source.Resolver(ins).resolve(next(t for t in source.read_instructions(ins) if t.keyword=='RIGU'))[0].atoms
    sites=np.array(xs.sites_cart());z=sites[1]-sites[0];d=np.linalg.norm(z);z/=d
    x=np.cross(z,v);x/=np.linalg.norm(x);y=np.cross(x,z)
    jac=r.reparametrisation.jacobian_transpose_matching_grad_fc();rows=[]
    for axis in (z,x,y):
        coeff=(restraints.adp_u_star_coefficients(xs.unit_cell(),axis+z)-restraints.adp_u_star_coefficients(xs.unit_cell(),axis-z))/4
        value,full=restraints.adp_pair_value_and_gradient(xs,refs,coeff)
        rows.append((np.r_[0.,(jac*flex.double(full)).as_numpy_array()],-value))
    sigmas=.004*(d*np.sqrt(11))**np.arange(1,4)
    printed=p.base.printed_shifts((path/'t.lst').read_text(encoding='latin-1'))
    def objective(k,verbose=False):
        _,inverse=p.restrained(eq,[(row,delta,s*k) for (row,delta),s in zip(rows,sigmas)],eq['Q']/eq['n'])
        result=p.su_errors(r,inverse,eq['Q']/(eq['nf']-eq['p']),printed)
        residual=np.array([(ratio-1)*printed[key.upper()][1] for key,ratio in result['ratios'].items()])
        return np.linalg.norm(residual),max(abs(residual))
    fit=minimize_scalar(lambda k:objective(k)[0],bounds=(.995,1.005),method='bounded',options={'xatol':1e-10})
    normal=eq['normal'].copy()
    normal[np.diag_indices(len(normal))] *= 1.0007
    for (row,_),s in zip(rows,sigmas):
        normal += (eq['Q']/eq['n'])/s**2*np.outer(row,row)
    alternate=p.su_errors(r,np.linalg.inv(normal),eq['Q']/(eq['nf']-eq['p']),printed)
    difference=[abs((ratio-1)*printed[key.upper()][1]) for key,ratio in alternate['ratios'].items()]
    k0=float(re.search(r'^FVAR\s+(\S+)',text,re.M)[1])**2
    q0=float(eq['w']@((eq['o']-k0*eq['y'])**2))
    table=re.findall(r'([-\d.]+)\s+([-\d.]+)\s+RIGU\s+(zz|xz|yz)\s+C1\s+C2',
                     (root/f'case{i:02}'/'t.lst').read_text(encoding='latin-1'))
    table_sigmas=[float(r[1]) for r in table]
    _,mat=p.restrained(eq,[(row,delta,s) for (row,delta),s in zip(rows,table_sigmas)],eq['Q']/eq['n'])
    table_errors=p.su_errors(r,mat,eq['Q']/(eq['nf']-eq['p']),printed)
    table_diff=[abs((ratio-1)*printed[key.upper()][1]) for key,ratio in table_errors['ratios'].items()]
    print(i,'multiplier',fit.x,'before',objective(1),'after',objective(fit.x),
          'initial_q',objective(np.sqrt(eq['Q']/q0)),
          'damp_data_only',max(difference),sum(a>.000005 for a in difference),
          'rounded_table',max(table_diff),sum(a>.000005 for a in table_diff),flush=True)
