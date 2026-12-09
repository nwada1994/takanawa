"""Compare first-cycle su with full and diagonal-damped independent inverses."""
from pathlib import Path
import json
import numpy as np
import probe_dfix_weights as p
import probe_i28_scale as base
root = Path(str(Path.home()) + '/claude/takanawa/.claude/worktrees/sump/out/sump')
cases = {'2023249':root/'independent/shelxl/249_control', '2023204':root/'candidates/shelxl/2023204_control', '1566848':root/'candidates/shelxl/1566848_control'}
result = {}
for name,path in cases.items():
    text=(path/('t.res' if name == '2023249' else 't.ins')).read_text(encoding='latin1')
    hkl=(path/'t.hkl').read_text(encoding='latin-1')
    listing=(path/'t.lst').read_text(encoding='latin-1')
    r=base.refinement(text,hkl)
    eq=p.snapshot(r,r.model.free_variables[0]**2)
    printed=base.printed_shifts(listing)
    su={}
    link=r.model.free_variable_links[2]
    pm=r.model.xray_structure.parameter_map()
    jt=r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    direction=np.r_[0,jt[:,pm[link.scatterer].occupancy]/link.a]
    for damp in (0,.7):
        step,inv=p.restrained(eq,[],0,damp=damp)
        su[str(damp)]=float(np.sqrt(direction@inv@direction*eq['Q']/(eq['nf']-eq['p'])))
    result[name]=su
    print(name, 'predicted',su,'shelxl first',printed['FVAR 2'],'shelxl last',__import__('takanawa.dev.shelxl',fromlist=['read_listing']).read_listing(listing).parameters.get('FVAR 2'),flush=True)
Path('out/fv-disorder/su.json').write_text(json.dumps(result,indent=2)+'\n')
