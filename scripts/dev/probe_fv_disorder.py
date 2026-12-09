"""Inspect saved disorder controls and independently predict first-cycle shifts."""
from pathlib import Path
import json
import re
import numpy as np
import probe_dfix_weights as p
import probe_i28_scale as base
from cctbx.array_family import flex

ROOT = Path(str(Path.home()) + '/claude/takanawa/.claude/worktrees/sump/out/sump')
OUT = Path('out/fv-disorder')
OUT.mkdir(parents=True, exist_ok=True)
CASES = {'1566848': ROOT/'candidates/shelxl/1566848_control',
         '2243787': ROOT/'candidates/shelxl/2243787_control',
         '2023204': ROOT/'candidates/shelxl/2023204_control',
         '2023085': ROOT/'constraint_control/shelxl/085',
         '2023249': ROOT/'independent/shelxl/249_control'}
results = {}
for name, path in CASES.items():
    text = (path/'t.ins').read_text(encoding='latin-1')
    hkl = (path/'t.hkl').read_text(encoding='latin-1')
    listing = (path/'t.lst').read_text(encoding='latin-1')
    r = base.refinement(text, hkl)
    k0 = r.model.free_variables[0]**2
    eq = p.snapshot(r, k0)
    step, inv = p.restrained(eq, [], 0)
    initial = base.initial_values(r, np.sqrt(k0))
    printed = base.printed_shifts(listing)
    pred = base.displayed_step(r, .75*step)
    err = {key: initial[key]+v-printed[key.upper()][0] for key,v in pred.items()
           if key != 'OSF' and key.upper() in printed}
    errors = {'max_error': max(map(abs,err.values())), 'n':len(err), 'errors':err}
    fvar = re.findall(r'^\s*\d+\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+FVAR\s+2\s*$',listing,re.M)
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    pm = r.model.xray_structure.parameter_map()
    link = r.model.free_variable_links[2]
    direction = jt[:,pm[link.scatterer].occupancy] / link.a
    relevant = [(a.label, float(jt[:,pm[a.index].occupancy]@direction/(direction@direction)))
                for a in r.model.ins.atoms if a.sof.free_variable == 2]
    results[name] = {'cycle_fvar_first': fvar[:5], 'cycle_fvar_last': fvar[-1:],
                     'fvar_first_predicted': initial['FVAR 2'] + base.displayed_step(r,.75*step)['FVAR 2'],
                     'first_max_error': errors['max_error'], 'first_error_count': errors['n'],
                     'occupancy_derivatives': relevant,
                     'first_errors_largest': sorted(errors['errors'].items(),key=lambda x:-abs(x[1]))[:5]}
    print(name, results[name], flush=True)
(OUT/'initial.json').write_text(json.dumps(results, indent=2)+'\n')
