"""Compare FLAT weight hypotheses with one SHELXL refinement cycle."""
from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np
import probe_dfix_weights as dfix
import probe_i28_scale as base
from takanawa.dev import shelxl
from cctbx.array_family import flex

def main():
    output = Path(__file__).resolve().parents[2]/'out/flat/weight'
    output.mkdir(parents=True, exist_ok=True)
    (output/'results.json').unlink(missing_ok=True)
    results = []
    for group, merg in [('centric', 2), ('nonpolar', 2), ('nonpolar', 3)]:
        text = dfix.micro(group, merg)
        hkl = dfix.data(text)
        r, eq = dfix.state(text, hkl)
        text = base.scenarios.with_osf(text, np.sqrt(eq['k']))
        r, eq = dfix.state(text, hkl, eq['k'])
        xs = r.model.xray_structure
        orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3,3)
        jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
        sites = np.array(xs.sites_frac())
        rows = []
        for last in (3,4):
            indices = (0,1,2,last)
            xyz = sites[list(indices)] @ orth.T
            a,b,c = xyz[1:] - xyz[0]
            v = float(a @ np.cross(b,c))
            gradients = np.array([-np.cross(b,c)-np.cross(c,a)-np.cross(a,b), np.cross(b,c),np.cross(c,a),np.cross(a,b)]) @ orth
            full = np.zeros(xs.parameter_map().n_parameters)
            for i,g in zip(indices,gradients):
                j = xs.parameter_map()[i].site
                if j >= 0: full[j:j+3] += g
            row = np.r_[0,(jac * flex.double(full)).as_numpy_array()]
            rows.append((row,-v,.02))
        text = shelxl.edited(text, ls_cycles=1, add=['MORE 3','DAMP .7 1000000','FLAT .02 C1 C2 C3 C4 C5'])
        name = '%s_m%d' % (group,merg)
        summary, lst = dfix.observe(SimpleNamespace(output=output,reuse=False),name,text,hkl)
        printed = base.printed_shifts(lst)
        initial = base.initial_values(r,np.sqrt(eq['k']))
        predictions = {}
        for key,factor in [('Q/n',eq['Q']/eq['n']),('Q/nf',eq['Q']/eq['nf']),('unit',1.)]:
            step,inv = dfix.restrained(eq,rows,factor)
            predictions[key] = dfix.value_errors(r,.75*step,printed,initial)['max_error']
        results.append(dict(case=name,predictions=predictions,summary=summary))
        (output/'results.json').write_text(json.dumps(results,indent=2)+'\n')
        print(results[-1],flush=True)

if __name__ == '__main__': main()
