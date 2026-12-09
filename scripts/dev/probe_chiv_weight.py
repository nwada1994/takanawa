"""Compare bounded CHIV weight hypotheses against SHELXL cycle one."""
from pathlib import Path
from types import SimpleNamespace
import json
import numpy as np
import probe_dfix_weights as dfix
import probe_i28_scale as base
from takanawa.dev import shelxl


def main():
    output = Path(__file__).resolve().parents[2]/'out/chiv/weight'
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
        orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
        indices = (2, 1, 3, 4)
        sites = np.array(xs.sites_frac())
        xyz = sites[list(indices)] @ orth.T
        a,b,c = xyz[1:] - xyz[0]
        v = float(a @ np.cross(b, c))
        gradients = np.array([-np.cross(b,c)-np.cross(c,a)-np.cross(a,b),
                              np.cross(b,c),np.cross(c,a),np.cross(a,b)]) @ orth
        pm = xs.parameter_map()
        full = np.zeros(pm.n_parameters)
        for i, gradient in zip(indices, gradients):
            if pm[i].site >= 0:
                full[pm[i].site:pm[i].site+3] += gradient
        jac = r.reparametrisation.jacobian_transpose_matching_grad_fc()
        from cctbx.array_family import flex
        row = np.r_[0, (jac * flex.double(full)).as_numpy_array()]
        text = shelxl.edited(text, ls_cycles=1, add=['MORE 3', 'DAMP .7 1000000', 'CHIV .05 .02 C3'])
        name = '%s_m%d' % (group, merg)
        summary, lst = dfix.observe(SimpleNamespace(output=output, reuse=False), name, text, hkl)
        printed = base.printed_shifts(lst)
        initial = base.initial_values(r, np.sqrt(eq['k']))
        predictions = {}
        for key, factor in [('Q/n',eq['Q']/eq['n']), ('Q/nf',eq['Q']/eq['nf']), ('unit',1.)]:
            step, inv = dfix.restrained(eq, [(row,.05-v,.02)], factor)
            predictions[key] = dfix.value_errors(r, .75*step, printed, initial)['max_error']
        results.append(dict(case=name, value=v, predictions=predictions, summary=summary))
        (output/'results.json').write_text(json.dumps(results, indent=2)+'\n')
        print(results[-1], flush=True)

if __name__ == '__main__':
    main()
