"""Four predeclared diagnostics for classical fits of the synthetic n=2 twin."""
import argparse
import json
from pathlib import Path

import numpy as np
from cctbx import miller
from cctbx.array_family import flex

from takanawa import job
from takanawa.absolute_structure import classical_fit


def context(path):
    r = job.refine_files(path, experimental_twin=True).refinement
    ls = r.ls
    fo = ls.observations.fo_sq
    xs = r.model.xray_structure
    h = np.array(list(fo.indices()), dtype=int)
    component, = r.twin_components
    law = np.array(component.twin_law.num()).reshape(3, 3)/component.twin_law.den()
    ht = h@law
    assert np.allclose(ht, np.rint(ht))
    ht = np.rint(ht).astype(int)

    def fc(indices, structure=xs):
        return np.asarray(miller.set(structure.crystal_symmetry(),
                          flex.miller_index([tuple(int(v) for v in row) for row in indices]),
                          anomalous_flag=True).structure_factors_from_scatterers(
                              structure, algorithm='direct').f_calc().norm().data())

    f0, f1, g0, g1 = (fc(idx) for idx in (h, ht, -h, -ht))
    beta = component.value
    f, g = (1-beta)*f0+beta*f1, (1-beta)*g0+beta*g1
    y, w, k = np.asarray(fo.data()), np.asarray(ls.weights), ls.scale_factor()
    nf, p = fo.size()-fo.n_bijvoet_pairs(), r.n_parameters
    return r, fc, (h, ht), (f0, f1, g0, g1), (f, g, y, w, k, nf, p)


def probe(path, hypothesis):
    r, fc, (h, ht), (f0, f1, g0, g1), (f, g, y, w, k, nf, p) = context(path)
    baseline = classical_fit(y, f, g, w, k, nf, p)
    out = {'path': str(path), 'hypothesis': hypothesis, 'scale': float(k),
           'n': len(y), 'n_f': nf, 'p': p, 'baseline': baseline}
    if hypothesis == 1:
        inverted = r.model.xray_structure.deep_copy_scatterers()
        for sc in inverted.scatterers():
            sc.site = tuple(-x for x in sc.site)
        beta = r.twin_components[0].value
        physical = (1-beta)*fc(h, inverted)+beta*fc(ht, inverted)
        out['forward_max_difference'] = float(np.max(np.abs(f-np.asarray(r.ls.fc_sq.data()))))
        out['inverted_max_difference'] = float(np.max(np.abs(physical-g)))
        out['coordinate_inversion_fit'] = classical_fit(y, f, physical, w, k, nf, p)
    if hypothesis == 2:
        design = np.column_stack((f, g-f))
        covariance = np.linalg.inv(design.T@(w[:, None]*design))
        coeff = covariance@(design.T@(w*y))
        x = coeff[1]/coeff[0]
        gradient = np.array([-x, 1])/coeff[0]
        residual = y-design@coeff
        su = np.sqrt((gradient@covariance@gradient)*np.sum(w*residual**2)/(nf-p))
        out['joint_scale_fit'] = [float(x), float(su)]
        out['joint_scale'] = float(coeff[0])
        out['correlation'] = float(covariance[0, 1]/np.sqrt(covariance[0, 0]*covariance[1, 1]))
    if hypothesis == 3:
        indices = flex.miller_index([tuple(int(v) for v in row) for row in np.concatenate((h, ht))])
        union = miller.set(r.model.xray_structure.crystal_symmetry(), indices,
                           anomalous_flag=False).map_to_asu().unique_under_symmetry()
        out['union_n_f'] = union.size()
        out['observed_degrees_fit'] = classical_fit(y, f, g, w, k, len(y), p)
        out['union_degrees_fit'] = classical_fit(y, f, g, w, k, union.size(), p)
    if hypothesis == 4:
        fraction = f0/f
        out['detwinned_fit'] = classical_fit(y*fraction, f0, g0, w/fraction**2, k, nf, p)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hypothesis', type=int, choices=range(1, 5))
    parser.add_argument('paths', nargs='+', type=Path)
    args = parser.parse_args()
    for path in args.paths:
        print(json.dumps(probe(path, args.hypothesis)), flush=True)
