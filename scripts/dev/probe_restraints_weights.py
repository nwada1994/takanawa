"""Independent DFIX normal equations, SHELXL weight hypotheses, and product audit.

The physical restraint-weight hypotheses are 1, a normalized data residual,
and the mean data weight. The residual denominators n, n-p and n-p+1 are
compared explicitly. The first-cycle rule is diagnostic, not a proposal to
change D-10. Geometry derivatives come from the ordinary bond formula.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

import probe_restraints_survey as survey
import probe_i28_scale as shifts
import numpy as np
from cctbx.array_family import flex
from smtbx.refinement import least_squares
from takanawa.dev import shelxl


def bond_row(r, labels):
    xs = r.model.xray_structure
    indices = [list(xs.scatterers().extract_labels()).index(label) for label in labels]
    sites = xs.sites_cart().as_numpy_array()
    delta = sites[indices[0]] - sites[indices[1]]
    distance = float(np.linalg.norm(delta))
    pm = xs.parameter_map()
    full = np.zeros(pm.n_parameters)
    orth = np.array(xs.unit_cell().orthogonalization_matrix()).reshape(3, 3)
    grad = delta @ orth / distance
    for index, sign in zip(indices, (1, -1)):
        full[pm[index].site:pm[index].site+3] = sign * grad
    jac = r.reparametrisation.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    return distance, jac @ full


def product_audit(ins, hkl):
    """Compare product BLAS-3 with smtbx BLAS-2, at exactly the same state."""
    r = shifts.refinement(ins, hkl)
    r.ls.build_up()
    n = r.ls.normal_matrix_packed_u().as_numpy_array().copy()
    b = r.ls.opposite_of_gradient().as_numpy_array().copy()
    linear = r.model.restraints_manager.build_linearised_eqns(
        r.model.xray_structure, r.reparametrisation.parameter_map())
    reference = least_squares.crystallographic_ls_class()(
        r.fo_sq.as_xray_observations(), r.reparametrisation,
        restraints_manager=r.model.restraints_manager,
        weighting_scheme=least_squares.mainstream_shelx_weighting(r.a, r.b),
        initial_scale_factor=r.ls.initial_scale_factor, may_parallelise=False)
    reference.build_up()
    result = dict(n_rows=linear.n_restraints(),
                  n_restraints=r.n_restraints,
                  factor=r.ls.restraints_normalisation_factor,
                  normal_relative=float(np.max(abs(n-reference.normal_matrix_packed_u().as_numpy_array()))/np.max(abs(n))),
                  rhs_relative=float(np.max(abs(b-reference.opposite_of_gradient().as_numpy_array()))/max(np.max(abs(b)), 1e-100)))
    if max(result["normal_relative"],result["rhs_relative"]) > 1e-10:
        raise RuntimeError("BLAS-3 differs from the smtbx reference: %s"%result)
    # Remove the manager while retaining the data state, then compare shifts.
    r.model.restraints_manager = None
    r._setup()
    r.ls.build_up()
    result["normal_change_without_restraint"] = float(np.linalg.norm(n-r.ls.normal_matrix_packed_u().as_numpy_array()))
    result["rhs_change_without_restraint"] = float(np.linalg.norm(b-r.ls.opposite_of_gradient().as_numpy_array()))
    return result


def predictions(r, eq, labels, target, sigma, printed, initial):
    w, o, y = eq["weights"], eq["fo"], eq["obs"]
    k = float(w @ (o*y)/(w @ (y*y)))
    d = np.column_stack((2*np.sqrt(k)*y, k*eq["design"]))
    nd, bd = d.T @ (w[:,None]*d), d.T @ (w*(o-k*y))
    n_data, n_parameters = len(o), len(nd)  # Includes the explicit OSF column.
    q = float(w @ ((o-k*y)**2))
    distance, bond = bond_row(r, labels)
    row = np.r_[0, bond]
    result = {}
    factors = (("unit", 1.), ("mean_square_residual", q/n_data),
               ("goof_squared", q/(n_data-n_parameters)),
               ("smtbx_mean_square_residual", q/(n_data-n_parameters+1)),
               ("mean_weight", float(np.mean(w))))
    for name, factor in factors:
        weight = factor/sigma**2
        n = nd + weight*np.outer(row,row)
        b = bd + weight*row*(target-distance)
        n[np.diag_indices(len(n))] *= 1+.7/1000
        step = np.linalg.solve(n,b)*.75
        predicted = shifts.displayed_step(r,step)
        # SHELXL's cycle table omits dependent riding coordinates/U. Retain
        # their names so the comparison's coverage is explicit in results.json.
        missing = [key for key in predicted if key != "OSF" and key.upper() not in printed]
        keys = [key for key in predicted if key != "OSF" and key.upper() in printed]
        if not keys:
            raise RuntimeError("No printed parameters to compare")
        values = [initial[key]+predicted[key] for key in keys]
        errors = np.array([printed[key.upper()][0]-value for key,value in zip(keys,values)])
        worst = int(np.argmax(abs(errors)))
        result[name] = dict(factor=factor, max_value_error=float(abs(errors[worst])),
                            max_value_error_parameter=keys[worst],
                            max_value_error_prediction=float(values[worst]),
                            max_value_error_printed=float(printed[keys[worst].upper()][0]),
                            rms_value_error=float(np.sqrt(np.mean(errors**2))),
                            n_compared=len(keys), not_printed_parameters=missing)
    return dict(n=n_data, p=n_parameters, Q=q, predictions=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=survey.ROOT / "out/restraints/weights")
    parser.add_argument("--reuse", action="store_true")
    parser.add_argument("--audit-only", action="store_true",help="Audit supported product restraints without running SHELXL")
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    if args.audit_only:
        inputs = survey.cases()
        hkl = survey.probe.hkl_text(survey.micro(),d_min=1.0,seed=14)
        rows = {name:product_audit(inputs[name],hkl)
                for name in ("dfix","dang","sadi4","flat5","delu","simu","rigu","isor")}
        (args.output/"product-audit.json").write_text(json.dumps(rows,indent=2)+"\n")
        for name,row in rows.items():
            print(name,json.dumps(row))
        return
    rows = []
    # Micro is the diagnostic input; COD structures are held-out checks.
    for name in ("micro", "2023085", "1573263"):
        if name == "micro":
            ins,hkl = survey.micro(),survey.probe.hkl_text(survey.micro(),d_min=1.0,seed=14)
            labels = ("C1","C2")
        else:
            ins,hkl = shifts.scenarios.base(name)
            labels = ("AU1","CL1") if name == "2023085" else ("C1","C2")
            xs = shifts.build.build(ins).xray_structure
            # Keep labels exactly as the model stores them.
            actual = {a.label.upper(): a.label for a in xs.scatterers()}
            labels = tuple(actual[x] for x in labels)
        r,eq = shifts.equations(ins,hkl)
        ins = shifts.scenarios.with_osf(ins,eq["osf"])
        for variant,a in (("normal",.03),("large_goof",0.)) if name == "micro" else (("normal",None),):
            current = shelxl.edited(ins,drop={"WGHT"},add=["WGHT %.5f 0"%a]) if a is not None else ins
            case_hkl = hkl
            if variant == "large_goof":
                case_hkl = "\n".join(line[:20]+"%8.2f"%(float(line[20:28])/5)+line[28:]
                    if len(line) >= 28 and line[:12].strip() != "0   0   0" else line
                    for line in hkl.splitlines())+"\n"
            r,eq = shifts.equations(current,case_hkl,osf=float(re.search(r"^FVAR\s+(\S+)",current,re.M).group(1)))
            distance,_ = bond_row(r,labels)
            target = round(distance+.15,6)
            for sigma in (.002,.02,.04):
                case = "%s_%s_s%s"%(name,variant,sigma)
                text = shelxl.edited(current,drop={"DAMP","MORE"},ls_cycles=1,
                    add=["DAMP .7 1000000","MORE 3", "DFIX %.6f %.5f %s %s"%(target,sigma,*labels)])
                survey.run_one(args.output,case,text,case_hkl,args.reuse)
                lst = (args.output/case/"t.lst").read_text(encoding="latin-1")
                values = shifts.printed_shifts(lst)
                pred = predictions(r,eq,labels,target,sigma,values,shifts.initial_values(r,eq["osf"]))
                counts = re.search(r"before cycle\s+1 for\s+(\d+) data and\s+\d+ /\s*(\d+) parameters",lst)
                if counts is None or tuple(map(int,counts.groups())) != (pred["n"],pred["p"]):
                    raise RuntimeError("SHELXL data/parameter counts differ: %s" % case)
                row = dict(case=case,**pred)
                if name == "micro" and variant == "normal" and sigma == .02:
                    row["product_dfix"] = product_audit(text,hkl)
                    row["product_flat"] = product_audit(shelxl.edited(current,add=["FLAT C1 C2 C3 C4"]),hkl)
                rows.append(row)
                (args.output/"results.json").write_text(json.dumps(rows,indent=2)+"\n")
                print(json.dumps(row),flush=True)


if __name__ == "__main__":
    main()
