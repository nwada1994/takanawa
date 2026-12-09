"""Probe a reduced normal equation and its smtbx shift propagation."""


def main():
    from pathlib import Path
    import numpy as np
    from cctbx.array_family import flex
    from takanawa import reflections
    from takanawa.linear_constraints import u_transform
    from takanawa.refine import Refinement
    from takanawa.shelx import build

    root = Path(__file__).resolve().parents[2] / 'out/linear-constraints/forms/aniso_half_1'
    model = build.build((root / 't.ins').read_text())
    raw = reflections.read_hklf4((root / 't.hkl').read_text(), build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    r = Refinement(model, fo, may_parallelise=False)
    scalar = r.target_scalars[2]
    r.ls.build_up()
    owner, jac = r._independent_jacobian()
    transform, keep = u_transform(model.ins, model.xray_structure.unit_cell(), owner,
                                  jac, r.free_variable_gradients())
    normal = r.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array()
    rhs = r.ls.opposite_of_gradient().as_numpy_array()
    reduced, b = transform.normal_equations(normal, rhs)
    reduced[np.diag_indices_from(reduced)] *= 1.0007
    shift = transform.shifts(np.linalg.solve(reduced, b))
    before = scalar.value
    scatterer = model.xray_structure.scatterers()[0]
    from cctbx import adptbx
    u_before = adptbx.u_star_as_u_cif(model.xray_structure.unit_cell(), scatterer.u_star)[0]
    r.reparametrisation.apply_shifts(flex.double(shift))
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    u_after = adptbx.u_star_as_u_cif(model.xray_structure.unit_cell(), scatterer.u_star)[0]
    print('old/new dimensions', len(shift), len(keep))
    print('FVAR before/after', before, scalar.value)
    print('U11 before/after', u_before, u_after)
    print('constraint residual', u_after - .5 * scalar.value)


if __name__ == '__main__':
    main()
