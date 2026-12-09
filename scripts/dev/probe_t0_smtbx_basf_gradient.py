"""Is smtbx's derivative with respect to a twin fraction (HKLF 5) right for every kind of line? (step T-0, issue takanawa_private#9)

A model of the monoclinic synthetic structure (hklf5_synth.structure) and HKLF 5 data made of one kind of line
at a time: a single line of batch 1, a single line of batch 2, a composite (component batch -2, observation
batch 1), a composite with the roles exchanged (component batch -1, observation batch 2).  For each kind the
gradient of the (reduced) objective with respect to the fraction from smtbx's normal equations is compared with the
central difference of the objective (unit-sigma weights, so that the weights do not move with the fraction)."""

import sys
from pathlib import Path

import numpy as np
from cctbx import miller, xray
from cctbx.array_family import flex
from smtbx.refinement import constraints, least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hklf5_synth as hs                         # noqa: E402
import probe_t0_hklf5 as probe                   # noqa: E402
from takanawa.shelx import build                 # noqa: E402

LAW = probe.LAW2


def make(kind, s, n=200):
    idx = s.indices[:n]
    if kind == "single_batch1":
        groups = [[(h, 1)] for h in idx]
    elif kind == "single_batch2":
        groups = [[(h, 2)] for h in idx]
    elif kind == "composite_-2_then_1":
        groups = [[(hs.apply_law(LAW, h), -2), (h, 1)] for h in idx]
    elif kind == "composite_-1_then_2":
        groups = [[(h, -1), (hs.apply_law(LAW, h), 2)] for h in idx]
    elif kind == "composite_-1_-2_then_1":
        groups = [[(hs.apply_law(LAW, h), -2), (h, -1), (hs.apply_law((1, 0, 0, 0, 1, 0, 0, 0, 1), h), 1)] for h in idx]
    x = 0.3
    lines = hs.raw_lines(s, groups, lambda b: (1 - x) if abs(b) == 1 else x, noise=1.0, seed=2)
    return lines


def objective(s, lines, basf, grad=False):
    ins = hs.ins_for(s, hklf="HKLF 4", ls=0)
    model = build.build(ins)
    xs = model.xray_structure
    xs.scattering_type_registry(table="it1992")
    from iotbx.shelx import hklf
    import io
    reader = hklf.reader(file_object=io.StringIO("\n".join(lines) + "\n"))
    ma = reader.as_miller_arrays(crystal_symmetry=xs.crystal_symmetry(), merge_equivalents=False, anomalous=False)
    fo_sq = ma[0].set_observation_type_xray_intensity()
    tf = xray.twin_fraction(basf, True)
    obs = fo_sq.as_xray_observations(scale_indices=reader.batch_numbers(), twin_fractions=(tf,))
    for sc in xs.scatterers():
        sc.flags.set_grad_site(False)
        sc.flags.set_grad_u_iso(False)
    repar = constraints.reparametrisation(xs, model.constraints, model.connectivity_table(), temperature=model.temperature,
                                          twin_fractions=(tf,))
    ls = least_squares.crystallographic_ls(obs, repar, weighting_scheme=least_squares.sigma_weighting(),
                                           may_parallelise=False)
    ls.build_up(objective_only=not grad)
    if grad:
        return ls.objective(), np.array(ls.step_equations().right_hand_side())
    return ls.objective()


def main():
    s = probe.base()
    for kind in ("single_batch1", "single_batch2", "composite_-2_then_1", "composite_-1_then_2", "composite_-1_-2_then_1"):
        lines = make(kind, s)
        b, d = 0.3, 1e-5
        try:
            f0, rhs = objective(s, lines, b, grad=True)
        except Exception as e:                       # noqa: BLE001
            print("%-26s smtbx: %s: %s" % (kind, type(e).__name__, e))
            continue
        fp = objective(s, lines, b + d)
        fm = objective(s, lines, b - d)
        num = (fp - fm) / (2 * d)
        print("%-26s numeric dObjective/dBASF %.6g   smtbx right-hand side (BASF) %s" % (kind, num, np.array2string(rhs, precision=6)))


if __name__ == "__main__":
    main()
