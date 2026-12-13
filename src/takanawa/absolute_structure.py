"""Post-refinement absolute-structure calculations.

The classical fit is verified for selected noncentrosymmetric models without
twin components, including EXTI and SWAT (step L-5).
"""

import numpy as np


def classical_x(observed, calculated, inverted, weights, scale):
    """Fit the inversion fraction at fixed scale, structure and weights.

    Intensities and weights are aligned by reflection; calculated and inverted
    are the single-structure intensities for h and -h, before scaling.
    Return None when the data contain no sensitivity to inversion.
    """
    arrays = [np.asarray(a, dtype=float) for a in
              (observed, calculated, inverted, weights)]
    if any(a.ndim != 1 or a.shape != arrays[0].shape for a in arrays):
        raise ValueError("intensities and weights must be aligned one-dimensional arrays")
    if (not np.isfinite(scale) or scale <= 0 or
            any(not np.all(np.isfinite(a)) for a in arrays) or np.any(arrays[3] < 0)):
        raise ValueError("scale must be positive, weights nonnegative, and all values finite")
    obs, calc, inv, w = arrays
    delta = scale * (inv - calc)
    denominator = np.sum(w * delta * delta)
    if denominator == 0:
        return None
    return float(np.sum(w * delta * (obs - scale * calc)) / denominator)


def classical_fit(observed, calculated, inverted, weights, scale, n_friedel, n_parameters):
    """Fit x and its residual-scaled uncertainty with Friedel degrees of freedom."""
    x = classical_x(observed, calculated, inverted, weights, scale)
    if x is None or n_friedel <= n_parameters:
        return None
    obs, calc, inv, w = (np.asarray(a, dtype=float) for a in
                         (observed, calculated, inverted, weights))
    delta = scale * (inv - calc)
    residual = obs - scale * calc - x * delta
    su = np.sqrt(np.sum(w * residual * residual) /
                 ((n_friedel - n_parameters) * np.sum(w * delta * delta)))
    return x, float(su)


def ordinary_classical(refinement):
    """Calculate the fit for an anomalous non-twinned model, including EXTI/SWAT."""
    from cctbx import miller
    from cctbx.array_family import flex

    from . import native_rows

    # no classical fit for a twin (TWIN with BASF) or for HKLF 5 data (domain fractions, lines of components,
    # indices that repeat), whose absolute structure the job names instead (D-107, D-130)
    if refinement.twin_components or refinement.twin_fractions:
        return None
    ls = refinement.ls
    fo = ls.observations.fo_sq
    xs = refinement.model.xray_structure
    if not fo.anomalous_flag() or not any(sc.fdp != 0 for sc in xs.scatterers()):
        return None
    opposite = flex.miller_index([tuple(-v for v in h) for h in fo.indices()])
    native = native_rows.structure_factors(xs, opposite)
    # ABIN: the structure factor at -h is F(-h) + A + iB of -h, as the one at h is (docs/findings/sponge-combinations.md, B)
    partial = getattr(xs, '_takanawa_abin', None)
    added = (partial.at(np.array([tuple(h) for h in opposite], dtype=np.int64).reshape(-1, 3))
             if partial is not None else None)
    if added is None:
        inverted = (miller.set(xs.crystal_symmetry(), opposite, anomalous_flag=True)
                    .structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data() if native is None
                    else flex.double(np.abs(native) ** 2))
    else:
        f = (np.asarray(miller.set(xs.crystal_symmetry(), opposite, anomalous_flag=True)
                        .structure_factors_from_scatterers(xs, algorithm='direct').f_calc().data()) if native is None
             else np.asarray(native))
        inverted = flex.double(np.abs(f + added) ** 2)
    scale = ls.scale_factor()
    weights = ls.weights
    if refinement.extinction is not None:
        sin_two_theta = np.asarray([
            xs.unit_cell().sin_two_theta(h, refinement.model.wavelength)
            for h in opposite])
        q = refinement.extinction.value * refinement.model.wavelength**3 / (1000 * sin_two_theta)
        inverted = np.asarray(inverted) / np.sqrt(1 + q * np.asarray(inverted))
    if refinement.swat is not None:
        from . import swat
        s_sq = swat.s_squared(xs.unit_cell(), fo.indices(), clamp=True)
        factor = swat.multipliers(s_sq, *refinement.swat.values)[0]
        inverted = np.asarray(inverted) * factor * factor
    if refinement.k_res is not None:
        from . import extinction
        corrected = np.asarray(ls.fc_sq.data())
        observed = np.asarray(fo.data())
        weights = extinction.weights(observed, fo.sigmas(), corrected,
                                     extinction.b_multipliers(refinement), refinement.k_res,
                                     refinement.a, refinement.b)
        scale = np.sum(weights * observed * corrected) / np.sum(weights * corrected * corrected)
    return classical_fit(fo.data(), ls.fc_sq.data(), inverted, weights,
                         scale, fo.size() - fo.n_bijvoet_pairs(),
                         refinement.n_parameters_counted)


def may_report(refinement):
    """Whether an absolute-structure result may be relevant to this model."""
    from .shelx import policy

    fo = refinement.ls.observations.fo_sq
    if not fo.anomalous_flag() or not any(sc.fdp != 0 for sc in refinement.model.xray_structure.scatterers()):
        return False
    ins = refinement.model.ins
    after = {id(r) for r in ins.after_hklf}
    twins = [r for r in ins.by_keyword('TWIN') if id(r) not in after]
    if twins:
        words = twins[-1].words
        if policy.is_inversion_twin(words):
            return False
        if len(words) == 10 and float(words[9].replace('D', 'E').replace('d', 'e')) < 0:
            return False
    return True
