"""Post-refinement absolute-structure calculations.

The classical fit is verified for selected noncentrosymmetric models without
twin components, including EXTI and SWAT (step L-5).  Parsons' method (quotients
of Friedel pairs) and the remarks that follow the two values are those of shelxl,
found from its output (docs/findings/absolute-structure.md, 0.3.0).
"""

from typing import NamedTuple

import numpy as np

# a quotient is used when Fo^2 and Fc^2 of both members of the pair are this many sigma or more (data of two decimals have pairs at exactly
# 3 sigma, which shelxl's single precision puts on either side; here they are used)
QUOTIENT_SIGMAS = 3.0 * (1 - 1e-9)
# shelxl gives no value from fewer quotients
FEWEST_QUOTIENTS = 10
# the part of the squared residual of a quotient that is added to its variance (an outlier loses its weight)
RESIDUAL_SHARE = 0.2
# the steps of Parsons' fit: from the slope 0 (x = 1/2), exactly this many, converged or not (docs/findings/absolute-structure.md, 0.4.0)
PARSONS_STEPS = 10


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
    """Fit x and its uncertainty with Friedel degrees of freedom, as shelxl prints them.

    The scale is made again for the mixture of the two hands until both stay (no difference near x = 0).  The su is that of x in a
    least-squares step of x and the scale from the refined model, x = 0, scaled with the residuals of that model (as the GooF is),
    not with those that x leaves.
    """
    x = classical_x(observed, calculated, inverted, weights, scale)
    if x is None or n_friedel <= n_parameters:
        return None
    obs, calc, inv, w = (np.asarray(a, dtype=float) for a in
                         (observed, calculated, inverted, weights))
    k = scale
    for _ in range(200):
        mixture = calc + x * (inv - calc)
        square = np.sum(w * mixture * mixture)
        fitted = np.sum(w * obs * mixture) / square if square > 0 else 0.0
        if not np.isfinite(fitted) or fitted <= 0:
            break
        previous, k = x, float(fitted)
        x = classical_x(obs, calc, inv, w, k)
        if abs(x - previous) <= 1e-9 * max(1.0, abs(x)):
            break
    residual = obs - scale * calc
    delta = scale * (inv - calc)
    information = np.sum(w * delta * delta) - np.sum(w * delta * calc) ** 2 / np.sum(w * calc * calc)
    if not information > 0:
        return None
    su = np.sqrt(np.sum(w * residual * residual) / ((n_friedel - n_parameters) * information))
    return x, float(su)


def parsons_fit(observed, sigmas, calculated, pairs):
    """(x, su, number of quotients) of Parsons' method as shelxl makes it; x and su are None with too few quotients.

    `observed`, `sigmas` and `calculated` are the intensities on one scale, `pairs` the positions (h, -h) of the Friedel pairs.
    The quotients Qo = (Io+ - Io-)/(Io+ + Io-) are fitted to those of the model, Qc, by a line through the origin of the slope
    1 - 2x.  The weight of a quotient is 1/(var(Qo) + 0.2 (Qo - slope Qc)^2), with var(Qo) from the sigmas alone (WGHT has no
    part in it); the fit is made in 10 steps from the slope 0 (x = 1/2), the weights of each step being those of the slope before it,
    and not until the slope stays: shelxl stops after 10 steps, so that where the slope has not settled (noisy data: 20 to 90 steps are
    needed, the slope still moves in the second or third decimal after 10) its value is what the 10th step gives.  The su is made of the
    residuals and weights that the 10th step started from: su = 1/2 sqrt(sum((Qo - g Qc)^2/var(Qo)) / ((n - 1) sum(w Qc^2))).
    """
    i, j = (np.asarray(k, dtype=int) for k in pairs)
    obs, sig, calc = (np.asarray(a, dtype=float) for a in (observed, sigmas, calculated))
    used = np.ones(len(i), dtype=bool)
    for k in (i, j):
        used &= (obs[k] >= QUOTIENT_SIGMAS * sig[k]) & (calc[k] >= QUOTIENT_SIGMAS * sig[k])
    i, j = i[used], j[used]
    n = len(i)
    if n < FEWEST_QUOTIENTS:
        return None, None, n
    a, b, s, t = obs[i], obs[j], sig[i], sig[j]
    quotient = (a - b) / (a + b)
    model = (calc[i] - calc[j]) / (calc[i] + calc[j])
    variance = 4 * ((b * s) ** 2 + (a * t) ** 2) / (a + b) ** 4
    if not np.any(model) or np.any(variance <= 0):
        return None, None, n
    slope = 0.0
    for _ in range(PARSONS_STEPS):
        residual = quotient - slope * model
        weights = 1 / (variance + RESIDUAL_SHARE * residual ** 2)
        slope = np.sum(weights * quotient * model) / np.sum(weights * model ** 2)
    # (x is that of the slope the last step made; su is made of the residuals and weights that last step started from)
    su = 0.5 * np.sqrt(np.sum(residual ** 2 / variance) / ((n - 1) * np.sum(weights * model ** 2)))
    return float((1 - slope) / 2), float(su), n


def unmerged_sides(fo, observed, sigmas, calculated):
    """(Fo^2, sigma, Fc^2, pairs) of the unique indices of measurements that are not merged (MERG 0 and 1), for Parsons' method
    (docs/findings/reflections-weights-0-6.md): each side of a Friedel pair is the measurements of it that have Fo^2 and Fc^2 of 3 sigma
    or more (their own sigma), merged with the weights 1/sigma^2; a side without one has Fo^2 = 0, and its pair is not used."""
    from cctbx import miller

    from .reflections import miller_indices, unique_rows

    cs = fo.crystal_symmetry()
    rows, inverse = unique_rows(miller.set(cs, fo.indices(), anomalous_flag=True).map_to_asu().indices(), return_inverse=True)
    n = len(rows)
    observed, sigmas, calculated = (np.asarray(a, dtype=float) for a in (observed, sigmas, calculated))
    used = (observed >= QUOTIENT_SIGMAS * sigmas) & (calculated >= QUOTIENT_SIGMAS * sigmas)
    weight = np.where(used, 1 / sigmas ** 2, 0.0)
    total = np.bincount(inverse, weights=weight, minlength=n)
    some = total > 0
    mean = np.where(some, np.bincount(inverse, weights=weight * observed, minlength=n) / np.where(some, total, 1.0), 0.0)
    sigma = np.where(some, 1 / np.sqrt(np.where(some, total, 1.0)), 1.0)
    calc = np.bincount(inverse, weights=calculated, minlength=n) / np.bincount(inverse, minlength=n)
    pairs = miller.set(cs, miller_indices(rows), anomalous_flag=True).match_bijvoet_mates()[1].pairs()
    return mean, sigma, calc, np.asarray(pairs, dtype=int).reshape(-1, 2)


class Remarks(NamedTuple):
    """What shelxl says after the two values of x."""
    classical_preferred: bool
    too_few_pairs: bool
    verdict: str | None         # 'unreliable', 'wrong', 'twin' (an inversion twin or a centre of symmetry) or None


def remarks(classical, parsons, pairs_found, pairs_possible):
    """The remarks of shelxl on x: `classical` is (x, su), `parsons` (x, su, number) with None for no value.

    Found from the listings of about 900 different cases (docs/findings/absolute-structure.md): the method with the lower su is
    judged.  Its x is unreliable with an su of 0.5 or more.  Otherwise an x of 0.15 or less is the right hand, one above 0.7 the
    wrong one, and one between them unreliable when 0.5 is within two su of it, else an inversion twin or a centre of symmetry.
    Nothing is said without a pair.
    """
    if not pairs_found:
        return Remarks(False, False, None)
    few = pairs_found < 0.5 * pairs_possible
    x, su = classical
    classical_lower = parsons[0] is not None and su < parsons[1]
    if parsons[0] is not None and not classical_lower:
        x, su = parsons[:2]
    if su >= 0.5:
        verdict = 'unreliable'
    elif x <= 0.15:
        verdict = None
    elif x > 0.7:
        verdict = 'wrong'
    else:
        verdict = 'unreliable' if abs(x - 0.5) <= 2 * su else 'twin'
    return Remarks(classical_lower and not few, few, verdict)


class Result(NamedTuple):
    classical: tuple            # (x, su)
    parsons: tuple              # (x, su, number of quotients); None for x and su with too few of them
    pairs: int                  # the Friedel pairs among the data


def _opposite_intensities(refinement, indices):
    """|F|^2 at -h of the miller indices `indices` for the current model (the single structure, before the scale): with ABIN
    the structure factor at -h is F(-h) + the conjugate of A + iB at h (docs/findings/sponge-combinations.md, B); with
    EXTI and SWAT the corrections of the reflection at h are applied to it."""
    from cctbx import miller
    from cctbx.array_family import flex

    from . import native_rows
    from .reflections import index_array, miller_indices

    xs = refinement.model.xray_structure
    opposite = miller_indices(-index_array(indices))
    native = native_rows.structure_factors(xs, opposite)
    # ABIN: the structure factor at -h is F(-h) + the conjugate of A + iB at h (the Friedel law of the part's density; not A + iB at -h,
    # which, where B is not 0, is the value of another operation; docs/findings/hklf5-abin-twst.md, `ABIN and HKLF 5`, 6)
    partial = getattr(xs, '_takanawa_abin', None)
    added = (np.conj(partial.at(index_array(indices)))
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
    if refinement.extinction is not None:
        sin_two_theta = np.asarray([
            xs.unit_cell().sin_two_theta(h, refinement.model.wavelength)
            for h in opposite])
        q = refinement.extinction.value * refinement.model.wavelength**3 / (1000 * sin_two_theta)
        inverted = np.asarray(inverted) / np.sqrt(1 + q * np.asarray(inverted))
    if refinement.swat is not None:
        from . import swat
        s_sq = swat.s_squared(xs.unit_cell(), indices, clamp=True)
        factor = swat.multipliers(s_sq, *refinement.swat.values)[0]
        inverted = np.asarray(inverted) * factor * factor
    return inverted


def ordinary(refinement):
    """Both methods for an anomalous non-twinned model, including EXTI, SWAT and ABIN; None for the others.  With R_free the
    classical fit uses the reflections of the refinement and Parsons' method all of them (docs/findings/rfree.md)."""
    # no classical fit for a twin (TWIN with BASF) or for HKLF 5 data (domain fractions, lines of components,
    # indices that repeat), whose absolute structure the job names instead (D-107, D-130)
    if refinement.twin_components or refinement.twin_fractions:
        return None
    ls = refinement.ls
    fo = ls.observations.fo_sq
    xs = refinement.model.xray_structure
    if not fo.anomalous_flag() or not any(sc.fdp != 0 for sc in xs.scatterers()):
        return None
    inverted = _opposite_intensities(refinement, fo.indices())
    scale = ls.scale_factor()
    # (numpy arrays at once: np.asarray() of a flex array walks it in Python, in every function that takes one)
    weights = ls.weights.as_numpy_array()
    observed, sigmas, corrected = (a.as_numpy_array() for a in (fo.data(), fo.sigmas(), ls.fc_sq.data()))
    if refinement.k_res is not None:
        from . import extinction
        weights = extinction.weights(observed, sigmas, corrected,
                                     extinction.b_multipliers(refinement), refinement.k_res,
                                     refinement.a, refinement.b, refinement.wght_terms)
        scale = np.sum(weights * observed * corrected) / np.sum(weights * corrected * corrected)
    # the classical fit is made with the reflections of the refinement, but the Friedel classes of the su are those of all
    # the reflections; Parsons' method has the free reflections as well (docs/findings/rfree.md)
    free = getattr(refinement, 'free', None)
    all_data = fo if free is None else free.all
    ins = refinement.model.ins
    unmerged = ins is not None and ins.merg < 2
    # the su of the classical fit counts the Friedel classes; with data that are not merged (MERG 0 and 1) the fit has every
    # measurement, and the classes are those of the indices
    if unmerged:
        from .reflections import friedel_classes
        classes = friedel_classes(all_data)
    else:
        classes = all_data.size() - all_data.n_bijvoet_pairs()
    classical = classical_fit(observed, corrected, inverted, weights,
                              scale, classes, refinement.n_parameters_counted)
    if classical is None:
        return None
    if free is not None and free.n_free:
        # the free reflections are among the quotients (their Fc^2 are those of the model at the scale of the refinement),
        # laid in the order of the merged reflections
        from . import fcf
        _, intensity, m_free, _, _ = fcf.calculated_intensities(refinement, free.free, abin=False)
        mask = free.mask

        def laid(work, free_part):
            out = np.empty(len(mask))
            out[~mask] = np.asarray(work, dtype=float)
            out[mask] = free_part
            return out
        observed = laid(observed, np.asarray(free.free.data(), dtype=float))
        sigmas = laid(sigmas, np.asarray(free.free.sigmas(), dtype=float))
        corrected = laid(corrected, m_free * intensity)
    if unmerged:
        observed, sigmas, corrected, pairs = unmerged_sides(fo, observed, sigmas, scale * np.asarray(corrected))
        parsons = parsons_fit(observed, sigmas, corrected, pairs.T)
    else:
        pairs = np.asarray(all_data.match_bijvoet_mates()[1].pairs(), dtype=int).reshape(-1, 2)
        parsons = parsons_fit(observed, sigmas, scale * np.asarray(corrected), pairs.T)
    return Result(classical, parsons, len(pairs))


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
