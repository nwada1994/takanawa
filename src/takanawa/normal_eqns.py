"""Blockwise intensity derivatives and BLAS-3 separable-scale equations."""

import numpy as np
from cctbx import xray
from cctbx.array_family import flex

from . import fork_blocks


BLOCK_SIZE = 2048


def corrected_observable_grad(linearisation, delta, columns, row):
    """Re-form every intensity derivative using the corrected total complex F."""
    df = linearisation.grad_f_calc.as_numpy_array().copy()
    for column, values in columns.items():
        df[column] += values[row]
    f = linearisation.f_calc + delta[row]
    return flex.double(2 * np.real(np.conj(f) * df))


def _refuse_unsupported_corrections(ls):
    """Raise before any row is built for a correction these rows do not carry.

    The rows are those of the structure-factor modulus, with the Debye-Waller
    correction, SWAT, the extinction of shelx, the merohedral twin components
    (inversion and general twin laws, with their BASF columns) and the HKLF 5
    measurements with the lines of their components (`hklf5_rows`), each as
    `data_normal_equations` builds it. smtbx's objective pass also adds a
    non-empty f_mask to Fc and multiplies the observable by an extinction
    factor (with its gradient when refined); the rows carry neither the mask
    nor an extinction that is not the dummy or shelx one. The combinations
    below were not compared with SHELXL. The input stage (policy, job) refuses
    them too; this check keeps a later relaxation of that stage from giving
    wrong numbers.
    """
    if getattr(ls, "abin_f", None) is not None:
        # A + iB of ABIN (docs/findings/hklf5-abin-twst.md, T-3): compared with shelxl with the plain rows and
        # with EXTI, and on the C++ kernel with twin components and with HKLF 5; with SWAT and the Debye-Waller correction it was not
        if len(ls.observations.twin_fractions) or len(ls.observations.merohedral_components):
            # the lines of a twin and of an HKLF 5 group take A + iB of their own index in the C++ kernel
            # (native_rows.abin_lines), where the rows here have one for each measurement (sponge-combinations.md, B;
            # docs/findings/hklf5-abin-twst.md, the ABIN of HKLF 5 data)
            from . import native_rows
            if getattr(ls, "abin", None) is None or not native_rows.usable(ls):
                raise NotImplementedError("ABIN with twin components is not verified")
        if getattr(ls, "swat", None) is not None:
            raise NotImplementedError("ABIN with SWAT is not verified")
        if getattr(ls, "dw_correction", None) is not None:
            raise NotImplementedError("ABIN with the Debye-Waller correction is not verified")
    f_mask = ls.f_mask
    if (f_mask is not None and f_mask.size() != 0
            and f_mask is not getattr(ls, "_dw_f_mask", None)):
        raise NotImplementedError(
            "f_mask: a non-empty mask is not in the BLAS-3 data normal equations")
    extinction = ls.reparametrisation.extinction
    if extinction is not None and not isinstance(
            extinction, (xray.dummy_extinction_correction,
                         xray.shelx_extinction_correction)):
        raise NotImplementedError(
            "extinction: a correction other than the dummy is not in the BLAS-3 "
            "data normal equations")
    # The same condition as smtbx's C++ has_twin_components(): HKLF 5 batch
    # fractions (twin_fractions) or merohedral twin laws (merohedral_components).
    observations = ls.observations
    if getattr(ls, "swat", None) is not None and extinction is not None:
        raise NotImplementedError("SWAT with EXTI is not verified")
    hklf5 = getattr(ls, "hklf5", None)
    if len(observations.twin_fractions):
        # HKLF 5: the rows of the measurements with the lines of their components (hklf5_rows), made from the set the
        # observations were made from
        if hklf5 is None:
            raise NotImplementedError(
                "twin fractions without the HKLF 5 set: they are not in the BLAS-3 data normal equations")
        if len(observations.merohedral_components):
            raise NotImplementedError("HKLF 5 data with twin laws are not verified")
        if observations.fo_sq.size() != len(hklf5.scale_index):
            raise NotImplementedError(
                "HKLF 5 data: %d observations but %d measurements" % (observations.fo_sq.size(), len(hklf5.scale_index)))
        if getattr(ls, "dw_correction", None) is not None:
            raise NotImplementedError("HKLF 5 data with a Debye-Waller correction are not verified")
    elif hklf5 is not None:
        raise NotImplementedError("HKLF 5 data without twin fractions")
    for component in observations.merohedral_components:
        if component.twin_law.den() != 1:
            raise NotImplementedError("non-integral twin laws are not verified")
    if len(observations.merohedral_components) and getattr(ls, "dw_correction", None) is not None:
        raise NotImplementedError("twinning with corrections is not verified")


def extinction_gradient(extinction, h, intensity, gradient):
    """Apply the extinction chain rule to independent-parameter derivatives."""
    multiplier, derivative = extinction.compute(h, intensity, True)
    gradient *= (multiplier + multiplier ** 3) / 2
    if extinction.grad:
        gradient[extinction.grad_index] += derivative
    return gradient


def swat_gradient(swat, state, index, intensity, gradient):
    """Apply SWAT to the derivatives of |F|^2 (intensity) of reflection `index`: the calculated
    intensity is A^2 |F|^2, so the derivatives with respect to the atoms get A^2 and the columns
    of g and U get 2 A (dA/dg) |F|^2 and 2 A (dA/dU) |F|^2."""
    a, d_g, d_u, _ = state
    gradient *= a[index] * a[index]
    g_index, u_index = swat.grad_indices
    gradient[g_index] += 2 * a[index] * d_g[index] * intensity
    gradient[u_index] += 2 * a[index] * d_u[index] * intensity
    return gradient


def hklf5_rows(ls):
    """The gradient of the intensity of measurement `i` for the HKLF 5 data of `ls` (hklf5.Hklf5Set): a function of
    the row's position and the index of the measurement's own line.

    The calculated intensity of a measurement is sum_j s_j |F(h_j)|^2 over the lines of its group (the line of the
    observation and the lines of the components, each at its own index h_j), s_j being 1 - sum(BASF) for a line with
    |batch| = 1 and the fraction n - 1 for |batch| = n >= 2 (the fixed 1/N of every domain when there is no BASF).
    The derivative with respect to a parameter of the atoms is sum_j s_j d|F(h_j)|^2/dp, with the linearisation of
    each line.

    The column of a refined fraction x_k (the scale n = k + 2) is the sum of |F(h_j)|^2 over the lines of scale n
    minus the sum over the lines of scale 1 -- of the observation alone when the observation has the scale 1 (the
    components of scale 1 are left out then) and of the components when it has not: this is the column that SHELXL's
    least squares has (BASF and its su agree for E [-1 b, 1 a], C [-2 b, -1 c, 1 a], B [-1 a, 2 b], ...; docs/findings/
    hklf5-abin-twst.md, `T-1a, second part`).  smtbx's own derivative with respect to the fractions is not used: it is wrong when
    the observation is not of the first domain and when a component is (findings, T-0 section 2).  Groups of two or more
    components of scale 1 and an observation of another scale are the one form where the su of BASF is not SHELXL's
    (`Hklf5Set.groups_not_verified`).

    With EXTI the calculated intensity of the measurement is m I, I the mixed intensity (sum_j s_j |F(h_j)|^2, before the
    correction) and m the multiplier of I and of the index of the measurement's label (the index of the last line of its group that
    is not systematically absent: that of the observation line, `h`, unless the observation is absent, where it is that of the last
    component that is not; SHELXL makes it so, and smtbx makes it from the observation line, which `Refinement` corrects:
    docs/findings/hklf5-abin-twst.md, T-0 3.4, T-1c and `T-1c fix`, M1): the row is the one above times the chain (m + m^3)/2 on
    every column, the columns of the fractions as well (the BASF and its su agree with SHELXL's only so: without the chain on them
    the su is 3.7 % off), and the column of EXTI is I dm/dx (`extinction_gradient`, as the rows of an HKLF 4 twin have it)."""
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    if getattr(ls, "block", None) is not None:
        jac = ls.block.mask(jac)                # (BLOC: blocked.py)
    hklf5 = ls.hklf5
    fractions = tuple(ls.observations.twin_fractions)
    values = [float(fraction.value) for fraction in fractions]
    scales = [1.0 - sum(values)] + values
    refined = [(k + 1, fraction.grad_index) for k, fraction in enumerate(fractions) if fraction.grad]
    offsets = hklf5.offsets.tolist()
    component_hkl = [tuple(row) for row in hklf5.component_hkl.tolist()]
    component_scale = hklf5.component_scale_index.tolist()
    scale_index = hklf5.scale_index.tolist()
    labels = [tuple(row) for row in hklf5.labels.tolist()]
    label_component = hklf5.label_component.tolist()
    linearisation = ls.one_h_linearisation
    extinction = ls.reparametrisation.extinction
    if not isinstance(extinction, xray.shelx_extinction_correction):
        extinction = None

    def gradient(position, h):
        total = flex.double(jac.n_cols, 0)
        sums = [0.0] * len(scales)
        lines = [(h, scale_index[position])]
        lines.extend((component_hkl[j], component_scale[j]) for j in range(offsets[position], offsets[position + 1]))
        # the line that plays the observation's part in the column of a fraction: the observation line, or, where the observation
        # is systematically absent, the label (the last component that is not)
        measurement = label_component[position] + 1
        observation = 0.0
        observation_scale = scale_index[position]
        for number, (index, scale) in enumerate(lines):
            linearisation.linearise(index)
            intensity = linearisation.observable
            if number == measurement:
                observation, observation_scale = intensity, scale
            sums[scale - 1] += intensity
            total += scales[scale - 1] * linearisation.grad_observable
        grad = jac * total
        first_domain = observation if observation_scale == 1 else sums[0]
        for number, column in refined:
            grad[column] += sums[number] - first_domain
        if extinction is not None:
            # the extinction of the measurement: its multiplier comes from the mixed intensity (before the correction) and
            # the index of its label (that of the observation line, h, unless the observation is absent), and the corrected
            # intensity is m(I) I; the chain rule (m + m^3)/2 is on every column, those of the fractions too, and the column
            # of EXTI is I dm/dx (the findings, T-1c and `T-1c fix`)
            mixed = sum(s * i for s, i in zip(scales, sums))
            grad = extinction_gradient(extinction, labels[position], mixed, grad)
        return grad
    return gradient


def data_normal_equations(ls):
    """Use the global scale and weights from the objective-only smtbx pass.

    Accumulate uncontracted sufficient statistics over all blocks. Eliminating
    a separate scale in each block would describe a different objective.
    The extra rank-one term in smtbx's separable-scale equations is retained;
    these are not the Schur complement of a full OSF Gauss-Newton system.
    The paths of the rows are the plain one, the Debye-Waller correction, SWAT,
    extinction, the merohedral twin components and the HKLF 5 measurements
    (`hklf5_rows`). Raises NotImplementedError for a mask, an extinction
    correction that is not the dummy or shelx one, and the combinations of the
    paths that were not compared (`_refuse_unsupported_corrections`).

    The blocks of reflections are shared out over forked processes when the work is large enough
    (fork_blocks; every path of the rows: plain, Debye-Waller correction, SWAT, extinction, merohedral twin
    components, HKLF 5 measurements); otherwise, and with `-t1`, they are done in this process in order.
    """
    _refuse_unsupported_corrections(ls)
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    if getattr(ls, "block", None) is not None:
        jac = ls.block.mask(jac)                # (BLOC: blocked.py)
    indices = ls.observations.fo_sq.indices()
    fo = ls.observations.fo_sq.data().as_numpy_array()
    fc = ls.fc_sq.data().as_numpy_array()
    weights = ls.weights.as_numpy_array()
    n = jac.n_rows
    linearisation = ls.one_h_linearisation
    correction = getattr(ls, "dw_correction", None)
    abin_f = getattr(ls, "abin_f", None)
    swat = getattr(ls, "swat", None)
    hklf5_gradient = hklf5_rows(ls) if len(ls.observations.twin_fractions) else None

    def accumulate(starts, normal):
        """Add the products of the blocks that begin at `starts` into `normal`; returns the sums (yo_grad,
        yc_grad as numpy arrays, yc2, yoyc) of the right-hand side over their reflections, in order."""
        yo_grad = flex.double(n, 0)
        yc_grad = flex.double(n, 0)
        yc2 = yoyc = 0.0
        for start in starts:
            end = min(start + BLOCK_SIZE, len(indices))
            design = np.empty((end - start, n))
            # the complex number added to F of each reflection of the block (the Debye-Waller correction or A + iB of ABIN, never
            # both: `_refuse_unsupported_corrections`) and the derivatives that the correction adds to those of F
            delta = columns = None
            if correction is not None:
                delta, columns = correction.differences(indices[start:end], derivatives=True)
            elif abin_f is not None:
                delta, columns = abin_f[start:end], {}
            for row, index in enumerate(range(start, end)):
                if hklf5_gradient is not None:
                    grad = hklf5_gradient(index, indices[index])
                    if swat is not None:
                        # (a and the mixed intensity of the measurement, at its place in the data: refine._swat_objective)
                        grad = swat_gradient(swat, ls.swat_state, index, ls.swat_state[3][index], grad)
                    design[row] = grad.as_numpy_array()
                    w, o, c = float(weights[index]), float(fo[index]), float(fc[index])
                    yo_grad += grad * (w * o)
                    yc_grad += grad * (w * c)
                    yc2 += w * c * c
                    yoyc += w * o * c
                    continue
                linearisation.linearise(indices[index])
                if delta is None:
                    observable_grad = linearisation.grad_observable
                else:
                    observable_grad = corrected_observable_grad(linearisation, delta, columns, row)
                grad = jac * observable_grad
                if len(ls.observations.merohedral_components):
                    intensity = linearisation.observable
                    components = ls.observations.merohedral_components
                    mixed_intensity = (1 - sum(component.value for component in components)) * intensity
                    grad *= 1 - sum(component.value for component in components)
                    h = indices[index]
                    for component in components:
                        law = component.twin_law.num()
                        transformed = tuple(sum(int(h[i]) * law[3*i+j] for i in range(3))
                                            for j in range(3))
                        linearisation.linearise(transformed)
                        twin_intensity = linearisation.observable
                        mixed_intensity += component.value * twin_intensity
                        grad += component.value * (jac * linearisation.grad_observable)
                        if component.grad:
                            grad[component.grad_index] += twin_intensity - intensity
                extinction = ls.reparametrisation.extinction
                if isinstance(extinction, xray.shelx_extinction_correction):
                    if delta is None:
                        intensity = (mixed_intensity if len(ls.observations.merohedral_components)
                                     else linearisation.observable)
                    else:
                        intensity = abs(linearisation.f_calc + delta[row]) ** 2
                    grad = extinction_gradient(extinction, indices[index], intensity, grad)
                if swat is not None:
                    grad = swat_gradient(swat, ls.swat_state, index, ls.swat_state[3][index], grad)
                design[row] = grad.as_numpy_array()
                # Retain smtbx's summation order for the two nearly cancelling
                # vectors in the reduced right-hand side. These are O(R P), while
                # the O(R P^2) matrix accumulation below uses BLAS-3.  (On the
                # forked path (fork_blocks) this order holds inside a run of blocks
                # only; the sums of the runs are added in the order of the runs.)
                w, o, c = float(weights[index]), float(fo[index]), float(fc[index])
                yo_grad += grad * (w * o)
                yc_grad += grad * (w * c)
                yc2 += w * c * c
                yoyc += w * o * c
            sw = np.sqrt(weights[start:end])
            design *= sw[:, None]
            normal += design.T @ design
        return yo_grad.as_numpy_array(), yc_grad.as_numpy_array(), yc2, yoyc

    normal, yo_grad, yc_grad, yc2, yoyc = fork_blocks.blocks(
        accumulate, n, list(range(0, len(indices), BLOCK_SIZE)), len(indices), BLOCK_SIZE)
    k = ls.scale_factor()
    # what the cross terms of the scale factor with the other parameters need (the listing's OSF row and
    # the correlations with OSF, step L-6c): k times sum w yc dyc/dp, and sum w yc^2
    ls.scale_cross = (k * yc_grad.copy(), yc2)
    grad_k = (yo_grad - 2 * k * yc_grad) / yc2
    rhs = k * (yo_grad - k * yc_grad) + grad_k * (yoyc - k * yc2)
    normal *= k * k
    normal += k * (np.outer(yc_grad, grad_k) + np.outer(grad_k, yc_grad))
    normal += yc2 * np.outer(grad_k, grad_k)
    normal /= ls.sum_w_yo_sq()
    rhs /= ls.sum_w_yo_sq()
    return flex.double(normal[np.triu_indices(n)]), flex.double(rhs)
