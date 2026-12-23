"""The rows of the restraints as they were made before they were sparse (docs/findings/restraint-speed.md): one row at a time,
as dense arrays of rows times independent parameters.  The tests compare restraints.py's rows with these (the formulas of one
row are restraints.distance_and_gradient and the others it names)."""
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from cctbx import adptbx
from cctbx.array_family import flex

from takanawa import restraints


@dataclass
class DenseRows:
    delta: np.ndarray
    design: np.ndarray
    weights: np.ndarray
    reported_count: int
    display_rows: tuple = ()
    reporting_weights: np.ndarray | None = None

    def matrix_and_right_hand_side(self, factor):
        """factor times the sum of w x x^T and of w delta x, as dense arrays."""
        weighted = self.design * np.sqrt(self.weights)[:, None]
        return factor * (weighted.T @ weighted), factor * (self.design.T @ (self.weights * self.delta))


def _rows(deltas, design, sigmas, n_columns, display):
    """Rows whose normal-equation weights are 1/sigma_eff^2 and whose reported weights are 1/sigma'^2."""
    deltas, sigmas = np.array(deltas, float), np.array(sigmas, float)
    return DenseRows(deltas, np.array(design).reshape(len(deltas), n_columns), 1 / restraints.effective_sigma(sigmas, deltas)**2,
                len(deltas), tuple(display), 1 / sigmas**2)


def evaluate_distances(compiled, xs, reparametrisation, variables=None, variable_gradients=None):
    variables = variables or {}
    variable_gradients = variable_gradients or {}
    jac = reparametrisation.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        value, full = restraints.distance_and_gradient(xs, item.atoms)
        target = item.target.value(variables)
        if item.lower_bound and value >= target:
            continue
        deltas.append(target - value)
        row = (jac * flex.double(full)).as_numpy_array().copy()
        if item.target.variable is not None:
            row -= item.target.coefficient * variable_gradients[item.target.variable]
        design.append(row)
        sigmas.append(item.sigma)
        display.append(restraints.DisplayRow('BUMP' if item.lower_bound else item.kind, item.atoms, target, value,
                                  item.sigma, item.record))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


def evaluate_chiv(compiled, xs, rp, variables=None, variable_gradients=None):
    variables, variable_gradients = variables or {}, variable_gradients or {}
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        value, full = restraints.volume_and_gradient(xs, item.atoms)
        target = item.target.value(variables)
        row = (jac * flex.double(full)).as_numpy_array().copy()
        if item.target.variable is not None:
            row -= item.target.coefficient * variable_gradients[item.target.variable]
        deltas.append(target-value)
        design.append(row)
        sigmas.append(item.sigma)
        display.append(restraints.DisplayRow('CHIV', item.atoms, target, value, item.sigma, item.record,
                                  zero_target=item.target.variable is None and item.target.coefficient == 0))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


def evaluate_delu(compiled, xs, rp):
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        value, full = restraints.adp_projection(xs, item.atoms, item.record)
        deltas.append(-value)
        design.append(restraints.adp_independent_gradient(full, jac))
        sigmas.append(item.sigma)
        display.append(restraints.DisplayRow('DELU', item.atoms, 0., value, item.sigma,
                                  item.record, group=item.order))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


def evaluate_rigu(compiled, xs, rp):
    """RIGU rows; axes and sigmas are held fixed while differentiating U."""
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    cell = xs.unit_cell()
    orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    scale = restraints.adp_cell_scale(cell, compiled[0].record) if compiled else 1.
    transform = np.diag((scale, scale, 1.))
    reference = np.array((23., 37., 41.))
    reference /= np.linalg.norm(reference)
    for item in compiled:
        a, b = (xs.scatterers()[ref.index] for ref in item.atoms)
        vector = orth @ (np.array(b.site) - np.array(a.site))
        distance = np.linalg.norm(vector)
        if distance == 0:
            raise ValueError('RIGU pair %s-%s has zero separation' % (a.label, b.label))
        z = vector / distance
        x = np.cross(z, reference)
        norm = np.linalg.norm(x)
        if norm < np.sin(np.radians(.3)):
            raise ValueError('RIGU bond %s-%s is within 0.3 degrees of the unverified reference '
                             'direction (23, 37, 41)' % (a.label, b.label))
        x /= norm
        y = np.cross(x, z)
        ueq = sum(adptbx.u_star_as_u_iso(cell, atom.u_star) for atom in (a, b))
        if 1 + ueq / .16 <= 0:
            raise ValueError('RIGU pair has unverified nonpositive sigma factor')
        factor = distance * np.sqrt(1 + ueq / .16)
        dz = transform @ z
        for power, axis in enumerate((z, x, y), 1):
            if power == 1 and item.skip_zz:
                continue
            da = transform @ axis
            coeff = (restraints.adp_u_star_coefficients(cell, da + dz)
                     - restraints.adp_u_star_coefficients(cell, da - dz)) / 4
            value, full = restraints.adp_pair_value_and_gradient(xs, item.atoms, coeff)
            deltas.append(-value)
            design.append(restraints.adp_independent_gradient(full, jac))
            sigma = item.sigma * factor**power
            sigmas.append(sigma)
            display.append(restraints.DisplayRow('RIGU', item.atoms, 0., value, sigma, item.record, group=power))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


def evaluate_similar_adp(compiled, xs, rp):
    cell = xs.unit_cell()
    basis = np.eye(6)
    cif = np.array([adptbx.u_star_as_u_cif(cell, tuple(v)) for v in basis]).T
    ueq = np.array([adptbx.u_star_as_u_iso(cell, tuple(v)) for v in basis])
    isotropic = np.array(adptbx.u_star_as_u_cif(cell, adptbx.u_iso_as_u_star(cell, 1.)))
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for item in compiled:
        matrix = cif if item.kind == 'SIMU' else cif - np.outer(isotropic, ueq)
        components = [(number, coeff, u, u) for number, coeff, u in zip(range(1, 7), matrix, isotropic if item.kind == 'SIMU' else np.zeros(6))]
        if item.kind == 'SIMU':
            first, second = (xs.scatterers()[index].flags.use_u_aniso() for index in sorted(ref.index for ref in item.atoms))
            if not first and not second:
                # two isotropic atoms: one row, the difference of their U (`SIMU Uiso C1 C2` of shelxl)
                components = [(0, np.zeros(6), 1., 1.)]
            elif not first:
                # an isotropic atom before an anisotropic one in the file: shelxl takes its U for the value of all six components, U23,
                # U13 and U12 too, and the isotropic tensor for their derivatives; after one, the isotropic tensor for both
                # (docs/findings/simu-isor.md)
                components = [(number, coeff, 1., slope) for number, coeff, _, slope in components]
        for component, coeff, iso_coeff, iso_slope in components:
            full, value = np.zeros(xs.parameter_map().n_parameters), 0.
            for sign, ref in zip((1, -1), item.atoms):
                scatterer = xs.scatterers()[ref.index]
                pm = xs.parameter_map()[ref.index]
                if scatterer.flags.use_u_aniso():
                    value += sign * float(coeff @ np.array(scatterer.u_star))
                    if pm.u_aniso >= 0:
                        full[pm.u_aniso:pm.u_aniso+6] += sign * coeff
                else:
                    value += sign * iso_coeff * scatterer.u_iso
                    if pm.u_iso >= 0:
                        full[pm.u_iso] += sign * iso_slope
            deltas.append(-value)
            design.append(restraints.adp_independent_gradient(full, jac))
            sigmas.append(item.sigma)
            atoms = item.atoms
            displayed = value if item.kind == 'SIMU' else -value
            if item.kind == 'SIMU' and atoms[0].index > atoms[1].index:
                atoms = atoms[::-1]
                displayed = -displayed
            display.append(restraints.DisplayRow(item.kind, atoms, 0., displayed, item.sigma, item.record, group=component))
    sigmas = np.array(sigmas, float)
    return DenseRows(np.array(deltas, float), np.array(design).reshape(len(deltas), jac.n_rows),
                1 / sigmas**2, len(deltas), tuple(display), 1 / sigmas**2)


def evaluate_flat(groups, xs, rp):
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, sigmas, display = [], [], [], []
    for group in groups:
        evaluated = []
        for atom in group.atoms[3:]:
            atoms = group.atoms[:3] + (atom,)
            value, full = restraints.volume_and_gradient(xs, atoms)
            deltas.append(-value)
            design.append((jac * flex.double(full)).as_numpy_array().copy())
            sigmas.append(group.sigma)
            evaluated.append((abs(value), atoms, value))
        if evaluated:
            index = max(range(len(evaluated)), key=lambda i: evaluated[i][0])
            _, atoms, value = evaluated[index]
            display.append(restraints.DisplayRow('FLAT', atoms, 0., value, group.sigma, group.record,
                                      flat_values=tuple(item[2] for item in evaluated),
                                      flat_index=index))
    return _rows(deltas, design, sigmas, jac.n_rows, display)


def evaluate_sump(compiled, variables, gradients, n_independents):
    deltas, design, weights, reporting, display = [], [], [], [], []
    for item in compiled:
        value = sum(coefficient * variables[number] for coefficient, number in item.terms)
        row = sum((coefficient * gradients[number] for coefficient, number in item.terms),
                  np.zeros(n_independents))
        for _, number in item.terms:
            if not np.any(gradients[number]):
                # the term would count in the value but move nothing: the occupancies that this
                # free variable sets are not refined here (unverified; docs/findings/sump.md)
                raise ValueError('SUMP %g: FVAR %d has no derivative (its occupancies are not '
                                 'refined); not verified' % (item.target, number))
        delta = item.target - value
        # shelxl puts the row into the normal equations with sigma_eff = max(sigma', |delta|/100),
        # the sigma' = max(sigma, .0001) staying in the restraint statistics (docs/findings/sump.md)
        sigma_eff = float(restraints.effective_sigma(item.sigma, delta))
        deltas.append(delta)
        design.append(row)
        weights.append(1 / sigma_eff**2)
        reporting.append(1 / item.sigma**2)
        display.append(restraints.DisplayRow('SUMP', (), item.target, value, item.sigma, item.record,
                                  variables=item.terms))
    return DenseRows(np.array(deltas), np.array(design).reshape(len(deltas), n_independents),
                np.array(weights), len(deltas), tuple(display), np.array(reporting))


def evaluate_equivalent_distances(groups, xs, rp):
    """All pairwise distance differences with separate fit and report weights."""
    jac = rp.jacobian_transpose_matching_grad_fc()
    deltas, design, weights, report, display = [], [], [], [], []
    for group_index, group in enumerate(groups):
        m = len(group.pairs)
        if m < 2:
            # A single distance makes no rows, so its distance is never needed.
            continue
        evaluated = [restraints.distance_and_gradient(xs, pair) for pair in group.pairs]
        for i, j in combinations(range(m), 2):
            di, gi = evaluated[i]
            dj, gj = evaluated[j]
            deltas.append(dj - di)
            design.append((jac * flex.double(gi - gj)).as_numpy_array().copy())
            report.append(1 / group.sigma**2)
            weights.append((2 / m) / float(restraints.effective_sigma(group.sigma, dj - di))**2)
            indices = group.display_indices or tuple(range(m))
            pairs = group.display_pairs or group.pairs
            display.append(restraints.DisplayRow('SADI', (pairs[i], pairs[j]),
                                      dj, di, group.sigma, group.record, group_index,
                                      (indices[i], indices[j]), display_group=group.display_group))
    return DenseRows(np.array(deltas), np.array(design).reshape(len(deltas), jac.n_rows),
                np.array(weights), len(deltas), tuple(display), np.array(report))
