"""Affine changes of independent variables for linear constraints.

The rows of ``matrix`` describe the old independent parameters in terms of
new ones. The offset applies to parameter values, never to shifts or gradients.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class LinearTransform:
    matrix: np.ndarray
    offset: np.ndarray

    def __post_init__(self):
        matrix = np.array(self.matrix, dtype=float, copy=True)
        offset = np.array(self.offset, dtype=float, copy=True)
        if matrix.ndim != 2 or offset.shape != (matrix.shape[0],):
            raise ValueError('incompatible affine transform dimensions')
        if not np.isfinite(matrix).all() or not np.isfinite(offset).all():
            raise ValueError('non-finite affine transform')
        if np.linalg.matrix_rank(matrix) != matrix.shape[1]:
            raise ValueError('dependent columns in affine transform')
        matrix.flags.writeable = False
        offset.flags.writeable = False
        object.__setattr__(self, 'matrix', matrix)
        object.__setattr__(self, 'offset', offset)

    def values(self, independent):
        return self.matrix @ independent + self.offset

    def shifts(self, independent_shifts):
        return self.matrix @ independent_shifts

    def design(self, design):
        return design @ self.matrix

    def normal_equations(self, normal, rhs):
        return self.matrix.T @ normal @ self.matrix, self.matrix.T @ rhs

    def covariance(self, independent_covariance):
        return self.matrix @ independent_covariance @ self.matrix.T


def eliminate(constraints, dependent):
    """Map the remaining shifts to the original shifts under ``constraints @ x = 0``.

    The caller chooses dependent columns so that named free variables remain in
    the basis.  This also keeps unconstrained independent parameters unchanged.
    """
    constraints = np.asarray(constraints, dtype=float)
    dependent = tuple(dependent)
    if constraints.ndim != 2 or len(dependent) != constraints.shape[0]:
        raise ValueError('one dependent column is required for each constraint')
    if len(set(dependent)) != len(dependent) or any(
            i < 0 or i >= constraints.shape[1] for i in dependent):
        raise ValueError('invalid dependent columns')
    keep = tuple(i for i in range(constraints.shape[1]) if i not in dependent)
    matrix = np.zeros((constraints.shape[1], len(keep)))
    matrix[list(keep), np.arange(len(keep))] = 1
    if dependent:
        matrix[list(dependent), :] = np.linalg.solve(
            constraints[:, dependent], -constraints[:, keep])
    return LinearTransform(matrix, np.zeros(constraints.shape[1])), keep


def u_transform(ins, unit_cell, owner, jacobian, variable_gradients):
    """Construct independent-shift constraints for coded U values.

    The smtbx Jacobian uses U* order (11,22,33,12,13,23), whereas the
    SHELX atom line uses CIF order (11,22,33,23,13,12).
    """
    from cctbx import adptbx

    n = jacobian.shape[0]
    rows = []
    candidates = set()
    basis = np.eye(6)
    to_cif = np.array([adptbx.u_star_as_u_cif(unit_cell, tuple(v))
                       for v in basis]).T
    # the atoms of an EADP group other than the first have its codes (shelx/shared.py); the first
    # one carries the relations, which hold for the others through the shared parameter
    followers = {i for group in getattr(ins, 'shared_u', ()) for i in group[1:]}
    for atom in ins.atoms:
        if atom.index in followers:
            continue
        constrained = [i for i, code in enumerate(atom.u)
                       if code.kind in ('fixed', 'zero', 'fv', 'fv_minus_1')]
        if not constrained or len(constrained) == len(atom.u) and all(
                atom.u[i].kind in ('fixed', 'zero') for i in constrained):
            continue
        if atom.is_isotropic:
            cols = [j for j, key in owner.items() if key == (atom.index, 'uiso')]
            if not cols:
                continue
            derivatives = jacobian[:, cols].T
        else:
            names = ('u11', 'u22', 'u33', 'u12', 'u13', 'u23')
            cols = [next(j for j, key in owner.items() if key == (atom.index, name))
                    for name in names]
            derivatives = (to_cif @ jacobian[:, cols].T)[[0, 1, 2, 5, 4, 3]]
        candidates.update(np.flatnonzero(np.any(derivatives != 0, axis=0)))
        for i in constrained:
            code = atom.u[i]
            row = derivatives[i].copy()
            if code.kind == 'fv':
                row -= code.p * variable_gradients[code.free_variable]
            rows.append(row)
    if not rows:
        return None, tuple(range(n))
    equations = np.array(rows)
    dependent = []
    for column in sorted(candidates):
        chosen = dependent + [int(column)]
        if np.linalg.matrix_rank(equations[:, chosen]) > len(dependent):
            dependent.append(int(column))
            if len(dependent) == len(rows):
                break
    if len(dependent) != len(rows):
        raise ValueError('U constraints are dependent or incompatible with reparametrisation')
    return eliminate(equations, dependent)


def site_transform(ins, owner, jacobian, transform=None, keep=None):
    """Intersect a previous transform with fixed fractional-coordinate shifts."""
    n = jacobian.shape[0]
    if transform is None:
        transform = LinearTransform(np.eye(n), np.zeros(n))
        keep = tuple(range(n))
    rows = []
    for atom in ins.atoms:
        kinds = [c.kind for c in atom.site]
        if not (any(k == 'free' for k in kinds)
                and any(k in ('fixed', 'zero') for k in kinds)):
            continue
        for axis, code in zip(('x', 'y', 'z'), atom.site):
            if code.kind not in ('fixed', 'zero'):
                continue
            column = next((j for j, key in owner.items()
                           if key == (atom.index, axis)), None)
            if column is None:
                continue
            row = jacobian[:, column] @ transform.matrix
            if np.linalg.norm(row) > 1e-12:
                rows.append(row)
    if not rows:
        return transform, keep
    equations = np.array(rows)
    independent = []
    for row in equations:
        if np.linalg.matrix_rank(np.array(independent + [row])) > len(independent):
            independent.append(row)
    equations = np.array(independent)
    dependent = []
    for column in range(equations.shape[1]):
        if np.linalg.matrix_rank(equations[:, dependent + [column]]) > len(dependent):
            dependent.append(column)
            if len(dependent) == len(equations):
                break
    reduced, retained = eliminate(equations, dependent)
    return (LinearTransform(transform.matrix @ reduced.matrix, transform.offset),
            tuple(keep[i] for i in retained))
