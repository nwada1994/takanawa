"""The rows that fix the origin of a polar space group, made as SHELXL's (step R-4, spec I-9, I-22 and I-37).

In a polar space group the structure can move as a whole along a polar direction v (the continuous seminvariants of
`cctbx.sgtbx.structure_seminvariants`: the axis of P2_1, the axes in the plane of Pc, the three axes of P1, the
diagonal (1, 1, 1) of R3 in rhombohedral axes), and the normal matrix of the data and restraints is singular along that
translation.  One row per direction takes the singularity away.  smtbx's row (`smtbx.refinement.restraints.
origin_fixing`) has the squares of the atomic numbers as weights and adds them to the normal matrix as they are,
which is orders of magnitude stronger than the diagonal of the matrix (the matrix of the data is divided by
sum w Fo^4); it fixes the weighted mean of the coordinates, and the su of the heavy atoms along the direction, and of
everything that correlates with them, come out far too small (`docs/findings/su-2333601.md`).

The row of this module is the one that SHELXL's su suggest: its weight for the coordinate k is the diagonal element
N_kk of the normal matrix (the data and the restraints, before the damping), and its strength is the sum of N_kk
along the direction:

    r_k = t_k N_kk,   T = r.t = sum_k t_k^2 N_kk,   N <- N + r r^T / T

where t is the null vector of the data: the shift of the independent parameters that moves every atom by v.  It is
found from the Jacobian of the reparametrisation (riding atoms, special positions, rigid groups, EXYZ pairs), as the
shift t of the independent parameters with  J t = V,  V being v for the three coordinates of every atom whose
coordinates are refined, and 0 for everything else.  Where all the coordinates of an independent parameter are plain
coordinates, t_k is the component of v and the row is the one of the prototype of step R-2.

The strength and the weights are an empirical form (docs/findings/origin-rows.md): the formula of SHELXL is not
known.  The binary of SHELXL has not been looked at.
"""

from __future__ import annotations

import functools

import numpy as np
from cctbx import sgtbx
from scitbx.array_family import flex

# the iteration that finds t stops when the squared norm of the gradient of |J t - V|^2 is this fraction of its start
_TOLERANCE = 1e-26
_MAX_ITERATIONS = 1000


def directions(space_group):
    """The continuous seminvariants of the space group: the directions (3 components of a fractional shift) along
    which the structure can move as a whole.  The same as the vectors smtbx's origin_fixing uses, in the same order."""
    vectors = sgtbx.structure_seminvariants(space_group).select(discrete=False).vectors_and_moduli()
    return tuple(tuple(float(c) for c in vector.v) for vector in vectors)


def translation(structure, jacobian_transpose, direction):
    """The shift t of the independent parameters (an array of jacobian_transpose.n_rows) that moves every atom by
    `direction` (fractional): the least-squares solution of  J t = V, where J is the Jacobian (n columns of the full
    parameters, one row of jacobian_transpose per independent parameter) and V has `direction` at the three coordinates
    of every atom whose site is refined and 0 at every other full parameter.  When the system has a solution (the
    atoms that are refined move as a whole, and nothing else depends on the origin) t is exact; it is the one of the
    smallest norm.  It is zero when no atom has a refined site.

    `structure` is the structure of the least-squares object that the Jacobian belongs to, which gives the places of the
    sites in the full parameters (cctbx's parameter map: the order of grad_fc)."""
    n_rows, n_cols = jacobian_transpose.n_rows, jacobian_transpose.n_cols
    parameter_map = structure.parameter_map()
    starts = np.fromiter((parameter_map[i].site for i in range(structure.scatterers().size())), dtype=np.intp)
    starts = starts[starts >= 0]
    target = np.zeros(n_cols)
    if starts.size:
        target[(starts[:, None] + np.arange(3)).ravel()] = np.tile(np.asarray(direction, dtype=float), starts.size)
    if not target.any():
        return np.zeros(n_rows)
    transposed = jacobian_transpose.transpose()

    def forward(x):             # J x: the full parameters from the independent ones
        return np.asarray((transposed * flex.double(x)).as_numpy_array())

    def backward(y):            # J^T y
        return np.asarray((jacobian_transpose * flex.double(y)).as_numpy_array())

    # conjugate gradients on the normal equations (CGLS), from 0: the solution of the smallest norm
    t = np.zeros(n_rows)
    residual = target.copy()
    s = backward(residual)
    p = s.copy()
    gamma = float(s @ s)
    start = gamma
    for _ in range(_MAX_ITERATIONS):
        if gamma <= _TOLERANCE * start or gamma == 0.0:
            break
        q = forward(p)
        alpha = gamma / float(q @ q)
        t += alpha * p
        residual -= alpha * q
        s = backward(residual)
        gamma_new = float(s @ s)
        p = s + (gamma_new / gamma) * p
        gamma = gamma_new
    # the loop ran out of iterations (its break did not come): t is the solution only if the normal equations are as
    # small as the stop test wants.  An inconsistent system (no exact t, a least-squares one) converges and is not refused
    if not (gamma <= _TOLERANCE * start or gamma == 0.0):
        raise ValueError(
            "the origin-fixing row of the direction (%s): the translation did not converge in %d iterations "
            "(|J^T (V - J t)| is %.1e of its start); not verified"
            % (", ".join("%g" % c for c in direction), _MAX_ITERATIONS, np.sqrt(gamma / start)))
    return t


class OriginRows:
    """smtbx's `origin_fixing_restraints_type`: made with the space group (and the structure of the least-squares
    object it belongs to), `add_to` puts one row per polar direction into the normal equations.  The weights and the
    strength are those described in the module's text."""

    def __init__(self, space_group, structure):
        self.directions = directions(space_group)
        self.structure = structure

    def has_floating_directions(self):
        return bool(self.directions)

    def add_to(self, normal_eqns, jacobian_transpose, params):
        """Add the rows to `normal_eqns` (a linear least-squares object that holds the data and the restraints and
        has not been damped).  `params` is smtbx's list of the parameters of the scatterers, which the weights of
        smtbx's rows are made from; the weights here come from the normal matrix."""
        if not self.has_floating_directions():
            return
        diagonal = np.asarray(normal_eqns.normal_matrix_packed_u().matrix_packed_u_diagonal(), dtype=float)
        for row, strength in self.rows(diagonal, jacobian_transpose):
            normal_eqns.add_equation(0, flex.double(row.tolist()), 1.0 / strength)

    def rows(self, diagonal, jacobian_transpose):
        """(row, strength) of every polar direction, one after the other, for the `diagonal` of the normal matrix before any of
        them: the matrix gets row row^T / strength."""
        for direction in self.directions:
            t = translation(self.structure, jacobian_transpose, direction)
            if not t.any():
                continue        # no refined site: nothing moves along the direction, and the matrix is not singular
            row = t * diagonal
            strength = float(row @ t)
            if not strength > 0:
                raise ValueError(
                    "the origin-fixing row of the direction (%s) has no strength: the data and the restraints do not "
                    "depend on any coordinate that moves along it; not verified"
                    % ", ".join("%g" % c for c in direction))
            yield row, strength


def rows_for(structure):
    """The `origin_fixing_restraints_type` of a least-squares object whose reparametrisation is of `structure`."""
    return functools.partial(OriginRows, structure=structure)
