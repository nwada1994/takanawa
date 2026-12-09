"""Step R-2: a prototype of an origin-fixing row made from the diagonal of the normal matrix (not product code).

    from probe_r2_prototype import install; install("diag")          # in a script
    PYTHONPATH=src:scripts/dev env/bin/python -m pytest -p r2_plugin ...   # in the tests (r2_plugin.py)

The row of a polar direction v is r_k = N_kk (the diagonal of the normal matrix, data and restraints, of
the independent parameter k) for every independent parameter that is the coordinate of an atom along the
axes v has, times the component of v, and it is added with the weight 1/T, T = sum_k r_k t_k (t the
translation of all the atoms along v: the null vector of the normal matrix).  smtbx's row is the squares
of the atomic numbers, with weight 1 (smtbx/refinement/restraints/origin_fixing.h).  The variants:

    diag        the new row in the cycles and the final covariance (the product's, which since step R-4 damps every input)
    diag+damp   the same, and the final covariance of an input without restraints is damped too (I-22)
    damp        smtbx's row and the damping of the final covariance of every input (I-22 alone)
    none        the product (src/takanawa as it is: since step R-4 the rows of origin.py, and the damping of every input)
    smtbx       the product's code with smtbx's row (before step R-4), the final covariance as before R-4 (damped with
                restraints only)

Since step R-4 the product passes its own `origin_fixing_restraints_type` (origin.rows_for, or oop.null() when an atom
with all three coordinates fixed holds the origin): the variants that name a row replace it, and leave oop.null() alone.

`weight` (default 1.0) multiplies 1/T.  Nothing here changes src/takanawa on disk.
"""
from __future__ import annotations

import numpy as np
from scitbx.array_family import flex
from libtbx import object_oriented_patterns as oop
from smtbx.refinement.restraints import origin_fixing_restraints as _ofr

from takanawa import refine

STATE = {"variant": "none", "weight": 1.0, "structure": None, "calls": 0}


class DiagonalOrigin(_ofr.atomic_number_weighting):
    """origin_fixing with the row made from the diagonal of the normal matrix."""

    def add_to(self, normal_eqns, jacobian_transpose, params):
        if not self.has_floating_directions:
            return
        xs = STATE["structure"]
        pm = xs.parameter_map()
        diag = np.asarray(normal_eqns.normal_matrix_packed_u().matrix_packed_u_diagonal(), dtype=float)
        n = len(diag)
        dense = np.asarray(jacobian_transpose.as_dense_matrix().as_numpy_array()).reshape(
            jacobian_transpose.n_rows, jacobian_transpose.n_cols)
        coordinate = {}          # (independent column, axis) -> True for a plain coordinate
        for i in range(len(xs.scatterers())):
            site = pm[i].site
            if site < 0:
                continue
            for c in range(3):
                col = dense[:, site + c]
                nz = np.flatnonzero(np.abs(col) > 1e-12)
                if len(nz) == 1 and abs(col[nz[0]] - 1.0) < 1e-9:
                    coordinate[(int(nz[0]), c)] = True
        from cctbx import sgtbx
        shifts = sgtbx.structure_seminvariants(xs.space_group()).select(discrete=False).vectors_and_moduli()
        for vm in shifts:
            v = np.array([float(x) for x in vm.v])
            row = np.zeros(n)
            t = np.zeros(n)
            for (k, c) in coordinate:
                if v[c] != 0.0:
                    row[k] += v[c] * diag[k]
                    t[k] += v[c]
            total = float(row @ t)
            if total <= 0:
                continue
            normal_eqns.add_equation(0, flex.double(row.tolist()), STATE["weight"] / total)
        STATE["calls"] += 1


_real_stable = refine._stable_least_squares
_real_build_covariance_of = refine.Refinement._build_covariance_of
_installed = []


def install(variant="diag", weight=1.0):
    STATE["variant"] = variant
    STATE["weight"] = weight
    if _installed:
        return
    _installed.append(True)

    def patched(*args, **kwargs):
        if not isinstance(kwargs.get("origin_fixing_restraints_type"), oop.null):
            if STATE["variant"] in ("diag", "diag+damp"):
                kwargs["origin_fixing_restraints_type"] = DiagonalOrigin
            elif STATE["variant"] in ("smtbx", "damp"):
                kwargs["origin_fixing_restraints_type"] = _ofr.atomic_number_weighting
        ls = _real_stable(*args, **kwargs)
        STATE["structure"] = ls.reparametrisation.structure
        return ls

    refine._stable_least_squares = patched

    def covariance_of(self, ls):
        if STATE["variant"] == "smtbx":
            # the final covariance as it was before step R-4: damped only with restraints
            if not self._restrained:
                if not getattr(ls, "matrix_built", False):
                    ls.build_up()
                return
            return _real_build_covariance_of(self, ls)
        if STATE["variant"] in ("diag+damp", "damp") and not self._restrained and self._linear_transform is None:
            if not getattr(ls, "matrix_built", False):
                ls.build_up()
            if not getattr(ls, "covariance_damped", False):
                packed = ls.normal_matrix_packed_u()
                packed.matrix_packed_u_diagonal_add_in_place(self.damping / 1000 * packed.matrix_packed_u_diagonal())
                ls.covariance_damped = True
            return
        return _real_build_covariance_of(self, ls)

    refine.Refinement._build_covariance_of = covariance_of
