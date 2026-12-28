"""The parameter table (`N value esd shift/esd parameter`) and the largest correlation matrix elements of a
least-squares cycle (step L-6c, docs/findings/listing-atoms.md).

The table lists the parameters of the cycle as SHELXL numbers them: the overall scale factor OSF (1), the
free variables (FVAR 2, ...), the twin fractions, the extinction parameter, the SWAT parameters, and then the
parameters of the atoms in the order of the atom list (x y z U11 U22 U33 U23 U13 U12; an isotropic atom's U is
U11).  A parameter that other parameters fix (a riding atom, the second atom of an EADP or EXYZ group) is not
one.  The parameters that turn or size a group stand before the rows of the group's first atom: size, rotX, rotY,
rotZ of a rigid group (AFIX 6, 9), tors and dist of a rotating one (AFIX 7, 8, and the riding groups that turn or
refine their distance), named with that atom; their values are the shifts of the cycle (display_scale gives
SHELXL's sign and unit).  The values are those after the shifts of the cycle and the bounds of U; the esds are
the ones of the cycle's normal matrix (`Refinement.su_scale`).

takanawa solves the scale factor apart from the other parameters (spec §9.2, D-10), so the OSF row and the
correlations with OSF come from the cross terms of the full normal equations: with the sum w yc^2 of the
calculated intensities, the vector k sum w yc dyc/dp of the scale factor's cross terms with the other
parameters (`normal_eqns.data_normal_equations` keeps them), and the covariance C of the other parameters
(taken from the matrix the solver inverted, which is the Schur complement up to the data's gradient),
var(k) = s^2 / sum w yc^2 + (k a)^T C (k a) / (sum w yc^2)^2 and cov(k, p) = -C (k a) / sum w yc^2, k the scale
factor (OSF squared).  The OSF listed after a cycle is the one that the Gauss-Newton step of the full system
gives, sqrt(k_opt - (k a)^T dp / sum w yc^2), and its shift is the change from the OSF of the cycle before.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
from cctbx import adptbx

from . import native_tables

UNREFINED_FVAR_SU = 9.99999       # the esd SHELXL lists for a free variable no parameter carries

_ATOM_ORDER = {"x": 0, "y": 1, "z": 2, "uiso": 3, "u11": 3, "u22": 4, "u33": 5, "u23": 6, "u13": 7, "u12": 8,
               "occ": 9,
               # the parameters of a rigid group stand before the coordinates of its first atom: size, then the three
               # rotations (SHELXL's table of AFIX 59 and AFIX 66 groups)
               "size": -4, "rotX": -3, "rotY": -2, "rotZ": -1, "tors": -5, "dist": -4}
_GROUP_LABELS = ("size", "rotX", "rotY", "rotZ", "dist")
# SHELXL's rotX, rotY and rotZ turn a group the opposite way to smtbx's rotation parameters (every correlation of the
# three with another parameter has the opposite sign in the listings of both: docs/findings/listing-atoms.md, section 2.4)
_ROTATIONS = ("rotX", "rotY", "rotZ")


def display_sign(label):
    """-1 for the parameters that SHELXL's table lists with the sign of smtbx's reversed, 1 for the others."""
    return -1.0 if label in _ROTATIONS else 1.0


def display_scale(label, factor=1.0):
    """The factor that takes smtbx's parameter to the one SHELXL lists: the sign of the three rotations of a rigid
    group; for the torsion of a rotating group the distance of its first atom from the axis (SHELXL lists the
    length of the atom's path in Angstrom, smtbx's parameter is the angle in radians); for the distance of a riding
    group the reciprocal of the distance (SHELXL's `dist` is the relative change; the size of an AFIX 8 group with
    m = 0 is that already: `factor` 1)."""
    return factor if label in ("tors", "dist") else display_sign(label)
_CIF_INDEX = {"u11": 0, "u22": 1, "u33": 2, "u12": 3, "u13": 4, "u23": 5}      # of u_star_as_u_cif
_STAR_AXES = {"u11": (0, 0), "u22": (1, 1), "u33": (2, 2), "u12": (0, 1), "u13": (0, 2), "u23": (1, 2)}
_LABEL = {"u11": "U11", "u22": "U22", "u33": "U33", "u23": "U23", "u13": "U13", "u12": "U12",
          "uiso": "U11", "occ": "sof"}


@dataclass(frozen=True)
class ListedParameter:
    number: int
    label: str          # OSF, FVAR, BASF, EXTI, SWAT, x, y, z, U11 ... U12, tors, sof
    atom: str           # the atom's name, or the number of FVAR, BASF or SWAT (blank for OSF and EXTI)
    value: float
    su: float
    shift: float        # shift / su
    change: float = 0.0     # the shift of the cycle in the unit of the value (OSF, FVAR, BASF, EXTI, SWAT; CGLS lists it)

    @property
    def name(self):
        """The name in the correlation table: the label and the atom with a blank between them."""
        return "%s %s" % (self.label, self.atom)


@dataclass(frozen=True)
class Correlation:
    elements: tuple     # (r, name of the later parameter, name of the earlier one), the table's order
    limit: float        # the table lists |r| above this, the message names it when none is


def _level(more):
    """The one level of MORE that the sections follow (listing_values.level_of): the rows, the correlation elements
    and the cycles that write a table all use it."""
    from . import listing_values
    return listing_values.level_of(more)


def row_threshold(more, last):
    """The |shift/esd| above which a row that is not always listed is written, or None when every row is (MORE
    3 or more) or when the cycle has no table (MORE 0 writes the table in the last cycle only).  SHELXL's
    threshold is 3 ** (2 - |MORE|) in a cycle that is not the last one and a third of it in the last cycle:
    MORE 1 3 and 1, MORE 2 1 and 1/3, MORE 0 3 (docs/findings/listing-atoms.md, section 2.1)."""
    level = _level(more)
    if level >= 3:
        return None
    return 3.0 ** (2 - level - (1 if last else 0))


def more_verified(more):
    """Whether the parameter table and the correlation matrix at this MORE are checked against SHELXL: the
    integers from -2 to 3, and 2.5, which SHELXL reads as 2 (docs/findings/listing-atoms.md, sections 2.1 and 6).
    MORE 4 and more write as MORE 3 does but are not in any SHELXL listing seen, so they are named (D-116 item 4).
    A value that is not a number is not named."""
    if more != more:
        return True
    return more == 2.5 or (float(more).is_integer() and -2 <= more <= 3)


# the warnings, once a run, for the forms that the listing writes and takanawa has not checked against SHELXL
# (docs/findings/listing-atoms.md, section 6)
UNVERIFIED_DIST_WARNING = ("Warning: the dist rows of the riding groups with AFIX n = 4 (the X-H distance refined) "
                           "are not verified against SHELXL")
UNVERIFIED_MORE_WARNING = ("Warning: the parameter table and the correlation matrix for MORE %s are not verified "
                           "against SHELXL")


def shown_parameters(parameters, more, last):
    """The rows of the table that SHELXL writes: with MORE 3 or more every parameter; below that OSF, the free
    variables, BASF, EXTI and SWAT, and the parameters whose |shift/esd| is above the threshold of the MORE
    level and the place of the cycle (`row_threshold`).  MORE 0 writes the table in the last cycle only (`last`)."""
    level = _level(more)
    if level >= 3:
        return list(parameters)
    if level == 0 and not last:
        return []
    limit = row_threshold(level, last)
    return [p for p in parameters
            if p.label in ("OSF", "FVAR", "BASF", "EXTI", "SWAT") or abs(p.shift) > limit]


def correlation_rule(more):
    """(limit, most elements) of the correlation table for the MORE level, or None when none is written:
    |r| above 0.5 and at most 24 elements for MORE 1 (and the default, -1), |r| above 0.25 and at most 24
    for MORE 2 (and -2), |r| of 0.1 or more and no most for MORE 3 or more; MORE 0 writes none."""
    level = _level(more)
    if level == 0:
        return None
    if level >= 3:
        return 0.1, None
    if level == 2:
        return 0.25, 24
    return 0.5, 24


class _DenseCovariance:
    """The covariance matrix of the cycle as a dense numpy array: what the tables read of it (its diagonal, the product with a
    vector, the large correlations)."""

    def __init__(self, dense, raw=None):
        self.dense = dense
        self.raw = dense if raw is None else raw     # without the signs of `display_scale`

    def diagonal(self):
        return np.diagonal(self.dense)

    def dot(self, x):
        return self.dense @ x

    def quadratic(self, x):
        return float(x @ self.raw @ x)

    def large(self, inverse, limit, inclusive):
        n = len(inverse)
        corr = self.dense * inverse[:, None] * inverse[None, :]
        np.fill_diagonal(corr, 0.0)
        mask = np.abs(corr) >= limit if inclusive else np.abs(corr) > limit
        first, second = np.nonzero(np.triu(mask, 1))
        return first, second, corr[first, second]


class _PackedCovariance:
    """The same from the packed upper triangle, scaled by `factor`, without the dense matrix (the C++ kernel,
    native_tables.py).  `signs` (the scales of display_scale) are those of the dense matrix times np.outer(signs, signs), which
    the diagonal, the product with the vector of the OSF and the correlations see, and the quadratic form of a free variable
    does not (`raw_dense`).  A product with a vector differs from the BLAS's in the order of the additions only."""

    def __init__(self, packed, n, factor, signs=None):
        self.packed, self.n, self.factor = packed, n, factor
        self.signs = None if signs is None or not np.any(signs != 1.0) else np.asarray(signs, dtype=float)

    def diagonal(self):
        diagonal = self.packed[native_tables.diagonal_positions(self.n)] * self.factor
        return diagonal if self.signs is None else diagonal * (self.signs * self.signs)

    def dot(self, x):
        return native_tables.symmetric_product(self.packed, self.n, self.factor, x, self.signs)

    def quadratic(self, x):
        return float(native_tables.symmetric_product(self.packed, self.n, self.factor, x) @ x)

    def large(self, inverse, limit, inclusive):
        return native_tables.large_correlations(self.packed, self.n, self.factor, inverse, limit, inclusive, self.signs)


def _atom_value(kind, scatterer, unit_cell):
    if kind in ("x", "y", "z"):
        return scatterer.site["xyz".index(kind)]
    if kind == "occ":
        return scatterer.occupancy
    if scatterer.flags.use_u_aniso() and kind in _CIF_INDEX:
        return adptbx.u_star_as_u_cif(unit_cell, scatterer.u_star)[_CIF_INDEX[kind]]
    return scatterer.u_iso


class State:
    """What `cycle_tables` reads of the Refinement, taken at the end of the cycle (the structure as the cycle left it, the free variables
    and their derivatives, the values of BASF, EXTI and SWAT, the names of the parameters), so that the tables can be made later, while
    the next cycle is on its way (`Refinement.run`, "Using all the cores" of docs/findings/gpu.md): what the next cycle changes of the
    Refinement is not what the tables are made of.  It takes the place of `r`; `_osf_listed` is the one thing it writes (the OSF
    listed: the next cycle's tables start from it, and the caller puts it back on the Refinement)."""

    def __init__(self, r):
        names = r._parameter_names()
        self._names, self._parameter_owner, self._lever_arm = names, r._parameter_owner, dict(getattr(r, "_lever_arm", {}))
        self._su_scale = r.su_scale()
        structure = r.stored_structure()
        self._structure = structure.deep_copy_scatterers() if structure is r.model.xray_structure else structure
        self._free, self._gradients = r.free_variables(), r.free_variable_gradients()
        self.basf_fractions = tuple(SimpleNamespace(value=c.value) for c in r.basf_fractions)
        self.extinction = None if r.extinction is None else SimpleNamespace(value=r.extinction.value)
        self.swat = None if r.swat is None else SimpleNamespace(values=tuple(r.swat.values))
        self._idle_torsions = r.idle_torsion_rows()
        free = r.model.free_variables
        self.model = SimpleNamespace(ins=r.model.ins, free_variables=None if free is None else list(free))
        self._osf_listed = None

    def _parameter_names(self):
        return self._names

    def su_scale(self):
        return self._su_scale

    def idle_torsion_rows(self):
        return self._idle_torsions

    def stored_structure(self):
        return self._structure

    def free_variables(self):
        return self._free

    def free_variable_gradients(self):
        return self._gradients


class Solved:
    """What `cycle_tables` reads of the least-squares object of a cycle (the covariance matrix and the numbers that go with it), kept
    for the tables that are made later, so that the object itself (its normal matrix and the rest of its two triangles) is let go of
    when the next cycle takes its place."""

    def __init__(self, ls):
        self._covariance, self._covariance_scale = ls.covariance_matrix(), ls.covariance_scale()
        self._scale, self.scale_cross, self._k = ls._scale, getattr(ls, "scale_cross", None), ls.scale_factor()
        self.swat_unseen = getattr(ls, "swat_unseen", ())

    def covariance_matrix(self):
        return self._covariance

    def covariance_scale(self):
        return self._covariance_scale

    def scale_factor(self):
        return self._k


def cycle_tables(r, ls, step, linear=None):
    """(parameters, correlation) of the cycle just solved on `r` (a Refinement): `ls` is the cycle's
    least-squares object with its covariance matrix, `step` the independent parameters' shifts that were
    applied.  With linearly constrained parameters (`linear` is `Refinement._linear_tables`: the covariance of
    the reduced parameters, their step, the independent parameters they are, the matrix that takes a reduced
    step to the independent one, and the scale of the covariance) the solver works on the reduced
    parameters, which are the rows of the table.  The parameters are all of the table's rows, numbered;
    `shown_parameters` takes the ones SHELXL writes.  The correlation is None for MORE 0."""
    from . import listing_values
    ins = r.model.ins
    more = listing_values.more_level(ins) if ins is not None else listing_values.MORE_DEFAULT
    all_names = r._parameter_names()
    all_owners = r._parameter_owner
    if linear is None:
        packed = ls.covariance_matrix()
        keep = tuple(range(len(all_names)))
        matrix = None
        scale = ls.covariance_scale() * r.su_scale() ** 2
        factor = (r.su_scale() / ls._scale) ** 2
    else:
        # (the parameters of a linearly constrained least squares, `matrix` from them to the independent ones; or, with
        # `matrix` None, the independent parameters `keep` that the block of a cycle of BLOC refines)
        dense, step, keep, matrix, scale = linear
    names = [all_names[k] for k in keep]
    owners = [all_owners[k] for k in keep]
    n = len(names)
    # the parameters that SHELXL lists in another unit or with the other sign: the rotations of a rigid group and the
    # torsions of rotating groups (`display_scale`): the listed parameter is `signs` times smtbx's
    lever = getattr(r, "_lever_arm", {})
    signs = np.array([display_scale(label, lever.get(keep[j], 1.0)) for j, (label, _) in enumerate(names)])
    covariance = None
    if linear is None:
        if native_tables.available() and n * (n + 1) // 2 == packed.size():
            # the matrix stays a packed triangle: no dense copy of it, and the tables read it there
            covariance = _PackedCovariance(packed.as_numpy_array(), n, factor, signs)
        else:
            dense = np.array(packed.matrix_packed_u_as_symmetric().as_numpy_array(), dtype=float)
            dense *= factor
    raw_step = np.asarray(step)       # the free variables are made of parameters that keep their form
    if covariance is not None and np.any(signs != 1.0):
        step = raw_step * signs
    if covariance is None:
        raw_dense = dense
        if np.any(signs != 1.0):
            dense = dense * np.outer(signs, signs)
            step = raw_step * signs
        covariance = _DenseCovariance(dense, raw_dense)
    sd = np.sqrt(np.maximum(covariance.diagonal(), 0.0))
    structure = r.stored_structure()
    unit_cell = structure.unit_cell()
    reciprocal = unit_cell.reciprocal_parameters()[:3]
    scatterers = structure.scatterers()
    free = r.free_variables()
    gradients = r.free_variable_gradients()
    rows = []       # (sort key, label, atom, value, su, shift/su, independent parameter or None, change)

    def ratio(shift, su):
        return shift / su if su > 0 else 0.0

    for k, (label, atom) in enumerate(names):
        if label == "BASF":
            rows.append(((2, int(atom), 0), "BASF", atom, r.basf_fractions[int(atom) - 1].value,
                         sd[k], ratio(step[k], sd[k]), k, float(step[k])))
        elif label == "EXTI":
            rows.append(((3, 0, 0), "EXTI", "", r.extinction.value, sd[k], ratio(step[k], sd[k]), k, float(step[k])))
        elif label == "SWAT":
            unseen = keep[k] in getattr(ls, "swat_unseen", ())
            rows.append(((4, int(atom), 0), "SWAT", atom, r.swat.values[int(atom) - 1], UNREFINED_FVAR_SU if unseen else sd[k],
                         0.0 if unseen else ratio(step[k], sd[k]), k, 0.0 if unseen else float(step[k])))
        elif label == "FVAR":
            number = int(atom)
            if matrix is not None:
                gradient = matrix.T @ gradients[number]
            else:
                gradient = gradients[number] if linear is None else gradients[number][list(keep)]
            su = math.sqrt(max(covariance.quadratic(gradient), 0.0))
            rows.append(((1, number, 0), "FVAR", atom, free[number], su, ratio(float(gradient @ raw_step), su), k,
                         float(gradient @ raw_step)))
        else:
            i, kind = owners[k]
            order = (_ATOM_ORDER[kind], i)
            if label == "tors":
                # the torsion of a rotating group: SHELXL lists the angle's shift as its value
                # (before the rows of the group's first atom: SHELXL lists the torsion of a rotating group ahead of them)
                rows.append(((5, i, _ATOM_ORDER["tors"]), "tors", atom, float(step[k]), sd[k], ratio(step[k], sd[k]), k))
            elif label in _GROUP_LABELS:
                # the rotations and the size of a rigid group, the size of a rotating group: the value is the shift as
                # for the torsion
                rows.append(((5, i, _ATOM_ORDER[label]), label, atom, float(step[k]), sd[k], ratio(step[k], sd[k]), k))
            elif label in ("x", "y", "z", "occ") or label.startswith("U"):
                su = sd[k]
                if kind in _STAR_AXES and scatterers[i].flags.use_u_aniso():
                    # the parameter is the u* element: the esd of the U_ij of the CIF is smaller by the
                    # two reciprocal cell lengths
                    a, b = _STAR_AXES[kind]
                    su /= reciprocal[a] * reciprocal[b]
                rows.append(((5, i, order[0]), "sof" if label == "occ" else _LABEL.get(kind, label), atom,
                             _atom_value(kind, scatterers[i], unit_cell), su, ratio(step[k], sd[k]), k))
            else:
                raise ValueError("a parameter named %r has no row in the table" % (label,))
    if linear is not None and matrix is None:
        # (BLOC: a parameter of the block that its atoms do not determine has no covariance, and SHELXL's mark of it)
        rows = [row if row[4] > 0 else (*row[:4], UNREFINED_FVAR_SU, 0.0, *row[6:]) for row in rows]
    # the free variables that no parameter carries
    carried = {int(atom) for label, atom in names if label == "FVAR"}
    fvar = list(r.model.free_variables or ())
    for number in range(2, len(fvar) + 1):
        if number not in carried:
            # (a free variable that the block of a cycle of BLOC does not determine has its value as it is now)
            value = free.get(number, fvar[number - 1]) if linear is not None and matrix is None else fvar[number - 1]
            rows.append(((1, number, 0), "FVAR", str(number), value, UNREFINED_FVAR_SU, 0.0, None, 0.0))
    # the torsion angles that nothing moves (AFIX 7, 8 on a parent without a bond), with the value 0
    for i, label in r.idle_torsion_rows():
        rows.append(((5, i, _ATOM_ORDER["tors"]), "tors", label, 0.0, UNREFINED_FVAR_SU, 0.0, None))
    # the overall scale factor
    osf_row, cross, var_scale = _osf(r, ls, covariance, step, matrix, scale, signs,
                                     list(keep) if linear is not None and matrix is None else None)
    rows.append(((0, 0, 0), "OSF", "", osf_row[0], osf_row[1], osf_row[2], None, osf_row[3]))
    rows.sort(key=lambda row: row[0])
    # the rows that carry the shift in the unit of the value (OSF, FVAR, BASF, EXTI, SWAT) have it as the eighth item
    parameters = tuple(ListedParameter(number, row[1], row[2], float(row[3]), float(row[4]), float(row[5]),
                                       float(row[7]) if len(row) > 7 else 0.0)
                       for number, row in enumerate(rows, 1))
    r._osf_listed = osf_row[0]
    rule = correlation_rule(more)
    correlation = None
    if rule is not None:
        number_of = {row[6]: number for number, row in enumerate(rows, 1) if row[6] is not None}
        correlation = _correlation(covariance, sd, cross, var_scale, number_of, parameters, rule)
    return parameters, correlation


def cgls_parameters(r, ls, step):
    """The rows of OSF, the free variables, BASF, EXTI and SWAT of a cycle that conjugate gradients solved (cg.py), with their
    values after the cycle and their shifts, which is what SHELXL's `Parameter shifts / values` lines list (no su: conjugate
    gradients give none).  The values are made as in `cycle_tables`."""
    names = r._parameter_names()
    step = np.asarray(step)
    free = r.free_variables()
    gradients = r.free_variable_gradients()
    rows = []       # (sort key, label, atom, value, change)
    for k, (label, atom) in enumerate(names):
        if label == "BASF":
            rows.append(((2, int(atom)), "BASF", atom, r.basf_fractions[int(atom) - 1].value, step[k]))
        elif label == "EXTI":
            rows.append(((3, 0), "EXTI", "", r.extinction.value, step[k]))
        elif label == "SWAT":
            rows.append(((4, int(atom)), "SWAT", atom, r.swat.values[int(atom) - 1], step[k]))
        elif label == "FVAR":
            number = int(atom)
            rows.append(((1, number), "FVAR", atom, free[number], gradients[number] @ step))
    carried = {int(atom) for label, atom in names if label == "FVAR"}
    fvar = list(r.model.free_variables or ())
    for number in range(2, len(fvar) + 1):
        if number not in carried:
            rows.append(((1, number), "FVAR", str(number), fvar[number - 1], 0.0))
    k_now = ls.scale_factor()
    before = _osf_before(r, k_now)
    cross = getattr(ls, "scale_cross", None)
    osf = before if cross is None else math.sqrt(max(k_now - float(cross[0] @ step) / cross[1], 0.0))
    rows.append(((0, 0), "OSF", "", osf, osf - before))
    rows.sort(key=lambda row: row[0])
    r._osf_listed = osf
    return tuple(ListedParameter(number, row[1], row[2], float(row[3]), 0.0, 0.0, float(row[4]))
                 for number, row in enumerate(rows, 1))


def _osf_before(r, k_now):
    """The OSF before the cycle: the one listed after the last one, or at the first cycle that of the input, which SHELXL
    estimates from the data when it is 1.0 (docs/findings/ls0-and-sigma0.md), and takes as the scale of the structure factors
    then."""
    before = r._osf_listed
    if before is None:
        from .shelx import policy
        free = r.model.free_variables
        osf_input = abs(free[0]) if free else 1.0
        before = math.sqrt(max(k_now, 0.0)) if policy.is_osf_one(osf_input) else osf_input
    return before


def _osf(r, ls, covariance, step, matrix, scale, signs, select=None):
    """((OSF after the cycle, its esd, its shift/esd), the covariance of the scale factor k with the
    parameters of the table or None, the variance of k or None).  `matrix` takes the reduced parameters of a
    linearly constrained least squares to the independent ones (None: they are the same), `scale` is the factor
    of the covariance matrix."""
    cross = getattr(ls, "scale_cross", None)
    k_now = ls.scale_factor()
    before = _osf_before(r, k_now)
    if cross is None:
        return (before, 0.0, 0.0, 0.0), None, None
    ka, yc2 = cross
    if matrix is not None:
        ka = matrix.T @ ka
    elif select is not None:
        ka = ka[select]
    ka = ka / signs
    k_new = k_now - float(ka @ step) / yc2
    projected = covariance.dot(ka)
    variance = scale / yc2 + float(ka @ projected) / yc2 ** 2
    osf = math.sqrt(max(k_new, 0.0))
    su = math.sqrt(max(variance, 0.0)) / (2 * osf) if osf > 0 else 0.0
    shift = (osf - before) / su if su > 0 else 0.0
    return (osf, su, shift, osf - before), -projected / yc2, variance


def _correlation(covariance, sd, cross, var_k, number_of, parameters, rule):
    """The largest correlation matrix elements: pairs with |r| above the rule's limit, in the order of the
    table (the largest |r| first; equal values in the order of the later parameter and then of the
    earlier one), at most the rule's most.  The later parameter (the larger number) is named first."""
    limit, most = rule
    n = len(sd)
    if isinstance(covariance, np.ndarray):
        covariance = _DenseCovariance(covariance)
    inverse = np.divide(1.0, sd, out=np.zeros(n), where=sd > 0)
    if limit >= 0.2:
        first, second, values = covariance.large(inverse, limit, False)
    else:
        first, second, values = covariance.large(inverse, limit - 1e-12, True)
    numbers = np.array([number_of.get(k, 0) for k in range(n)])
    high = np.maximum(numbers[first], numbers[second])
    low = np.minimum(numbers[first], numbers[second])
    if cross is not None and var_k and var_k > 0:
        scale = np.divide(1.0, sd * math.sqrt(var_k), out=np.zeros(n), where=sd > 0)
        osf = cross * scale
        selected = np.nonzero(np.abs(osf) > limit if limit >= 0.2 else np.abs(osf) >= limit - 1e-12)[0]
        values = np.concatenate([values, osf[selected]])
        high = np.concatenate([high, numbers[selected]])
        low = np.concatenate([low, np.ones(len(selected), dtype=int)])
    order = np.lexsort((low, high, -np.abs(values)))
    if most is not None:
        order = order[:most]
    names = {p.number: p.name for p in parameters}
    elements = tuple((float(values[j]), names[int(high[j])], names[int(low[j])]) for j in order)
    return Correlation(elements, limit)
