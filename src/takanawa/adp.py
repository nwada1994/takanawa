"""How shelxl keeps the displacement parameters of a refinement in bounds, and
how it reads their principal values (spec §8.7, docs/findings/npd.md).

After every least-squares cycle shelxl applies the shifts and then:
1. limits each U of a refined atom: an isotropic U to at most 2.0, each of the six
   Uij of an anisotropic atom to between -0.4 and 2.0 (the U of the .res, Ucif), except
   that a U11 of -0.5 or less is not raised;
2. raises the principal values (the eigenvalues of the Cartesian U) that are
   below -0.001 to -0.001, so an atom that went non-positive definite (NPD)
   comes out of the cycle with its smallest principal value at -0.001 (all three
   at -0.001, a sphere of U = -0.001, when all went negative).  An isotropic U is
   raised to -0.001 in the same way.

An anisotropic atom whose U the site symmetry restricts (on a rotation axis, a
mirror plane, ...) is treated differently: shelxl keeps the shifted U, with its
negative principal values, in the .res and the listing, and goes on shifting that
one.  What it calculates with is that U with the exponent of the Debye-Waller factor
cut off at 1 (the factor at most e): the same for the atoms of the input whose U is
not positive definite, and for a negative isotropic U of the input.  A U cannot express
that cut, which shelxl makes reflection by reflection. The safe U used by smtbx
has its principal values raised to calc_floor; dwcut.py subtracts that atom's
safe contribution and replaces it with the reflection-wise clipped contribution
and derivatives. The artificial raising no longer changes Fc. limit hands the
stored U back to the caller, who writes it out, starts the next cycle's shifts
from it and takes the Ueq of a riding U from it.

An atom is called NPD in the listing when its smallest principal value (or its
isotropic U) is below 0.  The atoms with a large, elongated U are counted as
'may be split' (a rule found by experiment: the largest principal value at least
0.2 and the second below 0.4 times the largest; an NPD atom is not).  The count is
in the warning line that spec §8.7 asks for; proposed split sites are calculated for
the listing. Nothing here is taken from the shelxl program, only from its output.
"""

from __future__ import annotations

import math

import numpy as np
from cctbx import adptbx

U_FLOOR = -0.001                # the lowest principal value (and isotropic U) kept after a cycle
EXPONENT_CAP = 1.0              # the Debye-Waller exponent -2 pi^2 h.U.h is cut off here in shelxl
U_MAX = 2.0                     # the highest U (diagonal, off-diagonal, isotropic)
U_COMPONENT_MIN = -0.4          # the lowest Uij; U11 is raised to it only from above -0.5 (U11_FREE_BELOW)
U11_FREE_BELOW = -0.5           # a U11 at or below this is left alone (shelxl takes a first U value in
                                # (-5, -0.5) for the code of a riding U, so it does not limit it)

NPD_TOLERANCE = 1e-9            # principal values below this count as not positive
ABOVE_MARGIN = 1e-6             # `raised` does without the eigenvalues where all are more than this above the floor
MINOR_MIN = 1e-12               # (all_above)
ORDINARY_U = 100.0              # a U (A^2) with a larger diagonal element is left to the eigenvalues (all_above)

SHELXL_ORDER = (0, 1, 2, 5, 4, 3)   # U11 U22 U33 U23 U13 U12 as places in u_star (11 22 33 12 13 23)

SPLIT_MIN_LARGEST = 0.2         # an atom may be split when its largest principal value
SPLIT_SECOND_OVER_LARGEST = 0.4     # is at least this and the second is below this fraction of it


def _symmetric(c):
    """The 3 x 3 matrix of a u_cart (11 22 33 12 13 23)."""
    return np.array([[c[0], c[3], c[4]], [c[3], c[1], c[5]], [c[4], c[5], c[2]]])


def _cart_matrix(unit_cell, u_star):
    return _symmetric(adptbx.u_star_as_u_cart(unit_cell, u_star))


def _star_from_cart(unit_cell, m):
    return adptbx.u_cart_as_u_star(
        unit_cell, (m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2]))


def all_above(c, bound):
    """Sylvester's criterion for the u_cart c (11 22 33 12 13 23): True only if every principal value of c is above
    `bound` (the three leading minors of c - bound I are positive).  A minor has to be larger than MINOR_MIN, far above
    the rounding of the products of a U of up to ORDINARY_U, so that True is never wrong; False says nothing."""
    if not max(c[0], c[1], c[2]) <= ORDINARY_U:
        return False
    a, b, d = c[0] - bound, c[1] - bound, c[2] - bound
    e, f, g = c[3], c[4], c[5]
    second = a * b - e * e
    third = a * (b * d - g * g) - e * (e * d - g * f) + f * (e * g - b * f)
    return 0.0 < a and MINOR_MIN < second and MINOR_MIN < third < math.inf


def principal_values(scatterer, unit_cell):
    """The principal values of the U of an atom, from the largest down: the eigenvalues of
    its Cartesian U, or (U, U, U) for an isotropic one."""
    if not scatterer.flags.use_u_aniso():
        u = scatterer.u_iso
        return (u, u, u)
    w = np.linalg.eigvalsh(_cart_matrix(unit_cell, scatterer.u_star))
    return tuple(w[::-1])


def calc_floor(d_min):
    """The principal value at which the Debye-Waller exponent reaches EXPONENT_CAP for
    reflections at d_min (Angstrom): 2 pi^2 |U| / d^2 = cap."""
    return -EXPONENT_CAP * d_min ** 2 / (2 * np.pi ** 2)


def raised(unit_cell, u_star, floor=U_FLOOR):
    """u_star with its principal values below `floor` raised to it, or None if there
    are none."""
    c = adptbx.u_star_as_u_cart(unit_cell, u_star)
    # nearly every atom is far above the floor: that is seen without the eigenvalues, which take ten times as long (every
    # atom, every cycle)
    if all_above(c, floor + ABOVE_MARGIN):
        return None
    w, v = np.linalg.eigh(_symmetric(c))
    if w[0] >= floor:
        return None
    return _star_from_cart(unit_cell, (v * np.maximum(w, floor)) @ v.T)


def masters(site_symmetry):
    """(A, master): the six u_star as A (6 x n) times the n independent parameters of the
    site symmetry, and which components of u_star stand for those parameters: shelxl takes
    the first of each group in the order U11 U22 U33 U23 U13 U12 (on a 3-fold axis of a
    hexagonal cell, with U22 = U11 and U12 = U11 / 2, U11 is the one it keeps, and a U11 of
    3.0 comes out as 2.0 and U12 as 1.0).  cctbx's own choice is the last one (U12)."""
    constraints = site_symmetry.adp_constraints()
    n = constraints.n_independent_params()
    a = np.array([list(constraints.all_params([1.0 if k == j else 0.0 for k in range(n)]))
                  for j in range(n)]).T
    master = []
    for i in SHELXL_ORDER:
        if np.linalg.matrix_rank(a[master + [i]]) > len(master):
            master.append(i)
    return a, master


def from_masters(site_symmetry, star):
    """u_star with the symmetry of the site put on it from the components that shelxl
    keeps (`masters`); the others are taken from them."""
    a, master = masters(site_symmetry)
    p = np.linalg.solve(a[master], np.asarray(star)[master])
    return tuple(float(v) for v in a @ p)


def is_restricted(site_symmetry):
    """The site symmetry leaves fewer than 6 independent Uij (a rotation axis or a
    mirror plane; a centre of inversion leaves 6)."""
    return (site_symmetry is not None and not site_symmetry.is_point_group_1()
            and site_symmetry.adp_constraints().n_independent_params() < 6)


def _bounded(k, value):
    """One Uij of u_cif (U11 U22 U33 U12 U13 U23, k = its place) in shelxl's bounds."""
    value = min(value, U_MAX)
    if k == 0 and value <= U11_FREE_BELOW + 1e-9:       # -0.5 itself is left alone too
        return value
    return max(value, U_COMPONENT_MIN)


def limit(scatterer, unit_cell, site_symmetry=None, before=None, held=None, calc=U_FLOOR, floor=U_FLOOR):
    """Apply the bounds to a refined atom after a cycle.  The scatterer is left with the
    U to calculate with.  Returns the U to store when it is not that one (see the
    module docstring), else None.  `calc` is the lowest principal value of the U that a
    restricted atom is calculated with (`calc_floor`).

    `before` is the u_star the cycle started from (the one calculated with; the u_iso of an
    isotropic atom) and `held` the stored one of the atom if it was not that (from an
    earlier call, or from the input), so that the shifts of the cycle are added to the
    stored U."""
    flags = scatterer.flags
    if flags.use_u_aniso():
        restricted = is_restricted(site_symmetry)
        star = tuple(scatterer.u_star)
        if held is not None:
            star = tuple(h + (c - b) for h, c, b in zip(held, star, before))
        u = list(adptbx.u_star_as_u_cif(unit_cell, star))           # 11 22 33 12 13 23
        clamped = [_bounded(k, value) for k, value in enumerate(u)]
        if clamped != u:
            star = adptbx.u_cif_as_u_star(unit_cell, tuple(clamped))
            if restricted:
                star = from_masters(site_symmetry, star)
        if not restricted:
            up = raised(unit_cell, star, floor)
            star = star if up is None else up
            # Keep the stored floor even when very high resolution requires a
            # higher calculation floor. Ordinary resolutions need no extra eigensolve.
            up = raised(unit_cell, star, calc) if calc > floor else None
            scatterer.u_star = star if up is None else up
            return None if up is None else tuple(star)
        up = raised(unit_cell, star, calc)
        scatterer.u_star = star if up is None else up
        return None if up is None else tuple(star)
    u = scatterer.u_iso
    if held is not None:
        # an isotropic U of the input below the floor: the shifts go on the stored U
        u = held + (u - before)
    u = min(max(u, floor), U_MAX)
    scatterer.u_iso = max(u, calc)
    return u if u < calc else None


def is_npd(values):
    """The smallest principal value is below 0.  A tensor that is exactly singular (a
    zero principal value, as at the bounds) counts as NPD, which it is: shelxl calls it
    so in 3 of the 4 such atoms seen, and the sign of a rounding error decides the rest."""
    return bool(values[-1] < NPD_TOLERANCE)


def may_be_split(values):
    """Whether shelxl counts the atom among those that 'may be split': not NPD, an elongated
    U (the largest principal value at least SPLIT_MIN_LARGEST, the second below
    SPLIT_SECOND_OVER_LARGEST times the largest)."""
    return bool(not is_npd(values) and values[0] >= SPLIT_MIN_LARGEST
                and values[1] < SPLIT_SECOND_OVER_LARGEST * values[0])


def split_positions(scatterer, unit_cell):
    """Two proposed fractional sites for a split anisotropic atom."""
    values, axes = np.linalg.eigh(_cart_matrix(unit_cell, scatterer.u_star))
    axis = axes[:, -1]
    largest = np.max(np.abs(axis))
    index = np.flatnonzero(np.abs(axis) >= largest - 1e-12)[-1]
    if axis[index] < 0:
        axis = -axis
    # Express the direction in the frame whose z axis follows c and whose
    # y axis lies in the b,c plane (the observed SHELXL split-site frame).
    b = np.asarray(unit_cell.orthogonalize((0, 1, 0)))
    c = np.asarray(unit_cell.orthogonalize((0, 0, 1)))
    z = c / np.linalg.norm(c)
    x = np.cross(b, z)
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    rotation = np.array((x, y, z))
    displacement = rotation @ axis * (0.5 * np.sqrt(values[-1] - values[-2]))
    delta = np.asarray(unit_cell.fractionalize(displacement))
    site = np.asarray(scatterer.site)
    # Numerical noise from orthogonalization must not print a negative zero
    # for a coordinate that is exactly zero by symmetry.
    first, second = site + delta, site - delta
    first[np.abs(first) < 1e-12] = 0.0
    second[np.abs(second) < 1e-12] = 0.0
    return tuple(first), tuple(second)


def principal_table(structure, labels):
    """The rows of the principal-values table: (label, values, may be split).  The
    anisotropic atoms, and the isotropic ones with a negative U (which are NPD), in the
    order of the structure."""
    unit_cell = structure.unit_cell()
    rows = []
    for scatterer, label in zip(structure.scatterers(), labels):
        if not scatterer.flags.use_u_aniso() and not scatterer.u_iso < 0.0:
            continue
        values = principal_values(scatterer, unit_cell)
        rows.append((label, values, may_be_split(values)))
    return rows
