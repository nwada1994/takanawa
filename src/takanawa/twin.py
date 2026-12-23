"""Construct HKLF 4 twin laws, and the indices that they make of the measured reflections."""

import numpy as np
from cctbx import sgtbx, xray

# the tolerance of the tests of the real indices of a twin component (an index that the matrix makes of an integer index is
# a sum of products of numbers with a few digits)
EPS = 1e-6


def nint(x, tolerance=0.0):
    """The nearest integer, ties away from zero (Fortran's NINT, which shelxl rounds the indices of a component with:
    docs/findings/twin.md, 0.4.0).  `tolerance`: a value within it below a tie is a tie."""
    x = np.asarray(x, dtype=float)
    return np.sign(x) * np.floor(np.abs(x) + 0.5 + tolerance)


def component_indices(hkl, law):
    """(the indices of the component that the matrix `law` (3 x 3, the rows as the TWIN instruction has them) makes of the
    reflections `hkl`, rounded; the same before the rounding): `law @ h`."""
    exact = np.asarray(hkl, dtype=float) @ np.asarray(law, dtype=float).T
    return nint(exact, EPS).astype(np.int64), exact


def component_d_min(unit_cell, group, fo_sq, law_rows):
    """The smallest d (Angstrom) of the indices that the matrices `law_rows` make of the reflections of `fo_sq` (rounded; the components
    that are systematic absences too, as every line is calculated for HKLF 5 data): with a matrix that does not keep the metric of the
    lattice it is smaller than the d of the measurements, and the floor of the Debye-Waller exponent is taken at it (`adp.calc_floor`)."""
    from .reflections import representatives
    base = representatives(np.array(list(fo_sq.indices()), dtype=np.int64).reshape(-1, 3), group, not fo_sq.anomalous_flag())
    g = unit_cell.reciprocal_metrical_matrix()
    metric = np.array([[g[0], g[3], g[4]], [g[3], g[1], g[5]], [g[4], g[5], g[2]]])
    largest = 0.0
    for law in law_rows:
        rounded, _ = component_indices(base, law)
        h = rounded.astype(float)
        largest = max(largest, float(np.max(np.einsum("ni,ij,nj->n", h, metric, h), initial=0.0)))
    return 1.0 / np.sqrt(largest) if largest > 0 else np.inf


def absent_real(group, indices):
    """A boolean array: the systematic absence of the space group `group` (the lattice centring, the screw axes and the glide
    planes) tested on the real indices `indices` (n x 3), as shelxl does with the index that a twin matrix makes before it is
    rounded: an index that no operation leaves alone is not absent, and one that an operation leaves alone is absent when its
    product with the operation's translation is not an integer.  For integers it is the ordinary systematic absence."""
    indices = np.asarray(indices, dtype=float).reshape(-1, 3)
    out = np.zeros(len(indices), dtype=bool)
    for op in group:
        rotation = np.array(op.r().as_double()).reshape(3, 3)
        translation = np.array(op.t().as_double())
        same = np.all(np.abs(indices @ rotation - indices) < EPS, axis=1)
        phase = indices @ translation
        out |= same & (np.abs(phase - np.rint(phase)) > EPS)
    return out


def written_indices(group, base, law_rows):
    """(written, lines): `written` (n x 3) is the index that shelxl writes each measurement under (the .fcf of LIST 4 and 6, the Fourier
    data, the table of the most disagreeable reflections): the measurement's own index `base` (the representative of its class: the
    largest (l, k, h)), or, where that is a systematic absence of the first component (centring, glide, screw: the measurement is kept
    for another component that is present), the index that the matrix of the first component that is present makes of it, as it is
    made (rounded, and not put in the class's representative); `lines` (n) is the number of components of the measurement that are
    present (the lines whose intensities the mixed one is the sum of).  docs/findings/twin.md, 0.4.0, `the index of a measurement
    whose first component is absent`."""
    base = np.asarray(base, dtype=np.int64).reshape(-1, 3)
    written = base.copy()
    own_absent = absent_real(group, base)
    todo = own_absent.copy()
    lines = (~own_absent).astype(np.int64)
    for law in law_rows:
        rounded, exact = component_indices(base, law)
        present = ~absent_real(group, exact)
        lines += present
        take = todo & present
        written[take] = rounded[take]
        todo &= ~take
    return written, lines


def uncertain_lines(group, hkl, law_rows):
    """The number of lines (a measurement and one of its components, the matrices being `law_rows`) whose component index shelxl
    makes in a way that is not verified: the matrix has numbers that are not integers, the index it makes is not an integer nor a
    tie (every number of it an integer or a half), and the systematic absences tested on the index before it is rounded and on the
    rounded one differ.  shelxl takes the component of such a line as absent in a way that depends on more than the index
    (docs/findings/twin.md, 0.4.0); ties (a number x.5 of the index) are verified: the index before it is rounded decides."""
    count = 0
    for law in law_rows:
        law = np.asarray(law)
        if np.array_equal(law, np.rint(law)):
            continue
        rounded, exact = component_indices(hkl, law)
        halves = np.abs(exact * 2 - np.rint(exact * 2)) < EPS
        differ = absent_real(group, exact) != absent_real(group, rounded)
        count += int(np.count_nonzero(differ & ~np.all(halves, axis=1)))
    return count


# a matrix whose numbers are all multiples of 1/16 makes the indices that it makes exactly, in single and in double precision: the tie of
# x.5 is exact and shelxl rounds it away from zero
EXACT_DENOMINATOR = 16
# the distance from x.5 within which the index that a matrix with other numbers makes may be rounded either way by shelxl (the last
# digit of its single precision decides: with the matrix `1 0 0 0 1 0 0.7 0.8 1`, 17 of the 166 lines whose index is a tie of decimal
# arithmetic were rounded towards zero and the rest away from it, and no order of the sums or the way of rounding in single precision gave
# those 17; docs/findings/twin.md, 0.4.0).  The greatest error of an index in single precision (numbers up to 2, four decimals) is 5e-6, 1.4e-5,
# 3.0e-5 and 4.8e-5 for indices up to 10, 30, 60 and 100.  A matrix of at most four decimals makes an index that is a multiple of 1e-4: exactly
# a half (a tie, found at 1e-5 in double precision) or at least 1e-4 from one, beyond the error of single precision, so that 1e-5 is safe
# (`0.1667`, whose index is 1e-4 from a half, is not stopped).  A matrix with a number of five decimals or more can make an index anywhere
# near a half, and the distance is 1e-4 for it, over the error up to the index 100.
TIE_DISTANCE = 1e-5
TIE_DISTANCE_LONG = 1e-4
DECIMAL_STEP = 1e-4


def tie_distance(law):
    """The distance from x.5 within which an index of the matrix `law` is named a tie: TIE_DISTANCE where every number of it has four
    decimals at most (a multiple of DECIMAL_STEP), TIE_DISTANCE_LONG where one has more."""
    law = np.asarray(law, dtype=float)
    steps = law / DECIMAL_STEP
    return TIE_DISTANCE if np.all(np.abs(steps - np.rint(steps)) < 1e-6) else TIE_DISTANCE_LONG


def noisy_ties(hkl, law_rows):
    """The number of lines (a measurement and one of its components, the matrices being `law_rows`) with an index that is within
    `tie_distance` of a half, for a matrix with numbers that are not integers nor multiples of 1/16: shelxl rounds such an index up or
    down by what the last digit of its single precision is, which was not found; where the numbers are multiples of 1/16 the tie is
    exact and rounded away from zero (verified)."""
    count = 0
    for law in law_rows:
        law = np.asarray(law, dtype=float)
        if np.all(np.abs(law * EXACT_DENOMINATOR - np.rint(law * EXACT_DENOMINATOR)) < 1e-9):
            continue
        _, exact = component_indices(hkl, law)
        near = np.abs(np.abs(exact - np.floor(exact)) - 0.5) < tie_distance(law)
        count += int(np.count_nonzero(np.any(near, axis=1)))
    return count


def needs_kernel(unit_cell, group, law_rows):
    """The reason why the components of this twin need takanawa's C++ kernel (None where cctbx's own route gives shelxl's
    numbers: matrices of integers that keep the metric of the lattice and a lattice with no centring).  cctbx's route takes the
    form factors of the component's own index and has the factor of the centring translations whatever the index; the kernel has
    shelxl's rules (docs/findings/twin.md, 0.4.0)."""
    laws = [np.asarray(law) for law in law_rows]
    if any(not np.array_equal(law, np.rint(law)) for law in laws):
        return "a matrix with numbers that are not integers"
    if group.n_ltr() > 1:
        return "a lattice with a centring"
    if not keeps_metric(unit_cell, laws):
        return "a matrix that does not keep the metric of the lattice"
    if not keeps_point_group(group, laws):
        return "a matrix that does not keep the point group"
    return None


def keeps_point_group(group, laws):
    """Whether every matrix of `laws` (integers, the components' laws) takes the point group of `group` to itself (L P L^-1 is one of
    its operations for each of them: the normaliser).  The intensity of the component of a measurement is then the same whichever
    equivalent index of the measurement the matrix is given, as smtbx's own route has it (it gives the matrix the index it keeps the
    class by, SHELXL the largest (l, k, h) of the class); otherwise the two differ."""
    operations = {tuple(np.rint(m).astype(np.int64).flat) for m in point_group(group)}
    for law in laws:
        law = np.asarray(law, dtype=float)
        determinant = round(np.linalg.det(law))
        if determinant == 0:
            return False
        inverse = np.rint(np.linalg.inv(law)).astype(np.int64)
        law = np.rint(law).astype(np.int64)
        if any(tuple((law @ np.rint(m).astype(np.int64) @ inverse).flat) not in operations for m in point_group(group)):
            return False
    return True


def d_star_sq(unit_cell, hkl):
    """1/d^2 of the integer indices (n x 3), as a numpy array."""
    m = unit_cell.reciprocal_metrical_matrix()
    g = np.array([[m[0], m[3], m[4]], [m[3], m[1], m[5]], [m[4], m[5], m[2]]])
    hkl = np.asarray(hkl, dtype=float).reshape(-1, 3)
    return np.einsum("ni,ij,nj->n", hkl, g, hkl)


def point_group(group):
    """The matrices P (h -> P h) of the point-group operations of a space group (the inversion included where the group has
    one); two indices that one of them takes to each other have the same intensity."""
    matrices = [np.array(op.r().num(), dtype=float).reshape(3, 3).T / op.r().den() for op in group.smx()]
    if group.is_centric():
        matrices += [-m for m in matrices]
    return matrices


def acts_as_integers(hkl, law):
    """Whether the matrix `law` makes of every index of `hkl` (n x 3 integers) the index that the nearest matrix of integers makes (a
    `1.0001` is a 1 for the indices of the data)."""
    law = np.asarray(law, dtype=float)
    return bool(np.array_equal(component_indices(hkl, law)[0], component_indices(hkl, np.rint(law))[0]))


def equivalent_components(group, matrix, n, hkl=None):
    """(i, j), 1 <= i < j, of two components whose intensities are the same for every reflection (the law of one is the law of
    the other times an operation of the point group, so BASF cannot tell them apart), or None.  `hkl` (n x 3, the indices of the
    data): a matrix whose numbers are not integers but makes the indices that integers make of them is one of integers."""
    laws = [np.eye(3)] + [np.asarray(law, dtype=float) for law in law_rows(matrix, n)]
    if hkl is not None:
        laws = [np.rint(law) if acts_as_integers(hkl, law) else law for law in laws]
    operations = point_group(group)
    for j in range(len(laws)):
        for i in range(j):
            if any(np.allclose(laws[i], p @ laws[j], atol=1e-6) for p in operations):
                return i + 1, j + 1
    return None


def keeps_metric(unit_cell, laws, tolerance=1e-9):
    """Whether every matrix of `laws` (the components' laws, the first included) keeps the metric of the lattice, so that an
    index and the index that the matrix makes of it have the same d* (the form factors and the Debye-Waller factor of a
    component, which shelxl takes at the measured index, are then those of the component's own index)."""
    m = unit_cell.reciprocal_metrical_matrix()
    g = np.array([[m[0], m[3], m[4]], [m[3], m[1], m[5]], [m[4], m[5], m[2]]])
    scale = np.abs(g).max()
    return all(np.abs(np.asarray(law).T @ g @ np.asarray(law) - g).max() <= tolerance * scale for law in laws)


def law_rows(matrix, n):
    """The matrices of the components after the first, as the TWIN instruction has them (rows; the index of the component is
    `law @ h`): for n > 0 the powers of the matrix, for a negative n the first |n|/2 powers and the same with the sign changed.
    A matrix with numbers that is not integers is used once only (n = 2, -2, -4)."""
    matrix = np.asarray(matrix, dtype=float).reshape(3, 3)
    integral = bool(np.array_equal(matrix, np.rint(matrix)))
    if integral:
        matrix = matrix.astype(np.int64)
    ordinary = n if n > 0 else abs(n) // 2
    if not integral and ordinary > 2:
        raise ValueError("a power of a twin matrix with numbers that are not integers")
    powers = [np.eye(3, dtype=np.int64)]
    for _ in range(1, ordinary):
        powers.append(powers[-1] @ matrix)
    return (powers if n > 0 else powers + [-p for p in powers])[1:]


def components_of(matrix, n, fractions=None):
    """The `xray.twin_component`s of a twin whose matrix may have numbers that are not integers: the laws of cctbx's components
    are those of `integer_components` where the matrix is integer, and the identity where it is not (the indices of the components
    are then made by `law_rows` and `component_indices`, in the rows of the kernel, and cctbx's own route, which would use the
    identity, is not used)."""
    matrix = np.asarray(matrix, dtype=float)
    if matrix.size == 9 and np.array_equal(matrix, np.rint(matrix)):
        return integer_components(matrix, n, fractions)
    count = abs(n)
    refined = fractions is not None
    if fractions is None:
        fractions = [1 / count] * (count - 1)
    if len(fractions) != count - 1:
        raise ValueError("wrong number of twin fractions")
    return tuple(xray.twin_component(sgtbx.rot_mx((1, 0, 0, 0, 1, 0, 0, 0, 1)), float(f), refined) for f in fractions)


def integer_components(matrix, n, fractions=None):
    """Return components in SHELXL order, with reciprocal-index laws transposed for cctbx.

    A negative n includes the Friedel opposites after the ordinary components;
    its absolute value is the total number of components. The first component
    is implicit in cctbx and therefore omitted from the result.
    """
    matrix = np.asarray(matrix)
    if matrix.size != 9 or not np.all(np.isfinite(matrix)) or not np.all(matrix == np.rint(matrix)):
        raise ValueError("integer 3 by 3 twin matrix required")
    matrix = matrix.astype(np.int64).reshape(3, 3)
    if not isinstance(n, int) or abs(n) < 2 or (n < 0 and n % 2):
        raise ValueError("invalid twin component count")
    count = abs(n)
    refined = fractions is not None
    if fractions is None:
        fractions = [1 / count] * (count - 1)
    if len(fractions) != count - 1:
        raise ValueError("wrong number of twin fractions")
    ordinary = count if n > 0 else count // 2
    powers = [np.eye(3, dtype=np.int64)]
    for _ in range(1, ordinary):
        powers.append(powers[-1] @ matrix)
    laws = powers if n > 0 else powers + [-power for power in powers]
    return tuple(xray.twin_component(sgtbx.rot_mx(tuple(int(v) for v in law.T.flat)),
                                     float(fraction), refined)
                 for law, fraction in zip(laws[1:], fractions))
