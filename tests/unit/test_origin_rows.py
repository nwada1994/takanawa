"""The rows that fix the origin of a polar space group (step R-4, src/takanawa/origin.py; spec 8.1, I-9, I-22, I-37).

Each row is r_k = t_k N_kk with the strength T = sum t_k^2 N_kk, N the normal matrix of the data and restraints before
the damping, t the shift of the independent parameters that moves every atom by the polar direction.  Nothing here
needs shelxl or the deposited data: the structures are the made-up ones of tests/shelxl (probe.py, groups_synth.py)."""

import re
from types import SimpleNamespace

import numpy as np
import pytest
from scitbx.array_family import flex

from takanawa import job, origin, refine

from test_listing_diagnostics import polar_text

GROUPS = ["P1", "P21", "PC"]


@pytest.fixture(autouse=True)
def double_precision(monkeypatch):
    """What is checked here is the algebra of the double matrix (the null vector of the data to 1e-9); the float product of
    single.py has 1e-7."""
    monkeypatch.setenv("TAKANAWA_DOUBLE", "1")


def make(tmp_path, ins, hkl=None):
    import probe
    (tmp_path / "x.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "x.hkl").write_text(hkl if hkl is not None else probe.hkl_text(ins), encoding="latin-1")
    return job.refine_files(tmp_path / "x.ins").refinement


def synthetic(tmp_path, symbol, seed=1):
    """A refinement of a made-up structure in the space group `symbol` (an atom on a special position when the group
    has one; tests/shelxl/groups_synth.py)."""
    import fourier_synth
    import groups_synth
    cell, group, atoms = groups_synth.make(symbol, seed, special=True)
    ins = fourier_synth.ins_text(cell, group, atoms, False, ls=0).replace("FMAP 2\nPLAN 20\n", "")
    return make(tmp_path, ins, fourier_synth.hkl_text(ins, 0.9, seed))


def normal(r, with_rows):
    """The normal matrix of the data and the restraints of the structure as it is, with the origin rows or without."""
    saved = refine.Refinement.origin_rows_in_matrix
    if not with_rows:
        refine.Refinement.origin_rows_in_matrix = property(lambda self: False)
    try:
        r.scale = r.model.free_variables[0] ** 2
        r._setup()
        r._set_weighting()
        r.ls.build_up()
    finally:
        refine.Refinement.origin_rows_in_matrix = saved
    return r.ls.normal_matrix_packed_u().matrix_packed_u_as_symmetric().as_numpy_array().copy()


def full_shift(r, t):
    """The shifts of all the parameters that the shift t of the independent ones makes (J t)."""
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    return np.asarray((jt.transpose() * flex.double(t)).as_numpy_array())


def sites(r):
    """The first column of the three coordinates of each atom with a refined site, in the order of the full parameters."""
    pm = r.reparametrisation.structure.parameter_map()
    return [pm[i].site for i in range(r.reparametrisation.structure.scatterers().size()) if pm[i].site >= 0]


def prototype_rows(r, n0):
    """The rows of the prototype of step R-2: for each direction, r_k = v_c N_kk over the independent parameters that are
    the one parameter of a coordinate of an atom with the coefficient 1; the weight 1 / sum r_k t_k."""
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    dense = np.asarray(jt.as_dense_matrix().as_numpy_array()).reshape(jt.n_rows, jt.n_cols)
    coordinate = {}
    for site in sites(r):
        for c in range(3):
            nonzero = np.flatnonzero(np.abs(dense[:, site + c]) > 1e-12)
            if len(nonzero) == 1 and abs(dense[nonzero[0], site + c] - 1.0) < 1e-9:
                coordinate[(int(nonzero[0]), c)] = True
    rows = []
    for v in origin.directions(r.model.xray_structure.space_group()):
        row, t = np.zeros(len(n0)), np.zeros(len(n0))
        for (k, c) in coordinate:
            if v[c] != 0.0:
                row[k] += v[c] * n0[k, k]
                t[k] += v[c]
        rows.append((row, row @ t))
    return rows


@pytest.mark.parametrize("group, directions", [("P1", 3), ("P21", 1), ("PC", 2)])
@pytest.mark.parametrize("restrained", [False, True], ids=["no restraint", "DFIX"])
def test_with_plain_coordinates_the_rows_are_those_of_the_prototype(tmp_path, group, directions, restrained):
    ins = polar_text(cycles=0, group=group)
    if restrained:
        ins = ins.replace("HKLF 4", "DFIX 2.0 0.02 CO1 O1\nHKLF 4")
    r = make(tmp_path, ins)
    n0 = normal(r, False)
    n1 = normal(r, True)
    expected = sum(np.outer(row, row) / strength for row, strength in prototype_rows(r, n0))
    assert len(prototype_rows(r, n0)) == directions
    assert np.abs(n1 - n0 - expected).max() <= 1e-9 * np.abs(expected).max()


def test_p1_has_a_row_for_each_axis_with_the_weights_of_that_axis(tmp_path):
    r = make(tmp_path, polar_text(cycles=0, group="P1"))
    n0, n1 = normal(r, False), normal(r, True)
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    structure = r.reparametrisation.structure
    strengths = []
    added = np.zeros_like(n0)
    for axis, v in enumerate(origin.directions(structure.space_group())):
        assert v == tuple(1.0 if c == axis else 0.0 for c in range(3))
        t = origin.translation(structure, jt, v)
        row = t * np.diag(n0)
        assert np.abs(n0 @ t).max() <= 1e-9 * np.abs(row).max()       # t is the null vector of the data
        strengths.append(row @ t)
        added += np.outer(row, row) / strengths[-1]
    # the sum of N_kk along an axis is the strength; the axes differ, so the three rows are not one
    assert len(set(round(s, 6) for s in strengths)) == 3
    assert np.abs(n1 - n0 - added).max() <= 1e-9 * np.abs(added).max()
    assert np.linalg.matrix_rank(n1 - n0, tol=1e-9 * np.abs(added).max()) == 3
    assert np.linalg.eigvalsh(n0)[:3].max() <= 1e-9 * np.abs(n0).max()      # without the rows the matrix is singular
    assert np.linalg.eigvalsh(n1)[0] > 1e-6                                 # with them it is not


@pytest.mark.parametrize("symbol", ["P 1", "P 1 21 1", "P 1 c 1", "R 3 :R", "R 3 m :R", "P 3 m 1", "P 6 m m"])
def test_the_shift_of_the_whole_structure_is_the_null_vector_of_the_data(tmp_path, symbol):
    """The diagonal direction of R3 (1, 1, 1), and the atoms on special positions, whose independent parameters take
    a coordinate with the coefficient 1/2 or two coordinates together."""
    r = synthetic(tmp_path, symbol)
    n0, n1 = normal(r, False), normal(r, True)
    structure = r.reparametrisation.structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    directions = origin.directions(structure.space_group())
    assert directions
    added = np.zeros_like(n0)
    for v in directions:
        t = origin.translation(structure, jt, v)
        # every refined site moves by v, and nothing else moves
        target = np.zeros(jt.n_cols)
        for site in sites(r):
            target[site:site + 3] = v
        moved = full_shift(r, t)
        assert np.abs(moved - target).max() < 1e-9
        row = t * np.diag(n0)
        assert row @ t > 0
        assert np.abs(n0 @ t).max() <= 1e-9 * np.abs(row).max()
        # the row takes the singularity away: (N + r r^T / T) t = r
        one = np.outer(row, row) / (row @ t)
        assert np.abs((n0 + one) @ t - row).max() <= 1e-9 * np.abs(row).max()
        added += one
    assert np.abs(n1 - n0 - added).max() <= 1e-9 * np.abs(n0).max()
    assert np.linalg.eigvalsh(n0)[:len(directions)].max() <= 1e-9 * np.abs(n0).max()
    assert np.linalg.eigvalsh(n1)[0] > 1e-6


def test_the_independent_parameters_of_an_atom_on_the_diagonal_of_r3_move_together(tmp_path):
    r = synthetic(tmp_path, "R 3 :R")
    structure = r.reparametrisation.structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    (v,) = origin.directions(structure.space_group())
    assert v == (1.0, 1.0, 1.0)
    t = origin.translation(structure, jt, v)
    dense = np.asarray(jt.as_dense_matrix().as_numpy_array()).reshape(jt.n_rows, jt.n_cols)
    # an atom on the 3-fold axis has one independent parameter for its three coordinates (the row of the Jacobian is
    # (1, 1, 1)), and it shifts by 1, not 3
    axis = [k for k in range(jt.n_rows) if np.count_nonzero(dense[k]) == 3 and np.allclose(dense[k][dense[k] != 0], 1.0)]
    assert axis and all(abs(t[k] - 1.0) < 1e-9 for k in axis)


def test_the_independent_parameters_of_an_atom_on_a_mirror_take_the_polar_coordinate_only(tmp_path):
    r = synthetic(tmp_path, "P 3 m 1")
    structure = r.reparametrisation.structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    (v,) = origin.directions(structure.space_group())
    assert v == (0.0, 0.0, 1.0)
    t = origin.translation(structure, jt, v)
    dense = np.asarray(jt.as_dense_matrix().as_numpy_array()).reshape(jt.n_rows, jt.n_cols)
    # on the mirror x = y/2 (the site (u/2, u, z)): the parameter of u has the coefficients (1/2, 1, 0): it does not
    # move along z, the parameter of z (0, 0, 1) moves by 1
    in_plane = [k for k in range(jt.n_rows) if np.isclose(dense[k], 0.5).any() and np.isclose(dense[k], 1.0).any()]
    assert in_plane
    assert all(abs(t[k]) < 1e-9 for k in in_plane)


def rigid_ring(ins):
    import math
    ring = ["AFIX 66"]
    for i in range(6):
        angle = 2 * math.pi * i / 6
        ring.append("C%d 1 %.5f %.5f %.5f 11 0.04" % (i + 11, .70 + .07 * math.cos(angle), .75 + .06 * math.sin(angle),
                                                      .75 + .02 * math.cos(angle + 1)))
    ring.append("AFIX 0")
    return ins.replace("HKLF 4", "\n".join(ring) + "\nHKLF 4")


FORMS = {
    "AFIX 66 group": rigid_ring,
    "EXYZ pair": lambda ins: ins.replace("HKLF 4", "N2 3 0.62000 0.51000 0.21000 21.0 0.03\n"
                                         "O3 4 0.62000 0.51000 0.21000 -21.0 0.03\nEXYZ N2 O3\nHKLF 4"),
    "riding hydrogens": lambda ins: ins,
}


@pytest.mark.parametrize("form", list(FORMS))
def test_a_rigid_group_an_exyz_pair_and_riding_atoms_move_with_the_translation(tmp_path, form):
    """The AFIX 66 group moves by its origin (the rotation does not turn), the EXYZ pair by its one shared site, the
    riding hydrogens by the parent atom."""
    r = make(tmp_path, FORMS[form](polar_text(cycles=0, group="P21")))
    n0 = normal(r, False)
    structure = r.reparametrisation.structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    (v,) = origin.directions(structure.space_group())
    t = origin.translation(structure, jt, v)
    target = np.zeros(jt.n_cols)
    for site in sites(r):
        target[site:site + 3] = v
    assert np.abs(full_shift(r, t) - target).max() < 1e-9
    assert np.abs(n0 @ t).max() <= 1e-9 * np.abs(t * np.diag(n0)).max()
    names = {tuple(n): t[k] for k, n in enumerate(r._parameter_names())}
    if form == "AFIX 66 group":
        assert all(abs(t[k]) < 1e-9 for k, n in enumerate(r._parameter_names()) if n[0].startswith("rot"))
        assert abs(names[("y", "C11")] - 1.0) < 1e-9
    if form == "EXYZ pair":
        assert abs(names[("y", "N2")] - 1.0) < 1e-9
    if form == "riding hydrogens":
        assert abs(names[("tors", "H3A")]) < 1e-9


def test_without_a_cycle_the_rows_are_not_in_the_matrix_of_a_fixed_atom_and_are_with_cgls(tmp_path):
    """An atom with all three coordinates fixed holds the origin: no row (and the matrix is not singular); CGLS puts the
    rows in, as the matrix of the data alone is singular along the polar axis (they are not counted: test_origin_
    restraints.py)."""
    fixed = make(tmp_path, polar_text(cycles=0, group="P21", fixed_atom=True))
    assert np.abs(normal(fixed, True) - normal(fixed, False)).max() == 0.0
    assert np.linalg.eigvalsh(normal(fixed, True))[0] > 1e-6
    cgls = make(tmp_path, polar_text(cycles=2, group="P21", cgls=True))
    assert np.abs(normal(cgls, True) - normal(cgls, False)).max() > 1.0


class _Fake:
    """The part of a linear least-squares object that origin.OriginRows.add_to uses."""

    def __init__(self, diagonal):
        self.diagonal = np.asarray(diagonal, dtype=float)
        self.rows = []

    def normal_matrix_packed_u(self):
        return self

    def matrix_packed_u_diagonal(self):
        return flex.double(self.diagonal.tolist())

    def add_equation(self, right_hand_side, row, weight):
        self.rows.append((right_hand_side, np.asarray(row.as_numpy_array()), weight))


def test_a_direction_that_moves_no_refined_site_gets_no_row_and_a_row_without_strength_is_refused(tmp_path):
    r = make(tmp_path, polar_text(cycles=0, group="P21"))
    structure = r.reparametrisation.structure
    jt = r.reparametrisation.jacobian_transpose_matching_grad_fc()
    rows = origin.OriginRows(structure.space_group(), structure)
    n = jt.n_rows
    fake = _Fake(np.ones(n))
    rows.add_to(fake, jt, None)
    (right_hand_side, row, weight), = fake.rows
    t = origin.translation(structure, jt, (0.0, 1.0, 0.0))
    assert right_hand_side == 0 and np.allclose(row, t) and weight == pytest.approx(1.0 / (t @ t))
    # no refined site: no row (nothing moves, the matrix is not singular)
    unrefined = structure.deep_copy_scatterers()
    for scatterer in unrefined.scatterers():
        scatterer.flags.set_grad_site(False)
    fake = _Fake(np.ones(n))
    origin.OriginRows(structure.space_group(), unrefined).add_to(fake, jt, None)
    assert fake.rows == []
    # the sites move but the data and the restraints do not depend on any of them: not a matrix to make a row of
    with pytest.raises(ValueError, match="no strength"):
        rows.add_to(_Fake(np.zeros(n)), jt, None)


def test_the_directions_are_smtbxs_in_its_order():
    from cctbx import sgtbx
    for symbol, expected in (("P 1", ((1, 0, 0), (0, 1, 0), (0, 0, 1))), ("P 1 21 1", ((0, 1, 0),)),
                             ("P 1 c 1", ((1, 0, 0), (0, 0, 1))), ("R 3 :R", ((1, 1, 1),)), ("P 21 21 21", ()),
                             ("P 1 21/c 1", ())):
        assert origin.directions(sgtbx.space_group_info(symbol).group()) == tuple(
            tuple(float(c) for c in v) for v in expected)
        assert origin.OriginRows(sgtbx.space_group_info(symbol).group(), None).has_floating_directions() \
            is bool(expected)


# ---- the DAMP of the final covariance, with or without restraints -------------------------------------------------

def damped_ratio(r):
    """(the diagonal of the normal matrix of the final structure after `_build_covariance_of`) over (before it)."""
    r.scale = r.model.free_variables[0] ** 2
    r._setup()
    r._set_weighting()
    r.ls.build_up()
    before = np.asarray(r.ls.normal_matrix_packed_u().matrix_packed_u_diagonal(), dtype=float).copy()
    r._build_covariance_of(r.ls)
    after = np.asarray(r.ls.normal_matrix_packed_u().matrix_packed_u_diagonal(), dtype=float)
    return after / before, r.ls.covariance_damped


@pytest.mark.parametrize("damp", ["", "DAMP 0 15\n", "DAMP 5 15\n"], ids=["default", "DAMP 0", "DAMP 5"])
@pytest.mark.parametrize("restrained", [False, True], ids=["no restraint", "DFIX"])
@pytest.mark.parametrize("group", ["P21", None], ids=["polar", "P2(1)/c"])
def test_the_final_covariance_is_damped_with_or_without_restraints(tmp_path, group, restrained, damp):
    ins = polar_text(cycles=2, group=group) if group else __import__("probe").ins_text(ls_cycles=2)
    if damp:
        ins = ins.replace("WGHT ", damp + "WGHT ", 1)
    if restrained:
        ins = ins.replace("HKLF 4", "DFIX 2.0 0.02 CO1 O1\nHKLF 4")
    r = make(tmp_path, ins)
    ratio, flagged = damped_ratio(r)
    factor = 1 + r.damping / 1000
    assert r.damping == {"": 0.7, "DAMP 0 15\n": 0.0, "DAMP 5 15\n": 5.0}[damp]
    assert flagged is True
    assert ratio == pytest.approx(np.full(ratio.shape, factor), rel=1e-12)


def test_the_damping_reaches_the_final_covariance_of_a_coded_u_without_restraints(tmp_path):
    """With a U that a free variable gives (a linear constraint) the normal matrix is transformed to the reduced
    parameters, and the damping goes onto the diagonal of that: restraints or not."""
    ins = polar_text(cycles=2, group="P21").replace("FVAR 1.0 0.6", "FVAR 1.0 0.6 0.04")
    ins = re.sub(r"^(C1 1 .* 11\.0 )0\.035 ", r"\g<1>31.0 ", ins, flags=re.M)
    assert "31.0" in ins
    r = make(tmp_path, ins)
    assert r._linear_transform is not None and not r._restrained
    r.scale = r.model.free_variables[0] ** 2
    r._setup()
    r._set_weighting()
    r.ls.build_up()
    r._build_covariance_of(r.ls)
    assert r.ls.covariance_damped is True
    damped, _ = r._linear_normal(True)
    plain, _ = r._linear_normal(False)
    covariance = r._linear_covariance()
    expected = r._linear_transform.covariance(np.linalg.inv(damped)) / r.ls.sum_w_yo_sq()
    undamped = r._linear_transform.covariance(np.linalg.inv(plain)) / r.ls.sum_w_yo_sq()
    got = covariance.matrix_packed_u_as_symmetric().as_numpy_array()
    assert np.allclose(np.diag(got), np.diag(expected), rtol=1e-9)
    assert not np.allclose(np.diag(got), np.diag(undamped), rtol=1e-6)


class _Matrix:
    """A matrix in the two uses translation makes of smtbx's jacobian_transpose: `*` with a flex vector, and transpose()."""

    def __init__(self, m):
        self.m = np.asarray(m, dtype=float)
        self.n_rows, self.n_cols = self.m.shape

    def transpose(self):
        return _Matrix(self.m.T)

    def __mul__(self, vector):
        return flex.double((self.m @ vector.as_numpy_array()).tolist())


class _FakeStructure:
    """The part of the structure that translation reads: the first parameter of the three coordinates of each atom."""

    def __init__(self, sites):
        self.sites = sites

    def parameter_map(self):
        return [SimpleNamespace(site=s) for s in self.sites]

    def scatterers(self):
        return SimpleNamespace(size=lambda: len(self.sites))


def test_a_system_without_an_exact_solution_converges_to_its_least_squares_shift_and_a_loop_that_runs_out_is_refused(
        monkeypatch):
    """J t = V has no exact t here (the y of atom A is not moved by any independent parameter, and V asks for it).  The
    least-squares t = (1, 1) of the normal equations is found and not refused; with one iteration, short of the two CGLS
    needs, the loop runs out and the translation is refused (not verified)."""
    j = np.array([[1, 0], [0, 0], [1, 0], [0, 1], [0, 1], [0, 1]], dtype=float)
    structure = _FakeStructure([0, 3])
    jacobian_transpose = _Matrix(j.T)
    t = origin.translation(structure, jacobian_transpose, (1.0, 1.0, 1.0))
    assert np.allclose(t, [1.0, 1.0], rtol=0, atol=1e-12)
    monkeypatch.setattr(origin, "_MAX_ITERATIONS", 1)
    with pytest.raises(ValueError, match="direction \\(1, 1, 1\\): the translation did not converge in 1 iterations.*not verified"):
        origin.translation(structure, jacobian_transpose, (1.0, 1.0, 1.0))


def _reduced_normal(r, with_rows):
    """The normal matrix of the reduced parameters, with the origin rows or without them: after the linear transform when the
    structure has one (the rows are made in the independent parameters and transformed with the rest), else the matrix of
    the independent parameters."""
    matrix = normal(r, with_rows)
    if r._linear_transform is None:
        return matrix
    transformed, _ = r._linear_normal(False)
    return transformed


@pytest.mark.parametrize("old, new, linear", [
    ("CO1 5 0.10000 0.20000 0.30000", "CO1 5 10.10000 0.20000 0.30000", True),      # x fixed: _has_linear_site
    ("C1 1 0.10000 0.20000 0.12000", "C1 1 0.10000 21.0 0.12000", False),          # y linked to FVAR 2
], ids=["fixed-x", "fvar-y"])
def test_the_rows_act_on_the_polar_null_vector_of_the_data_with_or_without_a_linear_transform(tmp_path, old, new, linear):
    """A coordinate fixed in the input (10.1) makes the linear transform (`_has_linear_site`); a coordinate linked to a free
    variable does not.  With the transform the rows are made in the independent parameters and transformed with the rest.
    Either way the data alone have a null vector (the polar shift: the origin is not fixed), and the rows take the
    singularity away along it."""
    r = make(tmp_path, polar_text(cycles=0, group="P21").replace(old, new))
    assert (r._linear_transform is not None) is linear and r._has_linear_site is linear
    without = _reduced_normal(r, False)
    with_rows = _reduced_normal(r, True)
    values, vectors = np.linalg.eigh(without)
    null = vectors[:, 0]
    assert abs(null @ without @ null) <= 1e-12 * values[-1]          # the data alone do not see the polar shift
    assert null @ with_rows @ null > 1e-7 * values[-1]               # the row does
    difference = with_rows - without                                 # the row is r r^T / T in the reduced space
    assert np.linalg.norm(difference @ null) > 0.5 * np.linalg.norm(difference)
