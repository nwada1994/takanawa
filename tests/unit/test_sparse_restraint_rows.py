"""The rows of the restraints, made in arrays and kept sparse (restraints.py, sparse_rows.py), against the rows made one at a
time as dense arrays (restraint_dense_reference.py): the residuals, weights, derivatives and display rows of every kind of
restraint, and the matrix and right-hand side that they add to the normal equations, to 1e-12 of the largest value.  The
inputs are the micro structure of test_distance_restraints.py with its cell changed, with atoms on a special position,
isotropic, with symmetry equivalents, with free variables as targets, and the deposits of tests/data/cod that have restraints
(they have riding hydrogen atoms, and symmetry)."""
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx.array_family import flex

import restraint_dense_reference as reference
from takanawa import native_rows, restraints, sparse_rows
from test_distance_restraints import probe, refinement

ALL_KINDS = [
    'DFIX 1.5 .02 C1 C2 C2 C3', 'DANG 2.5 .04 C1 C3', 'DFIX -3.0 .02 C1 C4', 'SADI .02 C1 C2 C2 C3 C3 C4',
    'SIMU .01 .02 4 C1 > C6', 'ISOR .01 .02 C1 C2', 'DELU .01 .01 C1 > C4', 'RIGU .004 .004 C1 > C4',
    'FLAT .1 C1 C2 C3 C4 C5', 'CHIV .1 .02 C3']
TRICLINIC = ('90 90 90', '83 97 106')
FIELDS = (('native_rows', 'evaluate_distances'), ('chiv_rows', 'evaluate_chiv'), ('flat_rows', 'evaluate_flat'),
          ('delu_rows', 'evaluate_delu'), ('rigu_rows', 'evaluate_rigu'), ('similar_adp_rows', 'evaluate_similar_adp'),
          ('sadi_rows', 'evaluate_equivalent_distances'))
DELTA_ROUNDING = 1e-14
KEEP = ('kind', 'atoms', 'record', 'group', 'pair_indices', 'zero_target', 'variables', 'flat_index', 'display_group')
FLOATS = ('target', 'value', 'sigma')


def micro(angles='90 90 90', special=False, isotropic=(), fvar=None):
    text = probe.micro().replace('90 90 90', angles, 1)
    if special:
        # C2 on a two-fold axis along y, the neighbours of C3 round it (as test_chiv_rows.py)
        text = text.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        coordinates = {'C2': (0, .1333333, 0), 'C3': (.1, .1333333, 0), 'C4': (.1, .23, 0), 'C5': (.1, .1333333, .09)}

        def shift(match):
            fields = match.group().split()
            if fields[0] in coordinates:
                fields[2:5] = map(str, coordinates[fields[0]])
            return ' '.join(fields)
        text = re.sub(r'^C\d+ 1 [^\n]+', shift, text, flags=re.M)
    for name in isotropic:
        text = re.sub(r'(?m)^(%s 1 \S+ \S+ \S+ 11) .*=\n.*$' % name, r'\1 0.04', text)
    if fvar:
        text = text.replace('FVAR .8', 'FVAR ' + fvar)
    return text


def agree(new, old, what):
    """`new` (sparse_rows.Rows) and `old` (DenseRows): the same rows to 1e-12 of the largest value; a `delta` is the
    difference of two numbers of the size of 1, so the rounding of those (the libm of Windows differs) is allowed too."""
    assert new.reported_count == old.reported_count, what
    for field in ('delta', 'weights', 'reporting_weights'):
        a, b = np.asarray(getattr(new, field)), np.asarray(getattr(old, field))
        assert a.shape == b.shape
        rounding = DELTA_ROUNDING if field == 'delta' else 0
        assert np.max(np.abs(a - b), initial=0) <= 1e-12 * max(np.max(np.abs(b), initial=0), 1e-300) + rounding, (what, field)
    design = old.design
    assert new.design.shape == design.shape
    assert np.max(np.abs(new.design - design), initial=0) <= 1e-12 * max(np.max(np.abs(design), initial=0), 1e-300), what
    assert len(new.display_rows) == len(old.display_rows), what
    for a, b in zip(new.display_rows, old.display_rows):
        for field in KEEP:
            assert getattr(a, field) == getattr(b, field), (what, field)
        for field in FLOATS:
            assert getattr(a, field) == pytest.approx(getattr(b, field), rel=1e-12, abs=1e-14), (what, field)
        assert a.flat_values == pytest.approx(b.flat_values, rel=1e-12, abs=1e-14), what


def agree_in_the_normal_equations(new, old, factor, what):
    """What the rows add to the matrix and to the right-hand side: the old rows' product, as dense arrays.  The rounding that `agree`
    allows a delta is in the right-hand side times the weight and the derivative (with a sigma of 0.02 the weight is 2500, and the deltas of
    a refined structure are small, so that it may be more than 1e-12 of the largest value)."""
    n = new.n_columns
    packed, rhs = flex.double(n * (n + 1) // 2), flex.double(n)
    new.add_to(packed, rhs, factor)
    matrix, vector = old.matrix_and_right_hand_side(factor)
    got = np.triu(packed.matrix_packed_u_as_symmetric().as_numpy_array())
    assert np.max(np.abs(got - np.triu(matrix)), initial=0) <= 1e-12 * max(np.max(np.abs(matrix), initial=0), 1e-300), what
    rounding = DELTA_ROUNDING * factor * (np.abs(old.design).T @ old.weights)
    assert np.all(np.abs(rhs.as_numpy_array() - vector) <= 1e-12 * max(np.max(np.abs(vector), initial=0), 1e-300) + rounding), what


def compare_all(r, factor=.37):
    """Every kind of restraint of the refinement `r` (its `ls` has been built up), as the old code made it; returns the number of
    rows compared."""
    ls, xs, rp = r.ls, r.model.xray_structure, r.reparametrisation
    variables, gradients = ls.variable_values(), ls.variable_gradients()
    total = 0
    pairs = []
    for field, function in FIELDS:
        compiled = getattr(ls, {'native_rows': 'distance_restraints', 'chiv_rows': 'chiv_restraints', 'flat_rows': 'flat_restraints',
                                'delu_rows': 'delu_restraints', 'rigu_rows': 'rigu_restraints',
                                'similar_adp_rows': 'similar_adp_restraints', 'sadi_rows': 'sadi_restraints'}[field])
        extra = (variables, gradients) if function in ('evaluate_distances', 'evaluate_chiv') else ()
        pairs.append((field, getattr(ls, field), getattr(reference, function)(compiled, xs, rp, *extra)))
    pairs.append(('sump_rows', ls.sump_rows, reference.evaluate_sump(ls.sump_restraints, variables, gradients, rp.n_independents)))
    for field, new, old in pairs:
        agree(new, old, field)
        agree_in_the_normal_equations(new, old, factor, field)
        total += new.reported_count
    return total


@pytest.fixture(params=['kernel', 'numpy'])
def route(request, monkeypatch):
    """The products of the rows by the C++ kernel, and by numpy where the kernel is not built."""
    if request.param == 'numpy':
        monkeypatch.setattr(sparse_rows, '_library', lambda: None)
    elif native_rows.LIB is None or getattr(native_rows.LIB, 'tk_restraint_pairs', None) is None:
        pytest.skip('the C++ kernel is not built')
    return request.param


@pytest.mark.parametrize('angles', TRICLINIC)
def test_every_kind_on_the_micro_structure(angles, route):
    r = refinement('\n'.join(ALL_KINDS), micro(angles))
    assert compare_all(r) > 40
    for field, _ in FIELDS:
        assert getattr(r.ls, field).reported_count


@pytest.mark.parametrize('angles', TRICLINIC)
@pytest.mark.parametrize('isotropic', [('C1',), ('C2',), ('C1', 'C2', 'C3', 'C4', 'C5', 'C6')])
def test_isotropic_atoms_in_simu_and_isor(angles, isotropic, route):
    r = refinement('SIMU .01 .02 4 C1 > C6\nISOR .01 .02 C1 > C6\nDELU .01 .01 C1 > C4\nDFIX 1.5 .02 C1 C2', micro(angles, isotropic=isotropic))
    assert compare_all(r) > 5


def test_symmetry_equivalents_and_a_distance_to_an_image_of_the_atom(route):
    text = micro('83 97 106')
    r = refinement('EQIV $1 -x,-y,-z\nEQIV $2 x+1,y,z\nDFIX 1.6 .02 C1 C1_$1\nDFIX 1.7 .02 C1 C2_$2\nDANG 2.7 .02 C3 C2_$1\n'
                   'SADI .02 C1 C2_$2 C3 C4', text)
    assert compare_all(r) == 4
    assert any(ref.operation != 'x,y,z' for item in r.model.distance_restraints for ref in item.atoms)


def test_atoms_on_a_special_position(route):
    r = refinement('SIMU .01 .02 4 C1 > C6\nDELU .01 .01 C1 C2\nDFIX 1.4 .02 C1 C2\nCHIV .1 .02 C3\nFLAT .1 C2 C3 C4 C5', micro(special=True))
    assert compare_all(r) > 5


def test_free_variables_as_targets(route):
    text = micro(fvar='.8 .7')
    r = refinement('DFIX 21.5 .02 C1 C2\nDANG -21.5 .03 C1 C3\nCHIV 21.5 .02 C3\nDFIX 1.5 .02 C2 C3\nSIMU .01 .02 4 C1 > C4', text)
    assert r.target_scalars
    assert compare_all(r) == 4 + 6 * 6
    # the check of the FVARs that the rows determine looks at their derivatives, also in a build that makes no normal equations
    r.ls.build_up(objective_only=True)
    assert r.ls.native_rows.indptr is not None and r.ls.chiv_rows.indptr is not None and r.ls.similar_adp_rows.indptr is None


def test_sump_rows(route):
    text = micro(fvar='.8 .6 .3').replace('11 0.025000', '21 0.025000', 1)
    r = refinement('SUMP -.2 .05 -2 2 1 3\nSUMP .3 .05 1 3\nDFIX 1.5 .02 C1 C2', text)
    assert compare_all(r) == 3


def test_the_products_are_added_in_the_order_of_the_rows(route):
    """The same bits however often the products are made (the rows use no thread, so nothing depends on -t)."""
    r = refinement('\n'.join(ALL_KINDS), micro('83 97 106'))
    rows = r.ls.rigu_rows
    n = rows.n_columns
    results = []
    for _ in range(2):
        packed, rhs = flex.double(n * (n + 1) // 2), flex.double(n)
        rows.add_to(packed, rhs, .5)
        results.append((packed.as_numpy_array(), rhs.as_numpy_array()))
    assert np.array_equal(results[0][0], results[1][0]) and np.array_equal(results[0][1], results[1][1])


def test_a_build_without_derivatives_has_the_same_values_and_no_entries():
    r = refinement('\n'.join(ALL_KINDS), micro('83 97 106'))
    xs, rp = r.model.xray_structure, r.reparametrisation
    context = restraints.Context(xs, rp)
    for field, function in FIELDS:
        full = getattr(r.ls, field)
        compiled = getattr(r.ls, {'native_rows': 'distance_restraints', 'chiv_rows': 'chiv_restraints', 'flat_rows': 'flat_restraints',
                                  'delu_rows': 'delu_restraints', 'rigu_rows': 'rigu_restraints',
                                  'similar_adp_rows': 'similar_adp_restraints', 'sadi_rows': 'sadi_restraints'}[field])
        extra = ({}, {}, False, context) if function in ('evaluate_distances', 'evaluate_chiv') else (False, context)
        values_only = getattr(restraints, function)(compiled, xs, rp, *extra)
        assert values_only.indptr is None
        assert np.array_equal(values_only.delta, full.delta) and np.array_equal(values_only.weights, full.weights)
        assert values_only.sum_z2 == full.sum_z2 and values_only.reported_count == full.reported_count
        assert [d.value for d in values_only.display_rows] == [d.value for d in full.display_rows]
        with pytest.raises(RuntimeError, match='without their derivatives'):
            values_only.design


def test_sparse_rows_do_not_make_a_dense_array(monkeypatch):
    """The refinement never asks for the dense form; `design` is for the tests."""
    def refuse(self):
        raise AssertionError('the dense rows were made')
    monkeypatch.setattr(sparse_rows.Rows, 'design', property(refuse))
    r = refinement('\n'.join(ALL_KINDS), micro('83 97 106'))
    r.ls.build_up()
    assert r.ls.rigu_rows.indptr is not None
    r.ls.build_up(objective_only=True)
    assert r.n_restraints > 40
    # a build that is not made into the normal equations makes the values only (the FVARs that rows determine would need the
    # derivatives of the distance, CHIV and SUMP rows, `target_scalars`)
    assert r.ls.rigu_rows.indptr is None and r.ls.native_rows.indptr is None and not r.ls.target_scalars


def test_a_row_that_names_a_column_twice_adds_its_entries_before_squaring_them(route):
    """A distance between two images of one atom has the columns of that atom twice: the matrix gets the products of every pair of
    entries, which add up to the square of their sum."""
    rows = sparse_rows.Rows(np.array([1.]), np.array([3.]), np.array([3.]), 3, np.array([0, 4]), np.array([0, 1, 0, 1]),
                            np.array([.5, 1., .5, 1.]))
    assert np.array_equal(rows.design, [[1., 2., 0.]])
    assert np.array_equal(rows.columns([1, 2]), [[2., 0.]])
    packed, rhs = flex.double(6), flex.double(3)
    rows.add_to(packed, rhs, 2.)
    assert packed.matrix_packed_u_as_symmetric().as_numpy_array() == pytest.approx(
        2 * 3 * np.outer([1., 2., 0.], [1., 2., 0.]), abs=1e-14)
    assert rhs.as_numpy_array() == pytest.approx(2 * 3 * 1 * np.array([1., 2., 0.]), abs=1e-14)


# --- the deposits of tests/data/cod with restraints ---------------------------------------------------------------------

COD = Path(__file__).parents[1] / 'data' / 'cod'
sys.path.insert(0, str(Path(__file__).parents[1] / 'shelxl'))
RESTRAINT_WORDS = re.compile(r'^(DFIX|DANG|SADI|SAME|SIMU|ISOR|DELU|RIGU|FLAT|CHIV) ', re.M)


def deposits_with_restraints():
    found = []
    for path in sorted(COD.rglob('*.cif')) if COD.exists() else ():
        if path.parent.name not in ('hklf5', 'twin', 'abin') and RESTRAINT_WORDS.search(path.read_text(errors='replace')):
            found.append(path)
    return found


@pytest.mark.parametrize('path', deposits_with_restraints(), ids=lambda p: p.stem)
def test_deposits_with_restraints(path, route):
    from takanawa import reflections
    from takanawa.dev import cifref, shelxl
    from takanawa.refine import Refinement
    from takanawa.shelx import build, insfile
    deposit = cifref.read_deposit(path)
    text = shelxl.edited(deposit.res_text, drop={'ACTA', 'EXTI', 'TWIN', 'BASF'})
    try:
        model = build.build(text, disp_defaults=deposit.reference.dispersion)
        raw = reflections.read_hklf4(deposit.hkl_text, build.crystal_symmetry(model.ins))
        fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
        r = Refinement(model, fo, riding_u='shelxl', weighting_b='smtbx', may_parallelise=False)
    except (insfile.ShelxError, NotImplementedError, ValueError, RuntimeError) as error:
        pytest.skip('takanawa does not take this deposit: %s' % error)       # (a restraint that is not verified)
    r.ls.build_up()
    assert compare_all(r) > 0
