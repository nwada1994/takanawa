"""The rules of shelxl for the components of a general twin (docs/findings/twin.md, 0.4.0): the index that a matrix makes (the nearest
integer, ties away from zero), the systematic absence tested on the index before it is rounded, the representative that the matrix acts
on, the form factors of the measured index, and what is named.  The comparisons with shelxl are in tests/shelxl/test_general_twin.py."""
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import sgtbx, uctbx
from cctbx.array_family import flex

from takanawa import fourier_data, native_rows, reflections, twin
from takanawa.shelx import build

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
import twin_inputs as ti        # noqa: E402


def group(symbol):
    return sgtbx.space_group_info(symbol).group()


def test_nint_rounds_ties_away_from_zero():
    assert twin.nint([0.5, 1.5, 2.5, -0.5, -1.5, -2.5, 0.49, -0.49, 1.2, -1.8]).tolist() == [1, 2, 3, -1, -2, -3, 0, 0, 1, -2]


def test_component_indices_are_the_nearest_integers_of_the_product():
    rounded, exact = twin.component_indices([[3, 0, 1], [-3, 2, 0]], [[1, 0, 0], [0, 1, 0], [0.5, 0, -1]])
    assert exact.tolist() == [[3, 0, 0.5], [-3, 2, -1.5]]
    assert rounded.tolist() == [[3, 0, 1], [-3, 2, -2]]
    # an integer matrix is the matrix times the index
    rounded, _ = twin.component_indices([[1, 2, 3]], [[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    assert rounded.tolist() == [[2, 1, -3]]


@pytest.mark.parametrize('symbol, index, absent', [
    ('P 1 21/c 1', (1, 0, 1), True),          # the c glide: h0l with l odd
    ('P 1 21/c 1', (1, 0, 2), False),
    ('P 1 21/c 1', (1, 0, 1.5), True),        # an index between: not an integer, so the glide extinguishes it
    ('P 1 21/c 1', (1, 0, 2.2), True),
    ('P 1 21/c 1', (1, 1, 1.5), False),       # off the plane of the glide, nothing does
    ('P 1 21/c 1', (0, 1, 0), True),          # the screw axis: 0k0 with k odd
    ('C 1 2/c 1', (1, 1, 1), False),
    ('C 1 2/c 1', (1, 0, 1), True),           # the centring: h + k odd
    ('C 1 2/c 1', (1.5, 0.5, 2), False),      # h + k = 2
    ('C 1 2/c 1', (1.5, 0, 2), True),
    ('R 3 :H', (1, 0, 1), False),             # -h + k + l = 0 (3)
    ('R 3 :H', (1, 0, 2), True),
    ('P 21 21 21', (1, 0, 0), True),
    ('P 21 21 21', (2, 0, 0), False),
    ('P -1', (1.5, 0.3, 2.7), False),
])
def test_absence_is_tested_on_the_index_before_it_is_rounded(symbol, index, absent):
    assert twin.absent_real(group(symbol), [index]).tolist() == [absent]


@pytest.mark.parametrize('symbol', ['P -1', 'P 1 21/c 1', 'C 1 2/c 1', 'P 21 21 21', 'P 4', 'P 3', 'R 3 :H', 'R -3 :H', 'P 63/m m c'])
def test_absence_of_an_integer_index_is_the_systematic_absence_of_the_group(symbol):
    g = group(symbol)
    rng = np.random.default_rng(3)
    h = rng.integers(-6, 7, size=(400, 3))
    expected = [g.is_sys_absent(tuple(int(v) for v in row)) for row in h]
    assert twin.absent_real(g, h).tolist() == expected


@pytest.mark.parametrize('symbol', ['P -1', 'P 1 21/c 1', 'C 1 2/c 1', 'P 21 21 21', 'P 4', 'P 3', 'R 3 :H', 'R -3 :H', 'P 63/m m c',
                                    'I 4/m', 'F m -3 m', 'P 1'])
@pytest.mark.parametrize('friedel', [False, True])
def test_representatives_are_those_of_representative(symbol, friedel):
    g = group(symbol)
    h = np.random.default_rng(1).integers(-9, 10, size=(200, 3))
    assert (reflections.representatives(h, g, friedel)
            == np.array([reflections.representative(tuple(row), g, friedel) for row in h])).all()


def test_the_matrices_of_the_components_follow_the_manual():
    matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    rows = twin.law_rows(matrix, 3)
    assert [r.tolist() for r in rows] == [matrix.tolist(), (matrix @ matrix).tolist()]
    rows = twin.law_rows([[0, 1, 0], [1, 0, 0], [0, 0, -1]], -4)       # the first two powers and the same with the sign changed
    assert [r.tolist() for r in rows] == [[[0, 1, 0], [1, 0, 0], [0, 0, -1]], [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
                                          [[0, -1, 0], [-1, 0, 0], [0, 0, 1]]]
    # a matrix with numbers that are not integers is used once
    assert len(twin.law_rows([[0.5, 0, 0], [0, 1, 0], [0, 0, -1]], 2)) == 1
    assert len(twin.law_rows([[0.5, 0, 0], [0, 1, 0], [0, 0, -1]], -4)) == 3
    with pytest.raises(ValueError):
        twin.law_rows([[0.5, 0, 0], [0, 1, 0], [0, 0, -1]], 3)


def test_components_of_a_matrix_with_numbers_that_are_not_integers_are_placeholders_with_the_fractions():
    components = twin.components_of([0.5, 0, 0, 0, 1, 0, 0, 0, -1], 2, [0.3])
    assert len(components) == 1 and components[0].value == pytest.approx(0.3) and components[0].grad
    assert len(twin.components_of([0, 1, 0, 1, 0, 0, 0, 0, -1], -4)) == 3       # the integer path of before, fixed fractions


@pytest.mark.parametrize('symbol, matrix, n, pair', [
    ('P -1', [0, 1, 0, 1, 0, 0, 0, 0, -1], -4, (1, 3)),           # -h is h in a group with a centre
    ('P 21 21 21', [0, 1, 0, 1, 0, 0, 0, 0, -1], -4, None),     # no centre: the Friedel opposite is another reflection
    ('P 21 21 21', [1, 0, 0, 0, 1, 0, 0, 0, 1], 2, (1, 2)),       # the identity
    ('P 21 21 21', [1, 0, 0, 0, -1, 0, 0, 0, -1], 2, (1, 2)),     # a 2-fold axis of the group
    ('P 21 21 21', [0, 1, 0, 1, 0, 0, 0, 0, -1], 3, (1, 3)),      # the matrix squared is the identity
    ('P 1 21/c 1', [1, 0, 1, 0, -1, 0, 0, 0, -1], 2, None),
    ('P 3', [0, -1, 0, 1, -1, 0, 0, 0, 1], 3, None),               # (not the 3-fold axis of this lattice: it is the other sense)
    ('P 3', [0, 1, 0, -1, -1, 0, 0, 0, 1], 3, (1, 2)),              # the 3-fold axis of the group
])
def test_components_that_symmetry_makes_equal_are_found(symbol, matrix, n, pair):
    assert twin.equivalent_components(group(symbol), np.array(matrix).reshape(3, 3), n) == pair


def test_the_metric_check_names_the_laws_that_change_the_distance():
    unit_cell = uctbx.unit_cell((9.0, 9.0, 12.0, 90, 90, 90))
    assert twin.keeps_metric(unit_cell, [np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])])
    assert not twin.keeps_metric(uctbx.unit_cell((9.0, 9.5, 12.0, 90, 90, 90)), [np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])])
    assert not twin.keeps_metric(unit_cell, [np.array([[1, 0, 1], [0, 1, 0], [0, 0, 1]])])


def test_lines_with_an_absent_index_are_counted_for_a_matrix_with_numbers_that_are_not_integers():
    g = group('P 1 21/c 1')
    h = np.array([[1, 0, 0], [3, 0, 2], [1, 1, 0], [2, 0, 0]])
    ties = [[1, 0, 0], [0, 1, 0], [0.5, 0, -1]]            # (h, k, 0.5 h - l): ties only
    assert twin.uncertain_lines(g, h, [np.array(ties)]) == 0
    other = [[1, 0, 0], [0, 1, 0], [-0.6, 0, -1]]
    assert twin.uncertain_lines(g, h, [np.array(other)]) > 0
    assert twin.uncertain_lines(g, h, [np.array([[1, 0, 0], [0, 1, 0], [1, 0, -1]])]) == 0       # an integer matrix is never named


def _model(symbol, cell, extra=''):
    atoms = [('S', [0.12, 0.31, 0.27], 1.0), ('C', [0.41, 0.07, 0.62], 1.0), ('N', [0.78, 0.55, 0.14], 1.0)]
    text = ti.fourier_synth.ins_text(cell, group(symbol), atoms, False, ls=0).replace('FMAP 2\nPLAN 20\n', '')
    for element, (f1, f2, mu) in ti.DISP.items():
        text = text.replace('DISP $%s 0 0 0' % element, 'DISP $%s %.4f %.4f %.1f' % (element, f1, f2, mu))
    return build.build(text.replace('FVAR 1.0', extra + 'FVAR 1.0')).xray_structure


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")
def test_the_factors_of_a_component_have_the_form_factors_of_the_measured_index(monkeypatch):
    """F of the line is the sum over the atoms with the form factor and the isotropic Debye-Waller factor of the measured index and
    the phases of its own: with a lattice that the law does not keep the two differ, and with one it keeps they do not."""
    xs = _model('P 21 21 21', (9.0, 11.0, 12.0, 90, 90, 90))
    measured = np.array([[1, 2, 3], [2, 1, 1], [3, 3, 0], [4, 1, 2]])
    exchange = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    lines, _ = twin.component_indices(measured, exchange)
    cs = xs.crystal_symmetry()
    own, _ = fourier_data.structure_factors([tuple(int(v) for v in h) for h in lines], cs, xs)
    mine = fourier_data.component_factors([tuple(int(v) for v in h) for h in lines], [tuple(int(v) for v in h) for h in measured], cs, xs)
    assert not np.allclose(np.abs(own), np.abs(mine), rtol=1e-4)               # (a = 9, b = 11: the law does not keep the metric)
    xs = _model('P 21 21 21', (10.0, 10.0, 12.0, 90, 90, 90))
    cs = xs.crystal_symmetry()
    own, _ = fourier_data.structure_factors([tuple(int(v) for v in h) for h in lines], cs, xs)
    mine = fourier_data.component_factors([tuple(int(v) for v in h) for h in lines], [tuple(int(v) for v in h) for h in measured], cs, xs)
    assert np.allclose(own, mine, rtol=1e-10)
    # the same from the arithmetic of the formula, for the cell that the law changes
    xs = _model('P 21 21 21', (9.0, 11.0, 12.0, 90, 90, 90))
    cs = xs.crystal_symmetry()
    uc = xs.unit_cell()
    registry = xs.scattering_type_registry()
    expected = np.zeros(len(lines), dtype=complex)
    for sc in xs.scatterers():
        gauss = registry.gaussian(sc.scattering_type)
        for i, (h, own_index) in enumerate(zip(measured, lines)):
            d_star_sq = uc.d_star_sq(tuple(int(v) for v in h))
            form = gauss.at_d_star_sq(d_star_sq) + sc.fp + 1j * sc.fdp
            t = np.exp(-2 * np.pi ** 2 * sc.u_iso * d_star_sq)
            phase = 0j
            for op in xs.space_group():
                r = np.array(op.r().as_double()).reshape(3, 3)
                tr = np.array(op.t().as_double())
                phase += np.exp(2j * np.pi * (own_index @ (r @ np.array(sc.site) + tr)))
            expected[i] += sc.occupancy * form * t * phase
    mine = fourier_data.component_factors([tuple(int(v) for v in h) for h in lines], [tuple(int(v) for v in h) for h in measured], cs, xs)
    assert np.allclose(mine, expected, rtol=1e-8)


def test_an_index_that_the_centring_extinguishes_has_no_structure_factor():
    xs = _model('C 1 2/c 1', (10.0, 10.0, 12.0, 90, 100.0, 90))
    cs = xs.crystal_symmetry()
    lines = [(1, 0, 0), (2, 0, 0), (1, 2, 1), (0, 1, 1)]
    mine = fourier_data.component_factors(lines, [(2, 0, 0)] * 4, cs, xs)
    assert mine[0] == 0 and mine[3] == 0 and abs(mine[1]) > 0 and abs(mine[2]) == 0
    # (cctbx's direct sum has the factor of the centring translations whatever the index, which is why the kernel needs it)
    own, _ = fourier_data.structure_factors(lines, cs, xs)
    assert abs(own[0]) > 0


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")
def test_the_lines_of_the_kernel_carry_the_rules(tmp_path):
    """Lines: the index of a component is the rounded product with the representative, the lines that the symmetry extinguishes
    are marked (the first line of a measurement never is), and the form factors are made from the measured index."""
    from takanawa import job
    ins, hkl, _ = ti.make('C 1 2/c 1', 9, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, cycles=2)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    refinement = job.refine_files(tmp_path / 'a.ins', strict=True).refinement
    lines = native_rows.Lines(refinement.ls)
    assert lines.absent is not None and lines.absent.sum() > 0
    assert not lines.absent[lines.offsets[:-1]].any()
    measured = np.array(list(refinement.ls.observations.fo_sq.indices()))
    assert (lines.scalar == np.repeat(measured, 2, axis=0)).all()
    group_ = refinement.ls.observations.fo_sq.space_group()
    base = reflections.representatives(measured, group_, True)
    rounded, exact = twin.component_indices(base, np.array([[1, 0, 1], [0, -1, 0], [0, 0, -1]]))
    assert (lines.hkl[1::2] == rounded).all()
    assert (lines.absent[1::2] == twin.absent_real(group_, exact)).all()


def _merged(symbol, cell, indices, twin_words):
    """The merged data of `indices` with one measurement each, of a TWIN of `twin_words`, and the model."""
    atoms = [('S', [0.12, 0.31, 0.27], 1.0), ('C', [0.41, 0.07, 0.62], 1.0)]
    text = ti.fourier_synth.ins_text(cell, group(symbol), atoms, False, ls=0).replace('FMAP 2\nPLAN 20\n', '')
    text = text.replace('FVAR 1.0', 'TWIN %s\nBASF 0.3\nFVAR 1.0' % twin_words)
    model = build.build(text)
    lines = ''.join('%4d%4d%4d%8.2f%8.2f\n' % (*h, 100.0, 5.0) for h in indices) + '   0   0   0    0.00    0.00\n'
    fo = reflections.read_hklf4(lines, model.xray_structure.crystal_symmetry())
    merged, _ = reflections.prepare(fo, model.wavelength, reflections.options_for(model))
    return model, merged


def test_a_reflection_that_the_centring_extinguishes_stays_where_another_component_makes_it_present():
    """C-centred, the law (h + l, -k, -l): (0, 1, 1) is extinct for the first component (h + k odd) and its component (1, -1, -1) is
    present, so the measurement stays; (0, 1, 0) is extinct for both and goes (shelxl keeps 43677 unique reflections where a
    B-centred three-component twin has 21798 that are present for its first component)."""
    model, merged = _merged('C 1 2/c 1', (10.0, 10.0, 12.0, 90, 100.0, 90), [(0, 1, 1), (0, 1, 0), (2, 0, 0)], '1 0 1 0 -1 0 0 0 -1')
    kept = {tuple(int(v) for v in h) for h in merged.indices()}
    assert len(kept) == 2 and (0, 1, 0) not in kept and any(h in kept for h in ((0, 1, 1), (0, -1, -1)))
    ins = model.ins
    # the statistics of the first component leave it out, and so does the count of the su
    first = reflections.twin_statistics_set(merged, ins, 1)
    assert first.size() == 1
    assert reflections.laue_count(first) == 1


@pytest.mark.parametrize('symbol, law, keeps', [
    ('P 21 21 21', (0, 1, 0, 1, 0, 0, 0, 0, -1), True),     # the exchange of a and b normalises the point group 222
    ('P 21 21 21', (1, 0, 0, 0, 1, 0, 1, 0, 1), False),     # (h, k, h + l) does not
    ('P 1 21/c 1', (1, 0, 1, 0, -1, 0, 0, 0, -1), True),
    ('P 1 21/c 1', (1, 0, 0, 0, 1, 0, 1, 0, 1), True),      # a shear in the plane that the 2-fold axis is normal to commutes with it
    ('P 1 21/c 1', (1, 0, 0, 1, 1, 0, 0, 0, 1), False),     # one along the axis does not
    ('I 1 2 1', (0, 1, 0, 0, 0, 1, 1, 1, 1), False),
    ('P -1', (1, 0, 1, 0, -1, 0, 0, 0, -1), True),          # every matrix normalises the point group of P-1
    ('R -3 :H', (-1, 0, 0, 0, -1, 0, 0, 0, 1), True),
])
def test_a_matrix_that_does_not_keep_the_point_group_is_told(symbol, law, keeps):
    assert twin.keeps_point_group(group(symbol), [np.array(law).reshape(3, 3)]) is keeps


def test_the_kernel_is_needed_for_a_matrix_that_does_not_keep_the_point_group():
    cell = uctbx.unit_cell((7.0, 7.0, 7.0, 90, 90, 90))
    g = group('P 21 21 21')
    assert twin.needs_kernel(cell, g, [np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])]) is None
    assert 'metric' in twin.needs_kernel(cell, g, [np.array([[1, 0, 0], [0, 1, 0], [1, 0, 1]])])
    # (the cyclic permutation of the axes keeps the metric of a cubic cell and takes the 2-fold axis of P2 to another axis)
    cyclic = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    assert twin.needs_kernel(cell, group('P 1 2 1'), [cyclic, cyclic @ cyclic]) == 'a matrix that does not keep the point group'
    assert twin.needs_kernel(cell, group('P 2 2 2'), [cyclic, cyclic @ cyclic]) is None


def test_the_lines_of_a_matrix_that_changes_the_spacing_are_not_calculated_without_the_kernel():
    """The fallback of component_factors takes the form factors of the line's own index: it is shelxl's only where d* is the measurement's."""
    xs = ti.build.build(ti.ins_for((8.0, 9.0, 10.0, 90, 90, 90), group('P 1'), [('C', [0.1, 0.2, 0.3], 1.0)], (1, 0, 0, 0, 1, 0, 0, 0, 1), 2,
                                    None, 0)).xray_structure
    fourier_data.component_factors([(1, 0, 0)], [(1, 0, 0)], xs.crystal_symmetry(), xs, absent=np.array([False]))
    with pytest.raises(NotImplementedError, match='metric of the lattice'):
        # (the kernel is used where there is one; the fallback is what an atom held at a floor of the exponent takes)
        fourier_data.component_factors([(1, 0, 0)], [(0, 1, 0)], xs.crystal_symmetry(), xs, held={0: -1.0}, absent=np.array([False]))
