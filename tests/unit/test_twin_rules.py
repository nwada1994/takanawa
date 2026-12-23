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


# ---- a measurement whose first component is absent (docs/findings/twin.md, 0.4.0) --------------------------------------------------------

def test_a_measurement_whose_own_index_is_absent_is_written_under_the_index_of_the_first_component_that_is_present():
    g = group('C 1 2/c 1')
    law = np.array([[1, 0, 1], [0, -1, 0], [0, 0, -1]])
    written, lines = twin.written_indices(g, [[1, 2, 1], [2, 0, 0], [0, 1, 0]], [law])
    # (1, 2, 1): h + k odd, absent; the second component (2, -2, -1) is present.  (2, 0, 0): its own.  (0, 1, 0) and its component (0, -1, 0): absent
    assert written.tolist() == [[2, -2, -1], [2, 0, 0], [0, 1, 0]]
    assert lines.tolist() == [1, 2, 0]


def test_the_first_component_that_is_present_is_the_one_a_measurement_is_written_under():
    g = group('I 1 2 1')
    laws = [np.array([[0, 1, 0], [0, 0, 1], [1, 1, 1]]), np.array([[0, 0, 1], [1, 1, 1], [1, 2, 2]])]
    own = np.array([[0, 0, 1]])
    (first,), _ = (twin.component_indices(own, laws[0])[0], None)
    (second,), _ = (twin.component_indices(own, laws[1])[0], None)
    assert not g.is_sys_absent(tuple(int(v) for v in first)) and not g.is_sys_absent(tuple(int(v) for v in second))
    written, lines = twin.written_indices(g, own, laws)
    assert written.tolist() == [first.tolist()] and lines.tolist() == [2]


def test_the_rows_of_list_4_are_in_blocks_of_623_lines_each_in_the_order_of_the_written_indices():
    from takanawa import fcf
    own = [(0, 0, 1), (0, 0, 2), (0, 0, 3), (0, 0, 4)]
    written = [(7, 0, 7), (1, 0, 5), (1, 0, 4), (9, 0, 9)]
    # 400 + 200 lines fit in a block, the next 300 do not: [A B], then [C D]; B is written under l = 5 and A under l = 7
    assert fcf.listed_order(own, written, np.array([400, 200, 300, 100])).tolist() == [1, 0, 2, 3]
    # 400 | 250 + 300 = 550, and 100 more does not fit | 100: [A], [B C], [D], and C is written under l = 4, B under l = 5
    assert fcf.listed_order(own, written, np.array([400, 250, 300, 100])).tolist() == [0, 2, 1, 3]
    # one block holds all: sorted by the written index (l, k, h)
    assert fcf.listed_order(own, written, np.array([1, 1, 1, 1])).tolist() == [2, 1, 0, 3]
    # nothing is written under another index: the order of the representatives, however the lines are counted
    assert fcf.listed_order(own, own, np.array([700, 700, 700, 700])).tolist() == [0, 1, 2, 3]
    # rows under the same index stay in the order of their representatives
    assert fcf.listed_order(own, [(1, 0, 1)] * 4, np.array([1, 1, 1, 1])).tolist() == [0, 1, 2, 3]


def test_a_tie_of_a_matrix_with_numbers_that_are_not_multiples_of_1_16_is_named_and_one_of_halves_is_not():
    hkl = np.array([[1, 1, 0], [3, -2, 1], [2, 0, 0]])
    decimal = np.array([[1, 0, 0], [0, 1, 0], [0.7, 0.8, 1]])           # 0.7 + 0.8 = 1.5 and 2.1 - 1.6 + 1 = 1.5, noise of the last digit
    halves = np.array([[1, 0, 0], [0, 1, 0], [0.5, 0, 1]])              # exact in every precision: (1, 1, 0) makes 0.5
    assert twin.noisy_ties(hkl, [decimal]) == 2
    assert twin.noisy_ties(hkl, [halves]) == 0
    assert twin.noisy_ties(hkl, [np.eye(3, dtype=int)]) == 0
    # four decimals: 3 x 0.1667 = 0.5001 is 1e-4 from a half (an index of such a matrix is a multiple of 1e-4: a half or 1e-4 from one at
    # least), beyond the error of single precision (5e-6, 1.4e-5, 3.0e-5 and 4.8e-5 for indices up to 10, 30, 60 and 100): not a tie
    thirds = np.array([[1, 0, 0], [0, 1, 0], [0.1667, 0, 1]])
    assert twin.noisy_ties(np.array([[3, 0, 0], [9, 1, 2]]), [thirds]) == 0
    # five decimals: 3 x 0.16667 = 0.50001 and 9 x 0.16667 + 2 = 3.50003 are within the error of single precision of a half, which the
    # distance of 1e-4 covers (it is 1e-5 for the matrices of four decimals at most)
    fine = np.array([[1, 0, 0], [0, 1, 0], [0.16667, 0, 1]])
    assert twin.tie_distance(thirds) == twin.TIE_DISTANCE and twin.tie_distance(fine) == twin.TIE_DISTANCE_LONG
    assert twin.tie_distance(decimal) == twin.TIE_DISTANCE
    assert twin.noisy_ties(np.array([[3, 0, 0], [9, 1, 2]]), [fine]) == 2


def test_a_twin_with_decimal_ties_is_refused_and_one_with_halves_is_not(tmp_path):
    from takanawa import job
    from takanawa.shelx import policy
    cell = ti.groups_synth.make('P -1', 501, special=False)[0]
    ins, hkl, _ = ti.make('P -1', 501, (1, 0, 0, 0, 1, 0, 0.7, 0.8, 1), 2, fractions=[0.6, 0.4], cycles=3, cell=cell)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    with pytest.raises(policy.Refused, match=r'multiples of 1/16 makes \d+ component indices within 1e-05 of a half'):
        job.refine_files(tmp_path / 'a.ins', strict=True)
    ins, hkl, _ = ti.make('P -1', 501, (1, 0, 0, 0, 1, 0, 0.5, 0, 1), 2, fractions=[0.6, 0.4], cycles=3, cell=cell)
    (tmp_path / 'b.ins').write_text(ins)
    (tmp_path / 'b.hkl').write_text(hkl)
    job.refine_files(tmp_path / 'b.ins', strict=True)


def test_a_matrix_that_is_the_identity_for_the_data_is_a_component_that_the_first_one_cannot_be_told_from(tmp_path):
    from takanawa import job
    from takanawa.shelx import policy
    cell = ti.groups_synth.make('P 1 21/c 1', 321, special=False)[0]
    ins, hkl, _ = ti.make('P 1 21/c 1', 321, (1, 0, 0, 0, 1, 0, 0, 0, 1.0001), 2, fractions=[0.6, 0.4], cycles=3, cell=cell)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    with pytest.raises(policy.Refused, match='TWIN components 1 and 2 are related by a symmetry operation'):
        job.refine_files(tmp_path / 'a.ins', strict=True)
    assert twin.acts_as_integers(np.array([[1, 2, 3], [4, 5, 6]]), np.diag([1, 1, 1.0001]))
    assert not twin.acts_as_integers(np.array([[1, 2, 3], [4, 5, 6000]]), np.diag([1, 1, 1.0001]))


def test_the_observation_of_a_twin_is_divided_by_the_share_of_the_first_component():
    from takanawa import reflections, torsion
    from takanawa.shelx import build
    ins, hkl, _ = ti.make('P 1 21/c 1', 304, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, fractions=[0.55, 0.45], cycles=0)
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    xs = model.xray_structure
    f1 = np.array(fourier_data.structure_factors(fo.indices(), xs.crystal_symmetry(), xs, parts='F')[0])
    matrices, fractions = torsion.twin_of(model)
    assert len(matrices) == 2 and abs(sum(fractions) - 1.0) < 1e-12
    share = torsion.first_component_share(model, fo, xs, f1, (matrices, fractions))
    assert 0.0 < share.mean() < 1.0
    # no second component: all of the intensity is the first one's
    alone = torsion.first_component_share(model, fo, xs, f1, (matrices, [1.0, 0.0]))
    assert np.allclose(alone[np.abs(f1) > 0], 1.0)


@pytest.mark.parametrize('symbol, law, general', [
    ('P 21 21 21', (-1, 0, 0, 0, -1, 0, 0, 0, -1), False),      # the inversion twin: the search is as it was before the general twins
    ('P 21 21 21', (0, 1, 0, 1, 0, 0, 0, 0, -1), True),
])
def test_only_the_observation_of_a_general_twin_is_divided_by_the_share_of_the_first_component(monkeypatch, symbol, law, general):
    from takanawa import reflections, torsion
    from takanawa.shelx import build
    ins, hkl, _ = ti.make(symbol, 305, law, 2, fractions=[0.55, 0.45], cycles=0)
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    assert torsion.is_general_twin(model) is general
    calls = []
    original = torsion.first_component_share
    monkeypatch.setattr(torsion, 'first_component_share', lambda *args: calls.append(1) or original(*args))
    torsion.difference_coefficients(model, fo, {0})
    assert bool(calls) is general


def test_a_measurement_whose_first_component_is_absent_has_no_coefficient_in_the_search_for_the_torsion_angle():
    """C-centred, the law (h + l, -k, -l): a measurement whose own index the centring extinguishes stays for its second component, and
    its first component has F = 0 (Fo' is 0 by the share).  The structure factor of cctbx at such an index is not 0 (the sum leaves out the
    centring translation), so a coefficient eps w (Fo' - |Fc|) would be a large negative term; it is 0 (SHELXL's table of the search is
    0 for such data, docs/findings/twin.md, 0.4.0)."""
    from takanawa import dwcut, reflections, torsion
    from takanawa.shelx import build
    ins, hkl, _ = ti.make('C 1 2/c 1', 307, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, fractions=[0.6, 0.4], cycles=0, absent=True)
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    xs = model.xray_structure
    own = np.array(list(fo.indices()), dtype=np.int64).reshape(-1, 3)
    absent = twin.absent_real(xs.space_group(), own)
    assert absent.sum() > 20
    assert np.abs(np.array(dwcut.structure_factors(fo, xs).data())[absent]).max() > 1.0
    h, coefficients = torsion.difference_coefficients(model, fo, {0})
    extinct = twin.absent_real(xs.space_group(), h)
    assert extinct.any() and not np.abs(coefficients[extinct]).any()
    assert np.abs(coefficients[~extinct]).max() > 0


def test_the_smallest_d_of_the_components_is_that_of_the_indices_that_the_matrices_make():
    """a = 9, b = 11: the exchange of h and k makes (2, 1, 1) of (1, 2, 1), whose d is smaller than that of the measurement."""
    exchange = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    _, merged = _merged('P 21 21 21', (9.0, 11.0, 12.0, 90, 90, 90), [(1, 2, 1)], '0 1 0 1 0 0 0 0 1')
    cell = merged.unit_cell()
    d = twin.component_d_min(cell, merged.space_group(), merged, [exchange])
    assert abs(d - 1 / np.sqrt(4 / 81 + 1 / 121 + 1 / 144)) < 1e-9
    assert d < merged.d_min() - 0.1
    # a matrix that keeps the metric makes the d of the measurement
    assert abs(twin.component_d_min(cell, merged.space_group(), merged, [np.diag([-1, -1, 1])]) - merged.d_min()) < 1e-9


@pytest.mark.skipif(native_rows.LIB is None, reason='the C++ kernel is not built')
def test_the_floor_of_the_debye_waller_exponent_is_taken_at_the_d_of_the_components(tmp_path):
    from takanawa import adp, job
    ins, hkl, _ = ti.make('P 21 21 21', 306, (0, 1, 0, 1, 0, 0, 0, 0, 1), 2, fractions=[0.6, 0.4], cycles=1, cell=(9.0, 11.0, 12.0, 90, 90, 90))
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    refinement = job.refine_files(tmp_path / 'a.ins', strict=True).refinement
    measured = adp.calc_floor(refinement.fo_sq.d_min())
    assert refinement._calc_floor > measured                # (the floor is negative: a smaller d is closer to 0)
    components = twin.component_d_min(refinement.fo_sq.unit_cell(), refinement.fo_sq.space_group(), refinement.fo_sq, refinement.twin_law_rows)
    assert refinement._calc_floor == adp.calc_floor(components)


def _line_factor(xs, measured, own_index):
    """F of a line from the arithmetic of the formula: the form factors (f0 + f' + i f'') and the isotropic Debye-Waller factor at the
    measured index, the phases of the symmetry operations at the line's own index (the atoms are isotropic)."""
    uc = xs.unit_cell()
    registry = xs.scattering_type_registry()
    d_star_sq = uc.d_star_sq(tuple(int(v) for v in measured))
    total = 0j
    for sc in xs.scatterers():
        assert sc.flags.use_u_iso()
        form = registry.gaussian(sc.scattering_type).at_d_star_sq(d_star_sq) + sc.fp + 1j * sc.fdp
        phase = 0j
        for op in xs.space_group():
            r = np.array(op.r().as_double()).reshape(3, 3)
            t = np.array(op.t().as_double())
            phase += np.exp(2j * np.pi * (np.array(own_index) @ (r @ np.array(sc.site) + t)))
        total += sc.occupancy * form * np.exp(-2 * np.pi ** 2 * sc.u_iso * d_star_sq) * phase
    return total


@pytest.mark.skipif(native_rows.LIB is None, reason='the C++ kernel is not built')
@pytest.mark.parametrize('symbol, law, n, fractions', [('C 1 2/c 1', (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, [0.55, 0.45]),
                                                      ('Hall: B 2yb', (0, 0, 1, 0, 1, 0, -1, 0, -1), 3, [0.4, 0.25, 0.35])])
def test_a_measurement_whose_first_component_is_absent_is_the_sum_of_the_components_that_are_present(tmp_path, symbol, law, n, fractions):
    """Fc^2 of the .fcf (LIST 4) is the mixture of |F|^2 of the lines that are present, from the formula: the first component of a
    measurement whose own index the centring extinguishes has F = 0 (cctbx's sum has the factor of the centring translations, which does not
    make it 0: without the rule the intensity of those measurements has the first component's |F|^2 too)."""
    from takanawa import fcf, job
    ins, hkl, _ = ti.make(symbol, 9, law, n, fractions=fractions, cycles=1, absent=True)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    refinement = job.refine_files(tmp_path / 'a.ins', strict=True).refinement
    xs = refinement.model.xray_structure
    sg = xs.space_group()
    reps, intensity, _, _, _ = fcf.calculated_intensities(refinement, refinement.ls.observations.fo_sq, abin=False)
    absent = [sg.is_sys_absent(h) for h in reps]
    assert any(absent) and not all(absent)
    laws = [np.eye(3, dtype=int)] + [np.asarray(row) for row in refinement.twin_law_rows]
    assert all(np.array_equal(row, np.rint(row)) for row in laws)
    values = [1 - sum(c.value for c in refinement.twin_components)] + [c.value for c in refinement.twin_components]
    expected = []
    for h in reps:
        total = 0.0
        for value, row in zip(values, laws):
            line = tuple(int(v) for v in row.astype(int) @ np.array(h))
            if not sg.is_sys_absent(line):
                total += value * abs(_line_factor(xs, h, line)) ** 2
        expected.append(total)
    assert np.allclose(intensity, expected, rtol=1e-9, atol=1e-9)
    # (the mutant: F of the first component at the index that the centring extinguishes is not 0 in cctbx's sum)
    from takanawa import fourier_data
    h = [r for r, a in zip(reps, absent) if a][0]
    assert abs(fourier_data.structure_factors([h], xs.crystal_symmetry(), xs, parts='F')[0][0]) > 1e-3


def test_the_f0_of_a_class_of_a_general_twin_is_that_of_its_last_member_in_the_order_of_the_fcf():
    """fourier_data.build: members of one class with other F0 (the lines of other components) give the class the F0 of the one that comes
    last in the order of the .fcf (`last_rank`); the mean of them is what a class of an ordinary twin has (without `last_rank`)."""
    sym = sgtbx.space_group_info('P 21 21 21').any_compatible_crystal_symmetry(volume=1000)
    indices = [(1, 2, 3), (1, 2, 3), (4, 5, 6)]
    kwargs = dict(symmetry=sym, fo_sq=[100.0, 120.0, 50.0], sigmas=[5.0, 5.0, 5.0], fc_sq=[90.0, 110.0, 40.0], f0=[10.0, 14.0, 7.0], k=1.0)
    from takanawa import fourier_data
    plain = fourier_data.build(indices, **kwargs)
    assert list(plain.f0) == [12.0, 7.0] and plain.last is None
    for rank, expected in (([5, 2, 0], 10.0), ([2, 5, 0], 14.0)):
        data = fourier_data.build(indices, last_rank=rank, **kwargs)
        assert list(data.f0) == [expected, 7.0]
        assert list(data.last)[0] == rank.index(max(rank[:2]))


def test_the_amplitude_of_a_negative_intensity_in_the_analysis_of_variance_is_the_root_of_its_magnitude(tmp_path):
    """The R1 of the groups of the analysis of variance has |Fo| = sqrt(|Fo^2|) where Fo^2 is negative (shelxl's, found on twins with weak
    measurements, whose R1 of the groups was 0.059 against 0.050; compared on a plain input and on HKLF 5 data too, in
    tests/shelxl/test_general_twin.py); the R1 of the refinement has 0 there."""
    from takanawa import job
    ins, hkl, _ = ti.make('P 1 21/c 1', 304, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, fractions=[0.55, 0.45], cycles=2)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    refinement = job.refine_files(tmp_path / 'a.ins', strict=True).refinement
    fo = np.asarray(refinement.ls.observations.fo_sq.data().as_numpy_array(), dtype=float)
    assert (fo < 0).sum() >= 5
    assert np.allclose(refinement.variance_arrays()['fo_amp'], np.sqrt(np.abs(fo)))
