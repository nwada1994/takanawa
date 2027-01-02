import pytest
from cctbx import crystal, miller
from cctbx.array_family import flex

from takanawa import reflections

P21 = crystal.symmetry(unit_cell=(10, 11, 12, 90, 100, 90), space_group_symbol="P2(1)")
P21_C = crystal.symmetry(unit_cell=(10, 11, 12, 90, 100, 90), space_group_symbol="P2(1)/c")


def array(cs, rows):
    indices = flex.miller_index([r[0] for r in rows])
    return miller.array(
        miller.set(cs, indices, anomalous_flag=True),
        data=flex.double([r[1] for r in rows]),
        sigmas=flex.double([r[2] for r in rows])).set_observation_type_xray_intensity()


def test_friedel_pairs_kept_apart_in_non_centrosymmetric_group():
    raw = array(P21, [((1, 2, 3), 10, 1), ((-1, 2, -3), 12, 1),   # equivalent
                      ((-1, -2, -3), 20, 1)])                     # Friedel mate
    fo, report = reflections.prepare(raw, 0.75)
    assert report.anomalous_flag
    assert fo.size() == 2
    # SHELX weights for I > 3 sigma: w = I / sigma^2
    assert sorted(fo.data()) == [pytest.approx(244 / 22), pytest.approx(20)]


def test_friedel_pairs_merged_in_centrosymmetric_group():
    raw = array(P21_C, [((1, 2, 3), 10, 1), ((-1, -2, -3), 12, 1)])
    fo, report = reflections.prepare(raw, 0.75)
    assert not report.anomalous_flag
    assert fo.size() == 1


def test_systematic_absences_removed():
    raw = array(P21, [((0, 1, 0), 5, 1), ((0, 2, 0), 5, 1)])
    fo, report = reflections.prepare(raw, 0.75)
    assert report.n_systematic_absences == 1
    assert list(fo.indices()) == [(0, 2, 0)]


def test_omit_hkl_removes_equivalents_but_not_friedel_mate():
    # (1, 2, 3) is the representative of its class {(1, 2, 3), (-1, 2, -3)}: the
    # largest (l, k, h); its Friedel opposite (-1, -2, -3) stays
    raw = array(P21, [((1, 2, 3), 10, 1), ((-1, 2, -3), 12, 1),
                      ((-1, -2, -3), 20, 1), ((2, 2, 2), 7, 1)])
    options = reflections.Options(omit_hkl=[(1, 2, 3)])
    fo, report = reflections.prepare(raw, 0.75, options)
    assert report.n_omitted_hkl == 1
    assert report.omit_hkl_not_found == []
    assert fo.size() == 2
    assert 20 in list(fo.data())


def test_omit_hkl_of_an_equivalent_that_is_not_the_representative_removes_nothing():
    # shelxl matches the index written only with the representative of the class
    # (docs/findings/omit.md): (-1, 2, -3) removes nothing and is reported
    raw = array(P21, [((1, 2, 3), 10, 1), ((-1, 2, -3), 12, 1),
                      ((-1, -2, -3), 20, 1), ((2, 2, 2), 7, 1)])
    options = reflections.Options(omit_hkl=[(-1, 2, -3)])
    fo, report = reflections.prepare(raw, 0.75, options)
    assert report.n_omitted_hkl == 0
    assert report.omit_hkl_not_found == [(-1, 2, -3)]
    assert fo.size() == 3


def test_negative_intensities_clipped_to_minus_sigma_by_default():
    raw = array(P21, [((1, 2, 3), -5, 2), ((2, 2, 2), -1, 2)])
    fo, report = reflections.prepare(raw, 0.75)
    assert report.n_clipped == 1
    assert sorted(fo.data()) == [-2, -1]


def test_shelx_merge_sigma_and_singletons():
    raw = array(P21, [((1, 2, 3), 10, 1), ((-1, 2, -3), 14, 1),
                      ((2, 2, 2), 1.12, 0.56)])
    fo, report = reflections.prepare(raw, 0.75)
    data = dict(zip(fo.indices(), zip(fo.data(), fo.sigmas())))
    mean, sigma = data[(1, 2, 3)]
    assert mean == pytest.approx((100 + 196) / 24)
    # sigma_int = sum|I - mean| / (n sqrt(n - 1)) = 4 / 2 exceeds sigma_ext
    assert sigma == pytest.approx(2.0)
    assert data[(2, 2, 2)] == (1.12, 0.56)          # measured once: exact


@pytest.mark.parametrize("groups, expected", [
    ([[8, 12]], 0.2),
    ([[-12, -8]], 0.0),
    ([[-2, 2]], 0.0),
    ([[-12, -8], [18, 22]], 0.4),
    ([[-22, -18], [8, 12]], 0.0),
    ([[-12, -8], [8, 12]], 0.0),
    ([[-9, -3, -6], [12, 18, 24]], 0.5),
])
def test_r_int_uses_the_total_intensity_of_all_multiple_classes(groups, expected):
    # Large sigma keeps each class in the 3/sigma branch. The positive
    # singleton must not change the denominator (SHELXL 2025/1 controls).
    rows = [((j, 2, 3), value, 100)
            for j, group in enumerate(groups, 1) for value in group]
    rows.append(((9, 2, 3), 1000, 1))
    _, report = reflections.prepare(array(P21, rows), 0.75)
    assert report.r_int == pytest.approx(expected)


def test_r_int_is_unavailable_without_multiple_observations():
    _, report = reflections.prepare(array(P21, [((1, 2, 3), 10, 1)]), 0.75)
    assert report.r_int is None


def test_a_sigma_of_zero_is_0_1_after_the_hklf_scales():
    # shelxl: a sigma of 0 becomes 0.1 in the units after HKLF s and sm, not 0.1 before
    # them (docs/findings/ls0-and-sigma0.md); Fo^2 is scaled as usual
    raw = array(P21, [((1, 2, 3), 10, 0), ((2, 2, 2), 7, 1)])
    options = reflections.Options(hklf_scale=2, hklf_sigma_scale=2)
    fo, _ = reflections.prepare(raw, 0.75, options)
    data = dict(zip(fo.indices(), zip(fo.data(), fo.sigmas())))
    assert data[(1, 2, 3)] == (pytest.approx(20), pytest.approx(0.1))
    assert data[(2, 2, 2)] == (pytest.approx(14), pytest.approx(4))


def test_a_negative_sigma_is_taken_as_its_absolute_value():
    # shelxl uses |sigma|: with the sign kept, the OMIT s clip would be at +2, not -2
    raw = array(P21, [((1, 2, 3), -5, -2), ((2, 2, 2), 9, -2)])
    fo, report = reflections.prepare(raw, 0.75)
    assert report.n_clipped == 1
    assert sorted(fo.data()) == [-2, 9]
    assert sorted(fo.sigmas()) == [2, 2]


# SHEL: the two limits in either order, and no reflection left (docs/findings/cif-inputs.md, 2.3)

def d_of(index):
    return P21.unit_cell().d(index)


@pytest.mark.parametrize("limits", [(999.0, 2.0), (2.0, 999.0)])
def test_shel_limits_are_taken_in_either_order(limits):
    from takanawa.shelx import insfile
    ins = insfile.read("TITL t\nCELL 0.71073 10 11 12 90 100 90\nZERR 1 0 0 0 0 0 0\nLATT 1\nSFAC C\nUNIT 1\nSHEL %g %g\nL.S. 0\n"
                       "C1 1 0.1 0.1 0.1 11 0.05\nHKLF 4\nEND\n" % limits)
    assert ins.shel == (999.0, 2.0)
    # d(2 2 2) = 2.9, d(6 6 6) = 0.97: only the second is outside
    assert d_of((2, 2, 2)) > 2.0 > d_of((6, 6, 6))
    raw = array(P21, [((2, 2, 2), 10, 1), ((6, 6, 6), 12, 1)])
    fo, report = reflections.prepare(raw, 0.75, reflections.Options(shel=ins.shel))
    assert list(fo.indices()) == [(2, 2, 2)] and report.n_outside_shel == 1


@pytest.mark.parametrize("options,rows", [
    (reflections.Options(shel=(1.5, 1.5)), [((2, 2, 2), 10, 1), ((6, 6, 6), 12, 1)]),          # no d between the limits
    (reflections.Options(omit_two_theta=1.0), [((2, 2, 2), 10, 1)]),                         # OMIT 0 1: d below 40 A is out
    (reflections.Options(omit_hkl=[(2, 2, 2)]), [((2, 2, 2), 10, 1), ((-2, 2, -2), 5, 1)]),  # the class of the only reflection
    (reflections.Options(), [((0, 1, 0), 5, 1)]),                                               # the only reflection is absent
], ids=["shel", "omit-limit", "omit-hkl", "absence"])
def test_no_reflection_left_is_no_reflection_data(options, rows):
    """SHELXL stops as for an empty file (` ** NO REFLECTION DATA **`); it was an IndexError."""
    with pytest.raises(reflections.NoData, match="NO REFLECTION DATA"):
        reflections.prepare(array(P21, rows), 0.75, options)


def test_the_indices_go_between_flex_and_numpy_in_one_call():
    import numpy as np
    h = np.random.default_rng(4).integers(-30, 31, size=(300, 3))
    flexed = reflections.miller_indices(h)
    assert list(flexed) == [tuple(int(v) for v in row) for row in h]
    assert (reflections.index_array(flexed) == h).all()
    assert (reflections.index_array(flex.miller_index()) == np.zeros((0, 3))).all() and not len(reflections.miller_indices([]))
    assert list(reflections.miller_indices([(1, -2, 3)])) == [(1, -2, 3)]


@pytest.mark.parametrize("symbol", ["P 1", "P -1", "P 1 21/c 1", "R -3 :H", "F m -3 m", "P 63/m m c"])
@pytest.mark.parametrize("friedel", [False, True])
def test_the_representatives_of_a_miller_index_array_are_those_of_a_loop(symbol, friedel):
    import numpy as np
    from cctbx import sgtbx
    group = sgtbx.space_group_info(symbol).group()
    h = np.random.default_rng(6).integers(-12, 13, size=(250, 3))
    expected = [reflections.representative(tuple(int(v) for v in row), group, friedel) for row in h]
    assert reflections.representative_tuples(reflections.miller_indices(h), group, friedel) == expected
    assert reflections.representative_tuples(h, group, friedel) == expected
    assert reflections.representative_tuples(h.tolist(), group, friedel) == expected


@pytest.mark.parametrize("n", [0, 1, 5, 4000])
def test_the_unique_rows_are_those_of_np_unique_with_axis_0(n):
    import numpy as np
    rows = np.random.default_rng(8).integers(-12, 13, size=(n, 3))
    unique, inverse = reflections.unique_rows(rows, return_inverse=True)
    expected, expected_inverse = np.unique(rows, axis=0, return_inverse=True)
    assert unique.shape == expected.shape and (unique == expected).all()
    assert (inverse == np.asarray(expected_inverse).reshape(-1)).all()
    assert (reflections.unique_rows(reflections.miller_indices(rows)) == expected).all()


# MERG 0, 1 and 4 (docs/findings/reflections-weights-0-6.md): (1, 2, 3) and (-1, 2, -3) are equivalent in P2(1), (-1, -2, -3)
# is the Friedel mate; (1, 2, 3) is the representative of its class
MERG_ROWS = [((-1, 2, -3), 12, 1), ((1, 2, 3), 10, 1), ((-1, -2, -3), 20, 1), ((1, 2, 3), 11, 1), ((0, 1, 0), 9, 1)]


def test_merg_0_keeps_every_measurement_under_its_own_index_in_the_order_of_the_file():
    fo, report = reflections.prepare(array(P21, MERG_ROWS), 0.75, reflections.Options(merg=0))
    assert report.unmerged and report.anomalous_flag
    assert list(fo.indices()) == [(-1, 2, -3), (1, 2, 3), (-1, -2, -3), (1, 2, 3)]      # (0, 1, 0) is absent
    assert list(fo.data()) == [12, 10, 20, 11]
    assert report.n_merged == 4 and report.r_int is None and report.n_inconsistent == 0
    assert report.unique.size() == 2            # (1, 2, 3) and its Friedel mate
    assert reflections.friedel_classes(fo) == 1


def test_merg_1_gives_every_measurement_the_representative_of_its_class():
    fo, report = reflections.prepare(array(P21, MERG_ROWS), 0.75, reflections.Options(merg=1))
    assert report.unmerged and report.anomalous_flag and report.n_merged == 4
    assert list(fo.data()) == [12, 10, 20, 11]
    assert list(fo.indices()) == [(1, 2, 3), (1, 2, 3), (1, -2, 3), (1, 2, 3)]


def test_merg_0_omit_takes_the_measurements_of_the_index_as_written_and_merg_1_the_class():
    raw = array(P21, MERG_ROWS)
    fo, report = reflections.prepare(raw, 0.75, reflections.Options(merg=0, omit_hkl=[(1, 2, 3), (1, -2, 3)]))
    assert list(fo.data()) == [12, 20]
    assert report.n_omitted_measurements == 2 and report.omit_hkl_not_found == [(1, -2, 3)]
    fo, report = reflections.prepare(raw, 0.75, reflections.Options(merg=1, omit_hkl=[(1, 2, 3), (-1, 2, -3)]))
    assert list(fo.data()) == [20]              # the whole class of (1, 2, 3); the other index is not a representative
    assert report.omit_hkl_not_found == [(-1, 2, -3)]


def test_merg_4_merges_the_friedel_opposites_as_merg_3_does():
    for merg in (3, 4):
        fo, report = reflections.prepare(array(P21, MERG_ROWS), 0.75, reflections.Options(merg=merg))
        assert not report.anomalous_flag and not report.unmerged and fo.size() == 1
