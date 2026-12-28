"""HKLF 5 data (step T-1a, D-130, docs/findings/hklf5-abin-twst.md): the reading of the batch numbers, the groups of
lines, the filters line by line, the mixed Fc^2, the statistics and the policy.  No shelxl; what SHELXL does is in
tests/shelxl/test_hklf5.py."""

import dataclasses
import io
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import crystal

from takanawa import hklf5, job, listing, listing_values, reflections
from takanawa.shelx import insfile, policy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

P21C = crystal.symmetry(unit_cell=(7.914, 6.358, 10.858, 90, 97.5, 90), space_group_symbol="P2(1)/c")
P21 = crystal.symmetry(unit_cell=(7.914, 6.358, 10.858, 90, 97.5, 90), space_group_symbol="P2(1)")
LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)


def text(rows):
    """The lines of an HKLF 5 file from (h, k, l, Fo^2, sigma, batch) and the line 0 0 0."""
    return "\n".join(hs.hklf_line((h, k, l), fo, sg, b) for h, k, l, fo, sg, b in rows) + "\n" + hs.hklf_line((0, 0, 0), 0, 0, 0) + "\n"


def prepare(rows, cs=P21C, n_basf=None, **options):
    lines = hklf5.read(text(rows), n_basf)
    return hklf5.prepare(lines, cs, 0.71073, reflections.Options(**options))


# ---- the reading ---------------------------------------------------------------------------------------------------

def line(h, k, l, fo, sg, b, tail=""):
    return hs.hklf_line((h, k, l), fo, sg, b) + tail


END = line(0, 0, 0, 0, 0, 0)


def test_read_gives_the_lines_up_to_the_zero_line_and_their_numbers():
    lines = hklf5.read("\n".join([line(1, 2, 3, 10, 2, 1), line(-1, 0, 2, 5.5, 1.5, -2), line(1, 0, -2, 5.5, 1.5, 1),
                                  END, line(9, 9, 9, 1, 1, 1)]) + "\n")
    assert lines.hkl.tolist() == [[1, 2, 3], [-1, 0, 2], [1, 0, -2]]
    assert lines.batch.tolist() == [1, -2, 1]
    assert lines.fo.tolist() == [10.0, 5.5, 5.5] and lines.sigma.tolist() == [2.0, 1.5, 1.5]
    assert lines.number.tolist() == [1, 2, 3]
    assert lines.n_domains == 2


def test_read_stops_at_000_whatever_the_batch_number():
    lines = hklf5.read("\n".join([line(1, 2, 3, 10, 2, 1), line(0, 0, 0, 0, 0, 1), line(4, 5, 6, 1, 1, 1)]) + "\n")
    assert len(lines.batch) == 1


def test_an_empty_line_is_a_line_of_zeros_and_ends_the_data():
    assert len(hklf5.read("\n".join([line(1, 2, 3, 10, 2, 1), "", line(1, 2, 4, 10, 2, 1)]) + "\n").batch) == 1


def test_a_file_that_ends_without_the_zero_line_is_read():
    assert len(hklf5.read("\n".join([line(1, 2, 3, 10, 2, 1), line(1, 2, 4, 10, 2, 2)]) + "\n").batch) == 2


@pytest.mark.parametrize("bad", [
    line(1, 2, 3, 10, 2, 0),                                  # batch number 0
    line(1, 2, 3, 10, 2, 1)[:28],                             # no batch number (a blank field is 0)
    line(1, 2, 3, 10, 2, 1)[:20] + "  abc.de" + line(1, 2, 3, 10, 2, 1)[28:],   # not a number
    "  1  2 x3" + line(1, 2, 3, 10, 2, 1)[9:],
    line(1, 2, 3, 10, 2, 3),                                   # beyond the BASF values (n_basf = 1)
    line(1, 2, 3, 10, 2, -3),
])
def test_read_stops_at_the_lines_that_shelxl_stops_at(bad):
    with pytest.raises(hklf5.FormatError) as error:
        hklf5.read("\n".join([line(1, 2, 3, 10, 2, 1), bad, line(1, 2, 4, 10, 2, 1)]) + "\n", 1)
    assert error.value.number == 2
    assert str(error.value) == "REFLECTION       2  HAS WRONG FORMAT"
    assert error.value.lines == ["   11112222333344444444555555556666", " >>%s<< ??" % bad]


def test_a_batch_number_beyond_the_basf_values_is_not_wrong_without_a_basf_line():
    lines = hklf5.read("\n".join([line(1, 2, 3, 10, 2, 4), line(1, 2, 4, 10, 2, -3), line(1, 2, 5, 10, 2, 1)]) + "\n", None)
    assert lines.n_domains == 4


def test_read_names_what_it_does_not_read():
    with pytest.raises(hklf5.Unsupported, match="component lines.*line 2"):
        hklf5.read("\n".join([line(1, 2, 3, 10, 2, 1), line(1, 2, 4, 10, 2, -2)]) + "\n")
    with pytest.raises(hklf5.Unsupported, match="wavelength column"):
        hklf5.read(line(1, 2, 3, 10, 2, 1, "  0.7107") + "\n")
    with pytest.raises(reflections.NoData):
        hklf5.read(END + "\n")


# ---- the groups and the filters -----------------------------------------------------------------------------------

def test_groups_are_the_components_before_an_observation():
    data, report = prepare([(1, 2, 3, 100, 5, -2), (1, 2, 4, 90, 5, 1),          # a group with a component
                            (2, 1, 1, 50, 5, 2),                                  # an observation of domain 2 alone
                            (1, 1, 2, 70, 5, -3), (2, 1, 2, 60, 5, -2), (3, 1, 2, 80, 5, 1)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 4), (2, 1, 1), (3, 1, 2)]
    assert data.scale_index.tolist() == [1, 2, 1]
    assert data.offsets.tolist() == [0, 1, 1, 3]
    assert data.component_hkl.tolist() == [[1, 2, 3], [1, 1, 2], [2, 1, 2]]
    assert data.component_scale_index.tolist() == [2, 3, 2]
    assert data.n_domains == 3 and data.n_components == 3
    assert report.n_read == 3 and report.n_rejected == 0 and report.hklf5
    # the values of the components are not used: only the measurements are in fo_sq
    assert data.fo_sq.data().as_numpy_array().tolist() == [90.0, 50.0, 80.0]


def test_indices_of_the_measurements_may_repeat_and_are_not_mapped():
    data, _ = prepare([(1, 2, 3, 100, 5, 1), (-1, 2, -3, 90, 5, 1), (1, 2, 3, 80, 5, 2)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 3), (-1, 2, -3), (1, 2, 3)]


def test_the_anomalous_flag_follows_the_centre_of_the_lattice():
    assert not prepare([(1, 2, 3, 100, 5, 1)], P21C)[0].fo_sq.anomalous_flag()
    assert prepare([(1, 2, 3, 100, 5, 1)], P21)[0].fo_sq.anomalous_flag()


def test_sigma_is_the_absolute_value_and_a_sigma_of_zero_is_a_tenth_after_the_scales():
    data, _ = prepare([(1, 2, 3, 100, -5, 1), (1, 2, 4, 90, 0, 1)])
    assert data.fo_sq.sigmas().as_numpy_array().tolist() == [5.0, 0.1]
    data, _ = prepare([(1, 2, 3, 100, -5, 1), (1, 2, 4, 90, 0, 1)], hklf_scale=2.0, hklf_sigma_scale=3.0)
    assert data.fo_sq.data().as_numpy_array().tolist() == [200.0, 180.0]
    assert data.fo_sq.sigmas().as_numpy_array().tolist() == [30.0, 0.1]


def test_omit_s_replaces_an_intensity_below_half_s_sigma_of_the_measurements_only():
    data, report = prepare([(1, 2, 3, -50, 5, -2), (1, 2, 4, -9, 5, 1), (1, 2, 5, -4, 5, 1)], omit_s=-2.0)
    assert data.fo_sq.data().as_numpy_array().tolist() == [-5.0, -4.0] and report.n_clipped == 1
    data, _ = prepare([(1, 2, 4, -9, 5, 1)], omit_s=-3.0)
    assert data.fo_sq.data().as_numpy_array().tolist() == [-7.5]
    data, _ = prepare([(1, 2, 4, -9, 5, 1)], omit_s=0.0)
    assert data.fo_sq.data().as_numpy_array().tolist() == [0.0]


def test_r_sigma_is_over_the_measurements_that_are_not_absent():
    # (0, 0, 1) is absent in P2(1)/c, and its group stays: it has a component that is present
    data, report = prepare([(1, 2, 3, 10, 5, -2), (0, 0, 1, 40, 4, 1), (1, 2, 4, 20, 2, 1)])
    assert data.fo_sq.size() == 2
    assert report.r_sigma == pytest.approx((2) / 20)
    assert report.n_systematic_absences == 0


def test_an_absent_group_goes_when_the_observation_and_every_component_are_absent():
    rows = [(1, 2, 4, 100, 5, 1),
            (0, 0, 1, 50, 5, 1),                                                # absent alone: dropped
            (0, 0, 3, 50, 5, -2), (0, 0, 5, 50, 5, 1),                          # both absent: dropped
            (1, 2, 3, 50, 5, -2), (0, 0, 7, 50, 5, 1),                          # a component present: stays
            (0, 0, 9, 50, 5, -2), (1, 2, 5, 50, 5, 1)]                          # a component absent: stays
    data, report = prepare(rows)
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 4), (0, 0, 7), (1, 2, 5)]
    assert report.n_read == 5 and report.n_rejected == 2 and report.n_rejected_groups == 2
    # the line of the count is that of the absent groups before the first group that is kept (SHELXL's count)
    assert report.n_systematic_absences == 0
    assert report.n_absence_violations == 0


def test_the_count_of_absent_groups_is_that_of_the_ones_before_the_first_that_is_kept():
    rows = [(0, 0, 1, 50, 5, 1), (0, 0, 3, 50, 5, -2), (0, 0, 5, 50, 5, 1), (1, 2, 4, 100, 5, 1), (0, 0, 7, 50, 5, 1)]
    _, report = prepare(rows)
    assert report.n_systematic_absences == 2 and report.n_rejected == 3


def test_the_resolution_limits_judge_each_line():
    cell = P21C.unit_cell()
    near, far = (1, 0, 0), (6, 3, 8)                                         # d = 7.9 and 0.94
    assert cell.d(near) > 5 > 0.97 > cell.d(far)
    rows = [(*near, 100, 5, 1),                                              # in
            (*far, 100, 5, -2), (*near, 90, 5, 1),                           # a component outside: only it goes
            (*near, 80, 5, -2), (*far, 70, 5, 1),                            # the observation outside: the group goes
            (*near, 60, 5, 1)]
    data, report = prepare(rows, shel=(999.0, 1.5))
    assert [tuple(h) for h in data.fo_sq.indices()] == [near, near, near]
    # lines outside the limits are counted line by line, groups rejected group by group
    assert report.n_outside_shel == 2 and report.n_outside_omit_limit == 0
    assert report.n_read == 4 and report.n_rejected == 1 and report.n_rejected_groups == 1
    # the component inside the limits of the group that was dropped joins the next group that is kept
    assert data.offsets.tolist() == [0, 0, 0, 1] and data.component_hkl.tolist() == [list(near)]
    # OMIT's limit is judged in the same way, and counted apart from SHEL's
    data, report = prepare(rows, omit_two_theta=40.0)
    assert report.n_outside_shel == 0 and report.n_outside_omit_limit == 2
    assert data.fo_sq.size() == 3


@pytest.mark.parametrize("options", [dict(shel=(2.0, 2.0)), dict(omit_two_theta=1.0), dict(omit_hkl=[(1, 0, 0), (0, 2, 0)])],
                         ids=["shel", "omit-limit", "omit-hkl"])
def test_no_group_left_is_no_reflection_data(options):
    """SHEL, OMIT's limit or OMIT h k l take every group: SHELXL stops as for an empty file (docs/findings/cif-inputs.md, 2.3)."""
    with pytest.raises(reflections.NoData, match="NO REFLECTION DATA"):
        prepare([(1, 0, 0, 100, 5, 1), (0, 2, 0, 90, 5, 1)], **options)


def test_index_range_and_max_two_theta_are_those_of_the_lines_inside_and_present():
    data, report = prepare([(1, 2, 3, 10, 5, -2), (-4, 2, 3, 20, 5, 1), (0, 0, 11, 1, 5, 1)])
    assert report.index_range == (-4, 1, 0, 2, 3, 11)           # includes the absent line and the component
    cell = P21C.unit_cell()
    two_theta = 2 * np.degrees(np.arcsin(0.71073 / (2 * cell.d((-4, 2, 3)))))
    assert report.max_two_theta == pytest.approx(two_theta)     # not (0, 0, 11), which is absent


def test_omit_hkl_names_the_index_of_a_line_as_written():
    rows = [(1, 2, 3, 10, 5, -2), (2, 1, 1, 20, 5, 1),                       # a component with the index (1, 2, 3)
            (1, 2, 3, 30, 5, 1),                                              # an observation with it
            (-1, 2, -3, 40, 5, -2), (2, 1, 2, 50, 5, 1)]                      # an equivalent as a component
    data, report = prepare(rows, omit_hkl=[(1, 2, 3)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(2, 1, 1), (2, 1, 2)]
    assert report.n_omitted_hkl == 1 and report.n_omitted_measurements == 1 and report.n_rejected == 1
    assert report.omit_hkl_not_found == []
    # the component with the index is left out of its group; the group stays
    data, report = prepare(rows[:2] + rows[3:], omit_hkl=[(1, 2, 3)])
    assert data.component_hkl.tolist() == [[-1, 2, -3]] and data.fo_sq.size() == 2
    # an index as written in a component line matches it exactly; an equivalent index that no line has, and a
    # representative, match nothing
    data, report = prepare(rows, omit_hkl=[(-1, 2, -3)])
    assert report.omit_hkl_not_found == [] and data.n_components == 1 and data.fo_sq.size() == 3
    data, report = prepare(rows, omit_hkl=[(1, 2, -3), (-1, -2, -3), (9, 9, 9)])
    assert report.omit_hkl_not_found == [(1, 2, -3), (-1, -2, -3), (9, 9, 9)]
    assert data.n_components == 2 and data.fo_sq.size() == 3


def test_the_components_of_a_group_that_is_dropped_join_the_next_one_that_is_kept():
    # (as SHELXL leaves them in the file, found with noise-free data: OMIT of an observation, SHEL, ...)
    rows = [(1, 2, 3, 10, 5, -2), (1, 2, 4, 20, 5, 1),                       # omitted
            (2, 1, 3, 10, 5, -2), (2, 1, 4, 20, 5, 1),                       # omitted too
            (3, 1, 3, 10, 5, -2), (3, 1, 4, 20, 5, 1),
            (4, 1, 3, 10, 5, -2), (4, 1, 4, 20, 5, 1)]
    data, _ = prepare(rows, omit_hkl=[(1, 2, 4), (2, 1, 4)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(3, 1, 4), (4, 1, 4)]
    assert data.offsets.tolist() == [0, 3, 4]
    assert data.component_hkl.tolist() == [[1, 2, 3], [2, 1, 3], [3, 1, 3], [4, 1, 3]]
    # at the end of the file they join none
    data, _ = prepare(rows, omit_hkl=[(3, 1, 4), (4, 1, 4)])
    assert data.offsets.tolist() == [0, 1, 2] and data.n_components == 2


# the groups that SHELXL keeps when lines are set aside (findings, `T-1a fix`, section 2): the lines are taken in the order
# of the file, the component lines that are outside the limits or omitted are left out alone, and a group is the component
# lines that are left, since the last observation line, and the observation line

def test_the_components_of_a_group_that_was_dropped_make_an_absent_observation_a_group_that_stays():
    # A = a component (1, 2, 4) and an observation (1, 2, 5) that is omitted; B = an observation (0, 0, 1) that is absent
    rows = [(1, 2, 3, 100, 5, 1), (1, 2, 4, 10, 6, -2), (1, 2, 5, 20, 7, 1), (0, 0, 1, 30, 8, 1), (2, 1, 1, 40, 9, 1)]
    data, report = prepare(rows, omit_hkl=[(1, 2, 5)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 3), (0, 0, 1), (2, 1, 1)]
    assert data.offsets.tolist() == [0, 0, 1, 1] and data.component_hkl.tolist() == [[1, 2, 4]]
    # the measurement of B is its last line that is not absent, the component: its index, Fo^2 and sigma
    assert data.labels.tolist() == [[1, 2, 3], [1, 2, 4], [2, 1, 1]]
    assert data.fo_sq.data().as_numpy_array().tolist() == [100.0, 10.0, 40.0]
    assert data.fo_sq.sigmas().as_numpy_array().tolist() == [5.0, 6.0, 9.0]
    assert report.n_read == 4 and report.n_rejected == 1 and report.n_systematic_absences == 0
    # R(sigma) leaves out the measurement whose observation line is absent
    assert report.r_sigma == pytest.approx((5 + 9) / (100 + 40))
    assert report.n_omitted_hkl == 1 and report.n_omitted_measurements == 1


def test_the_first_group_that_can_be_kept_takes_the_components_that_a_dropped_group_left():
    rows = [(1, 2, 3, 100, 5, 1),
            (1, 2, 4, 10, 6, -2), (1, 2, 5, 20, 7, 1),                       # omitted observation
            (1, 1, 4, 11, 6, -2), (1, 1, 5, 21, 7, 1),                       # omitted observation
            (0, 0, 1, 30, 8, 1),                                             # absent: takes both components
            (0, 0, 3, 31, 8, 1),                                             # absent: nothing left, dropped
            (2, 1, 1, 40, 9, 1)]
    data, report = prepare(rows, omit_hkl=[(1, 2, 5), (1, 1, 5)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 3), (0, 0, 1), (2, 1, 1)]
    assert data.component_hkl.tolist() == [[1, 2, 4], [1, 1, 4]] and data.offsets.tolist() == [0, 0, 2, 2]
    assert data.labels.tolist() == [[1, 2, 3], [1, 1, 4], [2, 1, 1]]
    assert data.fo_sq.data().as_numpy_array().tolist() == [100.0, 11.0, 40.0]
    assert report.n_read == 6 and report.n_rejected == 3 and report.n_systematic_absences == 0


def test_the_absent_groups_before_the_first_group_that_is_kept_are_counted_with_the_components_that_are_left():
    # a component that is omitted is left out of its line, so the observation that follows it is alone and absent
    rows = [(1, 2, 3, 10, 6, -2), (0, 0, 1, 30, 8, 1), (1, 2, 4, 100, 5, 1)]
    data, report = prepare(rows, omit_hkl=[(1, 2, 3)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 4)] and data.n_components == 0
    assert report.n_systematic_absences == 1 and report.n_rejected == 1
    # an absent group, a group whose observation is omitted, and an absent group that takes its component
    rows = [(0, 0, 3, 31, 8, 1), (1, 1, 4, 11, 6, -2), (1, 1, 5, 21, 7, 1), (0, 0, 1, 31, 8, 1)]
    data, report = prepare(rows, omit_hkl=[(1, 1, 5)])
    assert [tuple(h) for h in data.fo_sq.indices()] == [(0, 0, 1)] and data.labels.tolist() == [[1, 1, 4]]
    assert report.n_systematic_absences == 1 and report.n_rejected == 2


def test_the_absent_groups_before_the_first_one_kept_are_the_violations_of_the_absences_that_are_strong():
    # (0, 0, 1), (0, 0, 3): absent; I >= 3 sigma(I) of the observation line counts and is listed, as written
    rows = [(0, 0, 1, 14.9, 5, 1),                                            # 14.9 < 15: not a violation
            (0, 0, 3, 15.0, 5, 1), (1, 2, 3, 500, 5, -2), (0, 0, 5, 500, 5, 1),     # kept (a component present)
            (0, 0, 7, 500, 5, 1),                                              # absent but after the first kept
            (1, 2, 4, 100, 5, 1)]
    _, report = prepare(rows[:2] + [rows[5]])
    assert report.n_systematic_absences == 2 and report.n_absence_violations == 1
    assert report.violation_rows == [(1, 0, 0, 3, 15.0, 5.0)]
    _, report = prepare(rows)
    assert report.n_systematic_absences == 2 and report.n_absence_violations == 1
    # a strong component does not count: the line of the observation does
    _, report = prepare([(0, 0, 3, 500, 5, -2), (0, 0, 5, 1, 5, 1), (1, 2, 4, 100, 5, 1)])
    assert report.n_systematic_absences == 1 and report.n_absence_violations == 0


def test_a_component_outside_the_limits_leaves_an_absent_group_with_nothing():
    far = (6, 3, 8)
    assert P21C.unit_cell().d(far) < 0.97
    rows = [(1, 2, 3, 100, 5, 1), (*far, 10, 6, -2), (1, 2, 5, 20, 7, 1), (0, 0, 1, 30, 8, 1), (2, 1, 1, 40, 9, 1)]
    data, report = prepare(rows, shel=(999.0, 1.5), omit_hkl=[(1, 2, 5)])
    # the observation (1, 2, 5) is omitted, the component outside is left out alone: the absent group has no line left
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 3), (2, 1, 1)] and data.n_components == 0
    assert report.n_rejected == 2 and report.n_systematic_absences == 0


def test_an_observation_outside_the_limits_leaves_its_components_for_the_next_group_as_well():
    near, far = (1, 2, 4), (6, 3, 8)
    rows = [(1, 2, 3, 100, 5, 1), (*near, 10, 6, -2), (*far, 20, 7, 1), (0, 0, 1, 30, 8, 1), (2, 1, 1, 40, 9, 1)]
    data, report = prepare(rows, shel=(999.0, 1.5))
    assert data.labels.tolist() == [[1, 2, 3], list(near), [2, 1, 1]] and report.n_rejected == 1
    assert data.offsets.tolist() == [0, 0, 1, 1]


def test_omit_h_k_l_leaves_a_group_alone_whose_observation_is_absent_when_a_component_is_not():
    # the measurement of the group is its component (the observation is absent): OMIT names the measurement's index
    rows = [(1, 2, 3, 100, 5, 1), (1, 2, 4, 10, 6, -2), (0, 0, 1, 30, 8, 1), (2, 1, 1, 40, 9, 1)]
    data, report = prepare(rows, omit_hkl=[(0, 0, 1)])
    assert data.fo_sq.size() == 3 and report.n_rejected == 0 and report.omit_hkl_not_found == []
    data, report = prepare(rows, omit_hkl=[(1, 2, 4)])
    # the component is left out of its line: nothing but an absent observation is left
    assert data.fo_sq.size() == 2 and report.n_rejected == 1
    # an absent observation alone that is also omitted is dropped as absent
    data, report = prepare([(0, 0, 1, 30, 8, 1), (1, 2, 3, 100, 5, 1)], omit_hkl=[(0, 0, 1)])
    assert data.fo_sq.size() == 1 and report.n_systematic_absences == 1 and report.n_omitted_measurements == 0


def test_the_measurement_is_the_last_line_of_its_group_that_is_not_absent():
    rows = [(1, 2, 3, 100, 5, 1),
            (1, 2, 4, 11, 6, -2), (1, 2, 5, 12, 7, -2), (0, 0, 1, 30, 8, 1),     # the last component
            (0, 0, 3, 13, 8, -2), (1, 1, 4, 14, 9, -2), (0, 0, 5, 31, 8, 1),     # a component that is not absent, not last
            (0, 0, 7, 15, 8, -2), (0, 0, 9, 32, 8, 1)]                            # all absent: dropped
    data, report = prepare(rows)
    assert data.labels.tolist() == [[1, 2, 3], [1, 2, 5], [1, 1, 4]]
    assert data.fo_sq.data().as_numpy_array().tolist() == [100.0, 12.0, 14.0]
    assert data.fo_sq.sigmas().as_numpy_array().tolist() == [5.0, 7.0, 9.0]
    # fo_sq itself keeps the index of the observation line (which is what the line of the measurement is for Fc^2)
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 2, 3), (0, 0, 1), (0, 0, 5)]
    assert data.scale_index.tolist() == [1, 1, 1] and data.offsets.tolist() == [0, 0, 2, 4]
    assert report.n_rejected == 1


def test_the_numbers_of_the_lines_that_are_kept():
    # (the lines are numbered from 0: the line numbers of the file less one)
    rows = [(1, 2, 3, 100, 5, -2), (1, 2, 4, 90, 5, 1),                       # 0, 1
            (6, 3, 8, 70, 5, -2), (2, 1, 1, 60, 5, 1),                        # 2 is outside: left out; 3
            (1, 1, 4, 50, 5, -3), (1, 1, 5, 40, 5, 1),                        # 4, 5 (omitted)
            (3, 1, 3, 30, 5, -2), (3, 1, 4, 20, 5, 1)]                        # 6, 7
    data, _ = prepare(rows, shel=(999.0, 1.5), omit_hkl=[(1, 1, 5)])
    assert data.measurement_lines.tolist() == [1, 3, 7]
    assert data.component_lines.tolist() == [0, 4, 6]
    assert data.offsets.tolist() == [0, 1, 1, 3]
    assert data.labels.tolist() == [[1, 2, 4], [2, 1, 1], [3, 1, 4]]


def test_omit_hkl_with_an_observation_that_is_absent_does_not_leave_a_group_with_nothing():
    # the group's only component is the omitted line: with an absent observation the group is dropped as absent
    rows = [(1, 2, 3, 10, 5, -2), (0, 0, 1, 20, 5, 1), (1, 2, 4, 30, 5, 1)]
    data, report = prepare(rows, omit_hkl=[(1, 2, 3)])
    assert data.fo_sq.size() == 1 and report.n_rejected == 1


def test_no_data_left_is_no_reflection_data():
    """Where only absent reflections are left SHELXL stops as for an empty file (tests/shelxl/test_cif_inputs.py)."""
    with pytest.raises(reflections.NoData, match="NO REFLECTION DATA"):
        prepare([(0, 0, 1, 50, 5, 1)])


# ---- the statistics ---------------------------------------------------------------------------------------------------

def test_the_statistics_count_the_lines_of_the_first_domain_with_a_basf_and_all_lines_without():
    data, _ = prepare([(1, 2, 3, 10, 5, -2), (1, 2, 4, 20, 5, 1),
                       (2, 1, 3, 10, 5, -1), (2, 1, 4, 20, 5, 2),
                       (-1, 2, -3, 10, 5, 1), (0, 0, 1, 20, 5, -2), (0, 0, 3, 20, 5, 1)])
    first = hklf5.statistics_set(data, P21C, 1)
    every = hklf5.statistics_set(data, P21C, None)
    # |batch| = 1: (1, 2, 4), (2, 1, 3), (-1, 2, -3) which is (1, 2, 3)'s class; the absent lines are not counted
    assert sorted(tuple(h) for h in first.indices()) == sorted([(1, 2, 4), (2, 1, 3), (1, 2, 3)])
    assert first.size() == 3 and every.size() == 4


def test_the_statistics_of_a_lattice_without_a_centre_keep_the_friedel_opposites_apart():
    data, _ = prepare([(1, 2, 3, 10, 5, 1), (-1, -2, -3, 20, 5, 1), (-1, 2, -3, 20, 5, 1)], cs=P21)
    assert hklf5.statistics_set(data, P21, None).size() == 2          # (1,2,3) = (-1,2,-3); (-1,-2,-3)


def test_n_f_of_the_su_counts_the_unique_indices_of_the_lines_of_the_statistics_with_friedel_opposites_as_one():
    data, _ = prepare([(1, 2, 3, 10, 5, 1), (-1, -2, -3, 20, 5, 1), (-1, 2, -3, 20, 5, 1), (1, 2, 5, 20, 5, -2), (2, 2, 5, 20, 5, 2)],
                      cs=P21)
    # |batch| = 1 (a BASF): (1,2,3), (-1,-2,-3) and (-1,2,-3) are one class when Friedel opposites are taken as one
    assert hklf5.n_f(data, P21, 1) == 1
    # all the lines (no BASF): the lines of batch 2 too, one more class each (the component (1,2,5) and the observation (2,2,5))
    assert hklf5.n_f(data, P21, None) == 3
    # a centrosymmetric group: Friedel opposites are equivalent anyway
    data, _ = prepare([(1, 2, 3, 10, 5, 1), (-1, -2, -3, 20, 5, 1), (1, 2, 4, 20, 5, 1)])
    assert hklf5.n_f(data, P21C, None) == 2


def test_the_statistics_of_the_component_k_count_the_lines_of_the_batch_k_of_either_sign():
    data, _ = prepare([(1, 2, 3, 10, 5, -2), (1, 2, 4, 20, 5, 1),
                       (2, 1, 3, 10, 5, -1), (2, 1, 4, 20, 5, 2),
                       (-1, 2, -3, 10, 5, 1), (0, 0, 1, 20, 5, -2), (0, 0, 3, 20, 5, 1), (2, 3, 4, 20, 5, 2)])
    second = hklf5.statistics_set(data, P21C, 2)
    # |batch| = 2: the components (1, 2, 3) and (0, 0, 1) [absent: not counted] and the observations (2, 1, 4), (2, 3, 4)
    assert sorted(tuple(h) for h in second.indices()) == sorted([(1, 2, 3), (2, 1, 4), (2, 3, 4)])
    assert hklf5.twst_lines(data, 2) == 4 and hklf5.twst_lines(data, 3) == 0
    assert hklf5.n_f(data, P21C, 2) == 3


def test_a_component_of_three_domains_with_measurements_of_other_batches_is_not_accepted():
    data, _ = prepare([(1, 2, 3, 10, 5, -3), (1, 2, 4, 20, 5, -2), (2, 1, 4, 20, 5, 1), (2, 1, 5, 20, 5, 2), (2, 2, 5, 20, 5, 3)])
    assert data.n_domains == 3
    assert hklf5.twst_not_verified(data, None) is None and hklf5.twst_not_verified(data, 1) is None
    assert "TWST 2" in hklf5.twst_not_verified(data, 2) and "TWST 3" in hklf5.twst_not_verified(data, 3)
    # observations of the batch 1 only (composites with components of the other batches): nothing is refused
    data, _ = prepare([(1, 2, 3, 10, 5, -3), (1, 2, 4, 20, 5, -2), (2, 1, 4, 20, 5, 1), (2, 3, 4, 20, 5, 1)])
    assert hklf5.twst_not_verified(data, 2) is None and hklf5.twst_not_verified(data, 3) is None
    # two domains: the observations of the batch 2 are counted (compared with SHELXL: synthetic data and COD)
    data, _ = prepare([(1, 2, 4, 20, 5, -2), (2, 1, 4, 20, 5, 1), (2, 1, 5, 20, 5, 2)])
    assert data.n_domains == 2 and hklf5.twst_not_verified(data, 2) is None


def test_d_min_is_the_highest_resolution_of_all_the_lines_the_components_included():
    data, _ = prepare([(1, 2, 3, 10, 5, 1), (9, 6, 9, 20, 5, -2), (2, 1, 2, 20, 5, 1)])
    observations = min(P21C.unit_cell().d(h) for h in ((1, 2, 3), (2, 1, 2)))
    assert data.fo_sq.d_min() == pytest.approx(observations)
    assert data.d_min() == pytest.approx(P21C.unit_cell().d((9, 6, 9))) and data.d_min() < data.fo_sq.d_min()


def test_groups_with_two_components_of_the_first_domain_and_an_observation_of_another_are_named():
    data, _ = prepare([(1, 2, 3, 10, 5, -1), (2, 1, 3, 10, 5, -1), (2, 1, 4, 20, 5, 2),         # the form that is named
                       (1, 2, 4, 10, 5, -1), (3, 1, 4, 20, 5, 2),                              # one component: not
                       (1, 2, 5, 10, 5, -1), (2, 1, 5, 10, 5, -1), (3, 1, 5, 20, 5, 1)])      # the observation of the first domain: not
    assert data.groups_not_verified() == (1, 3)
    data, _ = prepare([(1, 2, 4, 10, 5, -1), (3, 1, 4, 20, 5, 2), (1, 2, 5, 10, 5, 1)])
    assert data.groups_not_verified() is None


# ---- the mixed Fc^2 -------------------------------------------------------------------------------------------------

def present(synth):
    """The synthetic structure's indices without the systematically absent ones."""
    from cctbx import miller
    from cctbx.array_family import flex
    cs = synth.xs.crystal_symmetry()
    st = miller.set(cs, flex.miller_index(synth.indices), anomalous_flag=False)
    flags = np.asarray(st.sys_absent_flags().data().as_numpy_array(), dtype=bool)
    return dataclasses.replace(synth, indices=[h for h, a in zip(synth.indices, flags) if not a])


@pytest.fixture(scope="module")
def synth():
    return present(hs.structure("P 1 21/c 1", seed=7, d_min=1.3, cell=(7.914, 6.358, 10.858, 90.0, 97.5, 90.0)))


def run(tmp_path, synth, ins, lines, name="x"):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text("\n".join(lines) + "\n")
    return job.refine_files(tmp_path / (name + ".ins"), tmp_path / (name + ".hkl"), tmp_path / (name + ".res"), strict=True)


def survives(synth, group):
    """False for a group that the systematic absences drop: the observation and all its components absent."""
    from cctbx import miller
    from cctbx.array_family import flex
    cs = synth.xs.crystal_symmetry()
    flags = np.asarray(miller.set(cs, flex.miller_index([tuple(h) for h, _ in group]),
                                  anomalous_flag=False).sys_absent_flags().data().as_numpy_array(), dtype=bool)
    return not flags.all()


def mixture(synth, groups, scale_of):
    """Sum of s |F|^2 over the lines of each group."""
    every = sorted({tuple(h) for g in groups for h, _ in g})
    f2 = dict(zip(every, hs.intensities(synth, every)))
    return np.array([sum(scale_of(b) * f2[tuple(h)] for h, b in g) for g in groups])


@pytest.mark.parametrize("form", ["components negative then observation", "reversed: component -1 and observation 2",
                                  "three domains", "no BASF", "no BASF, three domains", "one domain with components"])
def test_calculated_intensity_is_the_sum_over_the_lines_of_the_group_of_their_scale_times_their_own_F2(
        tmp_path, synth, form):
    idx = synth.indices[:60]
    law2 = lambda h: hs.apply_law(LAW2, h)
    law3 = lambda h: hs.apply_law(LAW3, h)
    basf = [0.3]
    if form.startswith("components"):
        groups = [[(law2(h), -2), (h, 1)] for h in idx[:30]] + [[(h, 1)] for h in idx[30:45]] + [[(law2(h), 2)] for h in idx[45:]]
    elif form.startswith("reversed"):
        groups = [[(h, -1), (law2(h), 2)] for h in idx[:30]] + [[(h, 1)] for h in idx[30:45]] + [[(law2(h), 2)] for h in idx[45:]]
    elif form == "three domains":
        basf = [0.3, 0.2]
        groups = [[(law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:30]] + [[(law3(h), 3)] for h in idx[30:50]] \
            + [[(law2(h), -2), (h, 1)] for h in idx[50:]]
    elif form == "no BASF":
        basf = None
        groups = [[(law2(h), -2), (h, 1)] for h in idx[:30]] + [[(law2(h), 2)] for h in idx[30:]]
    elif form == "one domain with components":
        # N = 1: SHELXL adds the components with the scale 1 (the findings, `T-1a fix`, section 1)
        basf = None
        groups = [[(law2(h), -1), (law3(h), -1), (h, 1)] for h in idx[:30]] + [[(h, 1)] for h in idx[30:]]
    else:
        basf = None
        groups = [[(law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:30]] + [[(law3(h), 3)] for h in idx[30:]]
    groups = [g for g in groups if survives(synth, g)]
    n = max(abs(b) for g in groups for _, b in g)
    x = basf if basf is not None else [1.0 / n] * (n - 1)
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    lines = hs.raw_lines(synth, groups, scale_of, absolute=1.0)
    ins = hs.ins_for(synth, basf=basf).replace("FVAR 1.0", "FVAR 1.0001")
    result = run(tmp_path, synth, ins, lines)
    refinement = result.refinement
    assert refinement.hklf5 is not None and refinement.fo_sq.size() == len(groups)
    assert len(refinement.twin_fractions) == max(n - 1, 1) and bool(basf) == refinement.twin_fractions[0].grad
    calculated = np.array(refinement.ls.fc_sq.data().as_numpy_array())
    assert calculated == pytest.approx(mixture(synth, groups, scale_of), rel=1e-6, abs=1e-6)
    # the number of parameters: BASF counts when it is written, a fixed 1/N (or the 0 of one domain) does not
    assert result.final.n_parameters == 7 * 4 + 1 + (len(basf) if basf is not None else 0)
    # the data are the model's own: R1 and wR2 are 0 at the scale of the model
    assert result.final.r1_all < 2e-4 and result.final.wr2 < 2e-3


def test_a_measurement_that_is_a_single_line_with_a_composite_scale_has_no_components(tmp_path, synth):
    idx = synth.indices[:20]
    groups = [[(h, 1)] for h in idx] + [[(hs.apply_law(LAW2, h), 2)] for h in idx]
    groups = [g for g in groups if survives(synth, g)]
    scale_of = lambda b: 0.7 if b == 1 else 0.3
    lines = hs.raw_lines(synth, groups, scale_of, absolute=1.0)
    result = run(tmp_path, synth, hs.ins_for(synth, basf=[0.3]).replace("FVAR 1.0", "FVAR 1.0001"), lines)
    assert result.refinement.hklf5.n_components == 0
    assert np.array(result.refinement.ls.fc_sq.data().as_numpy_array()) == pytest.approx(mixture(synth, groups, scale_of))


# ---- the job and the policy ------------------------------------------------------------------------------------------

def small_input(synth, **kw):
    lines, _ = hs.hklf5(synth, [LAW2], [0.3], noise=0.0)
    ins = hs.ins_for(synth, basf=kw.pop("basf", [0.3]), **kw).replace("FVAR 1.0", "FVAR 0.99")
    return ins, lines


def run_job(tmp_path, ins, lines, name="x"):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text("\n".join(lines) + "\n")
    stream = io.StringIO()
    job.run(str(tmp_path / name), threads=1, stream=stream)
    return stream.getvalue(), (tmp_path / (name + ".lst")).read_text(encoding="latin-1")


def stars(output):
    return [line.strip() for line in output.splitlines() if line.strip().startswith("**")]


def test_the_run_of_hklf5_data_has_the_lines_of_unmerged_data(tmp_path, synth):
    ins, lines = small_input(synth)
    out, lst = run_job(tmp_path, ins, lines)
    assert "** MERG code changed to 0 for compatibility with HKLF and BASF parameters **" in out
    assert "Data:" not in out and "Systematic absence violations:" not in out
    assert "Unique reflections, of which" not in lst and "Inconsistent equivalents" not in lst
    assert "Friedel opposites" not in lst
    assert "Data suppressed,     R(sigma) =" in lst
    assert "Reflection statistics for twin component 1 only (TWST 1 set)" in lst
    # the line of the Fourier merging is written (step T-1b), and nothing is named as left out
    assert re.search(r" R1 = +\d\.\d{4} for +\d+ unique reflections after merging for Fourier", out)
    assert "Highest peak" not in out            # (no FMAP)
    res = (tmp_path / "x.res").read_text()
    assert "HKLF 5" in res and "BASF   0.30000" in res
    # the .fcf is LIST 4 for the LIST 4 of this input, one row for each measurement
    fcf = (tmp_path / "x.fcf").read_text()
    assert "_shelx_refln_list_code          4" in fcf
    assert not any("yet" in line for line in stars(out))


def test_without_a_basf_the_statistics_are_those_of_all_the_twin_components(tmp_path, synth):
    ins, lines = small_input(synth, basf=None)
    out, lst = run_job(tmp_path, ins, lines)
    assert "Reflection statistics for all twin components combined (TWST 0 set)" in lst
    assert "BASF" not in (tmp_path / "x.res").read_text()


def test_merg_0_is_not_changed_and_says_nothing(tmp_path, synth):
    ins, lines = small_input(synth, extra_lines=["MERG 0"])
    out, lst = run_job(tmp_path, ins, lines)
    assert "MERG code changed" not in out and "MERG code changed" not in lst
    for merg in (1, 2, 3, 4):
        out, lst = run_job(tmp_path, small_input(synth, extra_lines=["MERG %d" % merg])[0], lines)
        assert "** MERG code changed to 0 for compatibility with HKLF and BASF parameters **" in lst


def test_a_fmap_makes_the_peaks_of_the_difference_map(tmp_path, synth):
    ins, lines = small_input(synth, extra_lines=["FMAP 2", "PLAN 5"])
    out, lst = run_job(tmp_path, ins, lines)
    assert any(row.startswith(" Highest peak") for row in out.splitlines())
    assert any(row.startswith(" Deepest hole") for row in out.splitlines())
    assert "Electron density synthesis" in lst and "Q1" in (tmp_path / "x.res").read_text()
    assert not any("yet" in line for line in stars(out))


def test_a_twin_is_illegal_with_hklf5_whatever_it_is(tmp_path, synth):
    ins, lines = small_input(synth)
    for twin in ("TWIN", "TWIN -1 0 0 0 -1 0 0 0 -1", "TWIN 1 0 0 0 -1 0 0 0 -1 2"):
        out, lst = run_job(tmp_path, small_input(synth, twin=twin)[0], lines)
        assert stars(out)[-1] == "** ILLEGAL TWIN/HKLF COMBINATION **"
        assert " Read instructions and data" in out and "Operators for generating equivalent atoms" in lst
        assert "Reflections read" not in lst


def test_a_line_that_shelxl_stops_at_is_written_with_the_ruler(tmp_path, synth):
    ins, lines = small_input(synth)
    bad = list(lines)
    bad[10] = bad[10][:28] + "   0"
    out, lst = run_job(tmp_path, ins, bad)
    for output in (out, lst):
        rows = output.splitlines()
        i = rows.index("   11112222333344444444555555556666")
        assert rows[i + 1] == " >>" + bad[10] + "<< ??"
        assert rows[i + 3] == " ** REFLECTION      11  HAS WRONG FORMAT **"
    assert (tmp_path / "x.res").read_text() == ""


def test_more_basf_than_domains_less_one_is_refused(tmp_path, synth):
    ins, lines = small_input(synth, basf=[0.3, 0.2])
    out, _ = run_job(tmp_path, ins, lines)
    assert any("more BASF values (2) than the domains of the HKLF 5 data less one (1" in line for line in stars(out))


def test_one_basf_value_is_too_many_for_one_domain(tmp_path, synth):
    # SHELXL runs it (the BASF is one more parameter); D-130 refuses it, with or without lines of components
    groups = [[(hs.apply_law(LAW2, h), -1), (h, 1)] for h in synth.indices[:40]]
    lines = hs.raw_lines(synth, groups, lambda b: 1.0, absolute=0.98)
    out, _ = run_job(tmp_path, hs.ins_for(synth, basf=[0.1]).replace("FVAR 1.0", "FVAR 0.99"), lines)
    assert any("more BASF values (1) than the domains of the HKLF 5 data less one (0" in line for line in stars(out))


def test_hklf5_data_with_a_batch_number_beyond_the_basf_values_stop_as_shelxl_does(tmp_path, synth):
    lines, _ = hs.hklf5(synth, [LAW2, LAW3], [0.3, 0.2], noise=0.0)
    out, _ = run_job(tmp_path, hs.ins_for(synth, basf=[0.3]).replace("FVAR 1.0", "FVAR 0.99"), lines)
    assert any("HAS WRONG FORMAT" in line for line in stars(out))


def test_a_file_that_ends_with_components_is_refused_in_takanawas_words(tmp_path, synth):
    ins, lines = small_input(synth)
    out, _ = run_job(tmp_path, ins, lines[:-1] + [hs.hklf_line((1, 0, 2), 5.0, 1.0, -2), lines[-1]])
    assert any("end with component lines" in line for line in stars(out))


def check(ins_text):
    return policy.check(insfile.read(ins_text))


def ins_with(synth, *extra, **kw):
    return hs.ins_for(synth, hklf=kw.pop("hklf", "HKLF 5"), basf=kw.pop("basf", [0.3]), extra_lines=extra, **kw)


def test_policy_takes_hklf5_at_l_s_0_and_names_nothing_it_does_not_write(synth):
    # the .fcf, the difference map and the merged R1 are written (step T-1b): no warning about them, with or without FMAP
    for extra in ((), ("FMAP 2", "PLAN 5")):
        verdict = check(ins_with(synth, *extra))
        assert verdict.errors == []
        assert not [w for w in verdict.warnings if "HKLF 5" in w]


def test_policy_takes_every_merg_for_hklf5_and_no_other_value(synth):
    for merg in (0, 1, 2, 3, 4):
        verdict = check(ins_with(synth, "MERG %d" % merg))
        assert verdict.errors == [] and not any("MERG 3" in w for w in verdict.warnings)
    assert check(ins_with(synth, "MERG 5")).errors == ["takanawa does not support MERG 5 yet"]


def test_policy_still_refuses_merg_0_with_hklf4_and_a_basf_without_a_twin(synth):
    assert "takanawa does not support MERG 0 yet" in check(ins_with(synth, "MERG 0", hklf="HKLF 4", basf=None)).errors
    assert "BASF without TWIN: batch scales are not supported" in check(ins_with(synth, hklf="HKLF 4")).errors


@pytest.mark.parametrize("extra,message", [
    (("SUMP 1 0.01 1 2",), "takanawa does not support SUMP with HKLF 5 yet"),
    (("EADP N1 N3",), "takanawa does not support EADP with HKLF 5 yet"),
    (("EXYZ N1 N3",), "takanawa does not support EXYZ with HKLF 5 yet"),
    (("SAME N1 N3",), "takanawa does not support SAME with HKLF 5 yet"),
    (("CHIV 0 0.1 N1",), "takanawa does not support CHIV with HKLF 5 yet"),
    (("XNPD 0.001",), "takanawa does not support XNPD with HKLF 5 yet"),
    (("FREE N1 C2",), "takanawa does not support FREE with HKLF 5 yet"),
    (("BIND N1 C2",), "takanawa does not support BIND with HKLF 5 yet"),
    (("CONN 3",), "takanawa does not support CONN with HKLF 5 yet"),
    (("DEFS 0.02",), "takanawa does not support DEFS with HKLF 5 yet"),
    (("HFIX 23 C2",), "takanawa does not support HFIX with HKLF 5 yet"),
    (("RESI 1",), "takanawa does not support RESI with HKLF 5 yet"),
    (("EQIV $1 -x, y, z", "DFIX 2.0 0.02 N1 C2_$1"), "takanawa does not support DFIX with equivalent atoms or elements ($) with HKLF 5 yet"),
    (("DFIX -21 0.02 N1 S4",), "takanawa does not support DFIX with a negative target that is a free variable with HKLF 5 yet"),
    (("AFIX 66",), "takanawa does not support AFIX 66 with HKLF 5 yet"),
    (("AFIX 6",), "takanawa does not support AFIX 6 with HKLF 5 yet"),
    (("AFIX 9",), "takanawa does not support AFIX 9 with HKLF 5 yet"),
    (("AFIX 93", "AFIX 0"), "takanawa does not support AFIX 93 with HKLF 5 yet"),
])
def test_policy_does_not_combine_hklf5_with_what_was_not_compared(synth, extra, message):
    text = ins_with(synth, *extra, ls=15).replace("SFAC C N O S", "SFAC C N O S H").replace("UNIT 4 4 4 4", "UNIT 4 4 4 4 4")
    assert any(error.startswith(message) for error in check(text).errors), check(text).errors


@pytest.mark.parametrize("extra", [
    (), ("DFIX 5.5 0.02 N1 S4",), ("DANG 5.5 0.02 N1 S4",), ("SADI 0.02 N5 O6 C2 S4",), ("SIMU 0.04 0.08 1.7 N1 C2 N3",),
    ("ISOR 0.1 0.2 O6 N7",), ("DELU 0.01 0.01 N1 C2",), ("RIGU 0.004 0.004 N1 C2",), ("FLAT N1 C2 N3 S4",),
    # the targets that are a free variable (21 is FVAR 2, 21.5 is 1.5 times it) or negative (an anti-bump DFIX), compared at L.S. 15
    ("DFIX 21 0.02 N1 S4",), ("DFIX 21.5 0.02 N1 S4",), ("DANG 21 0.04 N1 S4",), ("DFIX -5.6 0.02 N1 S4",), ("DANG -5.5 0.04 N1 S4",),
    ("DFIX 21 0.02 N1 N5 N1 N7 N5 N7",), ("DANG -21 0.04 N1 S4",),
    ("DAMP 5 0.5",), ("DAMP 0.7 15",), ("DAMP 1 5",), ("DAMP 5",), ("DAMP",), ("DAMP 0 15",),
    ("AFIX 43", "AFIX 0"), ("AFIX 137", "AFIX 0"), ("AFIX 13", "AFIX 0"), ("AFIX 147", "AFIX 0"), ("AFIX 33", "AFIX 0"),
    ("AFIX 23", "AFIX 0"), ("AFIX 0",), ("PART 1", "PART 0"),
    ("MERG 0",), ("EQIV $1 -x, y, z",), ("OMIT 1 1 1",), ("SHEL 20 0.8",), ("OMIT -3 50",), ("WGHT 0.1 0.2",), ("BOND",), ("MORE 1",), ("TEMP -100",),
])
def test_policy_takes_what_was_compared_with_hklf5_at_l_s_15(synth, extra):
    assert check(ins_with(synth, *extra, ls=15)).errors == []


@pytest.mark.parametrize("extra,ls", [
    (("EXTI 0.01",), 15), (("EXTI",), 15), (("EXTI 0.01", "DFIX 5.5 0.02 N1 S4"), 15), (("EXTI 0.01", "AFIX 43", "AFIX 0"), 15),
    (("EXTI 0.01", "FMAP 2", "PLAN 5"), 15), (("EXTI 0.01", "FMAP 2 53"), 15), (("EXTI 0.01", "DAMP 5 0.5"), 15),
    (("EXTI 0.01",), 0),
])
def test_policy_takes_exti_with_hklf5_data_where_the_forms_were_compared(synth, extra, ls):
    """EXTI with HKLF 5 data (step T-1c): with and without a BASF, at L.S. 0 (the osf of the input is not 1.0) and 15, and an FMAP 2 that
    has numbers after the code (COD 2023478 and 2022814 have `fmap 2 53`: the grid is automatic and warned about, as without EXTI)."""
    for basf in ([0.3], None):
        text = ins_with(synth, *extra, ls=ls, basf=basf).replace("FVAR 1.0", "FVAR 0.8")
        assert check(text).errors == [], (extra, basf, check(text).errors)


@pytest.mark.parametrize("extra,message", [
    (("EXTI 0.01", "SUMP 1 0.01 1 2"), "takanawa does not support SUMP with HKLF 5 yet"),
    (("EXTI 0.01", "SAME N1 N3"), "takanawa does not support SAME with HKLF 5 yet"),
    (("EXTI 0.01", "EXTI 0.02"), "EXTI: expected one instruction"),
    (("EXTI 0.01", "SWAT"), "EXTI and SWAT may not be used together"),
    (("EXTI 0.01", "AFIX 66", "AFIX 0"), "takanawa does not support AFIX 66 with HKLF 5 yet"),
    (("EXTI 0.01", "AFIX 138", "AFIX 0"), "EXTI with AFIX 138 is not verified yet"),
    (("EXTI 0.01", "AFIX 13", "AFIX 0", "AFIX 33", "AFIX 0"), "EXTI with AFIX 13 and AFIX/HFIX 33/83/147/163 is not verified yet"),
])
def test_policy_refuses_exti_with_hklf5_data_in_the_forms_that_were_not_compared(synth, extra, message):
    text = ins_with(synth, *extra, ls=15)
    assert any(error.startswith(message) for error in check(text).errors), check(text).errors


def test_policy_does_not_take_exti_at_l_s_0_with_an_osf_of_one_for_hklf5_data(synth):
    # shelxl estimates an osf of 1.0 (single precision) at L.S. 0, which takanawa does not reproduce (I-25)
    errors = check(ins_with(synth, "EXTI 0.01", ls=0)).errors
    assert any("EXTI with L.S. 0 and an overall scale factor" in error for error in errors), errors


def test_policy_takes_hklf5_at_l_s_15_and_cgls(synth):
    # (CGLS with HKLF 5: conjugate gradients, compared with SHELXL, docs/findings/cgls.md)
    assert check(ins_with(synth, ls=15)).errors == []
    assert check(ins_with(synth, "CGLS 3", ls=0)).errors == []
    assert check(ins_with(synth, "CGLS 3", "EXTI 0.01", ls=0).replace("FVAR 1.0", "FVAR 0.8")).errors == []
    # (SWAT with HKLF 5: docs/findings/swat.md)
    assert check(ins_with(synth, "SWAT", ls=15)).errors == []
    assert check(ins_with(synth, "SWAT", ls=0).replace("FVAR 1.0", "FVAR 0.8")).errors == []


@pytest.mark.parametrize("basf,ok", [([-0.2], True), ([0.0], True), ([0.8], True), ([1.1], True), ([-0.3], False), ([1.2], False),
                                     ([10.3], False), ([0.5, 0.6], True), ([0.9, 0.2], True), ([0.7, 0.6], False),
                                     ([-0.1, -0.1], True), ([-0.2, 0.1], True), ([-0.2, -0.2], False), ([-0.15, -0.15], False)])
def test_policy_takes_the_starting_values_of_basf_that_were_compared_at_l_s_15(synth, basf, ok):
    errors = check(ins_with(synth, ls=15, basf=basf)).errors
    assert (errors == []) == ok, errors
    assert any("BASF" in e and "not verified" in e for e in errors) != ok
    # (at L.S. 0 any number was compared: negative mixed Fc^2)
    assert check(ins_with(synth, ls=0, basf=basf)).errors == []


def test_policy_stops_at_basf_values_whose_sum_leaves_the_range_in_the_words_of_the_upper_end(synth):
    # (D-132: each value and their sum are between -0.2 and 1.1 with L.S. cycles; both ends have the one wording)
    below = check(ins_with(synth, ls=15, basf=[-0.2, -0.2])).errors
    assert below == ["BASF values summing below -0.2 with HKLF 5 and L.S. cycles are not verified yet"]
    above = check(ins_with(synth, ls=15, basf=[0.7, 0.6])).errors
    assert above == ["BASF values summing above 1.1 with HKLF 5 and L.S. cycles are not verified yet"]
    # at L.S. 0 any numbers were compared
    assert check(ins_with(synth, ls=0, basf=[-0.2, -0.2])).errors == []


def test_policy_refuses_the_linearly_constrained_parameters_of_hklf5(synth):
    free_variable = ins_with(synth, ls=15).replace("FVAR 1.0", "FVAR 1.0 0.5 0.5").replace(
        "N1 2 0.03750 0.43365 0.06986 11.00000 0.03", "N1 2 0.03750 0.43365 0.06986 11.00000 31.0")
    assert "HKLF 5 with free variables in coordinates or U is not verified yet" in check(free_variable).errors
    partly_fixed = ins_with(synth, ls=15).replace("N1 2 0.03750 0.43365 0.06986 11.00000 0.03",
                                                  "N1 2 0.03750 0.43365 0.06986 11.00000 0.03 0.03 0.03 0.03 0.03 10.03")
    assert any("partly fixed anisotropic U" in e for e in check(partly_fixed).errors)


def test_policy_accepts_the_matrix_and_refuses_the_other_formats(synth):
    assert check(ins_with(synth, hklf="HKLF 5 1 0 -1 0 0 1 0 1 0 1")).errors == []
    assert "takanawa does not support HKLF 6 yet" in check(ins_with(synth, hklf="HKLF 6")).errors
    assert check(ins_with(synth, hklf="HKLF 5 1 1 0 0 0 1 0 0 0 1 3")).errors == []      # the identity and sm


def test_policy_names_a_basf_that_is_no_number(synth):
    assert "BASF: the values must be numbers" in check(ins_with(synth, "BASF 0.3 abc")).errors


def test_policy_stops_at_a_basf_with_no_value_as_shelxl_does(synth):
    # (` ** WRONG NUMBER OF NUMERICAL PARAMETERS **`; the HKLF 5 data would otherwise be read with no BASF at all)
    errors = check(ins_with(synth, "BASF", basf=None)).errors
    assert len(errors) == 1 and errors[0].startswith("WRONG NUMBER OF NUMERICAL PARAMETERS (")


def test_is_hklf5(synth):
    assert policy.is_hklf5(insfile.read(ins_with(synth)))
    assert not policy.is_hklf5(insfile.read(ins_with(synth, hklf="HKLF 4")))


# ---- the listing -------------------------------------------------------------------------------------------------------

def test_the_data_suppressed_line_has_shelxls_columns():
    assert listing.data_suppressed(0, 0.0584) == "       0  Data suppressed,     R(sigma) = 0.0584"
    assert listing.data_suppressed(0, -0.0123) == "       0  Data suppressed,     R(sigma) =-0.0123"


def test_the_reflection_lines_of_unmerged_data_end_with_the_absence_line():
    _, report = prepare([(1, 2, 3, 100, 5, 1), (1, 2, 4, 90, 5, 1)])
    lines = [line for _, line in listing_values.reflection_lines(report, 1)]
    assert lines[0].endswith("Reflections read, of which       0  rejected")
    assert lines[-1].endswith("Systematic absence violations (I>3sig(I)) before merging")
    assert len(lines) == 3 and not any("Inconsistent" in line for line in lines)


def test_the_counts_of_the_rejected_lines_stay_between_the_heading_and_the_reflections_read():
    _, report = prepare([(0, 0, 1, 10, 5, 1), (1, 2, 4, 100, 5, 1), (6, 3, 8, 70, 5, 1)], shel=(999.0, 1.5))
    lines = [line.strip() for _, line in listing_values.reflection_lines(report, 1)]
    assert lines[0] == "1  Reflections outside SHEL resolution limits rejected"
    assert lines[1] == "1  Systematically absent reflections rejected"
    assert lines[2].startswith("3  Reflections read, of which       2  rejected")


def test_a_basf_with_no_line_of_its_domain_left_is_refused_when_it_is_refined(tmp_path, synth):
    """SHEL leaves no line of batch 2 (the components outside it): the BASF column is a copy of the overall scale and the
    su of BASF that SHELXL writes (0.13 where the equations here give 1300) is not reproduced.  At L.S. 0 BASF is not
    refined and the run goes on; so does one with the lines of batch 2 inside the limits."""
    uc = synth.xs.unit_cell()
    near = [h for h in synth.indices if 2.1 <= uc.d(tuple(h)) <= 20]
    far = [h for h in synth.indices if uc.d(tuple(h)) < 1.9]
    assert len(near) >= 50
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3
    # (40 groups: more measurements than the 30 parameters, which the statistics of L.S. 0 need; an index may repeat)
    groups = [[(far[i], -2), (near[i % len(near)], 1)] for i in range(40)]
    lines = hs.raw_lines(synth, groups, scale_of, absolute=1.0)
    shel = "SHEL 20 2.0"
    for name in ("refined", "fixed", "inside"):
        (tmp_path / name).mkdir()
    ins = hs.ins_for(synth, basf=[0.3], extra_lines=[shel], ls=3).replace("FVAR 1.0", "FVAR 0.99")
    out, _ = run_job(tmp_path / "refined", ins, lines)
    assert any("no line of its domain is left: no line of batch +-2 is kept" in line and "for BASF 1" in line for line in stars(out)), out
    ins0 = hs.ins_for(synth, basf=[0.3], extra_lines=[shel], ls=0).replace("FVAR 1.0", "FVAR 0.99")
    out, lst = run_job(tmp_path / "fixed", ins0, lines)
    assert not any("no line of its domain" in line for line in stars(out)) and " R1 = " in lst
    inside = [[(near[i % len(near)], -2), (near[(i + 25) % len(near)], 1)] for i in range(40)]
    out, lst = run_job(tmp_path / "inside", ins, hs.raw_lines(synth, inside, scale_of, absolute=1.0))
    assert not any("no line of its domain" in line for line in stars(out)) and " R1 = " in lst


def test_the_warning_line_of_the_free_variables_has_their_su_as_with_hklf4_data(tmp_path, synth):
    """FVAR 2 is the target of a DFIX and refined: with L.S. cycles the line of takanawa's own (shelxl writes none) has the
    value and the su of the variable, as it has for HKLF 4 data (the su of an HKLF 5 run was left out in the first round)."""
    ins, lines = small_input(synth, ls=3, extra_lines=["DFIX 21 0.02 N1 S4"])
    out, _ = run_job(tmp_path, ins.replace("FVAR 0.99", "FVAR 0.99 5.5"), lines)
    assert any(re.search(r"free variables after the last cycle .*FVAR 2 5\.\d+ 0\.\d+ \*\*$", line) for line in stars(out)), stars(out)
