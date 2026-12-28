"""The transformation matrix of HKLF (issue #11, D-167, docs/findings/hklf-matrix.md).  No shelxl: the values that SHELXL gave
are written here as they were seen, and tests/shelxl/test_hklf_matrix_compare.py compares with it."""

import io
import re

import numpy as np
import pytest
from cctbx import crystal, miller, xray
from cctbx.array_family import flex

from takanawa import hklf5, job, reflections
from takanawa.shelx import insfile, policy

CELL = (8.0, 9.5, 11.0, 90.0, 103.0, 90.0)
ATOMS = [("S1", 2, "S", 0.123, 0.217, 0.311, 0.03), ("C1", 1, "C", 0.371, 0.412, 0.166, 0.04),
         ("C2", 1, "C", 0.681, 0.097, 0.274, 0.04), ("O1", 3, "O", 0.246, 0.754, 0.091, 0.05)]
INDICES = [(h, k, l) for h in range(-4, 5) for k in range(0, 5) for l in range(-5, 6) if (h, k, l) != (0, 0, 0)]


def fc2(hkl):
    cs = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21/c 1")
    xs = xray.structure(crystal_symmetry=cs)
    for _, _, element, x, y, z, u in ATOMS:
        xs.add_scatterer(xray.scatterer(element + str(len(xs.scatterers())), site=(x, y, z), u=u, scattering_type=element))
    xs.scattering_type_registry(table="it1992")
    ms = miller.set(cs, flex.miller_index(list(hkl)), anomalous_flag=True)
    return np.abs(ms.structure_factors_from_scatterers(xs, algorithm="direct").f_calc().data().as_numpy_array()) ** 2


def rows():
    """(index, Fo^2, sigma) of the synthetic data, with a little noise."""
    noise = np.random.RandomState(1).normal(size=len(INDICES))
    values = fc2(INDICES) / 10
    return [(h, float(v + n * (0.1 + 0.02 * v)), float(0.1 + 0.02 * v)) for h, v, n in zip(INDICES, values, noise)]


def hkl_text(data, batches=None):
    lines = ["%4d%4d%4d%8.2f%8.2f" % (*h, i, s) + ("" if batches is None else "%4d" % batches[n])
             for n, (h, i, s) in enumerate(data)]
    return "\n".join(lines + ["   0   0   0    0.00    0.00"]) + "\n"


def ins_text(hklf="HKLF 4", extra=()):
    lines = ["TITL t", "CELL 0.71073 %g %g %g %g %g %g" % CELL, "ZERR 4 0.001 0.001 0.001 0 0.01 0", "LATT 1",
             "SYMM -X, 0.5+Y, 0.5-Z", "SFAC C S O", "UNIT 8 4 4", "L.S. 3", "LIST 4", *extra, "WGHT 0.05", "FVAR 1.0"]
    lines += ["%s %d %g %g %g 11.0 %g" % (name, number, x, y, z, u) for name, number, _, x, y, z, u in ATOMS]
    return "\n".join(lines + [hklf, "END"]) + "\n"


# h_file = (l, h, k) of h: R of rows (0 1 0), (0 0 1), (1 0 0) takes it back to h (a matrix that is not its transpose)
PERMUTATION = "HKLF 4 1 0 1 0 0 0 1 1 0 0"


def permuted(data):
    return [((h[2], h[0], h[1]), i, s) for h, i, s in data]


def run(tmp_path, name, ins, hkl):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text(hkl)
    stream = io.StringIO()
    assert job.run(str(tmp_path / name), threads=1, stream=stream) == 0
    get = lambda suffix: (tmp_path / (name + suffix)).read_text() if (tmp_path / (name + suffix)).exists() else ""
    return stream.getvalue(), get(".lst"), get(".res"), get(".fcf")


def atom_lines(res):
    return [line for line in res.splitlines() if line.split(" ")[0] in ("S1", "C1", "C2", "O1", "FVAR")]


def listing_line(lst, text):
    return [line for line in lst.splitlines() if text in line]


# ---- the transformation ----------------------------------------------------------------------------------------------

def test_the_first_three_numbers_are_the_first_row():
    _, kept, nearest = reflections.transform_indices(np.array([[1, 2, 3]]), (0, 1, 0, 0, 0, 1, 1, 0, 0))
    assert kept.tolist() == [True] and nearest.tolist() == [[2, 3, 1]]


# (R on h = (1, 1, 1) as diag(1 + a, 1 + b, 1 + c), SHELXL 2025/1 keeps it)
@pytest.mark.parametrize("abc, kept", [
    ((0.199981, 0, 0), True), ((0.199983, 0, 0), False), ((0, 0.199981, 0), True), ((0, 0, 0.199983), False),
    ((-0.199981, 0, 0), True), ((-0.199983, 0, 0), False),
    # the distances add up: not each index by itself
    ((0.1, 0.1, 0), True), ((0.11, 0.11, 0), False), ((0.15, 0.05, 0), False), ((0.15, 0.04, 0), True),
    ((0.06, 0.06, 0.06), True), ((0.07, 0.07, 0.07), False), ((0.19, 0.0099, 0), True), ((0.19, 0.02, 0), False),
])
def test_the_limit_of_an_index_that_is_not_integral(abc, kept):
    matrix = (1 + abc[0], 0, 0, 0, 1 + abc[1], 0, 0, 0, 1 + abc[2])
    assert reflections.transform_indices(np.array([[1, 1, 1]]), matrix)[1].tolist() == [kept]


def test_a_kept_index_is_the_nearest_integer():
    _, kept, nearest = reflections.transform_indices(np.array([[1, 3, -5]]), (1.05, 0, 0, 0, 0.3333333, 0, 0, 0, 1))
    assert kept.tolist() == [True] and nearest.tolist() == [[1, 1, -5]]


@pytest.mark.parametrize("matrix, value", [
    ((1, 0, 0, 0, 1, 0, 0, 0, 1), 1), ((0, 1, 0, 0, 0, 1, 1, 0, 0), 1), ((-1, 0, 0, 0, 1, 0, 0, 0, 1), -1),
    ((0, 0, 0.5, 0, -1, 0, 1, 0, 0), 0.5),
])
def test_the_determinant(matrix, value):
    assert reflections.hklf_determinant(matrix) == pytest.approx(value)


@pytest.mark.parametrize("r11, singular", [(0.0, True), (0.0099, True), (0.01, False), (-0.001, True), (-0.01, False)])
def test_a_determinant_below_one_hundredth_is_singular(r11, singular):
    determinant = reflections.hklf_determinant((r11, 0, 0, 0, 1, 0, 0, 0, 1))
    assert (abs(determinant) < reflections.HKLF_SINGULAR) == singular


# ---- the numbers of HKLF ---------------------------------------------------------------------------------------------

def test_ten_numbers_leave_r33_at_one():
    ins = insfile.read(ins_text("HKLF 4 1 0 1 0 0 0 1 1 0"))
    assert ins.hklf_matrix == (0, 1, 0, 0, 0, 1, 1, 0, 1)


def test_a_negative_sm_is_taken_by_its_size():
    assert insfile.read(ins_text("HKLF 4 1 1 0 0 0 1 0 0 0 1 -3")).hklf_sigma_scale == 3


@pytest.mark.parametrize("hklf", ["HKLF 4 1 1", "HKLF 4 1 1 0 0 0 1 0 0", "HKLF 4 1 1 0 0 0 1 0 0 0 1 1 0 0 0"])
def test_the_counts_of_numbers_shelxl_stops_at(hklf):
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        insfile.read(ins_text(hklf))


# ---- a run -----------------------------------------------------------------------------------------------------------

def test_a_matrix_gives_the_results_of_the_transformed_file(tmp_path):
    data = rows()
    _, lst_a, res_a, fcf_a = run(tmp_path, "identity", ins_text(), hkl_text(data))
    _, lst_b, res_b, fcf_b = run(tmp_path, "matrix", ins_text(PERMUTATION), hkl_text(permuted(data)))
    assert atom_lines(res_a) == atom_lines(res_b) and atom_lines(res_a)
    # (the data block of the .fcf has the name of the file)
    assert fcf_a.replace("data_identity", "data_matrix") == fcf_b and fcf_a
    assert [line for line in res_b.splitlines() if line.startswith("HKLF")] == [PERMUTATION]
    for text in ("Reflections read", "=< h =<", "R(int)", "R1 = "):
        assert listing_line(lst_a, text) == listing_line(lst_b, text)


def test_the_omit_of_an_index_is_that_of_the_transformed_one(tmp_path):
    data = rows()
    extra = ["OMIT 2 1 3", "SHEL 10 1", "OMIT -3 45"]
    _, lst_a, res_a, _ = run(tmp_path, "a", ins_text(extra=extra), hkl_text(data))
    _, lst_b, res_b, _ = run(tmp_path, "b", ins_text(PERMUTATION, extra), hkl_text(permuted(data)))
    assert atom_lines(res_a) == atom_lines(res_b)
    assert listing_line(lst_a, "rejected") == listing_line(lst_b, "rejected")
    assert not any("OMIT 2 1 3 removed no reflection" in line for line in lst_b.splitlines())


def test_the_rows_that_are_not_integral_are_rejected_and_listed(tmp_path):
    data = rows()
    doubled = [((2 * h[0], h[1], h[2]), i, s) for h, i, s in data]
    odd = [((2 * h[0] + 1, h[1], h[2]), 7.0, 3.0) for h, _, _ in data[:60]]
    _, lst_a, res_a, fcf_a = run(tmp_path, "a", ins_text(), hkl_text(data))
    _, lst, res, fcf = run(tmp_path, "b", ins_text("HKLF 4 2 0.5 0 0 0 1 0 0 0 1", ["MORE 3"]), hkl_text(odd + doubled))
    _, lst_1, _, _ = run(tmp_path, "c", ins_text("HKLF 4 2 0.5 0 0 0 1 0 0 0 1"), hkl_text(odd + doubled))
    assert [line.strip() for line in listing_line(lst, "non-integral indices")] == [
        "60  Reflections with non-integral indices rejected"]
    listed = [line for line in lst.splitlines() if line.endswith("non-integral transformed indices")]
    assert len(listed) == 50                        # the first 50
    h, k, l = odd[0][0]
    # h', and Fo^2 and sigma times s
    assert listed[0] == "%6.2f%6.2f%6.2f%12.2f%10.2f     non-integral transformed indices" % (h * 0.5, k, l, 14, 6)
    assert not any(line.endswith("non-integral transformed indices") for line in lst_1.splitlines())
    read = lambda text: [int(n) for n in re.findall(r"(\d+)  Reflections read, of which +(\d+)  rejected", text)[0]]
    assert read(lst)[0] == len(odd) + len(data) and read(lst)[1] == read(lst_a)[1] + 60
    assert listing_line(lst, "=< h =<") == listing_line(lst_a, "=< h =<")
    assert fcf.count("\n") == fcf_a.count("\n")


def test_a_transformed_reflection_beyond_sin_theta_1_is_rejected(tmp_path):
    data = rows()
    _, lst, _, _ = run(tmp_path, "a", ins_text("HKLF 4 1 100 0 0 0 1 0 0 0 1", ["MORE 3"]), hkl_text(data))
    beyond = sum(1 for h, _, _ in data if h[0])
    assert [line.strip() for line in listing_line(lst, "Reflections with sin(theta) > 1")] == [
        "%d  Reflections with sin(theta) > 1 rejected" % beyond]
    assert listing_line(lst, "Warning: %d reflection(s) with sin(theta) > 1" % beyond)
    assert len([line for line in lst.splitlines() if line.endswith("sin(theta) greater than 1")]) == 50


def test_a_matrix_that_is_singular_stops(tmp_path):
    out, lst, res, fcf = run(tmp_path, "a", ins_text("HKLF 4 1 1 0 0 1 0 0 0 0 1"), hkl_text(rows()))
    assert " ** HKLF MATRIX SINGULAR **" in out and " ** HKLF MATRIX SINGULAR **" in lst
    assert res == "" and fcf == ""


def test_a_matrix_that_changes_the_hand_is_named_and_used(tmp_path):
    data = rows()
    mirrored = [((-h[0], h[1], h[2]), i, s) for h, i, s in data]
    _, _, res_a, _ = run(tmp_path, "a", ins_text(), hkl_text(data))
    out, lst, res, _ = run(tmp_path, "b", ins_text("HKLF 4 1 -1 0 0 0 1 0 0 0 1"), hkl_text(mirrored))
    line = " ** Warning: HKLF matrix changes hand of axes **"
    assert line in out and line in lst
    assert out.index("Read instructions and data") < out.index(line)
    assert atom_lines(res) == atom_lines(res_a)


def test_m_on_hklf_4_is_named(tmp_path):
    data = rows()
    _, _, res_a, _ = run(tmp_path, "a", ins_text(), hkl_text(data))
    _, lst, res, _ = run(tmp_path, "b", ins_text("HKLF 4 1 1 0 0 0 1 0 0 0 1 1 2"), hkl_text(data))
    assert "numbers after sm on HKLF" in lst and atom_lines(res) == atom_lines(res_a)


def test_a_matrix_that_gives_0_0_0_is_refused(tmp_path):
    data = [((10 * h[0], h[1], h[2]), i, s) for h, i, s in rows()]
    out, _, res, _ = run(tmp_path, "a", ins_text("HKLF 4 1 0.1 0 0 0 1 0 0 0 1"), hkl_text([((1, 0, 0), 5.0, 1.0)] + data))
    assert "takes a reflection to 0 0 0" in out and res == ""


def test_the_free_reflections_of_batch_numbers_move_with_their_lines(tmp_path):
    data = rows()
    batches = [-1 if n % 7 == 0 else 1 for n in range(len(data))]
    odd = [((h[2], h[0], 2 * h[1] + 1), 5.0, 1.0) for h, _, _ in data[:9]]     # non-integral after the matrix below
    halved = [((h[2], h[0], 2 * h[1]), i, s) for h, i, s in data]
    matrix = "HKLF 4 1 0 1 0 0 0 0.5 1 0 0"
    _, lst_a, res_a, _ = run(tmp_path, "a", ins_text(extra=["L.S. 3 -1"]), hkl_text(data, batches))
    _, lst_b, res_b, _ = run(tmp_path, "b", ins_text(matrix, ["L.S. 3 -1"]), hkl_text(odd + halved, [1] * 9 + batches))
    assert atom_lines(res_a) == atom_lines(res_b)
    assert listing_line(lst_a, "R1free") == listing_line(lst_b, "R1free")


# ---- HKLF 5 ----------------------------------------------------------------------------------------------------------

def hklf5_line(h, fo, sigma, batch):
    return "%4d%4d%4d%8.2f%8.2f%4d" % (*h, fo, sigma, batch)


def hklf5_prepare(rows, **options):
    lines = hklf5.read("\n".join(hklf5_line(*r) for r in rows) + "\n" + hklf5_line((0, 0, 0), 0, 0, 0) + "\n")
    cs = crystal.symmetry(unit_cell=CELL, space_group_symbol="P 1 21/c 1")
    return hklf5.prepare(lines, cs, 0.71073, reflections.Options(**options))


HALF = (0.5, 0, 0, 0, 1, 0, 0, 0, 1)


def test_a_non_integral_line_of_hklf_5_is_taken_out_before_the_groups():
    rows = [((2, 1, 1), 10, 1, -2), ((2, 1, 2), 20, 1, 1), ((4, 1, 1), 30, 1, -2), ((3, 1, 2), 40, 1, 1),
            ((3, 2, 1), 50, 1, -2), ((2, 2, 2), 60, 1, -2), ((4, 2, 2), 70, 1, 1)]
    data, report = hklf5_prepare(rows, hklf_matrix=HALF)
    # the observation (3 1 2) is taken out: its component (4 1 1) joins the next group; (3 2 1) is taken out alone
    assert [tuple(h) for h in data.fo_sq.indices()] == [(1, 1, 2), (2, 2, 2)]
    assert data.offsets.tolist() == [0, 1, 3]
    assert data.component_hkl.tolist() == [[1, 1, 1], [2, 1, 1], [1, 2, 2]]
    assert data.measurement_lines.tolist() == [1, 6] and data.component_lines.tolist() == [0, 2, 5]
    # the count of the lines, and the observation lines among them in `rejected`
    assert report.n_non_integral == 2 and report.n_read == 3 and report.n_rejected == 1


def test_the_domains_of_hklf_5_are_those_of_all_the_lines():
    rows = [((3, 1, 1), 10, 1, -3), ((2, 1, 1), 10, 1, -2), ((2, 1, 2), 20, 1, 1)]
    data, _ = hklf5_prepare(rows, hklf_matrix=HALF)
    assert data.n_domains == 3


def test_component_lines_left_without_an_observation_are_left_out():
    # the last observation goes (h' = (1.5 1 2)): SHELXL drops the component in front of it, but counts it for the index
    # range and the resolution
    rows = [((2, 1, 2), 20, 1, 1), ((2, 1, 9), 10, 1, -2), ((3, 1, 2), 40, 1, 1)]
    data, report = hklf5_prepare(rows, hklf_matrix=HALF)
    assert (report.n_read, report.n_rejected, report.n_non_integral) == (2, 1, 1)
    assert [tuple(h) for h in data.labels] == [(1, 1, 2)] and data.n_components == 0
    assert data.trailing_hkl.tolist() == [[1, 1, 9]]
    assert data.d_min(present_only=True) == pytest.approx(data.fo_sq.unit_cell().d((1, 1, 9)))
    assert report.index_range == (1, 1, 1, 1, 2, 9)


@pytest.mark.parametrize("batches", [(1,), (-2, 1), (-2, -2, 1)])
def test_no_observation_left_is_no_data(batches):
    rows = [((3, 1, 2) if b > 0 else (2, 1, 1), 40, 1, b) for b in batches]
    with pytest.raises(reflections.NoData):
        hklf5_prepare(rows, hklf_matrix=HALF)


def test_the_policy_takes_a_matrix_with_both_formats():
    for hklf in ("HKLF 4 1 0 1 0 0 0 1 1 0 0", "HKLF 5 1 0 -1 0 0 1 0 1 0 1"):
        assert policy.check(insfile.read(ins_text(hklf))).errors == []


# ---- indices that do not fit ------------------------------------------------------------------------------------------

@pytest.mark.parametrize("element", [4294967296.0, -4294967297.0, 1e20, 3e38, float("inf")])
def test_an_element_in_the_billions_does_not_wrap_round(element):
    _, kept, nearest = reflections.transform_indices(np.array([[1, 1, 2], [0, 1, 2]]), (element, 0, 0, 0, 1, 0, 0, 0, 1))
    assert kept.tolist() == [False, not np.isinf(element)]      # (0 times infinity is no index either)
    assert nearest[0].tolist() == [0, 0, 0]


def test_the_range_of_a_transformed_index_is_that_of_shelxl():
    # SHELXL counts as not integral a transformed index of -1000 or below, and one so large that 1000 more has no fraction
    # left in single precision (seen at 8388605; docs/findings/hklf-matrix.md)
    for element, h, kept_ in ((999.0, -1, True), (999.9, -1, False), (1000.0, -1, False), (999.9, 1, True),
                              (500.0, -2, False), (8387607.0, 1, True), (8388605.0, 1, False), (5e8, 1, False)):
        kept = reflections.transform_indices(np.array([[h, 0, 0]]), (element, 0, 0, 0, 1, 0, 0, 0, 1))[1]
        assert kept.tolist() == [kept_], (element, h)


def test_a_transformed_index_wider_than_its_column_is_written_as_stars(tmp_path):
    data = rows()
    _, lst, _, _ = run(tmp_path, "a", ins_text("HKLF 4 1 100.5 0 0 0 1 0 0 0 1", ["MORE 3"]), hkl_text(data))
    lines = [line for line in lst.splitlines() if line.endswith("non-integral transformed indices")]
    # h = -4, -3, -2, -1 give h' of -402 to -100.5, which F6.2 does not hold; +1 to +4 give 100.5 to 402, which it does
    assert lines and all(line[:6] == "******" or float(line[:6]) > -100 for line in lines)
    assert any(line.startswith("******") for line in lines)
    assert all(len(line.split("     ")[0]) <= 40 for line in lines)


def test_hklf_without_a_number_stops(tmp_path):
    # (SHELXL ends with a segmentation fault; 0.5.0 stopped with a TypeError)
    out, _, res, _ = run(tmp_path, "a", ins_text("HKLF"), hkl_text(rows()))
    assert " ** HKLF has no number **" in out and "TypeError" not in out and res == ""
