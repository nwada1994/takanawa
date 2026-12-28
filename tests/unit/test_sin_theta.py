"""Measurements with sin(theta) > 1 at the wavelength of CELL (issue #11, D-174, docs/findings/hklf-matrix.md section 4).
No shelxl: what SHELXL did is written here, and tests/shelxl/test_sin_theta_compare.py compares with it."""

import numpy as np
import pytest

from takanawa import hklf5, reflections
from cctbx import crystal

from test_hklf_matrix import atom_lines, hkl_text, ins_text, listing_line, rows, run

# (cell, wavelength, the indices that SHELXL rejected, those that it kept), P1: cos 90 degrees is not 0 in single precision,
# so (6 8 0) goes and (-6 8 0) stays although sin(theta) is 1 exactly for both
EXACT = [
    ((8.0, 8.0, 8.0, 90, 90, 90), 1.0, [(17, 0, 0)],
     [(15, 0, 0), (16, 0, 0), (-16, 0, 0), (0, 16, 0), (0, 0, 16), (0, 0, -16), (0, 15, 0)]),
    ((10.0, 10.0, 10.0, 90, 90, 90), 2.0,
     [(10, 0, 0), (0, 10, 0), (0, 0, 10), (-10, 0, 0), (11, 0, 0), (6, 8, 0), (8, 6, 0), (0, 6, 8)],
     [(9, 0, 0), (-6, 8, 0)]),
]


@pytest.mark.parametrize("cell, wavelength, rejected, kept", EXACT)
def test_the_limit_is_taken_in_single_precision(cell, wavelength, rejected, kept):
    assert reflections.beyond_limit(np.array(rejected), cell, wavelength).all()
    assert not reflections.beyond_limit(np.array(kept), cell, wavelength).any()


def test_short_wavelengths_and_zero():
    hkl = np.array([(30, 40, 50), (999, 999, 999), (0, 0, 0)])
    cell = (8.0, 9.5, 11.0, 90.0, 103.0, 90.0)
    for wavelength in (0.0197, 0.0251):     # electrons: nothing that a .hkl can hold near the limit
        assert not reflections.beyond_limit(hkl[:1], cell, wavelength).any()
    assert not reflections.beyond_limit(hkl[2:], cell, 1.5418).any()


def test_an_index_that_a_matrix_made_huge(tmp_path):
    # h' = 1000000 h: SHELXL counts a negative h' as not integral and a positive one as beyond sin(theta) = 1, and the
    # square of such an index does not fit in an int32
    indices = [(1, 1, 2), (2, 1, 2), (-1, 1, 2), (1, 0, 0), (0, 1, 2), (0, 2, 1), (0, 1, 1), (0, 2, 3)]
    data = [(h, 100.0 + n, 1.0) for n, h in enumerate(indices)]
    ins = ins_text("HKLF 4 1 1000000 0 0 0 1 0 0 0 1", ["MORE 3"]).replace("L.S. 3", "L.S. 0")
    _, lst, _, _ = run(tmp_path, "a", ins, hkl_text(data))
    assert listing_line(lst, "%8d  Reflections with non-integral indices rejected" % 1)
    assert listing_line(lst, "%8d  Reflections with sin(theta) > 1 rejected" % 3)


# the synthetic data of test_hklf_matrix at a wavelength of 3 A: d_min 1.5 A
LONG = ("CELL 0.71073", "CELL 3.0")


def split(data):
    beyond = reflections.beyond_limit(np.array([h for h, _, _ in data]), (8.0, 9.5, 11.0, 90.0, 103.0, 90.0), 3.0)
    assert 30 < beyond.sum() < len(data) - 100
    return beyond, [row for row, out in zip(data, beyond) if not out]


@pytest.mark.parametrize("ls, batches", [("L.S. 3", False), ("L.S. 3 -1", True), ("L.S. 3 -10", False)])
def test_rejected_without_a_matrix(tmp_path, ls, batches):
    ins = ins_text(extra=("MORE 3",)).replace(*LONG).replace("L.S. 3", ls)
    data = rows()
    beyond, inside = split(data)
    numbers = [-1 if n % 7 == 0 else 1 for n in range(len(data))] if batches else None
    term, lst, res, fcf = run(tmp_path, "a", ins, hkl_text(data, numbers))
    inside_numbers = [b for b, out in zip(numbers, beyond) if not out] if batches else None
    term_in, lst_in, res_in, fcf_in = run(tmp_path, "b", ins, hkl_text(inside, inside_numbers))
    count = int(beyond.sum())
    assert listing_line(lst, "%8d  Reflections with sin(theta) > 1 rejected" % count)
    assert listing_line(lst, "Reflections read, of which %7d  rejected"
                        % (count + int(listing_line(lst_in, "Reflections read")[0].split()[-2])))
    assert listing_line(lst, "sin(theta) greater than 1")
    assert " ** Warning: %d reflection(s) with sin(theta) > 1 for the wavelength of CELL rejected **" % count in term
    assert "reflection(s) with sin(theta)" not in term_in and not listing_line(lst_in, "Reflections with sin(theta)")
    assert atom_lines(res) == atom_lines(res_in) and atom_lines(res)
    assert fcf.replace("data_a", "data_x") == fcf_in.replace("data_b", "data_x")
    for text in ("Max. 2-theta", "Unique reflections,", "R(int)", "wR2 =", "R1(Free)"):
        assert listing_line(lst, text) == listing_line(lst_in, text), text


def test_every_reflection_beyond(tmp_path):
    ins = ins_text().replace("CELL 0.71073", "CELL 30.0")
    term, lst, res, fcf = run(tmp_path, "a", ins, hkl_text(rows()))
    assert "** NO REFLECTION DATA **" in term


# ---- HKLF 5: a line goes alone, the groups are made of what is left ---------------------------------------------------

def hklf5_prepare(rows, wavelength=1.5418, **options):
    text = "".join("%4d%4d%4d%8.2f%8.2f%4d\n" % (*h, i, s, b) for h, i, s, b in rows) + "   0   0   0    0.00    0.00   0\n"
    cs = crystal.symmetry(unit_cell=(8.0, 9.5, 11.0, 90.0, 103.0, 90.0), space_group_symbol="P 1 21/c 1")
    return hklf5.prepare(hklf5.read(text), cs, wavelength, reflections.Options(**options))


FAR = (20, 1, 3)        # sin(theta) > 1 for Cu


def test_lines_of_hklf_5_beyond_are_taken_out_one_by_one():
    rows = [((1, 1, 1), 0, 0, -2), ((1, 2, 1), 30, 1, 1),      # a group as it is
            ((2, 1, 1), 0, 0, -2), (FAR, 30, 1, 1),            # its observation goes: the component joins the next one
            (FAR, 0, 0, -2), ((2, 2, 1), 0, 0, -2), ((3, 1, 1), 30, 1, 1),
            ((3, 2, 1), 0, 0, -2), (FAR, 30, 1, 1)]            # the last observation goes: its component is dropped
    data, report = hklf5_prepare(rows)
    assert (report.n_read, report.n_rejected, report.n_beyond_limit) == (4, 2, 3)
    assert [tuple(h) for h in data.labels] == [(1, 2, 1), (3, 1, 1)]
    assert data.offsets.tolist() == [0, 1, 3]
    assert data.component_hkl.tolist() == [[1, 1, 1], [2, 1, 1], [2, 2, 1]]
    assert data.trailing_hkl.tolist() == [[3, 2, 1]]
    assert [row[1:5] for row in report.resolution_rows] == [("sintheta",) + FAR] * 3
    assert report.index_range == (1, 3, 1, 2, 1, 1)


def test_the_domains_are_those_of_the_lines_beyond_too():
    data, _ = hklf5_prepare([(FAR, 0, 0, -3), ((1, 1, 1), 0, 0, -2), ((1, 2, 1), 30, 1, 1)])
    assert data.n_domains == 3


def test_every_observation_beyond():
    with pytest.raises(reflections.NoData):
        hklf5_prepare([((1, 1, 1), 0, 0, -2), (FAR, 30, 1, 1)])
