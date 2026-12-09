"""The verdict of the .fcf comparison (dev/fcf_check.py): LIST 4 and LIST 6 judge Fc^2, and
both judge the columns of Fo^2 and sigma (a review of step 28b found that LIST 4 judged only
Fc^2, so that a twin or extinction error in the two columns passed)."""
import dataclasses

import pytest

from takanawa import fcf
from takanawa.dev import fcf_check


def document(list_code):
    rows = [fcf.Reflection(hkl=(1, 0, 0), f_sq_calc=3600.0, f_sq_meas=3607.17,
                           f_sq_sigma=122.15, f_calc=59.9, phase=0.0),
            fcf.Reflection(hkl=(0, 1, 1), f_sq_calc=900.0, f_sq_meas=870.5,
                           f_sq_sigma=31.2, f_calc=30.0, phase=90.0),
            fcf.Reflection(hkl=(2, 1, 0), f_sq_calc=40.0, f_sq_meas=41.3,
                           f_sq_sigma=4.5, f_calc=6.3, phase=270.0)]
    return fcf.Document(name="x", title="x in P1", list_code=list_code, f_calc_max=59.9,
                        f000=8.0, d_high=0.8, symmetry=["x, y, z"],
                        cell=(10.0, 11.0, 12.0, 90.0, 100.0, 90.0), reflections=rows)


def changed(doc, index, **fields):
    rows = list(doc.reflections)
    rows[index] = dataclasses.replace(rows[index], **fields)
    return dataclasses.replace(doc, reflections=rows)


@pytest.mark.parametrize("code", [4, 6])
def test_identical_files_agree(code):
    text = fcf.write(document(code))
    report = fcf_check.compare(text, text)
    assert report.ok, fcf_check.format_report(report)


@pytest.mark.parametrize("code", [4, 6])
def test_fo2_and_sigma_ten_times_larger_in_a_row_fail(code):
    """The values of the saved three-component extinction file, as a row ten times too large."""
    doc = document(code)
    row = doc.reflections[0]
    other = changed(doc, 0, f_sq_meas=row.f_sq_meas * 10, f_sq_sigma=row.f_sq_sigma * 10)
    report = fcf_check.compare(fcf.write(doc), fcf.write(other))
    assert not report.ok
    assert report.fo2_over == 1 and report.sigma_over == 1, fcf_check.format_report(report)


@pytest.mark.parametrize("code", [4, 6])
def test_fo2_alone_or_sigma_alone_fails(code):
    doc = document(code)
    row = doc.reflections[1]
    wrong_fo2 = changed(doc, 1, f_sq_meas=row.f_sq_meas + 0.05 * row.f_sq_sigma + 0.05)
    wrong_sigma = changed(doc, 1, f_sq_sigma=row.f_sq_sigma * 1.2)
    report = fcf_check.compare(fcf.write(doc), fcf.write(wrong_fo2))
    assert not report.ok and report.fo2_over == 1 and report.sigma_over == 0
    report = fcf_check.compare(fcf.write(doc), fcf.write(wrong_sigma))
    assert not report.ok and report.fo2_over == 0 and report.sigma_over == 1


@pytest.mark.parametrize("code", [4, 6])
def test_one_printed_unit_of_fo2_and_sigma_is_accepted(code):
    doc = document(code)
    row = doc.reflections[2]
    other = changed(doc, 2, f_sq_meas=row.f_sq_meas + 0.01, f_sq_sigma=row.f_sq_sigma - 0.01)
    report = fcf_check.compare(fcf.write(doc), fcf.write(other))
    assert report.ok, fcf_check.format_report(report)


def test_list_4_fc2_is_still_judged():
    doc = document(4)
    other = changed(doc, 0, f_sq_calc=doc.reflections[0].f_sq_calc + 0.1 * 122.15)
    report = fcf_check.compare(fcf.write(doc), fcf.write(other))
    assert not report.ok and report.fc2_over == 1
