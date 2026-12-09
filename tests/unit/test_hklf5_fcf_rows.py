"""The .fcf of HKLF 5 data (step T-1b, D-130, docs/findings/hklf5-abin-twst.md `T-1b`): the rows of LIST 4 (one for each measurement,
in the order of the file, under its label) and the classes of LIST 6 (Fo'^2 of each measurement from the mixed intensity, the
SHELX weights), the header, the list that is written when there is no LIST, the line of the Fourier merging and the difference map.
No shelxl; what SHELXL does is in tests/shelxl/test_hklf5_fcf.py."""

import io
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

from takanawa import fcf, fourier_data, job
from takanawa.dev import fcf_check

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)


@pytest.fixture(scope="module")
def synth():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=1.3, cell=CELL)
    # (without the systematic absences)
    from cctbx import miller
    from cctbx.array_family import flex
    import dataclasses
    st = miller.set(s.xs.crystal_symmetry(), flex.miller_index(s.indices), anomalous_flag=False)
    flags = np.asarray(st.sys_absent_flags().data().as_numpy_array(), dtype=bool)
    return dataclasses.replace(s, indices=[h for h, a in zip(s.indices, flags) if not a])


def refine(tmp_path, synth, lines, **kw):
    ins = hs.ins_for(synth, basf=kw.pop("basf", [0.3]), **kw).replace("FVAR 1.0", "FVAR 0.99")
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    return job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res", strict=True)


def document(result, list_code):
    return fcf.document(result.refinement, result.refinement.model.ins, "x", list_code)


def measurement_lines(synth, n=60):
    """Singles of batch 1, composites with a component of batch -2, and lines of batch 2 alone, in an order that is not sorted."""
    idx = synth.indices[:n]
    groups = ([[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:20]] + [[(h, 1)] for h in idx[20:40]]
              + [[(hs.apply_law(LAW2, h), 2)] for h in idx[40:]])
    groups = groups[::-1][:30] + groups[:-30:-1] + groups[30:]
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3
    return hs.raw_lines(synth, groups, scale_of, noise=1.0), groups


def test_list_4_has_a_row_for_each_measurement_in_the_order_of_the_file_under_its_index(tmp_path, synth):
    idx = synth.indices[:40]
    groups = [[(hs.apply_law(LAW2, h), -2), (h, 1)] for h in idx[:20]] + [[(h, 1)] for h in idx[20:]] + [[(idx[3], 1)], [(idx[3], 1)]]
    groups = groups[::-1]
    lines = hs.raw_lines(synth, groups, lambda b: 0.7 if abs(b) == 1 else 0.3, noise=1.0)
    result = refine(tmp_path, synth, lines, lists=("LIST 4",))
    doc = document(result, 4)
    assert doc.list_code == 4 and len(doc.reflections) == len(groups)
    # the indices as written, in the order of the file (the repeated index is two rows)
    assert [r.hkl for r in doc.reflections] == [g[-1][0] for g in groups]
    assert [r.hkl for r in doc.reflections].count(idx[3]) == 3
    # Fo^2 and sigma are those of the lines over the scale, Fc^2 the mixed intensity (0.7 |F(h)|^2 + 0.3 |F(h2)|^2 for a composite)
    k = result.refinement.fcf_scale()
    mixed = np.asarray(result.refinement.ls.fc_sq.data())
    assert np.allclose([r.f_sq_calc for r in doc.reflections], np.maximum(mixed, 0))
    ends = np.cumsum([len(g) for g in groups]) - 1
    # (OMIT -2: an Fo^2 below -sigma is -sigma)
    observed = [max(float(lines[i][12:20]), -float(lines[i][20:28])) for i in ends]
    assert np.allclose([r.f_sq_meas for r in doc.reflections], np.array(observed) / k)
    assert np.allclose([r.f_sq_sigma for r in doc.reflections], np.array([float(lines[i][20:28]) for i in ends]) / k)
    text = fcf.write(doc)
    assert "_shelx_refln_list_code          4" in text


def test_the_header_maximum_is_the_root_of_the_largest_mixed_intensity_and_the_resolution_has_the_components(tmp_path, synth):
    lines, groups = measurement_lines(synth)
    # a component finer than every measurement: the resolution of the .fcf is its d
    fine = (7, 4, -10)
    groups = [[(fine, -2)] + groups[0]] + groups[1:]
    lines = hs.raw_lines(synth, groups, lambda b: 0.7 if abs(b) == 1 else 0.3, noise=1.0)
    result = refine(tmp_path, synth, lines, lists=("LIST 4",))
    for list_code in (4, 6):
        doc = document(result, list_code)
        assert doc.f_calc_max == pytest.approx(math.sqrt(float(np.asarray(result.refinement.ls.fc_sq.data()).max())))
    # the smallest d of all the lines, the components' as well as the measurements'
    uc = synth.xs.unit_cell()
    assert uc.d(fine) < min(uc.d(tuple(g[-1][0])) for g in groups)
    for list_code in (4, 6):
        assert document(result, list_code).d_high == pytest.approx(min(uc.d(tuple(h)) for g in groups for h, _ in g))
    assert document(result, 6).d_high == pytest.approx(uc.d(fine))


def test_a_negative_mixed_intensity_is_written_as_zero(tmp_path, synth):
    x = [0.8, 0.7]
    groups = [[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in synth.indices[:60]]
    lines = hs.raw_lines(synth, groups, lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2], noise=1.0)
    result = refine(tmp_path, synth, lines, basf=x, lists=("LIST 4",))
    mixed = np.asarray(result.refinement.ls.fc_sq.data())
    assert (mixed < 0).any()
    rows = document(result, 4).reflections
    assert all(r.f_sq_calc >= 0 for r in rows) and sum(r.f_sq_calc == 0 for r in rows) == int((mixed <= 0).sum())
    assert "      0.00 " in fcf.write(document(result, 4))


def test_list_6_averages_the_lines_of_a_class_with_the_weights_of_shelxs_merging(tmp_path, synth):
    """Three lines at the equivalents of one index (and one more of another class): Fo'^2 of each is Fo^2/K |F0|^2/I with I the
    mixed intensity of its group, the class takes the mean with w = Fo^2/sigma^2 (Fo^2 > 3 sigma, else 3/sigma) and sigma' =
    (sum 1/sigma^2)^(-1/2) of the sigma/K (not scaled by |F0|^2/I)."""
    h = synth.indices[5]
    h2 = (-h[0], h[1], -h[2])
    h3 = tuple(-v for v in h)
    other = synth.indices[9]
    members = [(h, 520.0, 20.0), (h2, 480.0, 10.0), (h3, 9.0, 4.0)]
    lines = [hs.hklf_line(m, fo, sg, 1) for m, fo, sg in members] + [hs.hklf_line(other, 300.0, 5.0, 1)]
    lines += [hs.hklf_line(g[-1][0], 200.0 + 3 * k, 6.0, 1) for k, g in enumerate([[(i, 1)] for i in synth.indices[10:50]])]
    lines.append(hs.hklf_line((0, 0, 0), 0, 0, 0))
    result = refine(tmp_path, synth, lines, basf=None, lists=("LIST 6",))
    refinement = result.refinement
    k = refinement.fcf_scale()
    xs = refinement.model.xray_structure
    cs = xs.crystal_symmetry()
    full, zero = fourier_data.structure_factors([h], cs, xs)
    ratio = abs(zero[0]) ** 2 / abs(full[0]) ** 2          # no anomalous scatterer: 1
    mixed = abs(full[0]) ** 2                               # (the measurements are singles of batch 1 and no BASF: the scale 1)
    assert mixed == pytest.approx(float(np.asarray(refinement.ls.fc_sq.data())[0]))
    fo = np.array([m[1] for m in members]) / k * abs(zero[0]) ** 2 / mixed
    sg = np.array([m[2] for m in members])
    w = np.where(np.array([m[1] for m in members]) > 3 * sg, np.array([m[1] for m in members]) / sg ** 2, 3 / sg)
    doc = document(result, 6)
    from takanawa.reflections import representative
    rep = representative(h, cs.space_group(), True)
    row = next(r for r in doc.reflections if r.hkl == rep)
    assert row.f_sq_meas == pytest.approx(float((w * fo).sum() / w.sum()))
    assert row.f_sq_sigma == pytest.approx(float(1 / np.sqrt((1 / (sg / k) ** 2).sum())))
    assert row.f_calc == pytest.approx(abs(zero[0]))
    assert ratio == pytest.approx(1.0)
    # one row for each class: the three lines are one class, so 3 fewer rows than lines (the other 41 lines are one class each)
    assert len(doc.reflections) == len(lines) - 1 - 2


def test_without_a_list_the_fcf_is_list_6_as_shelxl_writes_it(tmp_path, synth):
    lines, _ = hs.hklf5(synth, [LAW2], [0.3], noise=1.0, seed=1)
    ins = hs.ins_for(synth, basf=[0.3], lists=()).replace("FVAR 1.0", "FVAR 0.99")
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    out = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=out)
    doc = fcf_check.read((tmp_path / "x.fcf").read_text())
    assert doc.list_code == 6 and len(doc.rows) > 50
    # the line of the Fourier merging has the number of the classes
    m = re.search(r" R1 = +(\d\.\d{4}) for +(\d+) unique reflections after merging for Fourier", out.getvalue())
    assert m and int(m.group(2)) == len(doc.rows)


def test_the_difference_map_of_hklf5_data_has_the_missing_atom_as_its_highest_peak(tmp_path, synth):
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    lines, _ = hs.hklf5(s, [LAW2], [0.3], noise=1.0, seed=2)
    ins = hs.subset_ins(s, [0, 1, 2, 3, 4, 6], hklf="HKLF 5", extra_lines=["BASF 0.3", "FMAP 2", "PLAN 5"], fvar="0.5", lists=("LIST 6",))
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    out = io.StringIO()
    job.run(str(tmp_path / "x"), threads=1, stream=out)
    text = out.getvalue()
    assert " Highest peak" in text and " Deepest hole" in text
    res = (tmp_path / "x.res").read_text()
    peaks = [l.split() for l in res.splitlines() if re.match(r"Q\d+ ", l)]
    assert len(peaks) == 5
    # Q1 is where the seventh atom (the omitted one) is, up to a symmetry operation: its height is that of an atom of its kind
    from takanawa.dev import fourier_check as fc
    xs = fc.fourier.output_structure(fc.build.build(res))
    omitted = s.atoms[5][1]
    q1 = tuple(float(v) for v in peaks[0][2:5])
    assert fc.fourier.image_distances(q1, [tuple(omitted)], xs.space_group(), xs.unit_cell())[0] < 0.3


def test_the_automatic_grid_of_the_difference_map_is_that_of_the_resolution_of_all_the_lines(tmp_path, synth):
    """SHELXL sets the grid of the map from the resolution of the header of the .fcf: the smallest d of all the lines that are kept,
    the lines of the components as well as the measurements (T-1b, the fix: the grid was that of the classes, 17 nodes against 16 in
    P2(1) with f'' and a two-fold of the first axis, and the peaks of the noise were not those of SHELXL)."""
    from takanawa import grids
    lines, groups = measurement_lines(synth)
    fine = (7, 4, -10)
    groups = [[(fine, -2)] + groups[0]] + groups[1:]
    lines = hs.raw_lines(synth, groups, lambda b: 0.7 if abs(b) == 1 else 0.3, noise=1.0)
    result = refine(tmp_path, synth, lines, lists=("LIST 6",), extra_lines=["FMAP 2", "PLAN 5"])
    uc, sg = synth.xs.unit_cell(), synth.xs.space_group()
    d_lines, d_classes = uc.d(fine), min(uc.d(tuple(g[-1][0])) for g in groups)
    assert d_lines < d_classes
    want = grids.automatic_grid(sg, uc, d_lines)
    assert want.printed() != grids.automatic_grid(sg, uc, d_classes).printed()
    assert result.difference.grid.printed() == want.printed()


def test_a_measurement_of_a_non_positive_mixed_intensity_is_not_one_of_its_class_for_hklf5_data():
    """`fourier_data.build(skip_unusable=True)`: the class of a line with I <= 0 and a line with I > 0 has the second only
    (Fo'^2 = Fo^2/K |F0|^2/I and sigma' = sigma/K of it); a class of lines with I <= 0 only is left out.  Without it (HKLF 4 data) the
    line keeps Fo'^2 = Fo^2/K in the mean."""
    from cctbx import crystal
    cs = crystal.symmetry((8, 9, 10, 90, 90, 90), "P 1 21/c 1")
    indices = [(1, 2, 3), (-1, -2, -3), (2, 0, 1), (-2, 0, -1)]
    fo, sigma, fc, f0, k = [10.0, 40.0, 5.0, 6.0], [1.0, 2.0, 1.0, 1.0], [-4.0, 16.0, -1.0, 0.0], [3.0, 3.0, 1.0, 1.0], 2.0
    data = fourier_data.build(indices, cs, fo, sigma, fc, f0, k, skip_unusable=True)
    assert [tuple(h) for h in data.indices] == [(1, 2, 3)]
    assert data.fo_sq[0] == pytest.approx(40.0 / k * 9.0 / 16.0) and data.sigma[0] == pytest.approx(2.0 / k)
    plain = fourier_data.build(indices, cs, fo, sigma, fc, f0, k)
    assert [tuple(h) for h in plain.indices] == [(1, 2, 3)]
    assert plain.fo_sq[0] != pytest.approx(data.fo_sq[0]) and plain.sigma[0] < data.sigma[0]
