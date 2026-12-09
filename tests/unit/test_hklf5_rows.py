"""The rows of the normal equations of HKLF 5 data (step T-1a, second round, D-130, docs/findings/hklf5-abin-twst.md):
the derivative of the mixed intensity of each measurement with respect to the parameters of the atoms and to the
fractions (BASF) against central differences, and the sums of the rows against the normal equations that the rows of
a plain refinement of the same atoms make.  No shelxl; what SHELXL does is in tests/shelxl/test_hklf5.py."""

import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import job, normal_eqns

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

LAW2 = (1, 0, 0, 0, -1, 0, 0, 0, -1)
LAW3 = (0, 0, 1, 0, 1, 0, -1, 0, 0)
LAW4 = (0, 0, -1, 0, 1, 0, 1, 0, 0)
CELL = (7.914, 6.358, 10.858, 90.0, 97.5, 90.0)


@pytest.fixture(scope="module")
def synth():
    s = hs.structure("P 1 21/c 1", seed=7, d_min=1.3, cell=CELL)
    return s


def groups_of(synth, form):
    """(groups, BASF values or None) of a kind of HKLF 5 file: the groups of (index, batch) in the order of the lines."""
    idx = synth.indices[:90]
    law2 = lambda h: hs.apply_law(LAW2, h)
    law3 = lambda h: hs.apply_law(LAW3, h)
    law4 = lambda h: hs.apply_law(LAW4, h)
    if form == "component -2, observation 1":
        return [[(law2(h), -2), (h, 1)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:70]] + [[(law2(h), 2)] for h in idx[70:]], [0.3]
    if form == "component -1, observation 2":
        return [[(h, -1), (law2(h), 2)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:70]] + [[(law2(h), 2)] for h in idx[70:]], [0.3]
    if form == "components -1 and -2, observation 1":
        return [[(law2(h), -2), (law3(h), -1), (h, 1)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:]], [0.3]
    if form == "components -2 and -3, observation 1":
        return [[(law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:50]] + [[(law3(h), 3)] for h in idx[50:70]] \
            + [[(law2(h), 2)] for h in idx[70:]], [0.3, 0.2]
    if form == "four domains":
        return [[(law4(h), -4), (law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:40]] \
            + [[(law2(h), -2), (h, 1)] for h in idx[40:60]] + [[(law4(h), 4)] for h in idx[60:]], [0.3, 0.2, 0.1]
    if form == "component 1 and 2 with observation 3":
        return [[(h, -1), (law2(h), -2), (law3(h), 3)] for h in idx[:50]] + [[(law3(h), 3)] for h in idx[50:70]] \
            + [[(h, 1)] for h in idx[70:]], [0.3, 0.2]
    if form == "no BASF, two domains":
        return [[(law2(h), -2), (h, 1)] for h in idx[:50]] + [[(law2(h), 2)] for h in idx[50:]], None
    if form == "no BASF, three domains":
        return [[(law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:50]] + [[(law3(h), 3)] for h in idx[50:]], None
    if form == "one domain":
        return [[(law2(h), -1), (law3(h), -1), (h, 1)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:]], None
    if form == "absent observation":
        # the observation (batch 1) of a group is systematically absent (h 0 l with l odd, P2(1)/c) and its component (batch -1 or -2)
        # is the measurement, the label; the multiplier of EXTI is made from the label's index (T-1c fix, M1) and the column of a
        # fraction takes the label for the observation's part
        absent = [(h, 0, l) for l in (1, 3, 5, 7) for h in range(1, 6)]
        return [[(h, -1), (absent[i % len(absent)], 1)] for i, h in enumerate(idx[:20])] \
            + [[(h, -2), (absent[i % len(absent)], 1)] for i, h in enumerate(idx[20:40])] \
            + [[(law2(h), -2), (h, 1)] for h in idx[40:70]] + [[(law2(h), 2)] for h in idx[70:]], [0.3]
    if form == "a negative first scale":
        return [[(law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:50]] + [[(h, 1)] for h in idx[50:]], [0.7, 0.6]
    raise ValueError(form)


FORMS = ["component -2, observation 1", "component -1, observation 2", "components -1 and -2, observation 1",
         "components -2 and -3, observation 1", "four domains", "component 1 and 2 with observation 3",
         "no BASF, two domains", "no BASF, three domains", "one domain", "a negative first scale", "absent observation"]


def survives(synth, group):
    from cctbx import miller
    cs = synth.xs.crystal_symmetry()
    flags = np.asarray(miller.set(cs, flex.miller_index([tuple(h) for h, _ in group]),
                                  anomalous_flag=False).sys_absent_flags().data().as_numpy_array(), dtype=bool)
    return not flags.all()


def refinement_of(tmp_path, synth, form, exti=None, **kw):
    """The refinement (L.S. 0, built by the job) of HKLF 5 data of a kind, whose Fo^2 are the model's own with noise (with
    `exti`: the coefficient of EXTI that they are made with, m I of the mixed intensity I and the index of the observation line)."""
    groups, basf = groups_of(synth, form)
    groups = [g for g in groups if survives(synth, g)]
    n = max(abs(b) for g in groups for _, b in g)
    x = basf if basf is not None else [1.0 / n] * (n - 1)
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    if exti is not None:
        uc = synth.xs.unit_cell()

        def transform(g, fsq):
            intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
            return intensity * hs.exti_multiplier(exti, intensity, uc.d(g[-1][0]))
        kw = dict(kw, transform=transform)
    lines = hs.raw_lines(synth, groups, scale_of, noise=1.0, seed=4, absolute=1.0, **kw)
    ins = hs.ins_for(synth, basf=basf, extra_lines=(["EXTI %g" % exti] if exti is not None else [])).replace("FVAR 1.0", "FVAR 1.0001")
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    result = job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res", strict=True)
    return result.refinement


def left_out_of(hklf5, linearisation):
    """The intensities of the components of scale 1 that SHELXL's column of a fraction leaves out where the part of the observation
    (the observation line, or, where the observation is systematically absent, the label: the last component that is not) has the
    scale 1; the label itself is not left out."""
    left_out = np.zeros(len(hklf5.scale_index))
    for i in range(len(left_out)):
        label = hklf5.label_component[i]
        part_scale = hklf5.scale_index[i] if label < 0 else hklf5.component_scale_index[hklf5.offsets[i] + label]
        if part_scale == 1:
            for j in range(hklf5.offsets[i], hklf5.offsets[i + 1]):
                if hklf5.component_scale_index[j] == 1 and j - hklf5.offsets[i] != label:
                    linearisation.linearise(tuple(hklf5.component_hkl[j]))
                    left_out[i] += linearisation.observable
    return left_out


def mixed_intensity(refinement, shifts=None):
    """The calculated intensities (Fc^2 of the measurements, no scale) of the least-squares object of a fresh setup,
    with the independent parameters moved by `shifts`."""
    refinement._setup()
    ls = refinement.ls
    ls.build_up(objective_only=True)
    if shifts is None:
        return np.array(ls.fc_sq.data().as_numpy_array())
    rp = ls.reparametrisation
    rp.apply_shifts(flex.double(shifts))
    rp.linearise()
    rp.store()
    try:
        ls.build_up(objective_only=True)
        return np.array(ls.fc_sq.data().as_numpy_array())
    finally:
        rp.apply_shifts(flex.double(-np.asarray(shifts)))       # the structure is the refinement's: put it back
        rp.linearise()
        rp.store()


def central_difference(refinement, column, step):
    n = refinement.reparametrisation.n_independents
    plus, minus = np.zeros(n), np.zeros(n)
    plus[column], minus[column] = step, -step
    return (mixed_intensity(refinement, plus) - mixed_intensity(refinement, minus)) / (2 * step)


def columns_to_check(refinement):
    """Every fraction and a spread of the parameters of the atoms (x, y, z, U of the first two atoms, and the last)."""
    n = refinement.reparametrisation.n_independents
    fractions = [f.grad_index for f in refinement.twin_fractions if f.grad]
    return sorted(set(fractions) | set(range(0, 10)) | {n - 1 - len(fractions)}), fractions


@pytest.mark.parametrize("form", FORMS)
def test_the_rows_are_the_central_differences_of_the_mixed_intensity(tmp_path, synth, form):
    refinement = refinement_of(tmp_path, synth, form)
    refinement._setup()
    ls = refinement.ls
    ls.build_up(objective_only=True)
    rows = normal_eqns.hklf5_rows(ls)
    indices = ls.observations.fo_sq.indices()
    n = len(indices)
    grads = np.array([rows(i, indices[i]).as_numpy_array() for i in range(n)])
    columns, fractions = columns_to_check(refinement)
    assert bool(fractions) == (groups_of(synth, form)[1] is not None)
    hklf5 = refinement.hklf5
    linearisation = ls.one_h_linearisation
    # SHELXL's column of a fraction leaves the components of scale 1 out when the observation has the scale 1 (the
    # findings, `T-1a, second part`): it is the central difference plus the intensities of those components
    left_out = left_out_of(hklf5, linearisation)
    for column in columns:
        step = 1e-6 if column in fractions else 1e-7
        numeric = central_difference(refinement, column, step)
        if column in fractions:
            numeric = numeric + left_out
        scale = np.max(np.abs(numeric)) or 1.0
        assert np.max(np.abs(grads[:, column] - numeric)) <= 2e-6 * scale + 1e-9, (form, column)
    assert bool(left_out.any()) == (form in ("components -1 and -2, observation 1", "one domain"))
    # (the columns of the fractions that are not refined are not in the rows at all)
    assert grads.shape[1] == refinement.reparametrisation.n_independents


EXTI_FORMS = ["component -2, observation 1", "component -1, observation 2", "components -1 and -2, observation 1",
              "components -2 and -3, observation 1", "no BASF, three domains", "one domain", "absent observation"]


@pytest.mark.parametrize("form", EXTI_FORMS)
def test_the_rows_with_exti_are_the_central_differences_of_the_corrected_intensity(tmp_path, synth, form):
    """With EXTI the calculated intensity of a measurement is m I (I the mixed intensity, m of I and the index of the observation
    line): the column of each parameter of the atoms is the central difference of m I, the column of EXTI too, and the column of a
    fraction is the chain (m + m^3)/2 times the column without EXTI (SHELXL's, T-1c): the central difference plus the chain times
    the intensities of the components that the column leaves out."""
    refinement = refinement_of(tmp_path, synth, form, exti=0.5)
    refinement._setup()
    ls = refinement.ls
    ls.build_up(objective_only=True)
    rows = normal_eqns.hklf5_rows(ls)
    indices = ls.observations.fo_sq.indices()
    n = len(indices)
    grads = np.array([rows(i, indices[i]).as_numpy_array() for i in range(n)])
    columns, fractions = columns_to_check(refinement)
    exti_column = refinement.extinction.grad_index
    corrected = np.array(ls.fc_sq.data().as_numpy_array())
    multipliers = ls.extinction_multipliers
    assert multipliers.min() < 0.9 and multipliers.max() <= 1.0           # the extinction is not small
    chain = (multipliers + multipliers ** 3) / 2
    hklf5 = refinement.hklf5
    linearisation = ls.one_h_linearisation
    left_out = left_out_of(hklf5, linearisation)
    for column in sorted(set(columns) | {exti_column}):
        step = 1e-6 if column in fractions else 1e-7
        numeric = central_difference(refinement, column, step)
        if column in fractions:
            numeric = numeric + chain * left_out
        scale = np.max(np.abs(numeric)) or 1.0
        assert np.max(np.abs(grads[:, column] - numeric)) <= 2e-6 * scale + 1e-9, (form, column)
    assert grads.shape[1] == refinement.reparametrisation.n_independents


def test_the_extinction_multiplier_of_a_measurement_with_an_absent_observation_is_made_from_its_label(tmp_path, synth):
    """The groups of the form whose observation is systematically absent: the measurement is the component (its label), and its
    multiplier, the corrected intensity of the least squares, the multipliers of the statistics and the d of the groups of resolution
    are those of the label's index; everything else keeps the observation line's index (the same index)."""
    refinement = refinement_of(tmp_path, synth, "absent observation", exti=0.5)
    refinement._setup()
    ls = refinement.ls
    ls.build_up(objective_only=True)
    hklf5 = refinement.hklf5
    moved = hklf5.relabelled()
    assert len(moved) == 40 and not hklf5.label_component[np.setdiff1d(np.arange(len(hklf5.scale_index)), moved)].max() >= 0
    assert (hklf5.label_component[moved] == 0).all()
    uc = synth.xs.unit_cell()
    m = ls.extinction_multipliers
    raw = np.array(ls.fc_sq.data().as_numpy_array()) / m
    observation = hklf5.fo_sq.indices()
    gaps = []
    for i in range(len(m)):
        label = tuple(int(v) for v in hklf5.labels[i])
        expected = hs.exti_multiplier(0.5, raw[i], uc.d(label))
        assert m[i] == pytest.approx(expected, rel=1e-12)
        if i in moved:
            assert label != tuple(observation[i])
            # (the multiplier made from the observation line's spacing would be another number)
            gaps.append(abs(hs.exti_multiplier(0.5, raw[i], uc.d(tuple(observation[i]))) - m[i]) / m[i])
        else:
            assert label == tuple(observation[i])
    assert max(gaps) > 0.01 and min(gaps) > 0
    assert refinement.extinction_indices() is not None and list(refinement.extinction_indices()) == [tuple(h) for h in hklf5.labels.tolist()]
    arrays = refinement.variance_arrays()
    assert arrays["d"] == pytest.approx([uc.d(tuple(h)) for h in hklf5.labels.tolist()], rel=1e-12)


def test_a_fraction_that_is_not_refined_has_no_column_and_its_value_scales_the_lines(tmp_path, synth):
    refinement = refinement_of(tmp_path, synth, "no BASF, three domains")
    assert [f.grad for f in refinement.twin_fractions] == [False, False]
    assert [f.value for f in refinement.twin_fractions] == pytest.approx([1 / 3, 1 / 3])
    n_atoms = refinement.reparametrisation.n_independents
    assert n_atoms == 7 * 4          # x y z U of seven atoms: no column for a fixed fraction


@pytest.mark.parametrize("form", ["component -2, observation 1", "components -2 and -3, observation 1", "no BASF, three domains"])
def test_the_normal_equations_are_the_sums_of_the_rows(tmp_path, synth, form):
    refinement = refinement_of(tmp_path, synth, form)
    refinement._setup()
    refinement._set_weighting()
    ls = refinement.ls
    ls.build_up(objective_only=True)
    packed, rhs = normal_eqns.data_normal_equations(ls)
    rows = normal_eqns.hklf5_rows(ls)
    indices = ls.observations.fo_sq.indices()
    design = np.array([rows(i, indices[i]).as_numpy_array() for i in range(len(indices))])
    w = ls.weights.as_numpy_array()
    fo = ls.observations.fo_sq.data().as_numpy_array()
    fc = ls.fc_sq.data().as_numpy_array()
    k = ls.scale_factor()
    yo_grad, yc_grad = design.T @ (w * fo), design.T @ (w * fc)
    yc2, yoyc = np.sum(w * fc * fc), np.sum(w * fo * fc)
    normal = (design * w[:, None]).T @ design
    grad_k = (yo_grad - 2 * k * yc_grad) / yc2
    expected_rhs = k * (yo_grad - k * yc_grad) + grad_k * (yoyc - k * yc2)
    normal = normal * k * k + k * (np.outer(yc_grad, grad_k) + np.outer(grad_k, yc_grad)) + yc2 * np.outer(grad_k, grad_k)
    n = design.shape[1]
    scale = ls.sum_w_yo_sq()
    np.testing.assert_allclose(np.asarray(packed), (normal / scale)[np.triu_indices(n)], rtol=1e-10, atol=1e-12 * np.abs(normal).max() / scale)
    np.testing.assert_allclose(np.asarray(rhs), expected_rhs / scale, rtol=1e-8, atol=1e-10 * np.abs(expected_rhs).max() / scale)


def test_a_measurement_with_one_line_of_the_first_domain_is_the_plain_row_times_its_scale(tmp_path, synth):
    """The groups of a single line (batch 1) have the row of a plain reflection, times 1 - sum(BASF)."""
    refinement = refinement_of(tmp_path, synth, "component -2, observation 1")
    refinement._setup()
    ls = refinement.ls
    ls.build_up(objective_only=True)
    rows = normal_eqns.hklf5_rows(ls)
    indices = ls.observations.fo_sq.indices()
    hklf5 = refinement.hklf5
    single = [i for i in range(len(indices)) if hklf5.offsets[i + 1] == hklf5.offsets[i] and hklf5.scale_index[i] == 1][0]
    jac = ls.reparametrisation.jacobian_transpose_matching_grad_fc()
    ls.one_h_linearisation.linearise(indices[single])
    plain = (jac * ls.one_h_linearisation.grad_observable).as_numpy_array()
    row = rows(single, indices[single]).as_numpy_array()
    s1 = 1 - sum(f.value for f in refinement.twin_fractions)
    column = refinement.twin_fractions[0].grad_index
    expected = s1 * plain
    expected[column] = ls.one_h_linearisation.observable * (0 - 1)         # the only line: sum(scale 2) - sum(scale 1)
    np.testing.assert_allclose(row, expected, rtol=1e-12, atol=1e-12)


def run_cycles(tmp_path, synth, basf, groups, truth, cycles=15, extra=()):
    """The job at L.S. `cycles` for the groups, whose Fo^2 are the model's own for the fractions `truth` (no noise)."""
    n = len(truth) + 1
    x = truth
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    lines = hs.raw_lines(synth, [g for g in groups if survives(synth, g)], scale_of, absolute=1.0)
    ins = hs.ins_for(synth, basf=basf, ls=cycles, extra_lines=list(extra))
    (tmp_path / "r.ins").write_text(ins)
    (tmp_path / "r.hkl").write_text("\n".join(lines) + "\n")
    import io
    job.run(str(tmp_path / "r"), threads=1, stream=io.StringIO())
    return (tmp_path / "r.res").read_text(), (tmp_path / "r.lst").read_text(encoding="latin-1"), n


@pytest.mark.parametrize("truth,start", [([0.3], [0.2]), ([0.3, 0.2], [0.25, 0.1])])
def test_the_refinement_finds_the_fractions_that_the_data_were_made_with(tmp_path, synth, truth, start):
    law2, law3 = (lambda h: hs.apply_law(LAW2, h)), (lambda h: hs.apply_law(LAW3, h))
    idx = synth.indices[:90]
    groups = ([[(law2(h), -2), (h, 1)] for h in idx[:40]] + [[(h, 1)] for h in idx[40:60]] + [[(law2(h), 2)] for h in idx[60:]]
              if len(truth) == 1 else
              [[(law3(h), -3), (law2(h), -2), (h, 1)] for h in idx[:40]] + [[(law3(h), 3)] for h in idx[40:60]]
              + [[(law2(h), 2)] for h in idx[60:]])
    res, lst, n = run_cycles(tmp_path, synth, start, groups, truth)
    found = [float(w) for line in res.splitlines() if line.startswith("BASF") for w in line.split()[1:]]
    assert found == pytest.approx(truth, abs=2e-4)
    # the table of the parameters has a row for each of them, numbered after the free variables, and an su
    table = [line for line in lst.splitlines() if " BASF " in line and "shift/esd" not in line]
    assert len(table) >= len(truth)
    assert "R1 =" in lst


def test_the_run_at_l_s_15_names_a_group_form_whose_su_is_not_verified_and_goes_on(tmp_path, synth):
    law2, law3 = (lambda h: hs.apply_law(LAW2, h)), (lambda h: hs.apply_law(LAW3, h))
    idx = synth.indices[:90]
    groups = [[(law3(h), -1), (law2(h), -1), (h, 2)] for h in idx[:30]] + [[(h, 1)] for h in idx[30:60]] + [[(law2(h), 2)] for h in idx[60:]]
    import io
    x = [0.3]
    lines = hs.raw_lines(synth, [g for g in groups if survives(synth, g)], lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2],
                         absolute=1.0)
    (tmp_path / "r.ins").write_text(hs.ins_for(synth, basf=[0.3], ls=3))
    (tmp_path / "r.hkl").write_text("\n".join(lines) + "\n")
    out = io.StringIO()
    job.run(str(tmp_path / "r"), threads=1, stream=out)
    assert "Warning: 30 groups of the HKLF 5 data have two or more components of batch 1 or -1" in out.getvalue()
    assert "R1 =" in out.getvalue()


def test_an_atom_whose_u_is_below_the_floor_of_the_lines_of_the_components_is_refused(tmp_path):
    """The Debye-Waller floor is taken at the highest resolution of all the lines, the components' too (SHELXL caps the exponent
    of every line it calculates: with N1 at U = -0.06 and the observations to 1.4 A, components to 0.9 A, its R1 is 0.1995
    where the uncapped Fc^2 give 0.2019, the findings, `T-1a, second part`)."""
    import random
    s = hs.structure("P 1 21/c 1", seed=7, d_min=0.9, cell=CELL)
    uc = s.xs.unit_cell()
    near = [h for h in s.indices if uc.d(tuple(h)) > 1.4]
    far = [h for h in s.indices if uc.d(tuple(h)) < 1.0]
    rng = random.Random(4)
    groups = [[(rng.choice(far), -2), (rng.choice(near), 1)] for _ in range(80)] + [[(h, 1)] for h in near[:60]]
    lines = hs.raw_lines(s, [g for g in groups if survives(s, g)], lambda b: 0.7 if abs(b) == 1 else 0.3, absolute=1.0)
    ins = hs.ins_for(s, basf=[0.3]).replace("N1 2 0.03750 0.43365 0.06986 11.00000 0.03",
                                            "N1 2 0.03750 0.43365 0.06986 11.00000 -0.060").replace("FVAR 1.0", "FVAR 1.0001")
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    with pytest.raises(NotImplementedError, match="HKLF 5 with an atom whose U is below the floor"):
        job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res", strict=True)
    # the same atom with the components inside the resolution of the observations: no floor to reach
    near_only = [[(rng.choice(near), -2), (rng.choice(near), 1)] for _ in range(80)] + [[(h, 1)] for h in near[:60]]
    lines = hs.raw_lines(s, [g for g in near_only if survives(s, g)], lambda b: 0.7 if abs(b) == 1 else 0.3, absolute=1.0)
    (tmp_path / "y.ins").write_text(ins)
    (tmp_path / "y.hkl").write_text("\n".join(lines) + "\n")
    assert job.refine_files(tmp_path / "y.ins", tmp_path / "y.hkl", tmp_path / "y.res", strict=True).refinement.hklf5.d_min() > 1.3


def test_exti_with_a_negative_mixed_intensity_that_makes_the_multiplier_not_a_number_is_refused(tmp_path, synth):
    """BASF 0.7 and 0.6 (a first scale of -0.3) and an EXTI that is large for them: 1 + 0.001 x I lambda^3 / sin 2 theta is negative for
    a group, and the multiplier is not a number (SHELXL's own wR2 is NaN then, and it stops): takanawa says so in its own words."""
    groups, basf = groups_of(synth, "a negative first scale")
    groups = [g for g in groups if survives(synth, g)]
    x = basf
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    lines = hs.raw_lines(synth, groups, scale_of, noise=1.0, seed=4, absolute=1.0)
    ins = hs.ins_for(synth, basf=basf, extra_lines=["EXTI 1.0"]).replace("FVAR 1.0", "FVAR 1.0001")
    (tmp_path / "x.ins").write_text(ins)
    (tmp_path / "x.hkl").write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="the extinction multiplier of a measurement is not a number"):
        job.refine_files(tmp_path / "x.ins", tmp_path / "x.hkl", tmp_path / "x.res", strict=True)
