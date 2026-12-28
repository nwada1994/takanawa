"""SWAT in the refinement, the files and the listing (step 27b, docs/findings/swat.md); no shelxl."""

import re
import sys
from pathlib import Path

import numpy as np
import pytest
from cctbx import miller
from cctbx.array_family import flex

from takanawa import job, swat
from takanawa.refine import Refinement
from takanawa.shelx import build

from test_distance_restraints import probe


def _data(text, g, u, dmin=2.0):
    """The reflections of the model with the intensities times A^2 (the form the cycles use)."""
    hkl = probe.data(text, dmin=dmin)
    xs = build.build(text).xray_structure
    rows = []
    for line in hkl.splitlines():
        try:
            h, k, l = (int(line[i:i + 4]) for i in (0, 4, 8))
            intensity, sigma = float(line[12:20]), float(line[20:28])
        except ValueError:
            rows.append(line)
            continue
        s_sq = swat.s_squared(xs.unit_cell(), [(h, k, l)], False)
        a = swat.multipliers(s_sq, g, u)[0][0]
        rows.append("%4d%4d%4d%8.2f%8.2f" % (h, k, l, intensity * a * a, sigma))
    return "\n".join(rows) + "\n"


def _refinement(g=0.4, u=2.5, true_g=0.6, true_u=3.0):
    text = probe.micro()
    hkl = _data(text, true_g, true_u)
    base = probe.base.refinement(text, hkl)
    r = Refinement(base.model, base.fo_sq, swat=swat.Swat(g, u))
    # the first build finds its scale with the weights 1/sigma^2, as for an osf of 1.0 (the numbers of the tests below were made so;
    # the osf^2 start is compared with it in the first test below and in test_first_scale.py)
    r.scale = None
    r._setup()
    return base, r


def test_the_calculation_after_the_cycles_is_the_same_from_osf_squared_and_from_the_weights_of_sigma():
    """The builds of `evaluate` go on until the scale factor stops changing, so the start of the first one (osf^2 of the input, or the
    least squares with the weights 1/sigma^2 that the other tests here start from) is not in the answer, with SWAT as without it."""
    base, from_sigma = _refinement()
    from_osf = Refinement(base.model, base.fo_sq, swat=swat.Swat(0.4, 2.5))
    assert from_osf.scale == pytest.approx(base.model.free_variables[0] ** 2, rel=1e-12) and from_sigma.scale is None
    stats_sigma, stats_osf = from_sigma.evaluate(), from_osf.evaluate()
    assert from_sigma.swat.clamp and from_osf.swat.clamp
    assert from_osf.scale == pytest.approx(from_sigma.scale, rel=1e-5)
    assert stats_osf.wr2 == pytest.approx(stats_sigma.wr2, rel=1e-5)


def test_two_parameters_more_and_their_names():
    base, r = _refinement()
    assert r.n_parameters == base.n_parameters + 2
    g_index, u_index = r.swat.grad_indices
    assert r._parameter_names()[g_index] == ("SWAT", "1")
    assert r._parameter_names()[u_index] == ("SWAT", "2")
    assert r._first_extra_number == 2


def test_the_calculated_intensity_is_the_squared_multiplier_times_f_squared():
    base, r = _refinement(g=0.8, u=5.0)
    xs = r.model.xray_structure
    for clamp in (False, True):
        r.swat.clamp = clamp
        r._setup()
        r.ls.build_up(objective_only=True)
        fo = r.ls.observations.fo_sq
        f_sq = np.abs(miller.set(xs.crystal_symmetry(), fo.indices(), anomalous_flag=True)
                      .structure_factors_from_scatterers(xs, algorithm="direct").f_calc()
                      .data().as_numpy_array()) ** 2
        s_sq = swat.s_squared(xs.unit_cell(), fo.indices(), clamp)
        a = swat.multipliers(s_sq, 0.8, 5.0)[0]
        assert r.ls.fc_sq.data().as_numpy_array() == pytest.approx(a * a * f_sq, rel=1e-9)


def test_the_cycles_do_not_limit_the_spacing_and_the_calculation_after_them_does():
    base, r = _refinement(g=0.8, u=5.0)
    r.swat.clamp = False
    r._setup()
    r.ls.build_up(objective_only=True)
    free = r.ls.fc_sq.data().as_numpy_array()
    r.evaluate()                      # the calculation after the cycles
    assert r.swat.clamp
    limited = r.ls.fc_sq.data().as_numpy_array()
    s_sq = swat.s_squared(r.model.xray_structure.unit_cell(), r.ls.observations.fo_sq.indices(), False)
    long_spacing = s_sq < 1 / (4 * 6.5 ** 2)
    assert long_spacing.any()
    assert limited[~long_spacing] == pytest.approx(free[~long_spacing], rel=1e-9)
    assert not np.allclose(limited[long_spacing], free[long_spacing], rtol=1e-3)
    # a cycle goes back to the form without the limit
    r.cycle()
    assert not r.swat.clamp


def test_cycles_move_g_and_u_toward_the_values_of_the_data():
    base, r = _refinement(g=0.45, u=2.5, true_g=0.6, true_u=3.0)
    start = r.swat.values
    for _ in range(6):
        cycle = r.cycle()
    assert cycle.swat_rows is not None and len(cycle.swat_rows) == 2
    assert [row[0] for row in cycle.swat_rows] == [2, 3]
    assert [row[4] for row in cycle.swat_rows] == [1, 2]
    g, u = r.swat.values
    assert (g, u) != start
    assert abs(g - 0.6) < 0.15 and abs(u - 3.0) < 1.0
    assert all(row[2] > 0 for row in cycle.swat_rows)           # the su


def test_the_osf_of_a_refinement_is_that_of_the_last_cycle():
    base, r = _refinement()
    r.cycle()
    r.cycle()
    last = r.ls.scale_factor()
    r.evaluate()                      # the calculation after the cycles has another scale
    assert r.fvar()[0] ** 2 == pytest.approx(last, rel=1e-12)
    assert r.ls.scale_factor() != pytest.approx(last, rel=1e-12)


def _converged(g, u, **kwargs):
    """g and U after enough cycles from (g, u) near the values of the data."""
    base, r = _refinement(g=g, u=u, **kwargs)
    for _ in range(40):
        r.cycle()
    return r.swat.values


def test_a_step_below_zero_ends_at_zero_and_the_cycles_go_on():
    """A start whose step takes U below 0: SHELXL lists 0 with the shift of the step and goes on, and so does takanawa
    (docs/findings/swat.md, "The range"); the refinement ends at the values of the data."""
    base, r = _refinement(g=0.4, u=4.0, true_g=0.6, true_u=1.0)
    first = r.cycle()
    assert r.swat.u == 0 and first.swat_rows[1][1] == 0.0 and first.swat_rows[1][3] < 0
    for _ in range(40):
        r.cycle()
    assert r.swat.values == pytest.approx(_converged(0.6, 1.0, true_g=0.6, true_u=1.0), abs=1e-4)


def test_g_above_one_is_not_a_bound():
    base, r = _refinement(g=0.9, u=2.0, true_g=1.4, true_u=2.0)
    r.cycle()
    assert r.swat.g > 1
    for _ in range(20):
        r.cycle()
    assert r.swat.g > 1.2
    assert r.swat.values == pytest.approx(_converged(1.4, 2.0, true_g=1.4, true_u=2.0), abs=1e-4)


def test_data_without_a_signal_end_at_g_near_zero_without_a_stop():
    """Intensities without a multiplier: the column of U is nothing where g is 0 (it is listed with SHELXL's su of such a
    column), and the end of the cycles says that g and U are not determined."""
    base, r = _refinement(g=0.4, u=0.5, true_g=0.0, true_u=1.0)
    listed = []
    for _ in range(10):
        cycle = r.cycle()
        listed += [row for row in cycle.swat_rows if row[2] == swat.NO_SU]
        assert r.swat.u > 0
    assert r.swat.g < 0.05
    assert listed and all(row[3] == 0.0 for row in listed)
    assert r.swat.undetermined(len(r.cycles))


@pytest.mark.parametrize("true,start", [((0.9, 1.0), (0.2, 5.0)),      # the cycles oscillate
                                        ((1.5, 1.0), (0.2, 0.5)),      # U at 0, g near 1
                                        ((1.5, 1.0), (0.8, 40.0))])    # g at 0, U far out
def test_starts_that_end_elsewhere_than_shelxls_say_that_g_and_u_are_not_determined(true, start):
    """Starts from which SHELXL reaches the values of the data and takanawa ends elsewhere without an error
    (docs/findings/swat.md)."""
    base, r = _refinement(g=start[0], u=start[1], true_g=true[0], true_u=true[1])
    for _ in range(40):
        r.cycle()
    values = r.swat.values
    assert values != pytest.approx(_converged(*true, true_g=true[0], true_u=true[1]), abs=1e-2)
    assert r.swat.undetermined(len(r.cycles))


@pytest.mark.parametrize("start,true", [((0.45, 2.5), (0.6, 3.0)), ((0.4, 4.0), (0.6, 1.0)), ((0.0, 2.5), (0.6, 3.0)),
                                        ((0.5, 0.0), (0.6, 3.0))])
def test_a_run_that_reaches_the_values_has_no_warning(start, true):
    """A step that takes U below 0 in the first cycle (0.4, 4), a start at g = 0 whose column of U is nothing by definition and
    a start at U = 0: the cycles leave them, and nothing is said."""
    base, r = _refinement(g=start[0], u=start[1], true_g=true[0], true_u=true[1])
    assert not r.swat.undetermined(0)
    for _ in range(40):
        r.cycle()
    assert not r.swat.undetermined(len(r.cycles))


def test_the_warning_of_the_end_of_the_cycles_is_in_the_listing_and_the_terminal(tmp_path, capsys):
    text = probe.micro().replace("L.S. 1", "L.S. 8")
    hkl = _data(text, 0.9, 1.0)
    (tmp_path / "t.ins").write_text(text.replace("FVAR", "SWAT 0.2 5\nFVAR", 1), encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    import io
    stream = io.StringIO()
    job.run(str(tmp_path / "t"), threads=1, stream=stream)
    lst = (tmp_path / "t.lst").read_text(encoding="latin-1")
    for out in (lst, stream.getvalue()):
        assert out.count("Warning: SWAT g and U are not determined") == 1
    # after the last cycle, before the final results
    assert lst.index("before cycle   8") < lst.index("SWAT g and U are not determined") < lst.index("Final Structure Factor Calculation")


def test_a_step_that_takes_g_and_u_both_to_zero_stops():
    """Without a signal g and U are not determined, and a step can take both below 0 (from there SHELXL goes on, takanawa
    cannot: `Swat.after_cycle`)."""
    base, r = _refinement(g=0.4, u=2.5, true_g=0.0, true_u=1.0)
    with pytest.raises(ValueError, match="g and U would both fall to 0 or below in cycle 4"):
        for _ in range(10):
            r.cycle()


def test_a_start_at_u_zero_leaves_it():
    """At U = 0 the multiplier is 1 - g for every reflection, so the column of g is that of the scale factor: the
    damping that SHELXL applies to its matrix with the scale factor keeps the step of g small (swat.scale_damping)."""
    base, r = _refinement(g=0.5, u=0.0, true_g=0.6, true_u=3.0)
    for _ in range(40):
        r.cycle()
        assert r.swat.g < 2
    assert r.swat.values == pytest.approx(_converged(0.6, 3.0, true_g=0.6, true_u=3.0), abs=1e-4)


def test_a_start_at_g_zero_is_not_stopped_by_its_zero_column_of_u():
    """The column of U is zero at g = 0 by definition; the step of g leaves that point."""
    base, r = _refinement(g=0.0, u=2.5, true_g=0.6, true_u=3.0)
    cycle = r.cycle()
    assert r.swat.grad_indices[1] in r.ls.regularized_columns
    assert r.swat.g > 0 and cycle.swat_rows is not None
    for _ in range(3):
        r.cycle()
    assert r.swat.g > 0.3


def test_the_values_at_the_ends_of_the_range_after_a_cycle():
    from takanawa.swat import Swat

    class Parameter:
        def __init__(self, value, index):
            self.value, self.index = value, index

    def after(g, u):
        s = Swat(0.5, 2.0)
        s.parameters = [Parameter(g, 7), Parameter(u, 8)]
        s.after_cycle(3)
        return s.values

    assert after(1.3, 2.0) == (1.3, 2.0)             # g has no upper limit
    assert after(-0.1, 2.0) == (0.0, 2.0)
    assert after(0.4, -1.0) == (0.4, 0.0)
    assert after(0.0, 2.0) == (0.0, 2.0) and after(0.4, 0.0) == (0.4, 0.0)
    # both at 0 or below: SHELXL goes on from there, takanawa cannot (its scale factor is solved apart)
    for g, u in ((-0.1, -1.0), (0.0, -1.0), (-0.1, 0.0), (0.0, 0.0)):
        with pytest.raises(ValueError, match="g and U would both fall to 0 or below in cycle 3"):
            after(g, u)


def test_the_damping_of_a_column_parallel_to_the_scale_factor():
    """swat.scale_damping: nothing while the columns of g and U keep more than 1 % of their diagonal after the scale
    factor is taken out, else what SHELXL's damping of the matrix with the scale factor adds."""
    v, yc2, norm, damping = np.array([0.0, 3.0, 4.0]), 2.0, 5.0, 0.0007
    share_g, share_u = 3.0 ** 2 / 10.0, 4.0 ** 2 / 10.0
    assert swat.scale_damping(np.array([1.0, share_g, share_u]), (v, yc2), norm, (1, 2), damping) == []
    entries = swat.scale_damping(np.array([1.0, 0.0, share_u]), (v, yc2), norm, (1, 2), damping)
    lost = 1 - 1.0007 ** -2
    assert entries == [(1, 1, pytest.approx(share_g * lost)), (2, 2, pytest.approx(share_u * lost)),
                       (1, 2, pytest.approx(12.0 / 10.0 * damping / (1 + damping)))]
    # g at 0 has no column of U at all, and nothing is added for it
    assert swat.scale_damping(np.array([1.0, 1.0, 0.0]), (np.array([0.0, 0.1, 0.0]), yc2), norm, (1, 2), damping) == []
    assert swat.scale_damping(np.array([1.0, 0.0, 0.0]), (v, yc2), norm, (1, 2), 0.0) == []


def test_the_diagonal_that_scale_damping_gets_is_that_of_the_packed_matrix(monkeypatch):
    """It is taken with scitbx's method: numpy reads a flex array element by element, so np.asarray of the whole packed
    triangle took 3 s and 1.5 GB for 6813 parameters."""
    base, r = _refinement()
    seen = []
    real = swat.scale_damping

    def record(diagonal, *args):
        seen.append(diagonal)
        return real(diagonal, *args)

    monkeypatch.setattr(swat, "scale_damping", record)
    r.ls.build_up()
    expected = r.ls.normal_matrix_packed_u().matrix_packed_u_diagonal().as_numpy_array()
    assert len(seen) == 1 and isinstance(seen[0], np.ndarray)
    assert seen[0] == pytest.approx(expected, rel=1e-12)


def test_the_added_damping_makes_the_step_of_the_matrix_with_the_scale_factor():
    """SHELXL damps the whole matrix, the row of the scale factor k included, and eliminating k from it gives
    M (1 + l on the diagonal) - v v^T / (c (1 + l)).  takanawa eliminates first (M - v v^T / c), adds `scale_damping` and
    lets scitbx damp the diagonal: the same matrix."""
    rng = np.random.default_rng(1)
    a = rng.normal(size=(12, 4))
    full = a.T @ a                                              # k, g, U and one more parameter
    c, v, m = full[0, 0], np.concatenate([[0.0], full[0, 1:]]), np.zeros((4, 4))
    m[1:, 1:] = full[1:, 1:]
    v = v[1:]
    reduced = m[1:, 1:] - np.outer(v, v) / c
    damping = 0.2
    entries = swat.scale_damping(np.zeros(3), (np.array(v), c), 1.0, (0, 1), damping)
    assert len(entries) == 3
    for i, j, value in entries:
        reduced[i, j] += value
        if i != j:
            reduced[j, i] += value
    reduced[np.diag_indices(3)] *= 1 + damping
    damped = full.copy()
    damped[np.diag_indices(4)] *= 1 + damping
    wanted = damped[1:, 1:] - np.outer(damped[1:, 0], damped[0, 1:]) / damped[0, 0]
    assert reduced[:2, :2] == pytest.approx(wanted[:2, :2], rel=1e-12)


def test_the_kept_solution_of_a_cycle_has_the_columns_that_the_data_did_not_see():
    """The tables that are made later (--gpu) list the su of such a column as SHELXL does."""
    from types import SimpleNamespace
    from takanawa import cycle_tables
    ls = SimpleNamespace(_scale=1.0, swat_unseen=(2,), covariance_matrix=lambda: None, covariance_scale=lambda: 1.0,
                         scale_factor=lambda: 1.0)
    assert cycle_tables.Solved(ls).swat_unseen == (2,)
    del ls.swat_unseen
    assert cycle_tables.Solved(ls).swat_unseen == ()


def test_swat_is_numbered_after_the_basf_in_the_rows_of_a_cycle(tmp_path):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
    import probe_twin_synth
    ins, hkl = probe_twin_synth.case(79, .3, cycles=1)
    (tmp_path / "t.ins").write_text(ins.replace("FVAR", "SWAT 0.4 2.5\nFVAR", 1), encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    cycle = job.refine_files(tmp_path / "t.ins", strict=True).cycles[0]
    assert cycle.basf_row[0] == 2 and [row[0] for row in cycle.swat_rows] == [3, 4]


def test_the_covariance_of_the_cycles_is_built_apart_from_the_final_state():
    base, r = _refinement()
    r.cycle()
    r.evaluate()
    final = r.ls
    fc_sq = final.fc_sq.data().as_numpy_array().copy()
    r.build_covariance()
    assert r.ls is final and r.covariance_ls() is not final
    assert r.swat.clamp
    assert r.ls.fc_sq.data().as_numpy_array() == pytest.approx(fc_sq, rel=0, abs=0)
    variance = r.covariance_ls().covariance_matrix().matrix_packed_u_diagonal()
    assert all(variance[i] > 0 for i in r.swat.grad_indices)


def test_swat_with_extinction_is_not_built():
    base, r = _refinement()
    from cctbx import xray
    ext = xray.shelx_extinction_correction(base.model.xray_structure.unit_cell(),
                                           base.model.wavelength, .1)
    ext.grad = True
    with pytest.raises(NotImplementedError, match="SWAT with EXTI"):
        Refinement(base.model, base.fo_sq, extinction=ext, swat=swat.Swat(0.3, 2.0))


# ------------------------------------------------------------------ the files

def test_the_fourier_data_of_a_general_twin_have_a_of_the_measurements_own_index(tmp_path):
    """A measurement whose first component the space group extinguishes is written under the index of a component.  With SWAT
    its |F0| is |A| times that of the component's line, A at the measurement's own index (what SHELXL has where the matrix
    does not keep the metric: the two indices have other spacings)."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shelxl"))
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
    import groups_synth
    import twin_inputs
    cell = groups_synth.make("P 1 21/c 1", 415, special=False)[0]
    ins, hkl, _ = twin_inputs.make("P 1 21/c 1", 415, (1, 0, 0, 0, 1, 0, 1, 0, 1), 2, fractions=[.55, .45], cycles=1,
                                   absent=True, cell=cell)
    ins = ins.replace("L.S. 1", "L.S. 0").replace("FVAR 1.0", "SWAT 0.5 2\nFVAR 0.9", 1)
    (tmp_path / "t.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    r = job.refine_files(tmp_path / "t.ins", strict=True).refinement
    written, own, moved = r.written_rows()
    assert moved.any()
    a_own = r._swat_multipliers_after_cycles(own[moved])
    assert not np.allclose(a_own, r._swat_multipliers_after_cycles(written[moved]), rtol=1e-3)
    fo = r.fourier_observations()
    f0 = r.fourier_f0(fo, r.fourier_indices())
    assert f0[moved] == pytest.approx(np.abs(a_own * r.line_f0(written[moved], own[moved], lines=True)), rel=1e-12)
    data = r.fourier_data()
    a = r.class_multipliers(data, data.indices)
    last = moved[data.last]
    assert last.any()
    assert a[last] == pytest.approx(r._swat_multipliers_after_cycles(own[data.last[last]]), rel=1e-12)
    assert a[~last] == pytest.approx(r._swat_multipliers_after_cycles(data.indices[~last]), rel=1e-12)


def _run(tmp_path, swat_line, hkl_g=0.6, hkl_u=3.0, ls=0, extra="LIST 4\n"):
    text = probe.micro().replace("L.S. 1", "L.S. %d" % ls)
    hkl = _data(text, hkl_g, hkl_u)
    ins = text.replace("FVAR", extra + swat_line + "\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    import io
    job.run(str(tmp_path / "t"), threads=1, stream=io.StringIO())
    return ((tmp_path / "t.res").read_text(encoding="latin-1"),
            (tmp_path / "t.lst").read_text(encoding="latin-1"),
            (tmp_path / "t.fcf").read_text(encoding="latin-1"))


@pytest.mark.parametrize("line,written", [
    ("SWAT", "SWAT    0.800000    5.0000"), ("SWAT .1", "SWAT    0.100000    5.0000"),
    ("SWAT 0 2", "SWAT    0.000000    2.0000"), ("SWAT 0.3 2.5", "SWAT    0.300000    2.5000")])
def test_l_s_0_writes_the_values_back_unchanged(tmp_path, line, written):
    res, lst, fcf = _run(tmp_path, line)
    lines = res.splitlines()
    assert written in lines
    # after WGHT, before FVAR, and the instruction of the input is not kept
    assert lines.index(written) == [i for i, l in enumerate(lines) if l.startswith("WGHT")][0] + 1
    assert lines[lines.index(written) + 1].startswith("FVAR")
    assert sum(l.startswith("SWAT") for l in lines) == 1
    values = [float(w) for w in written.split()[1:]]
    assert " Final diffuse solvent parameters (SWAT) are%10.5f%10.5f" % tuple(values) in lst
    assert "Total number of l.s. parameters =    57" in lst


def test_list_4_has_the_corrected_fc_squared(tmp_path):
    res, lst, fcf = _run(tmp_path, "SWAT 0.8 5")
    plain = _run(tmp_path / "plain", "SWAT 0 5") if (tmp_path / "plain").mkdir() is None else None
    rows = {}
    for text, label in ((fcf, "swat"), (plain[2], "plain")):
        for line in text.splitlines():
            w = line.split()
            if len(w) == 7 and w[6] == "o":
                rows.setdefault(label, {})[tuple(int(x) for x in w[:3])] = (float(w[3]), float(w[4]))
    cell = build.build(probe.micro()).xray_structure.unit_cell()
    for h in [(1, 0, 0), (0, 1, 1), (2, 0, 0), (3, 0, 0), (4, 1, 2)]:
        s_sq = swat.s_squared(cell, [h], True)
        a = swat.multipliers(s_sq, 0.8, 5.0)[0][0]
        assert rows["swat"][h][0] == pytest.approx(a * a * rows["plain"][h][0], abs=0.01 + 1e-4 * rows["plain"][h][0])
    # F(calc) maximum is that of A |F|
    assert float(re.search(r"_shelx_F_calc_maximum\s+(\S+)", fcf).group(1)) < \
        float(re.search(r"_shelx_F_calc_maximum\s+(\S+)", plain[2]).group(1))


def test_the_parameter_table_and_the_shift_line_of_a_refinement(tmp_path):
    res, lst, fcf = _run(tmp_path, "SWAT 0.4 2.5", ls=3, extra="")
    assert re.search(r"^ +2 +\d+\.\d{5} +\d+\.\d{5} +-?\d+\.\d{3}   SWAT  1 $", lst, re.M)
    assert re.search(r"^ +3 +\d+\.\d{5} +\d+\.\d{5} +-?\d+\.\d{3}   SWAT  2 $", lst, re.M)
    final = re.search(r"Final diffuse solvent parameters \(SWAT\) are +(\S+) +(\S+)", lst)
    swat_line = [l for l in res.splitlines() if l.startswith("SWAT")][0].split()
    assert float(swat_line[1]) == pytest.approx(float(final.group(1)), abs=1e-5)
    assert float(swat_line[2]) == pytest.approx(float(final.group(2)), abs=1e-4)


def test_the_final_statistics_of_a_refinement_are_at_the_osf_of_the_last_cycle(tmp_path):
    """L.S. > 0 with SWAT: the statistics after the cycles come from `statistics_at_osf`, the
    one pass at the squared osf of the last cycle (job.py), so the scale of R1 is FVAR(1)^2, and
    the scale K of the pass and of the .fcf is that pass's; without it the statistics would be
    those of evaluate()'s self-consistent K (review R6 of step 27b)."""
    text = probe.micro().replace("L.S. 1", "L.S. 4")
    hkl = _data(text, 0.6, 3.0)
    ins = text.replace("FVAR", "SWAT 0.4 2.5\nFVAR", 1)
    (tmp_path / "t.ins").write_text(ins, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(hkl, encoding="latin-1")
    result = job.refine_files(tmp_path / "t.ins", strict=True)
    refinement = result.refinement
    assert result.final.r1_scale == pytest.approx(result.fvar[0] ** 2, rel=1e-12)
    assert refinement.k_res == pytest.approx(result.fvar[0] ** 2, rel=1e-12)
    again = refinement.statistics_at_osf(refinement.k_res)
    assert again.wr2 == result.final.wr2 and again.goof == result.final.goof
    # evaluate() alone has the K of its own pass, not the osf of the last cycle
    plain = refinement.evaluate()
    assert plain.r1_scale != result.final.r1_scale
