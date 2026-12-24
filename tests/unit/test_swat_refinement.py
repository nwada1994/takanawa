"""SWAT in the refinement, the files and the listing (step 27b, docs/findings/swat.md); no shelxl."""

import re

import numpy as np
import pytest
from cctbx import miller
from cctbx.array_family import flex

from takanawa import job, refine, swat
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


def _first_error(r, cycles=4):
    """The message of the ValueError that cycle() raises within `cycles` cycles ('' for none)."""
    try:
        for _ in range(cycles):
            r.cycle()
    except ValueError as error:
        return str(error)
    return ""


def test_a_step_below_zero_stops_the_run():
    """Through cycle(): a start whose step takes U below 0 (SHELXL stops it at 0 and goes on,
    which takanawa does not reproduce)."""
    base, r = _refinement(g=0.4, u=4.0, true_g=0.6, true_u=1.0)
    assert _first_error(r).startswith("SWAT: U would become -1.3554 in cycle 1, below 0")


def test_a_step_above_one_for_g_stops_the_run():
    """Through cycle(): the multiplier 1 - g exp(-8 pi^2 U s^2) is zero or negative for the
    reflections of the lowest angles when g is above 1 (the input is refused by the policy;
    the cycles are held to the same bound)."""
    base, r = _refinement(g=0.9, u=2.0, true_g=1.4, true_u=2.0)
    message = _first_error(r)
    assert message.startswith("SWAT: g would become 1.1663 in cycle 1, above 1")
    assert r.swat.g > 1


def test_data_without_a_signal_stop_the_run_when_a_column_is_dropped(monkeypatch):
    """Intensities without a multiplier: U runs to a value where exp(-8 pi^2 U s^2) is nothing and
    the column of g is numerically zero, which the normal equations project out of the step
    (refine._regularize_unidentifiable_columns); the run stops with the cycle, whether or not the
    sign of the first step of g would have stopped it.  The shifts are the plain Gauss-Newton ones
    (without the damping of oscillating shifts, `refine.damped_shift`): the damping slows the run
    away of U so that none of the starts tried (g 0.1 to 0.6, U 1.5 to 5) reaches the zero column
    within 8 cycles: they stop at another bound first (g above 1, or g or U below 0) or go on."""
    monkeypatch.setattr(refine, "damped_shift", lambda shift, previous: np.array(shift, dtype=float))
    base, r = _refinement(g=0.4, u=2.5, true_g=0.0, true_u=1.0)
    message = _first_error(r, cycles=6)
    assert message.startswith("SWAT: the data do not determine g in cycle 3"), message
    assert r.swat.u > 50


def test_the_same_data_stop_at_the_bound_of_g_with_the_damping_of_oscillating_shifts():
    """With the rule (`refine.damped_shift`, as the product has it) the start of the test above
    (g 0.4, U 2.5; no signal) does not reach the zero column of g: its U runs away slower, the
    step of g is then large (g would become 12.46) and the run stops in cycle 3 at the bound
    of g, `above 1` (findings convergence-29, 9.10)."""
    base, r = _refinement(g=0.4, u=2.5, true_g=0.0, true_u=1.0)
    message = _first_error(r, cycles=6)
    assert re.match(r"SWAT: g would become [0-9.]+ in cycle 3, above 1", message), message
    assert "do not determine" not in message


def test_a_start_at_g_zero_is_not_stopped_by_its_zero_column_of_u():
    """The column of U is zero at g = 0 by definition; the step of g leaves that point."""
    base, r = _refinement(g=0.0, u=2.5, true_g=0.6, true_u=3.0)
    cycle = r.cycle()
    assert r.swat.grad_indices[1] in r.ls.regularized_columns
    assert r.swat.g > 0 and cycle.swat_rows is not None
    for _ in range(3):
        r.cycle()
    assert r.swat.g > 0.3


def test_the_checks_of_a_cycle_on_their_own():
    from takanawa.swat import Swat

    class Parameter:
        def __init__(self, value, index):
            self.value, self.index = value, index

    s = Swat(0.5, 2.0)
    s.parameters = [Parameter(0.5, 7), Parameter(2.0, 8)]
    s.check_cycle(1, 0.4, ())
    s.check_cycle(1, 0.0, (8,))                 # U column at g = 0
    with pytest.raises(ValueError, match="do not determine U in cycle 2"):
        s.check_cycle(2, 0.4, (8,))
    with pytest.raises(ValueError, match="do not determine g in cycle 1"):
        s.check_cycle(1, 0.0, (7,))
    s.parameters[0].value = 1.0001
    with pytest.raises(ValueError, match="g would become 1.0001 in cycle 4, above 1"):
        s.check_cycle(4, 0.9, ())
    s.parameters[0].value = 1.0
    s.check_cycle(4, 0.9, ())                   # g = 1 itself is the policy's (shelxl's) limit
    s.parameters[0].value = -0.0001
    with pytest.raises(ValueError, match="g would become -0.0001 in cycle 5, below 0"):
        s.check_cycle(5, 0.0, ())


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


def test_swat_with_extinction_or_twin_components_is_not_built():
    base, r = _refinement()
    from cctbx import xray
    ext = xray.shelx_extinction_correction(base.model.xray_structure.unit_cell(),
                                           base.model.wavelength, .1)
    ext.grad = True
    with pytest.raises(NotImplementedError, match="SWAT with EXTI or TWIN"):
        Refinement(base.model, base.fo_sq, extinction=ext, swat=swat.Swat(0.3, 2.0))


# ------------------------------------------------------------------ the files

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
