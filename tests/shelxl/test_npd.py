"""Non-positive definite (NPD) and runaway temperature factors, shelxl against takanawa
(spec §8.7, docs/findings/npd.md).

probe.npd_ins_text() puts a carbon where the probe has its cobalt, so the anisotropic U of C9
goes NPD in the first cycle.  shelxl flags it in name.lst and after the statistics, holds its U
at a sphere of -0.001 however many cycles it runs, and finishes; so does takanawa.
probe.npd_empty_ins_text() puts an atom where there is no electron density: its U grows to the
bounds shelxl keeps.  probe.npd_axis_ins_text() is a P2 structure with NPD atoms on the 2-fold
axis and in general positions, with the shifts switched off.  Runs shelxl only where it is
installed.
"""

import io
import re

import pytest

from takanawa import job
from takanawa.dev import compare, shelxl

import npd_scenarios as npd
import probe
import test_stop_read as stop

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

NPD_ATOM = "C9"
NPD_FLAG = re.compile(r"(\S+)\s+\*\* NON POSITIVE DEFINITE \*\*")
NPD_WARNING = re.compile(r"\*\* Warning:\s+\d+\s+atoms may be split and\s+(\d+)\s+atoms NPD \*\*")
SUMMARY = re.compile(r"^.*atoms may be split and.*$", re.M)


def write_inputs(directory, ls_cycles, ins=probe.npd_ins_text, hkl=probe.npd_hkl_text):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "npd.ins").write_text(ins(ls_cycles=ls_cycles), encoding="latin-1")
    (directory / "npd.hkl").write_text(hkl(), encoding="latin-1")


def shelxl_run(directory, ls_cycles, **inputs):
    """(name.lst, name.res, terminal output) of shelxl at L.S. ls_cycles, one thread."""
    write_inputs(directory, ls_cycles, **inputs)
    proc = shelxl.run(directory, "npd", flags=("-t1",), mem="2g")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    return ((directory / "npd.lst").read_text(encoding="latin-1"),
            (directory / "npd.res").read_text(encoding="latin-1"), proc.stdout)


def takanawa_run(directory, ls_cycles, **inputs):
    """(name.lst, name.res, terminal output) of takanawa at L.S. ls_cycles."""
    write_inputs(directory, ls_cycles, **inputs)
    stream = io.StringIO()
    job.run(str(directory / "npd"), stream=stream)
    return ((directory / "npd.lst").read_text(encoding="latin-1"),
            (directory / "npd.res").read_text(encoding="latin-1"), stream.getvalue())


def npd_flagged(lst):
    """The atoms that shelxl's .lst marks '** NON POSITIVE DEFINITE **'."""
    return [m.group(1) for m in NPD_FLAG.finditer(lst)]


def summary_line(text):
    """The line with the counts of the atoms that may be split and of the NPD ones, stripped."""
    lines = SUMMARY.findall(text)
    assert lines, text[-2000:]
    return lines[-1].strip()


def errors(output):
    """The ' ** ... ** ' lines that are errors (not the warning of the NPD count, nor shelxl's advice
    about extinction)."""
    return [line for line in output.splitlines()
            if line.startswith(" **") and "Warning" not in line and "Extinction" not in line]


def res_u(res, label):
    """U11 U22 U33 U23 U13 U12 of an atom in a .res (the second line of an anisotropic
    atom holds U33 to U12; the first ends with '=')."""
    lines = res.splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words[:1] != [label]:
            continue
        if line.rstrip().endswith("="):
            return [float(v) for v in words[6:-1]] + [float(v) for v in lines[i + 1].split()[:4]]
        return [float(v) for v in words[6:12]]
    raise AssertionError("%s not in the .res" % label)


@pytest.fixture(scope="module")
def shelxl_at_one_cycle(tmp_path_factory):
    return shelxl_run(tmp_path_factory.mktemp("npd_shelxl_1"), 1)


@pytest.fixture(scope="module")
def shelxl_at_ten_cycles(tmp_path_factory):
    return shelxl_run(tmp_path_factory.mktemp("npd_shelxl_10"), 10)


@pytest.fixture(scope="module")
def takanawa_at_one_cycle(tmp_path_factory):
    return takanawa_run(tmp_path_factory.mktemp("npd_takanawa_1"), 1)


def test_shelxl_flags_the_carbon_as_npd_after_the_first_cycle(shelxl_at_one_cycle):
    lst, _, _ = shelxl_at_one_cycle
    assert NPD_ATOM in npd_flagged(lst), lst[-3000:]
    warning = NPD_WARNING.search(lst)
    assert warning is not None and int(warning.group(1)) == len(npd_flagged(lst)), lst[-3000:]


def test_shelxl_keeps_the_npd_u_at_the_same_value_over_the_cycles(shelxl_at_one_cycle,
                                                                  shelxl_at_ten_cycles):
    u1 = res_u(shelxl_at_one_cycle[1], NPD_ATOM)
    u10 = res_u(shelxl_at_ten_cycles[1], NPD_ATOM)
    assert max(u1[:3]) <= 0.0, u1          # the diagonal of the NPD tensor
    assert u10 == pytest.approx(u1, abs=1e-5)


def test_takanawa_runs_every_cycle_with_the_npd_atom(tmp_path):
    lst, res, out = takanawa_run(tmp_path / "takanawa", 10)
    assert errors(out) == [], out
    assert "before cycle  10 for" in out, out
    assert "for all data" in lst and "for all data" in out
    assert "END" in res


def test_takanawa_flags_the_npd_atom_as_shelxl_does(shelxl_at_one_cycle, takanawa_at_one_cycle):
    s_lst, _, s_out = shelxl_at_one_cycle
    t_lst, _, t_out = takanawa_at_one_cycle
    assert npd_flagged(t_lst) == npd_flagged(s_lst) == [NPD_ATOM], t_lst[-3000:]
    # the same row in the table of principal values, and the same warning line, in the listing and
    # on the terminal
    row = "-0.0010  -0.0010  -0.0010   C9   ** NON POSITIVE DEFINITE **"
    assert row in s_lst and row in t_lst
    assert summary_line(t_lst) == summary_line(s_lst) == summary_line(s_out)
    assert summary_line(t_out) == summary_line(s_out)
    assert summary_line(s_out) == "** Warning:     0  atoms may be split and     1  atoms NPD **"


def test_takanawa_keeps_the_npd_u_as_shelxl_does(tmp_path, shelxl_at_one_cycle,
                                                 shelxl_at_ten_cycles, takanawa_at_one_cycle):
    # a sphere of -0.001 (U13 is -0.001 cos(beta*) in this monoclinic cell), however long it runs
    expected = res_u(shelxl_at_one_cycle[1], NPD_ATOM)
    assert res_u(takanawa_at_one_cycle[1], NPD_ATOM) == pytest.approx(expected, abs=1e-4)
    _, res, _ = takanawa_run(tmp_path / "takanawa", 10)
    assert res_u(res, NPD_ATOM) == pytest.approx(res_u(shelxl_at_ten_cycles[1], NPD_ATOM), abs=1e-4)


def test_shelxl_reads_a_res_that_takanawa_wrote_with_a_negative_u(tmp_path, takanawa_at_one_cycle):
    _, res, _ = takanawa_at_one_cycle
    (tmp_path / "again.ins").write_text(res, encoding="latin-1")
    (tmp_path / "again.hkl").write_text(probe.npd_hkl_text(), encoding="latin-1")
    proc = shelxl.run(tmp_path, "again", flags=("-t1",), mem="2g")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert errors(proc.stdout) == [], proc.stdout
    lst = (tmp_path / "again.lst").read_text(encoding="latin-1")
    assert NPD_ATOM in npd_flagged(lst)
    # shelxl calculates the same wR2 from the model that takanawa ended with, to the printing noise
    # of the final sums (D-52): shelxl's statistics before cycle 1 against takanawa's final wR2
    s = re.search(r"wR2 =\s+(\S+) before cycle   1 for\s+(\d+) data and\s+\d+ /\s*(\d+) parameters"
                  r"\s+GooF = S =\s+(\S+);", proc.stdout)
    t = re.search(r"wR2 = (\S+), GooF = S = (\S+),", takanawa_at_one_cycle[2])
    # A from takanawa's printed values, as D-52 takes takanawa's A (listing_check does the same)
    a_mid, a_top = compare.sum_w_fo4_estimate(float(t.group(2)), float(t.group(1)),
                                              int(s.group(2)) - int(s.group(3)))
    assert compare.printed_pair_agrees(float(s.group(1)), float(t.group(1)), 4, a_mid, a_top), (
        s.group(0), t.group(0))


# --- an atom where there is no electron density ---

@pytest.fixture(scope="module")
def empty_position(tmp_path_factory):
    kwargs = dict(ins=probe.npd_empty_ins_text, hkl=probe.npd_hkl_text)
    shelxl_result = shelxl_run(tmp_path_factory.mktemp("empty_shelxl"), 10, **kwargs)
    takanawa_result = takanawa_run(tmp_path_factory.mktemp("empty_takanawa"), 10, **kwargs)
    return shelxl_result, takanawa_result


def test_takanawa_does_not_stop_for_an_atom_without_density(empty_position):
    (_, _, s_out), (t_lst, t_res, t_out) = empty_position
    assert errors(s_out) == []
    assert errors(t_out) == [], t_out        # smtbx: debye_waller_factor_exp: arg_limit exceeded
    assert "before cycle  10 for" in t_out and "for all data" in t_lst
    assert "END" in t_res


def test_takanawa_holds_the_u_of_an_atom_without_density_at_the_bounds_as_shelxl_does(
        empty_position):
    (_, s_res, _), (_, t_res, _) = empty_position
    s, t = res_u(s_res, "X1"), res_u(t_res, "X1")
    # U11 = U22 = U33 = 2.0, U23 = U13 = -0.4 stick to the bounds; U12 has not got there yet
    # and depends on the path of the cycles
    for index in (0, 1, 2, 3, 4):
        assert t[index] == pytest.approx(s[index], abs=1e-4), (s, t)
    assert s[:5] == pytest.approx([2.0, 2.0, 2.0, -0.4, -0.4], abs=1e-5)


def test_no_atom_is_flagged_while_the_atom_without_density_is_still_positive_definite(
        empty_position):
    (s_lst, _, s_out), (t_lst, _, t_out) = empty_position
    assert npd_flagged(s_lst) == npd_flagged(t_lst) == []
    assert summary_line(t_out) == summary_line(s_out) == (
        "0  atoms may be split and     0  atoms NPD")


# --- the 2-fold axis of P2, and general positions, with the shifts switched off ---

@pytest.fixture(scope="module")
def on_the_axis(tmp_path_factory):
    kwargs = dict(ins=probe.npd_axis_ins_text, hkl=probe.npd_axis_hkl_text)
    shelxl_result = shelxl_run(tmp_path_factory.mktemp("axis_shelxl"), 1, **kwargs)
    takanawa_result = takanawa_run(tmp_path_factory.mktemp("axis_takanawa"), 1, **kwargs)
    return shelxl_result, takanawa_result


def test_takanawa_flags_the_atoms_on_the_axis_and_in_general_positions_as_shelxl_does(on_the_axis):
    (s_lst, _, s_out), (t_lst, _, t_out) = on_the_axis
    assert sorted(npd_flagged(s_lst)) == sorted(probe.AXIS_NPD_ATOMS)
    assert sorted(npd_flagged(t_lst)) == sorted(probe.AXIS_NPD_ATOMS)
    assert summary_line(t_lst) == summary_line(s_lst) == summary_line(s_out)


@pytest.mark.parametrize("atom", ["SP1", "SP2", "SP3", "SP4", "SP5", "GP1", "GP2", "C1", "C5"])
def test_takanawa_writes_the_u_that_shelxl_writes_for_each_atom(on_the_axis, atom):
    # on the axis an NPD atom keeps the negative principal values it was shifted to (SP1, SP2, SP4),
    # in a general position it is raised to -0.001 (GP1, GP2); both are cut at the bounds
    (_, s_res, _), (_, t_res, _) = on_the_axis
    assert res_u(t_res, atom) == pytest.approx(res_u(s_res, atom), abs=1e-3)


# --- an isotropic U below zero in the input: shelxl does not stop, takanawa does not either ---

@pytest.fixture(scope="module")
def iso_data():
    return probe.npd_iso_hkl_text()


@pytest.mark.parametrize("cycles", [0, 1, 3])
def test_a_strongly_negative_isotropic_u_goes_where_shelxl_puts_it(cycles, iso_data, tmp_path):
    # the first structure factors have an exponent of 55 for U = -0.45 at d = 0.4 A, past smtbx's
    # limit; shelxl cuts the exponent.  Not the statistics (takanawa raises the U to a floor, an
    # approximation, spec §8.7 4) but what is written: the table, the warning, the U of the .res
    out = npd.run_both(probe.npd_iso_ins_text(cycles), iso_data, tmp_path)
    s_stdout, s_lst, s_res = out["shelxl"]
    t_stdout, t_lst, t_res = out["takanawa"]
    assert npd.errors(s_stdout) == [] and npd.errors(t_stdout) == [], (s_stdout[-500:], t_stdout[-500:])
    assert ("before cycle %3d for" % max(cycles, 1)) in t_stdout
    assert npd.npd_atoms(s_lst) == npd.npd_atoms(t_lst) == sorted(probe.ISO_NPD_ATOMS)
    assert npd.summary_line(t_stdout) == npd.summary_line(s_stdout) == npd.summary_line(t_lst)
    assert npd.principal_table(t_lst) == npd.principal_table(s_lst)
    s_u, t_u = npd.res_u(s_res), npd.res_u(t_res)
    assert sorted(s_u) == sorted(t_u) and len(s_u) == 8
    for atom, u in s_u.items():
        assert t_u[atom] == pytest.approx(u, abs=1.1e-5), atom
    # the isotropic U of the .res: written as it is at L.S. 0; held at -0.001 after a cycle, except
    # the fixed one, which a cycle does not touch
    assert t_u[("C6", 0)] == pytest.approx([-0.45 if cycles == 0 else -0.001], abs=1.1e-5)
    assert t_u[("C8", 0)] == pytest.approx([9.55], abs=1.1e-5)


# --- a riding U follows the Ueq of the U as it is written, not the raised one ---

def stat_lines(stdout):
    """The statistics lines of a run (every cycle, and the end), as shelxl and takanawa print them."""
    return [re.sub(r"\s+", " ", line.strip()) for line in stdout.splitlines()
            if (" wR2 =" in line and "before cycle" in line) or line.startswith(" R1 = ")
            and "Fo >" in line]


RIDING_PARENT = (0.1, 0.1, -0.15, 0.0, 0.0, 0.0)       # Ueq 0.0167, principal value -0.15


@pytest.fixture(scope="module")
def riding_data():
    return probe.npd_riding_hkl_text()


@pytest.mark.parametrize("on_axis, cycles", [
    # L.S. 0: the parent is as written, in a general position or on the 2-fold axis; after two
    # cycles the one on the axis keeps the negative principal value it has, and its child goes on
    # following that (one in a general position is raised to -0.001 by the first cycle, and its
    # child follows the raised one from the second cycle on, which is no test of this)
    (False, 0), (True, 0), (True, 2)])
def test_a_riding_u_follows_the_ueq_that_the_res_has_in_shelxl_and_in_takanawa(
        on_axis, cycles, riding_data, tmp_path):
    parent = RIDING_PARENT if not on_axis else (0.5, 0.5, 0.5, 0.0, 1.0, 0.0)
    ueq = sum(parent[:3]) / 3                           # the cell is orthogonal
    # the same child written as the code and as the value it stands for
    runs = {}
    for name, child in (("code", "-1.2"), ("stored", "%.6f" % (10 + 1.2 * ueq))):
        ins = probe.npd_riding_ins_text(cycles, parent=parent, child=child, on_axis=on_axis)
        runs[name] = npd.run_both(ins, riding_data, tmp_path / name)
    for program in ("shelxl", "takanawa"):
        assert npd.errors(runs["code"][program][0]) == []
        assert stat_lines(runs["code"][program][0]) == stat_lines(runs["stored"][program][0]), program
    # and not the Ueq of a parent raised for the calculation (here 0.3 against 0.2, or more)
    raised = probe.npd_riding_ins_text(cycles, parent=parent, child="%.6f" % (
        10 + 1.2 * (ueq + 0.1)), on_axis=on_axis)
    other = npd.run_both(raised, riding_data, tmp_path / "raised")
    for program in ("shelxl", "takanawa"):
        assert stat_lines(other[program][0]) != stat_lines(runs["code"][program][0]), program


def test_shelxl_riding_u_of_an_atom_in_a_general_position_follows_the_raised_ueq_from_cycle_2(
        riding_data, tmp_path):
    # the first cycle raises the principal value of the parent to -0.001 (it is kept at -0.001
    # whatever it was); a riding U follows the Ueq of the U the parent has then.  Only shelxl's
    # statistics are compared: the weights of takanawa's cycle 2 come from the scale of cycle 1,
    # which the child's U of cycle 1 moves in the 4th digit (tests/unit/test_job.py has the
    # takanawa side)
    parent = (0.5, 0.5, 0.5, 0.0, 1.0, 0.0)             # principal values 1.5, 0.5, -0.5
    ueq_input = sum(parent[:3]) / 3
    ueq_raised = (sum(parent[:3]) + (0.5 - 0.001)) / 3
    runs = {}
    for name, child in (("code", "-1.2"), ("input", "%.6f" % (10 + 1.2 * ueq_input)),
                        ("raised", "%.6f" % (10 + 1.2 * ueq_raised))):
        ins = probe.npd_riding_ins_text(2, parent=parent, child=child)
        stdout, _, _ = npd.run_both(ins, riding_data, tmp_path / name)["shelxl"]
        assert npd.errors(stdout) == []
        runs[name] = stat_lines(stdout)
    assert runs["code"][0] == runs["input"][0] != runs["raised"][0]     # before cycle 1: the input
    assert runs["code"][1:] == runs["raised"][1:] != runs["input"][1:]  # before cycle 2: the raised


# --- a riding U that follows a parent on an axis whose stored Ueq went negative ---
#
# The parent's U11 of -3.0 is kept as it is (a first U of -5 to -0.5 is left alone), its U22 of 4.5
# is cut to 2.0 by the first cycle, and what shelxl stores for an atom on the axis is not raised
# (docs/findings/npd.md §1, 6): the Ueq of the stored U is then (-3 + 2 + 0.1) / 3 = -0.3 against an
# input Ueq of +0.533, which the check at the input lets through.  The child, 1.5 times the Ueq, is
# -0.45 from the second cycle on.  That is a U which an exponent of 55 at d = 0.4 A makes smtbx stop,
# if it is calculated with.

AXIS_PARENT = (-3.0, 4.5, 0.1, 0.0, 0.0, 0.0)


@pytest.fixture(scope="module")
def deep_riding_data():
    return probe.npd_riding_hkl_text(d_min=0.4)


@pytest.mark.parametrize("cycles", [1, 3])
def test_a_riding_u_below_the_floor_does_not_stop_the_run_and_is_listed_as_shelxl_lists_it(
        cycles, deep_riding_data, tmp_path):
    ins = probe.npd_riding_ins_text(cycles, parent=AXIS_PARENT, child="-1.5", on_axis=True)
    out = npd.run_both(ins, deep_riding_data, tmp_path)
    s_stdout, s_lst, s_res = out["shelxl"]
    t_stdout, t_lst, t_res = out["takanawa"]
    assert npd.errors(s_stdout) == [] and npd.errors(t_stdout) == [], (s_stdout[-500:], t_stdout[-500:])
    assert ("before cycle %3d for" % (cycles + 1)) in t_stdout
    # the parent and the child are NPD, the child at -1.5 times the stored Ueq
    assert npd.npd_atoms(s_lst) == npd.npd_atoms(t_lst) == ["C6", "P1"]
    assert npd.principal_table(t_lst) == npd.principal_table(s_lst)
    assert npd.principal_table(t_lst)["C6"] == ((-0.45, -0.45, -0.45), True)
    assert npd.summary_line(t_stdout) == npd.summary_line(s_stdout) == npd.summary_line(t_lst)
    assert npd.summary_line(s_stdout) == "** Warning:     0  atoms may be split and     2  atoms NPD **"
    s_u, t_u = npd.res_u(s_res), npd.res_u(t_res)
    assert sorted(s_u) == sorted(t_u) and len(s_u) == 7
    for atom, u in s_u.items():
        assert t_u[atom] == pytest.approx(u, abs=1.1e-5), atom
    assert t_u[("P1", 0)] == pytest.approx([-3.0, 2.0, 0.1, 0.0, 0.0, 0.0], abs=1e-3)
    assert t_u[("C6", 0)] == [-1.5]                       # the riding code, as written


FINAL_STATISTICS = (re.compile(r"wR2 = (\S+), GooF"),
                    re.compile(r"R1 = (\S+) for \d+ Fo > 4sig\(Fo\) and (\S+) for all"))


def final_statistics(stdout):
    """(wR2, R1 for Fo > 4sig, R1 for all) of the end of a run, as printed."""
    wr2 = float(FINAL_STATISTICS[0].search(stdout).group(1))
    r1 = FINAL_STATISTICS[1].search(stdout)
    return wr2, float(r1.group(1)), float(r1.group(2))


def test_a_riding_u_below_the_floor_follows_the_stored_ueq_of_the_parent_once_the_scale_settles(
        deep_riding_data, tmp_path):
    # the child coded -1.5 is the fixed -0.45 (10 - 0.45 = 9.55) at the end of six cycles, in
    # shelxl and in takanawa: not the +0.8 of the input Ueq, which it follows at cycle 1, and not a
    # U held at -0.001.  (The statistics before the cycles in between differ with the path of the
    # scale; takanawa's calculated U is also an approximation here, so shelxl's and takanawa's
    # statistics are not compared with one another; the next test does that.)
    runs = {}
    for name, child in (("code", "-1.5"), ("stored", "9.55"), ("input", "10.8")):
        ins = probe.npd_riding_ins_text(6, parent=AXIS_PARENT, child=child, on_axis=True)
        runs[name] = npd.run_both(ins, deep_riding_data, tmp_path / name)
    for program in ("shelxl", "takanawa"):
        assert npd.errors(runs["code"][program][0]) == []
        code, stored, held = (final_statistics(runs[n][program][0]) for n in ("code", "stored", "input"))
        assert code == pytest.approx(stored, abs=1.5e-4), program
        assert max(abs(a - b) for a, b in zip(code, held)) > 1e-2, program


def test_a_riding_u_of_a_negative_stored_ueq_gives_shelxl_statistics_where_the_cut_does_nothing(
        tmp_path):
    # the parent (U11 -2.2, U22 4.5 cut to 2.0, Ueq -0.033 from the second cycle on; a sof of
    # 1e-5) hardly scatters, and the child, 0.6 times its Ueq, is -0.02, above the floor of d = 1.0 A (-0.0507):
    # nothing is cut, and takanawa's calculation is shelxl's.  Child coded -0.6 against the fixed
    # -0.02 (9.98): the same end, in both programs and between them.
    data = probe.npd_riding_hkl_text(d_min=1.0)
    parent = (-2.2, 4.5, 0.1, 0.0, 0.0, 0.0)
    runs = {}
    for name, child in (("code", "-0.6"), ("stored", "9.98")):
        ins = probe.npd_riding_ins_text(6, parent=parent, child=child, on_axis=True,
                                        parent_sof="10.00001")
        runs[name] = npd.run_both(ins, data, tmp_path / name)
    final = {}
    for name in runs:
        for program in ("shelxl", "takanawa"):
            stdout, lst, _ = runs[name][program]
            assert npd.errors(stdout) == [], (name, program)
            assert npd.npd_atoms(lst) == ["C6", "P1"], (name, program)
            assert npd.principal_table(lst)["C6"] == ((-0.02, -0.02, -0.02), True)
            final[name, program] = final_statistics(stdout)
    reference = final["code", "shelxl"]
    for key, values in final.items():
        assert values == pytest.approx(reference, abs=1.5e-4), key


# --- BAD Ueq DEPENDENCE comes after the reading of the input and before the set-up of the model ---

NEG = "C1 1 0.13 0.21 0.37 11.0 -0.03\n"             # an atom with a negative Ueq ...
RIDER = "H1 2 0.2 0.2 0.2 11 -1.2\n"                  # ... and a U = -1.2 that follows it
# (name, the .ins, the .hkl, the line shelxl stops with and takanawa too); the old name.fcf stays
# where the stop is in the reading, and is emptied where it is in the set-up of the model
ORDER = [
    ("then-an-afix-43-without-bonds",
     stop.ins(atoms=(NEG, RIDER, stop.C2, stop.C3, "AFIX 43\n", "H3 2 0 0 0 11 -1.2\n", "AFIX 0\n")),
     stop.ONE_HKL, "** BAD Ueq DEPENDENCE FOR H1 **"),
    ("after-an-afix-43-without-bonds",
     stop.ins(atoms=(stop.C2, stop.C3, "AFIX 43\n", "H3 2 0 0 0 11 -1.2\n", "AFIX 0\n", NEG, RIDER)),
     stop.ONE_HKL, "** BAD Ueq DEPENDENCE FOR H1 **"),
    ("in-an-afix-group-that-does-not-fit",
     stop.ins(atoms=(NEG, "AFIX 23\n", "H1 2 0.5 0.5 0.5 11 -1.2\n", "AFIX 0\n", stop.C2, stop.C3)),
     stop.ONE_HKL, "** BAD Ueq DEPENDENCE FOR H1 **"),
    ("after-a-group-the-input-ends-open",
     stop.ins(atoms=(stop.C2, "AFIX 23\n", NEG, RIDER)), stop.ONE_HKL,
     "** BAD Ueq DEPENDENCE FOR H1 **"),
    # what is wrong with the text of the input comes first
    ("after-an-unknown-atom", stop.ins(atoms=(NEG, RIDER, stop.C2, stop.BAD)), stop.ONE_HKL,
     "** BAD ATOM OR UNKNOWN INSTRUCTION **"),
    ("after-a-missing-unit", stop.ins(head=stop.HEAD.replace("UNIT 6 1\n", ""),
                                       atoms=(NEG, RIDER, stop.C2)), stop.ONE_HKL,
     "** UNIT MISSING **"),
    ("after-an-incomplete-group", stop.ins(atoms=(NEG, RIDER, stop.C2, "AFIX 23\n")), stop.ONE_HKL,
     "** INCOMPLETE AFIX   GROUP **"),
    ("after-a-missing-hkl", stop.ins(atoms=(NEG, RIDER, stop.C2, stop.C3)), None,
     "** CANNOT OPEN FILE x.hkl **"),
]


@pytest.mark.parametrize("case", ORDER, ids=[c[0] for c in ORDER])
def test_bad_ueq_dependence_comes_after_the_reading_and_before_the_set_up(case, tmp_path):
    _, text, hkl, expected = case
    r = stop.run_both(tmp_path, text, hkl)
    for program in ("shelxl", "takanawa"):
        assert r[program]["stars"] == [expected], (program, r[program]["lst"])
        assert r[program]["fcf"] == stop.OLD, program
        assert r[program]["res"] == "", program
