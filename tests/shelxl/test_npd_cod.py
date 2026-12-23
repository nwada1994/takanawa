"""NPD and runaway U on real structures, shelxl against takanawa (spec §2, §8.7,
docs/findings/npd.md §4).

The structures are the COD ones in tests/data/cod; npd_scenarios.py makes the inputs.  Slow
(a few minutes) and only where shelxl is installed:

    env/bin/python -m pytest -m slow tests/shelxl/test_npd_cod.py

Two kinds of run.  With the shifts switched off (DAMP with a limit of 1e-9 times the standard
uncertainty) a cycle does to the U only what the bounds do, so the programs must agree on every
atom, whatever the path of a refinement: odd U (negative principal values, U beyond the bounds)
on a share of the atoms, on the special positions of the cubic, tetragonal, trigonal and
orthorhombic structures as well as on general positions.  With the shifts on, a wrong model (an
element wrong, an atom where there is no electron density, an atom split in two) does not
converge, and where it goes depends on the path: the programs agree that nothing stops and on
what sticks to the bounds, but not on which atoms go NPD on the way (the steps of the two
programs differ, from the first cycle, as soon as the model is far from a minimum).
"""

import pytest

from takanawa.dev import shelxl
from takanawa.shelx import insfile

import npd_scenarios as npd

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.slow,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# (COD id, seed, cycles): odd U with the shifts off, with at least one NPD atom
BOUNDS = [
    ("1569783", 2, 1),      # Fm-3m
    ("1570560", 2, 1),      # Pm-3m
    ("1570811", 3, 1),      # Fd-3m
    ("2022811", 3, 1),      # C2/m, atoms on the mirror
    ("2022948", 3, 1),      # P4nc, atoms on the 4-fold axis
    ("2243923", 2, 1),      # R-3 in hexagonal axes, atoms on the 3-fold axis
    ("2244157", 3, 1),      # Pnnm, atoms on mirrors
    ("2023085", 2, 1),      # Pbca
    ("1571068", 1, 1),      # Pca2(1)
    ("2243787", 2, 1),      # Cc
    ("2244034", 2, 1),      # P1
    ("2023249", 2, 1),      # P-1, a PART with a free variable
    ("2022948", 3, 3),      # three cycles: the U that shelxl keeps goes on through them
    ("2243923", 2, 3),
    ("2244157", 3, 3),
    ("2023085", 2, 3),
]
# U beyond what a physical model has: negative principal values of -1 to -3, U of 4.5
EXTREME = [("1570811", 3, 1), ("2022948", 2, 1), ("2243923", 2, 1), ("2244157", 1, 1),
           ("1571068", 1, 1)]


# what the programs print: the principal values of the table to 4 decimals, the U of the .res to 5
# (one unit of the last digit for a number that sits on a rounding boundary)
TABLE_TOLERANCE = 1.1e-4
RES_TOLERANCE = 1.1e-5


def compare_bounds(out, n_atoms):
    s_stdout, s_lst, s_res = out["shelxl"]
    t_stdout, t_lst, t_res = out["takanawa"]
    assert npd.errors(s_stdout) == [] and npd.errors(t_stdout) == [], (s_stdout[-800:], t_stdout[-800:])
    assert "for all data" in s_lst and "for all data" in t_lst
    npd_atoms = npd.npd_atoms(s_lst)
    assert npd_atoms, "no atom went NPD: this case tests nothing"
    assert npd.npd_atoms(t_lst) == npd_atoms
    assert npd.summary_line(t_stdout) == npd.summary_line(s_stdout)
    assert npd.summary_line(t_lst) == npd.summary_line(s_lst) == npd.summary_line(s_stdout)
    s_table, t_table = npd.principal_table(s_lst), npd.principal_table(t_lst)
    assert sorted(s_table) == sorted(t_table)
    for atom, (values, flagged) in s_table.items():
        assert t_table[atom][1] == flagged, atom
        assert t_table[atom][0] == pytest.approx(values, abs=TABLE_TOLERANCE), atom
    # every atom of the input, parts and residues apart: none is lost to a name used twice
    s_u, t_u = npd.res_u(s_res), npd.res_u(t_res)
    assert len(s_u) == len(t_u) == n_atoms
    assert sorted(s_u) == sorted(t_u)
    for atom, u in s_u.items():
        assert t_u[atom] == pytest.approx(u, abs=RES_TOLERANCE), atom


def n_atoms_of(ins):
    return len(insfile.read(ins).atoms)


@pytest.mark.parametrize("cif, seed, cycles", BOUNDS)
def test_odd_u_with_the_shifts_off_goes_where_shelxl_puts_it(cif, seed, cycles, tmp_path):
    ins, hkl = npd.base(cif)
    odd, _ = npd.odd_u(ins, seed)
    compare_bounds(npd.run_both(npd.shifts_off(odd, cycles), hkl, tmp_path), n_atoms_of(odd))


@pytest.mark.parametrize("cif, seed, cycles", EXTREME)
def test_extreme_u_with_the_shifts_off_goes_where_shelxl_puts_it(cif, seed, cycles, tmp_path):
    ins, hkl = npd.base(cif)
    odd, _ = npd.odd_u(ins, seed, extreme=True)
    compare_bounds(npd.run_both(npd.shifts_off(odd, cycles), hkl, tmp_path), n_atoms_of(odd))


def test_shelxl_reads_the_res_that_takanawa_wrote_with_negative_u_on_a_special_position(tmp_path):
    # P4nc, atoms on the 4-fold axis: takanawa writes the negative principal values of the atoms
    # on the axis as they are, and shelxl takes them up again as its own
    ins, hkl = npd.base("2022948")
    odd, _ = npd.odd_u(ins, 3)
    out = npd.run_both(npd.shifts_off(odd, 1), hkl, tmp_path / "first")
    again = npd.run_both(npd.shifts_off(out["takanawa"][2], 1), hkl, tmp_path / "second")
    assert npd.errors(again["shelxl"][0]) == []
    assert npd.npd_atoms(again["shelxl"][1]) == npd.npd_atoms(out["shelxl"][1]) != []
    assert npd.npd_atoms(again["takanawa"][1]) == npd.npd_atoms(again["shelxl"][1])


# --- wrong models, with the shifts on

def check_run_through(out, cycles):
    """takanawa runs every cycle, writes everything, and names the NPD atoms of its own table."""
    t_stdout, t_lst, t_res = out["takanawa"]
    assert npd.errors(t_stdout) == [], t_stdout[-800:]
    assert "before cycle %3d for" % cycles in t_stdout
    assert "for all data" in t_lst and "END" in t_res
    flagged = npd.npd_atoms(t_lst)
    summary = npd.summary_line(t_stdout)
    assert summary == npd.summary_line(t_lst)
    assert ("%6d  atoms NPD" % len(flagged)) in summary
    # no principal value is below -0.001 (these structures have no atom whose U the site restricts)
    for atom, (values, _) in npd.principal_table(t_lst).items():
        assert min(values) >= -0.0010 - 1e-9, (atom, values)
    return flagged


def test_a_heavy_atom_made_carbon_runs_through_and_is_marked_as_shelxl_marks_it(tmp_path):
    ins, hkl = npd.base("2023085")                 # trichlorido(4-methylpiperidine)gold(III)
    wrong = npd.swap_element(ins, "Au", "C")
    out = npd.run_both(npd.with_cycles(wrong, 10), hkl, tmp_path / "ten")
    check_run_through(out, 10)
    assert npd.errors(out["shelxl"][0]) == []
    # one cycle from the scale at which takanawa starts: the same atoms go NPD
    osf = npd.optimal_osf(wrong, hkl, tmp_path / "osf")
    one = npd.run_both(npd.with_cycles(npd.with_osf(wrong, osf), 1), hkl, tmp_path / "one")
    flagged = npd.npd_atoms(one["shelxl"][1])
    assert len(flagged) >= 3
    assert npd.npd_atoms(one["takanawa"][1]) == flagged
    assert npd.summary_line(one["takanawa"][0]) == npd.summary_line(one["shelxl"][0])


def test_a_light_atom_made_heavy_runs_through(tmp_path):
    ins, hkl = npd.base("2243787")                 # C26 H24 Br N3 S
    wrong = npd.swap_element(ins, "N", "Br")
    out = npd.run_both(npd.with_cycles(wrong, 10), hkl, tmp_path)
    check_run_through(out, 10)
    assert npd.errors(out["shelxl"][0]) == []


def test_an_atom_without_density_sticks_to_the_bounds_as_shelxl_keeps_it(tmp_path):
    ins, hkl = npd.base("2023085")
    site, distance = npd.empty_site(ins)
    assert distance > 2.0
    line = "XE 1 %s 11.0 0.05 0.05 0.05 0 0 0" % npd.position(site)
    out = npd.run_both(npd.add_atoms(npd.with_cycles(ins, 10), [line]), hkl, tmp_path)
    flagged = check_run_through(out, 10)
    assert flagged == ["XE"]
    # (every U of XE is at the bound, 2: a matrix of rank 1 whose two zero principal values have the sign of the noise of the eigenvalue
    # routine; the arm64 SHELXL has -0.0000 and marks the atom NPD as takanawa does, the x86_64 one has +0.0000 and says "may be split")
    assert npd.npd_atoms(out["shelxl"][1]) == ([] if shelxl.x86() else ["XE"])
    s_values = npd.principal_table(out["shelxl"][1])["XE"][0]
    t_values = npd.principal_table(out["takanawa"][1])["XE"][0]
    assert t_values == pytest.approx(s_values, abs=5e-4)
    assert s_values[2] == pytest.approx(0.0, abs=1e-4)      # singular: U22 = U13 = U23 at the bounds


def test_an_isotropic_atom_without_density_runs_through(tmp_path):
    ins, hkl = npd.base("2244157")
    site, _ = npd.empty_site(ins)
    out = npd.run_both(npd.add_atoms(npd.with_cycles(ins, 10), [
        "XE 1 %s 11.0 0.05" % npd.position(site)]), hkl, tmp_path)
    check_run_through(out, 10)
    assert npd.errors(out["shelxl"][0]) == []


# The occupancies of the two parts are a fixed 0.5 each: no cycle can take them below 0, and takanawa runs
# every cycle.  (The BR1 of 2243787 was also split with the free variable 0.5 and its complement; with a free
# variable the second part is not needed, so the refinement takes its occupancy to 0 and past it, in shelxl in
# the first cycle already (FVAR 2 1.0096 after it), where takanawa stops by the rule of spec 4.2, D-72.  Before step R-4
# takanawa's FVAR 2 was 0.767 after cycle 1 (su 0.028; shelxl's su 0.187), since the origin row of smtbx made the matrix
# stiff along the weakly determined direction; with the row of step R-4 it is 1.067 (shelxl 1.010), so that case is the next test.)
@pytest.mark.parametrize("cif, atom, shift, free_variable",
                         [("2243787", "BR1", 0.5, None), ("2244034", "CL1", 0.7, None),
                          ("1573263", "CL1", 0.4, None)])
def test_an_atom_split_in_two_without_need_runs_through(cif, atom, shift, free_variable, tmp_path):
    ins, hkl = npd.base(cif)
    split = npd.split_atom(ins, atom, shift=shift, free_variable=free_variable)
    out = npd.run_both(npd.with_cycles(split, 10), hkl, tmp_path)
    check_run_through(out, 10)
    assert npd.errors(out["shelxl"][0]) == []


def test_an_atom_split_with_a_free_variable_stops_at_the_negative_occupancy_where_shelxl_goes_on(tmp_path):
    """BR1 of 2243787 in two parts of the free variable 0.5 and its complement: the second part is not needed,
    its occupancy is taken below 0 (shelxl: after cycle 1 FVAR 2 is 1.0096, then 1.07, ... back to 0.96 at cycle 6; takanawa
    after cycle 1: 1.067, before step R-4: 0.767), and takanawa stops with the message of the rule of spec 4.2 (D-72) and nothing else."""
    ins, hkl = npd.base("2243787")
    split = npd.split_atom(ins, "BR1", shift=0.5, free_variable=0.5)
    out = npd.run_both(npd.with_cycles(split, 10), hkl, tmp_path)
    assert npd.errors(out["shelxl"][0]) == []
    stops = npd.errors(out["takanawa"][0])
    assert len(stops) == 1 and "has occupancy -" in stops[0] and "negative occupancies" in stops[0], stops


# --- the stop at the input

def with_u(ins, label, u):
    """The U of an anisotropic atom of two lines, set."""
    lines = ins.split("\n")
    for i, line in enumerate(lines):
        words = line.split()
        if words[:1] and words[0].upper() == label:
            assert words[-1] == "="
            lines[i] = "%s %.5f %.5f =" % (" ".join(words[:6]), u[0], u[1])
            lines[i + 1] = " %.5f %.5f %.5f %.5f" % tuple(u[2:])
            return "\n".join(lines)
    raise AssertionError(label)


@pytest.mark.parametrize("u, stops", [
    ((-0.03,) * 3 + (0, 0, 0), True),               # the Ueq of C12 is negative: H12A follows it
    ((-0.0005,) * 3 + (0, 0, 0), True),
    ((0.0,) * 6, False),
    ((0.1, 0.1, -0.15, 0, 0, 0), False),            # NPD but its Ueq is positive
])
def test_a_negative_ueq_under_a_riding_u_stops_the_run_at_the_input_as_in_shelxl(u, stops, tmp_path):
    ins, hkl = npd.base("2023085")                  # C12 carries AFIX 23 hydrogens, U = -1.2 Ueq
    out = npd.run_both(npd.with_cycles(with_u(ins, "C12", u), 2), hkl, tmp_path, old_fcf="old\n", shelxl_may_stop=stops)
    for program in ("shelxl", "takanawa"):
        stdout, lst, res = out[program]
        if stops:
            assert npd.errors(stdout) == [" ** BAD Ueq DEPENDENCE FOR H12A **"], (program, stdout)
            assert res == ""
            # found while the input is read, so the old .fcf is still there
            assert (tmp_path / program / "t.fcf").read_text() == "old\n"
        else:
            assert npd.errors(stdout) == [], (program, stdout)
            assert "END" in res
