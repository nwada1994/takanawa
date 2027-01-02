"""End to end on synthetic data: refine a perturbed model back to the one
the data were calculated from."""

import numpy as np
import pytest
from cctbx import adptbx
from cctbx.array_family import flex

from takanawa import job
from takanawa.shelx import build, insfile

from test_build import RES


@pytest.mark.parametrize("instruction,limited", [
    ("", False), ("", True), ("EXTI 0.01", False), ("SWAT 0.4 5", False),
])
def test_unverified_warnings_follow_model_and_weight_limit(tmp_path, monkeypatch, instruction, limited):
    import io
    import probe
    text = probe.npd_axis_ins_text(ls_cycles=0, physical=True).replace("FVAR 1.0", "FVAR 0.8")
    text = text.replace("HKLF 4", instruction + "\nHKLF 4")
    (tmp_path / "x.hkl").write_text(probe.npd_axis_hkl_text())
    (tmp_path / "x.ins").write_text(text)
    monkeypatch.setattr(job.weighting, "suggest_for_with_limit", lambda refinement: ((0.2, 0.0), limited))
    stream = io.StringIO()
    assert job.run(str(tmp_path / "x"), stream=stream) == 0
    assert (tmp_path / "x.res").stat().st_size > 0
    assert (tmp_path / "x.fcf").stat().st_size > 0
    listing = (tmp_path / "x.lst").read_text()
    assert "Most Disagreeable Reflections" in listing
    for output in (stream.getvalue(), listing):
        assert ("correction advice condition not verified" in output) is (not instruction)
        assert ("excessive weight parameters warning condition and values not verified" in output) is limited


def write_hkl(model, path, d_min=0.8):
    xs = model.xray_structure
    fc = xs.structure_factors(d_min=d_min, anomalous_flag=True,
                              algorithm="direct").f_calc()
    i = fc.as_intensity_array()
    data = i.data() * (5000 / flex.max(i.data()))
    sigmas = 0.01 * data + 0.5
    obs = i.customized_copy(data=data, sigmas=sigmas)
    with open(path, "w") as f:
        obs.export_as_shelx_hklf(file_object=f, normalise_if_format_overflow=True)


def test_refine_recovers_the_model(tmp_path):
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    start = true_res.replace("FVAR 1.0 0.7", "FVAR 1.0 0.6").replace(
        "O1 4 0.2 0.3 0.575", "O1 4 0.203 0.302 0.572")
    (tmp_path / "x.ins").write_text(start)
    result = job.refine_files(tmp_path / "x.ins", n_cycles=8)
    assert result.res_path == tmp_path / "x.res"
    assert result.final.r1_gt < 0.01
    assert abs(result.fvar[1] - 0.7) < 0.005
    refined = insfile.read(result.res_path.read_text())
    o1 = next(a for a in refined.atoms if a.name == "O1")
    assert [round(c.written, 3) for c in o1.site] == [0.2, 0.3, 0.575]
    assert refined.fvar[1] == round(result.fvar[1], 5)


def test_negative_complement_after_shift_stops_refinement(tmp_path, monkeypatch):
    from takanawa.refine import NegativeOccupancyError

    text = RES.replace("WGHT 0.05 1.2", "WGHT 0\nL.S. 20")
    target = build.build(text)
    for atom in target.xray_structure.scatterers():
        if atom.label in ("O3", "O5"):
            atom.occupancy = 1.4
        elif atom.label == "O4":
            atom.occupancy = -0.4
    write_hkl(target, tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    with pytest.raises(NegativeOccupancyError, match=r"O4_3 has occupancy -.*after cycle [0-9]+.*not yet been verified"):
        job.refine_files(tmp_path / "x.ins", n_cycles=20)
    monkeypatch.chdir(tmp_path)
    job.run("x")
    assert (tmp_path / "x.res").read_text() == ""
    assert (tmp_path / "x.fcf").read_text() == ""
    assert "O4_3 has occupancy -" in (tmp_path / "x.lst").read_text()


@pytest.mark.parametrize("occupancy", [0.0, 0.1])
def test_nonnegative_occupancy_after_shift_is_allowed(tmp_path, monkeypatch, occupancy):
    from takanawa import refine

    text = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    solve = refine.normal_eqns_solving.naive_iterations_with_damping_and_shift_limit

    def set_boundary(ls, **kwargs):
        solve(ls, **kwargs)
        for atom in ls.xray_structure.scatterers():
            if atom.label == "O4":
                atom.occupancy = occupancy

    monkeypatch.setattr(refine.normal_eqns_solving,
                        "naive_iterations_with_damping_and_shift_limit", set_boundary)
    result = job.refine_files(tmp_path / "x.ins", n_cycles=1)
    assert len(result.cycles) == 1


def test_smtbx_replacing_a_negative_base_occupancy_stops_refinement(tmp_path):
    # true FVAR -0.2 (base atom O3 at -0.2), start at 0.1: the step crosses zero, and smtbx's
    # apply_shifts sets the independent occupancy to 1e-4 instead of raising
    from takanawa import refine

    text = RES.replace("WGHT 0.05 1.2", "WGHT 0\nL.S. 10").replace("FVAR 1.0 0.7", "FVAR 1.0 0.1")
    target = build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "FVAR 1.0 -0.2"))
    write_hkl(target, tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    with pytest.raises(refine.NegativeOccupancyError,
                       match=r"O3_3 occupancy would have become -[0-9.e+-]+ after cycle [0-9]+ "
                             r"before the solver's replacement.*not yet been verified"):
        job.refine_files(tmp_path / "x.ins", n_cycles=5)


def test_a_base_occupancy_at_1e4_that_the_shift_takes_below_zero_stops_refinement(tmp_path):
    # the start is 0.0001 (not a replacement), and the true FVAR -0.0009: the shift of about
    # -0.001 takes the value to -0.0009, which smtbx then sets to 0.0001 (the same value as before)
    from takanawa import refine

    text = RES.replace("WGHT 0.05 1.2", "WGHT 0\nL.S. 10").replace("FVAR 1.0 0.7", "FVAR 1.0 0.0001")
    target = build.build(RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "FVAR 1.0 -0.0009"))
    write_hkl(target, tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    with pytest.raises(refine.NegativeOccupancyError,
                       match=r"O3_3 occupancy would have become -[0-9.e+-]+ after cycle 1 "
                             r"before the solver's replacement.*not yet been verified"):
        job.refine_files(tmp_path / "x.ins", n_cycles=1)


def test_a_base_occupancy_at_1e4_that_does_not_move_is_not_stopped(tmp_path):
    # the data are calculated with FVAR 0.0001, so the first shift is about zero: the value
    # stays at 0.0001 and is not a replacement
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "FVAR 1.0 0.0001")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    result = job.refine_files(tmp_path / "x.ins", n_cycles=1)
    assert len(result.cycles) == 1


def test_predicted_negative_occupancies_are_taken_before_the_replacement():
    from takanawa.refine import _predicted_negative_occupancies

    occupancy = [0.0] * 9
    occupancy[7], occupancy[8] = 0.0002, 0.5
    atoms = [7, 8]
    # one column per atom: atom 7 has coefficient 1 on parameter 0, atom 8 has -1 on parameter 1
    jacobian = np.array([[1.0, 0.0], [0.0, -1.0]])
    # the shift lands exactly on 0.0001: positive, not replaced, not stopped
    assert _predicted_negative_occupancies(atoms, occupancy, jacobian, [-0.0001, 0.0]) == []
    # a shift of -0.0003 takes 0.0002 to -0.0001, which smtbx would set to 0.0001
    [(atom, value)] = _predicted_negative_occupancies(atoms, occupancy, jacobian, [-0.0003, 0.0])
    assert atom == 7 and value == pytest.approx(-0.0001)
    # a coefficient of -1 (the atom's occupancy falls as the parameter rises)
    occupancy[8] = 0.0001
    assert _predicted_negative_occupancies(atoms, occupancy, jacobian, [0.0, 0.001]) == [
        (8, pytest.approx(-0.0009))]
    # a zero shift keeps every value
    assert _predicted_negative_occupancies(atoms, occupancy, jacobian, [0.0, 0.0]) == []


def test_predicted_occupancy_uses_each_coefficient_of_the_jacobian():
    from takanawa.refine import _predicted_negative_occupancies

    # one independent parameter: atom 0 is a base with coefficient 1.5, atom 1 a complement with -2
    jacobian = np.array([[1.5, -2.0]])
    before = [0.1, 1.8]
    assert _predicted_negative_occupancies([0, 1], before, jacobian, [0.5]) == []
    [(atom, value)] = _predicted_negative_occupancies([0, 1], before, jacobian, [-0.2])
    assert atom == 0 and value == pytest.approx(-0.2)
    # the complement goes below zero by its own coefficient (1.8 - 2 * 1.0)
    [(atom, value)] = _predicted_negative_occupancies([0, 1], before, jacobian, [1.0])
    assert atom == 1 and value == pytest.approx(-0.2)


def test_an_occupancy_taken_exactly_to_zero_is_not_stopped():
    from takanawa.refine import _predicted_negative_occupancies

    # FVAR 1 .1 with C1 at 21 and C2 at -21.3: a shift of +0.9 takes C1 to 1 and C2 to
    # 0, which the sum gives as 1.17 - 1.3 * 0.9 = -2.2e-16; 0 is allowed (D63)
    jacobian = np.array([[1.0, -1.3]])
    before = [0.1, 1.17]
    values = np.asarray(before) + np.array([0.9]) @ jacobian
    assert values[1] < 0
    assert _predicted_negative_occupancies([0, 1], before, jacobian, [0.9]) == []
    # a step just past 0 is still taken
    [(atom, value)] = _predicted_negative_occupancies([0, 1], before, jacobian, [0.9 + 1e-9])
    assert atom == 1 and value == pytest.approx(-1.3e-9)
    # the allowance is the rounding of the sum, not a share of it: from a large
    # occupancy (FVAR 1 1000 on a 21 atom) a true -1e-9 is still taken
    [(atom, value)] = _predicted_negative_occupancies([0], [1000.0], [[1.0]], [-1000.000000001])
    assert atom == 0 and value < 0
    [(atom, value)] = _predicted_negative_occupancies([0], [1e8], [[1.0]], [-100000000.0001])
    assert atom == 0 and value == pytest.approx(-0.0001, rel=1e-3)


SPEC_EXAMPLE = """TITL t
CELL .71073 10 11 12 90 90 90
LATT 1
SFAC C
UNIT 4
FVAR 1 .1
C1 1 .1 .2 .3 21 .05
C2 1 .3 .2 .1 -22 .05
HKLF 4
END
"""


def _fo_scale(monkeypatch):
    """Weight the refinement with fo-scale, which builds the Jacobian before the solver."""
    from takanawa import refine

    init = refine.Refinement.__init__

    def with_fo_scale(self, *args, **kwargs):
        init(self, *args, **kwargs)
        self.weighting_b = "fo-scale"

    monkeypatch.setattr(refine.Refinement, "__init__", with_fo_scale)


def test_a_base_taken_below_zero_stops_on_the_fo_scale_path(tmp_path, monkeypatch):
    # the spec example: C1 is the base of FVAR 1 (21) and C2 the complement (-22, coefficient
    # -2).  The data have FVAR -0.1, so a shift takes C1 below zero; smtbx sets the FVAR to
    # 0.0001 and C2 (from the replaced FVAR) stays positive, so only the prediction shows it
    from takanawa import refine

    _fo_scale(monkeypatch)
    (tmp_path / "x.ins").write_text(SPEC_EXAMPLE)
    write_hkl(build.build(SPEC_EXAMPLE.replace("FVAR 1 .1", "FVAR 1 -.1")), tmp_path / "x.hkl")
    with pytest.raises(refine.NegativeOccupancyError,
                       match=r"C1 occupancy would have become -[0-9.e+-]+ after cycle [0-9]+ "
                             r"before the solver's replacement.*not yet been verified"):
        job.refine_files(tmp_path / "x.ins", n_cycles=5)


@pytest.mark.parametrize("complement", ["-22", "-21"])
def test_the_predicted_occupancies_are_the_values_the_solver_keeps(tmp_path, monkeypatch, complement):
    # with no replacement, each occupancy after a cycle is the value predicted from the shift,
    # to 12 digits, for a complement with coefficient -2 and -1; the cycles pass the new check
    from takanawa import refine

    _fo_scale(monkeypatch)
    text = SPEC_EXAMPLE.replace("-22", complement)
    (tmp_path / "x.ins").write_text(text)
    write_hkl(build.build(text.replace("FVAR 1 .1", "FVAR 1 .3")), tmp_path / "x.hkl")
    gaps = []
    cycle = refine.Refinement.cycle

    def checked_cycle(self):
        before = [s.occupancy for s in self.model.xray_structure.scatterers()]
        result = cycle(self)
        atoms, jacobian = self._occupancy_jacobian()
        predicted = np.array(before)[atoms] + np.array(list(self.ls.step())) @ jacobian
        actual = [self.model.xray_structure.scatterers()[i].occupancy for i in atoms]
        gaps.append(float(np.max(np.abs(predicted - actual))))
        return result

    monkeypatch.setattr(refine.Refinement, "cycle", checked_cycle)
    result = job.refine_files(tmp_path / "x.ins", n_cycles=3)
    assert len(result.cycles) == 3 and len(gaps) == 3
    assert max(gaps) < 1e-12


def test_riding_u_is_updated_not_refined(tmp_path):
    from takanawa import reflections
    from takanawa.refine import Refinement
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    model = build.build(true_res)
    raw = reflections.read_hklf4((tmp_path / "x.hkl").read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    r = Refinement(model, fo)
    sc = model.xray_structure.scatterers()
    uc = model.xray_structure.unit_cell()
    h1a = next(i for i, s in enumerate(sc) if s.label == "H1A")
    o1 = next(i for i, s in enumerate(sc) if s.label == "O1")
    assert (h1a, o1, 1.5) in r.riding_u
    assert not sc[h1a].flags.grad_u_iso()
    sc[o1].u_iso = 0.05
    r.evaluate()
    assert sc[h1a].u_iso == pytest.approx(1.5 * 0.05)


CONTENTS = """TITL contents
CELL 0.71073 8.0 9.0 10.0 90 100 90
ZERR 1 0.001 0.001 0.001 0 0.01 0
LATT 1
SFAC %s
UNIT %s
L.S. 0
%s
HKLF 4
END
"""
C1 = "C1 1 0.13 0.21 0.37 11.0 0.05"
N1 = "N1 2 0.61 0.12 0.44 11.0 0.05"


@pytest.mark.parametrize("sfac, unit, atoms, warns", [
    # the contents of the cell (occupancy times multiplicity) against UNIT, per SFAC entry
    ("C", "2", [C1], False),
    ("C", "4", [C1], True),
    ("C N", "1 3", [C1, N1], True),          # the total agrees, the entries do not
    ("C N", "2 2", [C1, N1], False),
    ("C H", "2 2", [C1], True),              # hydrogen in UNIT, none in the atoms
    ("C H", "2 0", [C1, "H1 2 0.5 0.5 0.5 11.0 0.05"], True),
    ("C", "1", ["C1 1 0.0 0.0 0.0 11.0 0.05"], False),     # special site: one atom
    ("C", "2", ["C1 1 0.0 0.0 0.0 11.0 0.05"], True),
    # a sof of 0.5 on a special site is a share of the general position: sof x Z = 1
    ("C", "1", ["C1 1 0.0 0.0 0.0 10.5 0.05"], False),
    ("C", "2", ["C1 1 0.0 0.0 0.0 10.5 0.05"], True),
    ("C", "2", ["C1 1 0.13 0.21 0.37 10.5 0.05", "C2 1 0.45 0.35 0.60 10.5 0.05"], False),
    ("C", "2", ["C1 1 0.13 0.21 0.37 10.955 0.05"], False),    # 0.09 short: within 0.1
    ("C", "2", ["C1 1 0.13 0.21 0.37 10.94995 0.05"], True),   # 0.1001 short: beyond it
    # Q peaks before HKLF are counted as their SFAC entry, as shelxl counts them
    ("C", "4", [C1, "Q1 1 0.20 0.30 0.40 11.0 0.05"], False),
    ("C", "2", [C1, "Q1 1 0.20 0.30 0.40 11.0 0.05"], True),
])
def test_cell_contents_warning_as_shelxl_gives_it(sfac, unit, atoms, warns):
    model = build.build(CONTENTS % (sfac, unit, "\n".join(atoms)))
    message = job.cell_contents_warning(model)
    assert (message is not None) == warns
    if warns:
        assert message == job.CONTENTS_WARNING


def test_q_peaks_after_end_are_not_counted():
    # shelxl reads nothing after END (the Q peaks of a .res): they do not count
    text = CONTENTS % ("C", "2", C1) + "Q1 1 0.20 0.30 0.40 11.0 0.05\n"
    assert job.cell_contents_warning(build.build(text)) is None


def test_one_unit_number_per_entry_is_needed_to_read_the_model():
    # shelxl stops at the first atom with this (docs/findings/unit.md)
    with pytest.raises(insfile.ShelxError, match="^WRONG NUMBER OF NUMERICAL PARAMETERS$"):
        build.build(CONTENTS % ("C N", "2", C1))


def test_the_res_names_itself_under_titl(tmp_path):
    # the name of the .res and the time of writing go under TITL, as shelxl's do (D-27)
    text = CONTENTS % ("C", "2", C1)
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    job.refine_files(tmp_path / "x.ins")
    lines = (tmp_path / "x.res").read_text(encoding="latin-1").split("\n")
    assert lines[:2] == ["TITL contents", "    x.res"]
    assert lines[2].startswith("    created by takanawa ")


def _without_created(res_text):
    """The .res without its 'created by' line (the time of writing differs)."""
    return "\n".join(line for line in res_text.split("\n") if not line.startswith("    created by"))


def test_a_name_fin_from_before_the_run_is_removed_and_does_not_stop_it(tmp_path):
    # shelxl removes a name.fin that is there when the .ins is opened (docs/findings/stop-fin.md)
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(true_res)
    (tmp_path / "x.fin").write_text("stopp\n")
    result = job.refine_files(tmp_path / "x.ins", n_cycles=3, stop_file=tmp_path / "x.fin")
    assert len(result.cycles) == 3
    assert not (tmp_path / "x.fin").exists()


def test_a_name_fin_made_during_the_run_stops_it_after_the_cycle(tmp_path, monkeypatch):
    # the run stops after the cycle in progress, removes the file, and then writes what
    # a run of that many cycles writes (docs/findings/stop-fin.md)
    from takanawa import refine
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(true_res)
    # (the file is made by the listing of cycle 2: with `--gpu` the listing of a cycle is written while the card makes the sum of the next
    # one, so the check that comes after the cycle comes before it; a file that the user makes comes at the same place with or without)
    monkeypatch.setattr(refine, "DEFER_TABLES", False)

    def make_fin_after_cycle_two(cycle):
        if cycle.number == 2:
            (tmp_path / "x.fin").write_text("")     # the contents do not matter

    result = job.refine_files(tmp_path / "x.ins", n_cycles=10, log=make_fin_after_cycle_two,
                              stop_file=tmp_path / "x.fin")
    assert len(result.cycles) == 2
    assert not (tmp_path / "x.fin").exists()
    stopped = _without_created((tmp_path / "x.res").read_text())
    job.refine_files(tmp_path / "x.ins", n_cycles=2)
    assert _without_created((tmp_path / "x.res").read_text()) == stopped


def test_a_name_fin_made_in_the_middle_of_a_cycle_stops_the_run_after_that_cycle_with_the_listing_handed_over_or_not(tmp_path, monkeypatch):
    from takanawa import refine
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(true_res)
    made = refine.Refinement._cycle

    def cycle(self):
        if len(self.cycles) == 1:
            (tmp_path / "x.fin").write_text("")     # (while cycle 2 is made)
        return made(self)
    monkeypatch.setattr(refine.Refinement, "_cycle", cycle)
    for deferred in (False, True):
        monkeypatch.setattr(refine, "DEFER_TABLES", deferred)
        result = job.refine_files(tmp_path / "x.ins", n_cycles=10, stop_file=tmp_path / "x.fin")
        assert len(result.cycles) == 2 and not (tmp_path / "x.fin").exists()


def test_statistics_at_the_least_squares_scale_are_the_usual_ones(tmp_path):
    # at the least-squares scale (the osf of a converged model) the L.S. 0 statistics
    # of docs/findings/ls0-and-sigma0.md reduce to the usual ones
    from takanawa import reflections
    from takanawa.refine import Refinement
    true_res = RES.replace("WGHT 0.05 1.2", "WGHT 0")
    write_hkl(build.build(true_res), tmp_path / "x.hkl")
    model = build.build(true_res)
    raw = reflections.read_hklf4((tmp_path / "x.hkl").read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    r = Refinement(model, fo)
    usual = r.evaluate()
    at_input = r.statistics_at_osf(usual.scale)
    assert at_input.wr2 == pytest.approx(usual.wr2, rel=1e-5)
    assert at_input.goof == pytest.approx(usual.goof, rel=1e-5)
    assert at_input.r1_all == pytest.approx(usual.r1_all, rel=1e-5)
    assert at_input.r1_gt == pytest.approx(usual.r1_gt, rel=1e-5)
    assert at_input.n_gt == usual.n_gt and at_input.n_all == usual.n_all


def _refinement_of(res_text, tmp_path, d_min=0.8, data_from=None):
    """A Refinement of the model of the .res, on data calculated to d_min from the model of
    `data_from` (the .res itself by default)."""
    from takanawa import reflections
    from takanawa.refine import Refinement
    model = build.build(res_text)
    write_hkl(model if data_from is None else build.build(data_from), tmp_path / "x.hkl",
              d_min=d_min)
    raw = reflections.read_hklf4((tmp_path / "x.hkl").read_text(),
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength)
    return Refinement(model, fo)


@pytest.mark.parametrize("u_o1, u_o2, named", [
    # shelxl's check at the input (docs/findings/npd.md): the Ueq of an atom that a riding U
    # follows is below 0; it names the first such atom of the file
    ("-0.03", "0.04", "H1A"), ("0.03", "-0.04", "H2A"), ("-0.03", "-0.04", "H1A"),
    ("-0.0000001", "0.04", "H1A"),
    # 0 and a rounding error below it are let through
    ("0.0", "0.04", None), ("-0.000000001", "0.04", None), ("0.03", "0.04", None)])
def test_a_negative_ueq_under_a_riding_u_is_found_in_the_input(tmp_path, u_o1, u_o2, named):
    res = (RES.replace("WGHT 0.05 1.2", "WGHT 0")
           .replace("O1 4 0.2 0.3 0.575 11.0 0.03", "O1 4 0.2 0.3 0.575 11.0 " + u_o1)
           .replace("O2 4 0.6 0.6 0.6 11.0 0.04", "O2 4 0.6 0.6 0.6 11.0 " + u_o2))
    assert _refinement_of(res, tmp_path).bad_ueq_dependence == named


def test_the_run_stops_at_a_negative_ueq_under_a_riding_u_as_shelxl_does(tmp_path):
    res = (RES.replace("WGHT 0.05 1.2", "WGHT 0")
           .replace("O1 4 0.2 0.3 0.575 11.0 0.03", "O1 4 0.2 0.3 0.575 11.0 -0.03"))
    write_hkl(build.build(res), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(res)
    with pytest.raises(job.Stop, match="^BAD Ueq DEPENDENCE FOR H1A$"):
        job.refine_files(tmp_path / "x.ins", n_cycles=2)


@pytest.mark.parametrize("shift, expected", [
    # smtbx itself puts an isotropic U back to 0.0001 below that and to 1.0 above that when it
    # applies the shifts; shelxl lets it down to -0.001 and up to 2.0 (docs/findings/npd.md)
    (0.5, 0.52), (0.98, 1.0), (1.5, 1.52), (1.99, 2.0), (5.0, 2.0),
    (-0.0201, -0.0001), (-0.0205, -0.0005), (-0.3, -0.001)])
def test_an_isotropic_u_goes_beyond_the_bounds_of_smtbx_up_to_those_of_shelxl(
        tmp_path, shift, expected):
    r = _refinement_of(RES.replace("WGHT 0.05 1.2", "WGHT 0"), tmp_path)
    xs = r.model.xray_structure
    atom = [s.label for s in xs.scatterers()].index("CO1")
    r._setup()
    u_before = [tuple(s.u_star) for s in xs.scatterers()]
    r._u_iso_before = [s.u_iso for s in xs.scatterers()]
    r._parameter_names()
    step = flex.double(r.reparametrisation.n_independents, 0.0)
    step[r._iso_parameter[atom]] = shift
    r.reparametrisation.apply_shifts(step)
    r.reparametrisation.linearise()
    r.reparametrisation.store()
    r._limit_adps(u_before, step)
    assert xs.scatterers()[atom].u_iso == pytest.approx(expected, abs=1e-9)


# --- a U that is not positive definite in the input, calculated with and stored (spec §8.7 4)

NO_WGHT = RES.replace("WGHT 0.05 1.2", "WGHT 0")


def _with_negative_iso(res, u):
    return res.replace("CO1 3 0.2 0.3 0.4 11.0 0.02", "CO1 3 0.2 0.3 0.4 11.0 %s" % u)


def _atom(refinement, label):
    scatterers = refinement.model.xray_structure.scatterers()
    return next(i for i, s in enumerate(scatterers) if s.label == label)


def test_a_strongly_negative_isotropic_u_does_not_stop_the_first_structure_factors(tmp_path):
    # exp(-2 pi^2 U / d^2) for U = -0.45 at d = 0.4 A has an exponent of 55, past the limit of 50
    # of smtbx's Debye-Waller factor (the reviewer's input); shelxl cuts the exponent
    r = _refinement_of(_with_negative_iso(NO_WGHT, "-0.45"), tmp_path, d_min=0.4, data_from=NO_WGHT)
    # the occupancies are held: this U drives the base occupancy of the first cycle below zero, which
    # would stop the run (D63), and this test is about the U only
    for scatterer in r.model.xray_structure.scatterers():
        scatterer.flags.set_grad_occupancy(False)
    co1 = _atom(r, "CO1")
    first = r.evaluate()
    assert first.wr2 > 0
    # calculated with a U that keeps the exponent below the limit, stored (.res, table) as it was
    assert r.model.xray_structure.scatterers()[co1].u_iso > -0.45
    assert r.stored_structure().scatterers()[co1].u_iso == -0.45
    assert [row[1] for row in r.principal_displacements() if row[0] == "Co1"] == [(-0.45,) * 3]
    r.run(1)
    # after a cycle the isotropic U is where shelxl keeps it
    assert r.stored_structure().scatterers()[co1].u_iso == pytest.approx(-0.001)
    assert r.model.xray_structure.scatterers()[co1].u_iso == pytest.approx(-0.001)


def test_a_negative_isotropic_u_that_the_exponent_does_not_reach_is_left_as_it_is(tmp_path):
    # -0.01 at d = 0.8 A: exponent 0.31 < 1, so the cut does nothing and so does the raising
    r = _refinement_of(_with_negative_iso(NO_WGHT, "-0.01"), tmp_path, d_min=0.8)
    r.evaluate()
    xs = r.model.xray_structure
    assert xs.scatterers()[_atom(r, "CO1")].u_iso == -0.01
    assert r.stored_structure() is xs


def test_the_shifts_of_a_cycle_go_on_the_stored_isotropic_u(tmp_path):
    from takanawa import adp
    from cctbx import uctbx, xray
    cell = uctbx.unit_cell((10.0, 11.0, 12.0, 90, 90, 90))
    sc = xray.scatterer(label="C1", site=(0.1, 0.2, 0.3), u=-0.1, scattering_type="C")
    sc.flags.set_grad_u_iso(True)
    # calculated with -0.02, stored as -0.45; the cycle shifted the calculated one by a shift
    for shift, expected in [(0.6, 0.15),             # the shift goes on -0.45, not on -0.02
                            (0.13, -0.001),          # -0.32: held at -0.001
                            (-0.1, -0.001),
                            (2.9, 2.0)]:             # 2.45: cut at 2.0
        sc.u_iso = -0.02 + shift
        assert adp.limit(sc, cell, before=-0.02, held=-0.45) is None
        assert sc.u_iso == pytest.approx(expected), shift


def _aniso_o1(res, u11, u22, u33):
    """O1 anisotropic with the given diagonal (a U that is not positive definite when u33 < 0)."""
    return res.replace("O1 4 0.2 0.3 0.575 11.0 0.03",
                       "O1 4 0.2 0.3 0.575 11.0 %.5f %.5f =\n %.5f 0 0 0" % (u11, u22, u33))


def test_a_riding_u_follows_the_stored_ueq_of_its_atom_not_the_raised_one(tmp_path):
    # shelxl: the hydrogens riding on an atom with a negative principal value follow the Ueq of the
    # U as written (the .res), whatever the structure factors were calculated with
    # (tests/shelxl/test_npd.py, docs/findings/npd.md)
    r = _refinement_of(_aniso_o1(NO_WGHT, 0.1, 0.1, -0.15), tmp_path, d_min=0.7, data_from=NO_WGHT)
    o1, h1a = _atom(r, "O1"), _atom(r, "H1A")
    xs = r.model.xray_structure
    uc = xs.unit_cell()
    stored_ueq = r.stored_structure().scatterers()[o1].u_iso_or_equiv(uc)
    assert stored_ueq > 0                                   # so shelxl does not stop
    assert xs.scatterers()[o1].u_iso_or_equiv(uc) > stored_ueq     # the raised U has a larger Ueq
    r.evaluate()
    assert r.stored_ueq(o1) == pytest.approx(stored_ueq)
    assert xs.scatterers()[h1a].u_iso == pytest.approx(1.5 * stored_ueq)


@pytest.mark.parametrize("cycles", [0, 1])
def test_the_riding_u_is_the_same_in_the_calculated_model_and_in_the_res_that_is_written(
        tmp_path, cycles):
    res = _aniso_o1(NO_WGHT, 0.1, 0.1, -0.15)
    write_hkl(build.build(NO_WGHT), tmp_path / "x.hkl", d_min=0.7)
    (tmp_path / "x.ins").write_text(res)
    result = job.refine_files(tmp_path / "x.ins", n_cycles=cycles)
    calculated = result.refinement.model.xray_structure
    reread = build.build((tmp_path / "x.res").read_text()).xray_structure
    for name in ("H1A", "H1B"):
        got = next(s for s in calculated.scatterers() if s.label == name).u_iso
        expected = next(s for s in reread.scatterers() if s.label == name).u_iso
        # the .res has the U of the atom to 5 decimals
        assert got == pytest.approx(expected, abs=3e-5), name


def test_the_floor_of_the_calculated_u_changes_nothing_for_a_normal_structure(tmp_path):
    # no U is below the floor, none is NPD, no bound is touched: nothing is raised and nothing is
    # held apart from what the model has.  A run with the floor moved far down (never reached)
    # ends with the same sites and U (compared with ==) and the same wR2 of every cycle as one with
    # the floor of the data.  Not the whole output: shift/su and the covariance matrix are not
    # compared.
    start = NO_WGHT.replace("O1 4 0.2 0.3 0.575 11.0 0.03",
                            "O1 4 0.203 0.302 0.572 11.0 0.03 0.031 =\n 0.032 0.001 -0.002 0.001")

    def run(floor):
        r = _refinement_of(start, tmp_path, d_min=0.5, data_from=NO_WGHT)
        before = [(s.u_iso, tuple(s.u_star)) for s in r.model.xray_structure.scatterers()]
        assert r._held == {} and r.stored_structure() is r.model.xray_structure
        if floor is not None:
            r._calc_floor = floor
        r.run(3)
        return r, before

    exact, before = run(None)
    reference, _ = run(-1.0e9)
    for a, b in zip(exact.model.xray_structure.scatterers(),
                    reference.model.xray_structure.scatterers()):
        assert a.u_iso == b.u_iso and tuple(a.u_star) == tuple(b.u_star)
        assert a.site == b.site
    assert [c.stats.wr2 for c in exact.cycles] == [c.stats.wr2 for c in reference.cycles]
    assert exact._held == {}
    # the construction left the U of the input as the model has them
    fresh = [(s.u_iso, tuple(s.u_star)) for s in build.build(start).xray_structure.scatterers()]
    assert before == fresh


def test_a_riding_u_follows_the_parent_that_a_cycle_has_raised(tmp_path):
    # a parent in a general position is held at -0.001 by the first cycle; from then on the stored
    # and the calculated U are one, and the riding U follows it (shelxl: tests/shelxl/test_npd.py)
    import numpy as np
    r = _refinement_of(_aniso_o1(NO_WGHT, 0.1, 0.1, -0.15), tmp_path, d_min=0.7, data_from=NO_WGHT)
    xs = r.model.xray_structure
    uc = xs.unit_cell()
    o1, h1a = _atom(r, "O1"), _atom(r, "H1A")
    r.cycle()
    r.evaluate()
    c = xs.scatterers()[o1].u_star
    cart = adptbx.u_star_as_u_cart(uc, c)
    matrix = np.array([[cart[0], cart[3], cart[4]], [cart[3], cart[1], cart[5]],
                       [cart[4], cart[5], cart[2]]])
    assert np.linalg.eigvalsh(matrix)[0] == pytest.approx(-0.001)
    assert o1 not in r._held
    assert xs.scatterers()[h1a].u_iso == pytest.approx(1.5 * xs.scatterers()[o1].u_iso_or_equiv(uc))


# --- a riding U below the floor: stored as it is, calculated with the floor (spec §8.7 4)

def test_a_riding_u_below_the_floor_is_calculated_with_the_floor_and_stored_as_it_is(tmp_path):
    # a parent on a special position keeps a negative principal value, so its stored Ueq can be
    # negative (here -0.3, as in tests/shelxl/test_npd.py); shelxl lists the child at 1.5 times
    # that, -0.45.  Calculated with that, smtbx stops at an exponent of 55 (d = 0.4 A)
    r = _refinement_of(NO_WGHT, tmp_path, d_min=0.4)
    o1, h1a, h1b = _atom(r, "O1"), _atom(r, "H1A"), _atom(r, "H1B")
    r._held[o1] = -0.3
    r.evaluate()
    scatterers = r.model.xray_structure.scatterers()
    for h in (h1a, h1b):
        assert scatterers[h].u_iso == pytest.approx(r._calc_floor)
        assert r._held[h] == pytest.approx(1.5 * -0.3)
        assert r.stored_structure().scatterers()[h].u_iso == pytest.approx(-0.45)
    # and it is listed as NPD at the stored value
    rows = {row[0]: row[1] for row in r.principal_displacements()}
    assert rows["H1A"] == pytest.approx((-0.45,) * 3)


def test_a_riding_u_above_the_floor_is_calculated_as_it_is_stored(tmp_path):
    # -0.01 at d = 0.8 A is above the floor (-0.0324): nothing is held
    r = _refinement_of(NO_WGHT, tmp_path, d_min=0.8)
    o1, h1a = _atom(r, "O1"), _atom(r, "H1A")
    assert r._calc_floor < -0.01 / 1.5
    r._held[o1] = -0.01 / 1.5
    r.evaluate()
    assert r.model.xray_structure.scatterers()[h1a].u_iso == pytest.approx(-0.01)
    assert h1a not in r._held


def test_the_hold_of_a_riding_u_is_dropped_when_the_parent_is_positive_again(tmp_path):
    r = _refinement_of(NO_WGHT, tmp_path, d_min=0.4)
    o1, h1a = _atom(r, "O1"), _atom(r, "H1A")
    r._held[o1] = -0.3
    r.evaluate()
    assert h1a in r._held
    del r._held[o1]                                     # the parent is where the model has it
    r.model.xray_structure.scatterers()[o1].u_iso = 0.04
    r.evaluate()
    assert h1a not in r._held
    assert r.model.xray_structure.scatterers()[h1a].u_iso == pytest.approx(1.5 * 0.04)
    assert r.stored_structure() is r.model.xray_structure


@pytest.mark.parametrize("cycles", [1, 3])
def test_a_run_with_a_riding_u_of_a_negative_stored_ueq_does_not_stop(tmp_path, cycles):
    # the reviewer's input: the parent P1 on the 2-fold axis with U11 -3.0 (kept) and U22 4.5 (cut
    # to 2.0 by the first cycle); the child C6, -1.5 times its Ueq, is -0.45 from cycle 2 on
    import io
    import probe
    (tmp_path / "x.ins").write_text(probe.npd_riding_ins_text(
        cycles, parent=(-3.0, 4.5, 0.1, 0.0, 0.0, 0.0), child="-1.5", on_axis=True))
    (tmp_path / "x.hkl").write_text(probe.npd_riding_hkl_text(d_min=0.4))
    stream = io.StringIO()
    job.run(str(tmp_path / "x"), stream=stream)
    out, lst = stream.getvalue(), (tmp_path / "x.lst").read_text()
    assert [line for line in out.splitlines() if line.startswith(" **") and "Warning" not in line] == []
    assert ("before cycle %3d for" % (cycles + 1)) in out
    assert "-0.4500  -0.4500  -0.4500   C6   ** NON POSITIVE DEFINITE **" in lst
    assert "0  atoms may be split and     2  atoms NPD" in lst
    assert "C6    1    0.330000    0.270000    0.180000    11.00000   -1.50000" in (
        tmp_path / "x.res").read_text()


@pytest.mark.parametrize("tail, code", [
    ("LIST 4\nHKLF 4\nEND", 4),              # the last LIST before HKLF
    ("LIST 4\nHKLF 4\nLIST 6\nEND", 4),      # a LIST between HKLF and END is not read (O02)
    ("HKLF 4\nLIST 4\nEND", 6),              # shelxl's default when none is read
    ("HKLF 4\nEND", 6),
    ("LIST\nHKLF 4\nEND", 4),                # a LIST without a number is LIST 4
    ("LIST 6\nLIST\nHKLF 4\nEND", 4),
    ("LIST 0\nHKLF 4\nEND", 6),              # LIST 0 is as no LIST
    ("LIST 4\nLIST 0\nHKLF 4\nEND", 6),
    ("ACTA\nLIST 6\nLIST 0\nHKLF 4\nEND", 4),
    ("LIST 1\nHKLF 4\nEND", 1),
])
def test_list_code_is_the_last_list_before_hklf(tail, code):
    text = RES.replace("HKLF 4\nEND", tail)
    assert job.list_code(insfile.read(text)) == code


def test_the_first_labels_of_a_warning_are_those_of_all_the_labels(monkeypatch):
    """job._first_row_labels names the first rows as _distinct_labels does the labels of all of them, with the labels made for
    the first rows and the rows that can share one with them."""
    from types import SimpleNamespace
    import numpy as np
    from takanawa import job

    def label(row, ins, centre=None):
        return "%s %s (value=%.8g target=%.8g sigma=%.8g)" % (row.kind, row.name, row.value, row.target, row.sigma)

    monkeypatch.setattr(job, "_row_label", label)
    rng = np.random.default_rng(5)
    for n in (4, 60, 400, 3000):
        for pool in (3, 40, 100000):
            rows = [SimpleNamespace(kind=("RIGU", "SIMU")[int(rng.integers(2))], name="C%d" % int(rng.integers(pool)),
                                    value=float(rng.integers(pool)) * 0.01 + (1e-12 if rng.random() < 0.3 else 0.0),
                                    target=0.0, sigma=0.0004 * int(rng.integers(1, 3))) for _ in range(n)]
            rows[1] = SimpleNamespace(**vars(rows[0]))        # the same label twice among the first ones
            rows[n - 1] = SimpleNamespace(**vars(rows[0]))
            expected = job._distinct_labels([label(row, None) for row in rows])[:3]
            assert job._first_row_labels(rows, None) == (expected, n)
