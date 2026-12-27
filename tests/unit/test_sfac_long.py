"""The long form of SFAC: coefficients of the scattering factor (docs/findings/sfac-long.md)."""

import re
from pathlib import Path

import numpy as np
import pytest

from takanawa import cellsummary, cli, fcf
from takanawa.shelx import build, connectivity, insfile, policy, sfac

import sfac_inputs

C_LINE = "SFAC C 2.31 20.8439 1.02 10.2075 1.5886 0.5687 0.865 51.6512 0.2156 =\n    0.0033 0.0016 11.5 0.77 12.011"
D_LINE = "SFAC D 0.49 10.5 0.32 26.1 0.14 3.14 0.04 57.8 0.0013 0 0 0.66 0.32 2.014"


def small(sfac_lines, unit="4 4", atoms="C1 1 0.1 0.2 0.3 11 0.05\nD1 2 0.2 0.2 0.3 11 0.05"):
    return ("TITL x\nCELL 0.71073 10 10 10 90 90 90\nZERR 4 0 0 0 0 0 0\nLATT 1\n%s\nUNIT %s\nFVAR 1\n%s\nHKLF 4\nEND\n"
            % ("\n".join(sfac_lines), unit, atoms))


def test_an_entry_holds_the_numbers_of_the_line():
    ins = insfile.read(small([C_LINE, D_LINE]))
    assert ins.sfac == ["C", "D"]
    carbon = ins.sfac_long[0]
    assert carbon.a == (2.31, 1.02, 1.5886, 0.865)
    assert carbon.b == (20.8439, 10.2075, 0.5687, 51.6512)
    assert (carbon.c, carbon.fp, carbon.fdp, carbon.mu, carbon.radius, carbon.weight) == (
        0.2156, 0.0033, 0.0016, 11.5, 0.77, 12.011)
    assert carbon.f000 == pytest.approx(5.9992)
    assert sfac.problems(ins) == []


def test_short_and_long_lines_may_be_mixed():
    ins = insfile.read(small(["SFAC C", D_LINE]))
    assert ins.sfac == ["C", "D"] and list(ins.sfac_long) == [1]
    assert sfac.electrons(ins, 0) == 6
    assert sfac.electrons(ins, 1) == pytest.approx(0.9913)
    assert fcf.f000_from_unit(ins) == pytest.approx(4 * 6 + 4 * 0.9913)


@pytest.mark.parametrize("line, message", [
    ("SFAC C 2.31 20.8439 1.02", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("SFAC C H 2.0", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    (C_LINE + " 1", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
    ("SFAC 1C 1 1 1 1 1 1 1 1 1 1 1 1 1 1", "NO ELEMENT NAME FOR SFAC"),
    ("SFAC 1 1 1 1 1 1 1 1 1 1 1 1 1 1", "NO ELEMENT NAME FOR SFAC"),
    ("SFAC $C 1 1 1 1 1 1 1 1 1 1 1 1 1 1", "UNKNOWN ELEMENT C IN SFAC INSTRUCTION"),
    (C_LINE.replace("12.011", "0"), "PARAMETER OUT OF RANGE"),
])
def test_lines_that_shelxl_stops_on(line, message):
    with pytest.raises(insfile.ShelxError, match=message):
        insfile.read(small([line, D_LINE]))


@pytest.mark.parametrize("lines, message", [
    ([C_LINE.replace("SFAC C ", "SFAC Cval ")], "not the name of an element"),
    ([C_LINE.replace("SFAC C ", "SFAC C1+ ")], "not the name of an element"),
    ([C_LINE.replace("0.77 12.011", "0 12.011")], "covalent radius of 0 or less"),
    ([C_LINE.replace("0.2156", "-9")], "factor of 0 or less"),
    ([C_LINE.replace("0.2156", "-5.7836")], "factor of 0 or less"),         # f(0) = 2.31 + 1.02 + 1.5886 + 0.865 + c = 0
    (["SFAC C 0 0 0 0 0 0 0 0 0 0 0 11.5 0.77 12.011"], "factor of 0 or less"),
    ([C_LINE, C_LINE], "an element twice"),
    (["SFAC C", C_LINE], "an element twice"),
    ([C_LINE, "SFAC C"], "an element twice"),
])
def test_forms_that_takanawa_refuses(lines, message):
    text = small(lines + [D_LINE], unit=" ".join(["4"] * (len(lines) + 1)), atoms="C1 1 0.1 0.2 0.3 11 0.05")
    ins = insfile.read(text)
    assert any(message in problem for problem in sfac.problems(ins))
    assert any(message in error for error in policy.check(ins).errors)
    with pytest.raises(NotImplementedError, match=message):
        build.build(text)


def test_a_line_with_the_constant_alone():
    ins = insfile.read(small(["SFAC C 0 0 0 0 0 0 0 0 6.646 0 0 11.5 0.77 12.011", D_LINE]))
    assert sfac.problems(ins) == [] and sfac.electrons(ins, 0) == 6.646


def test_a_name_that_is_not_first_is_refused():
    ins = insfile.read(small([C_LINE.replace("SFAC C 2.31", "SFAC 2.31 C"), D_LINE]))
    assert any("after the first number" in message for message in ins.unsupported)


def test_element_of_a_name():
    assert [sfac.element(name) for name in ("C", "CL", "cl", "D", "CA")] == ["C", "Cl", "Cl", "D", "Ca"]
    assert [sfac.element(name) for name in ("Q", "Cval", "C1+")] == [None, None, None]


def test_rigu_limit_of_the_factor_at_theta_zero():
    # integers of the short form: as before (a difference of 8 or more); the factor at theta = 0: 7.5 or more
    assert not sfac.rigu_skips_zz(6, 13) and sfac.rigu_skips_zz(8, 16)
    assert not sfac.rigu_skips_zz(5.99, 13.48) and sfac.rigu_skips_zz(5.99, 13.50)


def test_cell_weight_and_mu_are_those_of_the_lines():
    ins = insfile.read(small([C_LINE, D_LINE]))
    cell = cellsummary.summary(ins)
    assert cell.cell_wt == pytest.approx(4 * 12.011 + 4 * 2.014)
    assert cell.mu == pytest.approx((4 * 11.5 + 4 * 0.66) / (10 * 1000.0))
    with_disp = insfile.read(small([C_LINE, D_LINE + "\nDISP C 0 0 100"]))
    assert cellsummary.summary(with_disp).mu == pytest.approx((4 * 100 + 4 * 0.66) / (10 * 1000.0))


def test_the_structure_factors_and_radii_are_those_of_the_lines():
    model = build.build(small([C_LINE.replace("0.77", "0.55"), D_LINE]))
    registry = model.xray_structure.scattering_type_registry()
    gaussians = registry.as_type_gaussian_dict()
    assert list(gaussians["C"].array_of_a()) == [2.31, 1.02, 1.5886, 0.865]
    assert gaussians["D"].at_stol(0) == pytest.approx(0.9913)
    carbon = model.xray_structure.scatterers()[0]
    assert (carbon.fp, carbon.fdp) == (0.0033, 0.0016)
    assert connectivity.Connectivity(model.ins, model.xray_structure).radii == [0.55, 0.32]
    assert sfac.radii_by_type(model.ins) == {"C": 0.55, "D": 0.32}


def test_a_disp_line_goes_over_the_numbers_of_the_sfac_line():
    model = build.build(small([C_LINE, D_LINE + "\nDISP C 0.5 0.25 11"]))
    carbon = model.xray_structure.scatterers()[0]
    assert (carbon.fp, carbon.fdp) == (0.5, 0.25)


def refine(directory, res, hkl, cycles, monkeypatch):
    directory.mkdir()
    text = re.sub(r"(?m)^L\.S\..*$", "L.S. %d\nLIST 4" % cycles, res)
    text = re.sub(r"(?m)^ACTA.*\n", "", text)
    (directory / "a.ins").write_text(text)
    (directory / "a.hkl").write_text(hkl)
    monkeypatch.chdir(directory)
    cli.main(["a"])
    lst = (directory / "a.lst").read_text()
    out = (directory / "a.res").read_text()
    reflections = (directory / "a.fcf").read_text()
    return lst, out, reflections


def after_unit(res):
    return res[res.index("\nUNIT "):]


def test_the_long_form_of_the_tables_gives_the_result_of_the_short_form(tmp_path, monkeypatch):
    short, long, hkl = sfac_inputs.both_forms("2022811")
    lst_s, res_s, fcf_s = refine(tmp_path / "short", short, hkl, 4, monkeypatch)
    lst_l, res_l, fcf_l = refine(tmp_path / "long", long, hkl, 4, monkeypatch)
    # (the header of the .res differs: the SFAC lines are kept as written)
    a, b = after_unit(res_s).split(), after_unit(res_l).split()
    assert len(a) == len(b)
    for x, y in zip(a, b):
        if x != y:
            assert float(x) == pytest.approx(float(y), abs=2e-5), (x, y)        # "-0.0000" against "0.0000"
    rows = lambda text: np.array([line.split()[:6] for line in text.split("_refln_observed_status")[1].split("\n")
                                  if len(line.split()) == 7], dtype=float)
    assert rows(fcf_s) == pytest.approx(rows(fcf_l), abs=0.02)
    factor = lambda lst: re.findall(r"wR2 = +\S+, GooF = S = +\S+", lst)
    assert factor(lst_s) == factor(lst_l)


def test_the_input_of_the_electrons_refines(tmp_path, monkeypatch):
    res, hkl = sfac_inputs.cod("2022811")
    names = sfac_inputs.elements(res)
    lines = [sfac_inputs.long_line(name, 0, 0, 0, table="electron") for name in names]
    text = sfac_inputs.rewrite(res, long_lines=lines).replace("CELL  0.71073", "CELL  0.019687")
    lst, out, reflections = refine(tmp_path / "electron", text, hkl, 4, monkeypatch)
    assert "** " not in lst.split("Least-squares cycle")[0].replace("** Warning", "")
    # F(000) is the sum of the factors at theta = 0, not of Z
    ins = insfile.read(text)
    expected = fcf.f000_from_unit(ins)
    assert expected != fcf.f000_from_unit(insfile.read(res))
    assert re.search(r"_exptl_crystal_F_000 +([0-9.]+)", reflections).group(1) == "%.2f" % expected
    assert "F(000) =  %8.1f" % expected in lst


def test_extinction_is_refined_at_the_wavelength_of_electrons(tmp_path, monkeypatch):
    # from 0 and from 1000 to the same value, which is where shelxl ends too (tests/shelxl).  EXTI's column of the normal
    # matrix is below the floor of D-50 on the way: without D-170, from 0 it stops at 20.9, and from 1000 it does not move
    ends = []
    for start in (0, 1000):
        text, hkl = sfac_inputs.electron_extinction_input(20, start=start)
        _, out, _ = refine(tmp_path / ("from%d" % start), text, hkl, 20, monkeypatch)
        ends.append(float(re.search(r"(?m)^EXTI +(\S+)", out).group(1)))
    assert ends[0] == pytest.approx(ends[1], abs=1e-3)
    assert ends[0] == pytest.approx(23.0, abs=0.1)
