"""A refinement that refines no parameter of an atom (OSF, alone or with EXTI or BASF), as SHELXL does it."""

import re

import pytest

from takanawa import cli

import scale_only_inputs


def refine(directory, text, hkl, monkeypatch):
    (directory / "a.ins").write_text(text)
    (directory / "a.hkl").write_text(hkl)
    monkeypatch.chdir(directory)
    cli.main(["a"])
    return (directory / "a.lst").read_text(), (directory / "a.res").read_text()


@pytest.mark.parametrize("add, parameters, largest", [
    ("", 1, "OSF"), ("EXTI 0.001", 2, "EXTI"), (scale_only_inputs.TWIN, 2, "BASF"),
])
def test_least_squares_with_no_parameter_of_an_atom(add, parameters, largest, tmp_path, monkeypatch, capfd):
    text, hkl = scale_only_inputs.fixed_atoms(add)
    lst, res = refine(tmp_path, text, hkl, monkeypatch)
    assert "%6d /  %5d parameters" % (0, parameters) in lst           # the final structure factor calculation
    assert re.search(r"Mean shift/esd = +\S+ +Maximum = +\S+ for +%s" % largest, lst)
    # SHELXL writes no 'Max. dU' where nothing of an atom is refined
    assert " Max. shift = 0.000 A for" in lst and "Max. dU" not in lst
    assert re.search(r"(?m)^FVAR +0\.8", res)
    if add.startswith("EXTI"):
        assert float(re.search(r"(?m)^EXTI +(\S+)", res).group(1)) == pytest.approx(0.0031, abs=0.0005)
    # (the BLAS writes a line of its own for a product of order 0)
    assert "SSYRK" not in "".join(capfd.readouterr())


@pytest.mark.parametrize("cycles", ["CGLS 4", "L.S. 0"])
def test_the_scale_factor_alone(cycles, tmp_path, monkeypatch):
    text, hkl = scale_only_inputs.fixed_atoms(cycles=cycles)
    lst, res = refine(tmp_path, text, hkl, monkeypatch)
    assert re.search(r"(?m)^FVAR +0\.8", res)
    assert "%6d /  %5d parameters" % (0, 1) in lst
