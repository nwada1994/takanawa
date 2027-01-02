"""`Special position constraints for` of name.lst, compared with SHELXL (findings/move-omit-atoms.md)."""

import pytest

import spc_synth
from takanawa import job
from takanawa.dev import shelxl

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

GROUPS = ("P -1", "P 1 2/m 1", "P m m m", "P -4", "P 4/m m m", "P -3 m 1", "P 6/m m m", "R -3 m :H",
          "P 31 2 1", "P 63 2 2", "P m -3 m", "F d -3 m :2")


def compare_sections(tmp_path, ins, hkl):
    ref, ours = tmp_path / "ref", tmp_path / "tk"
    for d in (ref, ours):
        d.mkdir()
        (d / "m.ins").write_text(ins)
        (d / "m.hkl").write_text(hkl)
    shelxl.run(ref, "m", flags=("-t1",), mem="2g")
    job.run(ours / "m")
    expected = spc_synth.section((ref / "m.lst").read_text(encoding="latin-1"))
    assert expected
    assert spc_synth.section((ours / "m.lst").read_text(encoding="latin-1")) == expected


@pytest.mark.parametrize("symbol", GROUPS)
def test_every_position(tmp_path, symbol):
    compare_sections(tmp_path, *spc_synth.case(symbol, spc_synth.wyckoff_atoms(symbol)))


@pytest.mark.parametrize("symbol", ("P m m m", "P m -3 m"))
def test_isotropic_atoms(tmp_path, symbol):
    compare_sections(tmp_path, *spc_synth.case(symbol, spc_synth.wyckoff_atoms(symbol, isotropic=True)))


@pytest.mark.parametrize("symbol,atoms", (("P 6/m m m", spc_synth.HEXAGONAL_ORIENTATIONS),
                                          ("P m -3 m", spc_synth.CUBIC_ORIENTATIONS)))
def test_orientations(tmp_path, symbol, atoms):
    compare_sections(tmp_path, *spc_synth.case(symbol, atoms))


@pytest.mark.parametrize("name", sorted(spc_synth.CASES))
def test_input_forms(tmp_path, name):
    compare_sections(tmp_path, *spc_synth.named(name))


def test_hydrogen_atoms(tmp_path):
    atoms = (spc_synth.atom("C1", "0.1234 0.5 0.7")
             + "AFIX 3\n" + spc_synth.atom("H1", "0.2 0.5 0.7", u="-1.2\n", sfac=2) + "AFIX 0\n"
             + spc_synth.atom("H2", "0.6 0.5 0.7", u="0.05\n", sfac=2)
             + spc_synth.atom("C3", "0.4255 0.5 0.2926") + spc_synth.atom("C4", "0.1745 0.5 0.2926")
             + spc_synth.atom("C2", "0.3 0.5 0.25")
             + "AFIX 43\n" + spc_synth.atom("H3", "0.3 0.5 0.19", u="-1.2\n", sfac=2) + "AFIX 0\n")
    compare_sections(tmp_path, *spc_synth.case("P 4/m m m", atoms, sfac="C H", unit="4 4"))
