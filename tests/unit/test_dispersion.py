"""f', f'' of an element without DISP (spec §6.3, D-173): International Tables Vol C Table 4.2.6.8 within 0.01 A of
Cu, Mo or Ag K-alpha (shelx/dispersion_table), else Sasaki's table at the wavelength.  The values expected here for Cu
and Mo are those SHELXL 2025/1 writes (docs/findings/dispersion.md)."""

import io

import iotbx.cif
import pytest
from cctbx.eltbx import sasaki

from takanawa import job
from takanawa.shelx import build, dispersion_table, policy
from takanawa.shelx.model import disp_fallback

from test_build import RES
from test_job import write_hkl

VALUES = {
    1.54184: {"C": (0.0181, 0.0091), "O": (0.0492, 0.0322), "Co": (-2.3653, 3.6143), "I": (-0.3257, 6.8362)},
    0.71073: {"C": (0.0033, 0.0016), "O": (0.0106, 0.0060), "Co": (0.3494, 0.9721), "I": (-0.4742, 1.8119)},
    0.56086: {"C": (0.0015, 0.0009), "O": (0.0056, 0.0036), "Co": (0.3050, 0.6296), "I": (-0.8919, 1.1868)},
}


def at_sasaki(element, wavelength):
    value = sasaki.table(element).at_angstrom(wavelength)
    return value.fp(), value.fdp()


@pytest.mark.parametrize("wavelength", sorted(VALUES))
def test_the_table_of_each_radiation(wavelength):
    for element, expected in VALUES[wavelength].items():
        assert disp_fallback(element, wavelength) == (*expected, "iucr")


def test_the_wavelengths_of_the_table_are_those_of_the_warning():
    # (so that the table is used exactly where no DISP warning is given, for these three)
    assert dispersion_table.WAVELENGTHS == {name: policy.STANDARD_WAVELENGTHS[name] for name in ("Cu", "Mo", "Ag")}
    for radiation, table in dispersion_table.TABLES.items():
        assert len(table) == 99 and table["D"] == table["H"] == (0.0, 0.0), radiation


@pytest.mark.parametrize("wavelength, radiation", [
    (1.5320, "Cu"), (1.5315, None), (1.5515, "Cu"), (1.5520, None), (1.54056, "Cu"), (1.54178, "Cu"),
    (0.7010, "Mo"), (0.7005, None), (0.7205, "Mo"), (0.7210, None), (0.71075, "Mo"),
    (0.5510, "Ag"), (0.5505, None), (0.5700, "Ag"), (0.5720, None),
])
def test_the_boundary_is_0_01_angstrom(wavelength, radiation):
    fp, fdp, source = disp_fallback("I", wavelength)
    if radiation is None:
        assert (fp, fdp, source) == (*at_sasaki("I", wavelength), "sasaki")
    else:
        assert (fp, fdp, source) == (*dispersion_table.TABLES[radiation]["I"], "iucr")


@pytest.mark.parametrize("wavelength", [1.3414, 0.5136, 0.75, 0.6889, 1.7902])
def test_other_wavelengths_take_sasaki(wavelength):
    # Ga and In K-alpha, which the published table does not have, synchrotrons, Co K-alpha
    for element in ("C", "Co", "I"):
        assert disp_fallback(element, wavelength) == (*at_sasaki(element, wavelength), "sasaki")


def test_hydrogen_deuterium_ions_and_elements_without_a_value():
    for element in ("H", "D"):
        assert disp_fallback(element, 0.71073) == (0.0, 0.0, "iucr")
        assert disp_fallback(element, 0.75) == (0.0, 0.0, "sasaki")
    assert disp_fallback("O2-", 0.71073) == disp_fallback("O", 0.71073)
    assert disp_fallback("Es", 0.71073) == (0.0, 0.0, "sasaki")


def text_at(wavelength, disp=()):
    """The small structure of test_build at `wavelength`, with no DISP but those of `disp`."""
    lines = [line for line in RES.splitlines() if not line.startswith("DISP")]
    k = next(i for i, line in enumerate(lines) if line.startswith("UNIT"))
    lines[k:k] = list(disp)
    return "\n".join(lines).replace("CELL 0.75", "CELL %.5f" % wavelength) + "\n"


def test_a_model_takes_the_table_and_disp_goes_over_it():
    model = build.build(text_at(0.71073, ["DISP $Co 0.5 1.5 0"]))
    assert model.disp == {"Co": (0.5, 1.5), "O": (0.0106, 0.0060), "H": (0.0, 0.0)}     # no atom is C
    assert model.disp_sources == {"O": "iucr", "H": "iucr"}
    for scatterer in model.xray_structure.scatterers():
        assert (scatterer.fp, scatterer.fdp) == model.disp[scatterer.scattering_type]
    assert "no DISP for O; using International Tables Vol C 4.2.6.8 f'=0.0106 f''=0.0060" in model.notes
    assert not any("Co" in note and "no DISP" in note for note in model.notes)


def test_the_values_of_the_caller_go_over_the_table():
    model = build.build(text_at(0.71073), disp_defaults={"O": (0.1, 0.2)})
    assert model.disp["O"] == (0.1, 0.2) and model.disp["Co"] == (0.3494, 0.9721)
    assert model.disp_sources["O"] == "caller" and model.disp_sources["Co"] == "iucr"


@pytest.mark.parametrize("wavelength, named, source", [
    (0.71073, "International Tables Vol C 4.2.6.8", "International Tables Vol C Tables 4.2.6.8 and 6.1.1.4"),
    (1.34139, "Sasaki", "International Tables Vol C 6.1.1.4 (f), Sasaki (f-prime, f-double-prime)"),
    (0.0251, "Mo K-alpha (no table at this wavelength)",
     "International Tables Vol C Tables 4.2.6.8 (values of Mo K-alpha) and 6.1.1.4"),
])
def test_the_listing_and_the_cif_name_the_source(tmp_path, wavelength, named, source):
    text = text_at(wavelength, ["DISP $Co 0.5 1.5 0"]).replace("WGHT 0.05 1.2", "WGHT 0").replace(
        "FVAR 1.0 0.7", "L.S. 1\nACTA\nFVAR 1.0 0.7")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    stream = io.StringIO()
    assert job.run(str(tmp_path / "x"), threads=1, stream=stream) == 0
    values = disp_fallback("O", wavelength)
    warning = "** Warning: no DISP for O; using %s f'=%.4f f''=%.4f **" % (named, *values[:2])
    assert warning in stream.getvalue()
    assert warning in (tmp_path / "x.lst").read_text()
    cif = (tmp_path / "x.cif").read_text(encoding="latin-1")
    block = iotbx.cif.reader(input_string=cif, raise_if_errors=True).model()["x"]
    rows = {symbol: (real, imag, where) for symbol, real, imag, where in zip(
        block["_atom_type_symbol"], block["_atom_type_scat_dispersion_real"],
        block["_atom_type_scat_dispersion_imag"], block["_atom_type_scat_source"])}
    assert rows["O"] == ("%.4f" % values[0], "%.4f" % values[1], source)
    # SFAC names C and no atom is C: what an atom would take, as SHELXL writes it
    assert rows["C"] == ("%.4f" % disp_fallback("C", wavelength)[0], "%.4f" % disp_fallback("C", wavelength)[1], source)
    assert rows["Co"] == ("0.5000", "1.5000", "International Tables Vol C 6.1.1.4 (f), DISP (f-prime, f-double-prime)")


@pytest.mark.parametrize("wavelength", [0.0251, 0.0197, 3.5])
def test_outside_sasakis_table_the_values_are_those_of_mo_as_in_shelxl(wavelength):
    # (cctbx gives -9999 there without an error; SHELXL 2025/1 takes Mo K-alpha at 0.0251 and at 3.5 A)
    for element in ("C", "Co", "I"):
        assert disp_fallback(element, wavelength) == (*VALUES[0.71073][element], "mo")
    assert disp_fallback("H", wavelength)[:2] == (0.0, 0.0)
    assert disp_fallback("O2-", wavelength) == (*VALUES[0.71073]["O"], "mo")
