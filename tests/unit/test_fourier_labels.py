"""Full atom identities in Fourier output, independently of calculation labels."""

import numpy as np
import pytest

from takanawa import fourier, grids
from takanawa.dev import fourier_check as fc
from takanawa.shelx import build

from test_fourier import _write_inputs, _run

MODEL = """TITL atom labels
CELL 0.71073 10 11 12 90 100 90
LATT 1
SFAC C O
UNIT 2 1
FVAR 1
RESI A 1
C1 1 0.1 0.2 0.3 11 0.03
RESI A 2
C1 1 0.4 0.5 0.6 10.5 0.04
RESI 0
O1 2 0.7 0.8 0.9 11 0.02 0.03 0.04 0.001 0.002 0.003
HKLF 4
END
"""


def _numerical_data(xs):
    return [(s.site, s.u_iso, s.u_star, s.occupancy, s.scattering_type, s.fp, s.fdp)
            for s in xs.scatterers()]


def test_output_geometry_keeps_atom_order_and_numbers_with_full_residue_labels():
    model = build.build(MODEL)
    original = model.xray_structure
    before = _numerical_data(original)
    display = fourier.output_structure(model)
    assert [s.label for s in original.scatterers()] == ["C1", "C1", "O1"]
    assert [s.label for s in display.scatterers()] == ["C1_1", "C1_2", "O1"]
    assert _numerical_data(display) == before == _numerical_data(original)
    assert display.space_group() == original.space_group()
    assert display.unit_cell().parameters() == original.unit_cell().parameters()
    for i, label in enumerate(model.cif_labels):
        assert fourier.nearest_atom(original.scatterers()[i].site, display) == (0.0, label)
    display.scatterers()[0].label = "changed"
    assert original.scatterers()[0].label == "C1"


@pytest.mark.parametrize("problem", ["missing_label", "atom_order", "label_order"])
def test_inconsistent_output_label_mappings_are_rejected(problem):
    model = build.build(MODEL)
    if problem == "missing_label":
        model.cif_labels.pop()
    elif problem == "atom_order":
        model.ins.atoms.reverse()
    else:
        model.cif_labels.reverse()
    with pytest.raises(ValueError, match="Fourier output atom labels"):
        fourier.output_structure(model)


def test_automatic_product_map_and_fcf_reconstruction_keep_the_residue_identity(tmp_path,
                                                                                 monkeypatch):
    _write_inputs(tmp_path, ["FMAP 2"])
    path = tmp_path / "x.ins"
    ins = path.read_text().replace("C1 1 0.10", "RESI A 1\nC1 1 0.10")
    # Keep the S scatterer at its original site, but give it the same atom name
    # in another residue.  Identity must come from its index and full label.
    ins = ins.replace("S1 2 0.40", "RESI A 2\nC1 2 0.40")
    ins = ins.replace("BR1 3", "RESI 0\nBR1 3")
    path.write_text(ins)
    stdout = _run(tmp_path)
    res, listing, fcf = [(tmp_path / ("x." + suffix)).read_text()
                          for suffix in ("res", "lst", "fcf")]
    model = build.build(res)
    reported = fc.parse(stdout)
    assert set(reported) == {"Highest peak", "Deepest hole"}
    for line in reported.values():
        distances = fourier.image_distances(line.frac,
                     [s.site for s in model.xray_structure.scatterers()],
                     model.xray_structure.space_group(), model.xray_structure.unit_cell())
        assert line.atom == model.cif_labels[int(np.argmin(distances))]
    assert any("_" in line.atom for line in reported.values())
    out = {"shelxl_res": res, "shelxl_fcf": fcf, "shelxl": (stdout, listing),
           "takanawa_res": res, "takanawa_fcf": fcf, "takanawa": (stdout, listing)}
    _, xs, _ = fc.analyse(out, ins)
    assert [s.label for s in xs.scatterers()] == model.cif_labels
    grid = grids.automatic_grid(xs.space_group(), xs.unit_cell(), fc.data_resolution(fcf))
    own = fc.FcfMap(fcf, xs, grid, fc.operators_of(res)).lines()
    assert {kind: line.atom for kind, line in own.items()} == {
        kind: line.atom for kind, line in reported.items()}
    # Exercise the previous output path on exactly the same input.  Relabelling
    # changes only the displayed identity, including after refinement.
    with monkeypatch.context() as context:
        context.setattr(fourier, "output_structure", lambda model: model.xray_structure)
        plain = fc.parse(_run(tmp_path))
    assert set(plain) == set(reported)
    for kind, line in reported.items():
        assert (line.height, line.frac, line.distance) == (
            plain[kind].height, plain[kind].frac, plain[kind].distance)
        assert line.atom.split("_")[0] == plain[kind].atom
