"""takanawa's own reader/builder against the iotbx.shelx-based one.

Both must give the same atoms, constraints and statistics on every deposited
structure in tests/data, and the new path must keep every restraint of the
old one (until build_iotbx is retired).
"""

from pathlib import Path

import pytest

from takanawa import reflections
from takanawa.dev import cifref, regression, shelxl
from takanawa.refine import Refinement
from takanawa.shelx import build, build_iotbx

from test_build import describe_constraints  # tests/unit, see tests/conftest.py

DATA = Path(__file__).parent.parent / "data"
CIFS = sorted(DATA.glob("*.cif"))


def scatterer_rows(model):
    rows = []
    for sc in model.xray_structure.scatterers():
        f = sc.flags
        rows.append((sc.label, sc.scattering_type, tuple(sc.site), sc.occupancy,
                     sc.u_iso if f.use_u_iso() else tuple(sc.u_star),
                     f.grad_site(), f.grad_occupancy(), f.grad_u_iso(),
                     f.grad_u_aniso(), sc.fp, sc.fdp, sc.multiplicity()))
    return rows


def assert_constraints_cover(new, old):
    """Every constraint of the retired builder is in the new one with all its items the same.  The new one carries more since the
    orientation rule of the CH3, =CH2 and OH (afix_n, no_coordinates, part_of_atom, substituent_parts: docs/findings/cif-inputs.md,
    2.1.4); the retired builder does not know them."""
    new_rows, old_rows = describe_constraints(new), describe_constraints(old)
    assert [name for name, _ in new_rows] == [name for name, _ in old_rows]
    for (name, new_items), (_, old_items) in zip(new_rows, old_rows):
        new_items = dict(new_items)
        for key, value in old_items:
            assert key in new_items and new_items[key] == value, (name, key)


def restraint_atoms(model):
    result = {}
    for name, proxies in vars(model.restraints_manager).items():
        if name.endswith("proxies") and proxies is not None:
            result[name] = [tuple(map(tuple, p.i_seqs)) if name == "bond_similarity_proxies"
                            else tuple(p.i_seqs) for p in proxies]
    if model.distance_restraints:
        result.setdefault("bond_proxies", []).extend(
            tuple(ref.index for ref in item.atoms) for item in model.distance_restraints)
    return result


@pytest.mark.regression
@pytest.mark.parametrize("path", CIFS, ids=[p.stem for p in CIFS])
def test_same_model_as_iotbx_path(path):
    deposit = cifref.read_deposit(path)
    disp = deposit.reference.dispersion
    # Native FLAT, SIMU, ISOR and RIGU rows intentionally differ from iotbx proxies.
    text = shelxl.edited(deposit.res_text, drop={"SADI", "FLAT", "SIMU", "ISOR", "RIGU"})
    old = build_iotbx.build(text, disp_defaults=disp)
    old.rigu_restraints = ()  # The retired builder predates native RIGU rows.
    new = build.build(text, disp_defaults=disp)
    assert scatterer_rows(new) == scatterer_rows(old)
    assert_constraints_cover(new, old)
    assert new.free_variable_links == old.free_variable_links
    assert new.cif_labels == old.cif_labels
    assert new.reflection_settings == old.reflection_settings
    assert list(new.conformer_indices) == list(old.conformer_indices)
    # the new path expands 'A > B' atom ranges, which iotbx ignores, so it
    # may add restraints; it must not lose any
    old_r, new_r = restraint_atoms(old), restraint_atoms(new)
    for kind, proxies in old_r.items():
        assert set(proxies) <= set(new_r.get(kind, ())), kind
    raw = reflections.read_hklf4(deposit.hkl_text,
                                 new.xray_structure.crystal_symmetry())
    stats = []
    for model in (old, new):
        fo, _ = reflections.prepare(raw, model.wavelength,
                                    regression.reflection_options(model))
        stats.append(Refinement(model, fo).evaluate())
    assert stats[0] == stats[1]


@pytest.mark.regression
@pytest.mark.parametrize("path", CIFS, ids=[p.stem for p in CIFS])
def test_deposited_rigu_uses_native_rows(path):
    deposit = cifref.read_deposit(path)
    text = shelxl.edited(deposit.res_text, drop={"SADI", "FLAT", "SIMU", "ISOR"})
    model = build.build(text, disp_defaults=deposit.reference.dispersion)
    assert model.rigu_restraints
    assert not getattr(model.restraints_manager, "rigu_proxies", None)
    raw = reflections.read_hklf4(deposit.hkl_text,
                                 model.xray_structure.crystal_symmetry())
    fo, _ = reflections.prepare(raw, model.wavelength,
                                regression.reflection_options(model))
    refinement = Refinement(model, fo)
    refinement.evaluate()
    assert refinement.ls.rigu_rows.reported_count == 3 * len(model.rigu_restraints)
