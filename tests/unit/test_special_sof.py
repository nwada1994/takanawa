"""Fixed 11 on special sites (spec section 6.2, D-36)."""

import pytest

from takanawa import fcf
from takanawa.shelx import build, insfile, write_res


GROUPS = {
    "p-1": (1, (), "0 0 0", 0.5),
    "p222": (-1, ("-X,-Y,Z", "X,-Y,-Z", "-X,Y,-Z"), "0 0 0", 0.25),
    "p4": (-1, ("-Y,X,Z", "-X,-Y,Z", "Y,-X,Z"), "0 0 0.23", 0.25),
}


def sof_text(group="p-1", sof=11, general=False, override=None):
    latt, symms, site, _ = GROUPS[group]
    if general:
        site = "0.17 0.29 0.41"
    prefix, suffix = "", ""
    if override == "part":
        prefix, suffix = "PART 1 11\n", "PART 0\n"
    elif override == "afix":
        prefix, suffix = "AFIX 2 0 11\n", "AFIX 0\n"
    tail = "" if sof is None else " %s 0.03" % sof
    lines = ["TITL special sof", "CELL 0.71073 8 8 10 90 90 90",
             "ZERR 1 0 0 0 0 0 0", "LATT %d" % latt]
    lines += ["SYMM " + s for s in symms]
    lines += ["SFAC C O", "DISP $C 0 0 0", "DISP $O 0 0 0", "UNIT 1 4",
              "L.S. 0", "WGHT 0.05 0", "FVAR 2 1"]
    return "\n".join(lines) + "\n" + prefix + "C1 1 " + site + tail + "\n" + suffix + (
        "O1 2 0.31 0.13 0.22 11 0.03\nHKLF 4\nEND\n")


@pytest.mark.parametrize("group", GROUPS)
@pytest.mark.parametrize("general", [False, True])
@pytest.mark.parametrize("sof", [None, 11, 10.5, 10.25, 10.8, 10.9999, 11.0001])
def test_only_fixed_eleven_resolves_to_the_special_sites_share(group, general, sof):
    text = sof_text(group, sof, general)
    model = build.build(text)
    atom, sc = model.ins.atoms[0], model.xray_structure.scatterers()[0]
    weight = 1.0 if general else GROUPS[group][3]
    expected = weight if sof is None or sof == 11 else sof - 10
    assert atom.sof.value(model.ins.fvar) == pytest.approx(expected if sof is not None else 1)
    assert sc.occupancy == pytest.approx(expected / weight)
    assert not sc.flags.grad_occupancy()
    assert fcf.atom_contents(model.ins, model.xray_structure)[0] == pytest.approx(
        expected * model.xray_structure.space_group().order_z())
    res = write_res.write(model.ins, model.xray_structure, model.free_variables)
    again = insfile.read(res)
    assert again.atoms[0].sof.written == pytest.approx(10 + expected)


@pytest.mark.parametrize("override", ["part", "afix"])
def test_fixed_eleven_overrides_resolve_and_roundtrip(override):
    text = sof_text(sof=10.25, override=override)
    model = build.build(text)
    assert model.ins.atoms[0].sof_from == override
    assert model.ins.atoms[0].sof.written == 10.5
    assert model.xray_structure.scatterers()[0].occupancy == 1
    res = write_res.write(model.ins, model.xray_structure, model.free_variables)
    assert next(line for line in res.splitlines() if line.startswith("C1 ")).split()[5] == "10.50000"
    assert build.build(res).xray_structure.scatterers()[0].occupancy == 1


@pytest.mark.parametrize("sof", [1, 21])
def test_free_or_dependent_sof_of_one_is_not_fixed_eleven(sof):
    model = build.build(sof_text(sof=sof))
    assert model.ins.atoms[0].sof.written == sof
    assert model.xray_structure.scatterers()[0].occupancy == 2
    assert model.xray_structure.scatterers()[0].flags.grad_occupancy()


def test_resolving_the_model_does_not_change_the_source_records_or_later_builds():
    text = sof_text()
    model = build.build(text)
    assert insfile.read(text).atoms[0].sof.written == 11
    assert model.ins.atoms[0].record.text == insfile.read(text).atoms[0].record.text
    assert " 11 0.03" in model.ins.atoms[0].record.text
    assert build.build(text).ins.atoms[0].sof.written == 10.5
