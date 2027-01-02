"""`Special position constraints for` of name.lst; the expected lines are SHELXL's
(docs/findings/move-omit-atoms.md, tests/shelxl/test_special_constraints_shelxl.py)."""

import pytest

import spc_synth
from takanawa import job, listing, listing_values
from takanawa.shelx import build


def blocks(ins):
    """{name: the lines under the heading} of the section for the .ins `ins`."""
    out = {}
    for name, items, retained in listing_values.special_position_constraints(build.build(ins)):
        heading, *lines = listing.special_position_constraints(name, items, retained)
        assert heading == " Special position constraints for " + name
        out[name] = [line.strip() for line in lines]
    return out


def retained(*words):
    return "Input constraints retained (at least in part) for  " + " ".join(words)


def test_mirrors_and_inversion_centres():
    ins, _ = spc_synth.case("P 1 2/m 1", spc_synth.wyckoff_atoms("P 1 2/m 1"))
    found = blocks(ins)
    assert found["C2"] == ["y = -0.0000   U23 = 0   U12 = 0   sof = 0.50000"]
    assert found["C7"] == ["x =  0.5000   y =  0.5000   z =  0.5000   U23 = 0   U12 = 0", "sof = 0.25000"]


def test_five_to_a_line_and_relations():
    ins, _ = spc_synth.case("P m -3 m", spc_synth.CUBIC_ORIENTATIONS)
    assert blocks(ins) == {
        "C1": ["y = -1.0 * x + 0.0000   z =  1.0 * x + 0.0000   U22 = 1.0 * U11   U33 = 1.0 * U11   "
               "U13 =-1.0 * U23", "U12 = 1.0 * U23   sof = 0.16667"],
        "C2": ["y = -1.0 * x + 0.0000   U22 = 1.0 * U11   U13 =-1.0 * U23   sof = 0.50000"],
        "C3": ["z = -1.0 * y + 0.0000   U33 = 1.0 * U22   U12 =-1.0 * U13   sof = 0.50000"],
        "C4": ["z = -1.0 * x + 0.0000   U33 = 1.0 * U11   U12 =-1.0 * U23   sof = 0.50000"],
        "C5": ["x =  0.5000   z = -1.0 * y + 0.0000   U33 = 1.0 * U22   U13 = 0   U12 = 0", "sof = 0.25000"],
    }


def test_hexagonal_orientations():
    ins, _ = spc_synth.case("P 6/m m m", spc_synth.HEXAGONAL_ORIENTATIONS)
    found = blocks(ins)
    assert found["C1"] == ["y =  0.5 * x + 0.0000   U13 = 2.0 * U23   U12 = 0.5 * U11   sof = 0.50000"]
    assert found["C6"] == ["z =  0.5000   y = -1.0 * x + 0.0000   U22 = 1.0 * U11   U23 = 0   U13 = 0",
                           "sof = 0.25000"]


@pytest.mark.parametrize("name, expected", (
    ("fixed_x", {"C1": ["y =  0.5000   U23 = 0   U12 = 0   sof = 0.50000", retained("xyz")]}),
    ("fixed_y_sof", {"C1": ["y =  0.5000   U23 = 0   U12 = 0   sof = 0.50000", retained("xyz", "and", "sof")]}),
    ("sof_u", {"C1": ["y =  0.5000   sof = 0.50000", retained("sof", "and", "Uij")]}),
    ("all_retained", {"C1": ["y =  0.5000   sof = 0.50000", retained("xyz", "sof", "and", "Uij")]}),
    ("anis", {"C1": ["y =  0.5000   U23 = 0   U12 = 0   sof = 0.50000"],
              "C2": ["y = -0.0000   U23 = 0   U12 = 0   sof = 0.50000"]}),
    ("part_sof", {"C1^a": ["y =  0.5000   U23 = 0   U12 = 0   sof = 0.50000", retained("sof")],
                  "C2^b": ["y = -0.0000   U23 = 0   U12 = 0   sof = 0.50000", retained("sof")],
                  "C3^a": ["y =  0.5000   z =  0.5000   U23 = 0   U13 = 0   U12 = 0", "sof = 0.25000"]}),
    ("negative_part", {"C2": ["y = -0.0000   U23 = 0   U12 = 0   sof = 0.50000"]}),
    ("eadp_follower", {"C2": ["y = -0.0000   U23 = 0   U12 = 0   sof = 0.50000"]}),
    ("exyz_moved_off", {"N2": ["y =  0.5000   U23 = 0   U12 = 0   sof = 0.50000", retained("sof")]}),
    ("exyz_moved_on", {"C1": ["y =  0.5000   U23 = 0   U12 = 0   sof = 0.50000", retained("sof")]}),
))
def test_input_forms(name, expected):
    assert blocks(spc_synth.named(name)[0]) == expected


def test_residue_names():
    assert list(blocks(spc_synth.named("residue")[0])) == ["C1_2", "C2_2^a"]


def test_hydrogen_atoms_of_an_afix_group_are_not_listed():
    """H of AFIX 3 (they ride with coordinates of their own) and free H are listed; those that AFIX places
    are not."""
    # C2 with two neighbours in the mirror, its H placed by AFIX 43; C1 far from them
    atoms = (spc_synth.atom("C1", "0.1234 0.5 0.7")
             + "AFIX 3\n" + spc_synth.atom("H1", "0.2 0.5 0.7", u="-1.2\n", sfac=2) + "AFIX 0\n"
             + spc_synth.atom("H2", "0.6 0.5 0.7", u="0.05\n", sfac=2)
             + spc_synth.atom("C3", "0.4255 0.5 0.2926") + spc_synth.atom("C4", "0.1745 0.5 0.2926")
             + spc_synth.atom("C2", "0.3 0.5 0.25")
             + "AFIX 43\n" + spc_synth.atom("H3", "0.3 0.5 0.19", u="-1.2\n", sfac=2) + "AFIX 0\n")
    ins, _ = spc_synth.case("P 4/m m m", atoms, sfac="C H", unit="4 4")
    assert list(blocks(ins)) == ["C1", "H1", "H2", "C3", "C4", "C2"]


def test_place_in_the_listing(tmp_path, monkeypatch):
    """After the reflection statistics, before what follows from the model."""
    ins, hkl = spc_synth.named("fixed_x")
    (tmp_path / "m.ins").write_text(ins)
    (tmp_path / "m.hkl").write_text(hkl)
    monkeypatch.chdir(tmp_path)
    assert job.run("m") == 0
    lines = (tmp_path / "m.lst").read_text(encoding="latin-1").splitlines()
    k = lines.index(" Special position constraints for C1")
    assert lines[k - 1] == ""
    assert lines[k - 2].startswith((" Unique reflections possible", " Unique Friedel pairs possible", " ** "))
    assert lines[k + 2] == " " + retained("xyz")
    assert lines[k + 3:k + 5] == ["", ""]
