"""The names of the atoms in the listings (step L-6r, docs/findings/output-review.md, section 3): one function
makes them, `listing.display_name`, in SHELXL's order: the name, `_n` for the residue, `^a` for the PART, `_$n` for the
equivalent (`C2^a_$1`, as SHELXL's tables of the restraints give it: out/restraint-names/eqiv_parts and eqiv_part0)."""

import io
import os

import pytest

import probe
from takanawa import atom_listing, bond_listing, geometry_listing, hydrogen_listing, job, listing, peaks_listing, refine
from takanawa.shelx import build, insfile
from takanawa.shelx.restraints import AtomRef, IDENTITY


@pytest.mark.parametrize("args, expected", [
    (("C2", "C"), "C2"),
    (("CL1", "Cl"), "Cl1"),
    (("C2", "C", 3), "C2_3"),
    (("C2", "C", 0, 1), "C2^a"),
    (("C2", "C", 0, -1), "C2^a"),
    (("C2", "C", 0, 2), "C2^b"),
    (("C2", "C", 0, -2), "C2^b"),
    (("C2", "C", 0, 0, 1), "C2_$1"),
    (("C2", "C", 0, 1, 1), "C2^a_$1"),         # SHELXL: DFIX C1^a C2^a_$1
    (("C2", "C", 3, 1), "C2_3^a"),             # SHELXL: O2B_3^b
    (("C4", "C", 1, 0, 1), "C4_1_$1"),         # SHELXL: C4_1_$1
    (("C2", "C", 3, -2, 12), "C2_3^b_$12"),    # the three together, in the order of the others (not seen in SHELXL)
    (("C2", "C", 0, 27), "C2"),                # no letter beyond z
    (("C2", "C", 0, 0, None), "C2"),
])
def test_the_order_is_name_residue_part_equivalent(args, expected):
    assert listing.display_name(*args) == expected


def test_the_mark_of_a_part_is_the_letter_of_its_absolute_value():
    assert [listing.part_mark(p) for p in (1, -1, 2, -2, 0, 26, 27)] == ["^a", "^a", "^b", "^b", "", "^z", ""]
    assert peaks_listing.mark(1) == "^a" and peaks_listing.mark(-2) == "^b" and peaks_listing.mark(0) == ""


INS = ("TITL names\nCELL 0.71073 10 11 12 90 100 90\nZERR 4 0.001 0.001 0.001 0 0.01 0\nLATT 1\nSYMM -X,0.5+Y,0.5-Z\n"
       "SFAC C H\nUNIT 12 12\nL.S. 0\nWGHT 0.1\nEQIV $2 -X,-Y,-Z\nFVAR 1.0\nRESI 3\nPART -1\n"
       "C2 1 0.1 0.2 0.3 11 0.03\nAFIX 43\nH2 2 0.2 0.2 0.3 11 -1.2\nAFIX 0\nPART 0\nRESI 0\nC4 1 0.3 0.4 0.5 11 0.03\n"
       "PART 2\nC5 1 0.5 0.6 0.7 11 0.03\nHKLF 4\nEND\n")


def test_every_place_that_names_an_atom_gives_the_same_name():
    ins = insfile.read(INS)
    by_name = {a.name: a for a in ins.atoms}
    c2, c4, c5 = by_name["C2"], by_name["C4"], by_name["C5"]
    expected = {"C2": "C2_3^a", "C4": "C4", "C5": "C5^b"}
    # the names of the table of the atoms and of the others that list every atom
    assert dict(zip((a.name for a in ins.atoms), refine.display_labels(ins))) == {**expected, "H2": "H2_3^a"}
    assert hydrogen_listing._name(c2) == "C2_3^a" and hydrogen_listing._name(c5) == "C5^b"
    # the restraints name the PART the restraint selects and the equivalent
    ref = AtomRef(c2.index, IDENTITY, -1, 2)
    assert listing.restraint_atom(ref, ins) == "C2_3^a_$2"
    assert listing.restraint_atom(AtomRef(c4.index), ins) == "C4"
    assert listing.restraint_atom(AtomRef(c5.index, IDENTITY, 2), ins) == "C5^b"
    # the BOND tables number the equivalent by the EQIV of the .ins
    operators = bond_listing.Operators(ins)
    assert operators.name(AtomRef(c2.index, "-x,-y,-z")) == "C2_3^a_$2"
    assert operators.name(AtomRef(c5.index)) == "C5^b"
    # the tables of the geometry
    assert geometry_listing._plain_name(ins, AtomRef(c2.index, IDENTITY, -1, 2), True) == "C2_3^a_$2"
    assert geometry_listing._plain_name(ins, AtomRef(c2.index, IDENTITY, -1, 2), False) == "C2_3^a"
    assert geometry_listing._plain_name_no_part(ins, c2.index) == "C2_3"
    # the messages about the AFIX groups write the letter of a positive PART only (the negative one was not seen)
    assert insfile.display_name(c2) == "C2_3" and insfile.display_name(c5) == "C5^b"
    assert insfile.display_name(c5, with_part=False, with_residue=False) == "C5"


def test_the_hydrogen_atoms_of_a_group_take_the_part_of_the_pivot_in_the_table_of_the_atoms():
    # C3 of the probe in PART 1 and its hydrogen atoms in PART 0: SHELXL writes H3A^a (H3A_9999^a with a residue)
    text = probe.ins_text(ls_cycles=0).replace("C3 1 ", "PART 1\nC3 1 ").replace("AFIX 137", "PART 0\nAFIX 137")
    model = build.build(text)
    labels = refine.display_labels(model.ins)
    names = atom_listing.listed_names(model, labels)
    changed = {labels[i]: names[i] for i in range(len(labels)) if names[i] != labels[i]}
    assert changed == {"H3A": "H3A^a", "H3B": "H3B^a", "H3C": "H3C^a"}
    assert next(n for n in names if n.startswith("C3")) == "C3^a"


# ---- the tables of the restraints of an input with PART and EQIV ---------------------------------------------

MICRO = ("TITL restraint framework survey\nCELL .71073 14 15 16 90 90 90\nZERR 2 .001 .001 .001 0 0 0\nLATT 1\n"
         "SFAC C\nDISP C 0 0 0\nUNIT 12\nL.S. 0\nWGHT .03 .5\nEQIV $1 -X,-Y,-Z\n%(restraint)s\nMORE 3\n"
         "DAMP .7 0.000000001\nFVAR .8\n%(first)s"
         "C1 1 0.142857143 0.133333333 0.125000000 11 0.025000 0.035000 =\n 0.045000 0.002000 0.003000 -0.001000\n"
         "C2 1 0.246428571 0.133333333 0.125000000 11 0.028000 0.037000 =\n 0.043000 0.003000 0.002000 0.000000\n"
         "%(second)s"
         "C3 1 0.303571429 0.213333333 0.136250000 11 0.031000 0.039000 =\n 0.041000 0.004000 0.001000 0.001000\n"
         "C4 1 0.392857143 0.206666667 0.125000000 11 0.034000 0.041000 =\n 0.039000 0.005000 0.000000 0.002000\n"
         "C5 1 0.303571429 0.306666667 0.156250000 11 0.037000 0.043000 =\n 0.037000 0.006000 -0.001000 0.003000\n"
         "C6 1 0.428571429 0.333333333 0.312500000 11 0.040000 0.045000 =\n 0.035000 0.007000 -0.002000 0.004000\n"
         "HKLF 4\nEND\n")
BOTH = "PART 2\nC1 1 .21 .27 .31 11 .03\nC2 1 .32 .37 .42 11 .04\nPART 0\n"


def micro(first_part, restraint, second=BOTH):
    return MICRO % {"restraint": restraint, "first": first_part, "second": second}


def run_listing(tmp_path, ins):
    (tmp_path / "t.ins").write_text(ins)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(ins, d_min=1.5, seed=14))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
    finally:
        os.chdir(old)
    return (tmp_path / "t.lst").read_text().splitlines()


def restraint_names(lst):
    """The names of the pair in the first Summary and of the restraint in the table of the disagreeable ones."""
    pair = next(line.split()[2:] for line in lst if line.split()[:2] == ["9.0000", "0.000"])
    row = next(line.split()[5:] for line in lst if line.split()[4:5] == ["DFIX"])
    return " ".join(pair), " ".join(row)


@pytest.mark.parametrize("first_part, restraint, expected", [
    # the saved SHELXL tables of out/restraint-names: eqiv_parts, eqiv_part0 (PART 0 in front of the other one)
    ("PART 1\n", "DFIX 9 .0001 C1 C2_$1", ("C1^a - C2^a_$1", "C1^a C2^a_$1")),
    ("PART 1\n", "DFIX 9 .0001 C1^a C2_$1^a", ("C1^a - C2^a_$1", "C1^a C2^a_$1")),
    ("PART -1\n", "DFIX 9 .0001 C1 C2_$1", ("C1^a - C2^a_$1", "C1^a C2^a_$1")),
])
def test_a_part_and_an_equivalent_in_a_restraint_are_named_in_shelxls_order(tmp_path, first_part, restraint, expected):
    ins = micro(first_part, restraint, BOTH.replace("PART 2", "PART -2") if first_part == "PART -1\n" else BOTH)
    lst = run_listing(tmp_path, ins)
    assert restraint_names(lst) == expected
    # the equivalent follows the PART everywhere but in the echo of the instruction
    assert not any("_$1^" in line for line in lst if "DFIX 9 .0001" not in line)


def test_an_equivalent_of_an_atom_in_no_part_next_to_an_atom_in_none(tmp_path):
    # eqiv_part0 of the survey: C1 alone in PART 0, C2 of PART 1; the table has C1 C2^a_$1
    ins = micro("", "DFIX 9 .0001 C1 C2_$1", "").replace("C2 1 0.246428571", "PART 1\nC2 1 0.246428571").replace(
        "C3 1 0.303571429", "PART 0\nC3 1 0.303571429")
    lst = run_listing(tmp_path, ins)
    assert restraint_names(lst) == ("C1 - C2^a_$1", "C1 C2^a_$1")
