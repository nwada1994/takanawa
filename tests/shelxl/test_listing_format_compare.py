"""The format sections of takanawa's listing against shelxl's (step L-6a,
docs/findings/listing-format.md): the frames, the command line, the cell contents, the table of
X-H distances, the weights, the occupancy sum, the time profile, the sections that MORE 0 leaves
out, the equivalents that only a restraint names, and the blank lines and trailing blanks around
every line that both write (listing_format_check.py).  Runs shelxl only where it is installed.
"""

import re
from pathlib import Path

import pytest

from takanawa.dev import cifref, listing_format_check as lfc, shelxl

import probe

COD = Path(__file__).parents[1] / "data" / "cod"

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

DROP = {"ACTA", "BOND", "CONF", "HTAB", "MORE", "LIST", "FMAP", "PLAN", "MERG", "EXTI"}


def assert_agrees(tmp_path, ins, hkl, name, later=(), flags=("-t1",)):
    out = lfc.run_both(ins, hkl, tmp_path, name, mem="2g", flags=flags)
    report = lfc.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1],
                       name, later=later)
    print(lfc.format_report(report))
    assert report.failures == [], lfc.format_report(report)
    return out


def listing_of(out, program):
    return out[program][1]


def test_probe_default_layout(tmp_path):
    # AFIX 137 (the X-H table), a free variable for the water (the occupancy sum), three cycles
    base = probe.ins_text(ls_cycles=3)
    out = assert_agrees(tmp_path, base, probe.hkl_text(base), "probe_default")
    assert "Default effective X-H" in listing_of(out, "shelxl")
    assert "Default effective X-H" in listing_of(out, "takanawa")


def test_hfix_makes_the_table_of_xh_distances(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lines = [line for line in base.split("\n") if not line.startswith(("AFIX", "H3A", "H3B", "H3C"))]
    ins = "\n".join(lines).replace("FVAR", "HFIX 137 C3\nFVAR", 1)
    out = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_hfix")
    assert "Default effective X-H" in listing_of(out, "shelxl")


def test_probe_more2_temperature_and_one_weight_parameter(tmp_path):
    # MORE 2 writes the contents of the cell; TEMP -50 is between the two steps of the X-H distances;
    # a WGHT with the one parameter has b = 0.00 in the Weight line
    base = probe.ins_text(ls_cycles=2)
    ins = shelxl.edited(base.replace("WGHT 0.03 0.5", "WGHT 0.05"), add=["MORE 2", "TEMP -50"])
    out = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_more2")
    assert "Unit-cell contents" in listing_of(out, "takanawa")
    assert "T =  -50.0C" in listing_of(out, "takanawa")


def test_probe_more0_leaves_sections_out(tmp_path):
    base = probe.ins_text(ls_cycles=3)
    ins = shelxl.edited(base, add=["MORE 0"])
    out = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_more0")
    for program in ("shelxl", "takanawa"):
        lines = listing_of(out, program).split("\n")
        # the headings are not written; takanawa's warning on MORE 0 names the sections in its text
        for heading in ("Covalent radii", "Principal mean square", "Most Disagreeable",
                        "Default effective X-H"):
            assert not any(line.strip().startswith(heading) for line in lines), (program, heading)


def test_all_isotropic_atoms_have_no_principal_values(tmp_path):
    base = probe.ins_text(ls_cycles=2)
    lines = []
    for line in base.split("\n"):
        words = line.split()
        if len(words) == 12 and words[1].isdigit() and words[5] in ("11.0", "21.0"):
            line = " ".join(words[:7])      # one U in place of the six
        lines.append(line)
    ins = "\n".join(lines)
    out = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_isotropic")
    assert "Principal mean square" not in listing_of(out, "shelxl")
    assert "Principal mean square" not in listing_of(out, "takanawa")


def test_special_positions_deuterium_and_partial_occupancy(tmp_path):
    # inversion centres (default and written-out occupancy), D, a half H and the water on a free variable
    base = probe.ins_text(ls_cycles=0)
    text = base.replace("SFAC C H N O CO", "SFAC C H N O CO D").replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 4 4")
    text = text.replace("WGHT 0.03 0.5", "WGHT 0.03 0.5\nMORE 2")
    text = text.replace("HKLF 4", "\n".join([
        "C9 1 0.00000 0.00000 0.00000 11.0 0.03", "C10 1 0.50000 0.00000 0.00000 10.5 0.03",
        "D1 6 0.70000 0.70000 0.20000 11.0 0.03", "H9 2 0.80000 0.10000 0.70000 10.5 0.03", "HKLF 4"]))
    out = assert_agrees(tmp_path, text, probe.hkl_text(base), "probe_special")
    assert "Unit-cell contents" in listing_of(out, "shelxl")
    # the sums of the asymmetric unit: 6 + 1 (the water) + 0.5 + 0.5 and 3 + 1 + 0.5
    assert "8.00 for non-hydrogen and     4.50 for H and D" in listing_of(out, "takanawa")


def test_restraint_only_equivalent_is_in_the_legend(tmp_path):
    d = cifref.read_deposit(COD / "1573263.cif")
    ins = shelxl.edited(d.res_text, drop=DROP, ls_cycles=0,
                        add=["DFIX 2.5 0.02 C1 C2_$1"])      # the deposit has EQIV $1 -x+1, -y+1, -z
    out = assert_agrees(tmp_path, ins, d.hkl_text, "1573263_equivalent")
    assert "Operators for generating equivalent atoms" in listing_of(out, "shelxl")
    assert "Operators for generating equivalent atoms" in listing_of(out, "takanawa")


def test_flags_and_a_long_name(tmp_path):
    # -a below 50000 is raised to it, the file name is cut at 25 characters in the start frame and at 13
    # in the end frame, and the number of threads is shown
    base = probe.ins_text(ls_cycles=1)
    name = "a_name_longer_than_the_frames_fields_0123456789"
    out = assert_agrees(tmp_path, base, probe.hkl_text(base), name, flags=("-b4000", "-a1000", "-t2"))
    for program in ("shelxl", "takanawa"):
        assert "%s -a50000 -b4000 -c624 -g0 -m0 -t2" % name in listing_of(out, program)
        assert "+  " + name[:25] + "  started at" in listing_of(out, program)
        assert "+  " + name[:13] + " finished at" in listing_of(out, program)


@pytest.mark.parametrize("more, contents, hydrogens", [("-1", 0, 1), ("-2", 1, 3)])
def test_a_negative_more_writes_the_sections_of_its_absolute_value(tmp_path, more, contents, hydrogens):
    # step L-6r: MORE -1 writes the idealized hydrogen atoms before the final calculation (as MORE 1), MORE -2 those
    # before every cycle and the contents of the cell (as MORE 2); out/listing-basics/probe_more_minus{1,2}
    base = probe.ins_text(ls_cycles=2)
    out = assert_agrees(tmp_path, shelxl.edited(base, add=["MORE " + more]), probe.hkl_text(base), "probe_more" + more)
    for program in ("shelxl", "takanawa"):
        text = listing_of(out, program)
        assert text.count("\n Unit-cell contents from UNIT") == contents, program
        assert text.count("\n Idealized hydrogen atom generation before cycle") == hydrogens, program


def cycle_blocks(lst):
    """The lines of each cycle from its `Weight =` line to its `Max. shift` line, as the format check reads them (digits
    as one #, the runs of blanks as one, no signs, no names of atoms: the figures of the two programs differ in value
    and width, and `Maximum memory (B)` is not held)."""
    lines = lst.split("\n")
    blocks = []
    for i, line in enumerate(lines):
        if line.startswith(" Weight = "):
            k = next((j for j in range(i, len(lines)) if lines[j].startswith((" Max. shift = ", " Final Structure"))), None)
            if k is not None and lines[k].startswith(" Max. shift = "):
                # without the signs of the figures and the names of the atoms of the Max. shift line
                blocks.append([re.sub(r"#+", "#", re.sub(r"-(?=#)", "", lfc.loose(x))).split(" for ")[0]
                               for x in lines[i:k + 1]])
    return blocks


def test_a_cgls_cycle_has_the_lines_of_the_conjugate_gradients_as_shelxl_writes_them(tmp_path):
    # step L-6r (review 1-3): the heading, the iterations, the shifts and values of OSF and of the free variables
    # (two of them carried by no atom, so the lines wrap), the blank lines, and no `Mean shift/esd` on either output
    base = probe.ins_text(ls_cycles=3)
    ins = base.replace("L.S. 3", "CGLS 3").replace("FVAR 1.0 0.6", "FVAR 1.0 0.6 0.4 0.3")
    out = assert_agrees(tmp_path, ins, probe.hkl_text(base), "probe_cgls")
    shelxl_blocks, takanawa_blocks = cycle_blocks(listing_of(out, "shelxl")), cycle_blocks(listing_of(out, "takanawa"))
    assert len(shelxl_blocks) == len(takanawa_blocks) == 3
    assert shelxl_blocks == takanawa_blocks
    assert "Conjugate gradient solution of sparse normal equations" in listing_of(out, "takanawa")
    for program in ("shelxl", "takanawa"):
        assert "Mean shift/esd" not in listing_of(out, program) and "Mean shift/esd" not in out[program][0]
        assert "Conjugate" not in out[program][0]
