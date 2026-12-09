"""R(int) with positive, zero and negative totals of repeated observations."""

import re

import pytest

from takanawa.dev import listing_check, shelxl
from takanawa.shelx import insfile

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

INS = """TITL Rint controls
CELL 0.71073 10 11 12 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C
DISP $C 0 0 0
UNIT 1
L.S. 0
WGHT 0.1
FVAR 2.0
C1 1 0.1 0.2 0.3 11 0.03
HKLF 4
END
"""


def assert_completed(out, directory, name):
    for program in ("shelxl", "takanawa"):
        text = (directory / program / (name + ".res")).read_text(encoding="latin-1")
        assert text.strip(), program
        assert re.search(r"(?m)^END\s*$", text), program
        assert [atom.name for atom in insfile.read(text).atoms] == ["C1"], program
        assert shelxl.read_listing(out[program][1]).wr2 is not None, program


@pytest.mark.parametrize("groups, expected", [
    ([[8, 12]], "0.2000"),
    ([[-12, -8]], "0.0000"),
    ([[-2, 2]], "0.0000"),
    ([[-12, -8], [18, 22]], "0.4000"),
    ([[-22, -18], [8, 12]], "0.0000"),
    ([[-12, -8], [8, 12]], "0.0000"),
], ids=["positive", "negative", "zero", "mixed-positive", "mixed-negative", "mixed-zero"])
def test_nonpositive_total_r_int_matches_shelxl(tmp_path, groups, expected):
    rows = [(j, 0, 0, value, 100)
            for j, group in enumerate(groups, 1) for value in group]
    rows += [(j, 1, 0, 100, 5) for j in range(1, 8)]
    rows.append((0, 0, 0, 0, 0))
    hkl = "".join("%4d%4d%4d%8.2f%8.2f\n" % row for row in rows)
    out = listing_check.run_both(INS, hkl, tmp_path, "rint")
    assert_completed(out, tmp_path, "rint")
    for program in ("shelxl", "takanawa"):
        matches = re.findall(r"R\(int\) =\s*(\S+)", out[program][0])
        assert matches == [expected], (program, matches)


def test_three_equivalent_measurements_in_p2_match_shelxl(tmp_path):
    # Independent control: a different group, three measurements per class,
    # and symmetry-equivalent indices rather than only repeated indices.
    ins = INS.replace("LATT -1\n", "LATT -1\nSYMM -X,Y,-Z\n")
    rows = [(1, 1, 1, -9, 10), (-1, 1, -1, -3, 10), (1, 1, 1, -6, 10),
            (2, 1, 1, 12, 10), (-2, 1, -1, 18, 10), (2, 1, 1, 24, 10)]
    rows += [(j, 2, 1, 100, 5) for j in range(1, 8)]
    rows.append((0, 0, 0, 0, 0))
    hkl = "".join("%4d%4d%4d%8.2f%8.2f\n" % row for row in rows)
    out = listing_check.run_both(ins, hkl, tmp_path, "rint_p2")
    assert_completed(out, tmp_path, "rint_p2")
    for program in ("shelxl", "takanawa"):
        matches = re.findall(r"R\(int\) =\s*(\S+)", out[program][0])
        assert matches == ["0.5000"], (program, matches)
