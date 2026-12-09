"""shelxl stops at an instruction inside a FRAG ... FEND, and takanawa refuses it (policy.check;
stage 2, step 13, D-13; docs/findings/frag-lines.md).  The shelxl half runs where shelxl is
installed; the takanawa half is in tests/unit/test_policy.py.
"""

import pytest

from takanawa.dev import shelxl
from takanawa.shelx import insfile, policy

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

FRAGMENT = "FRAG 17 1 1 1 90 90 90\nCf1 1 0.20000 0.30000 0.40000 11.0 0.030\nFEND\n"
LINES = ["L.S. 0", "WGHT 0.1", "DFIX 1.6 C1 C2", "SAME C1 C2", "SADI C1 C2 C2 C3", "ACTA",
         "AFIX 0", "AFIX 23", "PART 1", "RESI 1 LIG"]


@pytest.mark.parametrize("line", LINES)
def test_shelxl_stops_at_an_instruction_inside_a_fragment(tmp_path, line):
    head, tail = probe.ins_text(ls_cycles=8).split("HKLF 4\n", 1)
    text = head + FRAGMENT.replace("FEND\n", line + "\nFEND\n") + "HKLF 4\n" + tail
    (tmp_path / "t.ins").write_text(text, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(probe.hkl_text(probe.ins_text(ls_cycles=8)),
                                    encoding="latin-1")
    result = shelxl.run(tmp_path, "t", flags=("-t1",), mem="2g", timeout=600)
    assert "NOT ALLOWED IN FRAG...FEND SECTION" in result.stdout + result.stderr
    res = tmp_path / "t.res"
    assert not res.exists() or not res.read_text(encoding="latin-1").strip()
    # takanawa refuses the same input
    errors = policy.check(insfile.read(text)).errors
    assert any("inside a FRAG ... FEND block" in e for e in errors), errors


@pytest.mark.parametrize("line", ["REM something", ""])
def test_shelxl_reads_a_rem_or_a_blank_line_in_a_fragment(tmp_path, line):
    head, tail = probe.ins_text(ls_cycles=8).split("HKLF 4\n", 1)
    text = head + FRAGMENT.replace("FEND\n", line + "\nFEND\n") + "HKLF 4\n" + tail
    (tmp_path / "t.ins").write_text(text, encoding="latin-1")
    (tmp_path / "t.hkl").write_text(probe.hkl_text(probe.ins_text(ls_cycles=8)),
                                    encoding="latin-1")
    result = shelxl.run(tmp_path, "t", flags=("-t1",), mem="2g", timeout=600)
    assert "NOT ALLOWED" not in result.stdout + result.stderr
    assert (tmp_path / "t.res").read_text(encoding="latin-1").strip()
