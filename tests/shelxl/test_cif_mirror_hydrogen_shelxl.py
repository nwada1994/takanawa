"""The CIF of hydrogen atoms on a mirror against shelxl (docs/findings/move-omit-atoms.md)."""
import pytest

from takanawa import job
from takanawa.dev import shelxl

import mirror_synth

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]


def test_occupancy_and_order_of_hydrogen_atoms_on_a_mirror(tmp_path):
    mine = tmp_path / "takanawa"
    mine.mkdir()
    for directory in (tmp_path, mine):
        (directory / "m.ins").write_text(mirror_synth.ins_text())
        (directory / "m.hkl").write_text(mirror_synth.hkl_text())
    shelxl.run(tmp_path, "m", flags=("-t1",), mem="2g")
    job.run(mine / "m")
    theirs = mirror_synth.cif_hydrogens((tmp_path / "m.cif").read_text())
    assert theirs == mirror_synth.EXPECTED
    assert mirror_synth.cif_hydrogens((mine / "m.cif").read_text()) == theirs
