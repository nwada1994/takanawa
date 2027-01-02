"""The CIF of hydrogen atoms that takanawa places on a mirror: occupancy and site symmetry order of the place they are on
(docs/findings/move-omit-atoms.md)."""

from takanawa import job

import mirror_synth


def test_placed_hydrogen_atoms_on_a_mirror(tmp_path):
    (tmp_path / "m.ins").write_text(mirror_synth.ins_text())
    (tmp_path / "m.hkl").write_text(mirror_synth.hkl_text())
    job.run(tmp_path / "m")
    assert mirror_synth.cif_hydrogens((tmp_path / "m.cif").read_text()) == mirror_synth.EXPECTED
    # name.res has them as before
    res = (tmp_path / "m.res").read_text()
    assert [line.split()[5] for line in res.splitlines() if line.startswith("H") and len(line.split()) > 6] == ["10.50000"] * 8
