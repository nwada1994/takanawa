"""Residue identities in the two Fourier output paths, against SHELXL."""

import pytest

from takanawa.dev import fourier_check, shelxl

import probe


@pytest.mark.shelxl
@pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")
def test_duplicate_names_in_different_residues_against_shelxl(tmp_path):
    ins = shelxl.edited(probe.ins_text(ls_cycles=10),
                        drop={"FMAP", "PLAN", "GRID"}, add=["FMAP 2", "PLAN 20"])
    # Three C1 atoms have different SFAC numbers and belong to different
    # residues.  Calculation labels alone cannot identify the nearest atom.
    ins = ins.replace("CO1 5", "RESI A 1\nC1 5")
    ins = ins.replace("O1 4", "RESI A 2\nC1 4")
    ins = ins.replace("N1 3", "RESI A 3\nN1 3")
    rows, xs, out = fourier_check.run(ins, probe.hkl_text(ins), tmp_path, "labels")
    assert len(rows) == 2
    assert all(r.ok for r in rows), fourier_check.format_rows("labels", rows)
    assert {r.kind for r in rows} == {"Highest peak", "Deepest hole"}
    assert all("_" in r.shelxl.atom for r in rows)
    own, own_xs = fourier_check.shelxl_own_rows(out)
    assert own is not None and len(own) == 2
    assert all(r.ok for r in own), fourier_check.format_rows("labels own FCF", own)
    assert [s.label for s in xs.scatterers()] == [s.label for s in own_xs.scatterers()]
    assert {"C1_1", "C1_2", "C1_3"}.issubset({s.label for s in xs.scatterers()})
