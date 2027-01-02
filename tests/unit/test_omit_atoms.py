"""`OMIT atomnames` (docs/findings/move-omit-atoms.md): which atoms the names stand for, what stops the reading, and what an
omitted atom does to the structure factors and the refinement."""

from __future__ import annotations

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import native_rows
from takanawa.shelx import build, insfile, policy

import omit_synth
import probe


def omitted(text):
    ins = insfile.read(text)
    labels = []
    for atom in ins.atoms:
        if atom.index in ins.omitted:
            labels.append(atom.label)
    return ins, labels


@pytest.mark.parametrize("command", sorted(omit_synth.RESIDUE_CASES))
def test_the_names_stand_for_the_atoms_shelxl_takes(command):
    text = omit_synth.with_omit(omit_synth.with_residues(), command)
    _, labels = omitted(text)
    assert labels == omit_synth.RESIDUE_CASES[command]


def test_the_instructions_add_up_and_none_without():
    text = omit_synth.with_residues()
    assert omitted(text)[1] == []
    assert omitted(omit_synth.with_omit(text, "OMIT CO1", "OMIT_3 X", "OMIT -2 180", "OMIT 0 0 1"))[1] == ["CO1", "X_3"]
    # after HKLF nothing is read
    assert omitted(text.replace("HKLF 4", "HKLF 4\nOMIT CO1"))[1] == []


@pytest.mark.parametrize("command, names", [
    ("OMIT QQ", ["QQ"]), ("OMIT H3A", ["H3A"]), ("OMIT QQ CO1 RR", ["QQ", "RR"]), ("OMIT X_0", ["X_0"]),
    ("OMIT_2 Z", ["Z_2"]), ("OMIT X_+", ["X_+"]),
])
def test_a_name_that_finds_no_atom_is_warned_about(command, names):
    ins, _ = omitted(omit_synth.with_omit(omit_synth.with_residues(), command))
    assert ins.warnings == ["Unknown atom %s in OMIT instruction" % name for name in names] + [
        "Warning: no match for %d atoms in OMIT" % len(names)]


@pytest.mark.parametrize("command, words", [
    ("OMIT $S", None), ("OMIT $C1", "UNKNOWN ELEMENT C1 IN OMIT INSTRUCTION"), ("OMIT CO1 < O1", "< NOT ALLOWED HERE"),
    ("OMIT > O1", "MISPLACED < OR >"), ("OMIT O1 >", "MISPLACED < OR >"), ("OMIT $C > O1", "BADLY PLACED > ON OMIT INSTRUCTION"),
    ("OMIT CO1 > $C", r"BADLY PLACED \$C ON OMIT INSTRUCTION"), ("OMIT QQ > O1", "BADLY PLACED > ON OMIT INSTRUCTION"),
    ("OMIT CO1 >O1", "SPACE NEEDED BEFORE AND AFTER < OR >"),
])
def test_what_stops_the_reading(command, words):
    text = omit_synth.with_omit(omit_synth.with_residues(), command)
    if words is None:                   # an element of SFAC without an atom: nothing
        text = text.replace("SFAC C H N O CO", "SFAC C H N O CO S").replace("UNIT 12 12 4 8 4", "UNIT 12 12 4 8 4 0")
        assert omitted(text)[1] == []
        return
    with pytest.raises(insfile.ShelxError, match=words):
        insfile.read(text)


def test_names_and_numbers_together_are_refused():
    ins = insfile.read(omit_synth.with_omit(omit_synth.CONVERGED, "OMIT C1 0 0 1"))
    assert not ins.omitted
    assert any("OMIT with both atom names and numbers" in e for e in policy.check(ins).errors)
    assert not policy.check(insfile.read(omit_synth.with_omit(omit_synth.CONVERGED, "OMIT C1 O1"))).errors


def factors(text):
    xs = build.build(text).xray_structure
    indices = xs.structure_factors(d_min=1.0, algorithm="direct").f_calc().indices()
    return native_rows.structure_factors(xs, indices), xs


@pytest.mark.skipif(native_rows.LIB is None, reason="needs the C++ kernel")
@pytest.mark.parametrize("command", ["OMIT CO1", "OMIT C3", "OMIT $H", "OMIT O2A N1"])
def test_an_omitted_atom_has_no_part_in_the_structure_factors(command):
    text = omit_synth.with_omit(omit_synth.CONVERGED, command)
    ins = insfile.read(text)
    labels = {ins.atoms[i].label for i in ins.omitted}
    # the same structure with the sof of those atoms 0 (fixed)
    zero = "\n".join(" ".join(w[:5] + ["10.0"] + w[6:]) if (w := line.split()) and w[0] in labels else line
                     for line in omit_synth.CONVERGED.splitlines()) + "\n"
    got, xs = factors(text)
    assert np.allclose(got, factors(zero)[0], rtol=0, atol=1e-9)
    assert not np.allclose(got, factors(omit_synth.CONVERGED)[0])
    # the atom is still there
    assert xs.scatterers().size() == len(ins.atoms)
    assert [s.flags.use() for s in xs.scatterers()] == [a.index not in ins.omitted for a in ins.atoms]
    # F of the omitted structure is not taken for F of the whole one, which was calculated before (the cache of factors)
    assert native_rows.structure_state(xs) != native_rows.structure_state(build.build(omit_synth.CONVERGED).xray_structure)


@pytest.mark.skipif(native_rows.LIB is None, reason="needs the C++ kernel")
def test_the_refinement_leaves_the_omitted_atom_where_it_was(tmp_path):
    from takanawa import job
    text = omit_synth.with_omit(probe.ins_text(8), "OMIT C1")
    (tmp_path / "m.ins").write_text(text)
    (tmp_path / "m.hkl").write_text(probe.hkl_text(probe.ins_text(8)))
    result = job.refine_files(tmp_path / "m.ins", tmp_path / "m.hkl")
    res = (tmp_path / "m.res").read_text() if (tmp_path / "m.res").exists() else None
    xs = result.refinement.model.xray_structure
    c1 = next(s for s in xs.scatterers() if s.label == "C1")
    assert c1.site == pytest.approx((0.1, 0.2, 0.12), abs=1e-12)
    assert "OMIT C1" in (res if res is not None else text)


def test_without_the_kernel_omit_of_atoms_is_refused(monkeypatch):
    from takanawa import refine
    monkeypatch.setattr(native_rows, "LIB", None)
    model = build.build(omit_synth.with_omit(omit_synth.CONVERGED, "OMIT C1"))
    fo_sq = model.xray_structure.structure_factors(d_min=1.0, algorithm="direct").f_calc().intensities()
    fo_sq = fo_sq.customized_copy(sigmas=flex.sqrt(fo_sq.data() + 1))
    with pytest.raises(NotImplementedError, match="OMIT of atoms"):
        refine.Refinement(model, fo_sq)
