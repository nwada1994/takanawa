"""Relative residues (`_+`, `_-`) on a made-up chain of residues.  What shelxl does is in docs/findings/macromolecules.md and is
compared with it in tests/shelxl/test_relative_residues.py; SHELXL is not needed here."""
import sys
from pathlib import Path

import pytest

from takanawa.shelx import build, insfile, restraints

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
import peptide_synth


def pairs(instructions, **atoms):
    ins = insfile.read(peptide_synth.text(instructions, **atoms))
    return [['%s_%d' % (ins.atoms[ref.index].name, ins.atoms[ref.index].residue_number) for ref in pair]
            for item in restraints.resolve_instructions(ins) for pair in item.pairs]


def test_the_residue_before_and_after_by_number():
    assert pairs(['DFIX_ALA 1.3 C_- N']) == [['C_12', 'N_13'], ['C_13', 'N_14']]
    assert pairs(['DFIX_GLY 1.3 C N_+']) == [['C_12', 'N_13']]


def test_a_residue_numbered_below_10_is_not_found_by_a_relative_name():
    # as shelxl does without a chain ID: C_7 to C_9 are not found, C_10 is
    assert pairs(['DFIX_* 1.3 C_- N'], numbers=(8, 9, 10, 11)) == [['C_10', 'N_11']]
    ins = insfile.read(peptide_synth.text(['DFIX_* 1.3 C_- N'], numbers=(8, 9, 10, 11)))
    assert [numbers for _, numbers in restraints.skipped_relative(ins)] == [(8, 9)]


def test_the_residues_of_a_class_are_taken_in_the_order_of_the_file():
    assert pairs(['DFIX_ALA 1.3 N CA'], numbers=(12, 11, 14, 13), classes=('ALA',) * 4) == [
        ['N_%d' % n, 'CA_%d' % n] for n in (12, 11, 14, 13)]


@pytest.mark.parametrize('line', ['DFIX 1.3 C_- N', 'FLAT_11 C_- N CA C', 'SAME_ALA C_- N'])
def test_a_relative_name_needs_a_class_or_star(line):
    ins = insfile.read(peptide_synth.text([line]))
    with pytest.raises(insfile.ShelxError, match='INCORRECT USE OF'):
        restraints.resolve_instructions(ins)


def test_chiral_volumes_and_planes_over_residues():
    model = build.build(peptide_synth.text(['CHIV_* 0 C', 'FLAT_* O_- CA_- N C_- CA']))
    names = lambda refs: ['%s_%d' % (model.ins.atoms[r.index].name, model.ins.atoms[r.index].residue_number) for r in refs]
    # the neighbours by name, whatever their residues
    assert [names(v.atoms) for v in model.chiv_restraints][:3] == [
        ['C_11', 'CA_11', 'N_12', 'O_11'], ['C_12', 'CA_12', 'N_13', 'O_12'], ['C_13', 'CA_13', 'N_14', 'O_13']]
    assert names(model.flat_restraints[0].atoms) == ['O_11', 'CA_11', 'N_12', 'C_11', 'CA_12']


def test_simu_with_an_isotropic_atom_on_a_centre_of_inversion():
    model = build.build(peptide_synth.text(['SIMU .04 .08 3'], water=True))
    assert any(model.ins.atoms[ref.index].residue_number == 15 for item in model.similar_adp_restraints for ref in item.atoms)


def test_a_chain_id_is_refused():
    with pytest.raises(insfile.ShelxError, match='chain IDs of RESI'):
        insfile.read(peptide_synth.text([]).replace('RESI 11 ALA', 'RESI A:11 ALA'))
