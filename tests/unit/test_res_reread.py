"""A .res that takanawa writes is read again as an .ins: the forms of the sponge refinements (residues, PART, AFIX 66 and 65, 69, 56, 59,
EADP, restraints) come back with the same atoms, parameters and R values at L.S. 0."""
import importlib.util
import io
import re
import sys
from pathlib import Path

import pytest
from takanawa import job

SHELXL = Path(__file__).resolve().parents[1] / 'shelxl'
sys.path.insert(0, str(SHELXL))
from residue_synth import disordered_guests

spec = importlib.util.spec_from_file_location('shelxl_probe', SHELXL / 'probe.py')
shelxl_probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shelxl_probe)

ADP = ['SIMU_TOL', 'RIGU_TOL', 'DELU_TOL', 'ISOR_TOL']
CASES = {
    'ring_66_two_residues_eadp': ('two_residues', dict(rigid=66, methyl=True), ['EADP_TOL C2 C3 C4 C5 C6', *ADP]),
    'ring_69_with_d_eadp': ('two_residues', dict(rigid=69, ring_line='1.41'), ['EADP_TOL C2 C3 C4 C5 C6', 'SAME_TOL .02 C1 > C6']),
    'ring_69_without_d': ('two_residues', dict(rigid=69), ['EADP_TOL C2 C3 C4 C5 C6']),
    'cyclopentadienyl_56': ('two_residues', dict(rigid=56, five=True), ['EADP_TOL C2 C3 C4 C5', *ADP]),
    'cyclopentadienyl_59': ('two_residues', dict(rigid=59, five=True), ['EADP_TOL C2 C3 C4 C5']),
    'negative_parts': ('numbered_negative', dict(rigid=66, methyl=True), ['SAME_TOL .02 C1 > C7', 'EADP C7_1 C7_2', *ADP]),
    'one_residue_two_parts': ('one_residue', dict(rigid=66), ['SIMU_TOL', 'DELU_TOL', 'FLAT_TOL C1 C2 C3 C4 C5 C6', 'EADP C2_1^a C2_1^b']),
    'two_parts_without_residues': ('no_residues', dict(rigid=66), ['SIMU', 'DELU', 'EADP C2^a C2^b']),
    'plain_atoms': ('two_residues', dict(afix=True), ['SAME_TOL .02 C1 > C7', 'EADP_TOL C2 C3 C4 C5 C6', *ADP]),
}


def run(directory, text, hkl):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 't.ins').write_text(text, encoding='latin-1')
    (directory / 't.hkl').write_text(hkl, encoding='latin-1')
    assert job.run(str(directory / 't'), threads=1, stream=io.StringIO()) == 0
    lst = (directory / 't.lst').read_text(encoding='latin-1')
    errors = [line.strip() for line in lst.splitlines() if line.strip().startswith('**') and 'Warning' not in line]
    assert not errors, errors
    return lst, (directory / 't.res').read_text(encoding='latin-1')


def atom_lines(res):
    """The carbon and hydrogen atoms of a .res with their continuation lines joined."""
    text = res.split('HKLF')[0].replace('=\n', ' ')
    return [line for line in text.splitlines() if re.match(r'^[CH]\d', line)]


def statistics(lst):
    wr2 = re.findall(r'wR2 = (\S+), GooF = S = (\S+), Restrained GooF = (\S+) for all data', lst)[-1]
    restraints = re.findall(r'Restrained GooF =\s+\S+ for\s+(\d+) restraints', lst)[-1]
    parameters = re.findall(r'wR2 =\s*\S+ before cycle\s+\d+ for\s+\d+ data and\s+(\d+) /\s*(\d+) parameters', lst)[-1]
    return wr2, restraints, parameters


@pytest.mark.parametrize('name', sorted(CASES))
def test_the_res_is_read_again(name, tmp_path):
    layout, keywords, restraints = CASES[name]
    truth = disordered_guests(layout, shake=0.0, latt=1, **keywords).text()
    hkl = shelxl_probe.hkl_text(truth, d_min=0.9, seed=11)
    text = disordered_guests(layout, shake=0.04, cycles=4, latt=1, **keywords).text(restraints)
    first, res = run(tmp_path / 'first', text, hkl)
    again = re.sub(r'^L\.S\.\s+\d+', 'L.S. 0', res, flags=re.M)
    second, res2 = run(tmp_path / 'second', again, hkl)
    assert statistics(second)[0] == statistics(first)[0]
    assert statistics(second)[1] == statistics(first)[1]
    assert statistics(second)[2][0] == statistics(first)[2][0]
    # and the atom lines come back as they were written (a ring is fitted again to coordinates that were rounded: 3e-6 of a cell edge)
    before, after = (atom_lines(r) for r in (res, res2))
    assert len(before) == len(after)
    for x, y in zip(before, after):
        assert x.split()[:2] == y.split()[:2]
        assert all(abs(float(p) - float(q)) <= 3e-6 + 1e-9 for p, q in zip(x.split()[2:5], y.split()[2:5]))
        assert all(abs(float(p) - float(q)) <= 2e-5 for p, q in zip(x.split()[5:], y.split()[5:]) if p != '=')
