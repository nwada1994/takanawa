"""Saved observations must never silently become new SHELXL experiments."""
import hashlib
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_bond_table as probe


REFINED_INS = ('TITL t\nCELL .71073 10 10 10 90 90 90\nLATT -1\nSFAC C\nUNIT 3\nFVAR 1\n'
               'C1 1 .2 .3 .3 11 .03 .04 .05 .001 .002 .003\n'
               'C2 1 .34 .3 .3 11 .03 .04 .05 .001 .002 .003\n'
               'C3 1 .48 .3 .3 11 .03 .04 .05 .001 .002 .003\nHKLF 4\nEND\n')
RES_NO_C3 = '\n'.join(line for line in REFINED_INS.splitlines() if not line.startswith('C3'))+'\n'

@pytest.mark.parametrize('damage', ['none', 'input', 'output', 'missing', 'returncode'])
def test_reuse_only_requires_matching_inputs_outputs_and_success(tmp_path, monkeypatch, damage):
    directory = tmp_path/'saved'
    directory.mkdir()
    contents = {'t.ins': REFINED_INS, 't.hkl': 'hkl', 't.lst': 'listing',
                't.res': REFINED_INS, 'stdout.txt': 'stdout'}
    # Bytes, so that the hashes match on Windows too (text mode writes \r\n).
    for name, value in contents.items():
        (directory/name).write_bytes(value.encode())
    saved = dict(returncode=0, hashes={name: hashlib.sha256(value.encode()).hexdigest()
                                     for name, value in contents.items()})
    if damage == 'returncode':
        saved['returncode'] = 1
    (directory/'complete.json').write_text(json.dumps(saved))
    if damage == 'output':
        (directory/'t.lst').write_text('changed output')
    if damage == 'missing':
        (directory/'t.res').unlink()
    before = {p.name: p.read_bytes() for p in directory.iterdir()}

    def forbidden(*args, **kwargs):
        pytest.fail('reuse-only must not launch SHELXL')

    monkeypatch.setattr(probe.shelxl, 'run', forbidden)
    monkeypatch.setattr(probe.shelxl, 'read_listing', lambda text:
                        SimpleNamespace(goof=1, errors=[], n_restraints=0))
    monkeypatch.setattr(probe, 'compare_graph', lambda *args: dict(missing=[], extra=[]))
    if damage == 'none':
        assert probe.run_case(tmp_path, 'saved', REFINED_INS, 'hkl', reuse_only=True)['outcome'] == 'refinement'
    else:
        with pytest.raises(RuntimeError, match='reuse-only forbids'):
            probe.run_case(tmp_path, 'saved', REFINED_INS+' ' if damage == 'input' else REFINED_INS,
                           'hkl', reuse_only=True)
        assert {p.name: p.read_bytes() for p in directory.iterdir()} == before


def test_independent_path_comparison_detects_a_missing_13_or_14_pair():
    # A four-node chain with one translated edge and no short end contact.
    atoms = [SimpleNamespace(part=0) for _ in range(4)]
    ins = SimpleNamespace(atoms=atoms, records=[])
    adjacency = [[(1, 'x+1,y,z')], [(0, 'x-1,y,z'), (2, 'x,y,z')],
                 [(1, 'x,y,z'), (3, 'x,y,z')], [(2, 'x,y,z')]]
    p12, p13, p14 = probe.listing_paths(ins, [(.1*i, 0, 0) for i in range(4)], adjacency)
    assert len(p12) == 3
    assert p13 == {(0, 2, 'x+1,y,z'), (1, 3, 'x,y,z')}
    assert p14 == {(0, 3, 'x+1,y,z')}
    row = dict(case='chain', outcome='refinement', graph=dict(
        missing=[], extra=[], adp_match=True, paths_match=False,
        terminal_native=[0, 3], terminal_shelxl=[0, 3]))
    assert not probe.verify(row)



@pytest.mark.parametrize('res,message', [(REFINED_INS, None), ('', 'is empty'),
                                         (RES_NO_C3, 'atom names differ')])
def test_completed_refinement_needs_a_matching_res(tmp_path, monkeypatch, res, message):
    directory = tmp_path/'saved'
    directory.mkdir()
    contents = {'t.ins': REFINED_INS, 't.hkl': 'hkl', 't.lst': 'listing',
                't.res': res, 'stdout.txt': 'stdout'}
    for name, value in contents.items():
        (directory/name).write_bytes(value.encode('latin-1'))
    saved = dict(returncode=0, hashes={name: hashlib.sha256(value.encode('latin-1')).hexdigest()
                                     for name, value in contents.items()})
    (directory/'complete.json').write_text(json.dumps(saved))
    monkeypatch.setattr(probe.shelxl, 'read_listing', lambda text:
                        SimpleNamespace(goof=1, errors=[], n_restraints=0))
    monkeypatch.setattr(probe, 'compare_graph', lambda *args: dict(missing=[], extra=[]))
    if message is None:
        assert probe.run_case(tmp_path, 'saved', REFINED_INS, 'hkl', reuse_only=True)['outcome'] == 'refinement'
    else:
        with pytest.raises(RuntimeError, match=message):
            probe.run_case(tmp_path, 'saved', REFINED_INS, 'hkl', reuse_only=True)
