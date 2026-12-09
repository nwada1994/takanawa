"""Independent printed SHELXL graphs and ADP pair/terminal-sigma observations."""
from pathlib import Path
import os
import sys

import pytest

from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_bond_table as probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.fixture(autouse=True)
def graph_only_model(monkeypatch):
    # This suite measures the connectivity table independently of the DELU
    # product path, including cells and disorder forms DELU currently rejects.
    original = probe.build.build
    def build_without_delu(text, *args, **kwargs):
        return original(shelxl.edited(text, drop={'DELU'}), *args, **kwargs)
    monkeypatch.setattr(probe.build, 'build', build_without_delu)


@pytest.fixture(scope='module')
def inputs():
    return probe.cases(), probe.survey.probe.hkl_text(probe.survey.micro(), d_min=1., seed=14)


def observation_directory(tmp_path, group):
    # Explicit opt-in for resuming a bounded investigation. CI still runs fresh
    # observations. A stale cache fails instead of silently starting SHELXL.
    cache = os.environ.get('TAKANAWA_BOND_TABLE_CACHE')
    return Path(cache)/group if cache else tmp_path


def observation(tmp_path, group, name, text, hkl):
    return probe.run_case(observation_directory(tmp_path, group), name, text, hkl,
                          reuse_only=bool(os.environ.get('TAKANAWA_BOND_TABLE_CACHE')))


@pytest.mark.parametrize('case', list(probe.cases()))
def test_printed_connectivity_and_adp_pairs_match(case, inputs, tmp_path):
    cases, hkl = inputs
    if case.startswith('riding_'):
        hkl = probe.survey.probe.hkl_text(probe.survey.probe.ins_text(0))
    row = observation(tmp_path, 'synthetic', case, cases[case], hkl)
    assert probe.verify(row), row
    if case.startswith('path14'):
        key = (0, 3, 'x,y,z')
        assert (key in row['graph']['pairs14_keys']) == (case != 'path14_broken')
        assert (('C1', 'C4') in row['bump_pairs']) == (case == 'path14_broken')
    if case.startswith('i4_'):
        ins = probe.insfile.read((observation_directory(tmp_path, 'synthetic')/case/'t.res').read_text())
        atom, = [a for a in ins.atoms if a.name.upper() == 'H0']
        x, y, z = [c.value(ins.fvar) for c in atom.site]
        assert x == pytest.approx(.37808, abs=1e-6)
        assert y == pytest.approx(.37808 if case == 'i4_positive' else .4, abs=1e-6)
        assert z == pytest.approx(.4 if case == 'i4_positive' else .37808, abs=1e-6)


@pytest.mark.parametrize('name', ['1569231', '1569852', '2022795', '2023082'])
@pytest.mark.parametrize('global_adp', [False, True])
def test_holdout_cod_full_graph_and_adp_counts(name, global_adp, tmp_path):
    dep = probe.cifref.read_deposit(ROOT/'tests/data/cod/extra'/(name+'.cif'))
    text = shelxl.with_disp(shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=0,
                                         add=['BOND', 'MORE 3']), dep.reference.dispersion)
    if global_adp:
        text = shelxl.edited(text, drop=set(probe.restraints.COMMANDS)|{'DEFS'},
                             add=['DELU', 'SIMU .004 .008 2'])
    row = observation(tmp_path, 'global-adp' if global_adp else 'deposited', name, text, dep.hkl_text)
    assert probe.verify(row), row


@pytest.mark.slow
@pytest.mark.parametrize('name', ['2333601', '2506278'])
@pytest.mark.parametrize('global_adp', [False, True])
def test_holdout_private_graph_and_adp_counts(name, global_adp, tmp_path):
    path = ROOT/'tests/data'/(name+'.cif')
    if not path.exists():
        pytest.skip('private deposited data not available')
    dep = probe.cifref.read_deposit(path)
    text = shelxl.with_disp(shelxl.edited(dep.res_text, drop={'ACTA'}, ls_cycles=0,
                                         add=['BOND', 'MORE 3']), dep.reference.dispersion)
    if global_adp:
        text = shelxl.edited(text, drop=set(probe.restraints.COMMANDS)|{'DEFS'},
                             add=['DELU', 'SIMU .004 .008 2'])
    assert probe.verify(observation(tmp_path, 'global-adp' if global_adp else 'deposited', name, text, dep.hkl_text))
