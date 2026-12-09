"""The CHIV comparison must not report success with missing inputs."""
import importlib.util
from pathlib import Path
import sys

import pytest


@pytest.fixture
def probe(monkeypatch, tmp_path):
    scripts = Path(__file__).resolve().parents[2] / 'scripts/dev'
    monkeypatch.syspath_prepend(str(scripts))
    spec = importlib.util.spec_from_file_location('chiv_final_probe', scripts / 'probe_chiv_final.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, 'OUT', tmp_path)
    return module


def test_missing_required_cif_fails(probe, monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match='Expected one CIF for 1569231, found 0'):
        list(probe.inputs(100, 'heldout'))


def test_duplicate_cif_fails(probe, monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    for directory in ('a', 'b'):
        path = tmp_path / 'tests/data/cod' / directory
        path.mkdir(parents=True)
        (path / '1569231.cif').touch()
    with pytest.raises(ValueError, match='found 2'):
        list(probe.inputs(100, 'heldout'))


@pytest.mark.parametrize('selection', [[], ['unknown']])
def test_no_comparison_removes_old_results(probe, monkeypatch, tmp_path, selection):
    result = tmp_path / 'results-heldout.json'
    result.write_text('stale')
    monkeypatch.setattr(sys, 'argv', ['probe', '--suite', 'heldout', '--cases', *selection])
    monkeypatch.setattr(probe, 'inputs', lambda *args: iter(()))
    with pytest.raises(SystemExit) as error:
        probe.main()
    assert error.value.code != 0
    assert not result.exists()
