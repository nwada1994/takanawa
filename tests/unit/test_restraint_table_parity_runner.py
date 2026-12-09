"""Parity checks must reject missing or shadowed source trees."""
from pathlib import Path
import subprocess
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from restraint_table_parity_runner import run


def test_missing_source_is_an_error(tmp_path):
    with pytest.raises(FileNotFoundError, match='source tree missing'):
        run(tmp_path / 'missing', tmp_path)


def test_shadowed_package_is_an_error(tmp_path, monkeypatch, capfd):
    src = tmp_path / 'src'
    for root in (src, tmp_path):
        package = root / 'takanawa'
        package.mkdir(parents=True)
        (package / '__init__.py').write_text('')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(subprocess.CalledProcessError):
        run(src, tmp_path)
    assert 'Imported takanawa from' in capfd.readouterr().err
