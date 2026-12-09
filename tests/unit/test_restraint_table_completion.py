"""Comparison must reject incomplete and failed calculations."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from restraint_table_completion import completed


def test_completion_rejects_error_after_table(tmp_path):
    for ext in ('res', 'fcf'):
        (tmp_path / f't.{ext}').write_text('data\n')
    lst = tmp_path / 't.lst'
    table = ' Summary of restraints applied in cycle 1\n Number 1\n\n\n'
    finished = ' +  t finished at 12:00:00   Total elapsed time: 1 secs  +\n'
    lst.write_text(table + finished)
    assert completed(tmp_path, takanawa=True).startswith(table)
    lst.write_text(table + ' ** RuntimeError: failure after table **\n' + finished)
    with pytest.raises(ValueError, match='error in listing'):
        completed(tmp_path, takanawa=True)
    lst.write_text(table + ' ** RuntimeError: failure after table **\n')
    with pytest.raises(ValueError, match='completion marker'):
        completed(tmp_path, takanawa=True)
    lst.write_text(table + finished)
    (tmp_path / 't.res').write_text('')
    with pytest.raises(ValueError, match='missing or empty'):
        completed(tmp_path, takanawa=True)
