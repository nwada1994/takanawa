"""Importing a probe must not change the comparison (compare._parameters), whatever the order."""
import ast
import importlib
import sys
from pathlib import Path

import pytest

from takanawa.dev import compare

SCRIPTS = Path(__file__).resolve().parents[2] / 'scripts/dev'

# probes whose import runs nothing but definitions (the others run experiments at import)
IMPORTABLE = ['probe_sadi_final', 'probe_sump_checks', 'probe_same_final', 'probe_chiv_final',
              'probe_rigu_components_heldout']


def module_level_writes(tree):
    """Line numbers of the assignments to some `._parameters` that run at import (outside a def)."""
    found = []

    def visit(node):
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Lambda)):
                continue
            if isinstance(child, (ast.Assign, ast.AugAssign)):
                targets = child.targets if isinstance(child, ast.Assign) else [child.target]
                if any(isinstance(t, ast.Attribute) and t.attr == '_parameters' for t in targets):
                    found.append(child.lineno)
            visit(child)

    visit(tree)
    return found


@pytest.mark.parametrize('name', IMPORTABLE)
def test_importing_a_probe_keeps_the_comparison(name, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    monkeypatch.delitem(sys.modules, name, raising=False)
    original = compare._parameters
    importlib.import_module(name)
    assert compare._parameters is original


def test_no_probe_sets_the_comparison_at_import():
    for path in sorted(SCRIPTS.glob('probe_*.py')):
        tree = ast.parse(path.read_text(encoding='utf-8'))
        assert module_level_writes(tree) == [], path.name


def test_using_parameters_restores_the_comparison_after_an_error():
    original = compare._parameters

    def replacement(*args):
        raise AssertionError('not called in this test')

    with pytest.raises(RuntimeError, match='inside'):
        with compare.using_parameters(replacement):
            assert compare._parameters is replacement
            raise RuntimeError('inside')
    assert compare._parameters is original
