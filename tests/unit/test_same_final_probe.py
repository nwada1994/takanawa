"""Count only converged comparison cases when setting the probe exit status."""
import probe_same_final as probe
from takanawa.dev import compare


def test_counted_comparisons_control_exit_status():
    assert not probe.counted_pass([])
    assert not probe.counted_pass([{'counted': False, 'passed': True}])
    assert probe.counted_pass([{'counted': True, 'passed': True},
                               {'counted': False, 'passed': False}])
    assert not probe.counted_pass([{'counted': True, 'passed': False}])


def test_probe_restores_comparison_function(monkeypatch):
    original = compare._parameters
    monkeypatch.setattr(probe, 'run_cases', lambda: True)
    assert probe.run()
    assert compare._parameters is original
