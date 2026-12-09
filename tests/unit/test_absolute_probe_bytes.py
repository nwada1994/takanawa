"""The development comparison must not hide meaningful output changes."""
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location('absolute_bytes', Path(__file__).resolve().parents[2] / 'scripts/dev/probe_absolute_bytes.py')
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def test_normalizes_only_memory_figures():
    a = b' Total number of l.s. parameters =    29  Maximum vector length =    0   Memory required =      0 /  12345 /        0\n'
    b = a.replace(b'12345', b'56789')
    assert probe.normalize(a, 'lst') == probe.normalize(b, 'lst')
    assert probe.normalize(a, 'lst') != probe.normalize(b.replace(b'29', b'99'), 'lst')


def test_friedel_exclusion_is_restricted_to_listing_statistics_line():
    line = b' R(int) = 0.0000     R(sigma) = 0.0381      Friedel opposites not merged\n'
    assert probe.normalize(line, 'lst') == ''
    assert probe.normalize(line, 'stdout') != ''
    assert probe.normalize(b' Other Friedel opposites not merged\n', 'lst') != ''


def test_normalizes_data_reduction_memory_only():
    a = b' Maximum memory for data reduction =    85712 /        0\n'
    b = b' Maximum memory for data reduction =    91234 /        0\n'
    assert probe.normalize(a, 'lst') == probe.normalize(b, 'lst')
