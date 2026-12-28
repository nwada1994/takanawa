"""FREE of the bond between a methyl group (AFIX 137) and its parent's neighbour: shelxl stops (TERMINATING BECAUSE OF BAD HFIX OR AFIX
INSTRUCTIONS), and takanawa stops with the same words (tests/shelxl/test_controls_riding.py compares them)."""
import importlib.util
import io
import sys
from pathlib import Path

from takanawa import job

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
from residue_synth import disordered_guests

spec = importlib.util.spec_from_file_location('shelxl_probe', Path(__file__).resolve().parents[1] / 'shelxl' / 'probe.py')
shelxl_probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shelxl_probe)


def stops(tmp_path, restraint):
    text = disordered_guests('two_residues', shake=0.04, latt=1, rigid=66, methyl=True).text([restraint])
    (tmp_path / 't.ins').write_text(text, encoding='latin-1')
    hkl = shelxl_probe.hkl_text(disordered_guests('two_residues', shake=0.0, latt=1, rigid=66, methyl=True).text(), d_min=1.2, seed=11)
    (tmp_path / 't.hkl').write_text(hkl, encoding='latin-1')
    job.run(str(tmp_path / 't'), threads=1, stream=io.StringIO())
    lst = (tmp_path / 't.lst').read_text(encoding='latin-1')
    return [line.strip() for line in lst.splitlines() if line.strip().startswith('**') and 'Warning' not in line]


def test_free_of_the_bond_of_the_methyl_group_stops_by_name(tmp_path):
    errors = stops(tmp_path, 'FREE C7_1 C1_1')
    assert errors == ['** BAD AFIX 137  CONNECTIVITY OR PART NUMBERS: C7_1^a BONDS TO NO ATOMS',
                      '** TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS **']


def test_bind_of_two_methyl_groups_does_not_stop(tmp_path):
    assert stops(tmp_path, 'BIND C7_1 C7_2') == []
