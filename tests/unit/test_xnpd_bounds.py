"""Input validation and explicit displacement bounds for XNPD."""
import pytest
from cctbx import uctbx, xray
from takanawa import adp
from takanawa.shelx import insfile, policy, restraints

@pytest.mark.parametrize('text,expected', [('XNPD', .001), ('XNPD 0', 0), ('XNPD -.01', -.01), ('XNPD .002', .002)])
def test_xnpd_parameters(text, expected):
    ins = insfile.read('TITL test\nCELL .71073 10 10 10 90 90 90\nLATT -1\nSFAC C\nUNIT 1\n' + text + '\nHKLF 4\nEND\n')
    instruction = restraints.read_instructions(ins)[0]
    assert instruction.parameters == (expected,)
    assert not [x for x in policy.check(ins).errors if 'XNPD' in x]

@pytest.mark.parametrize('text', ['XNPD C1', 'XNPD .001 .002', 'XNPD_1 .002'])
def test_xnpd_unverified_forms_are_rejected(text):
    ins = insfile.read('TITL test\nCELL .71073 10 10 10 90 90 90\nLATT -1\nSFAC C\nUNIT 1\n' + text + '\nHKLF 4\nEND\n')
    assert policy.check(ins).errors

@pytest.mark.parametrize('floor', [-.01, 0., .001, .05])
def test_isotropic_floor(floor):
    atom = xray.scatterer(label='C', u=-.1)
    adp.limit(atom, uctbx.unit_cell((10, 10, 10, 90, 90, 90)), calc=-.1, floor=floor)
    assert atom.u_iso == pytest.approx(floor)
