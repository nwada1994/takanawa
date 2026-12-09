"""The temporary iotbx engine must preserve resolved atom identities."""
import pytest

from takanawa.shelx import build, insfile, restraints
from test_restraint_resolution import HEADER, ATOMS, indices, resolved


def model(command, atoms=ATOMS):
    return build.build(HEADER+command+'\n'+atoms+'HKLF 4\nEND\n')


def mismatch(result):
    return [s for s in result.unsupported if 'iotbx restraint resolution mismatch' in s]


@pytest.mark.parametrize('command', ['DFIX 2 $C C1', 'DANG 2 $C C1', 'SADI $C C1',
                                    'DFIX 2 C1 > C4', 'DANG 2 C1 > C4', 'SADI C1 > C4'])
def test_invalid_distance_selectors_are_refused(command):
    with pytest.raises(insfile.ShelxError, match='NOT ALLOWED HERE'):
        model(command)


def test_explicit_residue_zero_survives_unqualified_adapter():
    atoms = ATOMS+'RESI 3 DOD\nC7 1 .1 .3 .3 11 .03\n'
    text = HEADER+atoms+'DFIX 2 C7_3 C1_0\nHKLF 4\nEND\n'
    result = build.build(text)
    assert not mismatch(result)
    assert tuple(ref.index for ref in result.distance_restraints[0].atoms) == (7, 0)
    assert not result.restraints_manager.bond_proxies


@pytest.mark.parametrize('same_operation', [True, False])
def test_eqiv_redefinition_is_refused(same_operation):
    second = '-x,-y,-z' if same_operation else '1-x,-y,-z'
    with pytest.raises(insfile.ShelxError, match='EQIV .CODE ALREADY DEFINED'):
        model('EQIV $1 -x,-y,-z\nDFIX 2 C1 C2_$1\nEQIV $1 '+second+'\nDFIX 2 C3 C4_$1')


@pytest.mark.parametrize('command', ['DFIX 2 C1 C2', 'DANG 2 C1 C2',
    'SADI C1 C2 C3 C4', 'EQIV $1 1-x,-y,-z\nDFIX 2 C1 C2_$1',
    'EQIV $1 x+1,y,z\nDFIX 2 C1_$1 C2',
    'EQIV $1 x+1,y,z\nEQIV $2 -x,-y,-z\nDFIX 2 C1_$1 C2_$2',
    'EQIV $1 1-x,-y,-z\nSADI C1 C2_$1 C3 C4'])
def test_correct_distance_and_symmetry_proxies_pass(command):
    assert not mismatch(model(command))


ANISO = ('C1 1 .10 .20 .30 11 .03 .04 .05 .001 .002 .003\n'
         'C2 1 .24 .20 .30 11 .04 .05 .06 .001 .002 .003\n'
         'RESI 2 LIG\nC3 1 .40 .20 .30 11 .03 .04 .05 .001 .002 .003\n'
         'C4 1 .54 .20 .30 11 .04 .05 .06 .001 .002 .003\n'
         'H1 2 .56 .20 .30 11 .04 .05 .06 .001 .002 .003\n')


@pytest.mark.parametrize('keyword', ['SIMU', 'DELU', 'RIGU'])
def test_isolated_selected_atom_is_not_required_in_adp_pairs(keyword):
    result = model(keyword+' C1', ANISO)
    assert not mismatch(result)


def test_empty_residue_adp_does_not_become_whole_structure():
    result = model('ISOR_9', ANISO)
    assert not mismatch(result)
    assert result.restraints_manager.isotropic_adp_proxies is None


@pytest.mark.parametrize('keyword', ['DFIX', 'DANG'])
@pytest.mark.parametrize('suffix', ['', '_LIG'])
@pytest.mark.parametrize('args', ['1.6 .0001 C1 C2', 'C1 1.6 .0001 C2',
                                  'C1 C2 1.6 .0001'])
def test_numbers_anywhere_preserve_distance_target_sigma_and_class(keyword, suffix, args):
    atoms = ('RESI 3 LIG\n' if suffix else '')+ATOMS
    result = model(keyword+suffix+' '+args, atoms)
    assert not result.unsupported
    native, = result.distance_restraints
    assert tuple(ref.index for ref in native.atoms) == (0, 2)
    assert native.target.coefficient == 1.6
    assert native.sigma == .0001
    assert not result.restraints_manager.bond_proxies


@pytest.mark.parametrize('args', ['C1 1.6 C2 +.0001', '1.6 +.0001 C1 C2',
                                  'C1 C2 1.6 +.0001', '+1.6 C1 +.0001 C2'])
def test_signed_numbers_are_numbers_at_any_position(args):
    """Target then sigma, in source order; the adapter passes numbers, not words."""
    result = model('DFIX '+args, ATOMS)
    assert not result.unsupported
    native, = result.distance_restraints
    assert tuple(ref.index for ref in native.atoms) == (0, 2)
    assert native.target.coefficient == pytest.approx(1.6)
    assert native.sigma == pytest.approx(1e-4)
