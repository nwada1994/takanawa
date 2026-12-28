"""Guard the verified inversion twin forms and reject other twin modes."""
import pytest
from pathlib import Path
import sys
from takanawa.shelx import insfile, policy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import probe_twin_three
import probe_twin_negative
import probe_twin_general_refine

BASE = '''TITL twin
CELL 0.71073 6 8 10 90 90 90
ZERR 1 0 0 0 0 0 0
LATT -1
SYMM X+1/2,-Y+1/2,-Z
SYMM -X,Y+1/2,-Z+1/2
SFAC C H
UNIT 4 4
L.S. 10
{instructions}
FVAR 1
C1 1 .1 .2 .3 11 .04
HKLF 4
END
'''


def errors(instructions, **replacements):
    text = BASE.format(instructions=instructions)
    for old, new in replacements.items():
        text = text.replace(old, new)
    return policy.check(insfile.read(text)).errors


@pytest.mark.parametrize('variant', ['plain', 'fixed', 'sump'])
def test_adjustment_checked_general_shapes_are_accepted(variant):
    for maker in (probe_twin_three.make_input, probe_twin_general_refine.make_input):
        ins, _ = maker(variant)
        assert policy.check(insfile.read(ins)).errors == []
    ins, _ = probe_twin_negative.make_input()
    assert policy.check(insfile.read(ins)).errors == []


def test_swat_is_accepted_with_a_twin():
    for maker in (probe_twin_three.make_input, probe_twin_general_refine.make_input):
        ins, _ = maker('plain')
        assert policy.check(insfile.read(ins.replace('TWIN ', 'SWAT\nTWIN '))).errors == []


@pytest.mark.parametrize('old,new', [
    ('BASF 0.15 0.2', 'BASF 0.15'),                    # one value too few
    ('BASF 0.15 0.2', 'BASF 1.4 0.4'),                 # the sum is above the range that was compared
    ('BASF 0.15 0.2', 'BASF -0.3 0.2'),                # a value below it
    ('TWIN ', 'XNPD\nTWIN '),
])
def test_unverified_general_twin_forms_are_refused(old, new):
    ins, _ = probe_twin_three.make_input()
    assert policy.check(insfile.read(ins.replace(old, new))).errors


@pytest.mark.parametrize('old,new', [
    ('6.308 6.308 6.466', '6.308 6.4 6.466'),         # the law does not keep the metric of the lattice (the form factors are the
                                                        # measured index's, as shelxl has them)
    ('BASF 0.15 0.2', 'BASF 0.8 0.8'),                 # the sum is above 1
    ('BASF 0.15 0.2', 'BASF -0.1 0.2'),
    ('BASF 0.15 0.2', 'BASF 1.2 0.2'),
    ('TWIN ', 'DFIX 1.6 0.02 S1 O2\nTWIN '),         # restraints: whatever their strength
    ('TWIN ', 'FLAT 0.1 S1 O2 O3 C4\nSIMU C1\nEADP S1 O2\nTWIN '),
    ('BASF 0.15 0.2\n', ''),                          # three fixed fractions
])
def test_general_twin_forms_that_were_refused_are_accepted_now(old, new):
    ins, _ = probe_twin_three.make_input()
    assert not any('TWIN' in e for e in policy.check(insfile.read(ins.replace(old, new))).errors), policy.check(insfile.read(ins.replace(old, new))).errors


def test_four_component_twin_with_sump_is_accepted_like_the_others():
    ins, _ = probe_twin_negative.make_input()
    ins = ins.replace('TWIN ', 'SUMP 0.2 0.05 1 2 1 3 1 4\nTWIN ')
    assert not any('SUMP' in error for error in policy.check(insfile.read(ins)).errors)


@pytest.mark.parametrize('twin, found', [
    ('TWIN 0 1 0 1 0 0 0 0 -1 1', 'PARAMETER OUT OF RANGE'),     # shelxl: n of 2 or more
    ('TWIN 0 1 0 1 0 0 0 0 -1 0', 'PARAMETER OUT OF RANGE'),
    ('TWIN 0 1 0 1 0 0 0 0 -1 -2', 'PARAMETER OUT OF RANGE'),    # a negative n is even and 4 or less
    ('TWIN 0 1 0 1 0 0 0 0 -1 -3', 'PARAMETER OUT OF RANGE'),
    ('TWIN 0 1 0 1 0 0 0 0 -1 -5', 'PARAMETER OUT OF RANGE'),
    ('TWIN 2 0 0 0 1 0 0 0 1', 'PARAMETER OUT OF RANGE'),         # the nearest integer to |det| is 1
    ('TWIN 1 0 0 0 1 0 0 0 0', 'PARAMETER OUT OF RANGE'),
    ('TWIN 0.49 0 0 0 1 0 0 0 1', 'PARAMETER OUT OF RANGE'),
    ('TWIN 1.5 0 0 0 1 0 0 0 1', 'PARAMETER OUT OF RANGE'),
    ('TWIN 0 1 0 1 0 0 0 0 -1 2.5', 'whole number'),              # shelxl reads 2.5 as 2
    ('TWIN 0 1 0 1 0 0 0 0', 'nine numbers'),
    ('TWIN 0.5 0 0 0 1 0 0 0 1 3', 'not integers is verified for n = 2 and -4 only'),
])
def test_what_shelxl_stops_for_is_stopped_with_its_words(twin, found):
    ins, _ = probe_twin_negative.make_input()
    ins = ins.replace('TWIN 0 1 0 1 0 0 0 0 -1 -4\nBASF 0.15 0.15 0.15', twin + '\nBASF 0.15 0.15 0.15')
    assert any(found in e for e in policy.check(insfile.read(ins)).errors), policy.check(insfile.read(ins)).errors


@pytest.mark.parametrize('twin', ['TWIN 0.5 0 0 0 1 0 0 0 -1', 'TWIN 0.51 0 0 0 1 0 0 0 1', 'TWIN 1.49 0 0 0 1 0 0 0 1',
                                  'TWIN 0 0.5 0 1 0 0 0 0 1', 'TWIN -1 0 0 0 -1 0 0.5 0 1', 'TWIN 1 0 3 0 1 0 0 0 1',
                                  'TWIN 0.5 0 0 0 1 0 0 0 -1 -4'])
def test_matrices_that_shelxl_takes_are_taken(twin):
    ins, _ = probe_twin_general_refine.make_input()
    ins = ins.replace('TWIN 0 1 0 1 0 0 0 0 -1 2', twin)
    if ' -4' in twin:
        ins = ins.replace('BASF 0.2', 'BASF 0.3 0.1 0.1')
    assert not any('TWIN' in e for e in policy.check(insfile.read(ins)).errors), policy.check(insfile.read(ins)).errors


@pytest.mark.parametrize('instructions', ['TWIN', 'TWIN\nBASF 0.3',
                                           'TWIN -1 0 0 0 -1 0 0 0 -1 2',
                                           'SUMP 0.3 0.05 1 2\nTWIN\nBASF 0.2',
                                           'DFIX 1.4 0.02 C1 C1\nTWIN',
                                           'DANG 2 0.1 C1 C1\nSADI 0.1 C1 C1 C1 C1\nISOR 0.1 C1\nEADP C1 C1\nTWIN',
                                           'TWIN\nDAMP 5\nFLAT C1 C1 C1 C1\nSIMU C1\nDELU C1\nRIGU C1'])
def test_verified_twin_shapes_pass_policy(instructions):
    assert errors(instructions) == []


@pytest.mark.parametrize('instructions, message', [
    ('BASF 0.3', 'BASF without TWIN'),
    ('TWIN\nBASF 0.2 0.3', 'WRONG NUMBER OF BASF COEFFICIENTS FOR TWIN'),
    ('TWIN\nBASF', 'WRONG NUMBER OF BASF COEFFICIENTS FOR TWIN'),
    ('TWIN\nTWIN', 'only one instruction'),
    ('TWIN -1 0 0 0 -1 0 0 0 -1 -2', 'PARAMETER OUT OF RANGE'),
    ('TWIN\nEXTI 0.1', 'TWIN with EXTI'),
    ('TWIN\nSUMP 0.3 0.05 1 2', 'TWIN with this SUMP'),
])
def test_unsupported_twin_shapes_are_refused(instructions, message):
    assert any(message in e for e in errors(instructions))


@pytest.mark.parametrize("instructions", [
    "TWIN\nBASF 0.2\nSUMP 0.3 0.05 1 2",          # FVAR 2 is an occupancy variable here
    "TWIN\nBASF 0.2\nSUMP 1 0.01 1 2 1 3",
    "TWIN\nBASF 0.2\nSUMP 1.1 0.01 1 2 1 3 1 4",   # 4 is the BASF number after FVAR 1 to 3
    "TWIN\nSUMP 1 0.01 1 2 1 3",                    # BASF fixed: only the free variables are terms
    "TWIN\nBASF 0.2\nSUMP 1 0.01 2 2 -1 3",         # any coefficient on a free variable
])
def test_twin_sump_of_free_variables_passes_policy(instructions):
    """The inversion twin without EXTI takes the SUMP of the plain path, on free variables and with the BASF number (the number
    after the free variables) at coefficient 1 (docs/findings/sponge-combinations.md, A)."""
    assert not any("TWIN with" in e for e in errors(instructions, **{"FVAR 1\n": "FVAR 1 0.5 0.5\n"})), instructions


@pytest.mark.parametrize("instructions", [
    "TWIN\nBASF 0.2\nSUMP 1 0.01 2 4",             # BASF with the coefficient 2
    "TWIN\nBASF 0.2\nSUMP 1 0.01 1 2 0.5 4",
    "TWIN\nSUMP 1 0.01 1 2 1 4",                    # the BASF number without a BASF: not a variable
])
def test_twin_sump_with_the_basf_number_other_than_at_one_is_refused(instructions):
    assert any("TWIN with this SUMP" in e for e in errors(instructions, **{"FVAR 1\n": "FVAR 1 0.5 0.5\n"})), instructions


@pytest.mark.parametrize("code", ["13", "23", "33", "43", "93", "137", "147"])
def test_verified_riding_codes_pass_twin_guard(code):
    assert not any("TWIN with" in e for e in errors("TWIN\nHFIX %s C1\nAFIX %s\nAFIX 0" % (code, code)))


def test_twin_difference_map_passes_and_other_maps_are_refused():
    assert errors("TWIN\nFMAP 2\nPLAN 20") == []
    assert any("TWIN with this FMAP" in e for e in errors("TWIN\nFMAP 3"))


ATOM = 'C1 1 .1 .2 .3 11 .04'


@pytest.mark.parametrize('atom, message', [
    ('S1 1 .1 .2 .3 11 0.03 0.03 0.03 10.00000 0 0', 'TWIN with a partly fixed anisotropic U'),
    ('S1 1 .1 .2 .3 11 0.03 0.03 0.03 0.001 10.002 0.001', 'TWIN with a partly fixed anisotropic U'),
    ('C1 1 10.25 0.3 0.4 11 0.03', 'TWIN with partly fixed coordinates'),
    ('C1 1 0.25 10.3 0.4 11 0.03', 'TWIN with partly fixed coordinates'),
])
def test_twin_refuses_the_linear_transform_forms(atom, message):
    """Some of the U or some of the coordinates of an atom fixed (10.xxx), the others refined,
    take the linear-transform path of the least squares, where the BASF row of the .lst is
    not made (review of 28a).  Policy refuses the pair as it does for EXTI."""
    found = errors('TWIN\nBASF 0.2', **{ATOM: atom})
    assert any(message in e and atom.split()[0] in e for e in found), found
    # the same atom with all its coordinates and U refined is accepted
    free = 'S1 1 .1 .2 .3 11 0.03 0.03 0.03 0.001 0.001 0.001'
    assert not any('partly fixed' in e for e in errors('TWIN\nBASF 0.2', **{ATOM: free}))


@pytest.mark.parametrize('instructions', ['TWIN\nCGLS 5', 'TWIN\nBASF 0.3\nCGLS 5', 'TWIN\nBASF 0.3\nEXTI 0.01\nCGLS 5'])
def test_twin_takes_cgls(instructions):
    # (conjugate gradients, compared with SHELXL: docs/findings/cgls.md)
    assert errors(instructions) == []


@pytest.mark.parametrize('value', ['0', '0.0', '0.3', '1', '1.0'])
def test_basf_starting_values_inside_zero_to_one_pass(value):
    assert errors('TWIN\nBASF %s' % value) == []


@pytest.mark.parametrize('value', ['1.5', '-0.2', '10.3', '-10.3', '1.000001', '-0.000001'])
def test_basf_starting_values_outside_zero_to_one_are_refused(value):
    """A starting BASF outside 0 to 1 is for step 28b (the boundaries of BASF); a value that
    leaves the range during the refinement is not checked here."""
    found = errors('TWIN\nBASF %s' % value)
    assert any('BASF %s outside 0 to 1' % value in e and '28b' in e for e in found), found


@pytest.mark.parametrize('instructions, message', [
    ('TWIN\nBASF 0.2\nSUMP 0.3 0.05 -1 2', 'TWIN with this SUMP'),
    ('TWIN\nBASF 0.2\nSUMP 0.6 0.05 2 2', 'TWIN with this SUMP'),
    ('TWIN\nBASF 0.2\nSUMP 0.3 0.05 0.5 2', 'TWIN with this SUMP'),
])
def test_twin_refuses_combinations_that_were_not_compared(instructions, message):
    assert any(message in e for e in errors(instructions)), errors(instructions)


@pytest.mark.parametrize('instructions', [
    'TWIN\nAFIX 13\nAFIX 0',
    'TWIN\nHFIX 33 C1',
    'TWIN\nHFIX 13 C1\nAFIX 23\nAFIX 0',
    'TWIN\nHFIX 33 C1\nAFIX 147\nAFIX 0',
    'TWIN\nBASF 0.2\nSUMP 0.3 0.05 1 2',
    # (sponge combinations, A: the pairs that were refused for an inversion twin, the codes the plain path takes, and the
    # restraints and constraints that were not compared with a twin)
    'TWIN\nAFIX 13\nAFIX 0\nAFIX 33\nAFIX 0',
    'TWIN\nAFIX 13\nAFIX 0\nAFIX 147\nAFIX 0',
    'TWIN\nHFIX 13 C1\nHFIX 33 C1',
    'TWIN\nHFIX 13 C1\nAFIX 147\nAFIX 0',
    'TWIN\nBASF 0.2\nAFIX 83\nAFIX 0\nHFIX 163 C1\nHFIX 93 C1\nAFIX 66\nAFIX 0',
    'TWIN\nBASF 0.2\nSAME C1 C1\nCHIV 2.5 0.1 C1\nEADP C1 C1',
    'TWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF 0.2\nSAME 0.02 C1 > C1\nHFIX 83 C1',
])
def test_twin_accepts_the_riding_codes_and_the_sump_that_were_compared(instructions):
    assert not any('TWIN with' in e for e in errors(instructions)), errors(instructions)


def test_twin_exyz_passes_policy_and_so_does_the_general_twin_with_the_instructions_of_the_inversion_twin():
    assert not any('TWIN with' in e for e in errors('TWIN\nBASF 0.2\nEXYZ C1 C1'))
    ins, _ = probe_twin_three.make_input()
    ins = ins.replace('TWIN ', 'SAME S1 > O2\nCHIV 2.5 0.1 S1\nEXYZ S1 O2\nTWIN ')
    assert not any('TWIN with' in e for e in policy.check(insfile.read(ins)).errors)


def test_extinction_twin_requires_refined_fractions():
    ins, _ = probe_twin_three.make_input()
    ins = ins.replace('TWIN ', 'EXTI 0.01\nTWIN ')
    assert not policy.check(insfile.read(ins)).errors
    assert policy.check(insfile.read(ins.replace('BASF 0.15 0.2\n', ''))).errors
    # (the SUMP of the BASF numbers, which the plain path and the inversion twin take, is taken)
    assert not policy.check(insfile.read(ins.replace('TWIN ', 'SUMP 0.45 0.1 1 2 1 3\nTWIN '))).errors


def _with_free_variable_occupancies(ins):
    ins = ins.replace('FVAR 1.0\n', 'FVAR 1.0 0.5\n')
    ins = ins.replace('0.72576 11.00000', '0.72576 21.00000')
    return ins.replace('0.68843 11.00000', '0.68843 -21.00000')


@pytest.mark.parametrize('maker', [probe_twin_three.make_input, probe_twin_general_refine.make_input,
                                   probe_twin_negative.make_input])
def test_general_twin_accepts_free_variable_occupancies(maker):
    """Free variables of occupancies were compared with the general twins at 0.4.0 (docs/findings/twin.md): five forms in
    five groups agree with shelxl, so the general twins take them as the inversion twin does."""
    ins, _ = maker()
    assert 'FVAR 1.0\n' in ins and '11.00000' in ins
    assert policy.check(insfile.read(ins)).errors == []
    assert policy.check(insfile.read(_with_free_variable_occupancies(ins))).errors == []


def test_general_twin_accepts_free_variable_occupancy_from_part():
    ins, _ = probe_twin_three.make_input()
    ins = ins.replace('FVAR 1.0\n', 'FVAR 1.0 0.5\n').replace('S1 3', 'PART 1 21\nS1 3').replace(
        'O2 2', 'PART 0\nO2 2')
    assert policy.check(insfile.read(ins)).errors == []


def test_inversion_twin_still_accepts_free_variable_occupancies():
    """The range that 28a accepted is unchanged."""
    text = BASE.format(instructions='TWIN\nBASF 0.2').replace('FVAR 1\n', 'FVAR 1 0.5\n').replace(
        'C1 1 .1 .2 .3 11 .04', 'C1 1 .1 .2 .3 21 .04\nC2 1 .3 .2 .1 -21 .04')
    assert policy.check(insfile.read(text)).errors == []
    assert policy.check(insfile.read(text.replace('TWIN\n', 'TWIN -1 0 0 0 -1 0 0 0 -1 2\n'))).errors == []
