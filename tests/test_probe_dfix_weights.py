"""Independent numerical checks for the DFIX investigation's distance rows."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/dev'))
import probe_dfix_weights as probe


@pytest.mark.parametrize('labels,operation',[
    (('C1','C2'),'x+1,y,z'),
    (('C1','C2'),'-x,-y,-z'),
    (('C1','C1'),'-x,-y,-z'),
])
def test_symmetry_distance_row_against_independent_coordinate_perturbations(labels,operation):
    text = probe.micro().replace('14 15 16 90 90 90','14 15 16 83 97 106')
    r = probe.base.refinement(text,probe.data(text,dmin=2.5))
    r.ls.build_up(objective_only=True)
    result = probe.finite_difference(r,labels,operation)
    assert result['relative_error']<1e-8


def test_fixed_endpoint_has_no_spurious_parameter_slice():
    text = probe.micro().replace('C1 1 0.142857143 0.133333333 0.125000000',
                                'C1 1 10.142857143 10.133333333 10.125000000')
    assert 'C1 1 10.' in text
    r = probe.base.refinement(text,probe.data(text,dmin=2.5))
    r.ls.build_up(objective_only=True)
    assert probe.finite_difference(r,('C1','C2'),'x,y,z')['relative_error']<1e-8


def test_restraint_only_scalar_has_zero_data_column_and_accepts_shifts(tmp_path):
    result = probe.scalar(SimpleNamespace(output=tmp_path))
    assert result['new_p']==result['old_p']+1
    assert result['max_data_normal_column']==0
    assert result['rhs']==0
    assert result['shifted_value']==pytest.approx(.8)


def test_missing_printed_cycle_parameter_fails():
    text = probe.micro()
    r = probe.base.refinement(text,probe.data(text,dmin=2.5))
    r.ls.build_up(objective_only=True)
    shift = np.full(1+r.reparametrisation.n_independents,1e-3)
    predicted = probe.base.displayed_step(r,shift)
    printed = {key.upper():(0.,1e-3,0.) for key in predicted if key!='OSF'}
    initial = {key:0. for key in predicted}
    assert probe.value_errors(r,shift,printed,initial)['n']==len(printed)
    del printed['X C1']
    with pytest.raises(RuntimeError,match='not printed'):
        probe.value_errors(r,shift,printed,initial)


def test_missing_printed_cycle_parameter_fails_with_zero_step():
    # A free coordinate the step leaves at 0 (near convergence, or a right-hand side
    # that cancels) is still a refined parameter that SHELXL must print.
    text = probe.micro()
    r = probe.base.refinement(text,probe.data(text,dmin=2.5))
    r.ls.build_up(objective_only=True)
    shift = np.zeros(1+r.reparametrisation.n_independents)
    initial = {key:0. for key in probe.base.displayed_step(r,shift)}
    printed = {key.upper():(0.,1e-3,0.) for key in initial if key!='OSF'}
    assert probe.value_errors(r,shift,printed,initial)['max_error']==0
    del printed['X C1']
    with pytest.raises(RuntimeError,match='not printed'):
        probe.value_errors(r,shift,printed,initial)


RIDING_CHAIN = """\
TITL chain
CELL 0.71073 10 10 10 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C H
UNIT 3 2
TEMP 20
FVAR 1.0
C1 1 0.300 0.300 0.300 11 0.02
C2 1 0.454 0.300 0.300 11 0.02
AFIX 23
H2A 2 0.49 0.33 0.25 11 -1.2
H2B 2 0.49 0.33 0.35 11 -1.2
AFIX 0
C3 1 0.505 0.445 0.300 11 0.02
HKLF 4
END
"""


def _expected_from_table(r, shift, initial):
    """The table SHELXL prints: the refined parameters only, with OSF not printed."""
    predicted = probe.base.displayed_step(r,shift)
    refined = probe._refined_keys(r)
    printed = {key.upper():(0.,1e-3,0.) for key in predicted if key in refined}
    return probe.value_errors(r,shift,printed,initial), predicted, refined, printed


def test_fixed_special_position_is_not_expected():
    # C1 on an inversion centre has no free coordinate: SHELXL prints none of them.
    text = probe.micro().replace('C1 1 0.142857143 0.133333333 0.125000000',
                                 'C1 1 0 0 0')
    r = probe.base.refinement(text,probe.data(text,dmin=2.5))
    r.ls.build_up(objective_only=True)
    shift = np.zeros(1+r.reparametrisation.n_independents)
    initial = {key:0. for key in probe.base.displayed_step(r,shift)}
    result,predicted,refined,printed = _expected_from_table(r,shift,initial)
    assert 'x C1' in predicted and 'x C1' not in refined
    assert result['n']==len(printed)


def test_riding_h_and_osf_are_not_expected():
    # H2A and H2B ride on C2 (AFIX 23): SHELXL does not refine them, and OSF is not in the
    # table of this probe.
    r = probe.base.refinement(RIDING_CHAIN,probe.data(RIDING_CHAIN,dmin=2.5))
    r.ls.build_up(objective_only=True)
    shift = np.zeros(1+r.reparametrisation.n_independents)
    initial = {key:0. for key in probe.base.displayed_step(r,shift)}
    result,predicted,refined,printed = _expected_from_table(r,shift,initial)
    assert 'x H2A' in predicted and 'OSF' in predicted
    assert 'x H2A' not in refined and 'OSF' not in refined
    assert result['n']==len(printed)


def test_missing_printed_su_fails():
    text = probe.micro()
    r = probe.base.refinement(text,probe.data(text,dmin=2.5))
    r.ls.build_up(objective_only=True)
    inverse = np.eye(1+r.reparametrisation.n_independents)
    names = [key for key in probe.base.displayed_step(r,np.zeros(len(inverse))) if key!='OSF']
    printed = {name.upper():(0.,1e-3,0.) for name in names}
    assert probe.su_errors(r,inverse,1.,printed)['n_printed']>0
    refined = probe._refined_keys(r)
    victim = next(name for name in names if name in refined)
    del printed[victim.upper()]
    with pytest.raises(RuntimeError,match='not printed'):
        probe.su_errors(r,inverse,1.,printed)


@pytest.mark.parametrize('takanawa,shelxl,expected',[
    (1e-5,0.,True),(1e-5,.001,True),(1e-5,.890,False),(1e-5,None,False),
    (None,0.,False),(2e-4,0.,False)])
def test_convergence_needs_both_programs(takanawa,shelxl,expected):
    import probe_dfix_final as final
    assert final.converged(takanawa,shelxl) is expected
