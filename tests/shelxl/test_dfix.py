"""Native DFIX/DANG final values, su, normalization and counting against SHELXL."""
from pathlib import Path
import sys

import pytest

from takanawa.dev import shelxl

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_dfix_final as final
import probe_dfix_weights as probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]


@pytest.fixture(scope='module')
def calibrated():
    return {name: (text, hkl) for name, text, hkl in final.calibration_inputs(40, dense=True)}


@pytest.mark.parametrize('case', [
    'centric_m2_s0.002', 'centric_m2_s0.02', 'centric_m2_s0.2',
    'nonpolar_m2_s0.002', 'nonpolar_m2_s0.02', 'nonpolar_m2_s0.2',
    'nonpolar_m3_s0.002', 'nonpolar_m3_s0.02', 'nonpolar_m3_s0.2', 'fv_only', 'fv_linked'])
def test_converged_distance_values_and_uncertainties(case, calibrated, tmp_path):
    text, hkl = calibrated[case]
    result = final.run_case(tmp_path, case, text, hkl)
    assert result['converged'], (result['last_shift'], result['shelxl_last_shift'])
    assert result['failures'] == []


@pytest.mark.parametrize('command', ['DANG -1.6 .02 C1 C2', 'DEFS .03 .2 .005 .06\nDANG 1.6 C1 C2',
                                      'DFIX -1.3 .02 C1 C2'])
def test_negative_targets_and_defs(command, tmp_path):
    text = probe.micro()
    hkl = probe.data(text, dmin=1.1)
    r, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, eq['k']**.5)
    text = shelxl.edited(text, ls_cycles=40, add=command.splitlines())
    result = final.run_case(tmp_path, 'semantics', text, hkl)
    assert result['converged'], (result['last_shift'], result['shelxl_last_shift'])
    assert result['failures'] == []


@pytest.mark.parametrize('group,merg', [('centric', 2), ('nonpolar', 2), ('nonpolar', 3), ('polar', 2)])
@pytest.mark.parametrize('cycles', [0, 1])
def test_ls_zero_and_origin_statistics(group, merg, cycles, tmp_path):
    text = probe.micro(group, merg)
    hkl = probe.data(text)
    r, eq = probe.state(text, hkl)
    text = probe.base.scenarios.with_osf(text, eq['k']**.5)
    text = shelxl.edited(text, ls_cycles=cycles, add=[
        'DFIX 1.6 .02 C1 C2', 'DANG 2.6 .07 C1 C3', 'DAMP .7 .000000001'])
    result = final.run_case(tmp_path, 'stats', text, hkl, statistics_only=True)
    assert result['n_restraints'] == 2+(3 if group == 'polar' and cycles else 0)
    assert result['failures'] == []


@pytest.mark.parametrize('case', ['riding_external', 'riding_parent', 'special_simple', 'eqiv'])
def test_constrained_and_symmetry_distance_chains(case, tmp_path):
    for name, text, hkl in final.chain_inputs(40):
        if name == case:
            result = final.run_case(tmp_path, name, text, hkl)
            assert result['converged'], (result['last_shift'], result['shelxl_last_shift'])
            assert result['failures'] == []
            return
    pytest.fail('No input for '+case)
