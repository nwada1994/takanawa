"""The sigma_eff = max(sigma', |delta|/100) weight of DFIX, DANG, SADI, CHIV, FLAT and DELU against SHELXL.

Without the rule takanawa's su at the start of the refinement is .1 .. .9 of the SHELXL esd of the atoms of the
restraint (step 18-1e, docs/findings/restraint-weight-rule.md); with it the two agree like the control (.98 .. 1.01).
"""
from pathlib import Path
import sys

import numpy as np
import pytest

from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
sys.path.insert(0, str(ROOT/'tests/shelxl'))
import probe_restraint_weight_rule as rule
import probe_dfix_weights as probe
import probe_dfix_final as final

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

# command, set: the cases of the micro (data sigma x 20: the restraint counts against the data) for which the
# takanawa/shelxl su ratio was .26 .. .94 before the rule
FIRST_CYCLE = [('DFIX', 'B'), ('DANG', 'B'), ('CHIV', 'B'), ('SADI', 'B'), ('FLAT', 'A'), ('DELU', 'A')]


@pytest.fixture(scope='module')
def micro_cases():
    return {(c['cmd'], c['set'], c['kind']): c for c in rule.micro_cases()}


@pytest.mark.parametrize(('cmd', 'which'), FIRST_CYCLE)
def test_first_cycle_esd_with_the_rule(cmd, which, micro_cases, tmp_path):
    """|delta| > 100 sigma: shelxl's cycle-1 esd of the atoms of the restraint is takanawa's su at the start."""
    case = micro_cases[(cmd, which, 'rule')]
    text, hkl = case['inputs'](20)
    _, printed = rule.run(tmp_path, cmd, text, hkl, case['line'], case['s1'], False)
    ours = rule.takanawa_su(tmp_path / cmd)
    atoms = {a.upper() for a in case['atoms']}
    keys = [k for k in printed if k in ours and k != 'OSF' and k.split()[-1] in atoms and printed[k][1] > 0]
    assert len(keys) >= 3
    ratios = [ours[k] / printed[k][1] for k in keys]
    assert min(ratios) > .97 and max(ratios) < 1.03, (min(ratios), max(ratios))


def test_converged_value_set_by_the_rule(tmp_path):
    """Two DFIX on one bond of the micro pull it to 1.30 and 1.90 (sigma .001 and .004).  The weights are
    1/sigma_eff^2, sigma_eff = max(sigma', |delta|/100), so the bond ends where the weighted pulls cancel; with
    the weights 1/sigma'^2 it would end at a different value, the converged value depends on the rule."""
    hkl = probe.data(probe.micro(), dmin=1.1, seed=144)
    text = shelxl.edited(probe.micro(), ls_cycles=60, add=['MORE 3', 'DFIX 1.3 .001 C1 C2', 'DFIX 1.9 .004 C1 C2'])
    result = final.run_case(tmp_path, 'two_dfix', text, hkl)
    assert result['converged']
    assert result['n_restraints'] == result['shelxl']['n_restraints'] == 2
    assert result['rows'] and not result['failures']
