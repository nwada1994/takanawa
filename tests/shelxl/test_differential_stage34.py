"""Stage 3 and 4 combinations against SHELXL: the generated inputs of
scripts/dev/differential_stage34.py that passed (docs/findings/differential-stage34.md).

Each seed makes a synthetic .ins and .hkl (a crystal system, one main feature of stages 3 and 4, a second
feature, stage 2 restraints) and is run at L.S. 0 and at L.S. 100, in takanawa and in SHELXL; spec
section 2 compares them.  Where L.S. 0 is refused (EXYZ and TWIN) only L.S. 100 is run: the short run of
those seeds, L.S. 1, differs in the first cycle (I-28, the same on plain inputs).
"""
import re
import sys
from pathlib import Path

import pytest
from takanawa.dev import shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'dev'))
import differential_stage34 as differential  # noqa: E402
import differential_stage34b as added  # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

# the seeds that passed, at least one of each feature F1 .. F12 that has one (F7 is in the polar
# groups P2 and Pm only: its difference is the polar origin, bounded below); the cycles of each
SEEDS = {
    0: (0, 100),       # F1  EADP + DELU, ISOR (P-1)
    6: (0, 100),       # F1  EADP of iso atoms, cubic Pa-3 (converges)
    8: (100,),         # F2  EXYZ + EADP, free-variable occupancies, ISOR on C5 (P21/c; the end rule of ISOR
                       #     does not count the partner on the same site, step 29)
    9: (100,),         # F2  EXYZ + EADP, PART 1 and 2 with SUMP (Pbca)
    14: (0, 100),      # F3  coded U + DELU (P-1)
    24: (0, 100),      # F4  partly fixed U23 + fvsof, SIMU (Pbca)
    34: (0, 100),      # F5  partly fixed x, y + DFIX (P21/c)
    44: (0, 100),      # F6  atom on an inversion centre, ISOR, DELU (P-1)
    54: (0, 100),      # F8  AFIX 66 ring (P21/c)
    66: (100,),        # F9  inversion twin + OMIT s (P41212)
    72: (100,),        # F10 general twin (P212121, a = b), TWIN 0 1 0 1 0 0 0 0 -1
    83: (0, 100),      # F11 EXTI, centre written as SYMM (P-1)
    90: (0, 100),      # F12 SWAT + HKLF 4 s (P212121)
}


# the added inputs of step 29 (scripts/dev/differential_stage34b.py, docs/findings/differential-stage34b.md):
# F6 and F7 in groups without a polar axis, four pairs the first round could not compare, and two inputs in
# which the two instructions of a pair act on each other (108, 109).  All 14 passed; 106 (inversion twin) is
# run at L.S. 100 only (its L.S. 1 is I-28, as for the F9 seeds above)
SEEDS_ADDED = {
    96: (0, 100),      # F6  two-fold axis, DELU, RIGU, ISOR (P222)
    97: (0, 100),      # F6  two-fold axis at z = 1/4, SIMU, SAME, FLAT, CHIV (P2/c)
    98: (0, 100),      # F6  mirror plane at y = 1/4, ISOR, SADI (Pnma)
    99: (0, 100),      # F6  inversion centre, ISOR, DELU, RIGU (P21/c)
    100: (0, 100),     # F7  negative PART near a two-fold axis, DFIX (P222)
    101: (0, 100),     # F7  negative PART near a mirror plane, DFIX (P21/m)
    102: (0, 100),     # F7  negative PART near an inversion centre, DFIX (P21/c)
    103: (0, 100),     # F7  negative PART near a two-fold axis, riding CH2 (P2/c)
    104: (0, 100),     # partly fixed U x HFIX (P21/c)
    105: (0, 100),     # EXTI x OMIT -3 100 (Pbca)
    106: (100,),       # inversion twin x BIND (P212121)
    107: (0, 100),     # PART x SADI, ISOR (P4/m)
    108: (0, 100),     # HFIX 23 parent with partly fixed U11, U13 (P21/c)
    109: (0, 100),     # SADI and ISOR name the PART 1 and PART 2 atoms, free-variable occupancies (P222)
}


def _cases():
    return [pytest.param(seed, cycles, id='%03d-%d' % (seed, cycles))
            for seed, cycle_list in SEEDS.items() for cycles in cycle_list]


def _cases_added():
    return [pytest.param(seed, cycles, id='%03d-%d' % (seed, cycles))
            for seed, cycle_list in SEEDS_ADDED.items() for cycles in cycle_list]


@pytest.mark.parametrize('seed, cycles', _cases())
def test_generated_combinations(tmp_path, seed, cycles):
    result = differential.run(seed, cycles, tmp_path / 'runs', tmp_path / 'inputs')
    assert result['passed'], result


@pytest.mark.parametrize('seed, cycles', _cases_added())
def test_added_combinations(tmp_path, seed, cycles):
    result = added.run(seed, cycles, tmp_path / 'runs', tmp_path / 'inputs')
    assert result['passed'], result


def test_polar_origin_is_the_only_difference_of_a_negative_part_near_a_two_fold_axis(tmp_path):
    """F7 (seed 47, P2), I-9: the coordinates along b differ by one common shift of the origin (the
    differences agree to 5e-6 of a fraction); their su are 0.99 to 1.052 times shelxl's (step R-4: the row that fixes
    the origin is made from the diagonal of the normal matrix, D-127; before it they were 0.7 to 1.05 times, and a
    bound of 0.97 to 1.06 is the print precision of su of 3e-4 to 5e-4); every other row is ok or not compared at the
    print precision; the restraint counts are the same."""
    result = differential.run(47, 100, tmp_path / 'runs', tmp_path / 'inputs')['result']
    assert result['converged'] and differential.restraints_agree(result)
    rows = result['rows']
    along_b = [row for row in rows if re.fullmatch(r'\S+ y', row['item'])]
    su_b = [row for row in rows if re.fullmatch(r'\S+ y su', row['item'])]
    assert len(along_b) == len(su_b) == 6
    shifts = [row['takanawa'] - row['shelxl'] for row in along_b]     # fractions of b
    assert max(shifts) - min(shifts) < 5e-6, shifts
    ratios = [row['takanawa'] / row['shelxl'] for row in su_b]
    assert all(0.97 <= ratio <= 1.06 for ratio in ratios), ratios
    for row in rows:
        if re.fullmatch(r'\S+ y( su)?', row['item']):
            continue
        assert row['ok'] is True or (row['ok'] is None and ('print precision' in row['tolerance']
                                                            or row['item'].startswith('max shift'))), row
    assert result['failures']
    for row in result['failures']:
        assert re.fullmatch(r'\S+ y( su)?', row['item']), row


def test_fitted_afix_10_and_11_are_refused(tmp_path):
    for seed in (61, 62):
        result = differential.run(seed, 0, tmp_path / 'runs', tmp_path / 'inputs')
        assert result['refused_as_spec'], result
        assert 'does not fit this AFIX' in result['takanawa']['message']


def test_the_plan_is_the_registered_one():
    assert sorted(differential.PLAN) == list(range(96))
    assert all(spec['feats'] for spec in differential.PLAN.values())
    assert {s for s in differential.PLAN if differential.plan_short(s)} == set(range(7, 14)) | set(range(63, 78))


def test_a_seed_is_reproducible(tmp_path):
    first = differential.write_inputs(14, tmp_path / 'a')
    second = differential.write_inputs(14, tmp_path / 'b')
    assert first[0].start_text(0) == second[0].start_text(0)
    assert first[1] == second[1]


def test_the_added_plan_is_the_registered_one():
    assert sorted(added.PLAN_B) == list(range(96, 110))
    assert set(SEEDS_ADDED) <= set(added.PLAN_B)
    assert all(spec['feats'] for spec in added.PLAN_B.values())
    assert {s for s in added.PLAN_B if added.plan_short(s)} == {106}
    assert not set(differential.PLAN) & set(added.PLAN_B)       # the first 96 seeds are not changed


@pytest.mark.parametrize('seed', sorted(added.PLAN_B))
def test_added_models_have_no_close_pair_and_only_the_intended_special_atoms(seed):
    """Every pair of atoms that is not a bond (1.2 to 1.7 A) is at least 2.3 A apart, images included
    (2.1 A in the start), so that no pair sits on the bond-radius limit of D-22; the atoms on a special
    position are C1 of the F6 seeds (96 .. 99) and none of the others."""
    with added.registered():
        ctx = differential.build_ctx(seed)
        geometry = added.geometry(ctx)
        special = differential.special_atoms(ctx)
    assert geometry['violations'] == [] and geometry['start_violations'] == [], geometry
    assert geometry['nearest_non_bonded'] >= 2.3 and geometry['start_nearest_non_bonded'] >= 2.1, geometry
    assert special == (['C1'] if seed <= 99 else []), special


def test_108_and_109_are_the_forms_in_which_the_two_instructions_act_on_each_other():
    """108: the parent of `HFIX 23` has partly fixed U fields that enter U_eq (U11 and U13 of a monoclinic
    cell), so that the riding H takes part of its U from fixed fields; 109: SADI compares a bond of the
    PART 1 atom with a bond of the PART 2 atom, and ISOR names both (104 and 107 only had both
    instructions in one input, on different atoms)."""
    with added.registered():
        ctx108 = differential.build_ctx(108)
        ctx109 = differential.build_ctx(109)
    parent = ctx108.atom('C2')
    assert 'HFIX 23 C2' in ctx108.model_lines
    assert [float(parent['u'][i]) >= 10 for i in range(6)] == [True, False, False, False, True, False], parent['u']
    assert not any(float(v) >= 10 for a in ctx108.atoms if a['name'] != 'C2' for v in a['u'])
    parts = {a['name']: [x for x in a['pre'] if x.startswith('PART')] for a in ctx109.atoms}
    assert parts['C7'] == ['PART 1 21'] and parts['C8'] == ['PART 2 31'] and parts['C9'] == ['PART 0'], parts
    assert 'SADI .04 C9 C7 C9 C8' in ctx109.refine_lines and 'ISOR .02 .04 C7 C8' in ctx109.refine_lines
    assert 'SUMP 1 .01 1 2 1 3' in ctx109.refine_lines


def test_an_added_seed_is_reproducible(tmp_path):
    first = added.write_inputs(101, tmp_path / 'a')
    second = added.write_inputs(101, tmp_path / 'b')
    assert first[0].start_text(0) == second[0].start_text(0)
    assert first[1] == second[1]
