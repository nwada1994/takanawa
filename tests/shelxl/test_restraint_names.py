"""Compare resolved names with independent SHELXL listing observations."""
from pathlib import Path
import sys

import pytest

from takanawa.dev import cifref, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts/dev'))
import probe_restraint_names as names

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

CASES = ('res_num res_class res_all res_next_attached res_crossrange reverse eqiv '
         'part0 part_pair part_tag missing missing_range riding_h '
         'both_parts both_tagged negative_parts negative_tagged '
         'eqiv_tag_a_after eqiv_tag_b_before eqiv_tag_b_after eqiv_parts '
         'eqiv_negative eqiv_part0 parts_unbalanced parts_mixed_sign '
         'relative_number relative_class relative_alias '
         'reverse_dfix reverse_dang reverse_sadi reverse_chiv reverse_delu '
         'reverse_simu reverse_rigu reverse_isor '
         'range_h range_eqiv range_parts range_parts_order class_missing '
         'class_missing_pairs all_missing_pairs '
         'range_eqiv_both range_eqiv_left range_eqiv_right '
         'eqiv_part_after eqiv_part_before reverse_same '
         'defs_order defs_partial defs_maxsof').split()
REVIEW_CASES = [name for name in names.cases() if name.startswith((
    'element_', 'distance_', 'implicit_', 'explicit_', 'eqiv_redefined',
    'scope_', 'zero_', 'current_distance_', 'numeric_'))]
CASES += REVIEW_CASES


@pytest.fixture(scope='module')
def inputs():
    return names.cases(), names.survey.probe.hkl_text(names.survey.micro(),d_min=1.,seed=14)


@pytest.mark.parametrize('case',CASES)
def test_resolved_pairs_or_rejection_match_shelxl(case,inputs,tmp_path,monkeypatch):
    cases,hkl = inputs
    if case=='riding_h':
        hkl = names.survey.probe.hkl_text(names.survey.probe.ins_text(1))
    result = names.run_case(tmp_path,case,cases[case],hkl)
    if case in ('range_parts', 'range_parts_order', 'res_crossrange'):
        # This probe tests the resolver, independently of the product's
        # deliberate refusal of unverified FLAT expansion in refinement.
        from takanawa import restraints
        monkeypatch.setattr(restraints, 'compile_flat', lambda ins, xs: ())
    # Name resolution is tested independently of DELU's intentionally
    # narrower native numerical implementation.
    from takanawa import restraints
    monkeypatch.setattr(restraints, 'compile_delu', lambda ins, xs: ())
    # These resolver probes deliberately use sub-minimum sigmas to expose
    # selection in the SHELXL listing, independent of numerical validation.
    monkeypatch.setattr(restraints, 'compile_similar_adp', lambda ins, xs: ())
    monkeypatch.setattr(restraints, 'compile_rigu', lambda ins, xs: ())
    verification = names.verify_synthetic(case,cases[case],result)
    assert verification['matched'] or verification.get('guarded', False)


@pytest.mark.parametrize('number',['1569231','1569852'])
def test_holdout_cod_pairs_match_shelxl(number,tmp_path):
    deposit = cifref.read_deposit(ROOT/'tests/data/cod/extra'/(number+'.cif'))
    ins = names.tightened(deposit.res_text)
    result = names.run_case(tmp_path,number,ins,deposit.hkl_text)
    assert names.verify_synthetic(number,ins,result)['matched']


@pytest.mark.slow
@pytest.mark.skipif(not (ROOT/'tests/data/2506278.cif').exists()
                    or not (ROOT/'tests/data/2333601.cif').exists(),
                    reason='private deposited data not available')
def test_holdout_pairs_and_all_adp_selection_lists(tmp_path, monkeypatch):
    # The deposited restraints are tightened to sub-minimum sigmas (names.tightened) to expose the
    # resolved selection in the SHELXL listing; as in test_resolved_pairs_or_rejection_match_shelxl,
    # the numerical compilation, which refuses those sigmas (spec 6.7: RIGU |s| < 0.001 is an error),
    # is left out, so that only the name resolution is tested.
    from takanawa import restraints
    monkeypatch.setattr(restraints, 'compile_delu', lambda ins, xs: ())
    monkeypatch.setattr(restraints, 'compile_similar_adp', lambda ins, xs: ())
    monkeypatch.setattr(restraints, 'compile_rigu', lambda ins, xs: ())
    assert all(row['matched'] for row in names.verify_deposited(tmp_path,False))


def restraint_lines(listing):
    """The atom names of the pairs of the first Summary of restraints and of the rows of the table of the disagreeable
    restraints (the first Summary: `9.0000  0.000   C1^a - C2^a_$1`, the table: `7.8551 9.0000 -1.1449 0.0001 DFIX C1^a
    C2^a_$1`)."""
    pairs = [line.split(None, 2)[2].rstrip() for line in listing.split('\n') if line.split()[:2] == ['9.0000', '0.000']]
    rows = [' '.join(line.split()[4:]) for line in listing.split('\n') if line.split()[4:5] == ['DFIX']]
    return pairs, rows


@pytest.mark.parametrize('case,expected', [
    ('eqiv_parts', ('C1^a - C2^a_$1', 'DFIX C1^a C2^a_$1')),
    ('eqiv_part0', ('C1 - C2^a_$1', 'DFIX C1 C2^a_$1')),
    ('eqiv_tag_a_after', ('C1^a - C2^a_$1', 'DFIX C1^a C2^a_$1')),
    ('eqiv_tag_b_before', ('C1^b - C2^b_$1', 'DFIX C1^b C2^b_$1')),
    ('eqiv_tag_b_after', ('C1^b - C2^b_$1', 'DFIX C1^b C2^b_$1')),
    ('eqiv_negative', ('C1^a - C2^a_$1', 'DFIX C1^a C2^a_$1')),     # PART -1 and -2 are named by the letter of |PART|
])
def test_an_equivalent_of_an_atom_in_a_part_is_named_in_the_order_of_shelxl(case, expected, inputs, tmp_path):
    # step L-6r: shelxl names the PART before the equivalent (C2^a_$1); takanawa wrote C2_$1^a
    from takanawa.dev import listing_format_check as lfc
    cases, hkl = inputs
    out = lfc.run_both(cases[case], hkl, tmp_path, 't')
    shelxl_pairs, shelxl_rows = restraint_lines(out['shelxl'][1])
    takanawa_pairs, takanawa_rows = restraint_lines(out['takanawa'][1])
    assert shelxl_pairs == takanawa_pairs == [expected[0]]
    assert shelxl_rows == takanawa_rows == [expected[1]]
