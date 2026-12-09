"""Probe checks must detect wrong sigma/sof effects and unequal input bytes."""
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'scripts/dev'))
import probe_restraint_names as names
import probe_restraint_names_parity as parity
from takanawa.shelx import insfile


def test_defs_sigma_check_rejects_wrong_effect():
    parsed = insfile.read(names.cases()['defs_partial'])
    with pytest.raises(AssertionError, match='DEFS sigma'):
        names.verify_defaults('defs_partial', parsed,
                              {'sigmas':[('DFIX', ('C1','C2'), .02)]})


def test_defs_maxsof_check_reads_actual_final_sof():
    parsed = insfile.read(names.cases()['defs_maxsof'])
    names.verify_defaults('defs_maxsof', parsed, {'final_sof':{'C1_0':.4}})
    with pytest.raises(AssertionError, match='DEFS maxsof'):
        names.verify_defaults('defs_maxsof', parsed, {'final_sof':{'C1_0':.8}})


@pytest.mark.parametrize('suffix', ['ins', 'hkl'])
def test_parity_checks_input_hashes_before_outputs(tmp_path, suffix):
    roots = [tmp_path/'first', tmp_path/'second']
    for root in roots:
        (root/'t').mkdir(parents=True)
        (root/'manifest.json').write_text(json.dumps(['t']))
        (root/'t/t.ins').write_text('same input')
        (root/'t/t.hkl').write_text('same reflections')
    (roots[1]/'t'/('t.'+suffix)).write_text('changed')
    with pytest.raises(AssertionError, match='input hashes differ'):
        parity.verify(*roots)
    rows = json.loads((roots[0]/'input-parity.json').read_text())
    assert [r['file'] for r in rows if not r['identical']] == ['t.'+suffix]


@pytest.mark.parametrize('case,original,changed', [
    ('eqiv_forward', 'DFIX C1 C2_$1', 'DFIX C1 C3_$1'),
    ('sadi_even', 'SAME/SADI C1 C2 C3 C4', 'SAME/SADI C1 C3 C2 C4')])
def test_audit_checks_printed_atom_identities(case, original, changed):
    import probe_restraint_names_audit as audit
    import probe_silent_input as source
    from takanawa.shelx import build
    definitions, _ = source.cases()
    text, _ = definitions[case]
    # The historical audit deliberately checks the temporary engine proxies.
    from takanawa.shelx import build_iotbx
    model = build_iotbx.build(text)
    listing = ('Disagreeable restraints\n'+original+'\n'
               'Summary of restraints applied\n')
    assert audit.check_listing_pairs(text, listing, model)['identity_comparison'] == 'complete'
    with pytest.raises(AssertionError, match='atom identities differ'):
        audit.check_listing_pairs(text, listing.replace(original, changed), model)


def test_audit_absent_adp_table_does_not_claim_identity_match():
    import probe_restraint_names_audit as audit
    from takanawa.shelx import build
    text = names.cases()['numeric_isor_first']
    result = audit.check_listing_pairs(text, 'No disagreeable table', build.build(text))
    assert result == {'printed_components':0, 'identity_comparison':'no printed identities'}


def test_distance_rounding_boundary_is_omitted_not_counted_equal():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    from probe_restraint_combo_closure import near_boundary
    assert near_boundary(15.279558)
    assert near_boundary(1.23453)
    assert not near_boundary(1.23452)


def test_boundary_distance_rows_are_removed_from_both_tables():
    import dataclasses
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    from probe_restraint_combo_closure import table_compare
    from takanawa import listing
    from test_distance_restraints import refinement
    r = refinement('DFIX 4 .2 C1 C2')
    row = dataclasses.replace(r.display_rows()[0], value=15.279558)
    text = '\n'.join(listing.restraint_table([row], r.model.ins, 1, 3))
    left = text.replace('   15.2796', '   15.2795')
    assert left != text
    assert table_compare(left, text, [row], r.model.ins) == {
        'status': 'omitted-boundary', 'rows_compared': 0, 'rows_omitted': 1}


def test_boundary_does_not_hide_changed_fields_or_duplicate_rows():
    import dataclasses
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    from probe_restraint_combo_closure import table_compare
    from takanawa import listing
    from test_distance_restraints import refinement
    r = refinement('DFIX 4 .2 C1 C2')
    row = dataclasses.replace(r.display_rows()[0], value=15.279558)
    text = '\n'.join(listing.restraint_table([row], r.model.ins, 1, 3))
    for old, new in [('    4.0000', '   99.0000'),
                     ('    0.2000', '    9.0000'),
                     ('   15.2796', '   88.0000')]:
        altered = text.replace(old, new)
        assert altered != text
        assert table_compare(altered, text, [row], r.model.ins)['status'] == 'different'
    assert table_compare(text, text, [row], r.model.ins)['rows_compared'] == 1
    line = next(x for x in text.splitlines() if '    DFIX ' in x)
    duplicate = text.replace(line, line + '\n' + line)
    changed = duplicate.replace(line, line.replace('15.2796', '15.2795'), 1)
    assert table_compare(changed, duplicate, [row], r.model.ins)['rows_omitted'] == 1
