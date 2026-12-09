"""The scoring of the BOND tables (scripts/dev/bond_listing_score.py): spec section 2."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
import bond_listing_score as scoring  # noqa: E402

TABLE = """ Bond lengths and angles

 C1 -            Distance        Angles
 C2        1.4492 (0.0015) 
 H1        0.9300           109.47       
                 C1              C2           

 C2 -            Distance        Angles
 C1        1.4492 (0.0015) 

 R1 =  0.1011 for   6989 unique reflections after merging for Fourier
 C9        9.9999 (0.0001) 
"""


def entries(text):
    return scoring.extract(text)


def test_the_section_ends_before_the_merged_r1_and_other_rows():
    rows = entries(TABLE)
    assert [key for key, _ in rows] == [('C1', 'C2'), ('C1', 'H1'), ('C2', 'C1')]


def test_a_section_ends_at_a_warning_line_and_at_two_blank_lines():
    assert len(entries(TABLE.replace('\n R1 =', '\n ** Warning: x **\n R1 ='))) == 3
    assert len(entries(TABLE.replace('\n\n R1 =', '\n\n\n C9 1.0000 (0.0001)\n R1 ='))) == 3


def test_equal_tables_pass_and_count_the_fields_without_su():
    result = scoring.score(entries(TABLE), entries(TABLE))
    assert result['passes'] and result['values'] == 4 and result['values_without_su'] == 2


def test_a_value_without_su_must_agree_within_the_printed_digit():
    other = TABLE.replace('0.9300 ', '0.9302 ')
    assert scoring.score(entries(TABLE), entries(other))['value_outside'] == 1
    assert scoring.score(entries(TABLE), entries(TABLE.replace('0.9300 ', '0.9301 ')))['value_outside'] == 0


def test_a_missing_or_added_su_is_a_mismatch():
    result = scoring.score(entries(TABLE), entries(TABLE.replace('1.4492 (0.0015) ', '1.4492          ', 1)))
    assert result['su_presence_mismatch'] == 1 and not result['passes']


def test_an_su_that_cannot_be_judged_to_one_percent_still_fails_beyond_the_rounding():
    ok = scoring.score(entries(TABLE), entries(TABLE.replace('(0.0015)', '(0.0016)', 1)))
    assert ok['su_outside'] == 0 and ok['su_judgeable'] == 0
    bad = scoring.score(entries(TABLE), entries(TABLE.replace('(0.0015)', '(0.0017)', 1)))
    assert bad['su_outside'] == 1 and not bad['passes']


def test_a_large_su_is_judged_to_one_percent():
    big = TABLE.replace('(0.0015)', '(0.0500)')
    near = TABLE.replace('(0.0015)', '(0.0504)')
    far = TABLE.replace('(0.0015)', '(0.0507)')
    assert scoring.score(entries(big), entries(near))['su_judgeable'] >= 1
    assert scoring.score(entries(big), entries(near))['su_outside'] == 0
    assert scoring.score(entries(big), entries(far))['su_outside'] >= 1


def test_different_row_names_or_row_counts_fail():
    other = TABLE.replace(' H1 ', ' H2 ')
    assert scoring.score(entries(TABLE), entries(other))['row_name_mismatch'] == 1
    assert not scoring.score(entries(TABLE), entries(TABLE.replace(' C1        1.4492 (0.0015) \n\n R1', ' R1')))['passes']


def test_a_table_in_one_program_only_fails_and_none_in_either_passes():
    assert not scoring.score(None, entries(TABLE))['passes']
    assert not scoring.score(entries(TABLE), None)['passes']
    assert scoring.score(entries(TABLE), None)['table_missing']
    none = scoring.score(None, None)
    assert none['passes'] and not none['table_missing']


def test_su_bias_is_the_mean_relative_difference_of_the_su_that_can_be_judged(tmp_path):
    for program, su in (('shelxl', '0.0500'), ('takanawa', '0.0490')):
        (tmp_path / program).mkdir()
        (tmp_path / program / 't.lst').write_text(TABLE.replace('(0.0015)', '(%s)' % su))
    bias = scoring.su_bias([tmp_path])
    assert bias['n'] == 2 and bias['smaller'] == 2 and bias['larger'] == 0
    assert bias['mean'] == pytest.approx(-0.02)
