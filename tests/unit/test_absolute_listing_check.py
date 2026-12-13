"""Classical and quotient lines must remain separate in listing comparisons."""
import pytest

from takanawa.dev import listing_check


CLASSICAL = ' Flack x =   -0.039(30) by classical fit to all intensities'
PARSONS = " Flack x =   -0.003(23) from 114 selected quotients (Parsons' method)"


def test_absent_parsons_is_a_failure_and_does_not_change_classical_pairing():
    report = listing_check.check(CLASSICAL+'\n'+PARSONS, '', CLASSICAL, '')
    assert report.missing == ['Parsons x']
    classical, = [p for p in report.pairs if p.kind == 'Flack x']
    assert classical.shelxl == classical.takanawa == CLASSICAL
    assert classical.layout_ok
    assert classical.values_ok
    parsons, = [p for p in report.pairs if p.kind == 'Parsons x']
    assert parsons.shelxl == PARSONS and not parsons.takanawa
    assert not parsons.layout_ok and parsons.values_ok is False
    assert report.failures == [parsons]


@pytest.mark.parametrize('actual,agrees', [
    (PARSONS, True), (PARSONS.replace('-0.003(23)', '-0.004(24)'), True), (PARSONS.replace('-0.003(23)', '-0.006(23)'), False),
    (PARSONS.replace('(23)', '(25)'), False), (PARSONS.replace('114', '115'), True), (PARSONS.replace('114', '117'), False)])
def test_parsons_values_and_the_number_of_quotients(actual, agrees):
    report = listing_check.check(CLASSICAL+'\n'+PARSONS, '', CLASSICAL+'\n'+actual, '')
    assert (report.failures == []) is agrees


@pytest.mark.parametrize('line', [
    ' No quotients, so Flack x determined by classical fit to all intensities',
    " ** Only 9 quotients: too few to estimate Flack x by Parsons' method **",
    ' ** Classical Flack determination preferred because s.u. lower **',
    ' ** Warning: too few Friedel pairs to determine Flack parameter reliably **',
    ' ** Absolute structure cannot be determined reliably **',
    ' ** Absolute structure probably wrong - invert and repeat refinement **',
    ' ** Possible inversion twin or centrosymmetric space group **'])
def test_a_remark_that_only_one_program_makes_is_seen(line):
    assert listing_check.check(line, '', line, '').failures == []
    assert listing_check.check(line, '', '', '').failures
    assert listing_check.check('', '', line, '').extra


def test_parsons_layout_difference_remains_a_failure_when_present():
    report = listing_check.check(CLASSICAL+'\n'+PARSONS, '',
                                 CLASSICAL+'\n'+PARSONS.replace('from', 'with'), '')
    assert report.missing == []
    assert [p.kind for p in report.failures] == ['Parsons x']


def test_warning_and_input_rem_are_not_flack_result_lines():
    noise = ' ** Warning: Flack x not verified **\n REM'+CLASSICAL
    report = listing_check.check(noise, '', noise, '')
    assert report.pairs == [] and report.missing == report.extra == []


@pytest.mark.parametrize('shelxl_x,shelxl_su,actual_x,actual_su,agrees', [
    (-.039, 30, -.037, 30, True),
    (-.039, 30, -.036, 30, False),
    (-.039, 20, -.038, 20, True),
    (-.039, 20, -.037, 20, False),
    (-.039, 30, -.039, 31, True),
    (-.039, 30, -.039, 32, False),
    (-.039, 99, -.039, 100, True),
    (-.039, 100, -.039, 99, True),
    (-.039, 9, -.039, 10, True),
])
def test_classical_values_and_su_digit_count(shelxl_x, shelxl_su, actual_x, actual_su, agrees):
    def line(x, su):
        return ' Flack x = %8.3f(%d) by classical fit to all intensities' % (x, su)

    report = listing_check.check(line(shelxl_x, shelxl_su), '', line(actual_x, actual_su), '')
    pair, = report.pairs
    assert pair.layout_ok
    assert pair.values_ok is agrees
    assert bool(report.failures) is not agrees


def test_absent_classical_is_a_failure_even_with_a_named_warning():
    actual = ' ** Warning: classical absolute-structure x and su are not verified for this model **'
    report = listing_check.check(CLASSICAL+'\n'+PARSONS, '', actual, '')
    assert report.missing == ['Flack x', 'Parsons x']
    assert [p.kind for p in report.failures] == ['Flack x', 'Parsons x']


def test_parsons_listing_continuation_is_not_a_stdout_method_line():
    continuation = '             -0.003(23) from 114 selected quotients (Parsons\' method)'
    report = listing_check.check(CLASSICAL, CLASSICAL+'\n'+continuation,
                                 CLASSICAL, CLASSICAL)
    assert report.missing == []
    # (its absence from takanawa's listing is seen by the block of name.lst)
    assert [p.kind for p in report.failures] == ['absolute structure block']


def test_a_line_of_an_unknown_kind_after_the_flack_parameter_is_seen():
    lst = CLASSICAL + '\n' + PARSONS.replace(' Flack x =', ' ' * 10) + '\n\n%s Occupancy sum of asymmetric unit =    20.00\n'
    own = ' ** Warning: free variables after the last cycle (a line SHELXL does not write; value): FVAR 2 0.5 **\n'
    assert listing_check.check('', lst % '', '', lst % own).failures == []
    for line in (' ** Something that nobody has seen yet **\n', ' ** Warning: something that nobody has seen yet **\n'):
        report = listing_check.check('', lst % line, '', lst % '')
        assert [p.kind for p in report.failures] == ['absolute structure block']
