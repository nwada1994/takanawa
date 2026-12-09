"""The listing uses evaluated rows and SHELXL table and Summary boundaries."""
import dataclasses
import io
import re

import pytest
from takanawa import job, listing
from test_distance_restraints import refinement, probe


def test_format_and_table_boundaries():
    r = refinement('DFIX -2 .05 C1 C2\nDFIX 2 .04 C3 C4\n'
                   'DANG 3 .03 C1 C3\nSADI .02 C1 C2 C2 C3 C3 C4')
    lines = listing.restraint_table(r.display_rows(), r.model.ins, 1, 3)
    assert lines[:11] == [
        ' Disagreeable restraints before cycle    1', '',
        '   Observed   Target    Error     Sigma     Restraint', '',
        '    1.4500    2.0000   -0.5500    0.0500    BUMP C1 C2',
        '    1.2668    2.0000   -0.7332    0.0400    DFIX C3 C4',
        '    2.5563    3.0000   -0.4437    0.0300    DANG C1 C3',
        '                        0.1866    0.0200    SAME/SADI C2 C3 C3 C4  etc.',
        '', '', ' Summary of restraints applied in cycle    1',
    ]
    assert '       Number       1       1       1       3       0       0       0       0       0       0       0       0' in lines[11:]


def test_summary_rms_and_threshold():
    r = refinement('DFIX 1.6 .02 C1 C2\nDFIX 1.6 .04 C3 C4')
    rows = r.display_rows()
    lines = listing.restraint_table(rows, r.model.ins, 1, 3)
    sigma_line = next(line for line in lines if line.startswith(' rms sigma'))
    assert sigma_line.split()[3] == '0.0316'
    row = rows[0]
    at_boundary = dataclasses.replace(row, value=0.0, target=3.0, sigma=1.0)
    above = dataclasses.replace(row, value=0.0, target=3.001, sigma=1.0)
    assert not any('Disagreeable restraints' in line for line in listing.restraint_table([at_boundary], r.model.ins, 1))
    assert any('Disagreeable restraints' in line for line in listing.restraint_table([above], r.model.ins, 1))


@pytest.mark.parametrize(('more', 'all_rows'), [(-2, False), (1.5, False), (4, True), (5, True), (2.25, True)])
def test_additional_more_writes_table(tmp_path, more, all_rows):
    r = refinement(f'MORE {more}\nDFIX 1.6 C1 C2')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    row = dataclasses.replace(r.display_rows()[0], value=1.6)
    tables.show([row], 1, final=True)
    out.close()
    text = (tmp_path/'t.lst').read_text()
    assert ('DFIX C1 C2' in text) == all_rows
    assert 'Summary of restraints applied' in text
    assert ('MORE display threshold is unverified' in text) == (more == 2.25)
    assert ('MORE display threshold is unverified' in stream.getvalue()) == (more == 2.25)


def test_fourfold_isor_warns_about_values_and_summary(tmp_path):
    text = probe.micro().replace('CELL .71073 14 15 16 90 90 90',
                                 'CELL .71073 14 14 16 90 90 90')
    text = text.replace('LATT 1', 'LATT 1\nSYMM -y,x,z\nSYMM -x,-y,z\nSYMM y,-x,z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 0 .125', text, flags=re.M)
    r = refinement('ISOR .02 .02 C1\nMORE 3', text=text)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins, r.model.xray_structure)
    tables.show(r.display_rows(), 1)
    out.close()
    output = (tmp_path/'t.lst').read_text()
    assert 'fourfold ISOR values and Summary may differ' in output
    assert 'ISOR U11 C1' in output and 'ISOR U22 C1' in output and 'ISOR U33 C1' in output
    assert 'fourfold ISOR values and Summary may differ' in stream.getvalue()


def test_origin_count_separate_from_summary():
    text = probe.micro().replace('LATT 1', 'LATT -1').replace('UNIT 12', 'UNIT 6')
    r = refinement('DFIX 1.6 C1 C2', text=text)
    rows = r.ls.native_rows.display_rows + r.ls.sadi_rows.display_rows
    assert len(rows) == r.n_restraints == 1
    cycle = r.cycle()
    assert len(cycle.display_rows) + r.n_origin_fixing == cycle.n_restraints == 4
    assert r.n_origin_fixing == 3


def test_overlapping_sadi_groups_keep_original_order_for_suffix():
    r = refinement('SADI .002 C1 C2 C2 C3\nSADI .002 C2 C3 C3 C4')
    lines = listing.restraint_table(r.display_rows(), r.model.ins, 1, 3)
    assert '                        0.1866    0.0020    SAME/SADI C2 C3 C3 C4  etc.' in lines


def test_transitively_merged_sadi_displays_pairs_in_input_order():
    r = refinement('SADI .02 C1 C2 C2 C3\nSADI .02 C2 C3 C3 C4\n'
                   'SADI .02 C3 C4 C3 C5')
    lines = listing.restraint_table(r.display_rows(), r.model.ins, 1, 3)
    assert '                        0.1866    0.0200    SAME/SADI C2 C3 C3 C4  etc.' in lines


@pytest.mark.parametrize('newline', ['\n', '\r\n'])
@pytest.mark.parametrize('reason', ['threshold', 'tie'])
def test_cycle_ambiguity_preserves_other_output(tmp_path, newline, reason):
    r = refinement('DFIX 1.6 .02 C1 C2\nSADI .02 C1 C2 C2 C3 C3 C4')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    out.file.close()
    out.file = open(tmp_path/'t.lst', 'w', encoding='latin-1', newline=newline)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    rows = r.display_rows()
    for i in range(20):
        out.lst_only(' Ordinary line %d' % i)
    tables.show(rows, 1)
    out.lst_only(' GooF before later cycle')
    if reason == 'threshold':
        bad = [dataclasses.replace(rows[0], value=1.66, target=1.6, sigma=.02)]
        warning = 'near the display threshold'
    else:
        sadi = [row for row in rows if row.kind == 'SADI'][:2]
        bad = [dataclasses.replace(row, value=1.0, target=2.0) for row in sadi]
        warning = 'largest SADI deviation is tied'
    tables.show(bad, 2)
    out.lst_only(' Final Structure Factor Calculation')
    tables.show(bad, 3)
    out.lst_only(' GooF after final calculation')
    out.close()
    data = (tmp_path/'t.lst').read_bytes()
    text = data.decode('latin-1').replace('\r\n', '\n')
    assert text.count('Summary of restraints applied') == 3
    assert 'cycle    1' in text and 'cycle    2' in text and 'cycle    3' in text
    assert all(' Ordinary line %d\n' % i in text for i in range(20))
    assert ' GooF before later cycle\n' in text and ' GooF after final calculation\n' in text
    assert text.count(warning) == stream.getvalue().count(warning) == 2
    assert 'Summary of restraints applied' in text.split('Final Structure Factor')[1]
    assert data.count(b'\r\n') == (data.count(b'\n') if newline == '\r\n' else 0)


def test_final_probe_rejects_missing_final_block():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    from probe_restraint_table_final import final_block
    block = ' Summary of restraints applied in cycle    1\n\n Number 1\n\n\n'
    assert final_block(block + ' Final Structure Factor Calculation\n') is None
    assert final_block(block + ' Final Structure Factor Calculation\n' + block) == block
    assert final_block(block) is None


def test_ambiguous_cycle_does_not_disable_later_valid_cycle(tmp_path):
    r = refinement('DFIX 1.6 .02 C1 C2')
    out = job.Listing(tmp_path/'t.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    rows = r.display_rows()
    tables.show([dataclasses.replace(rows[0], value=1.66, target=1.6, sigma=.02)], 1)
    tables.show(rows, 2)
    out.close()
    text = (tmp_path/'t.lst').read_text()
    assert 'Summary of restraints applied in cycle    1' in text
    assert 'Summary of restraints applied in cycle    2' in text


def test_more_policy_names_the_sections_of_a_more_that_was_not_compared():
    from takanawa.shelx import policy
    # the values compared with SHELXL (-2 to 3, 2.5) give no warning of their own (step L-6r)
    for more in ("-2", "-1", "0", "1", "2", "3"):
        r = refinement('MORE %s\nDFIX 1.6 C1 C2' % more)
        assert not any('MORE' in warning and 'changes' in warning
                       for warning in policy.check(r.model.ins).warnings), more
    # each value names the sections it was not compared at (step L-6r, review 5): 1.5 and 4 the parameter table
    # (the restraint tables were compared at them), -3 the restraint tables and the rejected reflections too, 0.5 the
    # sections of MORE 0 as well
    for more, names in (("1.5", ["the table of the parameters", "the lists of the rejected reflections"]),
                        ("4", ["the table of the parameters"]),
                        ("-3", ["the table of the parameters", "the restraint tables", "the lists of the rejected"]),
                        ("0.5", ["the table of the parameters", "the restraint tables", "the lists of the rejected",
                                 "the sections of MORE 0 (the echo of the .ins"])):
        r = refinement('MORE %s\nDFIX 1.6 C1 C2' % more)
        (warning,) = [w for w in policy.check(r.model.ins).warnings if 'changes' in w]
        assert warning.startswith('Warning: MORE %s changes ' % more), warning
        assert all(name in warning for name in names), (more, warning)
        assert 'not compared at for this value' in warning, warning
        if more == "4":     # the restraint tables and the rejected reflections were compared at 4
            assert 'changes the restraint tables' not in warning and 'the lists of the rejected' not in warning, warning
    # 2.5: the parameter table was compared at it, the rejected reflections only at the integers
    r = refinement('MORE 2.5\nDFIX 1.6 C1 C2')
    (warning,) = [w for w in policy.check(r.model.ins).warnings if 'changes' in w]
    assert 'the lists of the rejected reflections' in warning and 'the table of the parameters' not in warning, warning


def test_chiv_format_summary_order_and_threshold(tmp_path):
    r = refinement('CHIV 1 .1 C3\nDFIX 2 .04 C3 C4\nCHIV 0 .2 C3')
    rows = r.display_rows()
    lines = listing.restraint_table(rows, r.model.ins, 1, 3)
    assert '   -0.0110    1.0000   -1.0110    0.1000    CHIV C3 C2 C4 C5' in lines
    assert [line.split()[4] for line in lines if line.rstrip().endswith('C3 C2 C4 C5')] == ['CHIV', 'CHIV']
    assert next(line for line in lines if line.startswith('       Number')).split()[5:7] == ['1', '1']
    assert next(i for i, line in enumerate(lines) if 'DFIX C3 C4' in line) < next(i for i, line in enumerate(lines) if 'CHIV C3' in line)
    chiv = rows[-1]
    near = dataclasses.replace(chiv, value=.6, target=0, sigma=.2)
    out = job.Listing(tmp_path/'chiv.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([near], 1)
    tables.show(rows, 2)
    out.close()
    text = (tmp_path/'chiv.lst').read_text()
    assert 'near the display threshold' in text
    assert 'Summary of restraints applied in cycle    2' in text
    assert 'tables do not list CHIV' not in text
    cycle = r.cycle()
    assert len(cycle.display_rows) + r.n_origin_fixing == cycle.n_restraints


def test_chiv_free_variable_zero_is_nonzero_column():
    r = refinement('CHIV 21.5 .1 C3', probe.micro().replace('FVAR .8', 'FVAR .8 0'))
    row = r.display_rows()[0]
    assert row.target == 0 and not row.zero_target
    lines = listing.restraint_table([row], r.model.ins, 1, 3)
    assert next(line for line in lines if line.startswith('       Number')).split()[5:7] == ['0', '1']


def test_chiv_automatic_symmetry_and_unverified_numbering(tmp_path):
    text = probe.micro().replace('C4 1 0.392857143 0.206666667 0.125000000',
                                 'C4 1 0.607142857 0.793333333 0.875000000')
    r = refinement('CHIV 1 .1 C3', text)
    row = r.display_rows()[0]
    assert 'CHIV C3 C2 C4_$1 C5' in '\n'.join(listing.restraint_table([row], r.model.ins, 1, 3))
    unresolved = dataclasses.replace(row, atoms=tuple(dataclasses.replace(a, symmetry=None)
                                                       for a in row.atoms))
    out = job.Listing(tmp_path/'sym.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([unresolved], 1)
    out.close()
    text = (tmp_path/'sym.lst').read_text()
    assert 'CHIV symmetry numbering is unverified' in text
    assert 'Summary of restraints applied' in text


@pytest.mark.parametrize(('value', 'expected'), [
    (9999.9999, ' 9999.9999'), (10000.0, '10000.0000'),
    (100000.0, '**********'), (-999.9999, ' -999.9999'),
    (-1000.0, '-1000.0000'), (-10000.0, '**********'),
])
def test_restraint_fixed_width(value, expected):
    assert listing._restraint_number(value, 10) == expected


@pytest.mark.parametrize(('value', 'width', 'expected'), [
    (-9999.99996, 10, '**********'),
    (999.99996, 8, '********'),
])
def test_restraint_fixed_width_rounding_overflow(value, width, expected):
    assert listing._restraint_number(value, width) == expected


def test_fixed_width_applies_to_all_restraint_rows():
    r = refinement('DFIX 2 C1 C2\nDANG 2 C3 C4\nSADI .02 C1 C2 C2 C3\nCHIV 1 .1 C3')
    rows = [dataclasses.replace(row, sigma=100000.0) for row in r.display_rows()]
    lines = listing.restraint_table(rows, r.model.ins, 1, 3)
    for kind in ('DFIX', 'DANG', 'SAME/SADI', 'CHIV'):
        assert any('**********    ' + kind in line for line in lines)
    assert '********' in next(line for line in lines if line.startswith(' rms sigma'))


def test_flat_format_summary_order_and_ambiguity(tmp_path):
    r = refinement('MORE 3\nCHIV 1 .1 C3\nFLAT C1 C2 C3 C5 C4\nFLAT C1 C2 C3 C4')
    rows = r.display_rows()
    lines = listing.restraint_table(rows, r.model.ins, 1, 3)
    assert '                        0.2871    0.1000    FLAT C1 C2 C3 C4  etc.' in lines
    assert '                        0.2871    0.1000    FLAT C1 C2 C3 C4' in lines
    assert next(i for i, line in enumerate(lines) if 'FLAT C1' in line) < next(i for i, line in enumerate(lines) if 'CHIV C3' in line)
    assert next(line for line in lines if line.startswith('       Number')).split()[7] == '3'
    assert next(line for line in lines if line.startswith(' rms deviation')).split()[8] == '0.2592'
    out = job.Listing(tmp_path/'flat.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(rows, 1)
    row = next(row for row in rows if row.kind == 'FLAT')
    tables.show([dataclasses.replace(row, flat_values=(row.value, row.value))], 2)
    tables.more = 0
    tables.show([dataclasses.replace(row, value=.30001, flat_values=(.30001,), sigma=.1)], 3)
    out.close()
    text = (tmp_path/'flat.lst').read_text()
    assert 'Summary of restraints applied in cycle    1' in text
    assert 'largest FLAT deviation is tied' in text
    assert 'near the display threshold' in text
    assert 'tables do not list FLAT' not in text


def test_flat_origin_count():
    text = probe.micro().replace('LATT 1', 'LATT -1').replace('UNIT 12', 'UNIT 6')
    r = refinement('FLAT C1 C2 C3 C4 C5\nDFIX 1.6 C1 C2', text=text)
    cycle = r.cycle()
    lines = listing.restraint_table(cycle.display_rows, r.model.ins, 1)
    number = next(line for line in lines if line.startswith('       Number'))
    assert sum(map(int, number.split()[1:])) + r.n_origin_fixing == cycle.n_restraints


def test_flat_summary_rounding_ambiguity_warns_once(tmp_path):
    r = refinement('MORE 3\nFLAT C1 C2 C3 C4')
    row = dataclasses.replace(r.display_rows()[0], value=2.14654935,
                              flat_values=(2.14654935,))
    stream = io.StringIO()
    out = job.Listing(tmp_path/'rounding.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1)
    tables.show([row], 2)
    out.close()
    assert stream.getvalue().count('FLAT summary rounding is unverified') == 2
    assert (tmp_path/'rounding.lst').read_text().count('Summary of restraints applied') == 2


def test_flat_suffix_near_threshold_warns(tmp_path):
    r = refinement('FLAT .1 C1 C2 C3 C5 C4')
    row = dataclasses.replace(r.display_rows()[0], value=.5,
                              flat_values=(.30001, .5), flat_index=1)
    out = job.Listing(tmp_path/'suffix.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1)
    out.close()
    text = (tmp_path/'suffix.lst').read_text()
    assert 'FLAT suffix is near the display threshold' in text
    assert 'Summary of restraints applied' in text


def test_flat_large_volume_format_and_warning(tmp_path):
    r = refinement('MORE 3\nFLAT C1 C2 C3 C4')
    row = dataclasses.replace(r.display_rows()[0], value=1727.1364,
                              flat_values=(1727.1364,))
    lines = listing.restraint_table([row], r.model.ins, 1, 3)
    assert '                     1727.1364    0.1000    FLAT C1 C2 C3 C4' in lines
    assert '********' in next(line for line in lines if line.startswith(' rms deviation'))
    out = job.Listing(tmp_path/'large.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1)
    out.close()
    text = (tmp_path/'large.lst').read_text()
    assert 'large FLAT volume rounding is unverified' in text
    assert 'Summary of restraints applied' in text


@pytest.mark.parametrize(('value', 'reason'), [
    (2.14654935, 'FLAT summary rounding is unverified'),
    (1000.0, 'large FLAT volume rounding is unverified'),
])
def test_hidden_flat_still_checks_summary_ambiguity(tmp_path, value, reason):
    r = refinement('MORE 0\nFLAT 1000 C1 C2 C3 C4')
    row = dataclasses.replace(r.display_rows()[0], value=value,
                              flat_values=(value,), sigma=1000.0)
    lines = listing.restraint_table([row], r.model.ins, 1, 0)
    assert not any('Disagreeable restraints' in line for line in lines)
    assert any('Summary of restraints applied' in line for line in lines)
    out = job.Listing(tmp_path/'hidden.lst', io.StringIO())
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1)
    out.close()
    text = (tmp_path/'hidden.lst').read_text()
    assert reason in text
    assert 'Summary of restraints applied' not in text


def test_sump_rows_order_and_summary():
    from takanawa.restraints import DisplayRow
    r = refinement('DFIX -2 .05 C1 C2\nDFIX 2 .04 C3 C4')
    rows = list(r.display_rows())
    rows += [DisplayRow('SUMP', (), 3, .9, .01, None),
             DisplayRow('SUMP', (), -.2, -.9, .05, None)]
    lines = listing.restraint_table(rows, r.model.ins, 1, 3)
    data = [line for line in lines if '    SUMP' in line and 'ANTIBUMP' not in line or line.endswith(('BUMP C1 C2', 'DFIX C3 C4'))]
    assert data == ['    0.9000    3.0000   -2.1000    0.0100    SUMP',
                    '   -0.9000   -0.2000   -0.7000    0.0500    SUMP',
                    '    1.4500    2.0000   -0.5500    0.0500    BUMP C1 C2',
                    '    1.2668    2.0000   -0.7332    0.0400    DFIX C3 C4']
    assert next(line for line in lines if line.startswith(' rms sigma')).split()[-1] == '0.0361'
    assert next(line for line in lines if line.startswith(' rms deviation')).split()[-1] == '1.5652'


@pytest.mark.parametrize(('more', 'error', 'omitted'), [
    (1, .030049, True), (1, .030052, False),
    (3, .0000049, True), (3, .0000051, False), (3, 0, False),
])
def test_sump_cycle_threshold_omission(tmp_path, more, error, omitted):
    from takanawa.restraints import DisplayRow
    r = refinement('DFIX 1.6 C1 C2')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.more = more
    tables.show([DisplayRow('SUMP', (), 0, error, .01, None)], 1, final=True)
    out.close()
    assert ('deviation is near the display threshold' in stream.getvalue()) == omitted
    assert 'Summary of restraints applied' in (tmp_path/'t.lst').read_text()


@pytest.mark.parametrize(('value', 'omitted'), [(.99844, False), (.9984502, True), (.99846, False)])
def test_sump_rounding_boundary_omits_cycle(tmp_path, value, omitted):
    from takanawa.restraints import DisplayRow
    r = refinement('DFIX 1.6 C1 C2')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.more = 3
    tables.show([DisplayRow('SUMP', (), 1, value, .001, None)], 1, final=True)
    out.close()
    assert ('SUMP rounding is unverified' in stream.getvalue()) == omitted
    assert 'Summary of restraints applied' in (tmp_path/'t.lst').read_text()


def test_similar_adp_display_rows_and_summary():
    r = refinement('ISOR .005 .01 C1 C2\nSIMU .004 .008 2 C1 C2')
    rows = [row for row in r.display_rows() if row.kind in ('SIMU', 'ISOR')]
    assert len(rows) == 18
    assert [row.value for row in rows[-6:]] == pytest.approx(-r.ls.similar_adp_rows.delta[-6:])
    lines = listing.restraint_table(rows, r.model.ins, 1, 3)
    labels = [line.split('    ')[-1] for line in lines if '    SIMU U' in line or '    ISOR U' in line]
    assert labels[:6] == ['SIMU %s C1 C2' % x for x in ('U11', 'U22', 'U33', 'U23', 'U13', 'U12')]
    assert labels[6].endswith('ISOR U11 C2') and labels[12].endswith('ISOR U11 C1')
    assert '       Number       0       0       0       0       0       0       0       0       0       6      12       0' in lines


def test_similar_adp_unverified_pairs_warn_and_show_table(tmp_path):
    r = refinement('SIMU .004 .008 2 C1 C2 C3')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(r.display_rows(), 1)
    tables.show(r.display_rows(), 2)
    out.close()
    assert stream.getvalue().count('SIMU restraint table order may differ') == 1
    assert 'Summary of restraints applied' in (tmp_path/'t.lst').read_text()


def test_simu_pair_partition():
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    assert job._partition_pairs(pairs, range(4)) == [
        (0, 1), (0, 2), (0, 3), (1, 3), (1, 2), (2, 3)]


@pytest.mark.parametrize(('rows', 'omitted'), [
    # the target alone is near a four-decimal boundary (value 1.20003,
    # error -.0345202 are not)
    ([(1.2345502, 1.20003, .01)], True),
    # every printed value away from a boundary; rms deviation .00015182
    ([(0, .0001, .0001), (0, .00019, .0001)], False),
    # only the rms deviation (.00015033) is near a boundary
    ([(0, .00014, .0001), (0, .00016, .0001)], True),
    # only the rms sigma (.00015033) is near a boundary
    ([(0, .002, .00014), (0, .002, .00016)], True),
])
def test_sump_rounding_boundary_fields(tmp_path, rows, omitted):
    from takanawa.restraints import DisplayRow
    r = refinement('DFIX 1.6 C1 C2')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.more = 3
    tables.show([DisplayRow('SUMP', (), target, value, sigma, None)
                 for target, value, sigma in rows], 1, final=True)
    out.close()
    assert ('SUMP rounding is unverified' in stream.getvalue()) == omitted


def test_similar_adp_rounding_omits_table(tmp_path):
    r = refinement('ISOR .005 .01 C1')
    rows = list(r.display_rows())
    rows[0] = dataclasses.replace(rows[0], value=.01235)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(rows, 1)
    out.close()
    assert 'SIMU or ISOR rounding is unverified' in stream.getvalue()


def test_similar_adp_threshold_omits_cycle(tmp_path):
    r = refinement('SIMU .004 .008 2 C1 C2')
    rows = list(r.display_rows())
    rows[0] = dataclasses.replace(rows[0], value=3 * rows[0].sigma + .000001)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(rows, 1)
    out.close()
    assert 'deviation is near the display threshold' in stream.getvalue()
    assert 'Summary of restraints applied' in (tmp_path/'t.lst').read_text()


def test_distance_table_sorts_across_types_by_target_and_sigma():
    r = refinement('DFIX 2.2 .04 C1 C2\nDANG 1.8 .08 C1 C3\n'
                   'DFIX 1.8 .03 C3 C4\nDFIX 1.8 .08 C2 C3')
    lines = listing.restraint_table(r.display_rows(), r.model.ins, 1, 3)
    assert lines[4:10] == [
        '    1.2668    1.8000   -0.5332    0.0300    DFIX C3 C4',
        '    2.5563    1.8000    0.7563    0.0800    DANG C1 C3',
        '    1.4534    1.8000   -0.3466    0.0800    DFIX C2 C3',
        '    1.4500    2.2000   -0.7500    0.0400    DFIX C1 C2', '', '',
    ]
    assert lines[10] == ' Summary of restraints applied in cycle    1'


def test_shared_distance_target_warns_once_and_keeps_table(tmp_path):
    r = refinement('DFIX 1.6 .04 C1 C2\nDANG 1.6 .04 C1 C3')
    stream = io.StringIO()
    out = job.Listing(tmp_path / 't.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(r.display_rows(), 1)
    tables.show(r.display_rows(), 2)
    out.close()
    assert stream.getvalue().count('DFIX and DANG share a target and sigma') == 1
    assert 'Summary of restraints applied' in (tmp_path / 't.lst').read_text()


def test_same_keeps_other_order_warnings(tmp_path):
    r = refinement('DELU C1 C2\nDELU C3 C4\nSIMU C1 C2 C3\nSAME C1 C2 C3')
    stream = io.StringIO()
    out = job.Listing(tmp_path/'same-order.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins, r.model.xray_structure)
    tables.show(r.display_rows(), 1)
    out.flush_early()       # the warnings of the reading are on the terminal after `Read instructions and data`
    out.close()
    assert stream.getvalue().count('DELU/RIGU restraint table order may differ') == 1
    assert stream.getvalue().count('SIMU restraint table order may differ') == 1
    assert 'because the tables do not list SAME yet' not in stream.getvalue()


@pytest.mark.parametrize(('sigma', 'omitted'), [(.010050, True), (.010030, False), (.010070, False)])
@pytest.mark.parametrize('final', [False, True])
def test_rigu_sigma_rounding_guard(tmp_path, sigma, omitted, final):
    r = refinement('MORE 0\nRIGU C1 C2')
    row = next(row for row in r.display_rows() if row.kind == 'RIGU')
    row = dataclasses.replace(row, sigma=sigma, value=.0112)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'rigu-sigma.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1, final=final)
    out.close()
    assert ('RIGU rounding is unverified' in stream.getvalue()) == omitted
    text = (tmp_path/'rigu-sigma.lst').read_text()
    assert ('Summary of restraints applied' in text) == final


@pytest.mark.parametrize(('value', 'omitted'), [(.03004, True), (.02996, True), (.03006, False), (.02994, False)])
@pytest.mark.parametrize('final', [False, True])
def test_rigu_threshold_guard(tmp_path, value, omitted, final):
    r = refinement('MORE 0\nRIGU C1 C2')
    row = next(row for row in r.display_rows() if row.kind == 'RIGU')
    row = dataclasses.replace(row, sigma=.01, value=value)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'rigu-threshold.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1, final=final)
    out.close()
    assert ('RIGU deviation is near the display threshold' in stream.getvalue()) == omitted
    text = (tmp_path/'rigu-threshold.lst').read_text()
    assert ('Summary of restraints applied' in text) == final


@pytest.mark.parametrize(('value', 'near'), [(.3004, True), (.2996, True), (.3006, False), (.2994, False)])
def test_rigu_threshold_at_large_sigma(value, near):
    r = refinement('RIGU C1 C2')
    row = next(row for row in r.display_rows() if row.kind == 'RIGU')
    row = dataclasses.replace(row, sigma=.1, value=value)
    assert job._rigu_near_display_threshold(row) == near


@pytest.mark.parametrize(('rms_sigma', 'omitted'), [(.010050, True), (.010030, False), (.010070, False)])
@pytest.mark.parametrize('final', [False, True])
def test_rigu_rms_sigma_rounding_guard(tmp_path, rms_sigma, omitted, final):
    r = refinement('MORE 0\nRIGU C1 C2')
    row = next(row for row in r.display_rows() if row.kind == 'RIGU')
    other_sigma = (2 * rms_sigma ** 2 - .0095 ** 2) ** .5
    rows = [dataclasses.replace(row, sigma=.0095, value=.0112),
            dataclasses.replace(row, sigma=other_sigma, value=.0112)]
    stream = io.StringIO()
    out = job.Listing(tmp_path/'rigu-rms.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(rows, 1, final=final)
    out.close()
    assert ('RIGU rounding is unverified' in stream.getvalue()) == omitted
    assert ('Summary of restraints applied' in (tmp_path/'rigu-rms.lst').read_text()) == final


def test_same_tied_representative_warns_once_and_keeps_table(tmp_path):
    r = refinement('SADI .02 C1 C2 C2 C3 C3 C4\nSAME C1 C2 C3')
    rows = list(r.display_rows())
    sadi = [i for i, row in enumerate(rows) if row.kind == 'SADI']
    assert len(sadi) >= 2
    for i in sadi:
        rows[i] = dataclasses.replace(rows[i], value=1.0, target=0.0)
    stream = io.StringIO()
    out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins, r.model.xray_structure)
    tables.show(rows, 1)
    tables.show(rows, 2)
    out.close()
    warning = 'SAME restraint table order may differ from SHELXL'
    assert stream.getvalue().count(warning) == 1
    text = (tmp_path/'t.lst').read_text()
    assert text.count(warning) == 1
    assert text.count('Summary of restraints applied') == 2
    assert text.count('SAME/SADI C1 C2 C2 C3') >= 1


def test_same_mixed_with_distance_order_warning_and_omission(tmp_path):
    r = refinement('MORE 3\nDFIX 2 .04 C1 C2\nDANG 2 .04 C2 C3\n'
                   'SADI .02 C1 C2 C2 C3\nSAME C1 C2 C3')
    rows = r.display_rows()
    stream = io.StringIO()
    out = job.Listing(tmp_path/'mixed.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins, r.model.xray_structure)
    tables.show(rows, 1)
    tables.show(rows, 2)
    out.close()
    output = (tmp_path/'mixed.lst').read_text()
    for text in (output, stream.getvalue()):
        assert text.count('DFIX and DANG share a target and sigma') == 1
    assert output.count('Summary of restraints applied') == 2
    assert output.index('DFIX C1 C2') < output.index('DANG C2 C3') < output.index('SAME/SADI')
    assert 'restraint tables omitted' not in output


@pytest.mark.parametrize('more', [None, 0, 1, 2, 3])
def test_warning_position_and_streams(tmp_path, more):
    command = (f'MORE {more}\n' if more is not None else '') + 'DFIX 1.6 .02 C1 C2'
    r = refinement(command)
    row = dataclasses.replace(r.display_rows()[0], value=1.600001 if more == 3 else 1.660001)
    stream = io.StringIO()
    path = tmp_path / 'position.lst'
    out = job.Listing(path, stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row], 1)
    tables.show([row], 2, final=True)
    out.close()
    text = path.read_text()
    warnings = [line for line in text.splitlines() if 'takanawa restraint table cycle' in line]
    assert len(warnings) == 2
    assert all(line.strip().startswith('**') and line.strip().endswith('**') for line in warnings)
    assert [line for line in stream.getvalue().splitlines() if 'takanawa restraint table cycle' in line] == warnings
    summaries = [m.start() for m in re.finditer('Summary of restraints applied', text)]
    tables_at = [m.start() for m in re.finditer('Disagreeable restraints before cycle', text)]
    assert len(tables_at) == 2
    assert len(summaries) == (1 if more == 0 else 2)
    # the last row of a Summary block is ' rms deviation'; the warning comes after the whole block
    deviations = [m.start() for m in re.finditer(r'\n rms deviation ', text)]
    assert len(deviations) == len(summaries)
    if more == 0:
        assert text.index(warnings[0]) < tables_at[0]
    else:
        assert summaries[0] < deviations[0] < text.index(warnings[0]) < tables_at[1]
    assert summaries[-1] < deviations[-1] < text.index(warnings[1])


@pytest.mark.parametrize(('difference', 'expected'), [
    ('symmetry', ('C2_1_$1', 'C2_1_$2')),
    ('residue', ('C2_1', 'C2_2')),
    ('part', ('C2_1^a', 'C2_1^b')),
])
def test_warning_distinguishes_symmetry_residue_and_part(tmp_path, difference, expected):
    r = refinement('MORE 3\nDFIX 1.6 .02 C1 C2')
    row = dataclasses.replace(r.display_rows()[0], value=1.600001)
    ref = row.atoms[1]
    ins = r.model.ins
    ins.atoms[ref.index].residue_number = 1
    ins.atoms.append(dataclasses.replace(ins.atoms[ref.index], residue_number=2))
    refs = {
        'symmetry': (dataclasses.replace(ref, symmetry=1), dataclasses.replace(ref, symmetry=2)),
        'residue': (ref, dataclasses.replace(ref, index=len(ins.atoms)-1)),
        'part': (dataclasses.replace(ref, part=1), dataclasses.replace(ref, part=2)),
    }[difference]
    rows = [dataclasses.replace(row, atoms=(row.atoms[0], item)) for item in refs]
    stream = io.StringIO()
    out = job.Listing(tmp_path/'identities.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(ins)
    tables.show(rows + rows[:1], 1, final=True)
    out.close()
    warning = next(line for line in stream.getvalue().splitlines() if 'takanawa restraint table cycle' in line)
    for name in expected:
        assert warning.count('DFIX C1 ' + name + ' (') == 1
    assert '+1 more' not in warning


@pytest.mark.parametrize('kind', ['SIMU', 'ISOR'])
def test_warning_distinguishes_adp_components(tmp_path, kind):
    r = refinement(f'MORE 3\n{kind} C1 C2')
    original = [row for row in r.display_rows() if row.kind == kind][:6]
    assert len(original) == 6
    rows = [dataclasses.replace(row, value=.000001, target=0, sigma=.02) for row in original]
    stream = io.StringIO()
    out = job.Listing(tmp_path/'components.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(rows, 1, final=True)
    out.close()
    warning = next(line for line in stream.getvalue().splitlines() if 'takanawa restraint table cycle' in line)
    for component in ('U11', 'U22', 'U33'):
        assert f'{kind} {component} ' in warning
    assert '+3 more' in warning


def test_sump_warning_distinguishes_equal_values(tmp_path):
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .60005 .60005')
    r = refinement('MORE 3\nSUMP 1 .02 1 2\nSUMP 1 .02 1 3', text=text)
    stream = io.StringIO()
    path = tmp_path / 'sump.lst'
    out = job.Listing(path, stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show(r.display_rows(), 1, final=True)
    out.close()
    assert sum(line.endswith('    SUMP') and line.strip()[0].isdigit()
               for line in path.read_text().splitlines()) == 2
    warning = stream.getvalue()
    assert 'SUMP [FVAR 2] (value=0.60005 target=1 sigma=0.02)' in warning
    assert 'SUMP [FVAR 3] (value=0.60005 target=1 sigma=0.02)' in warning


def test_warning_distinguishes_rows_with_equal_formatted_values(tmp_path):
    r = refinement('MORE 3\nDFIX 1.6 .02 C1 C2')
    row = dataclasses.replace(r.display_rows()[0], value=1.60000101)
    other = dataclasses.replace(row, value=1.60000102)
    stream = io.StringIO()
    out = job.Listing(tmp_path / 'duplicates.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins)
    tables.show([row, other, row], 1, final=True)
    out.close()
    warning = stream.getvalue()
    assert 'DFIX C1 C2 (value=1.600001 target=1.6 sigma=0.02) [row 1]' in warning
    assert 'DFIX C1 C2 (value=1.600001 target=1.6 sigma=0.02) [row 2]' in warning
    assert '[row 3]' not in warning
