"""SUMP equations, derivatives, and validated input forms."""
import io
import re
import numpy as np
import pytest
from cctbx.array_family import flex
from takanawa import job
from takanawa.shelx import insfile
from test_distance_restraints import probe, refinement


def linked(fvar):
    """The micro with C1 and C2 on fv2 and fv3 (occupancies 21 and 31), so that these
    free variables are refined through the atoms and are not free scalars."""
    text = probe.micro().replace('FVAR .8', 'FVAR ' + fvar)
    return text.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)


@pytest.mark.parametrize('mode', ['scalar', 'positive', 'negative', 'special'])
def test_sump_derivative_and_count(mode):
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
    if mode != 'scalar':
        text = text.replace('11 0.025000', ('-21' if mode == 'negative' else '21') + ' 0.025000', 1)
    if mode == 'special':
        text = text.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
    # scalar: fv2 and fv3 are named by no atom, so one row would fix only -2 fv2 + fv3; the
    # second row (fv3 = .3) makes the pair determined
    extra = ['SUMP -.2 .05 -2 2 1 3'] + (['SUMP .3 .05 1 3'] if mode == 'scalar' else [])
    r = refinement('\n'.join(extra), text)
    rows = r.ls.sump_rows
    assert rows.reported_count == len(extra)
    assert rows.display_rows[0].variables == ((-2., 2), (1., 3))
    assert rows.display_rows[0].value == pytest.approx(-.9)
    row = rows.design[0]
    eps = 1e-7
    for k in range(len(row)):
        step = np.zeros_like(row)
        step[k] = eps
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier * step))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            variables = r.free_variables()
            values.append(-2 * variables[2] + variables[3])
        assert row[k] == pytest.approx((values[0] - values[1]) / (2 * eps), abs=1e-7)


@pytest.mark.parametrize(('sigma', 'effective'), [
    ('0', .0001), ('-.01', .0001), ('.000001', .0001), ('.00005', .0001), ('.0001', .0001),
    ('.0002', .0002), ('.0003', .0003), ('.05', .05)])
def test_sigma_floor(sigma, effective):
    # shelxl: the effective sigma is at least .0001 (docs/findings/sump.md, probe_sump_forms.py)
    r = refinement('SUMP 1 %s 1 2 1 3' % sigma, linked('.8 .6 .3'))
    assert r.ls.sump_rows.display_rows[0].sigma == effective
    assert r.ls.sump_rows.reporting_weights[0] == pytest.approx(1 / effective ** 2)
    # the normal-equation weight: the deviation of .1 gives sigma_eff = max(sigma', .001)
    assert r.ls.sump_rows.weights[0] == pytest.approx(1 / max(effective, .001) ** 2)


@pytest.mark.parametrize(('fvar', 'line', 'value'), [
    ('.8 10.6 .3', 'SUMP 10.9 .01 1 2 1 3', 10.9),        # the occupancy of an atom (fv2)
    ('.8 .6 10.3', 'SUMP 10.9 .01 1 2 1 3', 10.9),        # the other occupancy (fv3)
    ('.8 .6 .3 10.2', 'SUMP 10.9 .01 1 2 1 4', 10.8)])    # named by SUMP only
def test_sump_free_variable_of_ten_or_more_is_a_plain_number(fvar, line, value):
    # a small deviation: shelxl agrees with the plain number to convergence (out/sump/forms/ten_ls30,
    # which is the SUMP-only fv4), and in the L.S. 0 statistics for an atom's occupancy (ten_ls0 is
    # also SUMP-only; the atom form, fv2 or fv3 of 10 or more, is checked at L.S. 0 only, out/sump/
    # forms/h1_fixed_atom_ls0; to convergence see docs/findings/sump.md, the section on 10 or more)
    r = refinement(line, linked(fvar))
    assert r.ls.sump_rows.display_rows[0].value == pytest.approx(value)


@pytest.mark.parametrize(('fvar', 'line', 'sigma', 'delta', 'effective'), [
    ('.8 .6 .3 .2', 'SUMP .2 .01 1 4', .01, 0., .01),                # no deviation
    ('.8 .6 .3 .2', 'SUMP .2 .00005 1 4', .0001, 0., .0001),         # no deviation, sigma floor
    ('.8 .6 .3 .2', 'SUMP .5 .01 1 4', .01, .3, .01),                # |delta| < 100 sigma
    ('.8 .6 .3 .2', 'SUMP .3 .0001 1 4', .0001, .1, .001),           # |delta| > 100 sigma
    ('.8 .6 .3 .2', 'SUMP .25 .0005 1 4', .0005, .05, .0005),        # |delta| = 100 sigma
    ('.8 .6 .3 .2', 'SUMP 2 .01 1 4', .01, 1.8, .018),               # |delta| of 1 or more
    ('.8 .6 .3 .2', 'SUMP -1 .01 1 4', .01, -1.2, .012),
    ('.8 .6 .3 .5', 'SUMP 1.5 .01 1 4', .01, 1., .01),
    ('.8 .6 .3 .2', 'SUMP .21 .0001 .05 4', .0001, .2, .002),        # the coefficient is in delta
    ('.8 .6 .3 .9', 'SUMP .4 .01 2 4', .01, -1.4, .014),             # coefficient 2, negative delta
    ('.8 .6 .3 .9', 'SUMP .2 .005 1 4', .005, -.7, .007),
    ('.8 .6 .3 .2', 'SUMP .3 .000001 1 4', .0001, .1, .001),         # the floor, then the deviation
    ('.8 10.6 .3', 'SUMP 1 .01 1 2 1 3', .01, -9.9, .099)])          # out/sump/forms/h1_fixed_atom_ls3
def test_sump_normal_equation_weight(fvar, line, sigma, delta, effective):
    # shelxl: sigma_eff = max(max(sigma, .0001), |delta| / 100) in the normal equations
    # (out/sump/sigma-rule, docs/findings/sump.md); the restraint statistics keep 1 / sigma'^2
    r = refinement(line, linked(fvar))
    rows = r.ls.sump_rows
    assert rows.delta[0] == pytest.approx(delta, abs=1e-9)
    assert rows.weights[0] == pytest.approx(1 / effective ** 2, rel=1e-9)
    assert rows.reporting_weights[0] == pytest.approx(1 / sigma ** 2, rel=1e-9)
    assert rows.sum_z2 == pytest.approx((delta / sigma) ** 2, rel=1e-9)
    assert rows.display_rows[0].sigma == sigma


def test_sump_statistics_use_the_plain_sigma_and_other_rows_are_unchanged():
    r = refinement('SUMP .3 .0001 1 4\nDFIX 1.6 .02 C1 C2', linked('.8 .6 .3 .2'))
    assert r.ls.sump_rows.reporting_weights[0] == pytest.approx(1e8)
    assert r.ls.sump_rows.weights[0] == pytest.approx(1e6)
    native = r.ls.native_rows
    assert native.reporting_weights[0] == pytest.approx(1 / .02 ** 2)
    assert native.weights[0] == pytest.approx(1 / .02 ** 2)
    assert r.ls.restraint_R == pytest.approx(r.ls.sump_rows.sum_z2 + native.sum_z2)


@pytest.mark.parametrize('line', ['SUMP 15 .01 1 2 1 3', 'SUMP 1 .01 15 2 1 3',
                                  'SUMP 1 .01 -21.5 2 1 3'])
def test_sump_target_or_coefficient_of_fifteen_or_more_is_rejected(line):
    # 15 and more is read as a coded free-variable reference in DFIX; not verified for SUMP
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
    with pytest.raises(insfile.ShelxError, match='15 or more'):
        refinement(line, text)


@pytest.mark.parametrize('line', ['SUMP 1 .01 1 2 1 2', 'SUMP 1 .01 1 1',
                                  'SUMP 1 .01 1 9', 'SUMP 1 .01 1 2 C1',
                                  'SUMP 1 .01 0 2', 'SUMP 1 .01 1 2.5',
                                  'SUMP 1 1 2 1 3', 'SUMP_1 1 .01 1 2 1 3'])
def test_reject_unverified(line):
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
    with pytest.raises(insfile.ShelxError):
        refinement(line, text)


def test_free_variables_that_one_sum_fixes_are_rejected():
    # fv4 and fv5 are used by no atom: the one row fixes only fv4 + fv5, so their su is undefined
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3 .2 .2')
    with pytest.raises(ValueError, match='not determined'):
        refinement('SUMP 1 .01 1 4 1 5', text)


def test_sump_only_free_variable_fixed_by_its_row_is_accepted():
    # the form compared with shelxl: fv4 = 1.05 - fv2 - fv3 is fixed by its row, and has a su
    r = refinement('SUMP 1.05 .05 1 2 1 3 1 4', linked('.8 .6 .3 .2'))
    assert r.free_variable_su()[4] > 0


def test_distance_target_free_variable_is_accepted():
    # DFIX 21.5 with fv2 named by no atom: the target is 1.5 fv2, fixed by the data-free row
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .7')
    r = refinement('DFIX 21.5 .02 C1 C2', text)
    assert r.free_variable_su()[2] > 0


@pytest.mark.parametrize('line', ['SUMP .2 .01 1 4\nDFIX 41.6 .02 C1 C2',
                                  'SUMP 1 .01 1 2 1 3\nDFIX 21.5 .02 C1 C2'])
def test_sump_term_that_a_distance_target_also_names_is_rejected(line):
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3 .2')
    with pytest.raises(ValueError, match='both a SUMP term'):
        refinement(line, text)


def test_sump_row_with_no_refined_occupancy_is_rejected():
    # C1 (21) inside AFIX 1 ... AFIX 0: its occupancy is not refined (and fv2 has no derivative)
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
    text = text.replace('11 0.025000', '21 0.025000', 1).replace('11 0.028000', '31 0.028000', 1)
    lines = text.splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith('C1 '))
    lines.insert(i, 'AFIX 1')
    lines.insert(i + 3, 'AFIX 0')
    text = '\n'.join(lines) + '\n'
    with pytest.raises(ValueError, match='FVAR 2.*not refined'):
        refinement('SUMP .6 .01 1 2', text)
    # fv3 still has a derivative, but the fv2 term would count without moving: rejected too
    with pytest.raises(ValueError, match='FVAR 2.*not refined'):
        refinement('SUMP 1 .01 1 2 1 3', text)


def shared_occupancy(fixed):
    """C1 and C3 both on fv2 (21); `fixed` names the atom that AFIX 1 ... AFIX 0 encloses, or None."""
    text = probe.micro().replace('FVAR .8', 'FVAR .8 .6 .3')
    for label in ('C1', 'C3'):
        text = re.sub(r'^(%s 1 \S+ \S+ \S+) 11' % label, r'\1 21', text, flags=re.M)
    lines = text.splitlines()
    if fixed:
        i = next(k for k, line in enumerate(lines) if line.startswith(fixed + ' '))
        lines.insert(i, 'AFIX 1')
        lines.insert(i + 3, 'AFIX 0')
    return '\n'.join(lines) + '\n'


@pytest.mark.parametrize('fixed', ['C1', 'C3'])
def test_sump_free_variable_with_one_unrefined_occupancy_is_rejected(fixed):
    # whichever of the two atoms comes first, main takes it as the reference of fv2: the result
    # must not depend on the order of the atoms
    with pytest.raises(ValueError, match='occupancy of C[13] is not refined'):
        refinement('SUMP .6 .01 1 2', shared_occupancy(fixed))


def test_sump_free_variable_with_all_occupancies_refined_is_accepted():
    r = refinement('SUMP .6 .01 1 2', shared_occupancy(None))
    assert r.ls.sump_rows.display_rows[0].value == pytest.approx(.6)


@pytest.mark.parametrize('instructions', [
    'SUMP 1 .01 1 2 1 3\nDELU C1 C2 C3',
    'DELU C1 C2 C3\nSUMP 1 .01 1 2 1 3\nSIMU',
])
def test_sump_and_delu_omit_tables_once_each(tmp_path, instructions):
    from takanawa.restraints import DisplayRow
    ins = insfile.read(probe.micro().replace('HKLF 4', instructions + '\nSAME C1 C2 C3\nHKLF 4'))
    stream = io.StringIO()
    out = job.Listing(tmp_path / 't.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(ins)
    delu = [DisplayRow('DELU', (), 0, .01235, .01, None)]
    sump = [DisplayRow('SUMP', (), 1, .9984502, .001, None)]
    for cycle, rows in enumerate((delu, sump, delu, sump), 1):
        tables.show(rows, cycle)
    out.close()
    text = (tmp_path / 't.lst').read_text()
    for output in (text, stream.getvalue()):
        assert output.count('takanawa restraint table cycle') == 4
        assert output.count('DELU rounding is unverified') == 2
        assert output.count('SUMP rounding is unverified') == 2
    assert text.count('Summary of restraints applied') == 4
