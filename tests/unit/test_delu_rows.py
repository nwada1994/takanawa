import io
import dataclasses
import numpy as np
import pytest
from cctbx.array_family import flex
from takanawa import job, restraints
from takanawa.shelx.insfile import ShelxError
from test_distance_restraints import refinement, probe


@pytest.mark.parametrize('angles', ['90 90 90', '90 110 90', '110 90 90', '90 90 120', '75 105 80'])
def test_u_derivatives_and_counts(angles):
    text = probe.micro().replace('90 90 90', angles, 1)
    r = refinement('DELU .02 .04 C1 > C5', text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    assert r.ls.delu_rows.reported_count == (10 if angles == '90 90 120' else 8)
    assert {row.group for row in r.ls.delu_rows.display_rows} == {1, 2}
    for item in r.model.delu_restraints:
        value, derivative = restraints.adp_projection(xs, item.atoms)
        assert np.isfinite(value)
        for ref in item.atoms:
            sc = xs.scatterers()[ref.index]
            initial = np.array(sc.u_star)
            for j in range(6):
                perturb = np.zeros(6); perturb[j] = 1e-8
                sc.u_star = tuple(initial + perturb)
                plus = restraints.adp_projection(xs, item.atoms)[0]
                sc.u_star = tuple(initial - perturb)
                minus = restraints.adp_projection(xs, item.atoms)[0]
                sc.u_star = tuple(initial)
                k = xs.parameter_map()[ref.index].u_aniso + j
                assert derivative[k] == pytest.approx((plus-minus)/2e-8, abs=1e-7)
        row = (rp.jacobian_transpose_matching_grad_fc() * flex.double(derivative)).as_numpy_array()
        n = r.model.delu_restraints.index(item)
        assert row == pytest.approx(r.ls.delu_rows.design[n])


def test_defaults_zero_and_selection():
    r = refinement('DEFS .03 .2 .005\nDELU C1 C2 C3')
    assert len(r.model.delu_restraints) == 3
    assert all(item.sigma == .005 for item in r.model.delu_restraints)
    r = refinement('DELU 0 -.02 C1 C2 C3')
    assert {item.sigma for item in r.model.delu_restraints} == {.001, .02}


@pytest.mark.parametrize('command', [
    'DELU', 'DELU\nFLAT C1 C2 C3 C4',
    'DFIX 1.6 C1 C2\nDELU', 'DELU\nSIMU',
])
def test_table_omitted_once_per_reason(tmp_path, command):
    r = refinement(command + '\nSAME C1 C2 C3')
    stream = io.StringIO(); out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out); tables.configure(r.model.ins)
    rows = list(r.display_rows())
    index = next(i for i, row in enumerate(rows) if row.kind == 'DELU')
    rows[index] = dataclasses.replace(rows[index], value=.01235)
    tables.show(rows, 1); tables.show(rows, 2); out.close()
    text = (tmp_path/'t.lst').read_text()
    for listing_text in (text, stream.getvalue()):
        assert listing_text.count('takanawa restraint table cycle') == 2
        assert listing_text.count('DELU rounding is unverified') == 2
    assert text.count('Summary of restraints applied') == 2


@pytest.mark.parametrize('commands', [
    'DELU .02 .04 C1 C2 C3\nDELU .01 .03 C1 C2', 'DELU .01 .03 C1 C2\nDELU .02 .04 C1 C2 C3',
    'DELU .02 .04 C1 C2 C3\nDELU .02 .04 C1 C2 C3'])
def test_a_pair_of_several_delu_is_restrained_once_with_the_smallest_sigma(commands):
    # as shelxl does (docs/findings/restraint-names.md): each pair once, whatever the order of the lines
    r = refinement(commands)
    merged = {tuple(sorted(ref.index for ref in item.atoms)): item.sigma for item in r.model.delu_restraints}
    alone = refinement('DELU .02 .04 C1 C2 C3').model.delu_restraints
    assert sorted(merged) == sorted(tuple(sorted(ref.index for ref in item.atoms)) for item in alone)
    assert len(r.model.delu_restraints) == len(merged)
    first = min(merged)
    assert merged[first] == (.01 if '.01' in commands else .02)


@pytest.mark.parametrize('controls,count', [('FREE C1 C2', 6), ('BIND C1 C6', 10), ('CONN 0 C3', 2)])
def test_connectivity_controls(controls, count):
    r = refinement(controls+'\nDELU C1 > C6')
    assert r.ls.delu_rows.reported_count == count


def test_isotropic_intermediate_removes_paths():
    text = probe.micro().replace('11 0.031000 0.039000 =\n 0.041000 0.004000 0.001000 0.001000', '11 0.04')
    r = refinement('DELU C1 > C5', text=text)
    assert r.ls.delu_rows.reported_count == 2


def centred_on_c1(text):
    """`text` with all its atoms moved so that C1 is on the centre of inversion, with the bonds as they were."""
    import re
    first = [float(v) for v in re.search(r'^C1 1 (\S+) (\S+) (\S+)', text, flags=re.M).groups()]

    def move(match):
        return '%s %s %s %s' % ((match.group(1),) + tuple('%.9f' % (float(v) - first[k])
                                                          for k, v in enumerate(match.groups()[1:])))
    return re.sub(r'^(C\d 1) (\S+) (\S+) (\S+)', move, text, flags=re.M)


def test_a_special_atom_with_no_pair_is_no_obstacle():
    import re
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 0 0', probe.micro(), flags=re.M)
    assert refinement('DELU C1 C2 C3', text=text).ls.delu_rows.reported_count == 1


@pytest.mark.parametrize('form', ['eqiv', 'special', 'special in a PART'])
def test_unverified_forms_rejected(form):
    import re
    text = probe.micro()
    if form == 'eqiv':
        command, reason = 'EQIV $1 -X,-Y,-Z\nDELU C1 C2_$1', 'symmetry reference'
    else:
        text = centred_on_c1(text)
        command, reason = 'DELU C1 C2 C3', 'special position'
        if form.endswith('PART'):
            # two atoms with one on the centre are accepted in PART 0 only (what was compared)
            command, text = 'DELU C1 C2', re.sub(r'^(C1 1)', r'PART 1\n\1', text, flags=re.M)
    with pytest.raises(ShelxError, match=reason):
        refinement(command, text=text)


def test_part_is_accepted():
    # the pairs of the table, with the PART rule of the connectivity (two disordered guests: tests/shelxl/test_residue_restraints.py)
    text = probe.micro().replace('C2 1', 'PART 1\nC2 1')
    r = refinement('DELU C1 C2', text=text)
    assert r.ls.delu_rows.reported_count == 1


@pytest.mark.parametrize(('first', 'second', 'expected'), [
    (.01, .02, .01), (.02, .01, .01), (.01, 0, .001), (0, .01, .001),
])
def test_triangle_uses_smaller_effective_sigma(first, second, expected):
    r = refinement(f'DELU {first} {second} C1 > C5')
    items = {tuple(sorted(ref.index for ref in item.atoms)): item.sigma
             for item in r.model.delu_restraints}
    assert len(items) == 8
    assert all(items[pair] == expected for pair in ((2, 3), (2, 4), (3, 4)))
    assert items[0, 1] == max(abs(first), .001)
    assert items[0, 2] == max(abs(second), .001)


def test_square_two_paths_produce_one_pair():
    r = refinement('FREE C3 C5\nBIND C2 C5\nDELU .01 .02 C2 > C5')
    items = {tuple(sorted(ref.index for ref in item.atoms)): item.sigma
             for item in r.model.delu_restraints}
    assert len(items) == 6
    assert items[1, 3] == items[2, 4] == .02


@pytest.mark.parametrize(('command', 'direct', 'second'), [
    ('DELU -.02 .01 C1 > C5', .02, .01),
    ('DELU .01 -.02 C1 > C5', .01, .02),
])
def test_overlapping_paths_take_smaller_absolute_sigma(command, direct, second):
    # SHELXL 2025/1, out/delu/overlap-sigma/negative_*: C3-C4, C3-C5 and C4-C5 are
    # both bonded and 1,3 pairs and take the smaller of |s1| and |s2|.
    r = refinement(command)
    sigma = {frozenset((i.atoms[0].index, i.atoms[1].index)): i.sigma
             for i in r.model.delu_restraints}
    assert sigma[frozenset((0, 1))] == direct
    assert sigma[frozenset((0, 2))] == second
    for pair in ((2, 3), (2, 4), (3, 4)):
        assert sigma[frozenset(pair)] == .01


def test_adp_pair_order_retains_tail_partition_and_discards_duplicates():
    neighbours = {0: [1], 1: [0, 2, 3], 2: [1, 3], 3: [2, 1]}
    assert job._adp_pair_order([0, 1, 2, 3], neighbours) == [
        (0, 1), (0, 2), (0, 3), (1, 3), (1, 2), (2, 3)]


def test_unverified_multiple_commands_warn_once_but_show_table(tmp_path):
    r = refinement('DELU .01 .02 C1 C2\nDELU .01 .02 C4 C5')
    stream = io.StringIO(); out = job.Listing(tmp_path/'t.lst', stream)
    tables = job._RestraintTables(out)
    tables.configure(r.model.ins, r.model.xray_structure)
    tables.more = 3
    tables.show(r.display_rows(), 1); tables.show(r.display_rows(), 2)
    out.flush_early(); out.close()      # the warnings of the reading are on the terminal after its first line
    for text in (stream.getvalue(), (tmp_path/'t.lst').read_text()):
        assert text.count('order may differ from SHELXL') == 1
    assert 'Summary of restraints applied' in (tmp_path/'t.lst').read_text()


def test_twofold_special_delu_independent_u_derivatives():
    import re
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .1 .133333333 .02', text, flags=re.M)
    r = refinement('DELU C1 C2', text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    rows = r.ls.delu_rows
    assert rows.reported_count == 1
    jac = rp.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    refs = r.model.delu_restraints[0].atoms
    originals = [np.array(xs.scatterers()[ref.index].u_star) for ref in refs]
    for k in range(rows.design.shape[1]):
        directions = [jac[k, xs.parameter_map()[ref.index].u_aniso:][:6] for ref in refs]
        values = []
        for sign in (1, -1):
            for ref, original, direction in zip(refs, originals, directions):
                xs.scatterers()[ref.index].u_star = tuple(original + sign*1e-8*direction)
            values.append(restraints.evaluate_delu(r.model.delu_restraints, xs, rp).delta.copy())
        for ref, original in zip(refs, originals):
            xs.scatterers()[ref.index].u_star = tuple(original)
        assert rows.design[:, k] == pytest.approx(-(values[0]-values[1])/2e-8, abs=2e-7)
