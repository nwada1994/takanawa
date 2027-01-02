import re

import numpy as np
import pytest
from cctbx.array_family import flex

from takanawa import restraints
from test_distance_restraints import refinement, probe


@pytest.mark.parametrize('kind', ['ordinary', 'image', 'special_neighbour'])
def test_independent_volume_derivatives(kind):
    text = probe.micro()
    if kind == 'special_neighbour':
        text = text.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        coordinates = {'C2': (0, .1333333, 0), 'C3': (.1, .1333333, 0),
                       'C4': (.1, .23, 0), 'C5': (.1, .1333333, .09)}
        def shift(match):
            fields = match.group().split()
            if fields[0] in coordinates:
                fields[2:5] = map(str, coordinates[fields[0]])
            return ' '.join(fields)
        text = re.sub(r'^C\d+ 1 [^\n]+', shift, text, flags=re.M)
    if kind == 'image':
        text = text.replace('C4 1 0.392857143 0.206666667 0.125000000',
                            'C4 1 0.607142857 0.793333333 0.875000000')
    r = refinement('CHIV .1 .02 C3', text)
    assert any(ref.operation != 'x,y,z' for ref in r.model.chiv_restraints[0].atoms) == (kind == 'image')
    row = r.ls.chiv_rows.design[0]
    numerical = np.zeros_like(row)
    eps = 1e-7
    for k in range(len(row)):
        step = np.zeros_like(row)
        step[k] = eps
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            values.append(restraints.volume_and_gradient(r.model.xray_structure,
                          r.model.chiv_restraints[0].atoms)[0])
        numerical[k] = (values[0]-values[1])/(2*eps)
    assert row == pytest.approx(numerical, abs=1e-7)


def test_volume_sign_count_and_defaults():
    r = refinement('DEFS .03 .2\nCHIV C3 C3')
    rows = r.ls.chiv_rows
    assert rows.reported_count == 2
    assert rows.display_rows[0].value == pytest.approx(-.011, abs=1e-7)
    assert rows.display_rows[0].sigma == .2
    assert rows.sum_z2 == pytest.approx(2*(.011/.2)**2, rel=1e-5)


@pytest.mark.parametrize('written,target,derivative', [(21.5, 1.05, -1.5), (-21.5, .45, 1.5)])
def test_fvar_target(written, target, derivative):
    r = refinement('CHIV %s .1 C3' % written, probe.micro().replace('FVAR .8', 'FVAR .8 .7'))
    assert r.ls.chiv_rows.display_rows[0].target == pytest.approx(target)
    assert r.ls.chiv_rows.design[0, r.target_scalars[2].parameter.index] == pytest.approx(derivative)


@pytest.mark.parametrize('control', ['FREE C3 C5', 'BIND C3 C1'])
def test_bad_coordination_is_warned_and_ignored(control):
    r = refinement(control + '\nCHIV 1 .1 C3')
    assert r.ls.chiv_rows.reported_count == 0
    assert any('CHIV centre C3 ignored; neighbours: ' in note
               for note in r.model.notes)
    assert any('CHIV centres ignored: 1' in note for note in r.model.notes)


def test_unverified_special_position_is_rejected():
    from takanawa.shelx.insfile import ShelxError
    special = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z').replace(
        'C3 1 0.303571429 0.213333333 0.136250000', 'C3 1 0 0.213333333 0')
    with pytest.raises(ShelxError, match='special-position centre'):
        refinement('CHIV C3', special)


def test_a_part_in_the_structure_does_not_stop_a_centre():
    # the centre and its partners are in PART 1 or PART 0 (tests/unit/test_chiv_residue_rows.py, tests/shelxl/test_chiv_residues.py)
    part = probe.micro().replace('C2 1', 'PART 1\nC2 1')
    r = refinement('CHIV C3', part)
    assert r.ls.chiv_rows.reported_count == 1


def test_atom_names_choose_the_sign():
    text = probe.micro().replace('C2 1', 'TEMP 1').replace('C4 1', 'C2 1').replace('TEMP 1', 'C4 1')
    r = refinement('CHIV C3', text)
    assert r.ls.chiv_rows.display_rows[0].value == pytest.approx(.011, abs=1e-7)
    assert [r.model.ins.atoms[a.index].name for a in r.model.chiv_restraints[0].atoms] == ['C3', 'C2', 'C4', 'C5']


@pytest.mark.parametrize('target', ['22.5', '-22.5', '31.5', '21.5'])
def test_unverified_fvar_targets_are_rejected(target):
    from takanawa.shelx.insfile import ShelxError
    text = probe.micro() if target == '21.5' else probe.micro().replace('FVAR .8', 'FVAR .8 .7 .6')
    with pytest.raises(ShelxError, match='Unverified CHIV free-variable target'):
        refinement('CHIV %s .1 C3' % target, text)


@pytest.mark.parametrize('change', ['duplicate_name', 'different_residue'])
def test_neighbours_are_ordered_by_name_alone(change, monkeypatch):
    # as shelxl does: names only, whatever the residue, and two of the same name stay in the order of the bond table
    from takanawa.shelx import connectivity
    original = connectivity.build
    def build(ins, xs):
        graph = original(ins, xs)
        neighbours = graph.neighbours(2)
        if change == 'duplicate_name':
            ins.atoms[neighbours[0].index].name = ins.atoms[neighbours[1].index].name
        else:
            ins.atoms[neighbours[0].index].residue_number = 12
        return graph
    monkeypatch.setattr(connectivity, 'build', build)
    r = refinement('CHIV C3')
    ins = r.model.ins
    partners = [ref.index for ref in r.model.chiv_restraints[0].atoms[1:]]
    table = [ref.index for ref in original(ins, r.model.xray_structure).neighbours(2)]
    assert partners == sorted(table, key=lambda i: ins.atoms[i].name.upper())
