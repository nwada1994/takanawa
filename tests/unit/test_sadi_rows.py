"""Native SADI group and residual behavior."""
import numpy as np
import pytest
from cctbx.array_family import flex
from takanawa import restraints
from takanawa.shelx import insfile
from test_distance_restraints import refinement


@pytest.mark.parametrize('commands,counts', [
    ('SADI C1 C2', [1]),
    ('SADI C1 C2 C2 C3 C3 C4', [3]),
    ('SADI C1 C2 C2 C3\nSADI C3 C4 C4 C5\nSADI C3 C2 C4 C3', [4]),
    ('SADI .02 C1 C2 C2 C3\nSADI .03 C3 C2 C3 C4', [2, 2]),
    ('SADI C1 C2 C2 C1 C2 C3', [2]),
    ('EQIV $1 -x,-y,-z\nEQIV $2 -x,-y,-z\n'
     'SADI C1 C2_$1 C3 C4\nSADI C1 C2_$2 C4 C5', [2, 2]),
])
def test_groups_and_count(commands, counts):
    r = refinement(commands)
    assert sorted(len(g.pairs) for g in r.model.sadi_restraints) == sorted(counts)
    assert r.ls.sadi_rows.reported_count == sum(n*(n-1)//2 for n in counts)
    assert not r.model.restraints_manager.bond_similarity_proxies


def test_separate_weights_and_defs():
    r = refinement('DEFS .03\nSADI C1 C2 C2 C3 C3 C4')
    rows = r.ls.sadi_rows
    assert rows.weights == pytest.approx(np.full(3, 2/(3*.03**2)))
    assert rows.reporting_weights == pytest.approx(np.full(3, 1/.03**2))
    assert rows.sum_z2 == pytest.approx(sum(rows.delta**2)/.03**2)


def test_single_distance_is_not_evaluated():
    r = refinement('SADI .02 C1 C2')
    assert [len(g.pairs) for g in r.model.sadi_restraints] == [1]
    assert r.ls.sadi_rows.reported_count == 0
    assert r.ls.sadi_rows.sum_z2 == 0


@pytest.mark.parametrize('command, keyword', [
    ('SADI .02 C1 C1', 'SADI'), ('SADI C1 C2 C3 C3', 'SADI'), ('DFIX 1.5 C2 C2', 'DFIX'), ('DANG 1.5 C2 C2', 'DFIX')])
def test_an_atom_paired_with_itself_stops_as_in_shelxl(command, keyword):
    with pytest.raises(insfile.ShelxError, match='DUPLICATE ATOMS C. IN %s INSTRUCTION' % keyword):
        refinement(command)


@pytest.mark.parametrize('command', ['SADI 0 C1 C2 C2 C3', 'SADI -.02 C1 C2 C2 C3'])
def test_nonpositive_sigma_rejected(command):
    with pytest.raises(insfile.ShelxError, match='sigma must be positive'):
        refinement(command)


@pytest.mark.parametrize('commands', [
    'SADI C1 C2 C2 C3 C3 C4',
    'EQIV $1 -x,-y,-z\nSADI C1 C2_$1 C2 C3\nSADI C3 C2 C3 C4'])
def test_rows_independent_derivatives(commands):
    r = refinement(commands)
    rows = r.ls.sadi_rows
    numerical = np.zeros_like(rows.design)
    for k in range(rows.design.shape[1]):
        step = np.zeros(rows.design.shape[1]); step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise(); r.reparametrisation.store()
            values.append(restraints.evaluate_equivalent_distances(
                r.model.sadi_restraints, r.model.xray_structure, r.reparametrisation).delta)
        numerical[:, k] = -(values[0]-values[1])/(2e-7)
    assert rows.design == pytest.approx(numerical, abs=1e-7)


def test_part_expansion():
    from test_distance_restraints import probe
    text = probe.micro().replace('UNIT 12', 'UNIT 16')
    text = text.replace('C1 1', 'PART 1\nC1 1').replace(
        'C3 1', 'PART 2\nC1 1 .21 .27 .31 11 .03\nC2 1 .32 .37 .42 11 .04\nPART 0\nC3 1')
    text = probe.shelxl.edited(text, add=['SADI .02 C1 C2 C3 C4'])
    r = refinement(text=text)
    assert len(r.model.sadi_restraints) == 1
    assert len(r.model.sadi_restraints[0].pairs) == 3
    assert r.ls.sadi_rows.reported_count == 3


@pytest.mark.parametrize('suffix', ['LIG', '*'])
def test_residue_expansion_is_one_group(suffix):
    from test_distance_restraints import probe
    text = probe.micro().replace('C1 1', 'RESI 1 LIG\nC1 1').replace(
        'C4 1', 'RESI 2 LIG\nC1 1').replace('C5 1', 'C2 1').replace('C6 1', 'C3 1')
    text = probe.shelxl.edited(text, add=['SADI_%s .02 C1 C2 C2 C3' % suffix])
    r = refinement(text=text)
    assert len(r.model.sadi_restraints) == 1
    assert len(r.model.sadi_restraints[0].pairs) == 4
    assert r.ls.sadi_rows.reported_count == 6


@pytest.mark.parametrize('case', ['special', 'riding_parent'])
def test_constrained_sadi_derivatives(case):
    import re
    from test_distance_restraints import probe
    if case == 'special':
        text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
        command = 'SADI .02 C1 C2 C2 C3'
    else:
        text = probe.survey.probe.ins_text(1)
        text = '\n'.join(line for line in text.splitlines() if not line.startswith(('O2', 'PART')))
        text = text.replace('FVAR 1.0 0.6', 'FVAR .8')+'\n'
        command = 'SADI .2 C3 H3A C2 C3'
    text = probe.shelxl.edited(text, add=[command])
    r = refinement(text=text)
    design = r.ls.sadi_rows.design.copy()
    numerical = np.zeros_like(design)
    for k in range(design.shape[1]):
        step = np.zeros(design.shape[1]); step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise(); r.reparametrisation.store()
            values.append(restraints.evaluate_equivalent_distances(
                r.model.sadi_restraints, r.model.xray_structure, r.reparametrisation).delta)
        numerical[:, k] = -(values[0]-values[1])/(2e-7)
    assert design == pytest.approx(numerical, abs=1e-7)


def test_external_riding_h_derivative_in_tangent_geometry():
    from test_distance_restraints import probe
    text = probe.survey.probe.ins_text(1)
    text = '\n'.join(line for line in text.splitlines() if not line.startswith(('O2', 'PART')))
    text = text.replace('FVAR 1.0 0.6', 'FVAR .8')+'\n'
    text = probe.shelxl.edited(text, add=['SADI .2 O1 H3A O1 C3'])
    r = refinement(text=text)
    row = r.ls.sadi_rows.design[0]
    rp, xs = r.reparametrisation, r.model.xray_structure
    jac = rp.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    pm = xs.parameter_map()
    original = xs.sites_frac().deep_copy()
    pairs = r.model.sadi_restraints[0].pairs
    for k in range(rp.n_independents):
        values = []
        for sign in (1, -1):
            for i, sc in enumerate(xs.scatterers()):
                index = pm[i].site
                direction = jac[k, index:index+3] if index >= 0 else np.zeros(3)
                sc.site = tuple(np.array(original[i])+sign*1e-7*direction)
            values.append(restraints.distance_and_gradient(xs, pairs[0])[0] -
                          restraints.distance_and_gradient(xs, pairs[1])[0])
        assert row[k] == pytest.approx((values[0]-values[1])/(2e-7), abs=1e-7)
    xs.set_sites_frac(original)
