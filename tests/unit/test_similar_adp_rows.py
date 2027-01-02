"""Selection, parameter defaults and numerical weights for SIMU and ISOR."""
import numpy as np
import pytest
from takanawa.shelx import build, insfile
from test_connectivity import HEADER, ATOMS


def model(commands, atoms=ATOMS):
    return build.build(HEADER + commands + '\n' + atoms + 'HKLF 4\nEND\n')


def test_distance_selection_and_sigma():
    wide = model('SIMU .004 .008 2 C1 > C5').similar_adp_restraints
    narrow = model('SIMU .004 .008 1.4 C1 > C5').similar_adp_restraints
    assert len(wide) == 4 and len(narrow) == 1
    pair, = [r for r in wide if {a.index for a in r.atoms} == {0, 1}]
    assert pair.sigma == .008


def test_isor_isotropic_atom_is_ignored():
    atoms = ATOMS.replace('C2 1 0.246428571 0.133333333 0.125000000 11 .03 .04 =\n .05 .001 .002 .003',
                          'C2 1 0.246428571 0.133333333 0.125000000 11 .035')
    assert model('ISOR .01 C2', atoms).similar_adp_restraints == ()
    assert len(model('SIMU .01 .02 2 C1 C2', atoms).similar_adp_restraints) == 1


def test_defaults_and_overlap():
    rows = model('DEFS .03 .2 .005 .06\nSIMU C1 C2\nSIMU .01 .02 2 C1 C2').similar_adp_restraints
    assert len(rows) == 1 and rows[0].sigma == .02
    assert model('ISOR 0 0 C2').similar_adp_restraints == ()


def test_negative_and_symmetry_rejected():
    with pytest.raises(insfile.ShelxError, match=r'SIMU s -0\.01 must not be negative'):
        model('SIMU -.01 .02 2 C1 C2')
    with pytest.raises(insfile.ShelxError, match='Unverified ADP symmetry'):
        model('EQIV $1 -X,-Y,-Z\nISOR .01 C1_$1')


@pytest.mark.parametrize(('command', 'message'), [
    ('SIMU .00005 .01 2 C1 C2', r'SIMU s 5e-05 is below \.0001'),
    ('SIMU .01 .00005 2 C1 C2', r'SIMU st 5e-05 is below \.0001'),
    ('SIMU 0 .01 2 C1 C2', 'SIMU s 0 must be positive'),
    ('SIMU .01 0 2 C1 C2', 'SIMU st 0 must be positive'),
    ('SIMU .01 -.01 2 C1 C2', r'SIMU st -0\.01 must not be negative'),
    ('ISOR .00005 .01 C1', r'ISOR s 5e-05 is below \.0001'),
    ('ISOR .01 .00005 C1', r'ISOR st 5e-05 is below \.0001'),
    ('ISOR -.01 .01 C1', r'ISOR s -0\.01 must not be negative'),
    ('ISOR .01 -.01 C1', r'ISOR st -0\.01 must not be negative'),
    ('SIMU .01 .02 0 C1 C2', 'SIMU dmax 0 must be positive'),
    ('SIMU .01 .02 -2 C1 C2', 'SIMU dmax -2 must be positive'),
])
def test_invalid_sigmas_rejected_even_when_unused(command, message):
    with pytest.raises(insfile.ShelxError, match=message):
        model(command)


def test_sigma_boundary_and_isor_zero():
    assert model('SIMU .0001 .0001 2 C1 C2').similar_adp_restraints[0].sigma == .0001
    assert model('ISOR .0001 .0001 C1').similar_adp_restraints[0].sigma == .0001
    assert model('ISOR 0 0 C1').similar_adp_restraints == ()


def test_no_cap_in_similar_adp_weights():
    from takanawa import restraints
    from test_distance_restraints import refinement
    r = refinement('SIMU .0001 .0001 2 C1 C2\nISOR .0001 .0001 C3')
    rows = r.ls.similar_adp_rows
    assert rows.reported_count == 12
    assert np.all(rows.weights == pytest.approx(1e8))
    assert np.array_equal(rows.weights, rows.reporting_weights)


def test_defs_and_omitted_arguments():
    from takanawa.shelx import restraints as source
    with pytest.raises(insfile.ShelxError):
        model('DEFS .02 .1 .01 .00005\nSIMU')
    m = model('DEFS .02 .1 .01 .00005\nISOR')
    instruction, = [i for i in source.read_instructions(m.ins) if i.keyword == 'ISOR']
    assert instruction.parameters == pytest.approx((.1, .2))
    for s in (.001, .0001):
        m = model(f'SIMU {s}')
        instruction, = [i for i in source.read_instructions(m.ins) if i.keyword == 'SIMU']
        assert instruction.parameters == pytest.approx((s, 2*s, 2.))


@pytest.mark.parametrize('angles', ['75 105 80', '90 110 90'])
@pytest.mark.parametrize('mixed', ['', 'C1', 'C2'])
@pytest.mark.parametrize('kind', ['SIMU', 'ISOR'])
def test_independent_similar_adp_derivatives(angles, mixed, kind):
    from cctbx.array_family import flex
    from takanawa import restraints
    from test_distance_restraints import refinement, probe

    text = probe.micro().replace('90 90 90', angles, 1)
    if mixed:
        import re
        text = re.sub(r'(?m)^(%s 1 \S+ \S+ \S+ 11) .*=\n.*$' % mixed, r'\1 0.04', text)
    command = 'SIMU .01 .02 2 C1 C2' if kind == 'SIMU' else 'ISOR .01 .02 C1 C2'
    r = refinement(command, text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    compiled = r.model.similar_adp_restraints
    rows = restraints.evaluate_similar_adp(compiled, xs, rp)
    assert rows.reported_count == (6 if kind == 'SIMU' or mixed else 12)
    numerical = np.zeros_like(rows.design)
    eps = 1e-7
    for k in range(rows.design.shape[1]):
        step = np.zeros(rows.design.shape[1]); step[k] = eps
        values = []
        for multiplier in (1, -2, 1):
            rp.apply_shifts(flex.double(multiplier*step))
            rp.linearise(); rp.store()
            values.append(-restraints.evaluate_similar_adp(compiled, xs, rp).delta)
        numerical[:, k] = (values[0] - values[1])/(2*eps)
    if kind == 'SIMU' and mixed == 'C1':
        # the isotropic atom comes first: the values of U12, U13 and U23 have its U, their derivatives the isotropic tensor, as
        # shelxl's (docs/findings/simu-isor.md)
        from cctbx import adptbx
        column, = [k for k in range(numerical.shape[1]) if np.allclose(numerical[:, k], 1., atol=1e-6)]
        cell = xs.unit_cell()
        assert rows.design[:, column] == pytest.approx(adptbx.u_star_as_u_cif(cell, adptbx.u_iso_as_u_star(cell, 1.)), abs=1e-12)
        numerical[:, column] = rows.design[:, column]
    assert rows.design == pytest.approx(numerical, abs=1e-7)


def test_triclinic_isor_values_and_boundary_sigma():
    from test_distance_restraints import refinement, probe
    text = probe.micro().replace('90 90 90', '75 105 80', 1)
    automatic = refinement('ISOR .02 .04 C5', text=text).ls.similar_adp_rows
    explicit = refinement('BIND C4 C5\nISOR .02 .04 C5', text=text).ls.similar_adp_rows
    # From the direct-cell metric, Ueq = trace(Ucart)/3 = .047150391418...;
    # a_i*a*_i = sin(angle_i)/(V/abc). The isotropic
    # Ucif off-diagonals are Ueq times the reciprocal-angle cosines.
    expected = [.010150391417544, .004150391417544, .010150391417544,
                -.015160667104225, .016056506800529, -.021056506800529]
    assert explicit.reported_count == automatic.reported_count == 6
    assert explicit.delta == pytest.approx(expected, abs=1e-11)
    assert automatic.delta == pytest.approx(explicit.delta, abs=1e-15)
    assert automatic.design == pytest.approx(explicit.design, abs=1e-12)
    assert automatic.weights == pytest.approx(np.full(6, 1/.04**2))
    assert explicit.weights == pytest.approx(np.full(6, 1/.02**2))


@pytest.mark.parametrize(('symmetry', 'site'), [
    ('SYMM -x,y,-z', '0 .133333333 0'),
    ('', '0 0 0'),
    ('SYMM x,-y,z', '.142857143 0 .125'),
    ('SYMM -y,x,z\nSYMM -x,-y,z\nSYMM y,-x,z', '0 0 .125'),
])
def test_special_position_isor_independent_derivatives(symmetry, site):
    import re
    from cctbx.array_family import flex
    from takanawa import restraints
    from test_distance_restraints import refinement, probe

    text = probe.micro().replace('LATT 1', 'LATT 1\n' + symmetry)
    if '-y,x,z' in symmetry:
        text = text.replace('CELL .71073 14 15 16', 'CELL .71073 14 14 16')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', lambda m: m[1] + ' ' + site, text, flags=re.M)
    r = refinement('ISOR .02 .02 C1', text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    assert len(xs.site_symmetry_table().get(0).matrices()) > 1
    compiled = r.model.similar_adp_restraints
    rows = restraints.evaluate_similar_adp(compiled, xs, rp)
    assert rows.reported_count == 6
    numerical = np.zeros_like(rows.design)
    eps = 1e-7
    for k in range(rows.design.shape[1]):
        step = np.zeros(rows.design.shape[1]); step[k] = eps
        values = []
        for multiplier in (1, -2, 1):
            rp.apply_shifts(flex.double(multiplier * step))
            rp.linearise(); rp.store()
            values.append(-restraints.evaluate_similar_adp(compiled, xs, rp).delta)
        numerical[:, k] = (values[0] - values[1]) / (2 * eps)
    assert rows.design == pytest.approx(numerical, abs=1e-7)


def near_c1(text):
    """`text` of special_text with C2 moved to within 1.5 A of C1 on the axis, so that they are a pair of SIMU."""
    import re
    return re.sub(r'(?m)^(C2 1) \S+ \S+ \S+', r'\1 .100000 .133333333 .020000', text)


def test_unverified_special_position_reports_instruction_and_atom():
    from takanawa.shelx import build
    text = near_c1(special_text('SYMM -x,y,-z', '0 .133333333 0', 2))
    with pytest.raises(insfile.ShelxError, match='SIMU special position for C1'):
        build.build(text.replace('L.S. 1', 'L.S. 1\nSIMU .01 .02 3 C1 C2'))
    with pytest.raises(insfile.ShelxError, match='ISOR special position for C1'):
        build.build(special_text('SYMM -x,y,-z', '0 .133333333 0', -1).replace('L.S. 1', 'L.S. 1\nISOR C1'))


def test_a_special_atom_in_no_simu_pair_is_no_obstacle():
    from takanawa.shelx import build
    text = special_text('SYMM -x,y,-z', '0 .133333333 0', 2)
    model = build.build(text.replace('L.S. 1', 'L.S. 1\nSIMU .01 .02 1.7 C1 C2 C3 C4'))
    assert all('C1' != model.ins.atoms[ref.index].name for item in model.similar_adp_restraints for ref in item.atoms)


@pytest.mark.parametrize('symmetry,site', [
    ('SYMM -x,y,-z', '0 .133333333 0'),
    ('', '0 0 0'),
])
def test_simu_special_position_derivatives(symmetry, site):
    import re
    from cctbx.array_family import flex
    from takanawa import restraints
    from test_distance_restraints import refinement, probe
    text = probe.micro().replace('LATT 1', 'LATT 1\n' + symmetry)
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 .100000 .133333333 .020000', text, flags=re.M)
    r = refinement('SIMU .01 .02 3 C1 C2', text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    compiled = r.model.similar_adp_restraints
    rows = restraints.evaluate_similar_adp(compiled, xs, rp)
    assert rows.reported_count == 6
    numerical = np.zeros_like(rows.design)
    for k in range(rows.design.shape[1]):
        step = np.zeros(rows.design.shape[1]); step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            rp.apply_shifts(flex.double(multiplier * step))
            rp.linearise(); rp.store()
            values.append(-restraints.evaluate_similar_adp(compiled, xs, rp).delta)
        numerical[:, k] = (values[0] - values[1]) / 2e-7
    assert rows.design == pytest.approx(numerical, abs=1e-7)


def test_two_special_atoms_in_simu_pair_in_part_0():
    # compared with shelxl (docs/findings/macromolecules.md)
    import re
    from test_distance_restraints import refinement, probe
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = re.sub(r'^(C2 1) \S+ \S+ \S+', r'\1 0 .233333333 0', text, flags=re.M)
    assert refinement('SIMU .01 .02 3 C1 C2', text=text).model.similar_adp_restraints


def special_text(symmetry, site, part=0, isotropic=False, cell=None):
    """The micro framework with the symmetry `symmetry` (a SYMM line, or none) and C1 at `site`, in PART `part`, isotropic or not."""
    import re
    from test_distance_restraints import probe
    text = probe.micro().replace('LATT 1', 'LATT 1\n' + symmetry)
    if cell:
        text = text.replace('CELL .71073 14 15 16 90 90 90', 'CELL .71073 ' + cell)
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 ' + site, text, flags=re.M)
    if isotropic:
        text = re.sub(r'(?m)^(C1 1 \S+ \S+ \S+ 11) .*=\n.*$', r'\1 .035', text)
    if part:
        text = text.replace('C1 1 ', 'PART %d\nC1 1 ' % part, 1).replace('C2 1 ', 'PART 0\nC2 1 ', 1)
    return text


@pytest.mark.parametrize('part', [0, 1, 2, 3, 7])
def test_twofold_isor_takes_any_positive_part(part):
    """An anisotropic atom on a two-fold axis: PART 0 and 1 were compared with shelxl, and 2, 3 and 7 with them
    (docs/findings/cif-inputs.md, 2.2)."""
    from takanawa.shelx import build
    text = special_text('SYMM -x,y,-z', '0 .133333333 0', part)
    compiled = build.build(text.replace('L.S. 1', 'L.S. 1\nISOR C1')).similar_adp_restraints
    assert [r.kind for r in compiled] == ['ISOR'] and compiled[0].atoms[0].part == part


@pytest.mark.parametrize('symmetry,site', [('SYMM x,-y,z', '.1 0 .2'), ('', '0 0 0')], ids=['mirror', 'centre'])
@pytest.mark.parametrize('part', [1, 2])
def test_anisotropic_isor_at_a_mirror_or_a_centre_in_a_part_is_rejected(symmetry, site, part):
    """Only PART 0 was compared there: the PART that was not checked names the atom."""
    from takanawa.shelx import build
    text = special_text(symmetry, site, part)
    with pytest.raises(insfile.ShelxError, match='ISOR special position for C1'):
        build.build(text.replace('L.S. 1', 'L.S. 1\nISOR C1'))


def test_twofold_isor_in_a_negative_part_is_rejected():
    from takanawa.shelx import build
    text = special_text('SYMM -x,y,-z', '0 .133333333 0', -1)
    with pytest.raises(insfile.ShelxError, match='ISOR special position for C1'):
        build.build(text.replace('L.S. 1', 'L.S. 1\nISOR C1'))


@pytest.mark.parametrize('symmetry,site,part,cell', [
    ('SYMM -x,y,-z', '0 .133333333 0', 2, None),                      # a two-fold axis, PART 2
    ('SYMM x,-y,z', '.1 0 .2', 1, None),                              # a mirror, PART 1
    ('', '0 0 0', 3, None),                                           # a centre, PART 3
    ('SYMM -y,x-y,z', '0 0 .125', 2, '14 14 16 90 90 120'),           # a three-fold axis, PART 2
    ('SYMM x,-y,z', '.1 0 .2', 0, None),
], ids=['axis', 'mirror', 'centre', 'threefold', 'mirror-part-0'])
def test_isor_of_an_isotropic_atom_at_a_special_position_makes_no_row(symmetry, site, part, cell):
    """An isotropic atom has no ISOR row (shelxl, docs/findings/cif-inputs.md, 2.2): whatever the position and the PART, it is no reason
    for an error."""
    from takanawa.shelx import build
    text = special_text(symmetry, site, part, isotropic=True, cell=cell)
    assert build.build(text.replace('L.S. 1', 'L.S. 1\nISOR C1')).similar_adp_restraints == ()


def test_simu_of_an_isotropic_atom_at_a_special_position_in_a_part_is_still_rejected():
    """Only PART 0 was compared."""
    from takanawa.shelx import build
    text = near_c1(special_text('SYMM -x,y,-z', '0 .133333333 0', 2, isotropic=True))
    with pytest.raises(insfile.ShelxError, match='SIMU special position for C1'):
        build.build(text.replace('L.S. 1', 'L.S. 1\nSIMU .01 .02 3 C1 C2'))


def test_threefold_isor():
    # compared with shelxl (docs/findings/macromolecules.md)
    import re
    from test_distance_restraints import refinement, probe
    text = probe.micro().replace('CELL .71073 14 15 16 90 90 90',
                                 'CELL .71073 14 14 16 90 90 120')
    text = text.replace('LATT 1', 'LATT 1\nSYMM -y,x-y,z')
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 0 .125', text, flags=re.M)
    assert [r.kind for r in refinement('ISOR C1', text=text).model.similar_adp_restraints] == ['ISOR']


@pytest.mark.parametrize('isotropic,names', [((), 6), (('C1',), 6), (('C1', 'C2'), 1)])
def test_two_isotropic_atoms_have_one_row_and_a_mixed_pair_six(isotropic, names):
    """`SIMU Uiso C1 C2` in shelxl's table; U11 to U12 as soon as one of the two is anisotropic (tests/shelxl/test_simu_isor.py)."""
    import re
    from takanawa import restraints
    from test_distance_restraints import refinement
    import probe_restraints_survey as survey
    text = survey.micro()
    for k, name in enumerate(isotropic):
        text = re.sub(r'(?m)^(%s 1 \S+ \S+ \S+ 11) .*=\n.*$' % name, r'\1 %.3f' % (.03 + .01 * k), text)
    r = refinement('SIMU .02 .04 2 C1 C2', text=text)
    rows = r.ls.similar_adp_rows
    display = rows.display_rows
    assert rows.reported_count == names and len(display) == names
    labels = [restraints.ADP_COMPONENTS[row.group] for row in display]
    if names == 1:
        assert labels == ['Uiso'] and display[0].value == pytest.approx(-.01)
        derivatives = np.asarray(rows.design)[0]
        assert sorted(derivatives[derivatives != 0]) == pytest.approx([-1, 1])
    else:
        assert labels == ['U11', 'U22', 'U33', 'U12', 'U13', 'U23']
