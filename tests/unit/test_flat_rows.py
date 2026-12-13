import numpy as np
import pytest
from cctbx.array_family import flex
from takanawa import restraints
from takanawa.shelx.insfile import ShelxError
from test_distance_restraints import refinement, probe


@pytest.mark.parametrize('command,count', [
    ('FLAT C1 C2 C3', 0), ('FLAT C1 C2 C3 C4', 1),
    ('FLAT C1 C2 C3 C4 C5', 2), ('FLAT C5 C3 C1 C4 C2 C6', 3),
    ('FLAT C1 C1 C3 C4 C5', 2),
])
def test_count_and_derivatives(command, count):
    r = refinement(command)
    rows = r.ls.flat_rows
    assert rows.reported_count == count
    refs = r.model.flat_restraints[0].atoms
    for i, atom in enumerate(refs[3:]):
        atoms = refs[:3] + (atom,)
        numerical = np.zeros(rows.design.shape[1])
        for k in range(len(numerical)):
            step = np.zeros_like(numerical)
            step[k] = 1e-7
            values = []
            for multiplier in (1, -2, 1):
                r.reparametrisation.apply_shifts(flex.double(multiplier*step))
                r.reparametrisation.linearise()
                r.reparametrisation.store()
                values.append(restraints.volume_and_gradient(r.model.xray_structure, atoms)[0])
            numerical[k] = (values[0]-values[1])/2e-7
        assert rows.design[i] == pytest.approx(numerical, abs=1e-7)


def test_sigma_display_and_duplicate():
    r = refinement('DEFS .03 .2\nFLAT C1 C2 C3 C4 C5\nFLAT -.1 C1 C2 C3 C4 C5')
    rows = r.ls.flat_rows
    assert rows.reported_count == 4
    assert [d.sigma for d in rows.display_rows] == [.2, .0001]
    assert abs(rows.display_rows[0].value) == pytest.approx(.2871, abs=1e-5)
    assert len(rows.display_rows[0].atoms) == 4


def test_part_makes_a_plane_for_each_part():
    # PART 0 atoms are in every plane, the atoms of a PART only in the plane of that PART (tests/shelxl/test_flat_residues.py
    # and the comparisons of two disordered guests with shelxl)
    text = probe.micro().replace('C2 1', 'PART 1\nC2 1')
    r = refinement('FLAT C1 C2 C3 C4', text)
    assert len(r.model.flat_restraints) == 1


def test_names_in_two_parts_make_two_planes_and_a_range_over_them_is_refused():
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
    from residue_synth import disordered_guests
    for layout, flat in (('one_residue', 'FLAT_TOL'), ('no_residues', 'FLAT')):
        text = disordered_guests(layout, shake=.04, latt=1).text([flat + ' C1 C2 C3 C4 C5 C6'])
        assert len(refinement(text=text).model.flat_restraints) == 2
        with pytest.raises(ShelxError, match='several PARTs'):
            refinement(text=disordered_guests(layout, shake=.04, latt=1).text([flat + ' C1 > C6']))


@pytest.mark.parametrize('command,atoms,reason', [
    ('FLAT C1_1 > C4_2', 'RESI 1 LIG\n{atoms}RESI 2 LIG\n{atoms}', 'cross-residue'),
    ('FLAT C1 C2 C3 C4_$1', 'PART 1\n{atoms}PART 2\n{atoms}', 'PART'),
    ('FLAT $C', '{atoms}', 'atom selector'),
])
def test_unverified_expansion_rejected(command, atoms, reason):
    from takanawa.shelx import insfile
    from test_restraint_resolution import HEADER, ATOMS
    text = HEADER + 'EQIV $1 -x,-y,-z\n' + command + '\n' + atoms.format(atoms=ATOMS) + 'HKLF 4\nEND\n'
    ins = insfile.read(text)
    xs = refinement().model.xray_structure
    with pytest.raises(ShelxError, match='Unverified FLAT ' + reason):
        restraints.compile_flat(ins, xs)


def test_eqiv_independent_derivatives():
    r = refinement('EQIV $1 -x,-y,-z\nFLAT C1 C2 C3 C4_$1 C5')
    refs = r.model.flat_restraints[0].atoms
    atoms = refs[:3] + (refs[3],)
    row = r.ls.flat_rows.design[0]
    numerical = np.zeros_like(row)
    for k in range(len(row)):
        step = np.zeros_like(row)
        step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier * step))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            values.append(restraints.volume_and_gradient(r.model.xray_structure, atoms)[0])
        numerical[k] = (values[0] - values[1]) / 2e-7
    assert row == pytest.approx(numerical, abs=1e-6)


@pytest.mark.parametrize('kind', ['riding', 'special'])
def test_volume_constraint_jacobian(kind):
    from takanawa.shelx.restraints import AtomRef
    if kind == 'riding':
        text = probe.survey.probe.ins_text(1)
        text = '\n'.join(line for line in text.splitlines() if not line.startswith(('O2', 'PART')))
        names = ['O1', 'C2', 'C3', 'H3A']
    else:
        import re
        text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
        names = ['C1', 'C2', 'C3', 'C4']
    r = refinement(text=text)
    xs, rp = r.model.xray_structure, r.reparametrisation
    labels = [a.name for a in r.model.ins.atoms]
    atoms = tuple(AtomRef(labels.index(name)) for name in names)
    _, full = restraints.volume_and_gradient(xs, atoms)
    jac = rp.jacobian_transpose_matching_grad_fc().as_dense_matrix().as_numpy_array()
    row = jac @ full
    pm = xs.parameter_map()
    original = xs.sites_frac().deep_copy()
    for k in range(rp.n_independents):
        values = []
        for sign in (1, -1):
            for i, sc in enumerate(xs.scatterers()):
                index = pm[i].site
                direction = jac[k, index:index+3] if index >= 0 else np.zeros(3)
                sc.site = tuple(np.array(original[i]) + sign * 1e-7 * direction)
            values.append(restraints.volume_and_gradient(xs, atoms)[0])
        assert row[k] == pytest.approx((values[0]-values[1])/2e-7, abs=1e-6)
    xs.set_sites_frac(original)


@pytest.mark.parametrize('count', [7, 8])
def test_eight_atom_rows_and_order(count):
    text = probe.micro().replace('HKLF 4', 'C7 1 .19 .21 .126 11 .04\nC8 1 .32 .25 .127 11 .04\nHKLF 4')
    r = refinement('FLAT ' + ' '.join('C%d' % i for i in range(1, count+1)), text)
    assert r.ls.flat_rows.reported_count == count - 3
    refs = r.model.flat_restraints[0].atoms
    for i, atom in enumerate(refs[3:]):
        value, _ = restraints.volume_and_gradient(r.model.xray_structure, refs[:3] + (atom,))
        assert r.ls.flat_rows.delta[i] == pytest.approx(-value)
        for k in range(r.reparametrisation.n_independents):
            step = np.zeros(r.reparametrisation.n_independents)
            step[k] = 1e-7
            values = []
            for multiplier in (1, -2, 1):
                r.reparametrisation.apply_shifts(flex.double(multiplier * step))
                r.reparametrisation.linearise()
                r.reparametrisation.store()
                values.append(restraints.volume_and_gradient(r.model.xray_structure, refs[:3] + (atom,))[0])
            assert r.ls.flat_rows.design[i, k] == pytest.approx((values[0]-values[1])/2e-7, abs=1e-6)


@pytest.mark.parametrize('kind', ['hydrogen', 'special'])
def test_unverified_flat_constraint_rejected(kind):
    if kind == 'hydrogen':
        text = probe.survey.probe.ins_text(1)
        text = '\n'.join(line for line in text.splitlines() if not line.startswith(('O2', 'PART')))
        command = 'FLAT O1 C2 C3 H3A'
    else:
        import re
        text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
        text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
        command = 'FLAT C1 C2 C3 C4 C5'
    with pytest.raises(ShelxError, match='Unverified FLAT'):
        refinement(command, text)


def test_flat_on_a_common_mirror_is_counted_and_zero():
    import re
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM x,-y,z')
    for name in ('C1', 'C2', 'C3', 'C4'):
        text = re.sub(r'^(' + name + r' 1) (\S+) \S+ (\S+)', r'\1 \2 0 \3', text, flags=re.M)
    r = refinement('FLAT C1 C2 C3 C4', text)
    assert r.ls.flat_rows.reported_count == 1
    assert r.ls.flat_rows.delta[0] == pytest.approx(0, abs=1e-12)
    assert r.ls.flat_rows.design[0] == pytest.approx(0, abs=1e-12)


def test_unverified_special_flat_part_names_atom():
    import re
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'PART 1\n\1 0 \2 0', text, flags=re.M)
    text = text.replace('C2 1 ', 'PART 0\nC2 1 ', 1)
    with pytest.raises(ShelxError, match='FLAT PART expansion: C1'):
        refinement('FLAT C1 C2 C3 C4', text)


def test_twofold_special_flat_independent_derivatives():
    import re
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
    r = refinement('FLAT C1 C2 C3 C4', text)
    refs = r.model.flat_restraints[0].atoms
    row = r.ls.flat_rows.design[0]
    numerical = np.zeros_like(row)
    for k in range(len(row)):
        step = np.zeros_like(row)
        step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier * step))
            r.reparametrisation.linearise()
            r.reparametrisation.store()
            values.append(restraints.volume_and_gradient(r.model.xray_structure, refs)[0])
        numerical[k] = (values[0] - values[1]) / 2e-7
    assert row == pytest.approx(numerical, abs=1e-6)


def test_twofold_special_atom_with_symmetry_reference_rejected():
    import re
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = re.sub(r'^(C1 1) \S+ (\S+) \S+', r'\1 0 \2 0', text, flags=re.M)
    with pytest.raises(ShelxError, match='Unverified FLAT'):
        refinement('EQIV $1 -x,-y,-z\nFLAT C1 C2 C3 C2_$1', text)
