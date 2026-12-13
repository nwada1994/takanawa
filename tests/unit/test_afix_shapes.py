"""Basic fitting and refusal of unverified fitted AFIX combinations."""

import math

import pytest
from smtbx.refinement.constraints import reparametrisation

from takanawa.shelx import build, hydrogens, insfile, policy, write_res


def ins(m=6, n=6, prefix='', suffix='', count=None):
    count = count or m
    atoms = []
    for i in range(count):
        t = 2 * math.pi * i / count
        atoms.append('C%d 1 %.7f %.7f %.7f 11 .04' %
                     (i + 1, .4 + .08 * math.cos(t), .4 + .09 * math.sin(t), .4 + .002 * i))
    return '\n'.join(['TITL fit', 'CELL 0.71073 15 15 15 90 90 90',
                      'ZERR 2 0 0 0 0 0 0', 'LATT 1', 'SFAC C H', 'UNIT 12 2',
                      'L.S. 0', 'FVAR 1', prefix, 'AFIX %d' % (m * 10 + n),
                      *atoms, 'AFIX 0', suffix, 'HKLF 4', 'END', ''])


@pytest.mark.parametrize('m', [5, 6])
@pytest.mark.parametrize('n', [6, 9])
def test_fit_makes_regular_ring(m, n):
    text = ins(m, n)
    assert not policy.check(insfile.read(text)).errors
    xs = build.build(text).xray_structure
    sites = [xs.unit_cell().orthogonalize(s.site) for s in xs.scatterers()]
    lengths = [math.dist(sites[i], sites[(i + 1) % m]) for i in range(m)]
    assert lengths == pytest.approx([1.42 if m == 5 else 1.39] * m, abs=1e-9)


@pytest.mark.parametrize('m,count', [(7, 6), (10, 10), (11, 10)])
def test_unverified_shape_is_refused_with_atom_name(m, count):
    result = policy.check(insfile.read(ins(m=m, count=count)))
    assert any('AFIX %d' % (m * 10 + 6) in e and 'C1' in e for e in result.errors)


def test_restraint_on_the_ring_is_accepted():
    # the restraints on the atoms of a rigid ring (tests/shelxl/test_afix_rings_owner.py compares them with shelxl)
    assert not policy.check(insfile.read(ins(prefix='DFIX 1.4 C1 C2'))).errors


def test_missing_target_is_refused_instead_of_fitting_origin():
    lines = ins().splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith('C1 '))
    lines[i] = 'C1 1 0 0 0 11 .04'
    result = policy.check(insfile.read('\n'.join(lines)))
    assert any('AFIX 66' in e and 'C1' in e for e in result.errors)


@pytest.mark.parametrize('m', [5, 6])
def test_fixed_size_with_explicit_distance_is_refused(m):
    text = ins(m=m).replace('AFIX %d\n' % (m * 10 + 6),
                            'AFIX %d 1.47\n' % (m * 10 + 6))
    assert any('AFIX %d' % (m * 10 + 6) in e and 'C1' in e
               for e in policy.check(insfile.read(text)).errors)


@pytest.mark.parametrize('replacement', [
    'C1 1 0.40 0.40 0.40 11 .04',
    'C1 1 0.90 0.90 0.90 11 .04',
])
def test_badly_distorted_input_is_refused(replacement):
    lines = ins().splitlines()
    lines[next(i for i, line in enumerate(lines) if line.startswith('C1 '))] = replacement
    assert any('AFIX 66' in e and 'C1' in e
               for e in policy.check(insfile.read('\n'.join(lines))).errors)


def test_noncyclic_order_is_refused():
    lines = ins().splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith('C2 '))
    j = next(i for i, line in enumerate(lines) if line.startswith('C4 '))
    lines[i], lines[j] = lines[j], lines[i]
    assert any('AFIX 66' in e and 'C1' in e
               for e in policy.check(insfile.read('\n'.join(lines))).errors)


@pytest.mark.parametrize('n,independents', [(6, 12), (9, 13)])
def test_riding_h_after_fitted_ring_uses_rigid_pivot(n, independents):
    text = ins(6, n).replace('AFIX 0', 'AFIX 43\nH6 2 0 0 0 11 -1.2\nAFIX 0')
    assert not policy.check(insfile.read(text)).errors
    model = build.build(text)
    rp = reparametrisation(model.xray_structure, model.constraints,
                           model.connectivity_table(), temperature=model.temperature)
    rp.linearise()
    assert rp.n_independents == independents
    assert model.xray_structure.scatterers()[-1].site != (0, 0, 0)


@pytest.mark.parametrize('m', [5, 6])
def test_expandable_fitted_group_is_not_refitted_on_reread(m):
    text = ins(m, 9)
    model = build.build(text)
    scatterers = model.xray_structure.scatterers()
    origin = scatterers[0].site
    for sc in scatterers[1:]:
        sc.site = tuple(o + 1.1 * (x - o) for o, x in zip(origin, sc.site))
    result = write_res.write(model.ins, model.xray_structure, model.free_variables,
                             res_name='job.res')
    assert 'AFIX   9\n' in result
    reread = build.build(result).xray_structure
    uc = reread.unit_cell()
    for old, new in zip(scatterers, reread.scatterers()):
        assert uc.distance(old.site, new.site) < .00002


@pytest.mark.parametrize('edit', [
    lambda s: s.replace('AFIX 66', 'EXYZ C1 C2\nAFIX 66'),
    lambda s: '\n'.join(line for line in s.split('\n') if not line.startswith('C6 ')),
    lambda s: s.replace(' 11 .04\n', ' 11 10.04\n', 1),
])
def test_unverified_combinations_are_refused_with_names(edit):
    errors = policy.check(insfile.read(edit(ins()))).errors
    assert errors and any('C1' in e for e in errors), errors


def test_a_hydrogen_atom_among_the_atoms_of_the_ring_is_named():
    lines = ins().split('\n')
    at = next(i for i, line in enumerate(lines) if line.startswith('C3 '))
    lines[at] = lines[at].replace('C3 1', 'H3 2', 1)
    errors = policy.check(insfile.read('\n'.join(lines))).errors
    assert any('hydrogen atoms among the atoms of the ring (H3)' in e for e in errors), errors


@pytest.mark.parametrize('edit', [
    lambda s: s.replace('AFIX 66', 'ANIS C1\nAFIX 66'),
    lambda s: s.replace(' 11 .04\n', ' 11 .04 .04 .04 0 0 0\n', 1),
    lambda s: s.replace('AFIX 66', 'PART 1\nAFIX 66'),
    lambda s: s.replace('AFIX 66', 'EADP C1 C2\nAFIX 66'),
    lambda s: s.replace('AFIX 66', 'CONN 0 C1\nAFIX 66'),
    lambda s: s.replace('FVAR 1', 'FVAR 1 .5').replace(' 11 .04\n', ' 21 .04\n', 1),
    lambda s: s.replace('AFIX 66', 'AFIX 66 0 11 0.05'),
])
def test_forms_of_the_owner_are_accepted(edit):
    # anisotropic atoms, PART, EADP, free-variable sof, sof and U on the AFIX line (tests/shelxl/test_afix_rings_owner.py)
    assert not policy.check(insfile.read(edit(ins()))).errors


@pytest.mark.parametrize('n,independents', [(6, 12), (9, 13)])
def test_legacy_ring_before_riding_h(n, independents):
    text = ins(6, n).replace('AFIX %d' % (60 + n), 'AFIX %d' % n)
    text = text.replace('AFIX 0', 'AFIX 43\nH6 2 .1 .2 .3 11 -1.2\nAFIX 0')
    model = build.build(text)
    rp = reparametrisation(model.xray_structure, model.constraints,
                           model.connectivity_table(), temperature=model.temperature)
    rp.linearise()
    assert rp.n_independents == independents


def test_nonzero_hydrogen_position_is_accepted():
    text = ins().replace('AFIX 0', 'AFIX 43\nH6 2 .1 .2 .3 11 -1.2\nAFIX 0')
    assert not policy.check(insfile.read(text)).errors


@pytest.mark.parametrize('coordinates', ['10.5 10.3 10.4'])
def test_fitted_ring_rejects_nonfree_hydrogen_position(coordinates):
    text = ins().replace('AFIX 0', 'AFIX 43\nH6 2 %s 11 -1.2\nAFIX 0' % coordinates)
    assert any('AFIX 66' in e for e in policy.check(insfile.read(text)).errors)


@pytest.mark.parametrize('n', [6, 9])
def test_fitted_pentagon_with_hydrogen_is_accepted(n):
    text = ins(5, n).replace('AFIX 0', 'AFIX 43\nH5 2 0 0 0 11 -1.2\nAFIX 0')
    assert not policy.check(insfile.read(text)).errors


def test_explicit_distance_with_hydrogen_is_accepted_for_n9_and_refused_for_n6():
    text = ins(6, 9)
    with_hydrogen = text.replace('AFIX 0', 'AFIX 43\nH6 2 0 0 0 11 -1.2\nAFIX 0')
    assert not policy.check(insfile.read(with_hydrogen.replace('AFIX 69', 'AFIX 69 1.39'))).errors
    n6 = ins(6, 6).replace('AFIX 66', 'AFIX 66 1.39')
    errors = policy.check(insfile.read(n6)).errors
    assert any('AFIX 66' in e and 'C1' in e for e in errors), errors


def test_hydrogen_inside_fitted_group_is_accepted():
    text = ins().replace('C3 1', 'AFIX 43\nH2 2 0 0 0 11 -1.2\nAFIX 65\nC3 1')
    assert not policy.check(insfile.read(text)).errors


def test_two_fitted_groups_are_accepted():
    second = ins().split('AFIX 66\n', 1)[1].split('AFIX 0', 1)[0]
    second = '\n'.join('D' + line[1:] if line.startswith('C') else line
                       for line in second.splitlines())
    text = ins().replace('AFIX 0', 'AFIX 66\n' + second + '\nAFIX 0')
    assert not policy.check(insfile.read(text)).errors


def external_parent_case(two_groups=False, first_vertex=False):
    def ring(prefix, cx):
        lines = ['AFIX 6']
        for i in range(6):
            angle = 2 * math.pi * i / 6
            lines.append('%s%d 1 %.7f %.7f .4 11 .04' %
                         (prefix, i + 1, cx + .08 * math.cos(angle),
                          .4 + .08 * math.sin(angle)))
        return lines + ['AFIX 0']
    lines = ['TITL external', 'CELL 0.71073 15 15 15 90 90 90',
             'ZERR 2 0 0 0 0 0 0', 'LATT 1', 'SFAC C H', 'UNIT 24 8',
             'L.S. 0', 'FVAR 1'] + ring('C', .36 if two_groups else .33)
    if two_groups:
        lines += ring('D', .64)
        lines += ['C7 1 .5 .52 .4 11 .04', 'AFIX 23',
                  'H7A 2 0 0 0 11 -1.2', 'H7B 2 0 0 0 11 -1.2', 'AFIX 0']
    else:
        angle = 0 if first_vertex else 2 * math.pi / 3
        lines += ['C7 1 %.7f %.7f .4 11 .04' %
                  (.33 + .18 * math.cos(angle), .4 + .18 * math.sin(angle)),
                  'AFIX 137', 'H7A 2 0 0 0 11 -1.5', 'H7B 2 0 0 0 11 -1.5',
                  'H7C 2 0 0 0 11 -1.5', 'AFIX 0']
    return '\n'.join(lines + ['HKLF 4', 'END', ''])


@pytest.mark.parametrize('two_groups,first_vertex,expected',
                         [(False, False, 17), (False, True, 17), (True, False, 28)])
def test_external_riding_parent_references_rigid_groups(two_groups, first_vertex, expected):
    model = build.build(external_parent_case(two_groups, first_vertex))
    if two_groups:
        neighbours = hydrogens.check_riding_groups(model).neighbours(12, 2)
        assert {entry[2] for entry in neighbours} == {1, 8}
    rp = reparametrisation(model.xray_structure, model.constraints,
                           model.connectivity_table(), temperature=model.temperature)
    rp.linearise()
    assert rp.n_independents == expected


def test_unrelated_hydrogen_keeps_original_constraint_order():
    text = external_parent_case().replace('C7 1 0.2400000 0.5558846 .4',
                                          'C7 1 .73 .68 .77 .4')
    # Use an independent methane fragment distant from the ring.
    text = text.replace('C7 1 .73 .68 .77 .4', 'C7 1 .73 .68 .77')
    text = text.replace('C7 1 .73 .68 .77 11 .04', 'C8 1 .64 .68 .77 11 .04\nC7 1 .73 .68 .77 11 .04')
    model = build.build(text)
    from takanawa.shelx.build import hydrogen_constraint
    from smtbx.refinement.constraints.rigid import rigid_rotatable_expandable_group
    assert next(i for i, c in enumerate(model.constraints) if isinstance(c, hydrogen_constraint)) < next(
        i for i, c in enumerate(model.constraints) if isinstance(c, rigid_rotatable_expandable_group))


@pytest.mark.parametrize('mn', [33, 93])
def test_two_bond_hydrogen_dependency_on_rigid_group(mn):
    text = external_parent_case().replace('SFAC C H', 'SFAC C H O').replace('UNIT 24 8', 'UNIT 24 8 2')
    start = text.index('AFIX 6\n')
    end = text.index('AFIX 0\nC7', start)
    ring = text[start:end + len('AFIX 0\n')]
    h = ['H7A 2 0 0 0 11 -1.2', 'H7B 2 0 0 0 11 -1.2']
    if mn == 33:
        h.append('H7C 2 0 0 0 11 -1.2')
    prefix = '\n'.join(['C7 1 .15 .5558846 .4 11 .04', 'AFIX %d' % mn,
                        *h, 'AFIX 0', 'O1 3 .24 .5558846 .4 11 .04', ''])
    text = text[:start] + prefix + ring + 'HKLF 4\nEND\n'
    model = build.build(text)
    rp = reparametrisation(model.xray_structure, model.constraints,
                           model.connectivity_table(), temperature=model.temperature)
    rp.linearise()
    assert rp.n_independents == 20


# the cell of the AFIX 66 re-ask (silent-input-audit-3.md, E31): the inversion centre (1/2, 1/2, 1/2)
# is at CENTRE (A)
CELL_ABC = (14., 15., 16.)
CENTRE = (7., 7.5, 8.)


def planar_ring(count, d, centre):
    """Cartesian sites (A) of a regular ring of count atoms with the bond length d, in the plane
    through centre; the first atom is at +x from the centre."""
    r = d / (2 * math.sin(math.pi / count))
    return [(centre[0] + r * math.cos(2 * math.pi * k / count),
             centre[1] + r * math.sin(2 * math.pi * k / count), centre[2])
            for k in range(count)]


def pentagon_with_its_centre_between_two_atoms():
    """A pentagon whose inversion centre (CENTRE) is the midpoint of the first two atoms, so the
    image of C1 is C2."""
    sites = planar_ring(5, 1.42, (0., 0., 0.))
    mid = [(a + b) / 2 for a, b in zip(sites[0], sites[1])]
    shift = [c - m for c, m in zip(CENTRE, mid)]
    return [tuple(v + s for v, s in zip(site, shift)) for site in sites]


def group_text(m, n, sites, latt=1):
    """An .ins with the atoms C1, C2... of one AFIX m n group at the Cartesian sites (A)."""
    lines = ['TITL ring', 'CELL 0.71073 %g %g %g 90 90 90' % CELL_ABC, 'ZERR 2 0 0 0 0 0 0',
             'LATT %d' % latt, 'SFAC C H', 'UNIT 12 2', 'L.S. 0', 'FVAR 1', 'AFIX %d' % (10 * m + n)]
    lines += ['C%d 1 %.7f %.7f %.7f 11 .04' % ((k + 1,) + tuple(v / c for v, c in zip(site, CELL_ABC)))
              for k, site in enumerate(sites)]
    return '\n'.join(lines + ['AFIX 0', 'HKLF 4', 'END', ''])


def symmetry_clashes(text):
    return [u for u in build.build(text).unsupported if 'symmetry image' in u]


@pytest.mark.parametrize('m,n,sites,atoms', [
    (5, 6, pentagon_with_its_centre_between_two_atoms(), ('C2', 'C1')),
    (6, 6, planar_ring(6, 1.39, CENTRE), ('C4', 'C1')),
    (6, 9, planar_ring(6, 1.39, CENTRE), ('C4', 'C1')),
    (10, 6, planar_ring(10, 1.39, CENTRE), ('C6', 'C1')),
    (11, 6, planar_ring(10, 1.39, CENTRE), ('C6', 'C1')),
])
def test_group_overlapping_a_symmetry_image_is_refused(m, n, sites, atoms):
    near, image_of = atoms
    (clash,) = symmetry_clashes(group_text(m, n, sites))
    assert clash.startswith('takanawa does not support AFIX %d with %s within 0.5 A of a symmetry image of %s '
                            '(line 9): what shelxl does with such a group is not verified' % (10 * m + n, near, image_of))


@pytest.mark.parametrize('distance,refused', [(0.49, True), (0.51, False)])
def test_limit_is_half_an_angstrom(distance, refused):
    sites = planar_ring(6, 1.39, (3., 4., 5.))
    image = tuple(2 * c - v for c, v in zip(CENTRE, sites[0]))
    sites[3] = (image[0] + distance, image[1], image[2])
    clashes = symmetry_clashes(group_text(6, 6, sites))
    assert bool(clashes) == refused, clashes
    if refused:
        assert 'AFIX 66 with C4 within 0.5 A of a symmetry image of C1' in clashes[0]


def test_ring_off_the_inversion_centre_is_not_refused():
    assert symmetry_clashes(group_text(6, 6, planar_ring(6, 1.39, (3., 4., 5.)))) == []


def test_centring_translation_is_a_symmetry_image():
    sites = planar_ring(6, 1.39, (3., 4., 5.))
    x, y, z = sites[0]
    sites[3] = (x + 7, y + 7.5, z + 8)           # C1 + (1/2, 1/2, 1/2): the I translation
    (clash,) = symmetry_clashes(group_text(6, 6, sites, latt=-2))
    assert clash.startswith('takanawa does not support AFIX 66 with C4 within 0.5 A of a symmetry image of C1 '
                            '(line 9): what shelxl does with such a group is not verified')
    assert symmetry_clashes(group_text(6, 6, sites, latt=-1)) == []


@pytest.mark.parametrize('m,n', [(6, 6), (6, 9), (5, 6), (5, 9)])
def test_hfix_inside_a_fitted_ring_continues_the_ring(m, n):
    # shelxl writes AFIX 66, C1, C2, AFIX 43, H2, AFIX 65, C3 ... for a ring with HFIX 43 (tests/shelxl/test_afix_rings_owner.py)
    text = ins(m, n, prefix='HFIX 43 ' + ' '.join('C%d' % k for k in range(2, m + 1)))
    parsed = insfile.read(text)
    ring = parsed.afix_groups[0]
    assert ring.mn == m * 10 + n and len(ring.atoms) == m
    assert [g.mn for g in parsed.afix_groups[1:]] == [43] * (m - 1)
    assert not policy.check(parsed).errors
    model = build.build(text)
    result = write_res.write(model.ins, model.xray_structure, model.free_variables, res_name='job.res')
    lines = [line.split()[1] for line in result.splitlines() if line.startswith('AFIX')]
    # n = 9 is written AFIX 9 (docs/findings/afix-shapes.md); the ring continues with AFIX 65 or 55 as shelxl writes it
    assert lines == [str(m * 10 + n) if n == 6 else '9'] + ['43', str(m * 10 + 5)] * (m - 2) + ['43', '0']


def test_a_ring_without_all_its_atoms_still_closes_at_afix_0():
    # HFIX after the last atom of the ring ends the group with AFIX 0
    text = ins(6, 6, prefix='HFIX 43 C6')
    parsed = insfile.read(text)
    assert [g.mn for g in parsed.afix_groups] == [66, 43]
