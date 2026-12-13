"""SAME correspondence and native equivalent-distance rows."""
import re

import numpy as np
import pytest
from cctbx.array_family import flex
from takanawa import restraints
from takanawa.shelx import insfile
from test_distance_restraints import refinement
import probe_restraint_weight_rule as weight

SITES = np.array([(2,2,2),(3.4,2,2),(4.7,2.5,2),
                  (8,7,6),(9.45,7,6),(10.8,7.55,6)])

def same_refinement(command):
    text, _ = weight.micro_inputs(SITES, None, 1)
    return refinement(text=text.replace('\nC4 1 ', '\n'+command+'\nC4 1 ', 1))

@pytest.mark.parametrize('command,sigmas,count', [
    ('SAME C1 > C3', [.02,.02,.04], 3),
    ('SAME .03 C1 C2 C3', [.03,.03,.06], 3),
    ('DEFS .03\nSAME C1 > C3', [.03,.03,.06], 3),
    ('SAME .0001 .0002 C1 > C3', [.0001,.0001,.0002], 3),
    ('SADI .02 C1 C2 C2 C3\nSAME C1 > C3', [.02,.04], 7),
])
def test_groups(command, sigmas, count):
    r = same_refinement(command)
    assert sorted(g.sigma for g in r.model.sadi_restraints) == sorted(sigmas)
    assert r.ls.sadi_rows.reported_count == count


def test_free_and_external_intermediate():
    r = same_refinement('FREE C4 C5\nBIND C4 C1\nSAME C1 > C3')
    assert r.ls.sadi_rows.reported_count == 1
    r = same_refinement('FREE C4 C5\nBIND C4 C1\nBIND C1 C5\nSAME C1 C2')
    assert r.model.sadi_restraints[0].sigma == .04


def test_symmetry_intermediate_returns_to_original_image():
    text, _ = weight.micro_inputs(np.vstack((SITES, (5.2752, 7.9995, 10))), None, 1)
    text = text.replace('UNIT 12', 'UNIT 14').replace('LATT 1', 'LATT 1\nEQIV $1 1-x,1-y,1-z')
    text = text.replace('C4 1 ', 'FREE C4 C5\nBIND C4 C7_$1\nBIND C5 C7_$1\nSAME C1 C2\nC4 1 ')
    r = refinement(text=text)
    assert r.ls.sadi_rows.reported_count == 1
    assert r.model.sadi_restraints[0].sigma == .04


def test_repeated_reference_does_not_create_self_distance():
    r = same_refinement('SAME C1 C1 C3')
    groups = r.model.sadi_restraints
    assert sorted(g.sigma for g in groups) == [.02, .04]
    assert [[tuple(ref.index for ref in pair) for pair in g.pairs] for g in groups] == [
        [(0, 2), (4, 5)], [(0, 2), (3, 5)]]
    assert r.ls.sadi_rows.reported_count == 2


def test_weight_and_derivatives():
    r = same_refinement('SAME .0005 .001 C1 > C3')
    rows = r.ls.sadi_rows
    assert rows.reporting_weights == pytest.approx([1/.0005**2]*2 + [1/.001**2])
    numeric = np.zeros_like(rows.design)
    for k in range(rows.design.shape[1]):
        step = np.zeros(rows.design.shape[1]); step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise(); r.reparametrisation.store()
            values.append(restraints.evaluate_equivalent_distances(
                r.model.sadi_restraints, r.model.xray_structure, r.reparametrisation).delta)
        numeric[:, k] = -(values[0]-values[1])/(2e-7)
    assert rows.design == pytest.approx(numeric, abs=1e-7)
    assert rows.weights == pytest.approx(1 / restraints.effective_sigma(
        np.array([.0005,.0005,.001]), rows.delta)**2)


def test_star_without_residues_makes_nothing():
    # `*` is every residue but 0, and there is none here (tests/unit/test_same_residue_pairs.py has the residues)
    r = same_refinement('SAME_* C1 C2')
    assert r.model.sadi_restraints == ()
    assert r.ls.sadi_rows.reported_count == 0


@pytest.mark.parametrize('command,message', [
    ('SAME 0 .04 C1 > C3', 's1 0 must be positive'),
    ('SAME .02 -.04 C1 > C3', 's2 -0.04 must be positive'),
    ('SAME -.02 C1 > C3', 's1 -0.02 must be positive'),
    ('SAME .00005 .04 C1 > C3', 's1 5e-05 is below .0001'),
    ('SAME .02 .00009 C1 > C3', 's2 9e-05 is below .0001'),
    ('SAME .0000005 C1 C2', 's1 5e-07 is below .0001'),
    ('DEFS .00005\nSAME C1 > C3', 's1 5e-05 is below .0001'),
    # an unused 1,3 sigma is still checked (as for SIMU and ISOR, decisions D68)
    ('SAME .02 0 C1 C2', 's2 0 must be positive'),
])
def test_nonpositive_and_small_sigma_are_errors(command, message):
    with pytest.raises(insfile.ShelxError, match=message):
        same_refinement(command)


@pytest.mark.parametrize('command', ['SAME C3 < C1_$1 C2', 'SAME C1 > C3_$1 C2',
                                     'SAME C3_$1 < C1 C2', 'SAME C1_$1 > C3 C2'])
def test_eqiv_range_is_rejected(command):
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('LATT 1', 'LATT 1\nEQIV $1 -x,-y,-z')
    text = text.replace('C4 1 ', command+'\nC4 1 ')
    with pytest.raises(insfile.ShelxError, match='SAME range with EQIV'):
        refinement(text=text)


def test_hydrogen_between_following_atoms_is_skipped():
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('SFAC C\n', 'SFAC C H\n').replace('UNIT 12', 'UNIT 12 2')
    text = text.replace('C5 1 ', 'H4 2 .6 .6 .6 11 .05\nC5 1 ')
    text = text.replace('C4 1 ', 'SAME C1 > C3\nC4 1 ')
    r = refinement(text=text)
    assert r.ls.sadi_rows.reported_count == 3


def test_element_mismatch_warnings():
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('SFAC C\n', 'SFAC C H\n').replace('UNIT 12', 'UNIT 10 2').replace('C2 1 ', 'H2 2 ')
    text = text.replace('C4 1 ', 'SAME C1 H2 C3\nC4 1 ')
    warnings = restraints.same_element_warnings(insfile.read(text))
    assert len(warnings) == 1
    assert 'H2 (H)' in warnings[0] and 'C5 (C)' in warnings[0]


def test_element_warning_reaches_stdout_and_listing(tmp_path):
    import io
    from takanawa import job
    text, hkl = weight.micro_inputs(SITES, None, 1)
    text = text.replace('SFAC C\n', 'SFAC C H\n').replace('UNIT 12', 'UNIT 10 2').replace('C2 1 ', 'H2 2 ')
    text = text.replace('C4 1 ', 'SAME C1 H2 C3\nC4 1 ')
    (tmp_path/'x.ins').write_text(text)
    (tmp_path/'x.hkl').write_text(hkl)
    stream = io.StringIO()
    job.run(str(tmp_path/'x'), stream=stream)
    for output in (stream.getvalue(), (tmp_path/'x.lst').read_text()):
        assert 'SAME matches H2 (H) with C5 (C)' in output


def test_special_position_is_rejected():
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('C1 1 0.142857143 0.133333333 0.125000000', 'C1 1 0 0 0')
    text = text.replace('C4 1 ', 'SAME C1 > C3\nC4 1 ')
    with pytest.raises(insfile.ShelxError, match='special position'):
        refinement(text=text)


def groups(text):
    from takanawa import restraints
    from takanawa.shelx import build
    model = build.build(text)

    def name(ref):
        atom = model.ins.atoms[ref.index]
        return atom.name + ('^' + 'abc'[atom.part - 1] if atom.part else '')

    return {frozenset(frozenset((name(a), name(b))) for a, b in group.pairs)
            for group in restraints.compile_sadi(model.ins, model.xray_structure)}


def pairs_of(*lines):
    return {frozenset(frozenset(pair.split('-')) for pair in line.split()) for line in lines}


def test_atoms_of_two_parts_that_follow_are_matched_in_their_order():
    text, _ = weight.micro_inputs(SITES, None, 1)
    plain = text.replace('C4 1 ', 'SAME C1 > C3\nC4 1 ')
    split = text.replace('C4 1 ', 'SAME C1 > C3\nPART 1\nC4 1 ').replace('C6 1 ', 'PART 2\nC6 1 ')

    def tag(name):
        return name + '^a' if name in ('C4', 'C5') else name

    # C6 in another PART has no distance to C4 and C5; the rest is as without the PARTs
    assert groups(split) == {frozenset(frozenset(tag(n) for n in pair) for pair in g) for g in groups(plain) if not any('C6' in pair for pair in g)} != set()


def chain_after(reference, *between):
    """Five bonded atoms, SAME with the reference, and five more with `between` = (position, line) put among them."""
    lines = ['C%d 1 %.5f %.5f %.5f 11 .04' % (i + 1, x / 16, y / 17, z / 18) for i, (x, y, z) in enumerate(CHAIN)]
    after = ['C1%d 1 %.5f %.5f %.5f 11 .04' % (i + 1, (x + 6) / 16, (y + 7) / 17, (z + 7) / 18) for i, (x, y, z) in enumerate(CHAIN)]
    for position, line in between:
        after.insert(position, line)
    return '\n'.join([*CHAIN_HEAD, *lines, 'SAME ' + reference, *after, 'HKLF 4', 'END', ''])


CHAIN = [(2, 2, 2), (3.45, 2.2, 2), (4.1, 3.5, 2.1), (5.5, 3.6, 2.3), (6.2, 4.9, 2.2)]
CHAIN_HEAD = ['TITL t', 'CELL 0.71073 16 17 18 90 90 90', 'ZERR 2 0 0 0 0 0 0', 'LATT 1', 'SFAC C H', 'UNIT 60 10', 'L.S. 2', 'FVAR 1']


def test_the_distances_from_atoms_behind_one_without_a_bond_are_left_out():
    # shelxl goes along the atoms that follow up to the first without a bond; a distance from one before it to one behind it stays
    water = 'O1 1 .8 .2 .2 11 .04'
    assert groups(chain_after('C1 > C5', (0, water))) == set()
    assert groups(chain_after('C1 > C5', (2, water))) == pairs_of('C1-C2 C11-C12', 'C2-C4 C12-C13', 'C2-C5 C12-C14', 'C1-C4 C11-C13')
    assert len(groups(chain_after('C1 > C5'))) == 7


def test_a_hydrogen_atom_counts_at_the_start_of_a_range_and_not_at_its_end():
    text = chain_after('H1 > C3').replace('C2 1 0.2', 'H1 2 .11 .09 .15 11 .04\nC2 1 0.2', 1)
    assert groups(text) >= pairs_of('H1-C2 C11-C12', 'C2-C3 C12-C13')
    assert groups(text.replace('SAME H1 > C3', 'SAME C1 > H1')) == set()


@pytest.mark.parametrize('reference,head,message', [
    ('$C', '', r'\$C NOT ALLOWED HERE'), ('C1 $C', '', r'\$C NOT ALLOWED HERE'),
    ('C1 C2 C3_$1 C4', 'EQIV $1 -X+1,-Y,-Z\n', r'SAME with a symmetry equivalent \(C3'),
    ('C3 > C4', '', 'whose end is a name of several PARTs')])
def test_forms_that_shelxl_stops_on_or_that_were_not_compared_are_refused(reference, head, message):
    text = disordered(reference, ['C3', 'C4', 'C3', 'C4']).replace('FVAR 1\n', head + 'FVAR 1\n')
    with pytest.raises(insfile.ShelxError, match=message):
        groups(text)


def test_names_with_their_parts_and_linked_parts():
    names = ['C3', 'C4', 'C3', 'C4']
    # the PARTs written for both: two lists, as with the names alone
    assert groups(disordered('C1 C2 C3^a C4^a C3^b C4^b C5', names)) == groups(disordered('C1 C2 C3 C4 C5', names))
    # BIND 1 2: one list of seven atoms
    linked = groups(disordered('C1 C2 C3^a C4^a C3^b C4^b C5', names).replace('FVAR 1\n', 'BIND 1 2\nFVAR 1\n'))
    assert linked == pairs_of('C1-C2 C11-C12', 'C2-C3^a C12-C13', 'C3^a-C4^a C13-C14', 'C4^a-C3^b C14-C15', 'C1-C3^a C11-C13', 'C2-C4^a C12-C14',
                              'C3^a-C3^b C13-C15')


def disordered(reference, names):
    """C1 C2 and C5 in PART 0, the third and fourth atom in PART 1 and 2 with the given names, then five plain atoms."""
    site = [(2, 2, 2), (3.45, 2.2, 2), (4.1, 3.5, 2.1), (5.5, 3.6, 2.3), (6.2, 4.9, 2.2)]
    shifted = [(x + .1, y - .2, z + .75) for x, y, z in site]
    a, b, c, d = names
    atoms = [('C1', 0, site[0]), ('C2', 0, site[1]), (a, 1, site[2]), (b, 1, site[3]), (c, 2, shifted[2]), (d, 2, shifted[3]), ('C5', 0, site[4])]
    lines, part = [], 0
    for name, p, xyz in atoms + [('C1%d' % (i + 1), 0, (x + 6, y + 7, z + 7)) for i, (x, y, z) in enumerate(site)]:
        if name == 'C11':
            lines.append('SAME ' + reference)
        if p != part:
            lines.append('PART %d' % p)
            part = p
        lines.append('%s 1 %.5f %.5f %.5f 11 .04' % (name, xyz[0] / 16, xyz[1] / 17, xyz[2] / 18))
    return '\n'.join(['TITL t', 'CELL 0.71073 16 17 18 90 90 90', 'ZERR 2 0 0 0 0 0 0', 'LATT 1', 'SFAC C', 'UNIT 60', 'L.S. 2', 'FVAR 1',
                      *lines, 'HKLF 4', 'END', ''])


def test_the_same_names_in_two_parts_make_a_list_for_each():
    # shelxl's groups of `SAME C1 > C5` with C3 and C4 in PART 1 and 2
    expected = pairs_of('C1-C2 C11-C12', 'C2-C3^a C2-C3^b C12-C13', 'C3^a-C4^a C3^b-C4^b C13-C14', 'C4^a-C5 C4^b-C5 C14-C15',
                        'C1-C3^a C1-C3^b C11-C13', 'C2-C4^a C2-C4^b C12-C14', 'C3^a-C5 C3^b-C5 C13-C15')
    for reference in ('C1 > C5', 'C1 C2 C3 C4 C5'):
        assert groups(disordered(reference, ['C3', 'C4', 'C3', 'C4'])) == expected, reference


def test_names_of_their_own_make_one_list_over_the_parts():
    # `SAME C1 > C5` with C3A C4A in PART 1 and C3B C4B in PART 2: seven atoms, matched with C11 to C15 and no more
    found = groups(disordered('C1 > C5', ['C3A', 'C4A', 'C3B', 'C4B']))
    assert found == pairs_of('C1-C2 C11-C12', 'C2-C3A^a C12-C13', 'C3A^a-C4A^a C13-C14', 'C1-C3A^a C11-C13', 'C2-C4A^a C12-C14')


def test_display_order_matches_observed_tail_swap_and_overlap():
    from takanawa.restraints import EquivalentDistances, _same_display_order
    from takanawa.shelx.restraints import AtomRef
    refs = [AtomRef(i) for i in range(12)]
    pair = lambda a, b: (refs[a], refs[b])
    groups = [EquivalentDistances((pair(0, 1), pair(6, 7)), .02),
              EquivalentDistances((pair(0, 2), pair(6, 8)), .04),
              EquivalentDistances((pair(1, 2), pair(7, 8)), .02),
              EquivalentDistances((pair(1, 3), pair(7, 9)), .04),
              EquivalentDistances((pair(2, 3), pair(8, 9)), .02)]
    result = _same_display_order(groups)
    assert [(sigma, list(pairs)) for sigma, pairs in result] == [
        (.02, [((0, -1), (1, -1)), ((6, -1), (7, -1))]),
        (.02, [((2, -1), (3, -1)), ((8, -1), (9, -1))]),
        (.02, [((1, -1), (2, -1)), ((7, -1), (8, -1))]),
        (.04, [((1, -1), (3, -1)), ((7, -1), (9, -1))]),
        (.04, [((0, -1), (2, -1)), ((6, -1), (8, -1))]),
    ]


def test_display_group_mismatch_is_an_error():
    from takanawa.restraints import EquivalentDistances, _assign_same_display
    from takanawa.shelx.restraints import AtomRef
    a, b, c, d = [AtomRef(i) for i in range(4)]
    with pytest.raises(ValueError, match='display and calculation groups differ'):
        _assign_same_display([EquivalentDistances(((a, b), (c, d)), .02)], [])


def test_sadi_hydrogen_in_same_display_group_warns(tmp_path):
    import io
    from takanawa import job
    text, hkl = weight.micro_inputs(SITES, None, 1)
    text = text.replace('SFAC C\n', 'SFAC C H\n').replace('UNIT 12', 'UNIT 10 2')
    text = text.replace('C3 1 ', 'H3 2 ')
    text = text.replace('C4 1 ', 'MORE 3\nSADI .02 C1 H3 C4 C5\nSAME C1 C2\nC4 1 ')
    (tmp_path/'x.ins').write_text(text)
    (tmp_path/'x.hkl').write_text(hkl)
    stream = io.StringIO()
    job.run(str(tmp_path/'x'), stream=stream)
    warning = 'SAME restraint table order may differ from SHELXL'
    for output in (stream.getvalue(), (tmp_path/'x.lst').read_text()):
        assert output.count(warning) == 1
    assert 'SAME/SADI C1 H3 C1 C2' in (tmp_path/'x.lst').read_text()


@pytest.mark.parametrize('special', ['reference', 'target'])
def test_same_special_correspondence_derivative(special):
    import re
    from test_distance_restraints import probe
    text = probe.micro().replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    sites = {'C1': '0 .133333333 0', 'C2': '.100000 .133333333 .020000',
             'C3': '.190000 .180000 .020000', 'C4': '.4 .4 .4',
             'C5': '.5 .4 .42', 'C6': '.59 .446666667 .42'}
    if special == 'target':
        for a, b in [('C1', 'C4'), ('C2', 'C5'), ('C3', 'C6')]:
            sites[a], sites[b] = sites[b], sites[a]
    for name, site in sites.items():
        text = re.sub(r'^('+name+r' 1) \S+ \S+ \S+', lambda m: m[1]+' '+site, text, flags=re.M)
    text = text.replace('C4 1 ', 'SAME C1 C2 C3\nC4 1 ', 1)
    r = refinement(text=text)
    rows = r.ls.sadi_rows
    assert rows.reported_count == 3
    numeric = np.zeros_like(rows.design)
    for k in range(rows.design.shape[1]):
        step = np.zeros(rows.design.shape[1]); step[k] = 1e-7
        values = []
        for multiplier in (1, -2, 1):
            r.reparametrisation.apply_shifts(flex.double(multiplier*step))
            r.reparametrisation.linearise(); r.reparametrisation.store()
            values.append(restraints.evaluate_equivalent_distances(
                r.model.sadi_restraints, r.model.xray_structure, r.reparametrisation).delta)
        numeric[:, k] = -(values[0]-values[1]) / 2e-7
    assert rows.design == pytest.approx(numeric, abs=1e-7)


def test_special_same_with_overlapping_atoms_rejected():
    import re
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = re.sub(r'^(C1 1) \S+ \S+ \S+', r'\1 0 .133333333 0', text, flags=re.M)
    text = text.replace('LATT 1', 'LATT 1\nSYMM -x,y,-z')
    text = text.replace('C2 1 ', 'SAME C1 C2 C3\nC2 1 ', 1)
    with pytest.raises(insfile.ShelxError, match='SAME at a special position is not supported: C1'):
        refinement(text=text)
