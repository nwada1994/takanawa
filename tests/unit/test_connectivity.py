"""Source-aware directed graphs; no SHELXL executable or reflection data."""
from dataclasses import replace

import pytest
from takanawa.shelx import build, connectivity, insfile, policy, restraints, write_res

HEADER = ('TITL graph\nCELL .71073 14 15 16 90 90 90\n'
          'LATT -1\nSFAC C H\nUNIT 6 1\nFVAR 1\n')
SITES = [(2, 2, 2), (3.45, 2, 2), (4.25, 3.2, 2.18),
         (5.5, 3.1, 2), (4.25, 4.6, 2.5), (6, 5, 5)]
ATOMS = ''.join('C%d 1 %.9f %.9f %.9f 11 .03 .04 =\n .05 .001 .002 .003\n'
                % (i+1, x/14, y/15, z/16) for i, (x, y, z) in enumerate(SITES))


def model(commands='', atoms=ATOMS, tail='', header=HEADER):
    return build.build(header+commands+'\n'+atoms+'HKLF 4\n'+tail+'END\n')


def graph(commands='', atoms=ATOMS, **kw):
    return model(commands, atoms, **kw).bond_table()


def keys(pairs):
    return {connectivity.pair_key(*pair) for pair in pairs}


@pytest.mark.parametrize('control,counts,terminal', [
    ('', (5, 3, 2), {0}), ('FREE C1 C2', (4, 2, 0), {1}),
    ('BIND C1 C6', (6, 4, 3), {5}), ('CONN 0 C3', (2, 0, 0), {0, 1, 3, 4}),
    ('CONN 1 C3', (5, 2, 2), {0, 2}),
    ('BIND C1 C6\nFREE C1 C6', (5, 3, 2), {0}),
    ('FREE C1 C6\nBIND C1 C6', (6, 4, 3), {5}),
    ('CONN 0 C3\nBIND C1 C3', (3, 1, 0), {0, 1, 3, 4}),
    ('BIND C1 C3\nCONN 0 C3', (3, 1, 0), {0, 1, 3, 4}),
])
def test_graph_orders_and_terminal_atoms(control, counts, terminal):
    g = graph(control)
    assert tuple(len(g.pairs(n)) for n in (1, 2, 3)) == counts
    assert {i for i in range(6) if g.terminal(i)} == terminal


def test_conn_limit_is_directional_and_keeps_reverse_edges():
    g = graph('CONN 1 C3')
    assert {r.index for r in g.neighbours(2)} == {3}
    assert all(2 in {r.index for r in g.neighbours(i)} for i in (1, 3, 4))


def test_hydrogen_is_not_a_graph_node_or_a_terminal_heavy_atom():
    g = graph(atoms=ATOMS+'H1 2 .15 .14 .13 11 .04\n')
    assert len(g.pairs()) == 5
    assert g.neighbours(6) == ()
    assert not g.terminal(6)


@pytest.mark.parametrize('control', ['CONN 12 0 C3', 'CONN 0 C3\nCONN 12 C3'])
def test_conn_defaults_and_last_limit(control):
    assert keys(graph(control).pairs()) == keys(graph().pairs())


@pytest.mark.parametrize('following', ['', '\nCONN 12 C3', '\nCONN 12 0 C3'])
def test_conn_radius_is_retained_when_omitted_or_zero(following):
    assert len(graph('CONN 12 .01 C3'+following).pairs()) == 3


def test_conn_after_atoms_applies_and_after_hklf_does_not():
    assert len(graph(atoms=ATOMS+'CONN 0 C3\n').pairs()) == 2
    assert len(graph(tail='CONN 0 C3\n').pairs()) == 5


def test_missing_conn_warns_but_bind_and_free_reject():
    g = graph('CONN 0 XX')
    assert len(g.pairs()) == 5
    assert g.notes == ['Warning: CONN atom selector XX has no match (line 7)']
    for command in ('BIND C1 XX', 'FREE C1 XX'):
        with pytest.raises(insfile.ShelxError, match='No match'):
            graph(command)


@pytest.mark.parametrize('command', ['CONN', 'CONN 0', 'CONN 12', 'CONN -1 C1',
    'CONN 1.5 C1', 'CONN 12 -1 C1', 'CONN 1 C1_$1', 'BIND C1 C2 C3',
    'FREE C1', 'BIND 1', 'BIND 1.5 2', 'BIND C1_$1 C2_$1'])
def test_unverified_or_invalid_control_forms_fail_closed(command):
    with pytest.raises(insfile.ShelxError):
        graph('EQIV $1 -x,-y,-z\n'+command)


def part_atoms(negative=False):
    text = ATOMS.replace('C2 1', 'PART 1\nC2 1').replace('C3 1', 'PART 2\nC3 1').replace('C4 1', 'PART 0\nC4 1')
    return text.replace('PART 1', 'PART -1').replace('PART 2', 'PART -2') if negative else text


@pytest.mark.parametrize('negative,control,count', [(False, '', 4),
    (False, 'BIND 1 2', 5), (False, 'BIND C2 C3', 4),
    (False, 'BIND C2^a C3^b', 4), (True, '', 4),
    (True, 'BIND -1 -2', 4), (True, 'BIND 1 2', 5)])
def test_signed_part_compatibility_and_explicit_part_links(negative, control, count):
    assert len(graph(control, part_atoms(negative)).pairs()) == count


def test_conn_current_residue_and_element_global_scope():
    atoms = ATOMS.replace('C1 1', 'RESI 1 LIG\nC1 1').replace('C4 1', 'RESI 0\nC4 1')
    assert len(graph(atoms=atoms.replace('C2 1', 'CONN 0 C3\nC2 1')).pairs()) == 2
    assert len(graph(atoms=atoms.replace('C2 1', 'CONN 0 $C\nC2 1')).pairs()) == 0
    assert len(graph('CONN_LIG 0 C3', atoms).pairs()) == 2
    # $C with a residue stands for every carbon atom of it, not for the first one
    everyone = ATOMS.replace('C1 1', 'RESI 1 LIG\nC1 1')
    for control in ('CONN_LIG 0 $C', 'CONN_1 0 $C', 'CONN 0 $C_1', 'CONN_* 0 $C'):
        assert len(graph(control, everyone).pairs()) == 0, control


@pytest.mark.parametrize('command', ['BIND_1 C1 C3', 'BIND_LIG C1 C3'])
def test_bind_residue_suffix(command):
    assert len(graph(command, 'RESI 1 LIG\n'+ATOMS).pairs()) == 6


def test_symmetry_edits_change_only_the_ordinary_atom_row():
    commands = 'EQIV $1 -x,-y,-z\nBIND C1 C6_$1'
    g = graph(commands)
    assert (5, '-x,-y,-z') in {(r.index, r.operation) for r in g.neighbours(0)}
    assert g.neighbours(5) == ()
    assert keys(g.pairs()) == keys(graph('EQIV $1 -x,-y,-z\nBIND C6_$1 C1').pairs())
    assert len(graph(commands+'\nFREE C1 C6_$1').pairs()) == 5


def test_symmetry_composes_along_paths_and_selection_filters_middle_atoms():
    header = HEADER.replace('14 15 16', '10 10 10')
    atoms = 'C1 1 .95 .3 .3 11 .03\nC2 1 .09 .3 .3 11 .03\nC3 1 .23 .3 .3 11 .03\n'
    g = graph(atoms=atoms, header=header)
    assert keys(g.pairs()) == {(0, 1, 'x+1,y,z'), (1, 2, 'x,y,z')}
    assert keys(g.pairs(2)) == {(0, 2, 'x+1,y,z')}
    assert not g.pairs(2, selected={0, 2})
    assert not g.pairs(2, identity_only=True)
    assert len(g.pairs(1, identity_only=True)) == 1
    assert len(graph('EQIV $1 x+1,y,z\nFREE C1 C2_$1', atoms, header=header).neighbours(1)) == 2


@pytest.mark.parametrize('part,count', [(0, 1), (1, 1), (-1, 0)])
def test_negative_part_excludes_own_symmetry_image(part, count):
    atoms = f'PART {part}\nC1 1 .04 .03 .02 11 .03\n'
    assert len(graph(atoms=atoms, header=HEADER.replace('LATT -1', 'LATT 1')).pairs()) == count


def test_atomrefs_and_pairs_keep_signed_parts_and_operations():
    g = graph(atoms=part_atoms(True))
    ref = next(r for r in g.neighbours(0) if r.index == 1)
    assert isinstance(ref, restraints.AtomRef) and ref.part == -1
    a, b = g.pairs()[0]
    assert connectivity.pair_key(a, b) == connectivity.pair_key(b, a)
    assert connectivity.pair_key(a, replace(b, operation='x+1,y,z')) != connectivity.pair_key(a, b)


def test_invalid_graph_order():
    with pytest.raises(ValueError):
        graph().pairs(4)


def test_controls_survive_res_output_unchanged():
    commands = 'CONN 12 .7 C3\nBIND C1 C6 ! explicit connection\nFREE C2 C3'
    m = model(commands)
    assert not m.unsupported
    assert not policy.check(m.ins).errors
    text = write_res.write(m.ins, m.xray_structure, m.free_variables)
    assert all(line in text.splitlines() for line in commands.splitlines())


@pytest.mark.parametrize('kind', ['DELU', 'RIGU'])
def test_noop_control_with_matching_interim_pairs_is_accepted(kind):
    assert not model('CONN 12 C1\n'+kind).unsupported


def test_simu_guard_checks_the_full_pair_set_even_for_noop_control():
    m = model('CONN 12 C1\nSIMU .004 .008 2')
    # C4--C5 is below cctbx's covalent cutoff but above SIMU dmax.
    assert not m.unsupported
    assert (3, 4) not in {tuple(a.index for a in item.atoms) for item in m.similar_adp_restraints}
    assert not model('SIMU .004 .008 2').unsupported


def test_hfix_with_controls_that_change_the_bonds_of_a_parent_is_guarded():
    # shelxl places the hydrogen atoms with the table that these edit, takanawa with the table of smtbx
    m = model('HFIX 33 C1\nFREE C1 C2')
    assert any('CONN/BIND/FREE with riding or idealised' in s for s in m.unsupported)
    assert any('C1' in s and 'C2' in s for s in m.unsupported)


@pytest.mark.parametrize('control', ['CONN 12 C1', 'FREE C4 C5', 'CONN 2 C5'])
def test_hfix_with_controls_that_leave_the_bonds_of_the_parents_alone_is_accepted(control):
    # C1 and its neighbours keep their bonds (the edit is further off, or no edit at all)
    m = model('HFIX 33 C1\n' + control)
    assert not any('CONN/BIND/FREE' in s for s in m.unsupported)


@pytest.mark.parametrize('mn', [7, 8])
@pytest.mark.parametrize('control', ['CONN 0 O1', 'FREE CO1 O1', 'BIND CO1 O2'])
def test_rotating_axis_with_controls_cannot_silently_use_old_connectivity(mn, control):
    from test_build import RES
    text = RES.replace('AFIX 7\n', f'AFIX {mn}\n').replace('HKLF 4', 'RESI 0\n'+control+'\nHKLF 4')
    m = build.build(text)
    assert any('AFIX 7/8 rotation axes' in message for message in m.unsupported)


def test_forward_eqiv_works_and_redefinition_cannot_be_silently_overwritten():
    assert len(graph('BIND C1 C6_$1\nEQIV $1 -x,-y,-z').pairs()) == 6
    with pytest.raises(insfile.ShelxError, match='ALREADY DEFINED'):
        graph('EQIV $1 x,y,z\nEQIV $1 -x,-y,-z\nBIND C1 C6_$1')


def test_isolated_atoms_are_not_terminal_for_simu():
    g = graph('CONN 0 $C')
    assert not any(g.terminal(i) for i in range(6))
    assert not g.neighbours(0)


def test_paths_do_not_join_incompatible_part_endpoints_through_part_zero():
    atoms = ATOMS.replace('C1 1', 'PART 1\nC1 1').replace('C2 1', 'PART 0\nC2 1').replace('C3 1', 'PART 2\nC3 1').replace('C4 1', 'PART 0\nC4 1')
    g = graph(atoms=atoms)
    assert (0, 2, 'x,y,z') not in keys(g.pairs(2))
    assert len(g.pairs(1))+len(g.pairs(2)) == 7


def test_asymmetric_only_paths_do_not_cancel_two_symmetry_operations():
    atoms = ('C1 1 .94 .2 .3 11 .03\nC2 1 .04 .295 .3 11 .03\n'
             'C3 1 .94 .39 .3 11 .03\n')
    g = graph(atoms=atoms)
    assert (0, 2, 'x,y,z') in keys(g.pairs(2))
    assert g.pairs(2, identity_only=True) == ()


def test_special_position_stabilizers_do_not_make_zero_length_self_paths():
    atoms = ('C1 1 0 0 0 10.5 .03\nC2 1 .1 0 0 11 .03\n'
             'C3 1 .2 0 0 11 .03\n')
    g = graph(atoms=atoms, header=HEADER.replace('LATT -1', 'LATT 1'))
    assert len(g.neighbours(0)) == 2
    assert all(g.distance(a.index, b) > 1 for order in (1, 2, 3) for a, b in g.pairs(order))
    assert len(g.pairs(2)) == 3


def test_simu_overlap_with_controls_is_guarded_before_implicit_double_weight():
    m = model('CONN 12 C1\nSIMU .04 .08 2 C1 C2\nSIMU .01 .02 2 C1 C2')
    item, = m.similar_adp_restraints
    assert item.sigma == .02
    assert not m.unsupported


def test_eqiv_after_hklf_cannot_resolve_a_connectivity_reference():
    with pytest.raises(insfile.ShelxError, match='Undefined EQIV'):
        graph('BIND C1 C6_$1', tail='EQIV $1 -x,-y,-z\n')


def test_bind_can_print_an_incoming_conn_zero_edge_without_using_it_in_adp():
    g = graph('CONN 0 C3\nBIND C1 C3')
    assert {r.index for r in g.neighbours(0)} == {1, 2}
    assert not g.neighbours(2)
    assert g.terminal(0)
    assert len(g.pairs()) == 3
    assert len(g.pairs(for_adp=True)) == 2
    assert not g.pairs(2, for_adp=True)


def test_positive_bind_part_numbers_edit_negative_parts_but_not_delus_signed_parts():
    g = graph('BIND 1 2', part_atoms(True))
    assert not g.terminal(1)
    assert sum(len(g.pairs(order)) for order in (1, 2)) == 8
    assert sum(len(g.pairs(order, for_adp=True)) for order in (1, 2)) == 4


REVIEW_HEADER = ('TITL review\nCELL .71073 10 10 10 90 90 90\nLATT -1\nSFAC C\n'
                 'UNIT 3\nL.S. 0\nFVAR 1\n')
REVIEW_ATOMS = ''.join('C%d 1 %.2f .3 .3 11 .03 .04 .05 .001 .002 .003\n' % (i+1, x)
                       for i, x in enumerate((.20, .34, .48)))


def review(commands):
    return build.build(REVIEW_HEADER+commands+'\n'+REVIEW_ATOMS+'HKLF 4\nEND\n')


@pytest.mark.parametrize('commands', ['FREE C1 C2\nISOR .1 .2 C2', 'CONN 0 C3\nISOR .1 .2 C2'])
def test_isor_terminal_sigma_follows_the_new_table(commands):
    item, = review(commands).similar_adp_restraints
    assert item.sigma == .2


def test_isor_non_terminal_sigma_is_accepted_with_a_control():
    assert not review('CONN 12 C1\nISOR .1 .2 C2').unsupported


def test_isor_isolated_atom_is_rejected_when_iotbx_used_the_first_sigma():
    # C2 has no bonds in the new table. iotbx keeps its old two-bond table and gives
    # weight 100 (sigma .1). SHELXL uses .2 here (out/isor-iso/t.lst, rms sigma .2000).
    item, = review('CONN 0 C2\nISOR .1 .2 C2').similar_adp_restraints
    assert item.sigma == .2


def test_isor_originally_isolated_atom_takes_the_second_sigma():
    # C4 has no bonds at all. iotbx gives weight 25 (sigma .2), the same as SHELXL
    # (out/isor-iso2/t.lst, rms sigma .2000), so the guard must accept it.
    header = REVIEW_HEADER.replace('UNIT 3', 'UNIT 4')
    atoms = REVIEW_ATOMS + 'C4 1 .80 .80 .80 11 .03 .04 .05 .001 .002 .003\n'
    m = build.build(header+'FREE C1 C2\nISOR .1 .2 C4\n'+atoms+'HKLF 4\nEND\n')
    assert not m.unsupported


@pytest.mark.parametrize('kind', ['DELU', 'RIGU'])
def test_matching_one_three_sigma_is_accepted(kind):
    assert not review(f'CONN 12 C1\n{kind} .01 .02').unsupported
    assert not review(f'BIND C1 C3\n{kind} .02 .02').unsupported


def test_opposite_sign_same_part_number_is_connected():
    atoms = part_atoms().replace('PART 2', 'PART -1')
    assert len(graph(atoms=atoms).pairs()) == 5


def test_riding_connectivity_keeps_each_negative_component_and_excludes_others():
    atoms = ("PART -1\nC1 1 .1 .1 .1 11 .03\nC2 1 .2 .1 .1 11 .03\n"
             "PART -2\nC3 1 .15 .1 .1 11 .03\n")
    m = model(atoms=atoms)
    table = m.connectivity_table().pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    assert 1 in table[0]
    assert 2 not in table[0]
    assert 2 not in table[1]


def test_riding_connectivity_excludes_negative_self_image():
    m = model(atoms='PART -1\nC1 1 .004 .01 .01 11 .03\n',
              header=HEADER.replace('LATT -1', 'LATT 1'))
    table = m.connectivity_table().pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    assert not table[0]


def test_negative_part_does_not_bond_to_symmetry_image_of_part_zero():
    atoms = ('PART -1\nC1 1 .95 .3 .3 11 .03\n'
             'PART 0\nC2 1 .05 .3 .3 11 .03\n')
    m = model(atoms=atoms, header=HEADER.replace('14 15 16', '10 10 10'))
    assert not m.bond_table().pairs()
    table = m.connectivity_table().pair_asu_table.extract_pair_sym_table(
        skip_j_seq_less_than_i_seq=False, all_interactions_from_inside_asu=True)
    assert not table[0] and not table[1]


# two atoms on one site (a mixed site by EXYZ, or just written at the same coordinates) are not bonded:
# SHELXL lists no bond between them and counts neither as the neighbour of the other (its ISOR end rule
# and its tables; docs/findings/differential-stage34-fixes.md).  C3 and O4 on one site, bonded to C2.
def _mixed(second_site):
    rows = ['C1 1 %.9f %.9f %.9f 11 .03 .04 =\n .05 .001 .002 .003\n' % (2/14, 2/15, 2/16),
            'C2 1 %.9f %.9f %.9f 11 .03 .04 =\n .05 .001 .002 .003\n' % (3.45/14, 2/15, 2/16),
            'C3 1 %.9f %.9f %.9f 11 .03 .04 =\n .05 .001 .002 .003\n' % (4.25/14, 3.2/15, 2.18/16),
            'O4 1 %.9f %.9f %.9f 11 .03 .04 =\n .05 .001 .002 .003\n' % (
                (4.25 + second_site[0])/14, (3.2 + second_site[1])/15, (2.18 + second_site[2])/16)]
    return rows


@pytest.mark.parametrize('form', ['plain', 'exyz', 'parts'])
def test_atoms_on_one_site_are_not_bonded_and_the_partner_is_not_a_neighbour(form):
    rows = _mixed((0, 0, 0))
    commands = ''
    if form == 'exyz':
        commands = 'EXYZ C3 O4\nEADP C3 O4'
    elif form == 'parts':
        rows[2], rows[3] = 'PART 1\n' + rows[2], 'PART 2\n' + rows[3] + 'PART 0\n'
    g = graph(commands, atoms=''.join(rows))
    assert {r.index for r in g.neighbours(2)} == {1}
    assert {r.index for r in g.neighbours(3)} == {1}
    assert {r.index for r in g.neighbours(1)} == {0, 2, 3}      # C2 keeps both
    assert g.terminal(2) and g.terminal(3) and g.isor_end(2) and g.isor_end(3)
    assert not any(index in (2, 3) and other in (2, 3) for index, other in
                   ((i, r.index) for i in range(4) for r in g.neighbours(i)))


def test_atoms_a_little_apart_are_still_bonded():
    """The rule is for atoms on one site; 0.3 A apart they are bonded by the radii as before
    (SHELXL's limit for a short distance was not looked for)."""
    g = graph(atoms=''.join(_mixed((.3, 0, 0))))
    assert 3 in {r.index for r in g.neighbours(2)} and 2 in {r.index for r in g.neighbours(3)}
    assert not g.terminal(2)
