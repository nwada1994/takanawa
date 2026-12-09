"""Formatting of the printed heavy-atom graph."""
from takanawa import bond_listing, job
from takanawa.shelx import build


def make_graph(extra=''):
    text = ('TITL graph\nCELL .71073 14 15 16 90 90 90\n'
            'LATT 1\nSFAC C H O\nUNIT 6 1 0\nFVAR 1\n' + extra +
            'C1 1 .142857143 .133333333 .125 11 .03\n'
            'C2 1 .246428571 .133333333 .125 11 .03\n'
            'C3 1 .428571429 .333333333 .3125 11 .03\n'
            'H1 2 .15 .14 .13 11 .04\nHKLF 4\nEND\n')
    return build.build(text).bond_table()


def test_connectivity_includes_sfac_and_excludes_hydrogen():
    lines = bond_listing.connectivity_lines(make_graph())
    assert lines[0] == ' Covalent radii and connectivity table for  graph'.ljust(119)
    assert lines[1:5] == [' C      0.760', ' H      0.310', ' O      0.660', '']
    assert lines[5:8] == [' C1 - C2', ' C2 - C1', ' C3 - no bonds found']
    assert not any(line.startswith(' H1 -') for line in lines)


def test_explicit_equivalent_keeps_its_number():
    lines = bond_listing.connectivity_lines(
        make_graph('EQIV $5 -x,-y,-z\nBIND C1 C3_$5\n'))
    assert ' C1 - C2 C3_$5' in lines
    assert ' $5   -x, -y, -z' in lines


def test_part_precedes_symmetry_suffix():
    from takanawa.shelx import restraints
    graph = make_graph()
    graph.ins.atoms[0].part = 1
    op = bond_listing.Operators(graph.ins)
    assert op.name(restraints.AtomRef(0, '-x,-y,-z', 1)) == 'C1^a_$1'


def test_bond_hydrogen_uses_input_image_and_keeps_heavy_neighbour_first():
    from takanawa.shelx import build
    text = ('TITL h\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C H\n'
            'UNIT 4 2\nFVAR 1\nBOND $H\n'
            'C1 1 .04 .2 .3 11 .03\nC2 1 .94 .2 .3 11 .03\n'
            'H1 2 .98 .2 .3 11 .04\nHKLF 4\nEND\n')
    graph = build.build(text).bond_table()
    hydrogen = bond_listing.hydrogen_neighbours(graph)
    assert hydrogen[0] == []
    assert [r.index for r in hydrogen[1]] == [2]
    lines, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                           include_h=True, hydrogens=hydrogen)
    assert not notes
    assert sum(line.startswith(' H1 ') for line in lines) == 1


def test_unused_tritium_sfac_uses_hydrogen_radius():
    graph = make_graph()
    graph.ins.sfac[-1] = 'T'
    assert ' T      0.310' in bond_listing.connectivity_lines(graph)


def test_hydrogen_part_uses_absolute_part_number():
    graph = make_graph()
    graph.ins.atoms[0].part = -1
    graph.ins.atoms[3].part = 1
    assert [r.index for r in bond_listing.hydrogen_neighbours(graph)[0]] == [3]
    graph.ins.atoms[3].part = 2
    assert bond_listing.hydrogen_neighbours(graph)[0] == []


def test_covariance_failure_names_each_affected_row():
    graph = make_graph()

    class FailedRefinement:
        def build_covariance(self):
            raise ValueError('unavailable')

        model = type('Model', (), {'afix_groups': []})()

    lines, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                           FailedRefinement(), has_su=True)
    assert 'C1-C2' in notes['su not calculated (covariance: unavailable)']
    assert any(line.startswith(' C2 ') for line in lines)


def test_coincident_unshared_neighbours_and_centres_are_kept():
    from takanawa.shelx import build
    text = ('TITL overlap\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C\n'
            'UNIT 6\nFVAR 1\nBOND\n'
            'C1 1 .2 .2 .2 11 .03\nC2 1 .3 .2 .2 11 .03\n'
            'C3 1 .2 .2 .2 11 .03\nHKLF 4\nEND\n')
    graph = build.build(text).bond_table()
    assert {r.index for r in bond_listing.display_neighbours(graph, 1)} == {0, 2}
    lines, _ = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins))
    assert any(line.startswith(' C1 -') for line in lines)
    assert any(line.startswith(' C3 -') for line in lines)


def test_legend_includes_unused_eqiv_when_generated_operator_is_used():
    from takanawa.shelx.restraints import AtomRef
    graph = make_graph('EQIV $5 -x,-y,-z\n')
    operators = bond_listing.Operators(graph.ins)
    assert operators.legend() == []
    assert operators.name(AtomRef(0, 'x+1,y,z')) == 'C1_$1'
    assert operators.legend()[:3] == [' Operators for generating equivalent atoms:',
                                      ' $1   x+1, y, z', ' $5   -x, -y, -z']


def test_uncertain_rows_are_summarized_without_omitting_the_count():
    assert bond_listing.summarize_warnings(['a', 'b', 'c', 'd', 'e']) == (
        'a; b; c; and 2 more')
    assert bond_listing.summarize_warnings(['a', 'b']) == 'a; b'


def test_generated_operators_are_numbered_as_shelxl_does():
    # the contact across the cell edge: SHELXL numbers the operation applied to the atom of the
    # lower number first (C2 - C1_$1), then the other one (C1 - C2_$2)
    text = ('TITL edge\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C\nUNIT 2\nFVAR 1\n'
            'C1 1 .04 .2 .3 11 .03\nC2 1 .94 .2 .3 11 .03\nHKLF 4\nEND\n')
    graph = build.build(text).bond_table()
    lines = bond_listing.connectivity_lines(graph)
    assert ' C1 - C2_$2' in lines and ' C2 - C1_$1' in lines
    assert ' $1   x+1, y, z' in lines and ' $2   x-1, y, z' in lines


def make_edge(extra=''):
    """Two carbon atoms 1.4 A apart across the cell edge: two generated operations, no equal distance."""
    text = ('TITL edge\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C\nUNIT 2\nFVAR 1\n' + extra +
            'C1 1 .04 .2 .3 11 .03\nC2 1 .94 .2 .3 11 .03\nHKLF 4\nEND\n')
    return build.build(text).bond_table()


def test_operator_numbers_are_named_only_where_they_can_differ():
    graph = make_edge()
    assert bond_listing.operator_order_warnings(graph, bond_listing.Operators(graph.ins)) == []
    warnings = bond_listing.operator_order_warnings(graph, bond_listing.Operators(graph.ins),
                                                    equal_distances=True)
    assert [w.split(':')[0] for w in warnings] == ['C1', 'C2']


def test_equal_distances_with_a_single_generated_operation_name_nothing():
    """One generated operation is $1 whatever the order of the rows."""
    text = ('TITL centre\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C\nUNIT 2\nFVAR 1\n'
            'C1 1 .05 0 0 11 .03\nHKLF 4\nEND\n')
    graph = build.build(text).bond_table()
    operators = bond_listing.Operators(graph.ins)
    bond_listing.connectivity_lines(graph, operators)
    assert any(ref.operation != bond_listing.IDENTITY
               for ref in bond_listing.display_neighbours(graph, 0))
    assert bond_listing.operator_order_warnings(graph, operators, equal_distances=True) == []


def test_an_htab_with_an_eqiv_or_a_negative_part_names_the_operators_too():
    graph = make_edge('HTAB C1 C2_$5\nEQIV $5 -x,-y,-z\n')
    assert len(bond_listing.operator_order_warnings(graph, bond_listing.Operators(graph.ins))) == 2
    graph = make_edge()
    graph.ins.atoms[0].part = -1
    assert len(bond_listing.operator_order_warnings(graph, bond_listing.Operators(graph.ins))) == 2


def make_riding_graph():
    text = ('TITL h\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C H\nUNIT 4 1\nFVAR 1\nBOND $H\n'
            'C1 1 .1 .2 .3 11 .03\nC2 1 .1 .1 .3 11 .03\nH1 2 .1 .264 .3 11 .04\nHKLF 4\nEND\n')
    return build.build(text).bond_table()


class FakeRefinement:
    """Only the AFIX groups are used; the covariance fails, so that the rows are still written."""
    def __init__(self, *groups):
        self.model = type('Model', (), {'afix_groups': list(groups)})()

    def build_covariance(self):
        raise ValueError('none')


def riding_group(mn, kind, pivot, sizeable=False):
    from takanawa.shelx.model import AfixGroup
    return AfixGroup(mn, 1, kind, pivot, [2], sizeable=sizeable)


def test_riding_hydrogen_at_its_parent_needs_no_warning():
    graph = make_riding_graph()
    for group in (riding_group(43, 'riding_h', 0), riding_group(44, 'riding_h', 0, True),
                  riding_group(3, 'riding', 0), riding_group(7, 'rotating', 0)):
        _, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                           FakeRefinement(group), has_su=True, include_h=True)
        assert 'su: riding atom not at its parent, not verified' not in notes


def test_riding_hydrogen_away_from_its_parent_is_named():
    graph = make_riding_graph()
    _, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                       FakeRefinement(riding_group(43, 'riding_h', 1)),
                                       has_su=True, include_h=True)
    rows = notes['su: riding atom not at its parent, not verified']
    assert 'C1-H1' in rows


def test_atoms_of_an_afix_n_1_or_2_group_or_a_placed_group_are_named_without_su():
    graph = make_riding_graph()
    placed = riding_group(31, 'fixed', None)
    placed.placed = True
    for group in (riding_group(21, 'fixed', None), placed):
        _, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                           FakeRefinement(group), has_su=True, include_h=True)
        assert 'C1-H1' in notes['su: AFIX n = 1 or 2, or placed atom, not verified']
    _, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                       FakeRefinement(riding_group(21, 'fixed', None)),
                                       has_su=False, include_h=True)
    assert not any('AFIX n = 1 or 2' in reason for reason in notes)


def test_rigid_group_rows_in_one_operation_have_no_su_and_rows_in_two_are_named():
    from takanawa.shelx.model import AfixGroup
    group = AfixGroup(56, 1, 'rigid', None, [0, 1])
    graph = make_edge()          # C1 and C2 are neighbours across the cell edge, in two operations
    _, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                       FakeRefinement(group), has_su=True)
    rows = notes['su: rigid group atoms in different symmetry operations, not verified']
    assert len(rows) == 2 and sorted(row.split('-')[0] for row in rows) == ['C1', 'C2']
    graph = make_graph()         # C1 and C2 are neighbours in the identity operation only
    _, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins),
                                       FakeRefinement(AfixGroup(56, 1, 'rigid', None, [0, 1])),
                                       has_su=True)
    assert not any('rigid' in reason for reason in notes)


def test_hydrogen_images_listed_by_shelxl_or_not_are_told_apart():
    from cctbx import sgtbx
    site = (0., .3, .25)
    assert bond_listing.verified_hydrogen_image(sgtbx.rt_mx('x+1,y,z'), site)
    assert bond_listing.verified_hydrogen_image(sgtbx.rt_mx('-x,y,-z+1/2'), site)    # two-fold through the site
    assert not bond_listing.verified_hydrogen_image(sgtbx.rt_mx('-x+1/2,y,-z'), site)  # not through the site
    assert not bond_listing.verified_hydrogen_image(sgtbx.rt_mx('-y,x-y,z'), (0., 0., .3))     # three-fold


def test_notes_become_one_warning_for_each_reason():
    notes = {}
    for row in ('a', 'b', 'c', 'd'):
        bond_listing.add_note(notes, 'first reason', row)
    bond_listing.add_note(notes, 'second reason', 'x')
    assert bond_listing.note_lines(notes) == ['Warning: BOND first reason: a; b; c; and 1 more',
                                              'Warning: BOND second reason: x']


def test_an_sfac_label_without_a_radius_is_written_and_named():
    graph = make_graph()
    graph.ins.sfac[-1] = 'Q'
    notes = {}
    lines = bond_listing.connectivity_lines(graph, notes=notes)
    assert ' Q      0.000' in lines
    assert notes == {'has no radius for the SFAC label (0.000 written)': ['Q']}


def test_deuterium_has_a_radius_and_is_not_listed_as_a_centre():
    graph = make_graph()
    graph.ins.sfac[1] = 'D'
    lines = bond_listing.connectivity_lines(graph)
    assert ' D      0.310' in lines


BOND_TEXT = ('TITL b\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C\nUNIT 2\nL.S. 0\n%s\n'
             'FVAR 1\nC1 1 .142857143 .133333333 .125 11 .03\nC2 1 .246428571 .133333333 .125 11 .03\n'
             'HKLF 4\nEND\n')


def run_bond(tmp_path, bond):
    import io
    import probe
    text = BOND_TEXT % bond
    (tmp_path / 'x.ins').write_text(text)
    (tmp_path / 'x.hkl').write_text(probe.hkl_text(text))
    stream = io.StringIO()
    job.run(str(tmp_path / 'x'), threads=1, stream=stream)
    return (tmp_path / 'x.lst').read_text(), stream.getvalue()


def test_bond_with_atom_names_only_writes_no_table_and_warns(tmp_path):
    lst, out = run_bond(tmp_path, 'BOND C1')
    assert ' Bond lengths and angles' not in lst
    assert 'BOND selection not verified (no table is written' in out and 'BOND C1' in out


def test_bond_with_atom_names_beside_a_plain_bond_keeps_the_table(tmp_path):
    lst, out = run_bond(tmp_path, 'BOND\nBOND C1')
    assert ' Bond lengths and angles' in lst
    assert 'BOND selection not verified: BOND C1' in out


def test_bond_with_two_atom_names_writes_no_block_and_says_shelxl_writes_one(tmp_path):
    lst, out = run_bond(tmp_path, 'BOND C1 C2')
    assert ' Bond lengths and angles' not in lst
    assert ('BOND selection not verified (no table is written; shelxl writes one block for two '
            'atom names, which takanawa does not): BOND C1 C2') in out


def test_bond_with_two_atom_names_beside_a_plain_bond_is_named(tmp_path):
    lst, out = run_bond(tmp_path, 'BOND\nBOND C1 C2')
    assert ' Bond lengths and angles' in lst
    assert ('BOND selection not verified (shelxl writes one block for two atom names, which takanawa '
            'does not): BOND C1 C2') in out


def test_bond_tables_come_before_the_fmap_lines_and_the_merged_r1(tmp_path):
    lst, _ = run_bond(tmp_path, 'BOND\nFMAP 2')
    assert (lst.index(' Bond lengths and angles') < lst.index(' FMAP and GRID set by program')
            < lst.index(' R1 =  ', lst.index(' FMAP and GRID set by program')))
    assert '\n\n\n Bond lengths and angles\n' in lst


def test_no_section_when_the_heavy_atoms_have_no_bond_at_all():
    # SHELXL writes neither the heading nor the blocks (also not those of the H atoms of BOND $H)
    text = ('TITL none\nCELL .71073 14 15 16 90 90 90\nLATT 1\nSFAC C H\nUNIT 2 1\nFVAR 1\nBOND $H\n'
            'C1 1 .1 .2 .3 11 .03\nH1 2 .1 .264 .3 11 .04\nC2 1 .6 .7 .8 11 .03\nHKLF 4\nEND\n')
    graph = build.build(text).bond_table()
    lines, notes = bond_listing.bond_lines(graph, bond_listing.Operators(graph.ins), include_h=True)
    assert lines == [] and not notes
    bonded = make_riding_graph()          # C1 and C2 are bonded
    lines, _ = bond_listing.bond_lines(bonded, bond_listing.Operators(bonded.ins), include_h=True)
    assert lines[0] == ' Bond lengths and angles'
