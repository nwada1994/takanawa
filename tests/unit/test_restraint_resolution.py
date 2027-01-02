"""Name resolution does not need SHELXL, a reflection file, or cctbx."""
import pytest

from takanawa.shelx import insfile, restraints

HEADER = 'TITL names\nCELL .71073 10 11 12 90 90 90\nLATT -1\nSFAC C H\nUNIT 6 2\nFVAR 1\n'
ATOMS = ('C1 1 .1 .2 .3 11 .03\nH1 2 .12 .2 .3 11 .04\n'
         'C2 1 .2 .2 .3 11 .03\nC3 1 .3 .2 .3 11 .04\n'
         'C4 1 .4 .2 .3 11 .03\nC5 1 .5 .2 .3 11 .03\nC6 1 .6 .2 .3 11 .03\n')


def read(commands='', atoms=ATOMS, tail=''):
    return insfile.read(HEADER+commands+atoms+'HKLF 4\n'+tail+'END\n')


def resolved(commands='', atoms=ATOMS):
    return restraints.resolve_instructions(read(commands, atoms))


def indices(items):
    return tuple(a.index for a in items)


def test_ir_preserves_source_position_suffix_numbers_and_same_location():
    ins = read('DFIX_0 1.5 .03 C1 C2 =\n C3 C4\n',
               ATOMS.replace('C4 1', 'SAME .02 .04 C1 > C3\nC4 1'))
    dfix, same = restraints.read_instructions(ins)
    assert dfix.record.text == 'DFIX_0 1.5 .03 C1 C2 =\n C3 C4'
    assert dfix.suffix == '0'
    assert dfix.numbers == (1.5, .03)
    assert dfix.tokens == ('C1', 'C2', 'C3', 'C4')
    assert same.atom_position == 4  # H is retained in the input position
    assert ins.records[same.position] is same.record
    assert same.record.first_line == ins.atoms[4].record.first_line-1


@pytest.mark.parametrize('keyword,numbers,expected', [
    ('DFIX','1.5',(1.5,.02)), ('DANG','2.5',(2.5,.04)),
    ('SADI','',(.02,)), ('FLAT','',(.1,)), ('CHIV','',(0.,.1)),
    ('DELU','',(.01,.01)), ('DELU','.03',(.03,.03)),
    ('SAME','',(.02,.04)), ('SAME','.03',(.03,.06)),
    ('SIMU','',(.04,.08,2.)), ('SIMU','.03',(.03,.06,2.)),
    ('RIGU','',(.004,.004)), ('RIGU','.03',(.03,.03)),
    ('ISOR','',(.1,.2)), ('ISOR','.03',(.03,.06)),
    ('BUMP','',(.02,)), ('XNPD','',(.001,)), ('XNPD','-.002',(-.002,)),
    ('SUMP','1 .01 1 2 1 3',(1.,.01,1.,2.,1.,3.))])
def test_effective_parameters(keyword,numbers,expected):
    instruction, = restraints.read_instructions(read(keyword+' '+numbers+'\n'))
    assert instruction.parameters == pytest.approx(expected)


def test_defs_is_ordered_partial_and_does_not_affect_isor_rigu():
    ins = read('DFIX 1.5 C1 C2\nDEFS .03 .2 .005 .06 .9\n'
               'DFIX 1.5 C1 C2\nDANG 2.5 C1 C3\nSADI C1 C2 C3 C4\n'
               'SAME C1 C2\nFLAT C1 > C4\nCHIV C3\nDELU\nSIMU\nISOR\nRIGU\n'
               'DEFS .05\nDFIX 1.5 C1 C2\n')
    items = restraints.read_instructions(ins)
    assert [x.parameters for x in items] == [
        (1.5,.02), (1.5,.03), (2.5,.06), (.03,), (.03,.06), (.2,),
        (0.,.2), (.005,.005), (.06,.12,2.), (.1,.2), (.004,.004), (1.5,.05)]
    assert items[-1].defaults.maxsof == .9
    assert items[-1].defaults.ss == .06
    assert items[0].defaults.sd == .02


def residue_atoms():
    return ('RESI 1 LIG\n'+ATOMS+'RESI 2 LIG\n'+ATOMS+
            'RESI 3 ALT\n'+ATOMS+'RESI 0\n'+ATOMS)


@pytest.mark.parametrize('suffix,count,residues', [('1',1,[1]),('lig',2,[1,2]),
                                                  ('*',3,[1,2,3])])
def test_instruction_residues(suffix,count,residues):
    items = resolved('DFIX_'+suffix+' 1.5 C1 C2\n',residue_atoms())
    assert len(items) == count
    assert [x.residue for x in items] == residues
    assert [len(x.pairs) for x in items] == [1]*count


def test_default_residue_zero_and_explicit_atom_residue():
    items = resolved(atoms=ATOMS+'RESI 7 LIG\n'+ATOMS+
                     'DFIX 1.5 C1 C2_2\nRESI 2 LIG\n'+ATOMS)
    assert items[0].residue == 0
    assert items[0].instruction.residue == 7  # preserve source context separately
    assert indices(items[0].pairs[0]) == (0,16)


@pytest.mark.parametrize('token', ['C1 > C4', 'C1>C4', 'C1> C4', 'C1 >C4'])
def test_range_skips_interior_h_and_accepts_attached_operators(token):
    item, = resolved('FLAT '+token+'\n')
    assert indices(item.atoms) == (0,2,3,4)


def test_distance_ranges_are_refused_before_pairing():
    with pytest.raises(insfile.ShelxError, match='> NOT ALLOWED HERE'):
        resolved('DFIX 1 H1 > C3\n')


def test_range_crosses_residues_in_complete_file_order():
    item, = resolved('FLAT C5_1 > C2_2\n',residue_atoms())
    assert indices(item.atoms) == (5,6,7,9)


@pytest.mark.parametrize('kw', sorted(restraints.COMMANDS-{'SAME'}))
def test_reverse_is_only_accepted_for_same(kw):
    with pytest.raises(insfile.ShelxError,match=('ATOM NAMES NOT ALLOWED' if kw in ('BUMP', 'XNPD', 'SUMP') else
            '< NOT ALLOWED HERE')):
        resolved(kw+' 1 .01 C5 < C1\n')


def test_same_reverse_preserves_order_and_location():
    item, = resolved(atoms=ATOMS.replace('C4 1','SAME C6 < C4\nC4 1'))
    assert indices(item.atoms) == (6,5,4)
    assert item.instruction.atom_position == 4
    with pytest.raises(ValueError,match='Not an atom-pair'):
        item.pairs


@pytest.mark.parametrize('token',['XX','C1 > XX'])
@pytest.mark.parametrize('suffix',['','_1'])
def test_missing_atoms_are_errors_including_range_ends(token,suffix):
    with pytest.raises(insfile.ShelxError,match='No match for XX in FLAT'):
        resolved('FLAT'+suffix+' '+token+'\n',residue_atoms())


@pytest.mark.parametrize('suffix', ['_LIG', '_*'])
def test_missing_class_selector_skips_whole_residue(suffix):
    atoms = residue_atoms().replace('RESI 2 LIG\nC1 ', 'RESI 2 LIG\nXX ')
    items = resolved('DFIX'+suffix+' 2 C3 C4 C1 C2\n', atoms)
    assert 2 not in [item.residue for item in items]
    assert all(len(item.pairs) == 2 for item in items)
    assert resolved('FLAT'+suffix+' C1 > XX C3\n', residue_atoms()) == ()
    # the number on a name of a class or * line is not used: there is no residue 12, and XX is in residue 2 only
    numbered, plain = ([(item.residue, item.selections) for item in resolved('DFIX'+suffix+' 2 C3 '+name+'\n', atoms)]
                       for name in ('XX_12', 'XX'))
    assert numbered == plain != []
    with pytest.raises(insfile.ShelxError, match='No match for XX_12'):
        resolved('DFIX_1 2 C1 XX_12\n', atoms)


@pytest.mark.parametrize('kw', ['FLAT', 'ISOR', 'RIGU', 'SIMU', 'DELU'])
def test_eqiv_range_bounds(kw):
    prefix = 'EQIV $1 -X,-Y,-Z\n'+kw+' .0001 '
    assert resolved(prefix+'C1_$1 > C5_$1\n') == ()
    item, = resolved(prefix+'C1 > C5_$1\n')
    assert indices(item.atoms) == (0,)
    with pytest.raises(insfile.ShelxError, match='INCORRECT USE OF > OR <'):
        resolved(prefix+'C1_$1 > C5\n')


def lists(atoms, item, commands=''):
    """The atom lists that FLAT and SAME make of the atoms of a resolved instruction."""
    from takanawa.restraints import _lists_of_parts
    ins = insfile.read(HEADER + commands + atoms + 'HKLF 4\nEND\n')
    return [indices(group) for group in _lists_of_parts(ins, item.ordered_atoms or item.atoms)]


@pytest.mark.parametrize('parts', [(1,2), (-1,-2)])
def test_part_ranges_keep_unique_sites_and_separate_ordered_groups(parts):
    parts_input = part_atoms(*parts)
    item, = resolved('FLAT C1 > C3\n', part_atoms(*parts))
    assert len(item.atoms) == len(set(item.atoms)) == 5
    assert lists(parts_input, item) == [(2,3,4), (0,1,4)]        # (the list of the first PART last, as shelxl lists them)
    # a tag chooses the start, not the atoms between: shelxl takes every atom from the first start to the last end
    tagged, = resolved('FLAT C1^a > C3\n', part_atoms(*parts))
    assert lists(parts_input, tagged) == [(2,3,4), (0,1,4)]
    assert tagged.ambiguous_ends == ()
    assert item.ambiguous_ends == ('C1',)


def test_parts_that_bind_links_are_one_list():
    # shelxl: BIND 1 2 links PART 1 and 2, not PART -1 and -2, which BIND -1 -2 does (docs/findings/same.md)
    item, = resolved('FLAT C1 > C3\n', part_atoms(1, 2))
    assert lists(part_atoms(1, 2), item, 'BIND 1 2\n') == [(0, 1, 2, 3, 4)]
    item, = resolved('FLAT C1 > C3\n', part_atoms(-1, -2))
    assert lists(part_atoms(-1, -2), item, 'BIND 1 2\n') == [(2, 3, 4), (0, 1, 4)]
    assert lists(part_atoms(-1, -2), item, 'BIND -1 -2\n') == [(0, 1, 2, 3, 4)]


@pytest.mark.parametrize('links,parts,expected', [
    ('', (1, 2), 2), ('BIND 1 2\n', (1, 2), 4), ('BIND 1 2\n', (-1, -2), 2), ('BIND -1 -2\n', (-1, -2), 4), ('BIND 1 3\n', (1, 2), 2)])
def test_pairs_over_two_parts_need_a_bind_of_the_parts(links, parts, expected):
    # shelxl's number of restraints of DFIX 1.5 C1 C2 with both names in both PARTs
    atoms = 'PART %d\nC1 1 .1 .2 .3 11 .03\nC2 1 .2 .2 .3 11 .03\nPART %d\nC1 1 .1 .4 .3 11 .03\nC2 1 .2 .4 .3 11 .03\nPART 0\n' % parts
    item, = resolved(links + 'DFIX 1.5 C1 C2\n', atoms)
    assert len(item.pairs) == expected


def test_part_range_groups_keep_each_parts_file_order_between_explicit_selectors():
    atoms = ('PART 1\nC1 1 .1 .2 .3 11 .03\nC2 1 .2 .2 .3 11 .03\n'
             'C3 1 .3 .3 .3 11 .03\nPART 2\nC1 1 .1 .4 .3 11 .03\n'
             'C3 1 .3 .4 .3 11 .03\nC2 1 .2 .4 .3 11 .03\n'
             'PART 0\nC4 1 .4 .5 .3 11 .03\nC5 1 .5 .5 .3 11 .03\n')
    parts_input = atoms
    item, = resolved('FLAT C5 C1 > C4\n', atoms)
    assert lists(parts_input, item) == [(7,3,4,5,6), (7,0,1,2,6)]


def test_eqiv_is_per_reference_and_allows_forward_definition():
    item, = resolved('EQIV $4 1-X, Y, -Z\nDFIX 3 C1 C2_$4\n')
    a,b = item.pairs[0]
    assert a.operation == restraints.IDENTITY and a.symmetry is None
    assert b.operation == '1-x,y,-z' and b.symmetry == 4
    forward, = resolved('DFIX 3 C1 C2_$4\nEQIV $4 1-X,Y,-Z\n')
    assert forward.pairs == item.pairs
    with pytest.raises(insfile.ShelxError,match='Undefined EQIV'):
        resolved('DFIX 3 C1 C2_$4\n')


def part_atoms(first=1,second=2):
    return ('PART %d\nC1 1 .1 .2 .3 11 .03\nC2 1 .2 .2 .3 11 .03\n'
            'PART %d\nC1 1 .3 .4 .5 11 .03\nC2 1 .4 .4 .5 11 .03\n'
            'PART 0\nC3 1 .5 .5 .5 11 .03\n')%(first,second)


@pytest.mark.parametrize('parts',[(1,2),(-1,-2),(1,-2)])
def test_pair_expansion_matches_parts_and_shared_part_zero(parts):
    a,b = resolved('DFIX 2 C1 C2\nDFIX 3 C3 C1\n',part_atoms(*parts))
    assert [indices(pair) for pair in a.pairs] == [(0,1),(2,3)]
    assert [indices(pair) for pair in b.pairs] == [(4,0),(4,2)]
    assert tuple(ref.part for ref in a.atoms) == (parts[0],parts[1],parts[0],parts[1])


@pytest.mark.parametrize('parts',[(1,2),(-1,-2)])
def test_part_tags_choose_absolute_part_and_cross_parts_do_not_form_pairs(parts):
    a,b = resolved('DFIX 2 C1^b C2^b\nDFIX 2 C1^a C2^b\n',part_atoms(*parts))
    assert [indices(pair) for pair in a.pairs] == [(2,3)]
    assert b.pairs == ()


@pytest.mark.parametrize('token',['C2^b_$1','C2_$1^b'])
def test_eqiv_and_part_tag_both_orders(token):
    item, = resolved('EQIV $1 -X,-Y,-Z\nDFIX 9 C1^b '+token+'\n',part_atoms())
    assert [indices(pair) for pair in item.pairs] == [(2,3)]
    assert item.pairs[0][1].operation == '-x,-y,-z'


def test_unqualified_eqiv_selects_first_disorder_site():
    item, = resolved('EQIV $1 -X,-Y,-Z\nDFIX 9 C1 C2_$1\n',part_atoms())
    assert [indices(pair) for pair in item.pairs] == [(0,1)]


@pytest.mark.parametrize('kw',sorted(restraints.ALL_ATOMS_COMMANDS))
def test_implicit_nonhydrogen_list_is_per_residue(kw):
    item, = resolved(kw+'_2\n',residue_atoms())
    assert indices(item.atoms) == (7,9,10,11,12,13)


def test_elements_and_last():
    a,b = resolved('ISOR $C\nISOR C4>LAST\n')
    assert indices(a.atoms) == (0,2,3,4,5,6)
    assert indices(b.atoms) == (4,5,6)


def test_riding_h_is_a_valid_reference():
    atoms = ATOMS.replace('H1 2 .12 .2 .3 11 .04', 'AFIX 13\nH1 2 .12 .2 .3 11 -1.2\nAFIX 0')
    item, = resolved('DFIX 1 C1 H1\n', atoms)
    assert indices(item.pairs[0]) == (0,1)


def test_unsupported_commands_are_read_but_do_not_invent_atom_pairs():
    items = resolved('SUMP 1 .01 1 2 1 3\nBUMP .02\nXNPD\n')
    assert [x.instruction.keyword for x in items] == ['SUMP','BUMP','XNPD']
    assert [x.atoms for x in items] == [(),(),()]


def test_hklf_and_fragments_are_boundaries():
    ins = read('FRAG 17\nDFIX 2 XX YY\nFEND\nDFIX 1 C1 C2\n',tail='DFIX 3 XX YY\n')
    items = restraints.resolve_instructions(ins)
    assert len(items) == 1 and indices(items[0].pairs[0]) == (0,2)


def test_relative_residue_bounded_observations_are_not_numeric_addition():
    assert resolved('DFIX_LIG 3 C1 C2_+\n',residue_atoms()) == ()
    with pytest.raises(insfile.ShelxError,match='ODD NUMBER OF ENTRIES FOR DFIX_1'):
        resolved('DFIX_1 3 C1 C2_+\n',residue_atoms())
    with pytest.raises(insfile.ShelxError,match='INCORRECT USE'):
        resolved('DFIX 3 C1 C2_+\n',residue_atoms())


@pytest.mark.parametrize('command, message', [
    ('DANG 3 C1 C2_+', 'INCORRECT USE'), ('FLAT_1 C1 C2_+ C3', 'INCORRECT USE'), ('SAME_LIG C1_+ C2', 'INCORRECT USE'),
    ('FLAT_* C1 > C2_+', 'range > or < together with _\\+'),
])
def test_relative_forms_that_are_refused(command, message):
    with pytest.raises(insfile.ShelxError, match=message):
        resolved(command+'\n', residue_atoms())


@pytest.mark.parametrize('token', ['C2_1_$1', 'C2_$1_1', 'C2_1_2', 'C2_$1_$2'])
def test_compound_input_suffixes_are_refused(token):
    with pytest.raises(insfile.ShelxError, match='BAD ATOM SELECTOR'):
        resolved('EQIV $1 x+1,y,z\nDFIX_1 2 C1 '+token+'\n', residue_atoms())


def test_zero_suffix_under_numeric_command_validates_then_omits_entries():
    atoms = ATOMS+'RESI 3 DOD\nC7 1 .1 .3 .3 11 .03\n'
    assert resolved('DFIX_3 2 C1_0 C2_0\n', atoms) == ()
    with pytest.raises(insfile.ShelxError, match='ODD NUMBER OF ENTRIES'):
        resolved('DFIX_3 2 C7 C1_0\n', atoms)
    with pytest.raises(insfile.ShelxError, match='No match for C7_0'):
        resolved('DFIX_3 2 C7 C7_0\n', atoms)


def test_zero_suffix_under_class_command_uses_each_expanded_residue():
    item, = resolved('DFIX_LIG 2 C1 C2_0\n', 'RESI 3 LIG\n'+ATOMS)
    assert indices(item.pairs[0]) == (0, 2)
    assert resolved('DFIX_LIG 2 C1 C2_0\n', ATOMS+
                    'RESI 3 LIG\nC1 1 .1 .3 .3 11 .03\n') == ()


@pytest.mark.parametrize('keyword', ['DANG', 'SADI', 'ISOR'])
def test_unobserved_zero_suffix_combinations_are_refused(keyword):
    with pytest.raises(insfile.ShelxError, match='Explicit _0'):
        resolved(keyword+'_1 2 C1 C2_0\n', residue_atoms())


def test_sadi_odd_entries_are_refused_at_resolution():
    with pytest.raises(insfile.ShelxError, match='ODD NUMBER OF ENTRIES FOR SADI'):
        resolved('SADI C1 C2 C3 C4 C5\n')


@pytest.mark.parametrize('keyword', ['DFIX 2 C1 C2', 'ISOR'])
def test_wildcard_does_not_include_residue_zero(keyword):
    command, *args = keyword.split()
    assert resolved(command+'_* '+' '.join(args)+'\n') == ()


def test_class_eqiv_is_refused_without_blocking_numeric_command_suffix():
    with pytest.raises(insfile.ShelxError, match='EQIV references with a DFIX class'):
        resolved('EQIV $1 -x,-y,-z\nDFIX_LIG 9 C1 C2_$1\n', residue_atoms())
    item, = resolved('EQIV $1 -x,-y,-z\nDFIX_1 9 C1 C2_$1\n', residue_atoms())
    assert item.pairs[0][1].operation == '-x,-y,-z'


@pytest.mark.parametrize('keyword,numbers', [
    ('DFIX', '1.6 .0001'), ('DANG', '1.6 .0001'), ('SADI', '.0001'),
    ('FLAT', '.0001'), ('CHIV', '8 .0001'), ('SIMU', '.001 .002 3'),
    ('DELU', '.001 .002'), ('RIGU', '.001 .002'), ('ISOR', '.001 .002'),
    ('SAME', '.001 .002')])
@pytest.mark.parametrize('placement', ['first', 'middle', 'last'])
def test_numeric_parameters_are_separate_from_names_at_every_position(keyword, numbers, placement):
    args = {'first': numbers+' C1 C2', 'middle': 'C1 '+numbers+' C2',
            'last': 'C1 C2 '+numbers}[placement]
    item, = resolved(keyword+' '+args+'\n')
    assert item.instruction.numbers == tuple(map(float, numbers.split()))
    assert item.instruction.tokens == ('C1', 'C2')
    assert indices(item.atoms) == (0, 2)


@pytest.mark.parametrize('tokens', ['C1_0 C3 C4', 'C3 C1_0 C4 C2_0',
                                   'C1_0 C2_0 C3 C4'])
def test_nontrailing_residue_zero_is_refused_instead_of_repairing_pairs(tokens):
    atoms = ATOMS+'RESI 3 DOD\n'+ATOMS
    with pytest.raises(insfile.ShelxError, match='Non-trailing _0'):
        resolved('DFIX_3 2.1 .0001 '+tokens+'\n', atoms)


ZERO_TAIL_ATOMS = ATOMS+'RESI 3 DOD\nC7 1 .1 .3 .3 11 .03\nC8 1 .2 .3 .3 11 .03\n'


@pytest.mark.parametrize('command,pairs', [
    ('DFIX_3 2 C7 C8 C1_0 C2_0', [(7, 8)]),  # SHELXL (2, 2): one pair
    ('DFIX_3 2 C1_0 C2_0', [])])              # SHELXL (0, 2): no restraint
def test_observed_zero_tail_shapes_give_shelxl_counts(command, pairs):
    items = resolved(command+'\n', ZERO_TAIL_ATOMS)
    assert [indices(pair) for item in items for pair in item.pairs] == pairs


@pytest.mark.parametrize('command,message', [
    ('DFIX_3 2 C7 C1_0', 'ODD NUMBER OF ENTRIES FOR DFIX_3'),           # SHELXL (1, 1)
    ('DFIX_3 2 C7 C8 C1_0', 'WRONG NUMBER OF ATOM NAMES'),             # SHELXL (2, 1)
    ('DFIX_3 2 C1_0', 'WRONG NUMBER OF ATOM NAMES'),                    # SHELXL (0, 1)
    ('DFIX_3 2 C7 C8 C1_0 C2_0 C1_0', 'WRONG NUMBER OF ATOM NAMES'),   # SHELXL (2, 3)
    ('DFIX_3 2 C7 C8 C1_0 C2_0 C1_0 C2_0', 'Unverified _0 placement'),  # (2, 4) not observed
    ('DFIX_3 2 C1_0 C2_0 C1_0 C2_0', 'Unverified _0 placement'),        # (0, 4) not observed
    ('DFIX_3 2 C7 C8 C7 C1_0', 'Unverified _0 placement'),              # (3, 1) not observed
])
def test_zero_tail_shapes_are_refused_as_shelxl_or_unverified(command, message):
    with pytest.raises(insfile.ShelxError, match=message):
        resolved(command+'\n', ZERO_TAIL_ATOMS)


def test_observed_zero_tail_still_requires_each_residue_zero_name():
    with pytest.raises(insfile.ShelxError, match='No match for C9_0 in DFIX'):
        resolved('DFIX_3 2 C7 C8 C1_0 C9_0\n', ZERO_TAIL_ATOMS)


@pytest.mark.parametrize('keyword', ['BUMP', 'XNPD', 'SUMP'])
@pytest.mark.parametrize('args', ['.001 C1', 'C1 .001'])
def test_numeric_only_commands_refuse_atom_names(keyword, args):
    with pytest.raises(insfile.ShelxError, match='ATOM NAMES NOT ALLOWED'):
        resolved(keyword+' '+args+'\n')
