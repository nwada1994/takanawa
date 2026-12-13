"""SAME correspondence and native equivalent-distance rows."""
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


def test_multiple_target_parts_are_rejected():
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('C4 1 ', 'SAME C1 > C3\nPART 1\nC4 1 ')
    text = text.replace('C6 1 ', 'PART 2\nC6 1 ')
    with pytest.raises(insfile.ShelxError, match='disorder parts'):
        refinement(text=text)


def test_reference_range_cannot_hide_a_second_part():
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('C1 1 ', 'PART 1\nC1 1 ')
    text = text.replace('C2 1 ', 'PART 2\nC2 1 ')
    text = text.replace('C3 1 ', 'PART 0\nC3 1 ')
    text = text.replace('C4 1 ', 'SAME C1 > C3\nC4 1 ')
    with pytest.raises(insfile.ShelxError, match='SAME across disorder parts'):
        refinement(text=text)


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


def test_reference_range_with_incompatible_endpoints_is_rejected():
    text, _ = weight.micro_inputs(SITES, None, 1)
    text = text.replace('C1 1 ', 'PART 1\nC1 1 ')
    text = text.replace('C3 1 ', 'PART 2\nC3 1 ')
    text = text.replace('C4 1 ', 'PART 0\nSAME C1 > C3 C2\nC4 1 ')
    with pytest.raises(insfile.ShelxError, match='SAME across disorder parts'):
        refinement(text=text)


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
