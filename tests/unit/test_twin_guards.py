"""Stops for the inversion twin in the refinement and the job: forms that the policy refuses in
the takanawa command but a development tool (strict=False) or a later change could let through
(review of step 28a)."""
from pathlib import Path
import sys

import pytest

from takanawa import native_rows
from cctbx import sgtbx, xray

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from probe_twin_synth import case
from takanawa import job, reflections
from takanawa.refine import Refinement
from takanawa.shelx import build, policy

S1 = 'S1 3 0.02974 0.10990 0.72576 11.00000 0.03'
C3 = 'C3 1 0.38213 0.25971 0.90307 11.00000 0.03'


def inversion(refined=True, value=0.2):
    return xray.twin_component(sgtbx.rot_mx((-1, 0, 0, 0, -1, 0, 0, 0, -1)), value, refined)


def twin_refinement(ins, hkl, **kwargs):
    model = build.build(ins)
    raw = reflections.read_hklf4(hkl, build.crystal_symmetry(model.ins))
    fo, _ = reflections.prepare(raw, model.wavelength, reflections.options_for(model))
    return Refinement(model, fo, may_parallelise=False, twin_components=(inversion(),), **kwargs)


@pytest.mark.parametrize('old, new', [
    (S1, 'S1 3 0.02974 0.10990 0.72576 11.00000 0.03 0.03 0.03 10.00000 0 0'),
    (C3, 'C3 1 10.38213 0.25971 0.90307 11.00000 0.03'),
])
def test_refinement_stops_on_a_twin_with_the_linear_transform_path(old, new):
    """The BASF row of the .lst parameter table comes from the plain normal matrix, which the linear
    transform of a partly fixed U or partly fixed coordinates replaces: stop, as for EXTI."""
    ins, hkl = case(79, .3)
    with pytest.raises(NotImplementedError, match='TWIN with linearly constrained or partly fixed U'):
        twin_refinement(ins.replace(old, new), hkl)


def test_refinement_stops_with_the_atom_when_a_twin_has_a_u_below_the_floor():
    """The BLAS-3 twin rows do not carry the Debye-Waller correction of dwcut: the run stops
    with the atom and the place (at the input, in `_setup`, which every cycle and the final statistics run too), not with a
    NotImplementedError from inside the rows and not, at L.S. 0, with numbers from smtbx's own route."""
    ins, hkl = case(79, .3)
    with pytest.raises(ValueError, match=r'TWIN with an atom whose U is below the floor .*S1.*in the input'):
        twin_refinement(ins.replace(S1, 'S1 3 0.02974 0.10990 0.72576 11.00000 -0.2'), hkl)


def test_a_general_twin_with_a_u_below_the_floor_stops_at_l_s_0_too(tmp_path):
    """At L.S. 0 no row is built, and the statistics came from smtbx's route, whose components are not shelxl's for a centred lattice."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'shelxl'))
    import re
    import twin_inputs as ti
    ins, hkl, _ = ti.make('C 1 2/c 1', 305, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, fractions=[0.6, 0.4], cycles=0, absent=True)
    name = ti.atom_names(ins)[2]
    ins = re.sub(r'^(%s \d+ \S+ \S+ \S+ \S+ )\S+' % name, r'\g<1>-0.3', ins, count=1, flags=re.M).replace('FVAR 1.0', 'FVAR 0.97')
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    with pytest.raises(ValueError, match=r'TWIN with an atom whose U is below the floor .*in the input'):
        job.refine_files(tmp_path / 'a.ins', strict=True)


def test_a_twin_without_a_low_u_still_runs_a_cycle():
    ins, hkl = case(79, .3)
    refinement = twin_refinement(ins, hkl)
    assert not refinement._held
    refinement.cycle()


@pytest.mark.parametrize('twin', ['TWIN 1 0 0 0 1 0 0 0 1', 'TWIN 0 1 0 1 0 0 0 0 -1 1',
                                  'TWIN -1 0 0 0 -1 0 0 0 -1 3', 'TWIN 1 0 0'])
def test_job_without_the_policy_does_not_take_another_matrix_for_the_inversion(tmp_path, twin):
    ins, hkl = case(79, .3)
    ins = ins.replace('\nTWIN\n', '\n%s\n' % twin)
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    with pytest.raises(ValueError, match='TWIN: only the inversion twin'):
        job.refine_files(tmp_path / 'a.ins', tmp_path / 'a.hkl', tmp_path / 'a.res', strict=False,
                         n_cycles=1)
    with pytest.raises(policy.Refused):
        job.refine_files(tmp_path / 'a.ins', tmp_path / 'a.hkl', tmp_path / 'a.res', strict=True,
                         n_cycles=1)


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built (a law that does not keep the metric needs it)")
def test_a_general_twin_is_taken_by_the_command_and_not_by_a_job_that_skips_the_policy(tmp_path):
    """The matrix of a general twin is read where the policy has passed it (strict) or where the development tool asks for it
    (experimental_twin); a job with neither refuses it as it refuses any matrix that is not the inversion's."""
    ins, hkl = case(79, .3)
    ins = ins.replace('\nTWIN\n', '\nTWIN 0 1 0 1 0 0 0 0 -1 2\n')
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    with pytest.raises(ValueError, match='TWIN: only the inversion twin'):
        job.refine_files(tmp_path / 'a.ins', tmp_path / 'a.hkl', tmp_path / 'a.res', strict=False, n_cycles=1)
    result = job.refine_files(tmp_path / 'a.ins', tmp_path / 'a.hkl', tmp_path / 'a.res', strict=True, n_cycles=1)
    assert len(result.refinement.twin_components) == 1


def test_inversion_twin_words():
    for words in ([], ['-1', '0', '0', '0', '-1', '0', '0', '0', '-1'],
                  ['-1', '0', '0', '0', '-1', '0', '0', '0', '-1', '2']):
        assert policy.is_inversion_twin(words)
    for words in (['1', '0', '0', '0', '1', '0', '0', '0', '1'], ['-1', '0', '0'],
                  ['-1', '0', '0', '0', '-1', '0', '0', '0', '-1', '3'], ['x']):
        assert not policy.is_inversion_twin(words)


@pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built (a law that does not keep the metric needs it)")
def test_experimental_matrix_defaults_to_two_components(tmp_path):
    ins, hkl = case(79, .3)
    ins = ins.replace('TWIN\n', 'TWIN 0 1 0 1 0 0 0 0 -1\n')
    (tmp_path / 'a.ins').write_text(ins)
    (tmp_path / 'a.hkl').write_text(hkl)
    result = job.refine_files(tmp_path / 'a.ins', n_cycles=1, experimental_twin=True)
    assert len(result.refinement.twin_components) == 1


def test_sump_names_basf_as_fvar_2_without_a_fvar_line():
    """The overall scale factor is number 1 even when the .ins has no FVAR line, so BASF is
    number 2 (shelxl's, compared in test_inversion_twin.py)."""
    from takanawa import restraints
    from takanawa.shelx import insfile

    ins, _ = case(79, .3)
    ins = ins.replace('FVAR 1.0\n', '').replace('TWIN\n', 'SUMP 0.3 0.05 1 2\nTWIN\n')
    parsed = insfile.read(ins)
    assert parsed.fvar == []
    (sump,) = restraints.compile_sump(parsed)
    assert sump.terms == ((1.0, 2),)
    # a number past BASF is still undefined
    with pytest.raises(insfile.ShelxError, match='defined FVAR number'):
        restraints.compile_sump(insfile.read(ins.replace('SUMP 0.3 0.05 1 2', 'SUMP 0.3 0.05 1 3')))
