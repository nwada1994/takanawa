"""Check reciprocal-index powers and component fractions independently of SHELXL."""

import pytest
import sys
from pathlib import Path

import numpy as np
from takanawa import fcf, fourier_data
from takanawa.refine import Refinement
from takanawa.twin import integer_components
from takanawa.shelx import insfile
from takanawa.shelx.write_res import basf_lines
from takanawa.restraints import compile_sump

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
from probe_twin_synth import case
import probe_i28_scale as base


def laws(components):
    return [tuple(c.twin_law.num()) for c in components]


def test_three_components_use_transposed_successive_powers():
    matrix = (0, -1, 0, 1, -1, 0, 0, 0, 1)
    components = integer_components(matrix, 3, [.2, .3])
    assert laws(components) == [(0, 1, 0, -1, -1, 0, 0, 0, 1),
                                (-1, -1, 0, 1, 0, 0, 0, 0, 1)]
    assert [c.value for c in components] == [.2, .3]
    assert all(c.grad for c in components)


def test_negative_count_adds_friedel_opposites_and_equal_fixed_fractions():
    components = integer_components((1, 0, 0, 0, -1, 0, 0, 0, -1), -4)
    assert laws(components) == [(1, 0, 0, 0, -1, 0, 0, 0, -1),
                                (-1, 0, 0, 0, -1, 0, 0, 0, -1),
                                (-1, 0, 0, 0, 1, 0, 0, 0, 1)]
    assert all(c.value == .25 and not c.grad for c in components)


def test_basf_output_wraps_after_seven_values():
    assert basf_lines([.00555, -.05847, .00555, .04889, .08120, .00607, .08014,
                       .00595, .08122]) == [
        'BASF   0.00555  -0.05847   0.00555   0.04889   0.08120   0.00607   0.08014',
        'BASF   0.00595   0.08122',
    ]


def test_sump_numbers_include_wrapped_basf_lines():
    ins, _ = case(79, .3)
    ins = ins.replace('TWIN\nBASF 0.2\n',
                      'SUMP 0.5 0.1 1 2 1 10\n'
                      'TWIN 0 -1 0 1 0 0 0 0 1 -10\n'
                      'BASF 0.1 0.1 0.1 0.1 0.1 0.1 0.1\nBASF 0.1 0.1\n')
    (sump,) = compile_sump(insfile.read(ins))
    assert sump.terms == ((1.0, 2), (1.0, 10))


def _three_component_exti_input(extra=''):
    import probe_twin_three
    ins, hkl = probe_twin_three.make_input()
    ins = ins.replace('TWIN ', 'EXTI 0.005\n%sTWIN ' % extra)
    return ins.replace('L.S. 60', 'L.S. 1'), hkl


def test_sump_numbers_follow_the_basf_and_precede_the_extinction():
    """SHELXL numbers the BASF after the free variables and the EXTI after the BASF (the .lst
    parameter table, and SUMP in the compared form); compile_sump counted the EXTI first and
    refused the number 2 of the first BASF (review of step 28b)."""
    ins, _ = _three_component_exti_input('SUMP 0.45 0.1 1 2 1 3\n')
    (sump,) = compile_sump(insfile.read(ins))
    assert sump.terms == ((1.0, 2), (1.0, 3))
    # the EXTI is number 4 and no SUMP term: it is not a free variable or a BASF
    ins, _ = _three_component_exti_input('SUMP 0.6 0.1 1 2 1 4\n')
    with pytest.raises(insfile.ShelxError, match='defined FVAR number'):
        compile_sump(insfile.read(ins))
    # the same after a second free variable
    ins, _ = _three_component_exti_input('SUMP 0.45 0.1 1 3 1 4\n')
    ins = ins.replace('FVAR 1.0\n', 'FVAR 1.0 0.5\n')
    (sump,) = compile_sump(insfile.read(ins))
    assert sump.terms == ((1.0, 3), (1.0, 4))


def test_sump_numbers_are_the_numbers_of_the_refinement(tmp_path):
    """The numbers that compile_sump accepts are those that Refinement gives the BASF (the
    values of the restraints) and the EXTI (its row of the cycle)."""
    from takanawa import job
    ins, hkl = _three_component_exti_input('SUMP 0.45 0.1 1 2 1 3\n')
    (tmp_path / 't.ins').write_text(ins)
    (tmp_path / 't.hkl').write_text(hkl)
    refinement = job.refine_files(tmp_path / 't.ins', strict=False,
                                  experimental_twin=True).refinement
    (sump,) = refinement.model.sump_restraints
    numbers = [number for _, number in sump.terms]
    variables = refinement.restraint_variables()
    assert sorted(variables) == numbers == [2, 3]
    assert [variables[n] for n in numbers] == pytest.approx([c.value for c in refinement.twin_components])
    assert refinement.cycles[-1].extinction_row[0] == max(numbers) + 1


@pytest.mark.parametrize('matrix,n,fractions', [
    ([.5] * 9, 2, None), ([1] * 8, 2, None), ([1] * 9, -3, None),
    ([1] * 9, 1, None), ([1] * 9, 3, [.2]),
])
def test_invalid_input_is_rejected(matrix, n, fractions):
    with pytest.raises(ValueError):
        integer_components(matrix, n, fractions)


def test_list4_mixes_all_component_intensities():
    ins, hkl = case(79, .3)
    # (a law that keeps the metric of the lattice, so that cctbx's structure factor at the index of a component is shelxl's:
    # the form factors of a component are those of the measured index, tests/unit/test_twin_rules.py)
    ins = ins.replace('6.308 8.146 6.466 90.0 90.0 90.0', '6.308 6.308 6.466 90.0 90.0 60.0').replace('LATT -1', 'LATT 1')
    ins = '\n'.join(line for line in ins.split('\n') if not line.startswith('SYMM '))
    plain = base.refinement(ins.replace('TWIN\nBASF 0.2\n', ''), hkl)
    matrix = np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]])
    components = integer_components(matrix, 3, [.2, .3])
    refinement = Refinement(plain.model, plain.fo_sq, twin_components=components,
                            may_parallelise=False)
    refinement.evaluate()
    doc = fcf.document(refinement, plain.model.ins, 'twin', 4)
    xs = plain.model.xray_structure
    indices = [row.hkl for row in doc.reflections]
    values = []
    for law in (np.eye(3, dtype=int), matrix, matrix @ matrix):
        factors, _ = fourier_data.structure_factors([tuple(law @ h) for h in indices],
                                                     xs.crystal_symmetry(), xs)
        values.append(np.abs(np.asarray(factors)) ** 2)
    expected = .5 * values[0] + .2 * values[1] + .3 * values[2]
    np.testing.assert_allclose([row.f_sq_calc for row in doc.reflections], expected, atol=1e-8)
    assert doc.f_calc_max == pytest.approx(max(expected) ** .5)
