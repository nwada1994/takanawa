"""The fixed-model classical estimate, uncertainty and reporting scope."""
import pytest

from takanawa.absolute_structure import classical_x


def test_classical_fit_uses_intensity_scale_and_weights():
    # K = 2, d = [4, -2]; residuals [1, 2]. The weighted least-squares
    # estimate is (1*4*1 + 3*(-2)*2)/(1*4**2 + 3*(-2)**2) = -2/7.
    assert classical_x([21, 42], [10, 20], [12, 19], [1, 3], 2) == pytest.approx(-2 / 7)


def test_classical_fit_recovers_unbounded_fraction():
    assert classical_x([14, 16], [10, 20], [12, 18], [1, 2], 1) == pytest.approx(2)


def test_classical_fit_without_inversion_information():
    assert classical_x([1, 2], [1, 2], [1, 2], [1, 1], 1) is None
    assert classical_x([], [], [], [], 1) is None


@pytest.mark.parametrize('args', [
    ([1], [1, 2], [1], [1], 1),
    ([1], [1], [2], [-1], 1),
    ([1], [1], [2], [1], 0),
    ([float('nan')], [1], [2], [1], 1),
])
def test_classical_fit_rejects_invalid_inputs(args):
    with pytest.raises(ValueError):
        classical_x(*args)


@pytest.mark.parametrize('seed,cycles,expected', [(79, 0, -0.037), (73, 0, -0.007),
                                                   (81, 0, 0.013), (79, 1, -0.039),
                                                   (73, 1, -0.008)])
def test_classical_synthetic_values_match_shelxl_printing(tmp_path, seed, cycles, expected):
    import sys
    from pathlib import Path

    from cctbx import miller
    from cctbx.array_family import flex
    from takanawa import job

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    from probe_twin_synth import case

    ins, hkl = case(seed, 0, cycles=cycles)
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    (tmp_path / 'x.ins').write_text(ins)
    (tmp_path / 'x.hkl').write_text(hkl)
    refinement = job.refine_files(tmp_path / 'x.ins').refinement
    ls = refinement.ls
    fo = ls.observations.fo_sq
    xs = refinement.model.xray_structure
    opposite = flex.miller_index([tuple(-v for v in h) for h in fo.indices()])
    inverted = (miller.set(xs.crystal_symmetry(), opposite, anomalous_flag=True)
                .structure_factors_from_scatterers(xs, algorithm='direct').f_calc().norm().data())
    x = classical_x(fo.data(), ls.fc_sq.data(), inverted, ls.weights, ls.scale_factor())
    assert x == pytest.approx(expected, abs=0.0005)


def test_classical_fit_uncertainty_uses_friedel_degrees_of_freedom():
    from takanawa.absolute_structure import classical_fit
    x, su = classical_fit([21, 42], [10, 20], [12, 19], [1, 3], 2, 4, 2)
    assert x == pytest.approx(-2 / 7)
    assert su == pytest.approx(((1 * (1 - 4*x)**2 + 3 * (2 + 2*x)**2) / (2 * 28))**0.5)
    assert classical_fit([1], [1], [1], [1], 1, 2, 1) is None
    assert classical_fit([1], [1], [2], [1], 1, 1, 1) is None


@pytest.mark.parametrize('anomalous,fdp,twin,expected', [
    (True, 0.8, '', True),
    (False, 0.8, '', False),
    (True, 0.0, '', False),
    (True, 0.8, 'TWIN\n', False),
    (True, 0.8, 'TWIN 0 1 0 1 0 0 0 0 -1 -4\n', False),
    (True, 0.8, 'TWIN 0 1 0 1 0 0 0 0 -1\n', True),
])
def test_absolute_warning_scope(anomalous, fdp, twin, expected):
    from types import SimpleNamespace
    from takanawa.absolute_structure import may_report
    from takanawa.shelx import insfile

    fo = SimpleNamespace(anomalous_flag=lambda: anomalous)
    xs = SimpleNamespace(scatterers=lambda: [SimpleNamespace(fdp=fdp)])
    ins = insfile.read('TITL x\nSFAC C\nUNIT 1\n' + twin + 'HKLF 4\nEND\n')
    refinement = SimpleNamespace(ls=SimpleNamespace(observations=SimpleNamespace(fo_sq=fo)),
                                 model=SimpleNamespace(xray_structure=xs, ins=ins))
    assert may_report(refinement) is expected


@pytest.mark.parametrize('variant,expect_classical,expect_parsons', [
    ('ordinary', True, True), ('centric', False, False), ('merg3', False, False),
    ('zero_dispersion', False, False), ('inversion', False, False),
    ('general', False, True), ('negative_twin', False, False), ('exti', True, True),
    ('swat', True, True),
])
def test_absolute_output_and_warnings(tmp_path, variant, expect_classical, expect_parsons):
    import io
    import sys
    from pathlib import Path
    from takanawa import job

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts/dev'))
    from probe_twin_synth import case

    ins, hkl = case(79, 0, cycles=0 if variant == 'swat' else 1,
                    symbol='P -1' if variant == 'centric' else 'P 21 21 21')
    ins = ins.replace('TWIN\nBASF 0.2\n', '')
    if variant == 'merg3':
        ins = ins.replace('HKLF 4', 'MERG 3\nHKLF 4')
    if variant == 'zero_dispersion':
        ins = ins.replace('DISP $S 0.3 0.8 0', 'DISP $S 0 0 0')
    if variant == 'inversion':
        ins = ins.replace('FVAR 1.0', 'TWIN\nBASF 0.2\nFVAR 1.0')
    if variant in ('general', 'negative_twin'):
        ins = ins.replace('6.308 8.146 6.466', '6.308 6.308 6.466')
        extra = 'TWIN 0 1 0 1 0 0 0 0 -1' + (' -4\nBASF 0.2 0.1 0.1' if variant == 'negative_twin' else '\nBASF 0.2')
        ins = ins.replace('FVAR 1.0', extra + '\nFVAR 1.0')
    if variant == 'exti':
        ins = ins.replace('FVAR 1.0', 'EXTI 0.02\nFVAR 1.0')
    if variant == 'swat':
        ins = ins.replace('FVAR 1.0', 'SWAT 0.2 3\nFVAR 0.8')
    name = tmp_path / 'x'
    name.with_suffix('.ins').write_text(ins)
    name.with_suffix('.hkl').write_text(hkl)
    stdout = io.StringIO()
    job.run(name, threads=1, stream=stdout)
    for text in (stdout.getvalue(), name.with_suffix('.lst').read_text()):
        assert ('by classical fit to all intensities' in text) == expect_classical
        assert ('Parsons x, su and quotient selection are not verified' in text) == expect_parsons
        assert ('Friedel pair sufficiency and method selection warnings are not verified' in text) == expect_parsons
        assert ('classical absolute-structure x and su are not verified' in text) == (expect_parsons and not expect_classical)
