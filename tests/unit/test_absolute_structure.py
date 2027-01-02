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
    data = ([21, 42, 60, 79], [10, 20, 30, 40], [12, 19, 31, 38], [1, 3, 2, 1], 2)
    x, su = classical_fit(*data, 4, 2)
    again, wider = classical_fit(*data, 10, 2)
    assert again == x and su / wider == pytest.approx((8 / 2) ** 0.5)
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
        assert ("selected quotients (Parsons' method)" in text) == expect_classical
        named = expect_parsons and not expect_classical
        assert ('Parsons x, su and quotient selection are not verified for this model' in text) == named
        assert ('Friedel pair sufficiency and method selection warnings are not verified for this model' in text) == named
        assert ('classical absolute-structure x and su are not verified' in text) == named


# ---- Parsons' method ---------------------------------------------------------------------------------------------------------

def quotient_data(x=0.0, n=40, seed=1, noise=1.0):
    import numpy as np
    rng = np.random.default_rng(seed)
    plus = rng.uniform(100, 5000, n)
    minus = plus * (1 + rng.normal(0, 0.05, n))
    sigma = 0.02 * np.concatenate([plus, minus])
    mixed = np.concatenate([(1 - x) * plus + x * minus, (1 - x) * minus + x * plus])
    pairs = np.array([np.arange(n), np.arange(n) + n])
    return mixed + noise * rng.normal(0, sigma), sigma, np.concatenate([plus, minus]), pairs


@pytest.mark.parametrize('x', [-0.2, 0.0, 0.3, 1.0, 1.4])
def test_the_quotients_give_back_the_fraction_of_the_data(x):
    from takanawa.absolute_structure import parsons_fit
    found, su, n = parsons_fit(*quotient_data(x, noise=0.0))
    assert n == 40 and su < 0.03
    # (exact for x = 0 and 1; a mixture of the intensities is that of the quotients up to the square of the Friedel difference)
    assert found == pytest.approx(x, abs=0.002)


def test_both_members_and_both_intensities_of_a_pair_have_to_be_three_sigma_or_more():
    import numpy as np
    from takanawa.absolute_structure import parsons_fit
    obs, sigma, calc, pairs = quotient_data()
    for array, position in ((obs, 0), (obs, 41), (calc, 2), (calc, 43)):
        array[position] = 2.999 * sigma[position]
    assert parsons_fit(obs, sigma, calc, pairs)[2] == 36
    sigma[3], obs[3] = .15, .45                # exactly 3 sigma, whatever the rounding of the two numbers
    sigma[5], obs[5] = .1, .3
    assert parsons_fit(obs, sigma, calc, pairs)[2] == 36
    few = np.zeros(80, dtype=bool)
    few[[4, 44]] = True
    sigma = np.where(np.isin(np.arange(80) % 40, np.arange(10, 19)), sigma, 1e6)
    assert parsons_fit(obs, sigma, calc, pairs) == (None, None, 9)
    sigma[[20, 60]] = obs[[20, 60]] / 50
    assert parsons_fit(obs, sigma, calc, pairs)[2] == 10 and parsons_fit(obs, sigma, calc, pairs)[0] is not None


def test_an_outlier_loses_its_weight():
    import numpy as np
    from takanawa.absolute_structure import parsons_fit
    obs, sigma, calc, pairs = quotient_data()
    x, su, _ = parsons_fit(obs, sigma, calc, pairs)
    heaviest = int(np.argmax(abs(calc[:40] - calc[40:]) / calc[:40]))
    shifts = []
    for factor in (1.1, 1.3, 2.0, 5.0, 50.0):
        changed = obs.copy()
        changed[heaviest] *= factor
        new, new_su, n = parsons_fit(changed, sigma, calc, pairs)
        assert n == 40 and new_su > su
        shifts.append(abs(new - x))
    # the pull of the pair stops growing: without the residual in its weight x would go by more than 1
    assert shifts[-1] < 1.3 * shifts[2] < 0.04, shifts


def test_parsons_fit_against_shelxl_on_the_pairs_of_the_listing():
    """One pair of sixty moved by m sigma, as in scripts/dev/probe_parsons_weights.py: x and su that shelxl printed (made-up data)."""
    import json
    import numpy as np
    from pathlib import Path
    from takanawa.absolute_structure import parsons_fit
    data = json.loads((Path(__file__).parent / 'parsons_pairs.json').read_text())
    a, b, s, t, fa, fb = (np.array(data[k]) for k in ('a', 'b', 's', 't', 'fa', 'fb'))
    pairs = np.array([np.arange(60), np.arange(60) + 60])
    for position, value, x, su in data['moved']:
        changed = a.copy()
        changed[position] = value
        found = parsons_fit(np.concatenate([changed, b]), np.concatenate([s, t]), np.concatenate([fa, fb]), pairs)
        assert found[2] == 60
        assert found[0] == pytest.approx(x, abs=0.0011), (position, value)
        assert su >= 0.999 or found[1] == pytest.approx(su, abs=0.0016), (position, value)


@pytest.mark.parametrize("case", range(4))
def test_parsons_fit_stops_after_ten_steps_from_the_slope_0_as_shelxl_does(case, monkeypatch):
    """Four made-up inputs with noise (the residuals are large, the fit settles in 20 to 76 steps): x that shelxl printed is that of the 10th step
    from the slope 0 (x = 1/2), not that of the settled fit (0.002 to 0.007 away), with or without ABIN; su is made of the residuals and weights that
    the 10th step started from (the fourth input, whose su is 0.239 against 0.237 of the residuals of the slope the step made)."""
    import json
    import numpy as np
    from pathlib import Path
    from takanawa import absolute_structure
    from takanawa.absolute_structure import parsons_fit
    data = json.loads((Path(__file__).parent / 'parsons_slow.json').read_text())['cases'][case]
    a, b, s, t, fa, fb = (np.array(data[k]) for k in ('a', 'b', 's', 't', 'fa', 'fb'))
    n = len(a)
    pairs = np.array([np.arange(n), np.arange(n) + n])
    arrays = (np.concatenate([a, b]), np.concatenate([s, t]), np.concatenate([fa, fb]), pairs)
    found = parsons_fit(*arrays)
    assert found[2] == n == data['n']
    assert found[0] == pytest.approx(data['x'], abs=0.0006) and found[1] == pytest.approx(data['su'], abs=0.0006), data['group']
    monkeypatch.setattr(absolute_structure, 'PARSONS_STEPS', 1000)
    settled = parsons_fit(*arrays)
    assert abs(settled[0] - data['x']) > 0.002, data['group']



@pytest.mark.parametrize('classical,parsons,found,possible,expected', [
    # (classical preferred, too few pairs, verdict); the values are those of shelxl's listings of made-up and COD inputs
    ((0.005, 0.015), (0.011, 0.007, 1889), 2012, 2033, (False, False, None)),
    ((-0.011, 0.015), (-0.028, 0.019, 1145), 1500, 1600, (True, False, None)),
    ((0.032, 0.098), (-0.039, 0.201, 60), 60, 307, (False, True, None)),        # no preference with too few pairs
    ((1.050, 0.321), (-0.033, 0.377, 86), 307, 307, (True, False, 'wrong')),
    ((0.704, 0.062), (0.713, 0.032, 307), 307, 307, (False, False, 'wrong')),
    ((0.515, 0.154), (0.508, 0.105, 307), 307, 307, (False, False, 'unreliable')),
    ((0.280, 0.151), (0.286, 0.109, 307), 307, 307, (False, False, 'unreliable')),
    ((0.512, 0.034), (0.522, 0.0109, 307), 307, 307, (False, False, 'twin')),
    ((0.298, 0.023), (0.293, 0.011, 307), 307, 307, (False, False, 'twin')),
    ((0.683, 0.044), (0.682, 0.011, 307), 307, 307, (False, False, 'twin')),
    ((0.338, 0.097), (0.345, 0.065, 307), 307, 307, (False, False, 'twin')),
    ((0.2, 0.2), (0.151, 0.149, 197), 307, 307, (False, False, 'twin')),
    ((0.2, 0.2), (0.15, 0.053, 500), 600, 600, (False, False, None)),
    ((0.079, 0.447), (None, None, 0), 307, 307, (False, False, None)),
    ((0.193, 0.443), (None, None, 4), 307, 307, (False, False, 'unreliable')),
    ((0.955, 0.662), (None, None, 0), 307, 307, (False, False, 'unreliable')),
    ((-0.953, 1.2), (-1.581, 1.18, 833), 1840, 1841, (False, False, 'unreliable')),
    ((0.032, 0.094), (None, None, 0), 0, 307, (False, False, None)),
    ((0.5, 9.0), (None, None, 0), 0, 307, (False, False, None)),
])
def test_the_remarks_of_shelxl(classical, parsons, found, possible, expected):
    from takanawa.absolute_structure import remarks
    assert tuple(remarks(classical, parsons, found, possible)) == expected


def test_the_lines_of_the_second_value():
    from takanawa import listing
    assert listing.parsons_flack(-0.033, 0.377, 86, 307) == (
        " Flack x =   -0.033(377) from 86 selected quotients (Parsons' method)", "             -0.033(377) from 86 selected quotients (Parsons' method)")
    assert listing.parsons_flack(-5000.0, 70.0, 86, 307)[0] == " Flack x = -999.000(999) from 86 selected quotients (Parsons' method)"
    assert listing.parsons_flack(None, None, 9, 307) == (" ** Only 9 quotients: too few to estimate Flack x by Parsons' method **",) * 2
    assert listing.parsons_flack(None, None, 0, 0) == (" No quotients, so Flack x determined by classical fit to all intensities",) * 2
    assert listing.classical_flack(5000.0, 70.0) == " Flack x =  999.999(999) by classical fit to all intensities"
    assert listing.classical_flack(-5000.0, 70.0) == " Flack x =  -99.999(999) by classical fit to all intensities"


def test_the_su_of_the_classical_fit_is_that_of_the_refined_model():
    """The data of the other hand: the residuals of x = 0, not those of the fit, scale the su."""
    import numpy as np
    from takanawa.absolute_structure import classical_fit
    rng = np.random.default_rng(2)
    calc = rng.uniform(100, 1000, 200)
    inverted = calc * (1 + rng.normal(0, 0.05, 200))
    w = np.ones(200)
    x, su = classical_fit(inverted, calc, inverted, w, 1.0, 150, 50)
    delta = inverted - calc
    assert x == pytest.approx(1.0)
    information = np.sum(delta ** 2) - np.sum(delta * calc) ** 2 / np.sum(calc ** 2)
    assert su == pytest.approx(np.sqrt(np.sum(delta ** 2) / (100 * information)))


def test_parsons_takes_the_strong_measurements_of_each_side_of_unmerged_data():
    # MERG 0 and 1: each side of a Friedel pair is the mean (weights 1/sigma^2) of its measurements with Fo^2 and Fc^2 of 3 sigma
    # or more; a side without one gives no quotient (docs/findings/reflections-weights-0-6.md)
    from cctbx import crystal, miller
    from cctbx.array_family import flex

    from takanawa.absolute_structure import unmerged_sides

    cs = crystal.symmetry(unit_cell=(10, 11, 12, 90, 90, 90), space_group_symbol="P 21 21 21")
    indices = [(1, 2, 3), (-1, -2, 3), (1, 2, 3), (-1, -2, -3), (2, 2, 3), (-2, -2, -3)]
    fo = miller.array(miller.set(cs, flex.miller_index(indices), anomalous_flag=True), data=flex.double(6, 1.0))
    observed = [10.0, 14.0, 2.0, 20.0, 30.0, 2.0]
    sigmas = [1.0, 2.0, 1.0, 1.0, 1.0, 1.0]
    calculated = [11.0, 11.0, 11.0, 21.0, 31.0, 31.0]
    mean, sigma, calc, pairs = unmerged_sides(fo, observed, sigmas, calculated)
    assert len(pairs) == 2                          # (1, 2, 3) with its mate, and (2, 2, 3) with its mate
    sides = {float(c): (float(m), float(s)) for m, s, c in zip(mean, sigma, calc)}
    assert sides[11.0][0] == pytest.approx((10 + 14 / 4) / (1 + 1 / 4)) and sides[11.0][1] == pytest.approx(1 / (1.25 ** 0.5))
    assert sides[21.0] == (20.0, 1.0)
    weak = [i for i, c in enumerate(calc) if c == 31.0 and mean[i] == 0.0]
    assert len(weak) == 1                           # the side of (-2, -2, -3) has no measurement of 3 sigma
