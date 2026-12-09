"""HKLF 5 data with EXTI at L.S. 0 and 15 against shelxl (step T-1c, D-130, issue takanawa_private#12, docs/findings/hklf5-abin-twst.md `T-1c`).

SHELXL's extinction of a measurement is made from the mixed intensity of its group, I = sum_j s_j |F(h_j)|^2 (before the correction),
and the spacing of the index of the observation line; the calculated intensity is m I, m = (1 + 0.001 x I lambda^3 / sin 2 theta)^(-1/2)
(the findings, T-0 3.4 and T-1c).  The inputs here are the forms of test_hklf5.py (two and three domains, with a BASF and without, a
component of batch -1 and an observation of batch 2, P2(1)/c, P2(1) with f'') whose Fo^2 are made so: Fo^2 = K m I with noise.  R1, wR2,
GooF, the atoms and their su, EXTI and BASF with their su, the listing, the .fcf of LIST 4 (Fc^2 before the correction, Fo^2 and sigma
divided by K m) and the difference map are compared as test_hklf5.py does.  The COD structures with EXTI (`-m slow`) are at the end.
"""

import pytest

import test_hklf5 as t
import test_hklf5_fcf as tf
from takanawa.dev import cifref, shelxl

hs = t.hs
COD = t.COD
pytestmark = t.pytestmark

LAW2, LAW3 = t.LAW2, t.LAW3
EXTI = 0.05                     # the extinction of the data (a coefficient that takes m to 0.8 for the strongest reflections)
START = 0.03                    # the starting value of EXTI at L.S. 15


def agrees(tmp_path, ins, lines, name="cmp", **kw):
    """test_hklf5.assert_agrees, and the order and the layout of the lines of the .res that are about EXTI (WGHT, EXTI, BASF, FVAR in
    that order, EXTI with six decimals, as spec §9.1 has them)."""
    out = t.assert_agrees(tmp_path, ins, lines, name=name, **kw)
    res = {who: (tmp_path / "compare" / who / (name + ".res")).read_text(encoding="latin-1") for who in ("shelxl", "takanawa")}
    heads = {who: [l for l in text.splitlines() if l.split() and l.split()[0] in ("WGHT", "EXTI", "BASF", "FVAR")] for who, text in res.items()}
    assert [l.split()[0] for l in heads["shelxl"]] == [l.split()[0] for l in heads["takanawa"]]
    assert [l.split()[0] for l in heads["shelxl"]][:2] == ["WGHT", "EXTI"]
    for a, b in zip(heads["shelxl"], heads["takanawa"]):
        assert len(a.split()) == len(b.split()) and len(a) == len(b), (a, b)
    return out


def exti_lines(s, laws, fractions, seed=1, x=EXTI, **kw):
    """The HKLF 5 lines of the domains with the extinction x and noise."""
    return hs.hklf5(s, laws, fractions, noise=1.0, seed=seed, extinction=x, **kw)[0]


def exti_ins(s, ls, basf, **kw):
    """The .ins of the complete model with EXTI (the true coefficient at L.S. 0, START at L.S. 15) and the LISTs, FMAP and PLAN
    of the comparison of the .fcf and the Q peaks."""
    ins = hs.ins_for(s, ls=ls, basf=basf, lists=("LIST 4", "FMAP 2", "PLAN 10"), extra_lines=("EXTI %g" % (START if ls else EXTI),), **kw)
    return ins


def exti_groups(s, groups, scale_of, seed=1, x=EXTI):
    """The lines of explicit groups of (index, batch) whose intensity is m I (I mixed with scale_of, m of the index of the last line)."""
    uc = s.xs.unit_cell()

    def transform(g, fsq):
        intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
        return intensity * hs.exti_multiplier(x, intensity, uc.d(g[-1][0]))
    return hs.raw_lines(s, groups, scale_of, noise=1.0, seed=seed, transform=transform)


# ---- two and three domains ---------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ls", [0, 15])
def test_two_domains_with_a_basf_and_exti_agree_with_shelxl(tmp_path, ls):
    s = t.synth()
    agrees(tmp_path, exti_ins(s, ls, [0.3]), exti_lines(s, [LAW2], [0.3]))


@pytest.mark.parametrize("ls", [0, 15])
def test_three_domains_with_exti_agree_with_shelxl(tmp_path, ls):
    # the indices of the components have other spacings than the observation's (LAW3 is a rotation about b by 90 degrees of the
    # indices): the multiplier comes from the spacing of the observation
    s = t.synth()
    agrees(tmp_path, exti_ins(s, ls, [0.3, 0.2]), exti_lines(s, [LAW2, LAW3], [0.3, 0.2], seed=2))


@pytest.mark.parametrize("ls", [0, 15])
def test_domains_without_a_basf_and_exti_agree_with_shelxl(tmp_path, ls):
    s = t.synth()
    agrees(tmp_path, exti_ins(s, ls, None), exti_lines(s, [LAW2], [0.5], seed=1))
    agrees(tmp_path / "three", exti_ins(s, ls, None), exti_lines(s, [LAW2, LAW3], [1 / 3, 1 / 3], seed=2))


# ---- a component of batch -1 and an observation of batch 2, P2(1) with f'' ----------------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_a_component_of_batch_minus_1_and_an_observation_of_batch_2_with_exti_agree_with_shelxl(tmp_path, ls):
    # the form of COD 2023253, with the extinction made from the index of the observation (the last line of its group)
    s = t.synth()
    x = [0.3]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(h, -1), (hs.apply_law(LAW2, h), 2)] if i % 2 else [(hs.apply_law(LAW2, h), -2), (h, 1)]
              for i, h in enumerate(s.indices[:150])]
    agrees(tmp_path, exti_ins(s, ls, [0.3]), exti_groups(s, groups, scale_of))


@pytest.mark.slow
@pytest.mark.parametrize("basf", [[0.3], [0.3, 0.2], None], ids=["two domains", "three domains", "no BASF"])
@pytest.mark.parametrize("ls", [0, 15])
def test_p21_with_f_double_prime_and_exti_agrees_with_shelxl(tmp_path, ls, basf):
    """The Friedel opposites and the polar axis: takanawa's y differs from shelxl's by the shift that HKLF 4 data of the same structure have
    too (I-9, D-132 (e), the same bounds as test_hklf5.py's)."""
    s = t.synth("P 1 21 1", seed=7, d_min=1.0, anomalous=True)
    laws, fractions = ([LAW2], [0.3]) if basf == [0.3] else ([LAW2, LAW3], [0.3, 0.2]) if basf else ([LAW2], [0.5])
    lines = exti_lines(s, laws, fractions, seed=3)
    ins = exti_ins(s, ls, basf)
    agrees(tmp_path, ins, lines, absolute=True, known={**t.POLAR_BOUNDS} if ls else {}, known_fcf=None)


# ---- the filters, the groups that are dropped, one domain, the restraints, other structures ---------------------------------------------------------

@pytest.mark.slow
def test_the_groups_with_an_absent_observation_or_that_are_dropped_with_exti_agree_with_shelxl_at_l_s_0(tmp_path):
    """The groups that OMIT h k l, SHEL and the absences drop leave their components as before, and the measurement of a group whose
    observation is systematically absent is its last line that is not absent (the Fo^2 here are not made with the extinction: only
    what the program calculates is compared, LIST 4 with Fo^2/(K m) in it too; EXTI 0.05 and a few such groups: the multiplier of
    those groups is made to show in `test_the_multiplier_of_a_measurement_with_an_absent_observation_..._label`)."""
    s = t.synth(d_min=0.9)
    forms = {
        "absent observation": [t.N, ["p-", "a+"], t.N, ["p-", "p-", "a+"], t.N],
        "dropped": [t.N, ["p-", "p+!"], ["a+"], t.N, ["p-", "f+"], ["a-", "p+"], ["f-", "p+"], t.N],
        "more input": None,
    }
    for name, spec in forms.items():
        if spec is None:
            lines, extra = t.more_input(s)
        else:
            lines, omits = t.stream_input(s, spec, seed=3)
            extra = omits + ["SHEL 20 1.0"]
        ins = hs.ins_for(s, ls=0, basf=[0.3], lists=("LIST 4",), extra_lines=extra + ["EXTI %g" % EXTI])
        agrees(tmp_path / name.replace(" ", "_"), ins, lines)


def absent_observation_lines(s, which, x=0.5, seed=1, n_absent=40, n_normal=100, kinds=(-1, -2)):
    """The HKLF 5 lines (BASF 0.3) of `hs.absent_observation_groups`: `n_absent` groups whose observation is systematically absent
    (high angle) and whose component is a strong low-angle reflection, and ordinary groups; Fo^2 = K m I with noise, m made from
    the spacing of the index of the label (the last line that is not absent: `which` 'label') or of the observation line
    ('observation')."""
    groups = hs.absent_observation_groups(s, LAW2, n_absent=n_absent, n_normal=n_normal, kinds=kinds, seed=seed)
    uc = s.xs.unit_cell()
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3

    def transform(g, fsq):
        intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
        line = g[-1][0] if which == "observation" else next(h for h, _ in reversed(g) if not hs.is_absent(s, h))
        return intensity * hs.exti_multiplier(x, intensity, uc.d(tuple(line)))
    return hs.raw_lines(s, groups, scale_of, noise=1.0, seed=seed, transform=transform)


@pytest.mark.parametrize("ls", [0, 15])
def test_the_multiplier_of_a_measurement_with_an_absent_observation_is_made_from_its_label_as_shelxl_does(tmp_path, ls):
    """EXTI 0.5; 40 of the 140 groups have an observation that is systematically absent (batch 1, high angle: d 1.0 to 1.5) and a
    component (batch -1 or -2, d above 2.2) that is the measurement, its label.  SHELXL makes the extinction multiplier of such a
    measurement from the index of the label, in the least squares as well as in the .fcf: the data here are made so (Fo^2 = K m I
    with m of the label's spacing), and its refinement gives back the EXTI and BASF of the data (0.5 and 0.3, R1 3 %); made
    from the observation line's index (smtbx's, which was takanawa's) EXTI goes to 1.05 and R1, wR2 and GooF are
    several times off.  LIST 4 (Fo^2/(K m) from the label's m) is compared too."""
    s = t.synth(d_min=1.0)
    lines = absent_observation_lines(s, "label")
    ins = hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",), extra_lines=("EXTI %g" % (0.3 if ls else 0.5),))
    out = agrees(tmp_path, ins, lines)
    assert out["shelxl"][1]


@pytest.mark.slow
@pytest.mark.parametrize("variant", ["absent last component", "two components"])
@pytest.mark.parametrize("ls", [0, 15])
def test_the_label_of_a_group_of_three_lines_with_an_absent_observation_agrees_with_shelxl(tmp_path, ls, variant):
    """Groups of three lines: [a component of batch -2, a component that is absent (batch -1), an observation that is absent], whose
    label is the first line, and [two components that are present (batch -2, then -1 or -2), an observation that is absent], whose
    label is the second; the multiplier is made from the label (the data are made so, EXTI 0.5)."""
    import random
    s = t.synth(d_min=1.0)
    uc = s.xs.unit_cell()
    rng = random.Random(3)
    groups = hs.absent_observation_groups(s, LAW2, n_absent=0, n_normal=100, seed=3)
    pool = [(h, 0, l) for l in range(1, 14, 2) for h in range(-9, 10) if hs.is_absent(s, (h, 0, l)) and 0.95 <= uc.d((h, 0, l)) <= 1.5]
    near = [h for h in s.indices if not hs.is_absent(s, h) and uc.d(tuple(h)) > 2.2]
    for i in range(40):
        (a1, a2), (c1, c2) = rng.sample(pool, 2), rng.sample(near, 2)
        groups.append([(c1, -2), (a1, -1), (a2, 1)] if variant == "absent last component" else [(c1, -2), (c2, -1 if i % 2 else -2), (a2, 1)])
    rng.shuffle(groups)
    scale_of = lambda b: 0.7 if abs(b) == 1 else 0.3

    def transform(g, fsq):
        intensity = sum(scale_of(b) * fsq[tuple(h)] for h, b in g)
        line = next(h for h, _ in reversed(g) if not hs.is_absent(s, h))
        return intensity * hs.exti_multiplier(0.5, intensity, uc.d(tuple(line)))
    lines = hs.raw_lines(s, groups, scale_of, noise=1.0, seed=3, transform=transform)
    agrees(tmp_path, hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",), extra_lines=("EXTI %g" % (0.3 if ls else 0.5),)), lines)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_the_multiplier_of_a_measurement_with_an_absent_observation_from_the_observations_index_agrees_with_shelxl(tmp_path, ls):
    """The same groups with Fo^2 made with the multiplier of the observation line's spacing (the data that the other rule would
    fit): both programs make the multiplier from the label, so the fit is poor (wR2 0.09) and the same in both."""
    s = t.synth(d_min=1.0)
    lines = absent_observation_lines(s, "observation")
    ins = hs.ins_for(s, ls=ls, basf=[0.3], lists=("LIST 4",), extra_lines=("EXTI %g" % (0.3 if ls else 0.5),))
    agrees(tmp_path, ins, lines)


@pytest.mark.slow
@pytest.mark.parametrize("case", ["omit an observation", "omit a component", "shel", "omit 2-theta", "omit s", "hklf s"])
def test_the_filters_with_exti_agree_with_shelxl_at_l_s_0(tmp_path, case):
    s = t.synth(d_min=0.9)
    lines = exti_lines(s, [LAW2], [0.3], seed=1)
    idx = s.indices
    extra = {"omit an observation": ["OMIT %d %d %d" % idx[5]], "omit a component": ["OMIT %d %d %d" % hs.apply_law(LAW2, idx[7])],
             "shel": ["SHEL 1.6 0.7"], "omit 2-theta": ["OMIT 0 55"], "omit s": ["OMIT -3"], "hklf s": []}[case]
    ins = hs.ins_for(s, ls=0, hklf="HKLF 5 2" if case == "hklf s" else "HKLF 5", basf=[0.3], lists=("LIST 4",),
                     extra_lines=extra + ["EXTI %g" % EXTI])
    agrees(tmp_path, ins, lines)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_one_domain_with_components_and_exti_agrees_with_shelxl(tmp_path, ls):
    """N = 1 (the largest |batch| is 1) with lines of components (batch -1): the components are added with the scale 1, and the
    extinction is made from the sum."""
    s = t.synth()
    groups = [[(hs.apply_law(LAW2, h), -1), (h, 1)] if i % 3 else [(h, 1)] for i, h in enumerate(s.indices[:150])]
    lines = exti_groups(s, groups, lambda b: 1.0, seed=4)
    agrees(tmp_path, exti_ins(s, ls, None), lines)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
def test_restraints_with_exti_agree_with_shelxl(tmp_path, ls):
    """The restraints with the extinction (the targets as in test_hklf5.py: the atoms of the synthetic structure are not bonded)."""
    s = t.synth()
    lines = exti_lines(s, [LAW2], [0.3], seed=1)
    restraints = {"dfix": ["DFIX 5.5 0.02 N1 S4", "DFIX 4.1 0.02 C2 S4"], "sadi": ["SADI 0.02 N5 O6 C2 S4"]} if ls else \
        {"dfix": ["DFIX 1.5 0.02 N1 S4", "DFIX 1.4 0.02 C2 N3"], "sadi": ["SADI 0.02 N1 S4 C2 N3"]}
    for name, extra in restraints.items():
        agrees(tmp_path / name, hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=extra + ["EXTI %g" % (START if ls else EXTI)], lists=("LIST 4",)), lines)
    anisotropic = {"delu": ["DELU 0.01 0.01 N3 O6 N7"], "rigu": ["RIGU 0.004 0.004 N3 O6 N7"], "simu": ["SIMU 0.04 0.08 1.8 N3 O6 N7"],
                   "isor": ["ISOR 0.1 0.2 O6 N7"]}
    anisotropic["all four"] = [row for rows in list(anisotropic.values()) for row in rows]
    for name, extra in anisotropic.items():
        out = agrees(tmp_path / ("anisotropic " + name).replace(" ", "_"),
                              hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=["ANIS"] + extra + ["EXTI %g" % (START if ls else EXTI)], lists=("LIST 4",)), lines)
        assert t.re.search(r"for\s+([1-9]\d*)\s+restraints", out["shelxl"][1]), name


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", ["EXTI without a number", "DAMP 1 5", "DAMP 5 0.5"])
def test_exti_without_a_number_and_exti_with_damp_agree_with_shelxl(tmp_path, ls, form):
    """What policy takes with HKLF 5 and EXTI besides `EXTI x`: `EXTI` alone (the starting value is 0: at L.S. 15 the refinement
    goes from 0 to the 0.05 of the data, at L.S. 0 the extinction stays 0) and DAMP with EXTI (L.S. 15: the damping changes the
    shifts and the cycle table; at L.S. 0 it changes nothing).  `EXTI` alone and `DAMP 1 5` agree in everything.  `DAMP 5 0.5` has
    the difference of the su that the DAMP of HKLF 5 data without EXTI has (test_hklf5.py: the su of the U of S4, 3 % here, and of O6,
    1.6 %), and the su of EXTI is 1.3 % off (0.00824 against 0.00814): bounded by the sizes seen, 3.2e-5, 2.5e-5 and 1.2e-4."""
    s = t.synth()
    lines = exti_lines(s, [LAW2], [0.3], seed=1)
    extra = ["EXTI"] if form == "EXTI without a number" else ["EXTI %g" % (START if ls else EXTI), form]
    known = {r"^S4 U su$": 3.2e-5, r"^O6 U su$": 2.5e-5, r"^EXTI su$": 1.2e-4} if (form, ls) == ("DAMP 5 0.5", 15) else {}
    agrees(tmp_path, hs.ins_for(s, ls=ls, basf=[0.3], extra_lines=extra, lists=("LIST 4",)), lines, known=known)


# other structures and other seeds than the ones the rules were looked at with (the first four forms above): the comparison at L.S. 15
OTHER = [
    ("P-1", dict(symbol="P -1", seed=12), [LAW2], [0.25]),
    ("P2(1)/c, another seed", dict(symbol="P 1 21/c 1", seed=21), [LAW2, LAW3], [0.2, 0.15]),
    ("P2(1)2(1)2(1) with f''", dict(symbol="P 21 21 21", seed=14, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0)), [LAW2], [0.35]),
    ("P2(1)2(1)2(1) with f'', three domains", dict(symbol="P 21 21 21", seed=15, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0)),
     [LAW2, LAW3], [0.3, 0.2]),
]


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", OTHER, ids=[o[0] for o in OTHER])
def test_other_structures_with_exti_agree_with_shelxl(tmp_path, form, ls):
    _, kw, laws, fractions = form
    s = t.synth(d_min=1.1, **kw)
    agrees(tmp_path, exti_ins(s, ls, fractions), exti_lines(s, laws, fractions, seed=5), absolute=s.anomalous,
                    known={**t.POLAR_BOUNDS} if ls and kw["symbol"] == "P 1 21 1" else {})


# ---- the COD structures with EXTI (slow) ----------------------------------------------------------------------------------------------

# the structures of the adjustment (the rules were looked at with them) and the one that was not (the check); all have a BASF.
# 2022623 has `FREE O2 H7`, which takanawa refuses with HKLF 5 (T-1a; the bond between a water O and its H, in the connectivity
# table only): the input is compared without that line (both programs run without it).  The .hkl of 2022814 has the direction cosines
# of the SADABS output after the batch number (the columns 33 to 80): takanawa refuses the column of the wavelength that begins
# there (T-1a), so both programs read the lines cut at the batch number.
ADJUSTMENT_EXTI = ["2023391", "2023478", "2022623", "2022817"]
CHECK_EXTI = ["2022814"]
DROPPED = {"2022623": {"ACTA", "FREE"}}


def cod_input(name, ls):
    deposit = cifref.read_deposit(COD / (name + ".cif"))
    ins = shelxl.edited(deposit.res_text, drop=DROPPED.get(name, {"ACTA"}), ls_cycles=ls)
    lines = deposit.hkl_text.rstrip("\n").split("\n")
    if name == "2022814":
        lines = [line[:32] for line in lines]
    return ins, lines


# the differences that are known (each limited by its size; the findings, `T-1c`):
# - 2022814 L.S. 0: the z of H18 is 0.4062850 and shelxl prints 0.40629, takanawa 0.40628 (the border of the printed digit, one unit)
# - 2022814 L.S. 15: BASF is 0.1151 in shelxl and 0.1152 in takanawa (0.078 of its su 0.0013; the limit is 0.05 su).  The same
#   difference is there without EXTI (0.11678 and 0.11689) and without f'' (0.11507 and 0.11517), and 40 cycles give the same values,
#   so it is the data and not the cycles; the groups of its form (a component of batch -1 and an observation of batch 2, singles of batch 1
#   and 2) agree in a synthetic P2(1) input.  Limited to 1.2e-4 (0.09 su)
KNOWN_ROWS_EXTI = {"2022814": {r"^H18 z$": 1e-5}}
KNOWN_ROWS_EXTI_15 = {"2022814": {r"^BASF$": 1.2e-4}}
# - 2022623 L.S. 15: the strongest reflection (2 0 0, Fc^2 1.6e5, extinction multiplier 0.22, sigma 6e-4 of Fo^2): Fo^2/(K m) of LIST 4 differs
#   by 3e-5 of its value (the EXTI of the two programs differ by 1e-6, 0.0006 su), which is 0.053 sigma (the limit 0.05); the next row has 0.025
# - 2022814 L.S. 15: `R1 after merging` is 0.0614 in shelxl and 0.0613 in takanawa (a printed unit, the same cause)
KNOWN_CHECK_EXTI_15 = {"2022814": {"R1 after merging": 1.1e-4}}
KNOWN_FCF_EXTI_15 = {"2022623": {"fo2": 0.06},
                     # 2022814: the BASF that differs by 1e-4 changes the mixed Fc^2 of the groups by up to 0.5 where sigma is 0.5
                     # (Fc^2 499.08 against 499.55): Fc^2 0.90 sigma and Fo^2/(K m) 0.75 sigma at most, in 269 and 71 of 11343 rows
                     "2022814": {"fc2": 1.0, "fo2": 0.8}}


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("name", ADJUSTMENT_EXTI + CHECK_EXTI)
def test_cod_hklf5_with_exti_agrees_with_shelxl(tmp_path, name, ls):
    """The final .res of the deposit with L.S. 0 or 15 (FVAR is the deposit's: the osf of the input is not estimated)."""
    ins, lines = cod_input(name, ls)
    known = {**(KNOWN_ROWS_EXTI.get(name, {}) if not ls else {}), **(KNOWN_ROWS_EXTI_15.get(name, {}) if ls else {})}
    out = agrees(tmp_path, ins, lines, name=name, osf=False, absolute=name == "2022814", known=known,
                          known_fcf=KNOWN_FCF_EXTI_15.get(name) if ls else None,
                          known_check=KNOWN_CHECK_EXTI_15.get(name, {}) if ls else {},
                          basf_bound=1.2e-4 if name == "2022814" else 1e-4)
    assert out["shelxl"][1]


# ---- negative mixed intensities --------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("x_exti", [0.05])
def test_a_negative_mixed_intensity_with_exti_agrees_with_shelxl_at_l_s_0(tmp_path, x_exti):
    """BASF 0.8 and 0.7 (1 - 1.5 for the first domain, L.S. 0: a sum of BASF above 1.1 is refused at L.S. > 0): the mixed intensity of
    the groups that have lines of domain 1 with the others' is negative for some; the multiplier of the extinction is made from the
    negative intensity as it is (1 + 0.001 x I lambda^3 / sin 2 theta stays positive for these data; where it does not shelxl gives NaN
    and stops, and takanawa refuses: tests/unit/test_hklf5_rows.py)."""
    s = t.synth(d_min=1.2)
    x = [0.8, 0.7]
    scale_of = lambda b: (1 - sum(x)) if abs(b) == 1 else x[abs(b) - 2]
    groups = [[(hs.apply_law(LAW3, h), -3), (hs.apply_law(LAW2, h), -2), (h, 1)] for h in s.indices[:200]]
    lines = exti_groups(s, groups, scale_of, x=x_exti)
    ins = hs.ins_for(s, ls=0, basf=x, lists=("LIST 4",), extra_lines=("EXTI %g" % x_exti,))
    agrees(tmp_path, ins, lines)


# ---- LIST 6, the difference map and the Q peaks ----------------------------------------------------------------------------------

def exti_map_ins(s, basf, ls, x=EXTI):
    """The .ins of the model that lacks the seventh atom (the data are those of the complete structure), with EXTI (the coefficient
    of the data at L.S. 0, 0.6 of it at L.S. 15), the BASF values, FMAP 2 and PLAN 20 and LIST 6."""
    keep = [0, 1, 2, 3, 4, 6]
    extra = (["BASF " + " ".join("%g" % b for b in basf)] if basf else []) + ["EXTI %g" % (0.6 * x if ls else x), "FMAP 2", "PLAN 20"]
    return hs.subset_ins(s, keep, ls=ls, hklf="HKLF 5", extra_lines=extra, fvar="1.0", lists=("LIST 6",))


def exti_map_forms():
    """{name: (structure, BASF values, lines)}: the data of the complete structure with the extinction."""
    forms = {}
    s = t.synth(d_min=0.9)
    forms["two domains"] = (s, [0.3], exti_lines(s, [LAW2], [0.3], seed=2))
    s3 = t.synth(d_min=0.8, seed=9)
    forms["three domains"] = (s3, [0.3, 0.2], exti_lines(s3, [LAW2, LAW3], [0.3, 0.2], seed=4))
    forms["no BASF"] = (s, [], exti_lines(s, [LAW2], [0.5], seed=6))
    so = t.synth("P 21 21 21", seed=6, d_min=0.9, anomalous=True, cell=(7.9, 6.4, 10.8, 90.0, 90.0, 90.0))
    forms["P212121 with f'', two domains"] = (so, [0.3], exti_lines(so, [LAW2], [0.3], seed=3))
    forms["P212121 with f'', three domains"] = (so, [0.3, 0.2], exti_lines(so, [LAW2, LAW3], [0.3, 0.2], seed=5))
    # 60 groups whose observation is absent and whose label is a strong low-angle component (the multiplier is made from the
    # label's spacing), among 400 ordinary groups
    forms["absent observations, EXTI 0.5"] = (s, [0.3], absent_observation_lines(s, "label", seed=2, n_absent=60, n_normal=400), 0.5)
    return forms


def run_map(tmp_path, form, ls, lst=None):
    s, basf, lines, *rest = exti_map_forms()[form]
    ins = exti_map_ins(s, basf, ls, *rest)
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path / "osf"))
    tf.assert_map_agrees(tmp_path, ins, "\n".join(lines) + "\n", "cmp", known_r1=KNOWN_R1_EXTI.get((form, ls)),
                         weak_peak=(form, ls) in WEAK_PEAK, known_fcf=KNOWN_FCF_MAP_EXTI.get((form, ls)))


# the printed unit of the final R1 (0.0001) where R1 is on the border of the printing of its last digit
KNOWN_R1_EXTI = {}
# the model that lacks an atom, with EXTI 0.5, at L.S. 15: EXTI and BASF differ from shelxl's by 1e-4 (su 0.04) and 2e-5 (su 0.004), and
# the Fo' of LIST 6 of the weak reflection (-6 3 5) (Fc 0.38 against 0.37 as printed; Fo' = Fo^2/(K m) |F0|^2/|Fc|^2 takes the half unit of the
# printed Fc as 0.082 sigma): the largest difference of Fo' is limited to 0.1 sigma
KNOWN_FCF_MAP_EXTI = {("absent observations, EXTI 0.5", 15): {"fo2": 0.1}}
# the two domains at L.S. 0: the sixth Q peak (height 0.73, a peak of the noise) is 0.035 A from shelxl's (0.73 and 0.72 e/A^3) in takanawa's
# list; the list that is made from shelxl's own .fcf, at the two decimals it prints, is takanawa's (all 20 peaks pair)
WEAK_PEAK = {("two domains", 0)}


@pytest.mark.parametrize("ls", [0, 15])
def test_the_difference_map_of_two_domains_with_exti_agrees_with_shelxl(tmp_path, ls):
    run_map(tmp_path, "two domains", ls)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", list(exti_map_forms())[1:], ids=list(exti_map_forms())[1:])
def test_the_difference_map_of_the_synthetic_forms_with_exti_agrees_with_shelxl(tmp_path, form, ls):
    run_map(tmp_path, form, ls)


@pytest.mark.slow
@pytest.mark.parametrize("lst", [4, 6])
@pytest.mark.parametrize("ls", [0, 15])
def test_the_fcf_with_a_strong_exti_agrees_with_shelxl(tmp_path, ls, lst):
    """EXTI 0.5 (the multiplier is 0.3 for the strongest reflections; the lines of one class have other mixtures, so other m): the
    merge of LIST 6 weighs a line by Fo^2/sigma^2 m (the weights of Fo^2/(K m), sigma/(K m); the weights without the m gave Fo'^2
    0.47 sigma off), and LIST 4 has Fc^2 before the correction and Fo^2/(K m)."""
    s = t.synth(d_min=1.0)
    lines = exti_lines(s, [LAW2], [0.3], seed=3, x=0.5)
    report, out = tf.run_fcf(tmp_path, s, dict(basf=[0.3], extra_lines=("EXTI %g" % (0.3 if ls else 0.5),)), lines, ls, lst)
    tf.assert_fcf(report, out, lst)


KNOWN_FCF6_EXTI_15 = {"2022623": {"fo2": 0.06}, "2022814": {"fc2": 1.0, "fo2": 6.0}}


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("name", ADJUSTMENT_EXTI + CHECK_EXTI)
def test_cod_hklf5_with_exti_fcf_list_4_agrees_with_shelxl(tmp_path, name, ls):
    """LIST 4 (Fc^2 before the correction, Fo^2 and sigma over K m) of the deposit's model with L.S. 0 or 15."""
    ins, lines = cod_input(name, ls)
    ins = shelxl.edited(ins, drop={"LIST", "FMAP", "PLAN", "GRID"}, add=["LIST 4"])
    out = t.listing_check.run_both(ins, "\n".join(lines) + "\n", tmp_path, name)
    report = t.fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], name)
    assert out["shelxl_fcf"].strip() and t.fcf_agrees(report, KNOWN_FCF_EXTI_15.get(name) if ls else None), t.fcf_check.format_report(report)
    assert report.n_rows > 1000 and t.fcf_check.read(out["takanawa_fcf"]).list_code == 4


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("name", ADJUSTMENT_EXTI + CHECK_EXTI)
def test_cod_hklf5_with_exti_fcf_list_6_and_difference_map_agree_with_shelxl(tmp_path, name, ls):
    """LIST 6, FMAP 2 and PLAN 20 with the deposit's model (L.S. 0 or 15): the .fcf, the Highest peak and Deepest hole lines, the REM
    line and the 20 Q peaks; and the sections of name.lst that the map writes."""
    ins, lines = cod_input(name, ls)
    ins = shelxl.edited(ins, drop={"LIST", "FMAP", "PLAN", "GRID"}, add=["LIST 6", "FMAP 2", "PLAN 20"])
    tf.assert_map_agrees(tmp_path, ins, "\n".join(lines) + "\n", name, grid_known=name in GRID_NOT_SHELXLS_EXTI,
                         known_fcf=KNOWN_FCF6_EXTI_15.get(name) if ls else None, known_r1=KNOWN_R1_COD_EXTI.get((name, ls)))


# the structures whose automatic grid (grids.py: a fit) is not shelxl's (the rule has the same limit with HKLF 4 data), and the printed
# unit of the final R1 where it is on a border of the printing: filled in from what the comparison showed (the findings, `T-1c`)
GRID_NOT_SHELXLS_EXTI = {"2022817", "2022814"}
KNOWN_R1_COD_EXTI = {}
# LIST 6 of 2022814 at L.S. 15: Fo'^2 differs by 5.7 sigma at most (182 of 3535 rows; 4.7 sigma and 179 rows without EXTI): Fo'^2 is Fo^2/(K m)
# |F0|^2/I, and the sigma of the average over the lines of a class is small where the lines are many and strong, so that the 1e-3 of I
# that the BASF of 1e-4 makes (the same difference as of LIST 4) is a few sigma
