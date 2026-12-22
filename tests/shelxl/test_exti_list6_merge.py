"""LIST 6 of HKLF 4 data with EXTI against shelxl: the merge of the lines of a class (step T-1c fix, decision A, docs/findings/
hklf5-abin-twst.md `T-1c fix`, docs/findings/exti.md).

SHELXL averages the lines of a class of the Fourier data (and of LIST 6) with the weights of Fo^2/(K m) and sigma/(K m), which are those of
Fo^2 and sigma times the multiplier m of the line (Fo^2/sigma^2 m, or 3 m/sigma): the lines of one class have another m wherever they
have another calculated intensity: the Friedel opposites of a non-centrosymmetric group under MERG 2, or the twin components.  takanawa
weighed them without the m (Fo'^2 0.087 sigma off for a P2(1)2(1)2(1) input with EXTI 0.5); it multiplies the weights by m for every
kind of data now.  A class of one line (a centrosymmetric group, MERG 3) has the same Fo'^2 whatever the weight.  The inputs here have a
strong EXTI (0.5 or 2) so that m differs among the lines of a class; the deposits with EXTI of the other tests (a weak EXTI, m near 1)
do not show it.

The two values of Flack x differ with so strong an EXTI (`t.flack_near`, docs/findings/absolute-structure.md).
"""

import sys
from pathlib import Path

import pytest

import test_hklf5 as t
import test_hklf5_fcf as tf
from takanawa.dev import fcf_check, listing_check

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                                      # noqa: E402

pytestmark = t.pytestmark

X = 0.5                                       # the EXTI of the data
ORTHORHOMBIC = (7.9, 6.4, 10.8, 90.0, 90.0, 90.0)
# the forms: (symbol, anomalous, cell, extra instructions); the data of the complete structure of HKLF 4 (a unique reflection of the
# group, Friedel opposites apart where it has no centre), the model lacks its seventh atom
FORMS = {
    "P2(1)2(1)2(1) with f'', MERG 2": ("P 21 21 21", True, ORTHORHOMBIC, []),
    "P2(1)2(1)2(1) with f'', MERG 3": ("P 21 21 21", True, ORTHORHOMBIC, ["MERG 3"]),
    "P2(1)/c": ("P 1 21/c 1", False, t.CELL, []),
    "P2(1) with f'', MERG 2": ("P 1 21 1", True, t.CELL, []),
}


def hklf4_map_input(tmp_path, form, ls):
    symbol, anomalous, cell, extra = FORMS[form]
    s = t.synth(symbol, seed=6, d_min=0.9, anomalous=anomalous, cell=cell)
    lines = [line[:28] for line in hs.hklf5(s, [], [], noise=1.0, seed=3, extinction=X)[0]]
    ins = hs.subset_ins(s, [0, 1, 2, 3, 4, 6], ls=ls, hklf="HKLF 4", extra_lines=["EXTI %g" % (0.6 * X if ls else X), "FMAP 2", "PLAN 20"] + extra,
                        fvar="1.0", lists=("LIST 6",))
    if not ls:
        ins = ins.replace("FVAR 1.0", "FVAR " + t.osf_of(ins, lines, tmp_path / "osf"))
    return ins, "\n".join(lines) + "\n"


@pytest.mark.parametrize("ls", [0, 15])
def test_the_list_6_of_a_non_centrosymmetric_group_with_a_strong_exti_agrees_with_shelxl(tmp_path, ls):
    """P2(1)2(1)2(1) with f'' (MERG 2: the Friedel opposites are two lines of a class, with their own m): Fo'^2 of LIST 6 is
    0.087 sigma (L.S. 0) and 0.103 sigma (L.S. 15) off without the m in the weights, 0.004 with it; `R1 after merging` (0.1515
    against 0.1516), the position of the deepest hole and the Q peaks follow."""
    ins, hkl = hklf4_map_input(tmp_path, "P2(1)2(1)2(1) with f'', MERG 2", ls)
    tf.assert_map_agrees(tmp_path, ins, hkl, "cmp", known_flack=True)


@pytest.mark.slow
@pytest.mark.parametrize("ls", [0, 15])
@pytest.mark.parametrize("form", ["P2(1)2(1)2(1) with f'', MERG 3", "P2(1)/c"])
def test_the_list_6_of_a_class_of_one_line_with_a_strong_exti_is_as_before_and_agrees_with_shelxl(tmp_path, form, ls):
    """MERG 3 and a centrosymmetric group merge the Friedel opposites before the Fourier data: one line to a class, whose
    Fo'^2 does not depend on the weight (the output is the same as without the m in the weights)."""
    ins, hkl = hklf4_map_input(tmp_path, form, ls)
    tf.assert_map_agrees(tmp_path, ins, hkl, "cmp", known_flack=True)


@pytest.mark.slow
def test_the_list_6_of_p21_with_f_double_prime_at_l_s_0_with_a_strong_exti_agrees_with_shelxl(tmp_path):
    """The polar axis (a shift of the origin along y at L.S. > 0, I-9) does not come into L.S. 0; Fo'^2 0.040 sigma without the m in
    the weights, 0.008 with it."""
    ins, hkl = hklf4_map_input(tmp_path, "P2(1) with f'', MERG 2", 0)
    tf.assert_map_agrees(tmp_path, ins, hkl, "cmp", known_flack=True)


# ---- twins (FMAP is not accepted with TWIN and EXTI: the .fcf and `R1 after merging`) ------------------------------------------

def twin_input(kind, x):
    """(ins, hkl text) of a twin of two components whose Fo^2 carry the extinction x (the multiplier of the mixed intensity, as
    test_general_twin.py makes them), BASF and EXTI refined from the true values, LIST 6; `kind` 'inversion' (P2(1)2(1)2(1), the
    law -1 0 0 0 -1 0 0 0 -1) or 'general' (the metric-preserving form of test_general_twin.py)."""
    import random

    import numpy as np
    from cctbx import xray

    from takanawa import fourier_data
    from takanawa.shelx import build

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
    if kind == "inversion":
        from probe_twin_synth import case
        ins, _ = case(79, 0.3, cycles=15)
        ins = ins.replace("TWIN\n", "TWIN -1 0 0 0 -1 0 0 0 -1 2\n")
        law = -np.eye(3, dtype=int)
    else:
        import probe_twin_general_refine as general
        ins, _ = general.make_input("plain")
        ins = ins.replace("L.S. 40", "L.S. 15")
        law = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    ins = ins.replace("TWIN ", "EXTI %g\nLIST 6\nTWIN " % (0.6 * x), 1)
    model = build.build(ins)
    xs = model.xray_structure
    indices = [tuple(int(v) for v in h) for h in xs.build_miller_set(anomalous_flag=True, d_min=1.0).indices()]
    intensities = np.zeros(len(indices))
    for fraction, matrix in ((0.7, np.eye(3, dtype=int)), (0.3, law)):
        factors, _ = fourier_data.structure_factors([tuple(matrix @ h) for h in indices], xs.crystal_symmetry(), xs)
        intensities += fraction * np.abs(np.asarray(factors)) ** 2
    correction = xray.shelx_extinction_correction(xs.unit_cell(), model.wavelength, x)
    intensities = np.asarray([v * correction.compute(h, v, False)[0] for h, v in zip(indices, intensities)])
    intensities *= 3000 / max(intensities)
    rng = random.Random(79)
    lines = []
    for h, value in zip(indices, intensities):
        sigma = 0.03 * abs(value) + 2
        lines.append("%4d%4d%4d%8.2f%8.2f" % (*h, value + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    return ins, "\n".join(lines) + "\n"


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["inversion", "general"])
def test_the_list_6_of_a_twin_with_a_strong_exti_agrees_with_shelxl(tmp_path, kind):
    """The two lines of a Friedel class of an inversion twin (or the lines of a class of a general twin) have other mixed intensities,
    so other m.  EXTI 2: Fo'^2 of LIST 6 is 0.033 sigma off (inversion twin; 0.013 for the general one) without the m in the weights,
    0.0005 (0.003) with it; the largest difference over the printed unit is limited to 0.01 sigma here, which the earlier weights do not
    keep for the inversion twin (the criterion of spec §2, 0.05 sigma, they kept)."""
    ins, hkl = twin_input(kind, 2.0)
    out = listing_check.run_both(ins, hkl, tmp_path, "cmp")
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "cmp")
    assert out["shelxl_fcf"].strip() and t.fcf_agrees(report, {"fo2": 0.01}), fcf_check.format_report(report)
    check = listing_check.check(out["shelxl"][0], out["shelxl"][1], out["takanawa"][0], out["takanawa"][1], "cmp",
                                symmetry=out["symmetry"], ties=out["ties"])
    pairs = [p for p in check.pairs if p.kind == "R1 after merging"]
    assert pairs and all(p.layout_ok and p.values_ok is not False for p in pairs), listing_check.format_report(check)
