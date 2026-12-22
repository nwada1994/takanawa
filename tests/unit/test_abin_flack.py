"""The classical Flack x and Parsons x of an input with ABIN in a space group with no centre (step 2 of ABIN, issue #9, docs/findings/absolute-structure.md,
0.4.0): the structure factor of the inverted structure at -h is F(-h) + the conjugate of A + iB at h (not A + iB at -h), where B is not 0 (f'' in the model
and in name.fab, BOTH_SIDES).  The values are those that shelxl printed for the same input (L.S. 0; tests/shelxl/test_abin.py compares both programs
on the same inputs, with the lines of the absolute structure in the comparison).  No shelxl here."""

import random
import re
import sys
from pathlib import Path

import numpy as np
import pytest

from takanawa import absolute_structure, job

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "dev"))
import hklf5_synth as hs                                    # noqa: E402

BOTH_SIDES = dict(anomalous=3.0, elements={0: "S", 5: "S"})        # f'' of S 3 e in the model (atom 1) and in name.fab (atom 6)
KEEP = (0, 1, 2, 3, 4)
K = 0.99


def abin_case(symbol, seed=11, d_min=1.1, noise_seed=1, twin=0.0, ls=0, extra=("ABIN",)):
    """(.ins, .hkl text, .fab text): the data are those of the whole structure (k^2 |F_kept + F_omitted|^2, noise of 3 % and 2 counts), the model has
    five atoms, name.fab has A + iB of the other two, a line for each unique reflection at its own index (tests/shelxl/test_abin.py `case`).
    `twin`: the fraction of an inversion twin in the data, k^2 ((1 - x) |F + A + iB|^2 (h) + x |F + A + iB|^2 (-h))."""
    s = hs.structure(symbol, seed=seed, d_min=d_min, **BOTH_SIDES)
    rng = random.Random(noise_seed)
    indices = [tuple(int(v) for v in h) for h in s.indices]
    f_keep, f_omit = hs.partial_factors(s, list(KEEP), indices)
    values = np.abs(f_keep + f_omit) ** 2
    if twin:
        f_keep_m, f_omit_m = hs.partial_factors(s, list(KEEP), [tuple(-v for v in h) for h in indices])
        values = (1 - twin) * np.abs(f_keep + f_omit) ** 2 + twin * np.abs(f_keep_m + f_omit_m) ** 2
    k = float("%g" % min(K, (50000.0 / float(np.max(values))) ** 0.5))
    values = k * k * values
    lines = []
    for h, x in zip(indices, values):
        sigma = 0.03 * abs(float(x)) + 2.0
        lines.append(hs.hklf_line(h, float(x) + rng.gauss(0, sigma), sigma))
    lines.append("   0   0   0    0.00    0.00")
    ins = hs.subset_ins(s, list(KEEP), ls=ls, extra_lines=list(extra), fvar="%g" % k, lists=("LIST 4",))
    return ins, "\n".join(lines) + "\n", hs.fab_text(indices, f_omit, "3I4-2F10.4")


# what shelxl 2025/1 printed for these inputs: ((classical x, su), (Parsons x, su, quotients)); the old rule (A + iB at -h, Parsons' fit to
# convergence from the slope 1) gave 0.230(20) and 0.345(27) for the first, 0.193(24) and 0.419(42) for the second
SHELXL = {
    "P 1 21 1": ((0.263, 0.020), (0.354, 0.027, 815)),
    "P 21 21 21": ((0.230, 0.023), (0.426, 0.042, 344)),
    "P 4": ((0.096, 0.018), (0.276, 0.040, 433)),
}


@pytest.mark.parametrize("symbol", sorted(SHELXL))
def test_the_flack_x_and_the_parsons_x_of_abin_in_a_group_with_no_centre_are_shelxls(tmp_path, symbol):
    ins, hkl, fab = abin_case(symbol)
    for suffix, text in ((".ins", ins), (".hkl", hkl), (".fab", fab)):
        (tmp_path / ("x" + suffix)).write_text(text)
    refinement = job.refine_files(tmp_path / "x.ins").refinement
    result = absolute_structure.ordinary(refinement)
    (x, su), (px, psu, n) = SHELXL[symbol][0], SHELXL[symbol][1]
    assert result.classical[0] == pytest.approx(x, abs=0.0006) and result.classical[1] == pytest.approx(su, abs=0.0006)
    assert result.parsons[2] == n
    assert result.parsons[0] == pytest.approx(px, abs=0.0006) and result.parsons[1] == pytest.approx(psu, abs=0.0006)


def test_the_second_component_of_an_inversion_twin_with_abin_takes_the_conjugate_of_a_plus_ib_at_h(tmp_path):
    """TWIN and BASF with ABIN where the model and name.fab both have f'' (data of an inversion twin of 0.3, P2(1)2(1)2(1), L.S. 10 from BASF 0.2):
    the second component, F(-h), takes the conjugate of A + iB at h.  What shelxl 2025/1 printed: R1 0.1009 (948 Fo > 4 sigma) and 0.1022, wR2
    0.3272, GooF 3.143, BASF 0.56081(2212); with A + iB at -h, as the rule was, takanawa has R1 0.1083, wR2 0.3497, GooF 3.385 and BASF 0.426."""
    ins, hkl, fab = abin_case("P 21 21 21", twin=0.3, ls=10, extra=("ABIN", "TWIN", "BASF 0.2"))
    for suffix, text in ((".ins", ins), (".hkl", hkl), (".fab", fab)):
        (tmp_path / ("x" + suffix)).write_text(text)
    result = job.refine_files(tmp_path / "x.ins", strict=True)
    final = result.final
    assert (final.r1_gt, final.r1_all, final.wr2, final.goof) == pytest.approx((0.1009, 0.1022, 0.3272, 3.143), abs=6e-5 * 1.5, rel=1e-3)
    assert result.refinement.twin_components[0].value == pytest.approx(0.56081, abs=0.0011)


def test_the_fcf_of_an_inversion_twin_with_abin_has_the_intensities_of_the_least_squares(tmp_path):
    """LIST 4 has the mixed Fc^2 of every reflection, calculated apart from the least squares (fcf.document): with f'' on both sides it is the
    least squares' own, so that the second component has the conjugate of A + iB at h there too (the ratio of the two is the scale, k^2, alone)."""
    from takanawa import fcf
    from takanawa.reflections import representative
    ins, hkl, fab = abin_case("P 21 21 21", twin=0.3, ls=4, extra=("ABIN", "TWIN", "BASF 0.2"))
    for suffix, text in ((".ins", ins), (".hkl", hkl), (".fab", fab)):
        (tmp_path / ("x" + suffix)).write_text(text)
    refinement = job.refine_files(tmp_path / "x.ins", strict=True).refinement
    document = fcf.document(refinement, refinement.model.ins, "x", 4)
    xs = refinement.model.xray_structure
    sg = xs.space_group()
    by_index = {r.hkl: r.f_sq_calc for r in document.reflections}
    indices = [tuple(int(v) for v in h) for h in refinement.ls.observations.fo_sq.indices()]
    ratio = np.array([float(c) / by_index[representative(h, sg, friedel=False)] for h, c in zip(indices, refinement.ls.fc_sq.data())])
    assert np.max(np.abs(ratio / np.median(ratio) - 1)) < 1e-6
