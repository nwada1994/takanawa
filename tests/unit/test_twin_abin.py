"""ABIN with a general twin (docs/findings/twin.md, `ABIN and general twins`): the A + iB of the line of a component, the lines that name.fab
lacks, and a refinement that finds the parameters back.  No shelxl; what shelxl does is in tests/shelxl/test_general_twin_abin.py."""
import sys
from pathlib import Path

import numpy as np
import pytest

from takanawa import abin, job, native_rows
from takanawa.shelx import insfile, policy

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "shelxl"), str(Path(__file__).resolve().parents[2] / "scripts" / "dev")]
import twin_inputs as ti            # noqa: E402

pytestmark = pytest.mark.skipif(native_rows.LIB is None, reason="the C++ kernel is not built")


def write(tmp_path, ins, hkl, fab, name="t"):
    (tmp_path / (name + ".ins")).write_text(ins)
    (tmp_path / (name + ".hkl")).write_text(hkl)
    (tmp_path / (name + ".fab")).write_text(fab)


def test_a_general_twin_with_abin_passes_the_policy_and_an_osf_of_one_does_not():
    ins, _, _, _ = ti.abin_case("P 1 21/c 1", 31, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, (0.6, 0.4), cycles=3, extra=("ABIN",))
    assert policy.check(insfile.read(ins)).errors == []
    # (the same with L.S. 0 and an osf of 1.0, and the .fab of an input with ABIN and CGLS or SWAT, are still named)
    assert any("estimates it" in e for e in policy.check(insfile.read(ins.replace("L.S. 3", "L.S. 0").replace("FVAR 0.99", "FVAR 1.0"))).errors)
    assert any("SWAT" in e for e in policy.check(insfile.read(ins.replace("ABIN", "ABIN\nSWAT"))).errors)


def test_noise_free_data_with_the_true_a_plus_ib_of_the_lines_fit_with_the_rule(tmp_path):
    """Noise-free data of an input whose omitted atoms have no f'' and the true BASF: Fc^2 of the least squares is the mixture of the
    components with the true partial structure factors at their own indices, so wR2 is 0 (to the rounding of the cell)."""
    ins, hkl, fab, info = ti.abin_case("P 21 21 21", 32, (0, 1, 0, 1, 0, 0, 0, 0, -1), -4, (0.4, 0.25, 0.2, 0.15), cycles=0,
                                       extra=("ABIN",), noise=False, anomalous=True, start=[0.25, 0.2, 0.15])
    write(tmp_path, ins, hkl, fab)
    r = job.refine_files(tmp_path / "t.ins", strict=True).refinement
    assert r.ls.wR2() < 2e-3


def test_the_lines_of_the_components_take_the_a_plus_ib_of_their_own_index(tmp_path):
    """The A + iB of a component's line is that of its own index, carried from the class's row as the lines of HKLF 5 data are: where the
    omitted atoms have f'' (the model has it too), which makes the Friedel law of the part false, it differs from the reading of the
    index as a data index (the class's row taken to the representative and from there by the phase), as shelxl's does (16 inputs,
    tests/shelxl/test_general_twin_abin.py)."""
    ins, hkl, fab, info = ti.abin_case("P 21 21 21", 32, (0, 1, 0, 1, 0, 0, 0, 0, -1), -4, (0.4, 0.25, 0.2, 0.15), cycles=0,
                                       extra=("ABIN",), noise=False, both_sides=True)
    write(tmp_path, ins, hkl, fab)
    r = job.refine_files(tmp_path / "t.ins", strict=True).refinement
    lines = native_rows.Lines(r.ls)
    values = native_rows.twin_partial(r.abin, lines.label_hkl[lines.owner], lines.hkl, lines.kind, True)
    assert np.allclose(values[lines.kind > 0], r.abin.at(lines.hkl[lines.kind > 0], lines=True))
    assert np.allclose(values[lines.kind == 0], r.abin.at(lines.label_hkl[lines.owner][lines.kind == 0]))
    data_reading = r.abin.at(lines.hkl[lines.kind > 0])
    assert np.count_nonzero(np.abs(data_reading - values[lines.kind > 0]) > 1e-6) > 10


def test_the_inversion_twin_keeps_the_conjugate_of_a_plus_ib_at_h():
    class Partial:
        def at(self, hkl, lines=False):
            return np.array([complex(*h[:2]) for h in np.asarray(hkl)])
    label = np.array([[1, 2, 3], [2, 0, 1]])
    line = np.array([[1, 2, 3], [-1, -2, -3], [2, 0, 1], [-2, 0, -1]])
    kind = np.array([0, 1, 0, 1])
    owner = np.array([0, 0, 1, 1])
    values = native_rows.twin_partial(Partial(), label[owner], line, kind, False)
    assert values.tolist() == [1 + 2j, 1 - 2j, 2 + 0j, 2 - 0j]
    general = native_rows.twin_partial(Partial(), label[owner], line, kind, True)
    assert general.tolist() == [1 + 2j, -1 - 2j, 2 + 0j, -2 + 0j]


def test_the_lines_that_name_fab_lacks_are_named_for_every_component_of_every_reflection(tmp_path):
    """The three classes of P2(1)/c that name.fab leaves out are named as shelxl names them (the reflections in the order of name.fcf, the
    components of a reflection from the last to the first, each at the index that the matrix makes of the representative: seed 21 of
    tests/shelxl/test_general_twin_abin.py, the stop of shelxl compared there)."""
    ins, hkl, fab, _ = ti.abin_case("P 1 21/c 1", 21, (1, 0, 1, 0, -1, 0, 0, 0, -1), 2, (0.6, 0.4), cycles=0, extra=("ABIN",), both_sides=True,
                                    noise=False)
    gone = {(-2, 1, 1), (2, 7, 1), (-4, 6, 6)}
    kept = [row for row in fab.splitlines()[:-1] if tuple(int(v) for v in row.split()[:3]) not in gone]
    write(tmp_path, ins, hkl, "\n".join(kept + [fab.splitlines()[-1]]) + "\n")
    with pytest.raises(job.AbinStop) as stop:
        job.refine_files(tmp_path / "t.ins", strict=True)
    assert stop.value.count == 6
    assert [" ".join(line.split("reflection")[1].split()) for line in stop.value.lines] == [
        "-2 1 1", "2 -1 -1 (twin component 2)", "-2 -7 -1 (twin component 2)", "2 7 1", "-4 6 6", "4 -6 -6 (twin component 2)"]


def test_a_refinement_with_abin_and_a_general_twin_finds_the_parameters_back(tmp_path):
    ins, hkl, fab, info = ti.abin_case("P -1", 33, (0, -1, 0, 1, -1, 0, 0, 0, 1), 3, (0.45, 0.25, 0.3), cycles=12, extra=("ABIN",),
                                       noise=True, anomalous=True)
    write(tmp_path, ins, hkl, fab)
    r = job.refine_files(tmp_path / "t.ins", strict=True).refinement
    values = sorted(c.value for c in r.twin_components)
    assert values == pytest.approx([0.25, 0.3], abs=0.03)
    assert r.ls.wR2() < 0.12
