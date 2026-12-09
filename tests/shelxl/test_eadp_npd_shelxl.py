"""A U shared by EADP that is beyond the bounds or non-positive definite (spec §8.7,
docs/findings/eadp-exyz.md): the two atoms GP1 and GP2 of probe.npd_axis_ins_text() (general
positions, U13 = 1.0 or all U negative) in one EADP group, with the shifts switched off.  shelxl
gives both the U of the first atom, lifted to its bounds; so does takanawa.  The statistics of an
NPD structure are not compared (they differ from shelxl's without EADP too, spec §8.7 4)."""

import pytest

from takanawa.dev import shelxl

import npd_scenarios as npd
import probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

CASES = {
    "eadp": (["EADP GP1 GP2"], 1),
    "eadp-reversed": (["EADP GP2 GP1"], 1),
    "xnpd": (["EADP GP1 GP2", "XNPD .01"], 1),
    "three-cycles": (["EADP GP1 GP2"], 3),
}


@pytest.fixture(scope="module", params=sorted(CASES))
def runs(request, tmp_path_factory):
    lines, cycles = CASES[request.param]
    ins = probe.npd_axis_ins_text(ls_cycles=cycles).replace("WGHT 0.1", "\n".join(lines) + "\nWGHT 0.1")
    return npd.run_both(ins, probe.npd_axis_hkl_text(), tmp_path_factory.mktemp(request.param))


def test_the_group_has_the_u_shelxl_gives_it(runs):
    s_u, t_u = (npd.res_u(runs[program][2]) for program in ("shelxl", "takanawa"))
    for atom in ("GP1", "GP2", "C1", "C5"):
        assert t_u[(atom, 0)] == pytest.approx(s_u[(atom, 0)], abs=1e-4), atom
    assert s_u[("GP1", 0)] == s_u[("GP2", 0)]
    assert t_u[("GP1", 0)] == t_u[("GP2", 0)]


def test_the_same_atoms_are_npd_and_split(runs):
    s_stdout, s_lst, _ = runs["shelxl"]
    t_stdout, t_lst, _ = runs["takanawa"]
    assert npd.errors(s_stdout) == npd.errors(t_stdout) == []
    assert npd.npd_atoms(t_lst) == npd.npd_atoms(s_lst)
    assert npd.summary_line(t_lst) == npd.summary_line(s_lst)


# --- an isotropic U shared by two atoms, below zero or above 2.0 in the input ---

def iso_ins(u, cycles, eadp=True):
    """probe.npd_iso_ins_text() (C6 in a general position, C7 on the axis, C8 fixed, all of U = u)
    with one more atom C9 in a general position, of U = 0.03, sharing its U with C6 (the first
    atom in the file).  C9's own U is not u: a shared U bounded once (shelxl) gives C9 the bounded
    value, while bounds applied atom by atom would leave C9 at 0.03."""
    text = probe.npd_iso_ins_text(ls_cycles=cycles, u=u)
    text = text.replace("HKLF 4", "C9 1 0.15000 0.62000 0.38000 11.0 0.03\nHKLF 4")
    text = text.replace("UNIT 12", "DISP $C 0 0 0\nUNIT 12")
    return text.replace("WGHT 0.1", "EADP C6 C9\nWGHT 0.1") if eadp else text


@pytest.fixture(scope="module")
def iso_data():
    base = probe.npd_iso_ins_text(ls_cycles=1, physical=True).replace(
        "HKLF 4", "C9 1 0.15000 0.62000 0.38000 11.0 0.03\nHKLF 4")
    return probe.hkl_text(base, d_min=0.8, seed=3)


@pytest.mark.parametrize("u, cycles", [(-0.45, 1), (-0.45, 3), (-0.0005, 1), (2.5, 1)])
def test_a_shared_isotropic_u_is_kept_at_the_bounds_shelxl_keeps(u, cycles, iso_data, tmp_path):
    runs = npd.run_both(iso_ins(u, cycles), iso_data, tmp_path)
    s_u, t_u = (npd.res_u(runs[program][2]) for program in ("shelxl", "takanawa"))
    assert s_u[("C9", 0)] == s_u[("C6", 0)]        # shelxl: one U for the group, the first atom's
    for atom in ("C6", "C9"):
        assert t_u[(atom, 0)] == pytest.approx(s_u[(atom, 0)], abs=1e-5), atom
    assert t_u[("C6", 0)] == t_u[("C9", 0)]
    assert npd.errors(runs["shelxl"][0]) == npd.errors(runs["takanawa"][0]) == []
    assert npd.npd_atoms(runs["takanawa"][1]) == npd.npd_atoms(runs["shelxl"][1])
