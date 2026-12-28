"""EADP and EXYZ for atoms on special positions against shelxl (spec §2; docs/findings/eadp-special.md).

Made-up structures (scripts/dev/eadp_special_synth.py) whose data come from the model the .ins
describes, refined to convergence by both programs.  The cases are those of
scripts/dev/probe_eadp_special.py, which the rules were looked for with.
"""

import io
import sys
from pathlib import Path

import pytest

from takanawa import job
from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
import compare_eadp_special as cases  # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

QUICK = [
    "pmmm:mx_my", "pmmm:my_mx", "pmmm:mm_mx", "pmmm:gen_inv", "pmmm:three", "high:c_3m_4m",
    "high:h_gen_3", "high:t_m_4", "iso_all:i_three", "coded:gen_fvar_mx", "occ:mixed_mx",
    "occ:part_gen_mx", "exyz:same_mx", "exyz:gen_mx", "combined:isor_all", "combined:c_eadp_rigu", "coded:gen_allfixed_mx",
    "apart:x_g11", "apart:g_x11", "apart:x_y11", "apart:mm_x11", "apart:x_near", "apart:three_x",
    "iso_coded:fvar_mx", "iso_coded:fvar_two", "iso_coded:mixed_fvar", "iso_coded:eadp_lead_fvar",
    "iso_coded:riding_fvar", "combined:exti", "combined:sump",
    "combined:cgls", "twin:twin_cgls", "more:mixed_3fold", "more:neg_part_lead",
]
# refused by takanawa (the other names of the groups): coded anisotropic U on a special first atom, EXYZ without EADP,
# EADP with HKLF 5.  Accepted, but not compared here: the data of these cases are those of the atoms at the positions where they are
# written, so the model of a group does not fit them and the two programs stop apart from one minimum; the same forms
# with data that fit are in the group "apart"
REFUSED = {
    "coded": {"mx_fvar_gen", "mx_fixed_gen"},
    "exyz": {"same_mx_exyz_only", "gen_mx_noeadp", "mx_my_noeadp", "mx_gen", "mx_my", "mm_mx"},
    "sof": {"gen_mx_11"},
    "twin": {"hklf5"},
}
SLOW = [pytest.param("%s:%s" % (group, name)) for group in cases.GROUPS for name in cases.cases(group)
        if name not in REFUSED.get(group, ()) and "%s:%s" % (group, name) not in QUICK]


def check(case, workdir):
    result = cases.run(*case.split(":"), workdir)
    assert not result.failures, compare.format_comparison(result)
    # every row that was compared must have been (a comparison that stops is a failure)
    assert sum(row.ok is not None for row in result.rows) > 15


@pytest.mark.parametrize("case", QUICK)
def test_eadp_on_special_positions_agrees_with_shelxl(case, tmp_path):
    check(case, tmp_path)


@pytest.mark.slow
@pytest.mark.parametrize("case", SLOW)
def test_eadp_on_special_positions_agrees_with_shelxl_in_the_other_cases(case, tmp_path):
    check(case, tmp_path)


@pytest.mark.parametrize("case", ["x_g11", "x_mm11", "three_x"])
def test_the_cif_atom_sites_of_exyz_atoms_at_different_positions_are_those_of_shelxl(case, tmp_path):
    ins, hkl = cases.cases("apart")[case]
    ins = ins.replace("\nWGHT", "\nACTA\nWGHT", 1)
    rows = {}
    for program in ("shelxl", "takanawa"):
        directory = tmp_path / program
        directory.mkdir()
        (directory / "t.ins").write_text(ins)
        (directory / "t.hkl").write_text(hkl)
        if program == "shelxl":
            shelxl.run(directory, "t", flags=("-t1",), mem="2g")
        else:
            assert job.run(str(directory / "t"), threads=1, stream=io.StringIO()) == 0
        text = (directory / "t.cif").read_text(encoding="latin-1")
        names = [line.split()[0] for line in ins.splitlines() if line.startswith(("C1 ", "N9 ", "O9 "))]
        # label, type, U type, occupancy, site symmetry order and the four flags
        rows[program] = [[w[i] for i in (0, 1, 6, 7, 8, 9, 10, 11, 12)]
                         for w in (line.split() for line in text.splitlines())
                         if len(w) == 15 and w[0] in names]
    assert len(rows["shelxl"]) >= 2 and rows["takanawa"] == rows["shelxl"]
