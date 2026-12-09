"""EADP and EXYZ against shelxl (spec §2, step 21; docs/findings/eadp-exyz.md).

Made-up structures (scripts/dev/eadp_synth.py) whose data come from the model the .ins
describes, refined to convergence by both programs.  The cases are the ones of
scripts/dev/compare_eadp_exyz.py: the first group are the tuning cases the rules were looked
for with, the second group (heldout) have other space groups, seeds, atom orders and the
COD structures, and were not used to choose any rule.  The COD cases are slow.
"""

import sys
from pathlib import Path

import pytest

from takanawa.dev import compare, shelxl

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "dev"))
import compare_eadp_exyz as cases  # noqa: E402

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

QUICK = [
    "t_eadp2", "t_eadp_order", "t_eadp_chain", "t_eadp_iso3_rev", "t_exyz_same_site", "t_exyz_iso",
    "t_fvar_first", "t_fvar_second", "t_fixed_first", "t_restr_all", "t_riding_eadp",
    "t_disorder_eadp", "h_eadp_pbca", "h_exyz_p1", "h_fvar_pbca", "h_disorder_pbca",
]
# 2023004 cannot be compared until TWIN and BASF are implemented: without them the
# deposited model does not converge in either program. The old diagnostic strips AFIX 147;
# the intact 2020000 model has a separate converged test below (step 22b).
NOT_CONVERGING = {
    "h_cod_2023004": "TWIN and BASF require step 28a; the untwinned diagnostic does not converge "
                     "in SHELXL either (docs/findings/eadp-exyz.md)",
}
SLOW = [pytest.param(name, marks=pytest.mark.xfail(strict=True, reason=NOT_CONVERGING[name]))
        for name in sorted(NOT_CONVERGING)] + ["h_cod_1566848_eadp", "h_cod_2023204_eadp",
                                               "h_cod_2243923_eadp"]


def check(result):
    assert not result.failures, compare.format_comparison(result)
    # every row that was compared must have been (a comparison that stops is a failure)
    assert sum(row.ok is not None for row in result.rows) > 30


@pytest.fixture(scope="module")
def cod_run(tmp_path_factory):
    """cases.run of a COD case, made once: the xfail of its values and the test of its runs read it."""
    runs = {}

    def run(name):
        if name not in runs:
            runs[name] = cases.run(name, tmp_path_factory.mktemp(name))
        return runs[name]
    return run


@pytest.mark.parametrize("name", QUICK)
def test_eadp_exyz_agree_with_shelxl(name, tmp_path):
    check(cases.run(name, tmp_path))


@pytest.mark.slow
@pytest.mark.parametrize("name", SLOW)
def test_cod_with_eadp_agrees_with_shelxl(name, cod_run):
    check(cod_run(name))


@pytest.mark.slow
@pytest.mark.parametrize("name", sorted(NOT_CONVERGING))
def test_cod_not_converging_runs_to_the_end_in_both(name, cod_run):
    """Not an xfail: the values of these two are not compared, but a shelxl or a takanawa that stops
    in the middle is a failure here, not an expected one (a stop gives a row ending in 'finished')."""
    result = cod_run(name)
    stops = [row.item for row in result.rows if row.item.endswith(" finished")]
    assert not stops, compare.format_comparison(result)
    assert any(row.item == "parameters" for row in result.rows), compare.format_comparison(result)


@pytest.mark.slow
@pytest.mark.parametrize("name, parameters", [("h_cod_2020000_ls1", 326), ("h_cod_2023004_ls1", 341)])
def test_cod_parameter_count_with_eadp_agrees_with_shelxl(name, parameters, tmp_path):
    """The number of parameters of the two COD structures that do not converge: one cycle is
    enough for the count, which does not depend on the cycles."""
    result = cases.run(name, tmp_path)
    (row,) = [r for r in result.rows if r.item == "parameters"]
    assert row.shelxl == parameters and row.takanawa == parameters and row.ok, (
        compare.format_comparison(result))


@pytest.mark.slow
def test_cod_2020000_with_riding_groups_agrees_with_shelxl(tmp_path):
    ins, hkl = cases._cod("stage3/2020000.cif", cycles=15)
    result = compare.compare(ins, hkl, tmp_path, mem="2g")
    check(result)
    assert next(row for row in result.rows if row.item == "parameters").shelxl == 326
    shift = next(row for row in result.rows if row.item == "max shift/su, last cycle")
    assert shift.shelxl < .05 and shift.takanawa < .05
