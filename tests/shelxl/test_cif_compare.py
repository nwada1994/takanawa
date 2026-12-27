"""name.cif of takanawa against that of shelxl, item by item (spec §9.5; scripts/dev/compare_cif.py;
docs/findings/cif-output.md).  Runs shelxl only where it is installed."""

import importlib.util
from pathlib import Path

import iotbx.cif
import pytest

from takanawa.dev import shelxl

from test_acta import deposit_input, run_both

spec = importlib.util.spec_from_file_location("compare_cif", Path(__file__).parents[2] / "scripts/dev/compare_cif.py")
compare_cif = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare_cif)

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# what may differ: the last digit or so of the weight and of the absorption coefficient (the atomic weights), the
# estimate of the transmission ('?'), the shifts of the last cycle and the difference map (as name.lst has them), and the
# 5th and 6th decimal of the coordinates that no cycle refines (riding H)
ALLOWED = ("_chemical_formula_weight", "_exptl_absorpt_coefficient_mu", "_shelx_estimated_absorpt",
           "_refine_ls_shift/su", "_refine_diff_density", "_atom_site_fract")


def cif_differences(tmp_path, ins, hkl):
    run_both(tmp_path, ins, hkl)
    theirs = (tmp_path / "shelxl" / "x.cif").read_bytes().decode("latin-1")
    ours = (tmp_path / "takanawa" / "x.cif").read_bytes().decode("latin-1")
    iotbx.cif.reader(input_string=ours, raise_if_errors=True)
    _, lines = compare_cif.compare(ours, theirs)
    return [line for line in lines
            if line.split()[0] in ("missing", "extra", "order", "different", "unknown", "shape")
            and not any(name in line for name in ALLOWED)]


@pytest.mark.parametrize("cod, add", [
    ("2023085", ["ACTA", "BOND $H", "CONF"]),
    pytest.param("2023215", ["ACTA", "BOND $H", "SIZE 0.1 0.2 0.3"], marks=pytest.mark.slow),
])
def test_the_cif_has_the_items_and_rows_of_shelxl(tmp_path, cod, add):
    ins, hkl = deposit_input(cod, add=add, cycles=4)
    assert cif_differences(tmp_path, ins, hkl) == []
