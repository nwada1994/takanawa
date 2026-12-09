"""Writing a deposited model back unchanged must reproduce SHELXL's .res
up to HKLF, character for character (number formats and codes)."""

from pathlib import Path

import pytest

from takanawa.dev import cifref
from takanawa.shelx import build, write_res

DATA = Path(__file__).parent.parent / "data"
CIFS = sorted(DATA.glob("*.cif"))


@pytest.mark.regression
@pytest.mark.parametrize("path", CIFS, ids=[p.stem for p in CIFS])
def test_res_written_back_unchanged(path):
    deposit = cifref.read_deposit(path)
    model = build.build(deposit.res_text, disp_defaults=deposit.reference.dispersion)
    deposited = deposit.res_text.split("\n")
    hklf = next(i for i, line in enumerate(deposited) if line.upper().startswith("HKLF"))
    written = write_res.write(model.ins, model.xray_structure,
                              model.free_variables).split("\n")
    assert written[:hklf + 1] == deposited[:hklf + 1]
