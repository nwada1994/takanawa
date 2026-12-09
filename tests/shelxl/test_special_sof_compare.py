"""Special-site fixed sof, structure factors and output against SHELXL (D-36)."""

import io

import pytest

from takanawa.dev import fcf_check, listing_check, shelxl
from takanawa.shelx import build

from test_special_sof import GROUPS, sof_text

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]

CASES = [("p-1", sof, general, None)
         for general in (False, True) for sof in (None, 11, 10.5, 10.25, 10.8)]
CASES += [("p222", sof, False, None) for sof in (None, 11, 10.5, 10.25)]
CASES += [("p4", 11, False, None)]
CASES += [("p-1", 10.25, False, override) for override in ("part", "afix")]


def _atom_sof(res_text):
    return float(next(line for line in res_text.splitlines()
                      if line.startswith("C1 ")).split()[5])


@pytest.mark.parametrize("group,sof,general,override", CASES)
def test_fixed_special_sof_res_fcf_and_cell_contents(tmp_path, group, sof, general, override):
    weight = 1.0 if general else GROUPS[group][3]
    effective = weight if sof is None or sof == 11 or override else sof - 10
    text = sof_text(group, sof, general, override)
    order = build.build(text).xray_structure.space_group().order_z()
    text = text.replace("UNIT 1 4", "UNIT %.8f %d" % (effective * order, order))
    xs = build.build(text).xray_structure
    intensity = xs.structure_factors(d_min=1.1, algorithm="direct").f_calc().as_intensity_array()
    data = intensity.data() * 4
    intensity = intensity.customized_copy(data=data, sigmas=data * 0.03 + 1)
    buf = io.StringIO()
    intensity.export_as_shelx_hklf(file_object=buf, normalise_if_format_overflow=True)
    out = listing_check.run_both(text, buf.getvalue(), tmp_path, "x", mem="2g")
    for program in ("shelxl", "takanawa"):
        res = (tmp_path / program / "x.res").read_text()
        assert _atom_sof(res) == pytest.approx(10 + effective)
        assert "Cell contents from UNIT instruction and atom list do not agree" not in out[program][1]
        again = build.build(res).xray_structure.scatterers()[0]
        assert again.occupancy == pytest.approx(effective / weight)
    report = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "special sof")
    assert report.ok, fcf_check.format_report(report)
    if group == "p222" and sof == 11:
        # The written correction must also survive SHELXL reading the result.
        reread = tmp_path / "reread"
        reread.mkdir()
        (reread / "x.ins").write_text((tmp_path / "takanawa" / "x.res").read_text())
        (reread / "x.hkl").write_text(buf.getvalue())
        shelxl.run(reread, "x", flags=("-t1",), mem="2g")
        assert _atom_sof((reread / "x.res").read_text()) == 10.25
