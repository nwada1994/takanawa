"""sigma 0 and negative sigma in the .hkl, against shelxl (spec §7, D-32;
docs/findings/ls0-and-sigma0.md).

Three reflections are added to the probe's data (their indices are not in it): one with
sigma 0 and a positive Fo^2, one with sigma 0 and a negative Fo^2, and one with a negative
sigma.  shelxl uses |sigma|, and a sigma of 0 becomes 0.1 after the HKLF scale (HKLF 4 2
gives 0.1 too).  The .fcf of LIST 6 carries the sigma and Fo'^2 of every reflection, so
it is compared with fcf_check, as the COD tests do.  Runs shelxl only where it is
installed.
"""

import pytest

from takanawa.dev import fcf_check, listing_check, shelxl

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

# (h, k, l, Fo^2, sigma): indices absent from the probe's data
EXTRA = [(9, 9, 9, 50.0, 0.0), (9, 9, 8, -5.0, 0.0), (9, 8, 9, 80.0, -3.0)]


def with_extra(hkl_text):
    lines = hkl_text.rstrip("\n").split("\n")
    terminator = lines[-1]
    body = lines[:-1] + ["%4d%4d%4d%8.2f%8.2f%4d" % (h, k, l, fo2, s, 1)
                         for h, k, l, fo2, s in EXTRA]
    return "\n".join(body + [terminator]) + "\n"


@pytest.mark.parametrize("hklf", ["HKLF 4", "HKLF 4 2"], ids=["plain", "scale2"])
def test_sigma_zero_and_negative_sigma_agree_with_shelxl(tmp_path, hklf):
    ins = probe.ins_text(ls_cycles=0).replace("HKLF 4", hklf)
    hkl = with_extra(probe.hkl_text(probe.ins_text(ls_cycles=10)))
    out = listing_check.run_both(ins, hkl, tmp_path, "sigma0")
    rep = fcf_check.compare(out["shelxl_fcf"], out["takanawa_fcf"], "sigma0")
    print(fcf_check.format_report(rep))
    assert rep.header == [] and rep.same_reflections, fcf_check.format_report(rep)
    assert rep.fc2_over == 0 and rep.phase_over == 0, fcf_check.format_report(rep)
    assert rep.fo2_over == 0 and rep.sigma_over == 0, fcf_check.format_report(rep)
