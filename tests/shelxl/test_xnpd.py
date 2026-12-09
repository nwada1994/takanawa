"""SHELXL XNPD bounds in shift-suppressed synthetic structures."""
import pytest
from takanawa.dev import shelxl
import npd_scenarios as npd
import probe

pytestmark = [pytest.mark.shelxl, pytest.mark.skipif(shelxl.find() is None, reason='shelxl not installed')]

@pytest.mark.parametrize('command,floor', [('XNPD', .001), ('XNPD .002', .002)])
def test_xnpd_boundary_matches_shelxl(command, floor, tmp_path):
    ins = probe.npd_axis_ins_text().replace('FVAR 1.0', 'FVAR 1.0\n' + command)
    out = npd.run_both(ins, probe.npd_axis_hkl_text(), tmp_path)
    for stdout, lst, res in out.values():
        assert not npd.errors(stdout)
        assert npd.res_u(res)[('GP2', 0)] == pytest.approx([floor] * 3 + [0.] * 3, abs=1e-5)
        assert npd.res_u(res)[('SP1', 0)][4] == 1.
        assert command in res
    s, t = (out[x] for x in ('shelxl', 'takanawa'))
    assert npd.npd_atoms(s[1]) == npd.npd_atoms(t[1])
    assert npd.summary_line(s[0]) == npd.summary_line(t[0])
    for key, value in npd.res_u(s[2]).items():
        assert npd.res_u(t[2])[key] == pytest.approx(value, abs=1.1e-5)
    for key, (values, flag) in npd.principal_table(s[1]).items():
        actual, actual_flag = npd.principal_table(t[1])[key]
        assert actual_flag == flag
        assert actual == pytest.approx(values, abs=1.1e-4)
