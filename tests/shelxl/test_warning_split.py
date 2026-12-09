"""SHELXL's split positions and the warning count for a synthetic tensor."""

import pytest

from takanawa.dev import shelxl
import npd_scenarios as npd
import probe

pytestmark = [pytest.mark.shelxl,
              pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed")]


@pytest.mark.parametrize("triclinic", [False, True])
def test_split_sites_and_counts_match_shelxl(tmp_path, triclinic):
    lines = probe.npd_axis_ins_text(ls_cycles=0, physical=True).splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] in ("C1", "SP1"):
            lines[i] = " ".join(words[:6]) + " 0.30000 0.05000 ="
            lines[i + 1] = " 0.02000 0 0 0"
    if triclinic:
        lines[1] = "CELL 0.71073 10 11 12 60 70 80"
        lines.remove("SYMM -X,Y,-Z")
    runs = npd.run_both("\n".join(lines) + "\n", probe.npd_axis_hkl_text(), tmp_path)
    s_stdout, s_lst, _ = runs["shelxl"]
    t_stdout, t_lst, _ = runs["takanawa"]
    s_rows = [line for line in s_lst.splitlines() if "may be split into" in line]
    t_rows = [line for line in t_lst.splitlines()
              if "may be split into" in line and "Warning:" not in line]
    assert len(s_rows) >= 2
    assert s_rows == t_rows
    assert npd.summary_line(s_stdout) == npd.summary_line(t_stdout)
    assert npd.summary_line(s_lst) == npd.summary_line(t_lst)


def test_split_and_npd_counts_together_match_shelxl(tmp_path):
    lines = probe.npd_axis_ins_text(ls_cycles=0, physical=True).splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] in ("C1", "SP1"):
            lines[i] = " ".join(words[:6]) + " 0.30000 0.05000 ="
            lines[i + 1] = " 0.02000 0 0 0"
        elif words and words[0] == "C2":
            lines[i] = " ".join(words[:6]) + " 0.03000 0.02000 ="
            lines[i + 1] = " -0.00100 0 0 0"
    runs = npd.run_both("\n".join(lines) + "\n", probe.npd_axis_hkl_text(), tmp_path)
    s_stdout, s_lst, _ = runs["shelxl"]
    t_stdout, t_lst, _ = runs["takanawa"]
    assert npd.npd_atoms(s_lst) == npd.npd_atoms(t_lst) == ["C2"]
    expected = "** Warning:     2  atoms may be split and     1  atoms NPD **"
    assert all(npd.summary_line(output) == expected
               for output in (s_stdout, s_lst, t_stdout, t_lst))
    for output in (t_stdout, t_lst):
        assert "correction advice condition not verified" in output
        assert "excessive weight parameters warning condition and values not verified" not in output


def test_split_position_order_uncertainty_names_atoms(tmp_path):
    lines = probe.npd_axis_ins_text(ls_cycles=0, physical=True).splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words and words[0] == "C1":
            lines[i] = " ".join(words[:6]) + " 0.30000 0.05000 ="
            lines[i + 1] = " 0.02000 0 0 0"
    runs = npd.run_both("\n".join(lines) + "\n", probe.npd_axis_hkl_text(), tmp_path)
    _, listing, _ = runs["takanawa"]
    warning = next(line for line in listing.splitlines() if "position order may differ" in line)
    assert "C1" in warning
    assert "may be split into" in listing


@pytest.mark.parametrize("value,expected", [(1, False), (10, True)])
@pytest.mark.parametrize("ls_cycles", [0, 1])
def test_exti_parameter_uncertainty(tmp_path, value, expected, ls_cycles):
    ins = (probe.npd_axis_ins_text(ls_cycles=ls_cycles, physical=True)
           .replace("FVAR 1.0", "FVAR 0.8")
           .replace("HKLF 4", "EXTI %s\nHKLF 4" % value))
    runs = npd.run_both(ins, probe.npd_axis_hkl_text(), tmp_path)
    s_stdout, s_lst, _ = runs["shelxl"]
    t_stdout, t_lst, _ = runs["takanawa"]
    assert ("unusual EXTI or SWAT parameter **" in s_lst) is expected
    for output in (t_stdout, t_lst):
        assert ("warning condition not verified for EXTI > 1" in output) is expected

    if expected:
        for stdout, lst, warning in ((s_stdout, s_lst, "unusual EXTI or SWAT parameter **"),
                                     (t_stdout, t_lst, "warning condition not verified for EXTI > 1")):
            assert stdout.index("Read instructions and data") < stdout.index(warning) < stdout.index("Data")
            assert lst.index("HKLF 4") < lst.index(warning) < lst.index("Covalent radii and connectivity")
