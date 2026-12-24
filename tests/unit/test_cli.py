"""The takanawa command, against what shelxl does
(docs/findings/command-line.md)."""

import io
import re

import pytest

from takanawa import cli, job, listing
from takanawa.shelx import build

from test_build import RES
from test_job import write_hkl


def test_parse():
    assert cli.parse(["x"]) == ("x", {})
    assert cli.parse(["-t2", "x", "-b4000"]) == ("x", {"t": 2, "b": 4000})
    assert cli.parse(["x", "y"]) == ("y", {})
    assert cli.parse([]) == (None, {})
    for bad in (["x", "-z5"], ["x", "-t"], ["x", "-tt"]):
        with pytest.raises(cli.BadCommandLine):
            cli.parse(bad)


def test_gpu_is_takanawas_own_and_spelled_one_way_only(capsys):
    """`--gpu` (spec D-156) comes before or after the name and with the other flags, and twice is once; `--GPU`, `--gpu=1`, `-gpu`
    and `--gpu2` are a bad command line, as every other unknown flag."""
    assert cli.parse(["x", "--gpu"]) == ("x", {"gpu": True})
    assert cli.parse(["--gpu", "x", "-t4"]) == ("x", {"gpu": True, "t": 4})
    assert cli.parse(["-t4", "x", "--gpu", "--gpu"]) == ("x", {"gpu": True, "t": 4})
    assert cli.parse(["--gpu"]) == (None, {"gpu": True})
    for bad in (["x", "--GPU"], ["x", "--gpu=1"], ["x", "-gpu"], ["x", "--gpu2"], ["x", "--Gpu"], ["x", "--gpu="]):
        with pytest.raises(cli.BadCommandLine):
            cli.parse(bad)
        assert cli.main(bad) == 1
        assert "** Bad command line **" in capsys.readouterr().out


def test_gpu_without_a_name_is_the_usage(capsys):
    assert cli.main(["--gpu"]) == 0
    assert "[--gpu]" in capsys.readouterr().out


def test_command_line_parameters_end_with_gpu_only_when_it_was_given():
    assert listing.command_line("x", {"t": 4}, 4) == " Command line parameters: x -a50000 -b3000 -c624 -g0 -m0 -t4"
    assert listing.command_line("x", {"t": 4, "gpu": True}, 4) == " Command line parameters: x -a50000 -b3000 -c624 -g0 -m0 -t4 --gpu"


def test_bad_command_line_exits_1(capsys):
    assert cli.main(["x", "-z5"]) == 1
    assert "** Bad command line **" in capsys.readouterr().out


def run(tmp_path, name="x"):
    stream = io.StringIO()
    code = job.run(tmp_path / name, stream=stream)
    return code, stream.getvalue()


def test_missing_ins(tmp_path):
    code, out = run(tmp_path)
    assert code == 0
    assert "** CANNOT OPEN FILE x.ins **" in out
    assert (tmp_path / "x.lst").exists() and not (tmp_path / "x.res").exists()


def test_missing_hkl_leaves_an_empty_res(tmp_path):
    (tmp_path / "x.ins").write_text(RES)
    (tmp_path / "x.res").write_text("old\n")
    code, out = run(tmp_path)
    assert code == 0
    assert "** CANNOT OPEN FILE x.hkl **" in out
    assert (tmp_path / "x.res").read_text() == ""
    # shelxl writes this line to the terminal only (docs/findings/command-line.md)
    assert "CANNOT OPEN FILE x.hkl" not in (tmp_path / "x.lst").read_text()


def test_name_is_used_as_given(tmp_path):
    (tmp_path / "x.ins").write_text(RES)
    code, out = run(tmp_path, "x.ins")
    assert "** CANNOT OPEN FILE x.ins.ins **" in out
    assert (tmp_path / "x.ins.lst").exists()


def test_refines_and_writes_res_and_lst(tmp_path):
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace(
        "FVAR 1.0 0.7", "L.S. 3\nLIST 6\nFVAR 1.0 0.7")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    code, out = run(tmp_path)
    assert code == 0
    assert "does not write the .fcf" not in out
    fcf_text = (tmp_path / "x.fcf").read_text()
    assert "_shelx_refln_list_code          6" in fcf_text and "\nloop_\n" in fcf_text
    assert "\n wR2 = " in out and " for all data" in out
    res = (tmp_path / "x.res").read_text()
    assert res.startswith("TITL") and "\nEND" in res
    lst = (tmp_path / "x.lst").read_text()
    assert " R1 = " in lst and listing.WORST_HEADER in lst


def test_no_arguments_print_the_usage(capsys):
    assert cli.main([]) == 0
    assert "usage: takanawa name" in capsys.readouterr().out


def test_threads_flag(tmp_path, monkeypatch, capsys):
    import smtbx_refinement_least_squares_ext as ext
    before = ext.build_normal_equations.available_threads
    monkeypatch.chdir(tmp_path)
    try:
        assert cli.main(["x", "-t2"]) == 0
        assert ext.build_normal_equations.available_threads == 2
    finally:
        ext.build_normal_equations.available_threads = before
    assert re.search(r"Running +2 threads on +\d+ processors", capsys.readouterr().out)


def test_unexpected_errors_are_reported_as_shelxl_does(tmp_path):
    (tmp_path / "x.ins").write_text(RES.replace("SYMM -X,0.5+Y,-Z", "SYMM -X,Q,-Z"))
    write_hkl(build.build(RES), tmp_path / "x.hkl")
    code, out = run(tmp_path)
    assert code == 0
    assert " ** " in out and "Traceback" not in out
    assert (tmp_path / "x.res").read_text() == ""
    assert " ** " in (tmp_path / "x.lst").read_text()


def test_an_old_fcf_is_left_as_shelxl_leaves_it_when_the_run_stops(tmp_path):
    # shelxl does not empty the .fcf when it stops (docs/findings/unit.md)
    (tmp_path / "x.ins").write_text(RES)          # no .hkl: the run stops at once
    (tmp_path / "x.fcf").write_text("old map coefficients\n")
    run(tmp_path)
    assert (tmp_path / "x.fcf").read_text() == "old map coefficients\n"


@pytest.mark.parametrize("unit, message", [
    ("", "UNIT MISSING"),
    ("UNIT 2 4 2\n", "WRONG NUMBER OF NUMERICAL PARAMETERS"),
])
def test_unit_errors_stop_with_shelxls_messages(tmp_path, unit, message):
    text = RES.replace("UNIT 2 4 2 8\n", unit)
    (tmp_path / "x.ins").write_text(text)
    write_hkl(build.build(RES), tmp_path / "x.hkl")
    (tmp_path / "x.res").write_text("old\n")
    (tmp_path / "x.fcf").write_text("old\n")
    code, out = run(tmp_path)
    assert code == 0
    assert " ** %s **" % message in out.splitlines()
    assert (tmp_path / "x.res").read_text() == ""
    assert (tmp_path / "x.fcf").read_text() == "old\n"
    assert " ** %s **" % message in (tmp_path / "x.lst").read_text().splitlines()


def test_frag_fragments_are_copied_to_the_res(tmp_path):
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace(
        "FVAR 1.0 0.7\n", "FVAR 1.0 0.7\nFRAG 17 1 1 1 90 90 90\nC1 1 0 0 0\nC2 1 1 0 0\nFEND\n")
    write_hkl(build.build(RES), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    code, out = run(tmp_path)
    res = (tmp_path / "x.res").read_text()
    assert "FRAG 17" in res and "\nC2 1 1 0 0\n" in res, out


def test_a_name_fin_from_before_the_run_is_removed_and_the_run_completes(tmp_path):
    # shelxl removes it once the .ins is open, and runs to the end (docs/findings/stop-fin.md)
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "L.S. 2\nFVAR 1.0 0.7")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    (tmp_path / "x.fin").write_text("stopp\n")
    code, out = run(tmp_path)
    assert code == 0
    assert not (tmp_path / "x.fin").exists()
    assert "wR2 =  " in out and "before cycle   2" in out
    assert (tmp_path / "x.res").read_text().startswith("TITL")


AFIX_SET_UP_ERROR = """TITL afix
CELL 0.71073 8.0 9.0 10.0 90 100 90
ZERR 1 0.001 0.001 0.001 0 0.01 0
LATT 1
SFAC C H
UNIT 6 1
L.S. 0
C1 1 0.13 0.21 0.37 11.0 0.05
AFIX 23
H1 2 0.5 0.5 0.5 11.0 -1.2
AFIX 0
HKLF 4
END
"""
HKL_ONE = "   1   0   0  100.00   5.00   1\n   0   0   0    0.00    0.00   0\n"


def stop_with(tmp_path, ins_text, hkl_text=HKL_ONE):
    (tmp_path / "x.ins").write_text(ins_text)
    (tmp_path / "x.hkl").write_text(hkl_text)
    (tmp_path / "x.fcf").write_text("old map coefficients\n")
    return run(tmp_path)


def test_an_error_in_the_set_up_empties_the_old_fcf(tmp_path):
    # the connectivity is set up after the reading; shelxl has emptied name.fcf by then
    # (docs/findings/command-line.md)
    code, out = stop_with(tmp_path, AFIX_SET_UP_ERROR)
    assert code == 0 and " ** " in out
    assert (tmp_path / "x.fcf").read_text() == ""


def test_an_incomplete_riding_group_keeps_the_old_fcf(tmp_path):
    # AFIX 23 still open at HKLF with no atom: read, so the old .fcf stays
    text = AFIX_SET_UP_ERROR.replace("H1 2 0.5 0.5 0.5 11.0 -1.2\nAFIX 0\n", "")
    code, out = stop_with(tmp_path, text)
    assert code == 0
    assert " ** INCOMPLETE AFIX   GROUP **" in out.splitlines()
    assert (tmp_path / "x.fcf").read_text() == "old map coefficients\n"


def test_no_reflection_data_keeps_the_old_fcf(tmp_path):
    code, out = stop_with(tmp_path, AFIX_SET_UP_ERROR.replace("AFIX 23\n", "")
                          .replace("H1 2 0.5 0.5 0.5 11.0 -1.2\n", "")
                          .replace("AFIX 0\n", ""), hkl_text="   0   0   0    0.00    0.00   0\n")
    assert code == 0
    assert " ** NO REFLECTION DATA **" in out.splitlines()
    assert (tmp_path / "x.fcf").read_text() == "old map coefficients\n"


def test_a_negative_ueq_under_a_riding_u_stops_the_run_with_the_old_fcf_in_place(tmp_path):
    # shelxl finds the BAD Ueq DEPENDENCE while it reads the input, before it empties the .fcf
    # (docs/findings/npd.md)
    ins = RES.replace("O1 4 0.2 0.3 0.575 11.0 0.03", "O1 4 0.2 0.3 0.575 11.0 -0.03")
    (tmp_path / "x.ins").write_text(ins)
    write_hkl(build.build(RES), tmp_path / "x.hkl")
    (tmp_path / "x.fcf").write_text("old map coefficients\n")
    (tmp_path / "x.res").write_text("old\n")
    code, out = run(tmp_path)
    assert code == 0
    assert " ** BAD Ueq DEPENDENCE FOR H1A **" in out.splitlines()
    assert (tmp_path / "x.res").read_text() == ""
    assert (tmp_path / "x.fcf").read_text() == "old map coefficients\n"


def test_a_negative_ueq_stops_before_an_afix_group_that_does_not_fit(tmp_path):
    # shelxl finds the BAD Ueq DEPENDENCE when the input is read, before it sets the model up,
    # where a riding group with one hydrogen where two are needed stops it (and the .fcf is
    # emptied): the old .fcf stays (tests/shelxl/test_stop_read.py)
    ins = (RES.replace("O1 4 0.2 0.3 0.575 11.0 0.03", "O1 4 0.2 0.3 0.575 11.0 -0.03")
           .replace("RESI DOD 3", "AFIX 23\nH9 2 0.5 0.5 0.5 11 -1.2\nAFIX 0\nRESI DOD 3"))
    (tmp_path / "x.ins").write_text(ins)
    write_hkl(build.build(RES), tmp_path / "x.hkl")
    (tmp_path / "x.fcf").write_text("old map coefficients\n")
    code, out = run(tmp_path)
    assert code == 0
    assert " ** BAD Ueq DEPENDENCE FOR H1A **" in out.splitlines()
    assert (tmp_path / "x.fcf").read_text() == "old map coefficients\n"
    # without the negative Ueq the group stops the run in the set-up, and the .fcf is empty
    (tmp_path / "x.ins").write_text(ins.replace("-0.03", "0.03"))
    code, out = run(tmp_path)
    assert "BAD Ueq" not in out and "** " in out
    assert (tmp_path / "x.fcf").read_text() == ""
