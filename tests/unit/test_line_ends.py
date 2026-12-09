"""The line ends of the files takanawa writes (step L-6r, review 5; spec section 3: the line ends are written as shelxl
writes them, and SHELXL for Windows was not available to check them).  The .lst, the .res and the .fcf are written in
text mode, so a file has the line ends of the operating system, all of them the same: LF on Linux and macOS, CRLF on
Windows.  The tests do not depend on shelxl or on the CCDC data and pass on both."""

import io
import os

import pytest

import probe
from takanawa import job

NEWLINE = os.linesep.encode()


def run(tmp_path):
    base = probe.ins_text(ls_cycles=1)
    (tmp_path / "t.ins").write_text(base)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    old = os.getcwd()
    os.chdir(tmp_path)
    try:
        assert job.run("t", threads=1, stream=io.StringIO(), flags={"t": 1}) == 0
    finally:
        os.chdir(old)


@pytest.mark.parametrize("suffix", [".lst", ".res", ".fcf"])
def test_a_file_has_the_line_ends_of_the_operating_system_and_no_other(tmp_path, suffix):
    run(tmp_path)
    data = (tmp_path / ("t" + suffix)).read_bytes()
    assert data.count(b"\n") > 20
    # taking the line ends of the system out leaves no line feed and no carriage return
    rest = data.replace(NEWLINE, b"")
    assert b"\n" not in rest and b"\r" not in rest


def test_the_text_of_the_fcf_has_lf_line_ends(tmp_path):
    # the text that job.py writes in text mode: LF in the string, the line ends of the system in the file
    base = probe.ins_text(ls_cycles=1)
    (tmp_path / "t.ins").write_text(base)
    (tmp_path / "t.hkl").write_text(probe.hkl_text(base))
    result = job.refine_files(tmp_path / "t.ins", tmp_path / "t.hkl", tmp_path / "t.res", strict=True)
    text = job._fcf_text(result, "t")
    assert "\n" in text and "\r" not in text
