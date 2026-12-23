"""What the tools that run shelxl say of a run that did not go through (takanawa.dev.shelxl): the stops of shelxl and its crashes."""

import subprocess

import pytest

from takanawa.dev import shelxl

WENT_THROUGH = """ Final Structure Factor Calculation for  x
 wR2 = 0.0763, GooF = S = 1.043, Restrained GooF = 1.043 for all data
 R1 = 0.0300 for   800 Fo > 4sig(Fo) and 0.0350 for all   900 data
"""
STOPPED = """ ** DISP MUST COME BETWEEN SFAC AND UNIT **
 +  x              finished at 12:00:00   Total elapsed time:      0.01 secs  +
"""


def process(code):
    return subprocess.CompletedProcess(["shelxl"], code, "", "")


@pytest.mark.parametrize("code,crash", [(139, True), (174, True), (-11, True), (0, False), (1, False), (2, False)])
def test_a_segmentation_fault_is_recognised_by_the_exit_code_of_either_kind_of_shelxl(code, crash):
    assert shelxl.crashed(process(code)) is crash


def test_a_listing_with_the_final_statistics_is_a_run_that_went_through():
    assert shelxl.finished(WENT_THROUGH)
    shelxl.require_finished(WENT_THROUGH, "shelxl")


@pytest.mark.parametrize("text", [STOPPED, ""])
def test_a_listing_without_them_is_a_stop(text):
    assert not shelxl.finished(text)
    with pytest.raises(shelxl.ShelxlStopped) as raised:
        shelxl.require_finished(text, "shelxl on x", process(0))
    assert "shelxl on x stopped before the final statistics (exit code 0)" in str(raised.value)
    assert ("DISP MUST COME BETWEEN SFAC AND UNIT" in str(raised.value)) == bool(text)
