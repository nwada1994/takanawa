"""name.fin against shelxl (spec §3, I-15; docs/findings/stop-fin.md): a file of that name
that is there when the .ins is opened is removed and does not stop the run; one made
during the run stops it after the cycle in progress, and is removed.  The cycle at which
a file made during the run is seen depends on timing, so only the number of cycles that
shelxl completed is read from its output.  Runs shelxl only where it is installed.
"""

import os
import re
import subprocess
import time

import pytest

from takanawa.dev import shelxl

import probe

pytestmark = [
    pytest.mark.shelxl,
    pytest.mark.skipif(shelxl.find() is None, reason="shelxl not installed"),
]

CYCLE = re.compile(r"before cycle\s*(\d+) for\s+\d+ data and\s+(\d+) /")


def completed_cycles(text):
    """The number of least-squares cycles in shelxl's output: the cycle lines with
    parameters refined (the last line of a run is the final calculation, with none).
    Cycles from 10000 on are written as '****' by shelxl and are not counted."""
    return max((int(m.group(1)) for m in CYCLE.finditer(text) if int(m.group(2)) > 0),
               default=0)


def write_inputs(directory, ls_cycles):
    text = probe.ins_text(ls_cycles=ls_cycles)
    (directory / "x.ins").write_text(text, encoding="latin-1")
    (directory / "x.hkl").write_text(probe.hkl_text(text), encoding="latin-1")


def test_a_name_fin_from_before_the_run_is_removed_and_does_not_stop_it(tmp_path):
    write_inputs(tmp_path, ls_cycles=3)
    (tmp_path / "x.fin").write_text("stopp\n", encoding="latin-1")
    proc = shelxl.run(tmp_path, "x", flags=("-t1",), mem="2g")
    assert completed_cycles(proc.stdout) == 3, proc.stdout
    assert not (tmp_path / "x.fin").exists()


def test_a_name_fin_made_during_the_run_stops_it_and_is_removed(tmp_path):
    write_inputs(tmp_path, ls_cycles=20000)     # far more cycles than the run will take
    env = dict(os.environ, SHELXL_MEM="2g")
    with shelxl._lock():                        # the run holds one of the shelxl locks
        proc = subprocess.Popen([shelxl.find(), "x", "-t1"], cwd=str(tmp_path), env=env,
                                stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True)
        # name.lst is written as the run goes: wait until some cycles are in it
        deadline = time.time() + 120
        while time.time() < deadline:
            lst = (tmp_path / "x.lst").read_text(encoding="latin-1") \
                if (tmp_path / "x.lst").exists() else ""
            if completed_cycles(lst) >= 50:
                break
            time.sleep(0.05)
        (tmp_path / "x.fin").write_text("", encoding="latin-1")   # the contents do not matter
        out, _ = proc.communicate(timeout=300)
    assert proc.returncode == 0
    stopped_after = completed_cycles(out)
    assert 50 <= stopped_after < 10000, out[-2000:]
    assert not (tmp_path / "x.fin").exists()
    assert (tmp_path / "x.res").read_text(encoding="latin-1") != ""
