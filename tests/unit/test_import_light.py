"""What a run of ordinary data does not load (issue #10, speed of the start).

Each module that a run needs is imported once, and the time of the imports (about 0.25 s of 1 s for a small structure) is the
largest fixed part of such a run.  The modules of inputs that are not ordinary (HKLF 5 data, an ABIN file, hydrogen atoms with a
torsion angle to find) are imported where those inputs are read, so that they cost nothing when they are not there.  A test here
fails when an import at the top of a module brings one of them back.
"""

import os
import subprocess
import sys

import takanawa
from takanawa.shelx import build

from test_build import RES
from test_job import write_hkl

# the modules that only HKLF 5 data (hklf5), an ABIN file (abin) and HFIX 137/147 without coordinates (torsion) need
LEFT_OUT = ("takanawa.hklf5", "takanawa.abin", "takanawa.torsion")

PRINT_LOADED = "print('\\n'.join(sorted(m for m in sys.modules if m.startswith('takanawa.'))))"


SOURCE = os.path.dirname(os.path.dirname(takanawa.__file__))


def python(code, cwd=None, **environment):
    """The output of `python -c code` in a process of its own that imports the takanawa of this test (not another that the environment has)."""
    env = {**os.environ, "PYTHONPATH": SOURCE, **environment}
    return subprocess.run([sys.executable, "-c", code], cwd=cwd, env=env, capture_output=True, text=True, check=True).stdout


def loaded_by(code, cwd=None):
    """The takanawa modules in sys.modules after `code` (the last lines of the output)."""
    return {line for line in python("import sys\n" + code + "\n" + PRINT_LOADED, cwd).splitlines() if line.startswith("takanawa.")}


def test_the_job_module_does_not_import_what_special_inputs_need():
    loaded = loaded_by("import takanawa.job")
    assert "takanawa.job" in loaded and "takanawa.refine" in loaded
    assert not loaded & set(LEFT_OUT), sorted(loaded & set(LEFT_OUT))


def test_a_run_of_ordinary_data_does_not_load_them_either(tmp_path):
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "L.S. 2\nLIST 6\nFVAR 1.0 0.7")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    loaded = loaded_by("from takanawa import cli\nassert cli.main(['x', '-t2']) == 0", cwd=tmp_path)
    assert "takanawa.cycle_tables" in loaded           # (the refinement was made)
    assert not loaded & set(LEFT_OUT), sorted(loaded & set(LEFT_OUT))
    assert "R1 = " in (tmp_path / "x.lst").read_text()


def test_a_run_does_not_load_numpy_random(tmp_path):
    """numpy.random takes 20 ms to import on macOS: the grid of the difference map makes its test points itself (grids.py)."""
    text = RES.replace("WGHT 0.05 1.2", "WGHT 0").replace("FVAR 1.0 0.7", "L.S. 2\nFMAP 2\nPLAN 5\nFVAR 1.0 0.7")
    write_hkl(build.build(text), tmp_path / "x.hkl")
    (tmp_path / "x.ins").write_text(text)
    code = ("import sys\nfrom takanawa import cli, grids\nassert cli.main(['x', '-t2']) == 0\n"
            "print('POINTS', grids._POINTS is not None, 'RANDOM', 'numpy.random' in sys.modules)")
    # (without the card: the test of the card at its start makes its rows with numpy.random)
    assert "POINTS True RANDOM False" in python(code, tmp_path, TAKANAWA_GPU="")


def test_the_command_line_sets_the_name_that_stops_the_stack_walk_of_libtbx(tmp_path):
    """libtbx.load_env walks the stack of every frame (7 ms) when no dispatcher name is given; the command line gives one, and
    keeps the user's own."""
    code = ("from takanawa import cli\ncli.main(['nothing'])\n"
            "import libtbx.load_env, libtbx\nprint('NAME', libtbx.env.dispatcher_name)")
    assert "NAME takanawa" in python(code, tmp_path, LIBTBX_DISPATCHER_NAME="")
    assert "NAME mine" in python(code, tmp_path, LIBTBX_DISPATCHER_NAME="mine")
