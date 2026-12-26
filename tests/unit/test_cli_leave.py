"""The end of the process (cli.leave, cli.entry): the exit code, the output and the functions of atexit are what `sys.exit` gives, without
the 44 ms that the interpreter takes to take its modules apart (issue #10, the start and the end of a small structure)."""

import os
import subprocess
import sys

import pytest

import takanawa

SOURCE = os.path.dirname(os.path.dirname(takanawa.__file__))


def run(code, **environment):
    env = {**os.environ, "PYTHONPATH": SOURCE, **environment}
    return subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=120)


@pytest.mark.parametrize("code, expected", [("0", 0), ("None", 0), ("1", 1), ("3", 3), ("255", 255)])
def test_leave_ends_with_the_exit_code_of_sys_exit(code, expected):
    done = run("from takanawa import cli; cli.leave(%s)" % code)
    assert done.returncode == expected
    assert done.stderr == ""


def test_leave_writes_out_what_is_waiting_in_a_pipe():
    done = run("import sys\nsys.stdout.write('on the screen'); sys.stderr.write('and an error')\nfrom takanawa import cli\ncli.leave(2)")
    assert (done.returncode, done.stdout, done.stderr) == (2, "on the screen", "and an error")


def test_leave_writes_out_the_buffer_of_the_c_library():
    done = run("import ctypes, sys\nlibc = ctypes.CDLL(None)\nlibc.printf(b'from C\\n')\nfrom takanawa import cli\ncli.leave(0)")
    if sys.platform == "win32":
        pytest.skip("the C library of Windows is not the one that CDLL(None) would be")
    assert (done.returncode, done.stdout) == (0, "from C\n")


def test_leave_calls_the_functions_of_atexit_in_their_order():
    done = run("import atexit\natexit.register(print, 'first registered')\natexit.register(print, 'second registered')\n"
               "from takanawa import cli\ncli.leave(0)")
    assert done.stdout == "second registered\nfirst registered\n"


def test_leave_leaves_a_message_to_sys_exit():
    done = run("from takanawa import cli; cli.leave('stopped for a reason')")
    assert done.returncode == 1 and done.stderr.strip() == "stopped for a reason"


def test_leave_leaves_a_thread_that_is_still_going_to_the_interpreter():
    """(sys.exit waits for the threads that are not daemons: what they have to do is done)"""
    done = run("import threading, time\nthreading.Thread(target=lambda: (time.sleep(0.3), print('the thread is done'))).start()\n"
               "from takanawa import cli\ncli.leave(4)")
    assert done.returncode == 4 and done.stdout == "the thread is done\n"


def test_the_usage_and_a_missing_file_end_through_entry_with_the_same_codes(tmp_path):
    for argv, code, text in (([], 0, "usage: takanawa name"), (["x", "-z5"], 1, "Bad command line"), (["nothing"], 0, "CANNOT OPEN FILE")):
        done = subprocess.run([sys.executable, "-m", "takanawa", *argv], cwd=tmp_path, capture_output=True, text=True,
                              env={**os.environ, "PYTHONPATH": SOURCE})
        assert done.returncode == code, (argv, done.stderr)
        assert text in done.stdout


def test_entry_holds_the_collector_back_for_the_imports_only(tmp_path):
    """After the imports of a run the collector is on again, with what was made till then out of its reach."""
    code = ("import gc, sys\nfrom takanawa import cli, job\n"
            "seen = []\nreal = job.run\n"
            "def run(*a, **k):\n    seen.append((gc.isenabled(), gc.get_freeze_count() > 10000))\n    return real(*a, **k)\n"
            "job.run = run\n"
            "import atexit\natexit.register(lambda: print('seen', seen))\n"
            "cli.entry.__globals__['sys'].argv[:] = ['takanawa', 'nothing']\ncli.entry()")
    done = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True, env={**os.environ, "PYTHONPATH": SOURCE})
    assert done.returncode == 0, done.stderr
    assert "seen [(True, True)]" in done.stdout
