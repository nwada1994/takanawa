"""The thread that opens the extension modules of cctbx while the main thread imports (src/takanawa/prefetch.py, issue #10)."""

import importlib.machinery
import os
import subprocess
import sys

import pytest

import takanawa
from takanawa import prefetch

SOURCE = os.path.dirname(os.path.dirname(takanawa.__file__))


def python(code, cwd=None):
    env = {**os.environ, "PYTHONPATH": SOURCE}
    return subprocess.run([sys.executable, "-c", code], cwd=cwd, env=env, capture_output=True, text=True, timeout=300)


def test_every_module_of_the_list_is_found_where_the_import_finds_it():
    """A module that the environment does not have any more would be a name that is opened for nothing."""
    missing = [name for name in prefetch.MODULES if importlib.machinery.PathFinder.find_spec(name) is None]
    assert not missing, missing


def test_the_list_is_what_import_takanawa_job_loads():
    """The modules that end in _ext and that `import takanawa.job` brings, no more (a module that no run needs would be opened for
    nothing) and no fewer (one that is missing from the list is opened by the main thread, as before)."""
    done = python("import sys, takanawa.job\n"
                  "print('\\n'.join(sorted(n for n, m in sys.modules.items() if n.endswith('_ext') and str(getattr(m, '__file__', '')).endswith(('.so', '.pyd')))))")
    assert done.returncode == 0, done.stderr
    loaded = set(done.stdout.split())
    assert set(prefetch.MODULES) == loaded, (sorted(set(prefetch.MODULES) - loaded), sorted(loaded - set(prefetch.MODULES)))


@pytest.mark.skipif(sys.platform != "darwin", reason="the thread is made on macOS only")
def test_the_thread_ends_and_a_run_that_started_it_is_the_same(tmp_path):
    code = ("import threading\nfrom takanawa import cli, prefetch\n"
            "thread = prefetch.start()\nthread.join()\nprint('alive', thread.is_alive(), 'threads', threading.active_count())\n"
            "assert cli.main(['nothing']) == 0")
    done = python(code, tmp_path)
    assert done.returncode == 0, done.stderr
    assert "alive False threads 1" in done.stdout and "CANNOT OPEN FILE nothing.ins" in done.stdout


@pytest.mark.parametrize("platform", ["win32", "linux"])
def test_only_macos_has_a_thread(monkeypatch, platform):
    monkeypatch.setattr(sys, "platform", platform)
    assert prefetch.start() is None


def test_the_entry_starts_the_thread_and_waits_for_it_before_the_run(tmp_path):
    """`entry` (the program as it is started) opens the modules ahead; `main` (the tests) does not.  The thread has ended when the run starts."""
    code = ("import threading, sys\nfrom takanawa import cli, job, prefetch\n"
            "seen, started, real_start = [], [], prefetch.start\n"
            "prefetch.start = lambda: (started.append(1), real_start())[1]\n"
            "real = job.run\n"
            "def run(*a, **k):\n    seen.append([t.name for t in threading.enumerate()])\n    return real(*a, **k)\n"
            "job.run = run\n"
            "import atexit\natexit.register(lambda: print('seen', seen, 'started', started))\n"
            "sys.argv[:] = ['takanawa', 'nothing']\ncli.entry()")
    done = python(code, tmp_path)
    assert done.returncode == 0, done.stderr
    assert "seen [['MainThread']] started [1]" in done.stdout


@pytest.mark.skipif(sys.platform != "darwin", reason="the thread is made on macOS only")
def test_the_thread_has_ended_when_the_first_module_of_cctbx_is_imported(tmp_path):
    """Opening a module and starting another both write in the registry of Boost.Python, which has no lock.  The thread is made slow here,
    so that a main thread that did not wait for it would be seen."""
    code = ("import sys, threading, time\nfrom takanawa import cli, prefetch\n"
            "real = prefetch._open_all\n"
            "def slow():\n    time.sleep(1.0)\n    real()\n"
            "prefetch._open_all = slow\n"
            "seen = []\n"
            "class Watch:\n"
            "    def find_spec(self, name, path=None, target=None):\n"
            "        if name.endswith('_ext') or name.split('.')[0] in ('boost_adaptbx', 'cctbx', 'scitbx', 'smtbx', 'iotbx') or name == 'takanawa.job':\n"
            "            seen.append(any(t.name == 'takanawa-prefetch' for t in threading.enumerate()))\n"
            "sys.meta_path.insert(0, Watch())\n"
            "import atexit\natexit.register(lambda: print('looked', len(seen) > 40, 'beside the thread', sum(seen)))\n"
            "sys.argv[:] = ['takanawa', 'nothing']\ncli.entry()")
    done = python(code, tmp_path)
    assert done.returncode == 0, done.stderr
    assert "looked True beside the thread 0" in done.stdout
