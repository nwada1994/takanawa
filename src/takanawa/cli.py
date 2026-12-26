"""Command line, as shelxl's:

    takanawa name [-a<n>] [-b<n>] [-c<n>] [-g<n>] [-m<n>] [-t<n>] [--gpu]
    takanawa --setup-olex2 [folder]
    takanawa --remove-olex2 [folder]

reads name.ins and name.hkl and writes name.res and name.lst.  The flags are
shelxl's and may come before or after the name; -t sets the number of
threads, the others are accepted and ignored.  An unknown flag is a bad
command line (exit code 1, as shelxl); a second name replaces the first.

--gpu is takanawa's own (spec D-156): the product of the normal equations is made
on an NVIDIA GPU where there is one that can be used, and on the CPU otherwise.
It is spelled so only (not --GPU, not --gpu=1); written twice it is the same as
once.  It comes before or after the name as the flags do.

--setup-olex2 and --remove-olex2 (Windows, macOS, Linux; olex2.py) stand alone
and give the usage with the exit code 1 when anything else comes with them but
the folder of an Olex2.
"""

from __future__ import annotations

import atexit
import gc
import os
import re
import sys
import threading

from . import __version__

FLAG = re.compile(r"^-([abcgmt])(\d+)$")

USAGE = """\
 takanawa %s - SHELXL-compatible refinement on cctbx/smtbx

 usage: takanawa name [-a<n>] [-b<n>] [-c<n>] [-g<n>] [-m<n>] [-t<n>] [--gpu]
        takanawa --setup-olex2 [folder of Olex2]
        takanawa --remove-olex2 [folder of Olex2]

 Reads name.ins and name.hkl and writes name.res and name.lst, as shelxl.
 -t sets the number of threads; -a, -b, -c, -g and -m are shelxl's flags,
 accepted and ignored.
 --gpu makes the product of the normal equations on an NVIDIA GPU (a card of
 the GTX 10 generation or newer and its driver; not on a Mac). A structure that
 is too small for it, and a computer without such a card, are left to the CPU,
 with a line in name.lst.
 --setup-olex2 adds takanawa to the refinement programs of the Olex2 that it
 finds, or of the one in the folder given (put takanawa on the PATH, as
 shelxl); --remove-olex2 takes it out again.
""" % __version__


class BadCommandLine(ValueError):
    pass


def _beside_the_executable():
    """The line of the usage text that says where README.txt and the license texts of an executable are: the one file
    that is handed out holds them inside (packaging/onefile)."""
    if not getattr(sys, "frozen", False):
        return ""
    return "\n README.txt and the licenses of the parts are in\n %s\n" % os.path.dirname(sys._MEIPASS)


def parse(argv):
    """(name or None, {flag letter: value}); `--gpu` is `flags["gpu"] = True`."""
    name, flags = None, {}
    for arg in argv:
        if arg == "--gpu":
            flags["gpu"] = True
        elif arg.startswith("-"):
            m = FLAG.match(arg)
            if m is None:
                raise BadCommandLine(arg)
            flags[m.group(1)] = int(m.group(2))
        else:
            name = arg
    return name, flags


def _know_the_memory():
    """libtbx asks `system_profiler` for the size of the memory when cctbx is imported on a Mac, which takes 0.15 s of
    every run; the answer is a system call away."""
    if sys.platform == "darwin":
        import libtbx.introspection
        total = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
        libtbx.introspection.get_mac_os_x_memory_total = lambda: total


def _skip_the_stack_walk_of_libtbx():
    """libtbx.load_env, which cctbx imports, names the command it is run from by walking the whole stack with `inspect.stack()`
    (source lines of every frame read) when LIBTBX_DISPATCHER_NAME is not set: 7 ms of every run, for a name that nothing of
    takanawa reads.  Set (and kept where the user has it set), the walk is not made."""
    if not os.environ.get("LIBTBX_DISPATCHER_NAME"):
        os.environ["LIBTBX_DISPATCHER_NAME"] = "takanawa"


OLEX2_COMMANDS = {"--setup-olex2": "setup", "--remove-olex2": "remove"}


def _olex2(argv):
    """The exit code of `--setup-olex2 [folder]` or `--remove-olex2 [folder]` when `argv` has one of them, else None.  Anything
    else with it but the folder is a bad command line: the usage, and the exit code 1.  (`--elevated folder...` after it is the
    command started again as an administrator on Windows, olex2.elevated_command; not for people to type.)"""
    commands = [arg for arg in argv if arg in OLEX2_COMMANDS]
    if not commands:
        return None
    action = OLEX2_COMMANDS[commands[0]]
    rest = [arg for arg in argv if arg != commands[0]]
    from . import olex2
    if argv[0] == commands[0] and len(commands) == 1:
        if rest[:1] == ["--elevated"] and len(rest) >= 2:
            return olex2.elevated_command(action, rest[1:])
        if len(rest) <= 1 and not any(arg.startswith("-") for arg in rest):
            return olex2.command(action, rest[0] if rest else None)
    print(USAGE + _beside_the_executable())
    return 1


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    # characters from the .ins that the terminal's encoding cannot show
    # (e.g. Windows code pages) must not stop the run
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    code = _olex2(argv)
    if code is not None:
        return code
    try:
        name, flags = parse(argv)
    except BadCommandLine:
        print(" ** Bad command line **")
        return 1
    if name is None:
        print(USAGE + _beside_the_executable())
        return 0
    threads = flags.get("t")
    if threads:
        # before numpy and cctbx are loaded
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[var] = str(threads)
    _know_the_memory()
    _skip_the_stack_walk_of_libtbx()
    opening = None
    if _started_by_entry:
        from . import prefetch
        opening = prefetch.start()
    if opening is not None:
        import numpy            # noqa: F401 - the part of the imports that has nothing of Boost.Python goes on beside the thread
        opening.join()          # (before the first module of cctbx is imported: prefetch.py)
    from . import job
    _after_the_imports()
    return job.run(name, threads=threads, flags=flags)


_started_by_entry = False


def _after_the_imports():
    """The imports of a run make about 46000 objects that live to its end, and `entry` held the collector back while they were made
    (a collection of them finds no garbage: 9 ms).  They are put out of its reach (`gc.freeze`), which also keeps its one collection of
    the oldest objects, in the middle of a run, to what the run makes (10 ms to 2 ms), and the pages of the workers that are forked
    (fork_blocks) shared.  A process that is not started by `entry` (the tests, which call `main` and go on) is left as it is."""
    if _started_by_entry:
        gc.freeze()
        gc.enable()


def _flush_the_c_streams():
    """What a C or C++ part of a library wrote with printf or std::cout and keeps in the buffer of the C library, which `os._exit` does
    not write out (the interpreter's own exit does)."""
    try:
        import ctypes
        if sys.platform == "win32":
            ctypes.CDLL("ucrtbase")._flushall()
        else:
            ctypes.CDLL(None).fflush(None)
    except Exception:       # noqa: BLE001 - nothing to flush, or nothing to flush it with
        pass


def leave(code):
    """End the process with `code` as `sys.exit(code)` does, without the interpreter taking its modules apart (44 ms of a run, for a
    structure of a few hundred parameters; 5% of its time): the output is flushed, the functions of `atexit` are called, and the
    process ends.  What `sys.exit` would do for a `code` that is not a number (a message), and where a thread that the run did not end
    is still going or a stream cannot be flushed, `sys.exit` does (the functions of `atexit` have been called then, and are not called again)."""
    if code is None:
        code = 0
    if not isinstance(code, int) or any(t.is_alive() and not t.daemon and t is not threading.main_thread() for t in threading.enumerate()):
        sys.exit(code)
    atexit._run_exitfuncs()
    try:
        for stream in (sys.stdout, sys.stderr):
            if stream is not None:
                stream.flush()
    except Exception:       # noqa: BLE001 - the interpreter reports it as it does
        sys.exit(code)
    _flush_the_c_streams()
    os._exit(code)


def entry():
    """The start of the program as the user runs it: the executable (packaging/entry.py), `python -m takanawa` and the `takanawa` of an
    environment (pyproject.toml).  The collector is held back while the modules are imported (`_after_the_imports`), and the process
    ends with `leave`."""
    global _started_by_entry
    _started_by_entry = True
    gc.disable()
    leave(main())


if __name__ == "__main__":
    entry()
