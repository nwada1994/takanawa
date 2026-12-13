"""Command line, as shelxl's:

    takanawa name [-a<n>] [-b<n>] [-c<n>] [-g<n>] [-m<n>] [-t<n>]

reads name.ins and name.hkl and writes name.res and name.lst.  The flags are
shelxl's and may come before or after the name; -t sets the number of
threads, the others are accepted and ignored.  An unknown flag is a bad
command line (exit code 1, as shelxl); a second name replaces the first.
"""

from __future__ import annotations

import os
import re
import sys

from . import __version__

FLAG = re.compile(r"^-([abcgmt])(\d+)$")

USAGE = """\
 takanawa %s - SHELXL-compatible refinement on cctbx/smtbx

 usage: takanawa name [-a<n>] [-b<n>] [-c<n>] [-g<n>] [-m<n>] [-t<n>]

 Reads name.ins and name.hkl and writes name.res and name.lst, as shelxl.
 -t sets the number of threads; -a, -b, -c, -g and -m are shelxl's flags,
 accepted and ignored.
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
    """(name or None, {flag letter: value})."""
    name, flags = None, {}
    for arg in argv:
        if arg.startswith("-"):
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


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    # characters from the .ins that the terminal's encoding cannot show
    # (e.g. Windows code pages) must not stop the run
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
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
    from . import job
    return job.run(name, threads=threads, flags=flags)


if __name__ == "__main__":
    sys.exit(main())
