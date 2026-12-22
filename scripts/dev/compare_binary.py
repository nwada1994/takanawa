"""Compare a takanawa executable with the project's own run (the env version).

    PYTHONPATH=src env/bin/python scripts/dev/compare_binary.py EXE [CIF[@LINE]...] [--list FILE]
        [-t N] [--work DIR] [--reference "CMD ..."] [--exe-env NAME=VALUE ...] [--olex2-environment FOLDER]

For each CIF (a SHELXL CIF with the embedded .res and .hkl, as scripts/extract.py reads them,
and the .fab of an ABIN input when the CIF has one) the .res is made into an .ins without its
ACTA lines, and the .ins and .hkl are run once by the reference command (default: this python,
`-m takanawa.cli`, with this checkout's src) and once by EXE, each in its own folder under
DIR/<label>/{ref,exe} (the label is the name of the CIF, or `name+LINE` with `_` for the spaces).
`CIF@LINE` puts the instruction LINE (for example `TWST 2`) in the .ins before its HKLF line,
which makes a variant of the input that the deposit does not have.  The inputs are written with
LF line ends on every OS, so that the same CIF gives the same input everywhere.  The run is
checked to have got to the last cycle (exit code 0, a non-empty .fcf, the final R1 line and the
`finished` line of name.lst); a run that stopped is shown with its error line and is not counted
as the same.  The standard output, .res, .lst and .fcf are compared after the time and memory
fields are normalised (clock, date, elapsed seconds, the measured memory, and the time profile
rows) and the line ends are read as lines (CRLF and LF are the same).  The executable runs in an
environment without the conda env that built it (PATH only the system folders, no PYTHONPATH or
CONDA variables), so a DLL or module missing from the folder shows as a stop.  The exit code is 1
when any input is not the same.

`--exe-env NAME=VALUE` (more than once) adds a variable to the environment of the executable only, for a value of a user's that the
executable has to stand (MKL_THREADING_LAYER=TBB on Windows).  `--reference` may be another executable (the one of an earlier build):
a first word that is an existing file is made an absolute path, since the runs are in other folders.

`--olex2-environment FOLDER` starts the executable in the environment that Olex2 gives a program (olex2/unirun/main.cpp,
DoLaunch, and setup_cctbx in path_utils.py of its GUI): PYTHONHOME, LIBTBX_BUILD (a folder with a libtbx_env that cannot be read),
and on Linux LD_LIBRARY_PATH or on macOS DYLD_LIBRARY_PATH, set to folders of its own, and on macOS and Linux the two
BOOST_ADAPTBX variables.  FOLDER is the folder of PyInstaller that the one file
holds: the library folder has, for each shared library that FOLDER has, a library of that name with nothing in it, which a program
that takes it in place of its own stops at.  On macOS, a name that the OS has too (libc++.1.dylib, libz.1.dylib: in /usr/lib, in dyld's
shared cache) is not empty but a copy of the library of FOLDER: dyld puts a library of the name of an OS library in the place of the OS's
for the launcher itself and for everything in the cache that uses it, and one with nothing in it is a missing symbol for each of them
(0xBAD4007, and a line on the standard output for each).  Olex2 would have its own libraries there.  (A C compiler is needed on Linux and
macOS: $CC or cc.)

`--list FILE` reads more inputs from FILE, one `CIF[@LINE]` per line (paths from the repository's
root; blank lines and lines from `#` on are skipped): scripts/dev/ci_inputs.txt is the list that
.github/workflows/build.yml runs.
"""

from __future__ import annotations

import argparse
import difflib
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

from takanawa.dev import cifref

REPO = Path(__file__).resolve().parents[2]

CLOCK = re.compile(r"\b\d{2}:\d{2}:\d{2}\b")
DATE = re.compile(r"\b\d{2}-[A-Za-z]{3}-\d{4}\b")
ELAPSED = re.compile(r"Total elapsed time: +\d+\.\d+ secs +\+")
MEM_REQUIRED = re.compile(r"Memory required =\s+\d+ /\s*\d+")
MEM_DATA = re.compile(r"Maximum memory for data reduction =\s+\d+")
PROFILE_ROW = re.compile(r"^\s+\d+\.\d\d: ")
FINAL_R1 = re.compile(r"^ R1 = .*Fo > 4sig\(Fo\) and .* for all +(\d+) data\s*$")
PARAMETERS = re.compile(r"Total number of l\.s\. parameters = +(\d+)")
ERROR_LINE = re.compile(r"\*\*(?!.*Warning).*\*\*")


def normal_lines(text):
    """The lines with the time and memory fields normalised; the time profile rows are dropped."""
    out = []
    for line in text.splitlines():
        if PROFILE_ROW.match(line):
            continue
        line = CLOCK.sub("HH:MM:SS", line)
        line = DATE.sub("DD-Mon-YYYY", line)
        line = ELAPSED.sub("Total elapsed time: S secs +", line)
        line = MEM_REQUIRED.sub("Memory required = M", line)
        line = MEM_DATA.sub("Maximum memory for data reduction = M", line)
        out.append(line)
    return out


def read_text(path):
    return Path(path).read_text(encoding="latin-1") if Path(path).exists() else ""


def write_inputs(name, deposit, folder, extra_line=None):
    """name.ins (the .res without its ACTA lines, `extra_line` before HKLF), name.hkl and, for an
    ABIN input, name.fab in `folder`; all with LF line ends."""
    folder.mkdir(parents=True, exist_ok=True)
    lines = []
    for line in deposit.res_text.splitlines(keepends=True):
        if re.match(r"^\s*ACTA(\s|$)", line, re.IGNORECASE):
            continue
        if extra_line and re.match(r"^\s*HKLF(\s|$)", line, re.IGNORECASE):
            lines.append(extra_line + "\n")
            extra_line = None
        lines.append(line)
    if extra_line:
        raise ValueError("%s: no HKLF line to put %r before" % (name, extra_line))
    for suffix, text in ((".ins", "".join(lines)), (".hkl", deposit.hkl_text or ""),
                         (".fab", deposit.fab_text)):
        if text is not None:
            (folder / (name + suffix)).write_text(text, encoding="latin-1", newline="\n")


def executable_environment():
    """The environment for the executable: what a user's shell has, not what the conda env gives.

    The conda env that built the executable is active in CI (its Library/bin on PATH on Windows, its
    python and PYTHONPATH), and a DLL or a module that the folder lacks would be found there and hide
    that.  So PATH is reduced to the system folders and the variables of python and conda are dropped.
    """
    env = {key: value for key, value in os.environ.items()
           if not key.upper().startswith(("CONDA", "MAMBA", "PYTHON", "LD_LIBRARY", "DYLD_", "VIRTUAL_ENV"))}
    if sys.platform == "win32":
        root = os.environ.get("SystemRoot", r"C:\Windows")
        env["PATH"] = os.pathsep.join([os.path.join(root, "System32"), root])
    else:
        env["PATH"] = "/usr/bin:/bin"
    return env


def os_has_library(name):
    """macOS: does the OS have a library of this name that its own programs load (/usr/lib/NAME or /usr/lib/system/NAME: a file, or,
    since macOS 11, only in dyld's shared cache)?  Elsewhere False."""
    if sys.platform != "darwin":
        return False
    try:
        import ctypes
        contains = ctypes.CDLL(None)._dyld_shared_cache_contains_path
        contains.restype, contains.argtypes = ctypes.c_bool, [ctypes.c_char_p]
    except (OSError, AttributeError):
        contains = lambda path: False
    return any(os.path.exists(os.path.join(place, name)) or contains(os.path.join(place, name).encode())
               for place in ("/usr/lib", "/usr/lib/system"))


def library_plan(folder, in_the_os=os_has_library):
    """{name: a file to copy under that name, or None for a library with nothing in it}: one name for each shared library in `folder`;
    a name that `in_the_os(name)` says the OS has too gets the file of the folder (a link is followed), the others get None."""
    plan = {}
    for path in sorted(Path(folder).rglob("*")):
        if re.fullmatch(r"lib.*\.(so(\.[0-9.]+)?|dylib)", path.name) and path.name not in plan:
            plan[path.name] = path.resolve() if in_the_os(path.name) and path.resolve().is_file() else None
    return plan


def olex2_environment(folder, work):
    """The environment that Olex2 gives a program that it starts, with folders made in `work` (see the head of this file)."""
    base = Path(work).resolve() / "olex2-like"
    python = base / "Python"
    python.mkdir(parents=True)
    build = base / "cctbx" / "cctbx_build"
    build.mkdir(parents=True)
    (build / "libtbx_env").write_bytes(b"not the libtbx_env of takanawa")
    given = {"PYTHONHOME": str(python), "LIBTBX_BUILD": str(build)}
    if sys.platform == "win32":
        return given
    library = base / "lib"
    library.mkdir()
    source = base / "decoy.c"
    source.write_text("int decoy(void) { return 0; }\n")
    decoy = library / "decoy"
    subprocess.run(shlex.split(os.environ.get("CC") or "cc") + ["-dynamiclib" if sys.platform == "darwin" else "-shared", "-fPIC",
                                                             str(source), "-o", str(decoy)], check=True)
    plan = library_plan(folder)
    for name, real in plan.items():
        shutil.copy2(real or decoy, library / name)
    decoy.unlink()
    copied = sorted(name for name, real in plan.items() if real)
    print("olex2 environment: %d libraries of the names of those in %s are in %s%s" % (
        len(plan), folder, library, "; %d of them are copies, not empty, as the OS has the names (%s)" % (
            len(copied), " ".join(copied)) if copied else ""))
    return {**given, "DYLD_LIBRARY_PATH" if sys.platform == "darwin" else "LD_LIBRARY_PATH": str(library),
            "BOOST_ADAPTBX_FPE_DEFAULT": "1", "BOOST_ADAPTBX_SIGNALS_DEFAULT": "1", "OLEX2_DIR": str(base)}


def run(command, name, folder, threads, env):
    """Run one takanawa command in `folder`; returns (exit code, wall seconds)."""
    started = time.perf_counter()
    with open(folder / "stdout.txt", "w", encoding="latin-1") as out:
        result = subprocess.run(command + [name, "-t%d" % threads], cwd=folder, env=env,
                                stdout=out, stderr=subprocess.STDOUT)
    return result.returncode, time.perf_counter() - started


def check(folder, name):
    """(ok, reason): did the run get to the last cycle; `reason` names the stop otherwise."""
    lst = read_text(folder / (name + ".lst"))
    fcf = folder / (name + ".fcf")
    if not fcf.exists() or fcf.stat().st_size == 0:
        reason = "no .fcf"
    elif not any(FINAL_R1.match(line) for line in lst.splitlines()):
        reason = "no final R1 line in .lst"
    elif "finished at" not in lst:
        reason = "no finished line in .lst"
    else:
        return True, ""
    errors = [line for line in read_text(folder / "stdout.txt").splitlines() if ERROR_LINE.search(line)]
    return False, reason + (": " + errors[-1].strip() if errors else "")


def figures(folder, name):
    """(reflections, parameters) of the last R1 and the last parameter count in name.lst."""
    lst = read_text(folder / (name + ".lst")).splitlines()
    reflections = parameters = None
    for line in lst:
        m = FINAL_R1.match(line)
        if m:
            reflections = int(m.group(1))
        m = PARAMETERS.search(line)
        if m:
            parameters = int(m.group(1))
    return reflections, parameters


def compare(ref, exe, name):
    """(number of differing lines, the first differing lines) of the four files."""
    count, shown = 0, []
    for filename in (name + ".res", name + ".lst", name + ".fcf", "stdout.txt"):
        a = normal_lines(read_text(ref / filename))
        b = normal_lines(read_text(exe / filename))
        # the first two items are the file headers
        for line in list(difflib.unified_diff(a, b, filename, filename, lineterm="", n=0))[2:]:
            if line.startswith("@@"):
                continue
            count += 1
            if len(shown) < 6:
                shown.append("%s: %s" % (filename, line))
    return count, shown


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("exe", help="the takanawa executable to test")
    parser.add_argument("cif", nargs="*", help="a SHELXL CIF, or CIF@LINE: with the instruction LINE put before HKLF")
    parser.add_argument("--list", help="a file of CIF[@LINE], one per line")
    parser.add_argument("-t", "--threads", type=int, default=1)
    parser.add_argument("--work", default="out/compare", help="working folder (default: out/compare)")
    parser.add_argument("--reference", help="the reference command (default: this python -m takanawa.cli)")
    parser.add_argument("--exe-env", action="append", default=[], metavar="NAME=VALUE",
                        help="a variable for the environment of the executable only")
    parser.add_argument("--olex2-environment", metavar="FOLDER",
                        help="run the executable in the environment that Olex2 gives a program; FOLDER: the folder of PyInstaller")
    args = parser.parse_args(argv)
    inputs = list(args.cif)
    if args.list:
        for line in Path(args.list).read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                inputs.append(line)
    if not inputs:
        parser.error("no input: give CIF files or --list")

    exe = [str(Path(args.exe).resolve())]
    reference = shlex.split(args.reference) if args.reference else [sys.executable, "-m", "takanawa.cli"]
    if args.reference and Path(reference[0]).is_file():
        reference[0] = str(Path(reference[0]).resolve())
    env = dict(os.environ, PYTHONPATH=str(REPO / "src"))
    exe_env = executable_environment()
    for given in args.exe_env:
        name, equals, value = given.partition("=")
        if not equals or not name:
            parser.error("--exe-env wants NAME=VALUE, not %r" % given)
        exe_env[name] = value
    work = Path(args.work).resolve()
    if args.olex2_environment:
        exe_env.update(olex2_environment(args.olex2_environment, work))

    print("| structure | reflections | parameters | reference s | executable s | result |")
    print("|---|---|---|---|---|---|")
    not_same = 0
    for item in inputs:
        path, _, extra_line = item.partition("@")
        cif_path = Path(path)
        if not cif_path.exists():
            cif_path = REPO / path
        cif_path = cif_path.resolve()
        name = cif_path.stem
        label = name + ("+" + "_".join(extra_line.split()) if extra_line else "")
        deposits = cifref.read_deposits(cif_path)
        if len(deposits) != 1:
            print("| %s | %d data blocks with a .res: skipped |" % (label, len(deposits)))
            not_same += 1
            continue
        deposit = deposits[0]
        ref_dir, exe_dir = work / label / "ref", work / label / "exe"
        write_inputs(name, deposit, ref_dir, extra_line or None)
        write_inputs(name, deposit, exe_dir, extra_line or None)
        ref_code, ref_time = run(reference, name, ref_dir, args.threads, env)
        exe_code, exe_time = run(exe, name, exe_dir, args.threads, exe_env)
        ref_ok, ref_reason = check(ref_dir, name)
        exe_ok, exe_reason = check(exe_dir, name)
        reflections, parameters = figures(ref_dir, name)
        shown = []
        if ref_code != 0 or not ref_ok or exe_code != 0 or not exe_ok:
            parts = []
            if ref_code != 0 or not ref_ok:
                parts.append("reference stopped (exit %d): %s" % (ref_code, ref_reason or "exit code"))
            if exe_code != 0 or not exe_ok:
                parts.append("executable stopped (exit %d): %s" % (exe_code, exe_reason or "exit code"))
            result = "STOPPED " + "; ".join(parts)
            not_same += 1
        else:
            count, shown = compare(ref_dir, exe_dir, name)
            result = "same" if count == 0 else "%d differing lines" % count
            not_same += count != 0
        print("| %s | %s | %s | %.2f | %.2f | %s |" % (
            label, reflections, parameters, ref_time, exe_time, result))
        for line in shown:
            print("    " + line)
        sys.stdout.flush()
    if not_same:
        print("%d of %d inputs are not the same" % (not_same, len(inputs)))
    return 1 if not_same else 0


if __name__ == "__main__":
    sys.exit(main())
