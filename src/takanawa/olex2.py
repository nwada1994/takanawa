"""takanawa in Olex2 (Windows, macOS, Linux): `takanawa --setup-olex2 [folder]` and `takanawa --remove-olex2 [folder]`
(docs/findings/olex2.md).

Olex2 knows its refinement programs from a list in its Python code, and takes a program only by the name of its file (shelxl,
xl, xh ...).  The one file of an Olex2 that its updates leave alone is `etc/scripts/customScripts.py`, which Olex2 imports when
it starts.  `--setup-olex2` therefore

- writes a script, `takanawa_olex2.py`, to a folder of the user's own (`addon_directory`), and
- adds to `customScripts.py` of each Olex2 a part between two marks (`BLOCK_LINES`) that imports the script when it is there,
  inside `try ... except Exception`.  The part is the same text on the three systems and holds no path.

The script gives Olex2 a refinement program `takanawa` (and the choice in the settings of a structure).  takanawa is expected on
the PATH, as shelxl is: the program has the names `takanawa.exe` and `takanawa`, and, for an Olex2 that was not started from a
shell (a double click on macOS), the full path of the file that ran the command as a fallback.  `--remove-olex2` takes the part
and the script out again.  The part is added at the end of the file as bytes (what was there stays as it was, with its line ends
and characters), a copy of the old file is left beside it, and what is written is read back as Python 3.8 (the Python of Olex2
1.5) before it counts.

The command touches the part only where its two marks stand one each, in that order, with what it wrote between them (else it
says which line is wrong and writes nothing); does not change a signed macOS application (that breaks the signature); and starts
itself again with the rights of an administrator only on Windows (UAC).  Elsewhere it gives the line to run with `sudo`, and what
runs under sudo writes `customScripts.py` and nothing else (the script is the user's, not root's).

Nothing here imports the calculation (cctbx and the rest): the command works in a fraction of a second.
"""

from __future__ import annotations

import ast
import collections
import glob
import os
import re
import shlex
import stat
import subprocess
import sys
import time

ADDON_NAME = "takanawa_olex2.py"
LOG_NAME = "takanawa_olex2.log"
BEGIN = "# >>> takanawa (takanawa --setup-olex2) >>>"
END = "# <<< takanawa (takanawa --setup-olex2) <<<"
CUSTOM_SCRIPTS = os.path.join("etc", "scripts", "customScripts.py")
OLEX2_PYTHON = (3, 8)
BACKUP_SUFFIX = ".takanawa-backup"
NEW_SUFFIX = ".takanawa-new"
RESTORE_SUFFIX = ".takanawa-restore"

WINDOWS, MACOS, LINUX = "windows", "macos", "linux"

# what the end of the command says (the restart and the CIF)
FINISH = ("Restart Olex2 to see takanawa among its refinement programs.  takanawa writes no CIF: make the CIF with "
          "shelxl (an ACTA in the .ins gives a warning, and the refinement goes on).")
REMOVED = ("Restart Olex2.  A structure that was saved with takanawa as its refinement program cannot read its settings "
           "(.phil) in an Olex2 without it: run `%s --setup-olex2` again, or choose another program for it.")


def system_of(platform=None):
    """The system as the command knows it: WINDOWS, MACOS or LINUX (what is not the first two), from `sys.platform`."""
    platform = sys.platform if platform is None else platform
    if platform.startswith("win"):
        return WINDOWS
    return MACOS if platform == "darwin" else LINUX


def exe_name(system):
    """The name of the file of takanawa that Olex2 looks for first."""
    return "takanawa.exe" if system == WINDOWS else "takanawa"


# ---- the script that Olex2 imports

# ASCII only, the syntax of Python 3.8, and no exception leaves it (customScripts.py catches only what is its own).
# EXE_LITERAL is replaced by the full path of the file of takanawa that ran the command as a Python string, or by None.
# What Olex2 does with a Program after it is made was read in the sources of 1.5-ac6, 1.5-ac7 and the trunk (docs/findings/olex2.md, 3.2).
ADDON = r'''# takanawa_olex2.py -- written by `takanawa --setup-olex2`, written again by each run of it, taken away by
# `takanawa --remove-olex2`.  It gives Olex2 the refinement program "takanawa" (docs/findings/olex2.md in the takanawa
# repository).  Anything that goes wrong is written to takanawa_olex2.log in this folder; Olex2 starts as it did.
import copy
import inspect
import os
import sys
import traceback

EXE = EXE_LITERAL        # the file that ran `takanawa --setup-olex2` (a fallback), or None
NAME = "takanawa"
NAMES = ["takanawa.exe", "takanawa"]     # looked for in the PATH, as Olex2 looks for shelxl.exe and shelxl
PHIL_ENTRY = "XLMP"      # a refinement program of Olex2 whose settings nothing else uses
# what Program(...) of Olex2 asks for: 1.5 has author, reference, brief_reference; the trunk has author and references (the
# papers' keys, of which it makes the texts).  An argument without a default that is not here is told in the log.
GIVEN = {"author": "takanawa", "reference": "takanawa, SHELXL-compatible refinement", "brief_reference": "takanawa",
         "references": ()}


def log(text):
    try:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "takanawa_olex2.log")
        if os.path.exists(path) and os.path.getsize(path) > 20000:
            os.remove(path)
        with open(path, "a", encoding="utf-8") as f:
            f.write(text.rstrip() + "\n")
    except Exception:
        pass
    try:
        print("takanawa_olex2: " + text.splitlines()[0])
    except Exception:
        pass


def new_program(Program, names):
    arguments = dict(name=NAME, program_type="refinement", execs=names, phil_entry_name=PHIL_ENTRY)
    unknown = []
    for key, parameter in inspect.signature(Program).parameters.items():
        if key in GIVEN:
            arguments[key] = GIVEN[key]
        elif key not in arguments and parameter.default is parameter.empty:
            unknown.append(key)
    if unknown:
        raise RuntimeError("Program of this Olex2 asks for %s, which takanawa does not know" % ", ".join(unknown))
    return Program(**arguments)


def add_choice():
    """`takanawa` among the choices of snum.refinement.program of the settings (params.phil).  Without it a structure that was
    saved with takanawa as its program cannot read its settings, whether the program is found or not."""
    import olx
    import libtbx.phil
    for definition in olx.phil_handler.master_phil.get_without_substitution("snum.refinement.program"):
        if NAME not in [str(word.value).lstrip("*") for word in definition.words]:
            definition.words.append(libtbx.phil.tokenizer.word(value=NAME))


def on_the_path(path):
    """The first file of takanawa in the folders of `path` (a PATH), or None."""
    for folder in path.split(os.pathsep):
        for name in NAMES:
            if folder and os.path.isfile(os.path.join(folder, name)):
                return os.path.join(folder, name)
    return None


def install():
    try:
        add_choice()
    except Exception as e:
        log("could not add the choice takanawa to the settings: %s\n%s" % (e, traceback.format_exc()))
    import ExternalPrgParameters
    refinement = ExternalPrgParameters.get_program_dictionaries()[1]       # (solution programs, refinement programs)
    fallback = EXE if EXE and os.path.isfile(EXE) else None
    if EXE and not fallback:
        log("takanawa is not at %s (moved?): run takanawa --setup-olex2 again" % EXE)
    if NAME not in refinement:
        program = new_program(ExternalPrgParameters.Program, NAMES + ([fallback] if fallback else []))
        for method in refinement.programs["ShelXL"].methods.values():
            program.addMethod(copy.copy(method))                   # a copy: addMethod gives the method its order
        refinement.addProgram(program)
    # Olex2 starts a program by its file name alone, from the PATH of its own process: the folder of the fallback goes to the
    # end of it when no takanawa is found there (an Olex2 started without the PATH of a shell)
    path = os.environ.get("PATH", "")
    if fallback and on_the_path(path) is None:
        folder = os.path.dirname(fallback)
        os.environ["PATH"] = path + os.pathsep + folder if path else folder
    olexex = sys.modules.get("olexex")           # (not imported here: the trunk imports it later on purpose)
    if olexex is not None:
        olexex.available_refinement_programs = None             # the list of the programs that were found is made again
    log("added takanawa (%s)" % (fallback or "from the PATH"))


try:
    install()
except Exception as e:
    log("could not add takanawa: %s\n%s" % (e, traceback.format_exc()))
'''

# The text between the marks of the part of customScripts.py: the same on the three systems, with no path in it.  It decides when
# it runs where the script is (Windows %LOCALAPPDATA%, macOS ~/Library/Application Support, Linux $XDG_DATA_HOME or
# ~/.local/share; takanawa/olex2 in each; `addon_directory` is the same rule).
#
# The part stays in the customScripts.py of the users as it was written, so to change the text: ADD the new form at the end of
# BODIES and KEEP the old ones.  find_block takes each form of BODIES for takanawa's own; without the old one an Olex2 that was
# set up with it would be told "not as takanawa wrote it" and its part could not be taken out.  (--setup-olex2 puts the last
# form in place of an older one.)  tests/unit/test_olex2.py has the form of 0.4.0 as it was.
BODIES = (
    (
        "# Added by `takanawa --setup-olex2`; `takanawa --remove-olex2` takes it out again.",
        "try:",
        "    import os as _tk_os, sys as _tk_sys",
        "    if _tk_sys.platform.startswith(\"win\"):",
        "        _tk_dir = _tk_os.environ.get(\"LOCALAPPDATA\", \"\")",
        "    elif _tk_sys.platform == \"darwin\":",
        "        _tk_dir = _tk_os.path.expanduser(\"~/Library/Application Support\")",
        "    else:",
        "        _tk_dir = _tk_os.environ.get(\"XDG_DATA_HOME\", \"\")",
        "        if not _tk_os.path.isabs(_tk_dir):",
        "            _tk_dir = _tk_os.path.expanduser(\"~/.local/share\")",
        "    if _tk_os.path.isabs(_tk_dir):",
        "        _tk_dir = _tk_os.path.join(_tk_dir, \"takanawa\", \"olex2\")",
        "        if _tk_os.path.isfile(_tk_os.path.join(_tk_dir, \"takanawa_olex2.py\")):",
        "            _tk_sys.path.append(_tk_dir)",
        "            import takanawa_olex2",
        "except Exception:",
        "    pass",
    ),
)
BLOCK_LINES = (BEGIN, *BODIES[-1], END)


def addon_text(exe):
    """The script as text; `exe` is the full path of the fallback or None."""
    return ADDON.replace("EXE_LITERAL", ascii(exe) if exe else "None")


def block_text(eol, flags=""):
    """The part of customScripts.py as text with `eol` as its line ends; `flags` is what was done to the file to put it in
    ((eol added), (file created)), so that taking it out gives the file back to the byte."""
    lines = list(BLOCK_LINES)
    lines[0] = BEGIN + flags
    return eol.join(lines) + eol


# ---- customScripts.py

class Olex2Error(Exception):
    """Something the command tells the user and goes on (or stops) with."""


class NeedsAdministrator(Olex2Error):
    """The file or its folder cannot be written with the rights of the user (a PermissionError)."""


class MarkError(Olex2Error):
    """The marks of takanawa's part are not as takanawa wrote them: nothing is changed."""


# a line with something of a mark of takanawa in it (the beginning of the line is not needed: `x = 1  # >>> takanawa (...`)
TRACE = re.compile(rb"([<>]{3}) takanawa \(takanawa")
BEGIN_LINE = re.compile(rb"# >>> takanawa \(takanawa(?:\.exe)? --setup-olex2\) >>>((?: \([a-z ]+\))*)[ \t]*")
END_LINE = re.compile(rb"# <<< takanawa \(takanawa(?:\.exe)? --setup-olex2\) <<<[ \t]*")
LINE = re.compile(rb"([^\r\n]*)(\r\n|\r|\n)?")


def parses(data):
    """Whether `data` (bytes) is a Python 3.8 program as Olex2's Python reads it (UTF-8, unless the file says otherwise): None,
    or the error of it.  A file that Olex2 cannot import (cp932 without a coding line, say) is not one."""
    try:
        ast.parse(data, feature_version=OLEX2_PYTHON)
    except (SyntaxError, ValueError, MemoryError, RecursionError) as e:
        return "%s: %s" % (type(e).__name__, e)
    return None


def line_end(data, default="\n"):
    """The line end of a file: the one that most of its lines have (CRLF, LF or CR; LF where they are as many as CRLF);
    `default` for a file without any."""
    crlf = data.count(b"\r\n")
    counts = {"\n": data.count(b"\n") - crlf, "\r\n": crlf, "\r": data.count(b"\r") - crlf}
    best = max(counts.values())
    if best == 0:
        return default
    return next(eol for eol in ("\n", "\r\n", "\r") if counts[eol] == best)


def split_lines(data):
    """[(start, end of the text, end with its line end)] of the lines of `data`, whatever the line ends (CRLF, LF, CR)."""
    lines, pos = [], 0
    while pos < len(data):
        found = LINE.match(data, pos)
        lines.append((pos, found.end(1), found.end()))
        pos = found.end()
    return lines


# the part in a file: the bytes from `start` to `end` (the end mark's line end included), its flags, the line numbers of its marks
Block = collections.namedtuple("Block", "start end flags number last ends_with_eol")


def find_block(data):
    """The part of takanawa in `data` (a Block), or None where there is no trace of one.  Raises MarkError (nothing is to be
    changed) when there is a trace that is not exactly one part: a mark that is not alone on its line or not exactly as it was
    written, a mark without the other, two parts, the marks in the other order, other lines between the marks than the ones
    that were written (in any form of BODIES)."""
    lines = split_lines(data)
    begins, ends = [], []
    for number, (start, text_end, end) in enumerate(lines, 1):
        text = data[start:text_end]
        if not TRACE.search(text):
            continue
        if BEGIN_LINE.fullmatch(text):
            begins.append(number)
        elif END_LINE.fullmatch(text):
            ends.append(number)
        else:
            raise MarkError("line %d has a mark of takanawa's part that is not exactly as it was written (something is added "
                            "to it, or taken from it, or it is not alone on its line)" % number)
    if not begins and not ends:
        return None
    if len(begins) > 1 or len(ends) > 1:
        raise MarkError("takanawa's part is there twice (the marks are on lines %s)" % ", ".join(str(n) for n in sorted(begins + ends)))
    if not ends:
        raise MarkError("line %d is the mark that begins takanawa's part, and there is no mark that ends it" % begins[0])
    if not begins:
        raise MarkError("line %d is the mark that ends takanawa's part, and there is no mark that begins it" % ends[0])
    first, last = begins[0], ends[0]
    if last < first:
        raise MarkError("the mark that ends takanawa's part (line %d) is before the mark that begins it (line %d)" % (last, first))
    inside = [data[s:e] for s, e, _ in lines[first:last - 1]]
    forms = [[line.encode("ascii") for line in body] for body in BODIES]
    if inside not in forms:
        k = max(next((i for i, (a, b) in enumerate(zip(inside, form)) if a != b), min(len(inside), len(form))) for form in forms)
        raise MarkError("line %d, between the marks of takanawa's part, is not what takanawa wrote there (the part has lines "
                        "that are not its own, or lacks some of them)" % (first + 1 + k))
    flags = BEGIN_LINE.fullmatch(data[lines[first - 1][0]:lines[first - 1][1]]).group(1).decode("ascii")
    return Block(lines[first - 1][0], lines[last - 1][2], flags, first, last, lines[last - 1][2] > lines[last - 1][1])


def has_block(data):
    """Whether `data` has a trace of the part, a good one or not (the script is needed as long as there is one)."""
    return TRACE.search(data) is not None


def with_block(data, system, created=False):
    """`data` (the bytes of customScripts.py) with the part: put at the end, or, where there is one, put in its place.  The
    bytes before it and after it are not touched.  Raises MarkError where the marks are not in order."""
    found = find_block(data)
    eol = line_end(data, "\r\n" if system == WINDOWS else "\n")      # (a file without any line end: that of the system)
    if found is not None:
        block = block_text(eol, found.flags).encode("ascii")
        if not found.ends_with_eol:
            block = block[:-len(eol)]
        return data[:found.start] + block + data[found.end:]
    flags, separator = "", b""
    if created:
        flags = " (file created)"
    elif data and not data.endswith((b"\n", b"\r")):
        flags = " (eol added)"
        separator = eol.encode("ascii")
    return data + separator + block_text(eol, flags).encode("ascii")


def without_block(data):
    """`data` without the part, the file as it was before (bytes), and whether nothing is left of a file the command made.
    The line end that was added to a file whose last line had none is taken out only if nothing follows the part (what a
    user wrote after it stays, and no two lines are joined)."""
    found = find_block(data)
    if found is None:
        return data, False
    head, tail = data[:found.start], data[found.end:]
    if " (eol added)" in found.flags and not tail:
        for eol in (b"\r\n", b"\n", b"\r"):
            if head.endswith(eol):
                head = head[:-len(eol)]
                break
    result = head + tail
    return result, " (file created)" in found.flags and not result.strip()


def free_name(path):
    """`path` with the suffix of the copy, and a number if there is a copy already: a copy is not written over."""
    name, n = path + BACKUP_SUFFIX, 0
    while os.path.lexists(name):
        n += 1
        name = "%s%s.%d" % (path, BACKUP_SUFFIX, n)
    return name


def _remove_quietly(path):
    try:
        os.remove(path)
    except PermissionError:
        try:
            os.chmod(path, 0o666)               # (Windows: a file that is read-only cannot be removed)
            os.remove(path)
        except OSError:
            pass
    except OSError:
        pass


def write_new_file(path, data, mode=None):
    """A new file `path` (never over one that is there) with `data`, flushed and written to the disk (fsync) before it
    counts, with the mode of the file that it stands in for.  A file that is half written is taken away when it fails."""
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0)
    handle = os.open(path, flags, 0o666)
    try:
        with os.fdopen(handle, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        if mode is not None:
            os.chmod(path, mode)
    except BaseException:
        _remove_quietly(path)
        raise


def _restore(real, old, existed, say_where, mode):
    """The old file back in place of the new one: written beside it and put there with os.replace (never half).  Raises
    Olex2Error with the place of the copy when it fails."""
    try:
        if existed:
            temporary = real + RESTORE_SUFFIX
            _remove_quietly(temporary)
            try:
                write_new_file(temporary, old, mode)
                os.replace(temporary, real)
            except BaseException:
                _remove_quietly(temporary)
                raise
        else:
            os.remove(real)
    except OSError as e:
        raise Olex2Error("%s could not be put back as it was (%s)%s" % (real, e, say_where)) from None


def edit_custom_scripts(olex2, change):
    """Read customScripts.py of the Olex2 folder (the file that a link points to, where it is a link), let
    `change(bytes, created)` make the new bytes (None: no change), check them as Python 3.8, write a new file beside it, leave a
    copy of the old file, put the new file in its place with os.replace, read it back and check it again.  Nothing of the old
    file is touched before the os.replace; if anything fails before it the new file and the copy are taken away, and if the
    check after it fails the old file is put back the same way (and, if that fails too, the place of the copy is told).
    Returns the way to the copy ('' when there was nothing to write; the file's own way followed by ' (made)' when the file did
    not exist)."""
    path = os.path.join(olex2, CUSTOM_SCRIPTS)
    if os.path.lexists(path) and not os.path.isfile(path):
        raise Olex2Error("%s is not a file" % path)
    real = os.path.realpath(path)
    exists = os.path.isfile(real)
    mode = None
    if exists:
        try:
            with open(real, "rb") as f:
                old = f.read()
            mode = stat.S_IMODE(os.stat(real).st_mode)
        except OSError as e:
            raise Olex2Error("cannot read %s (%s)" % (path, e)) from None
        problem = parses(old)
        if problem:
            raise Olex2Error("%s is not a Python 3.8 program (%s): left as it is; mend or take away the file and run the "
                             "command again" % (path, problem))
    else:
        old = b""
        if not os.path.isdir(os.path.dirname(real)):
            raise Olex2Error("%s: there is no such folder" % os.path.dirname(real))
    new = change(old, not exists)
    if new is None or (exists and new == old):
        return ""
    problem = parses(new)
    if problem:
        raise Olex2Error("what would be written to %s is not a Python 3.8 program (%s): left as it is" % (path, problem))
    temporary, copy = real + NEW_SUFFIX, ""
    replaced = False
    try:
        _remove_quietly(temporary)                      # one that an earlier run left (it is takanawa's own)
        write_new_file(temporary, new, mode)
        if exists:
            copy = free_name(real)
            write_new_file(copy, old, mode)
        os.replace(temporary, real)
        replaced = True
        with open(real, "rb") as f:
            written = f.read()
        if written != new or parses(written):
            raise Olex2Error("%s was not written as it should be" % path)
    except BaseException as e:
        if not replaced:
            # the old file was not touched
            _remove_quietly(temporary)
            if copy:
                _remove_quietly(copy)
            if isinstance(e, PermissionError):
                raise NeedsAdministrator("cannot write %s (%s)" % (path, e)) from None
            if isinstance(e, OSError):
                raise Olex2Error("cannot write %s (%s); the file is as it was" % (path, e)) from None
            raise
        where = " (the old file is kept as %s)" % copy if copy else ""
        _restore(real, old, exists, where, mode)
        if copy:
            _remove_quietly(copy)
        if isinstance(e, OSError):
            raise Olex2Error("cannot read back %s (%s); the file is as it was" % (path, e)) from None
        raise
    return copy or path + " (made)"


# ---- finding Olex2

def program_folders(environment):
    """The folders of the programs of Windows (`C:\\Program Files` and the others), without the double ones."""
    found = [environment.get(name) for name in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)")]
    found += [r"C:\Program Files", r"C:\Program Files (x86)"]
    out = {}
    for folder in found:
        if folder:
            out.setdefault(os.path.normcase(folder), folder)
    return list(out.values())


# the files of an Olex2 that are in no folder of anything else: the programs of the three systems (Windows: olex2.exe with
# olex2.dll; macOS: olex2, olex2_exe; Linux: olex2, olex2c)
OLEX2_PROGRAMS = ("olex2.exe", "olex2.dll", "olex2c.dll", "olex2", "olex2c", "olex2_exe", "olex2c_exe")


def is_olex2(folder):
    """Whether `folder` is an Olex2: it has the folder of the scripts that Olex2 imports from, and the folder of its Python
    code (util/pyUtil) or one of its programs (as the distributions of 1.5 for Windows, macOS and Linux have them)."""
    if not os.path.isdir(os.path.join(folder, "etc", "scripts")):
        return False
    return os.path.isdir(os.path.join(folder, "util", "pyUtil")) or any(
        os.path.isfile(os.path.join(folder, name)) for name in OLEX2_PROGRAMS)


def home_of(environment):
    return environment.get("HOME") or environment.get("USERPROFILE") or os.path.expanduser("~")


# the fixed places outside the home folder where an Olex2 is looked for (the tests put others in their place)
MAC_FOLDERS = ("/Applications",)
LINUX_FOLDERS = ("/opt", "/usr/local", "/usr/local/share", "/usr/local/lib", "/usr/share")


def olex2_places(system, environment):
    """The folders in which an Olex2 may be (not yet checked)."""
    candidates = []
    if system == WINDOWS:
        for base in program_folders(environment):
            candidates += sorted(glob.glob(os.path.join(glob.escape(base), "Olex2-*")))
            candidates.append(os.path.join(base, "Olex2"))
    else:
        home = home_of(environment)
        if system == MACOS:
            # the folder of an application is Contents/MacOS: the 1.5 distribution is olex2.app with all in it
            for base in (*MAC_FOLDERS, os.path.join(home, "Applications"), os.path.join(home, "Downloads"),
                         os.path.join(home, "Desktop")):
                for pattern in ("[Oo]lex2*.app", os.path.join("[Oo]lex2*", "[Oo]lex2*.app")):
                    candidates += [os.path.join(app, "Contents", "MacOS")
                                   for app in sorted(glob.glob(os.path.join(glob.escape(base), pattern)))]
        else:
            for base in (home, os.path.join(home, "Downloads"), os.path.join(home, "Applications"), os.path.join(home, "opt"),
                         os.path.join(home, ".local", "share"), *LINUX_FOLDERS):
                candidates += sorted(glob.glob(os.path.join(glob.escape(base), "[Oo]lex2*")))
        if environment.get("OLEX2_DIR"):
            candidates.append(environment["OLEX2_DIR"])
        # a link to the program on the PATH leads to the folder it is in
        for folder in (environment.get("PATH") or "").split(os.pathsep):
            for name in ("olex2", "olex2c"):
                if folder and os.path.isfile(os.path.join(folder, name)):
                    candidates.append(os.path.dirname(os.path.realpath(os.path.join(folder, name))))
    return candidates


def find_olex2(system, environment=None):
    """The Olex2 installed on this computer, all of them: the places that `olex2_places` gives, with a folder of the scripts."""
    environment = os.environ if environment is None else environment
    out, seen = [], set()
    for folder in olex2_places(system, environment):
        key = os.path.normcase(os.path.realpath(folder))
        if key not in seen and is_olex2(folder):
            seen.add(key)
            out.append(folder)
    return out


def given_folder(text, system):
    """The folder that the user gave, as a full path (a trailing quote, which PowerShell leaves after a completed folder
    name `"C:\\x\\"`, is taken off; a relative path is made from the folder of now); for macOS an application (`olex2.app`)
    stands for its Contents/MacOS."""
    folder = os.path.abspath(text.strip().strip('"').strip())
    inside = os.path.join(folder, "Contents", "MacOS")
    if system == MACOS and not is_olex2(folder) and is_olex2(inside):
        return inside
    return folder


# ---- the files of the command

def addon_directory(system, environment=None):
    """The folder of the user where the script for Olex2 is written: `takanawa/olex2` in the folder of the data of the user
    (Windows %LOCALAPPDATA%, macOS ~/Library/Application Support, Linux $XDG_DATA_HOME or ~/.local/share); the part of
    customScripts.py (BODIES) finds it by the same rule."""
    environment = os.environ if environment is None else environment
    if system == WINDOWS:
        base = environment.get("LOCALAPPDATA")
        if not base or not os.path.isabs(base):
            raise Olex2Error("LOCALAPPDATA is not set: cannot tell where to write the script for Olex2")
    elif system == MACOS:
        base = os.path.join(home_of(environment), "Library", "Application Support")
    else:
        base = environment.get("XDG_DATA_HOME", "")
        if not os.path.isabs(base):
            base = os.path.join(home_of(environment), ".local", "share")
    return os.path.join(base, "takanawa", "olex2")


def launcher_path(environment=None):
    """The file of takanawa that the user put somewhere, which Olex2 is given as a fallback: the launcher of the one file hands
    its own path over in TAKANAWA_LAUNCHER (packaging/onefile/launcher.c), so that the program that was unpacked into a folder
    of a version does not stand in for it.  None without it (pip, conda, the folder of the program, the sources): Olex2 starts
    programs with a PYTHONHOME and a library path of its own, which only the one file is expected to stand."""
    given = (os.environ if environment is None else environment).get("TAKANAWA_LAUNCHER")
    return given if given and os.path.isabs(given) and os.path.isfile(given) else None


def fallback_path(exe, system):
    """`exe` where its name is that of takanawa on this system (takanawa.exe, takanawa), else None: a file with the name of
    another program would have Olex2 start that other program (a shelxl.exe that is takanawa)."""
    if exe is None:
        return None
    name = os.path.basename(exe)
    return exe if (name.lower() if system == WINDOWS else name) == exe_name(system) else None


def find_on_path(system, environment):
    """The first file of takanawa (takanawa.exe, takanawa) in the PATH, or None."""
    for folder in (environment.get("PATH") or "").split(os.pathsep):
        path = os.path.join(folder, exe_name(system)) if folder else ""
        if path and os.path.isfile(path) and (system == WINDOWS or os.access(path, os.X_OK)):
            return path
    return None


def quarantined(path):
    """Whether a file of macOS has the mark of a download (com.apple.quarantine), which stops Olex2 from starting it."""
    try:
        done = subprocess.run(["/usr/bin/xattr", "-p", "com.apple.quarantine", path], capture_output=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return False
    return done.returncode == 0


def write_addon(directory, exe):
    """The script for Olex2 in `directory`; True when it was written (it was missing or different)."""
    path = os.path.join(directory, ADDON_NAME)
    text = addon_text(exe).encode("ascii")
    try:
        os.makedirs(directory, exist_ok=True)
        if os.path.isfile(path):
            with open(path, "rb") as f:
                if f.read() == text:
                    return False
        with open(path, "wb") as f:
            f.write(text)
    except OSError as e:
        raise Olex2Error("cannot write %s (%s)" % (path, e)) from None
    return True


def remove_addon(directory):
    """The script, its log and its compiled copy out of `directory`, and the folder if nothing else is in it; the names that
    were taken away."""
    gone = []
    for name in (ADDON_NAME, LOG_NAME):
        path = os.path.join(directory, name)
        if os.path.isfile(path):
            os.remove(path)
            gone.append(path)
    cache = os.path.join(directory, "__pycache__")
    if os.path.isdir(cache):
        for name in os.listdir(cache):
            if name.startswith("takanawa_olex2."):
                os.remove(os.path.join(cache, name))
        if not os.listdir(cache):
            os.rmdir(cache)
    if os.path.isdir(directory) and not os.listdir(directory):
        os.rmdir(directory)
    return gone


# ---- the two commands, for one folder

def signed_app(olex2, system):
    """The application (`x.app`) that holds the customScripts.py of `olex2` when it carries a signature
    (Contents/_CodeSignature), else None (and always None off macOS): a change of a file inside a signed application breaks the
    signature, and macOS then calls the application damaged."""
    if system != MACOS:
        return None
    folder = os.path.dirname(os.path.realpath(os.path.join(olex2, CUSTOM_SCRIPTS)))
    while os.path.dirname(folder) != folder:
        if os.path.basename(folder).lower().endswith(".app"):
            return folder if os.path.isdir(os.path.join(folder, "Contents", "_CodeSignature")) else None
        folder = os.path.dirname(folder)
    return None


def set_up_folder(olex2, say, system=None):
    """customScripts.py of one Olex2 with the part; raises Olex2Error or NeedsAdministrator."""
    system = system or system_of()
    app = signed_app(olex2, system)
    if app is not None:
        raise Olex2Error("%s is signed (it has Contents/_CodeSignature): a change inside it breaks its signature, and macOS then "
                         "says that the application is damaged.  takanawa leaves it as it is.  Add the part to "
                         "etc/scripts/customScripts.py yourself (docs/findings/olex2.md has it; it imports the script that "
                         "`takanawa --setup-olex2` writes to your own folder)" % app)
    copy = edit_custom_scripts(olex2, lambda data, created: with_block(data, system, created))
    if not copy:
        say("  %s: takanawa was added already" % olex2)
    elif copy.endswith(" (made)"):
        say("  %s: takanawa added (customScripts.py did not exist: made)" % olex2)
    else:
        say("  %s: takanawa added (the old file is kept as %s)" % (olex2, os.path.basename(copy)))


def take_out_folder(olex2, say, system=None):
    """The part out of customScripts.py of one Olex2; raises Olex2Error or NeedsAdministrator.  A signed application is not
    changed: where it has no part this is told (nothing to do); where it has one, the lines to take out by hand are told."""
    system = system or system_of()
    path = os.path.join(olex2, CUSTOM_SCRIPTS)
    if not os.path.isfile(path):
        say("  %s: no customScripts.py, nothing to take out" % olex2)
        return
    app = signed_app(olex2, system)
    if app is not None:
        try:
            with open(path, "rb") as f:
                found = find_block(f.read())
        except OSError as e:
            raise Olex2Error("cannot read %s (%s)" % (path, e)) from None
        if found is None:
            say("  %s: takanawa was not in it" % olex2)
            return
        raise Olex2Error("%s is signed (it has Contents/_CodeSignature): takanawa leaves it as it is, so its part stays.  Take it "
                         "out by hand: delete the lines %d to %d of %s, from `%s` to `%s`" % (
                             app, found.number, found.last, path, BEGIN, END))
    state = {"empty": False}

    def change(data, created):
        if not has_block(data):
            return None
        new, state["empty"] = without_block(data)
        return new
    copy = edit_custom_scripts(olex2, change)
    if not copy:
        say("  %s: takanawa was not in it" % olex2)
    elif state["empty"]:
        try:
            os.remove(os.path.realpath(path))
            os.remove(copy)
        except OSError as e:
            raise Olex2Error("takanawa's part is out, but the file that the command had made cannot be removed (%s): it "
                             "holds nothing else" % e) from None
        say("  %s: takanawa taken out (the file that the command had made is removed)" % olex2)
    else:
        say("  %s: takanawa taken out (the old file is kept as %s)" % (olex2, os.path.basename(copy)))


def run_folders(action, folders, say, system=None):
    """`action` ('setup' or 'remove') for each folder: ([(folder, why) of those that need more rights], [folders that
    failed])."""
    needing, failed = [], []
    for folder in folders:
        try:
            (set_up_folder if action == "setup" else take_out_folder)(folder, say, system)
        except NeedsAdministrator as e:
            needing.append((folder, str(e)))
        except Olex2Error as e:
            say("  %s: %s" % (folder, e))
            failed.append(folder)
    return needing, failed


# ---- more rights

def is_administrator():
    try:
        import ctypes
        return bool(ctypes.windll.shell32.IsUserAnAdmin())
    except (ImportError, AttributeError, OSError):
        return False


def run_as_administrator(arguments):
    """Start this program again with `arguments` and the rights of an administrator (the question of Windows, UAC) and wait for
    it: (exit code, None), or (None, why) when it was not started (the question was answered no) or when its handle is not
    given (then the file tells what it did)."""
    import ctypes
    from ctypes import wintypes

    class ExecuteInfo(ctypes.Structure):
        _fields_ = [("cbSize", wintypes.DWORD), ("fMask", wintypes.ULONG), ("hwnd", wintypes.HWND),
                    ("lpVerb", wintypes.LPCWSTR), ("lpFile", wintypes.LPCWSTR), ("lpParameters", wintypes.LPCWSTR),
                    ("lpDirectory", wintypes.LPCWSTR), ("nShow", ctypes.c_int), ("hInstApp", wintypes.HINSTANCE),
                    ("lpIDList", ctypes.c_void_p), ("lpClass", wintypes.LPCWSTR), ("hkeyClass", wintypes.HKEY),
                    ("dwHotKey", wintypes.DWORD), ("hIcon", wintypes.HANDLE), ("hProcess", wintypes.HANDLE)]
    program = [sys.executable] if getattr(sys, "frozen", False) else [sys.executable, "-m", "takanawa"]
    info = ExecuteInfo()
    info.cbSize = ctypes.sizeof(ExecuteInfo)
    info.fMask = 0x00000040 | 0x00008000          # SEE_MASK_NOCLOSEPROCESS | SEE_MASK_NOASYNC
    info.lpVerb = "runas"
    info.lpFile = program[0]
    info.lpParameters = subprocess.list2cmdline(program[1:] + list(arguments))
    info.nShow = 1
    shell32 = ctypes.WinDLL("shell32", use_last_error=True)
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    shell32.ShellExecuteExW.argtypes = [ctypes.POINTER(ExecuteInfo)]
    shell32.ShellExecuteExW.restype = wintypes.BOOL
    kernel32.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    kernel32.GetExitCodeProcess.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
    kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
    if not shell32.ShellExecuteExW(ctypes.byref(info)):
        error = ctypes.get_last_error()
        return None, "cancelled" if error == 1223 else "error %d" % error
    if not info.hProcess:
        return None, "no handle"
    kernel32.WaitForSingleObject(info.hProcess, 0xFFFFFFFF)
    code = wintypes.DWORD()
    kernel32.GetExitCodeProcess(info.hProcess, ctypes.byref(code))
    kernel32.CloseHandle(info.hProcess)
    return code.value, None


def folder_state(action, folder):
    """Whether customScripts.py of `folder` is as `action` leaves it: with takanawa's part (setup: and it is Python 3.8) or
    without any trace of it (remove)."""
    path = os.path.join(folder, CUSTOM_SCRIPTS)
    try:
        with open(path, "rb") as f:
            data = f.read()
    except OSError:
        return action == "remove"
    if action == "remove":
        return not has_block(data)
    try:
        return find_block(data) is not None and parses(data) is None
    except MarkError:
        return False


def elevated_command(action, folders, system=None):
    """The part that is done with the rights of an administrator: customScripts.py of the `folders` (full paths of an Olex2;
    a folder that is not one is not touched), and nothing else.  The exit code is 0 when all is done.  No file is written for a
    report: the program that started this one reads customScripts.py again."""
    for folder in folders:
        if not os.path.isabs(folder) or not is_olex2(folder) or any(run_folders(action, [folder], lambda text: None, system)):
            return 1
    return 0


def _again_as_administrator(action, folders, say, elevate, patience):
    """The folders that could not be written, done by this program started again as an administrator (UAC, one question for
    each); what each of them says, and the folders that were not done.  `folders` is [(folder, why)]."""
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    failed = []
    for folder, why in folders:
        if is_administrator() and elevate is None:
            say("  %s: %s (not even as an administrator)" % (folder, why))
            failed.append(folder)
            continue
        say("  %s: Windows asks for the rights of an administrator to write there ..." % folder)
        code, why = (elevate or run_as_administrator)([flag, "--elevated", folder])
        if code is None and why != "no handle":
            say("  not done (%s): nothing of %s was changed" % ("the question was answered no" if why == "cancelled" else why, folder))
            failed.append(folder)
            continue
        waited = 0.0                # (a run whose handle was not given: customScripts.py tells what it did, when it is done)
        while code is None and waited < patience and not folder_state(action, folder):
            time.sleep(0.5)
            waited += 0.5
        if folder_state(action, folder) and not code:
            say("  %s: takanawa %s (done with the rights of an administrator)" % (folder, "added" if action == "setup" else "taken out"))
        else:
            say("  %s: not changed, even with the rights of an administrator (customScripts.py may be read-only, or another "
                "program may hold it)" % folder)
            failed.append(folder)
    return failed


def _ask_for_the_rights(action, folders, say, system, exe):
    """macOS and Linux: no program starts itself again with more rights here; the line to run with sudo for each folder."""
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    for folder, why in folders:
        say("  %s: %s.  Run with the rights of its owner:  sudo %s %s %s" % (
            folder, why, shlex.quote(exe or exe_name(system)), flag, shlex.quote(folder)))
    if system == MACOS:
        say("  (macOS may also refuse a change inside an application until your terminal is allowed to change it: System "
            "Settings, Privacy & Security, App Management.)")
    return [folder for folder, _ in folders]


def under_sudo(environment):
    """Whether this runs as root for a user who ran sudo: what sudo runs writes `customScripts.py` and nothing else (the script
    is the user's, and the home folder of root is not his)."""
    return (hasattr(os, "geteuid") and os.geteuid() == 0 and environment.get("SUDO_USER", "root") not in ("", "root"))


def _forget_about_the_script(system, folders, addon_dir, say, find):
    """The script goes with the last part that imports it: not while another Olex2 of the computer has the part."""
    chosen = [os.path.normcase(os.path.abspath(x)) for x in folders]
    for other in [f for f in find() if os.path.normcase(os.path.abspath(f)) not in chosen] + list(folders):
        try:
            with open(os.path.join(other, CUSTOM_SCRIPTS), "rb") as f:
                if has_block(f.read()):
                    if other in folders:
                        return              # (it could not be taken out)
                    say("  the script for Olex2 stays (the part is in %s too)" % other)
                    return
        except OSError:
            continue
    try:
        for path in remove_addon(addon_dir):
            say("  removed %s" % path)
    except OSError as e:
        say("  cannot remove the script for Olex2 in %s (%s)" % (addon_dir, e))


def command(action, folder=None, say=print, environment=None, platform=None, elevate=None, find=None, patience=30.0,
            check_quarantine=None):
    """`--setup-olex2` (action 'setup') and `--remove-olex2` ('remove'): the exit code.  `platform`, `elevate`, `find`,
    `patience` and `check_quarantine` are for the tests: the system (sys.platform), the way to run the command as an
    administrator ((arguments) -> (code, why)), the way to find the Olex2 (() -> folders), the seconds to wait for a run whose
    handle is not known, and the test of the quarantine mark of macOS ((path) -> bool)."""
    environment = os.environ if environment is None else environment
    system = system_of(platform)
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    program = exe_name(system)
    ran = launcher_path(environment)                    # the file that ran this, where it is known
    sudo = system != WINDOWS and under_sudo(environment)
    exe = fallback_path(ran, system) if action == "setup" and not sudo else None
    discover = find or (lambda: find_olex2(system, environment))
    if folder is not None:
        folder = given_folder(folder, system)
        if not is_olex2(folder):
            say("%s does not look like an Olex2: it needs the folder etc%sscripts, and util%spyUtil or a program of Olex2."
                % (folder, os.sep, os.sep))
            return 1
        folders = [folder]
    else:
        folders = discover()
        if not folders:
            say("No Olex2 was found in the usual places.  Give its folder:  %s %s %s" % (
                program, flag, '"C:\\path\\to\\Olex2-1.5"' if system == WINDOWS else
                "/path/to/olex2.app" if system == MACOS else "/path/to/olex2"))
            return 1
    try:
        addon_dir = None if sudo else addon_directory(system, environment)
    except Olex2Error as e:
        addon_dir = None
        if action == "setup":
            say(str(e))
            return 1
    if action == "setup":
        say("%s %s: Olex2 will look for %s on its PATH%s" % (program, flag, program,
                                                             " and, if it is not there, at %s" % exe if exe else ""))
        try:
            # first, with the rights of the user: the line with sudo that may follow is for customScripts.py only
            if addon_dir and write_addon(addon_dir, exe):
                say("  script for Olex2: %s" % os.path.join(addon_dir, ADDON_NAME))
        except Olex2Error as e:
            say(str(e))
            return 1
    needing, failed = run_folders(action, folders, say, system)
    if needing:
        if system == WINDOWS:
            failed += _again_as_administrator(action, needing, say, elevate, patience)
        else:
            failed += _ask_for_the_rights(action, needing, say, system, ran)
    if action == "remove" and addon_dir is not None:
        _forget_about_the_script(system, folders, addon_dir, say, discover)
    if failed:
        return 1
    if sudo:
        done = "written" if action == "setup" else "taken away"
        say("  This ran under sudo, so the script for Olex2 in your own folder is not %s: run `%s %s` once more, without sudo, "
            "to have it %s." % (done, shlex.quote(ran or program), flag, done))
    elif action == "setup":
        _about_the_path(system, environment, exe, ran, say, check_quarantine)
    if action == "setup":
        say(FINISH)
    else:
        say(REMOVED % program)
    return 0


def _about_the_path(system, environment, exe, ran, say, check_quarantine):
    """What the user has to see to: takanawa on the PATH (as shelxl is), a path with a space in it, a file that is not the one
    file, and on macOS the mark of a download."""
    program = exe_name(system)
    found = find_on_path(system, environment)
    if found:
        say("  takanawa is on your PATH (%s): Olex2 finds it there." % found)
    else:
        say("  %s is not found on your PATH: put it (or a link to it) in a folder of the PATH, as for shelxl; Olex2 looks for "
            "it there.%s" % (program, " As a fallback it is also given %s." % exe if exe else ""))
    if ran is None:
        say("  This is not the one file of takanawa (pip, conda, the folder or the sources).  Olex2 starts a program with a "
            "PYTHONHOME and a library path of its own, which a takanawa of Python does not stand: use the one file (takanawa%s) "
            "in Olex2." % (".exe" if system == WINDOWS else ""))
    elif exe is None:       # (a file that is called otherwise: fallback_path)
        say("  The file that you ran is called %s, not %s: Olex2 is not given its path (it would start the program of that "
            "name).  Put it, or a copy of it, under the name %s on the PATH." % (os.path.basename(ran), program, program))
    target = found or exe
    if system != WINDOWS and target and re.search(r"\s", target):
        say("  %s has a space in its path: Olex2 hands the path that it found to the system without quotes, so a program in "
            "such a folder is not started.  Put takanawa in a folder whose path has no space." % target)
    if system == MACOS:
        test = check_quarantine or quarantined
        for path in dict.fromkeys(p for p in (found, exe) if p):
            if test(path):
                say("  %s has the mark of a download (com.apple.quarantine): macOS will not let Olex2 start it.  Take the "
                    "mark off yourself:  xattr -d com.apple.quarantine %s" % (path, shlex.quote(path)))
