"""takanawa in Olex2 (Windows, macOS, Linux): `takanawa --setup-olex2 [folder]` and `takanawa --remove-olex2 [folder]`
(docs/findings/olex2.md).

Olex2 knows its refinement programs from a list written into its Python code, and takes a program only by the exact name of
its file (shelxl, xl, xh ...).  The one place of an Olex2 that its own updates leave alone is `etc/scripts/customScripts.py`,
which Olex2 imports when it starts.  `--setup-olex2` therefore

- writes a small script, `takanawa_olex2.py`, to a folder of the user's own (ADDON; where, is `addon_directory`); and
- adds to `customScripts.py` of each Olex2 a part between two marks (`BLOCK_LINES`) that imports the script when it is
  there, inside `try ... except Exception` so that nothing of takanawa can stop Olex2 from starting.  The part is the same
  text on the three systems and has no path in it: it finds the folder of the script itself when Olex2 starts, so that each
  user of the computer gets what that user has set up.

The script gives Olex2 a refinement program `takanawa` (the choice in the settings of the structure, the way to find the
file).  takanawa is expected on the PATH, as shelxl is: the program is given the names `takanawa.exe` and `takanawa` as
Olex2's own programs are, and, as a fallback for an Olex2 that was not started from a shell (a double click on macOS), the
full path of the file that ran the command.  `--remove-olex2` takes the part and the script out again.  The part is added
at the end of the file as bytes: what was there, its line ends and its characters stay as they were, a copy of the old file is
left beside it, and what is written is read back as Python 3.8 (the Python of Olex2 1.5) before it counts.

What the command does not do, for what it is not sure of: it touches the part only where the two marks stand one each, in
that order, with what it wrote between them (else it says which line is wrong and writes nothing); it does not change a signed
macOS application (that breaks the signature); and it does not start itself again with the rights of an administrator except
on Windows (UAC; a Linux or macOS folder that needs them gets the line to run with `sudo`).

Nothing here imports the calculation (cctbx and the rest): the command works in a fraction of a second.
"""

from __future__ import annotations

import ast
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
ADDON = r'''# takanawa_olex2.py -- written by `takanawa --setup-olex2`, written again by each run of it, taken away by
# `takanawa --remove-olex2`.  It gives Olex2 the refinement program "takanawa" (docs/findings/olex2.md in the takanawa
# repository).  Anything that goes wrong is written to takanawa_olex2.log in this folder; Olex2 starts as it did.
import os
import sys
import traceback

EXE = EXE_LITERAL        # the file that ran `takanawa --setup-olex2` (a fallback), or None
NAME = "takanawa"
NAMES = ["takanawa.exe", "takanawa"]     # looked for in the PATH, as Olex2 looks for shelxl.exe and shelxl
PHIL_ENTRY = "XLMP"      # a refinement program of Olex2 whose settings nothing else uses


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


def refinement_programs(ExternalPrgParameters):
    """The dictionary of the refinement programs of Olex2: the one of the dictionaries that has ShelXL."""
    found = ExternalPrgParameters.get_program_dictionaries()
    for item in (found if isinstance(found, (tuple, list)) else (found,)):
        programs = getattr(item, "programs", None)
        if programs is not None and "ShelXL" in programs:
            return item
    raise RuntimeError("no dictionary of the refinement programs with ShelXL in it")


def new_program(ExternalPrgParameters, exe_names):
    import inspect
    kwargs = dict(name=NAME, program_type="refinement", execs=exe_names, phil_entry_name=PHIL_ENTRY)
    try:
        parameters = inspect.signature(ExternalPrgParameters.Program).parameters
    except Exception:
        parameters = {}
    for key, value in (("author", "takanawa"), ("reference", "takanawa, SHELXL-compatible refinement")):
        if key in parameters and parameters[key].default is inspect.Parameter.empty:
            kwargs[key] = value
    return ExternalPrgParameters.Program(**kwargs)


def copy_methods(program, shelxl):
    """The methods of ShelXL (L.S., CGLS) to the new program, as copies: the ones of ShelXL stay as they are."""
    import copy
    methods = getattr(shelxl, "methods", None)
    if methods is None:
        return
    for method in (methods.values() if hasattr(methods, "values") else methods):
        try:
            method = copy.copy(method)
        except Exception:
            pass
        program.addMethod(method)


def add_choice():
    """`takanawa` among the choices of snum.refinement.program of the settings (params.phil).  Without it a structure that was
    saved with takanawa as its program cannot read its settings, whether the program is found or not."""
    import olx
    import libtbx.phil
    found = olx.phil_handler.master_phil.get_without_substitution("snum.refinement.program")
    for definition in (found if isinstance(found, (list, tuple)) else [found]):
        words = definition.words
        if words is None:
            continue
        if NAME not in [str(word.value).lstrip("*") for word in words]:
            words.append(libtbx.phil.tokenizer.word(value=NAME))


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
    except Exception:
        log("could not add the choice takanawa to the settings: " + traceback.format_exc())
    import ExternalPrgParameters
    import olexex
    dictionary = refinement_programs(ExternalPrgParameters)
    programs = dictionary.programs
    fallback = EXE if EXE and os.path.isfile(EXE) else None
    if EXE and not fallback:
        log("takanawa is not at %s (moved?): run takanawa --setup-olex2 again" % EXE)
    if NAME not in programs:
        program = new_program(ExternalPrgParameters, NAMES + ([fallback] if fallback else []))
        copy_methods(program, programs["ShelXL"])
        if hasattr(dictionary, "addProgram"):
            dictionary.addProgram(program)
        else:
            programs[NAME] = program
    # Olex2 starts a program by its file name alone, from the PATH of its own process: the folder of the fallback goes
    # to the end of it when no takanawa is found there (an Olex2 started without the PATH of a shell)
    path = os.environ.get("PATH", "")
    if fallback and on_the_path(path) is None:
        folder = os.path.dirname(fallback)
        os.environ["PATH"] = path + os.pathsep + folder if path else folder
    olexex.available_refinement_programs = None
    log("added takanawa (%s)" % (fallback or "from the PATH"))


try:
    install()
except Exception:
    log("could not add takanawa: " + traceback.format_exc())
'''

# the part of customScripts.py: the same text on the three systems, without a path.  Where the script is, it decides when it
# is run (Windows %LOCALAPPDATA%, macOS ~/Library/Application Support, Linux $XDG_DATA_HOME or ~/.local/share; takanawa/olex2
# in each; `addon_directory` is the same rule)
BLOCK_LINES = (
    BEGIN,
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
    END,
)


def literal(text):
    """`text` as a Python string literal in ASCII (a path with a character of Japanese stays right in a file that Olex2 reads
    in cp932)."""
    out = ['"']
    for char in text:
        code = ord(char)
        if char in '\\"':
            out.append("\\" + char)
        elif 32 <= code < 127:
            out.append(char)
        elif code < 0x10000:
            out.append("\\u%04x" % code)
        else:
            out.append("\\U%08x" % code)
    out.append('"')
    return "".join(out)


def addon_text(exe):
    """The script as text; `exe` is the full path of the fallback or None."""
    return ADDON.replace("EXE_LITERAL", literal(exe) if exe else "None")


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
EXPECTED = [line.encode("ascii") for line in BLOCK_LINES[1:-1]]


def decode(data):
    """The text of a Python source (bytes) as Olex2's Python would meet it: UTF-8 (a BOM left out), else cp932 (Japanese
    Windows), else the bytes as they are (latin-1: the syntax is the same)."""
    for encoding in ("utf-8-sig", "cp932"):
        try:
            return data.decode(encoding)
        except UnicodeDecodeError:
            continue
    return data.decode("latin-1")


def parses(data):
    """Whether `data` (bytes) is a Python 3.8 program; the error of it if not."""
    try:
        ast.parse(decode(data), feature_version=OLEX2_PYTHON)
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


def default_eol(system):
    return "\r\n" if system == WINDOWS else "\n"


def split_lines(data):
    """[(start, end of the text, end with its line end)] of the lines of `data`, whatever the line ends (CRLF, LF, CR)."""
    lines, pos = [], 0
    while pos < len(data):
        found = LINE.match(data, pos)
        lines.append((pos, found.end(1), found.end()))
        pos = found.end()
    return lines


class Block:
    """The part in a file: the bytes from `start` to `end` (the end mark's line end included), its flags, and the line number
    of the first mark."""

    def __init__(self, start, end, flags, number, ends_with_eol):
        self.start, self.end, self.flags, self.number, self.ends_with_eol = start, end, flags, number, ends_with_eol


def find_block(data):
    """The part of takanawa in `data` (a Block), or None where there is no trace of one.  Raises MarkError (nothing is to be
    changed) when there is a trace that is not exactly one part: a mark that is not alone on its line or not exactly as it was
    written, a mark without the other, two parts, the marks in the other order, other lines between the marks than the ones
    that were written."""
    lines = split_lines(data)
    begins, ends = [], []
    for number, (start, text_end, end) in enumerate(lines, 1):
        text = data[start:text_end]
        hits = [m.group(1) for m in TRACE.finditer(text)]
        if not hits:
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
    if inside != EXPECTED:
        k = next((i for i, (a, b) in enumerate(zip(inside, EXPECTED)) if a != b), min(len(inside), len(EXPECTED)))
        raise MarkError("line %d, between the marks of takanawa's part, is not what takanawa wrote there (the part has lines "
                        "that are not its own, or lacks some of them)" % (first + 1 + k))
    start = lines[first - 1][0]
    end = lines[last - 1][2]
    flags = BEGIN_LINE.fullmatch(data[lines[first - 1][0]:lines[first - 1][1]]).group(1)
    return Block(start, end, flags.decode("ascii"), first, lines[last - 1][2] > lines[last - 1][1])


def has_block(data):
    """Whether `data` has a trace of the part, a good one or not (the script is needed as long as there is one)."""
    return TRACE.search(data) is not None


def with_block(data, system, created=False):
    """`data` (the bytes of customScripts.py) with the part: put at the end, or, where there is one, put in its place.  The
    bytes before it and after it are not touched.  Raises MarkError where the marks are not in order."""
    found = find_block(data)
    eol = line_end(data, default_eol(system))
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


def write_new_file(path, data, mode=None, owner=None):
    """A new file `path` (never over one that is there) with `data`, flushed and written to the disk (fsync) before it
    counts; the mode and the owner of the file that it stands in for when they are given.  A file that is half written is
    taken away when it fails."""
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0)
    handle = os.open(path, flags, 0o666)
    try:
        with os.fdopen(handle, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        if mode is not None:
            os.chmod(path, mode)
        if owner is not None and hasattr(os, "chown") and os.geteuid() == 0:
            os.chown(path, *owner)
    except BaseException:
        _remove_quietly(path)
        raise


def _restore(real, old, existed, say_where):
    """The old file back in place of the new one: written beside it and put there with os.replace (never half).  Raises
    Olex2Error with the place of the copy when it fails."""
    try:
        if existed:
            temporary = real + RESTORE_SUFFIX
            _remove_quietly(temporary)
            try:
                write_new_file(temporary, old)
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
    mode = owner = None
    if exists:
        try:
            with open(real, "rb") as f:
                old = f.read()
            status = os.stat(real)
        except OSError as e:
            raise Olex2Error("cannot read %s (%s)" % (path, e)) from None
        mode, owner = stat.S_IMODE(status.st_mode), (status.st_uid, status.st_gid)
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
        write_new_file(temporary, new, mode, owner)
        if exists:
            copy = free_name(real)
            write_new_file(copy, old, mode, owner)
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
        _restore(real, old, exists, where)
        if copy:
            _remove_quietly(copy)
        if isinstance(e, OSError):
            raise Olex2Error("cannot read back %s (%s); the file is as it was" % (path, e)) from None
        raise
    return copy or path + " (made)"


# ---- finding Olex2

def program_folders(environment):
    """The folders of the programs of Windows (`C:\\Program Files` and the others), without the double ones."""
    found = []
    for name in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)"):
        value = environment.get(name)
        if value:
            found.append(value)
    found += [r"C:\Program Files", r"C:\Program Files (x86)"]
    out = []
    for folder in found:
        if os.path.normcase(folder) not in [os.path.normcase(x) for x in out]:
            out.append(folder)
    return out


def registry_locations():
    """The folders that the uninstall entries of Windows name for an Olex2 (none where there is no registry)."""
    try:
        import winreg
    except ImportError:
        return []
    out = []
    path = r"SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall"
    for hive in (winreg.HKEY_LOCAL_MACHINE, winreg.HKEY_CURRENT_USER):
        for view in (winreg.KEY_WOW64_64KEY, winreg.KEY_WOW64_32KEY):
            try:
                key = winreg.OpenKey(hive, path, 0, winreg.KEY_READ | view)
            except OSError:
                continue
            with key:
                for k in range(winreg.QueryInfoKey(key)[0]):
                    try:
                        entry = winreg.OpenKey(key, winreg.EnumKey(key, k))
                    except OSError:
                        continue
                    with entry:
                        values = {}
                        for item in ("DisplayName", "InstallLocation", "UninstallString"):
                            try:
                                values[item] = winreg.QueryValueEx(entry, item)[0]
                            except OSError:
                                pass
                    if not str(values.get("DisplayName", "")).lower().startswith("olex2"):
                        continue
                    location = str(values.get("InstallLocation") or "").strip().strip('"')
                    if not location and values.get("UninstallString"):
                        location = os.path.dirname(str(values["UninstallString"]).strip().strip('"').split('" ')[0])
                    if location:
                        out.append(location)
    return out


# the files of an Olex2 that are not in a folder of anything else: the programs of the three systems (Windows: olex2.exe with
# olex2.dll; macOS: olex2, olex2_exe; Linux: olex2, olex2c)
OLEX2_PROGRAMS = ("olex2.exe", "olex2.dll", "olex2c.dll", "olex2", "olex2c", "olex2_exe", "olex2c_exe")


def is_olex2(folder):
    """Whether `folder` is an Olex2: it has the folder of the scripts that Olex2 imports from, and the folder of its Python
    code (util/pyUtil) or one of its programs (as the distributions of 1.5 for Windows, macOS and Linux have them)."""
    if not os.path.isdir(os.path.join(folder, "etc", "scripts")):
        return False
    return os.path.isdir(os.path.join(folder, "util", "pyUtil")) or any(
        os.path.isfile(os.path.join(folder, name)) for name in OLEX2_PROGRAMS)


def home_directory(environment=None):
    """(the home folder, (uid, gid) or None).  Under sudo the home folder is that of the user who ran sudo (the files that
    root writes there are given back to that user); a user that cannot be found stops the command (Olex2Error)."""
    environment = os.environ if environment is None else environment
    sudo_user = environment.get("SUDO_USER")
    if sudo_user and sudo_user != "root" and hasattr(os, "geteuid") and os.geteuid() == 0:
        try:
            import pwd
            entry = pwd.getpwnam(sudo_user)
        except (ImportError, KeyError):
            raise Olex2Error("this runs under sudo for the user %s, whose home folder is not known: run the command as "
                             "that user, with the folder of Olex2 as its argument" % sudo_user) from None
        return entry.pw_dir, (entry.pw_uid, entry.pw_gid)
    home = environment.get("HOME") or environment.get("USERPROFILE") or os.path.expanduser("~")
    return home, None


# the fixed places outside the home folder where an Olex2 is looked for (the tests put others in their place)
MAC_FOLDERS = ("/Applications",)
LINUX_FOLDERS = ("/opt", "/usr/local", "/usr/local/share", "/usr/local/lib", "/usr/share")


def olex2_places(system, environment, registry=None):
    """The folders in which an Olex2 may be (not yet checked)."""
    candidates = []
    if system == WINDOWS:
        for base in program_folders(environment):
            candidates += sorted(glob.glob(os.path.join(glob.escape(base), "Olex2-*")))
            candidates.append(os.path.join(base, "Olex2"))
        candidates += registry_locations() if registry is None else registry
    else:
        home = home_directory(environment)[0]
        if system == MACOS:
            # the folder of an application is Contents/MacOS: the 1.5 distribution is olex2.app with all in it
            for base in (*MAC_FOLDERS, os.path.join(home, "Applications"), os.path.join(home, "Downloads"),
                         os.path.join(home, "Desktop")):
                for pattern in ("[Oo]lex2*.app", os.path.join("[Oo]lex2*", "[Oo]lex2*.app")):
                    for app in sorted(glob.glob(os.path.join(glob.escape(base), pattern))):
                        candidates.append(os.path.join(app, "Contents", "MacOS"))
        else:
            places = [home, os.path.join(home, "Downloads"), os.path.join(home, "Applications"), os.path.join(home, "opt"),
                      os.path.join(home, ".local", "share"), *LINUX_FOLDERS]
            for base in places:
                candidates += sorted(glob.glob(os.path.join(glob.escape(base), "[Oo]lex2*")))
        if environment.get("OLEX2_DIR"):
            candidates.append(environment["OLEX2_DIR"])
        # a link to the program on the PATH leads to the folder it is in
        for folder in (environment.get("PATH") or "").split(os.pathsep):
            for name in ("olex2", "olex2c"):
                link = os.path.join(folder, name) if folder else ""
                if link and os.path.isfile(link):
                    candidates.append(os.path.dirname(os.path.realpath(link)))
    return candidates


def find_olex2(system, environment=None, registry=None):
    """The Olex2 installed on this computer, all of them: the places that `olex2_places` gives, with a folder of the scripts."""
    environment = os.environ if environment is None else environment
    out, seen = [], set()
    for folder in olex2_places(system, environment, registry):
        key = os.path.normcase(os.path.realpath(folder))
        if key not in seen and is_olex2(folder):
            seen.add(key)
            out.append(folder)
    return out


def given_folder(text, system):
    """The folder that the user gave, as a full path (a trailing quote, which PowerShell leaves after a completed folder
    name `"C:\\x\\"`, and the line end of it are taken off; a relative path is made from the folder of now); for macOS an
    application (`olex2.app`) stands for its Contents/MacOS."""
    folder = os.path.abspath(text.strip().strip('"').strip())
    inside = os.path.join(folder, "Contents", "MacOS")
    if system == MACOS and not is_olex2(folder) and is_olex2(inside):
        return inside
    return folder


# ---- the files of the command

def addon_directory(system, environment=None):
    """The folder of the user where the script for Olex2 is written: `takanawa/olex2` in the folder of the data of the user
    (Windows %LOCALAPPDATA%, macOS ~/Library/Application Support, Linux $XDG_DATA_HOME or ~/.local/share); the part of
    customScripts.py (BLOCK_LINES) finds it by the same rule.  Under sudo, the folder of the user who ran sudo."""
    environment = os.environ if environment is None else environment
    if system == WINDOWS:
        base = environment.get("LOCALAPPDATA")
        if not base or not os.path.isabs(base):
            raise Olex2Error("LOCALAPPDATA is not set: cannot tell where to write the script for Olex2")
    else:
        home, owner = home_directory(environment)
        if system == MACOS:
            base = os.path.join(home, "Library", "Application Support")
        else:
            base = environment.get("XDG_DATA_HOME", "")
            if not os.path.isabs(base) or owner is not None:        # (under sudo that of root is not the user's)
                base = os.path.join(home, ".local", "share")
    return os.path.join(base, "takanawa", "olex2")


def launcher_path(environment=None):
    """The file of takanawa that the user put somewhere, which Olex2 is given as a fallback: the launcher of the one file hands
    its own path over in TAKANAWA_LAUNCHER (packaging/onefile/launcher.c), so that the program that was unpacked into a folder
    of a version does not stand in for it.  Without the launcher the program itself (a folder of the program), or a script that
    is called takanawa (pip, conda); None when there is no such file (a Python of the sources)."""
    environment = os.environ if environment is None else environment
    given = environment.get("TAKANAWA_LAUNCHER")
    if given and os.path.isabs(given) and os.path.isfile(given):
        return given
    if getattr(sys, "frozen", False) and os.path.isfile(sys.executable):
        return os.path.abspath(sys.executable)
    script = os.path.abspath(sys.argv[0]) if sys.argv and sys.argv[0] else ""
    for candidate in (script, script + ".exe"):
        if script and os.path.isfile(candidate) and os.path.basename(candidate).lower() in ("takanawa", "takanawa.exe"):
            return candidate
    return None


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
        for name in ("takanawa.exe", "takanawa") if system == WINDOWS else ("takanawa",):
            path = os.path.join(folder, name) if folder else ""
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


def make_directories(path, owner=None):
    """`path` and the folders above it that are not there yet; given to `owner` ((uid, gid), for root under sudo)."""
    missing = []
    folder = path
    while folder and not os.path.isdir(folder):
        missing.append(folder)
        parent = os.path.dirname(folder)
        if parent == folder:
            break
        folder = parent
    for folder in reversed(missing):
        os.mkdir(folder)
        if owner is not None and hasattr(os, "chown"):
            os.chown(folder, *owner)


def write_addon(directory, exe, owner=None):
    """The script for Olex2 in `directory`; True when it was written (it was missing or different)."""
    path = os.path.join(directory, ADDON_NAME)
    text = addon_text(exe).encode("ascii")
    try:
        make_directories(directory, owner)
        if os.path.isfile(path):
            with open(path, "rb") as f:
                if f.read() == text:
                    return False
        with open(path, "wb") as f:
            f.write(text)
        if owner is not None and hasattr(os, "chown"):
            os.chown(path, *owner)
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

def signed_bundle(olex2):
    """The application (`x.app`) that holds `olex2` when it carries a signature (Contents/_CodeSignature), else None: a change
    of a file inside a signed application breaks the signature, and macOS then calls the application damaged."""
    folder = os.path.realpath(olex2)
    while True:
        if os.path.basename(folder).lower().endswith(".app"):
            return folder if os.path.isdir(os.path.join(folder, "Contents", "_CodeSignature")) else None
        parent = os.path.dirname(folder)
        if parent == folder:
            return None
        folder = parent


def _not_signed(olex2, system):
    if system == MACOS:
        app = signed_bundle(os.path.dirname(os.path.realpath(os.path.join(olex2, CUSTOM_SCRIPTS))))
        if app is not None:
            raise Olex2Error("%s is signed (it has Contents/_CodeSignature): a change inside it breaks its signature, and "
                             "macOS then says that the application is damaged.  takanawa leaves it as it is; the olex2.app "
                             "of the zip of olex2.org is not signed, or add the lines of takanawa's part to "
                             "etc/scripts/customScripts.py yourself (they are in docs/findings/olex2.md)" % app)


def set_up_folder(olex2, say, system=None):
    """customScripts.py of one Olex2 with the part; raises Olex2Error or NeedsAdministrator."""
    system = system or system_of()
    _not_signed(olex2, system)
    copy = edit_custom_scripts(olex2, lambda data, created: with_block(data, system, created))
    if not copy:
        say("  %s: takanawa was added already" % olex2)
    elif copy.endswith(" (made)"):
        say("  %s: takanawa added (customScripts.py did not exist: made)" % olex2)
    else:
        say("  %s: takanawa added (the old file is kept as %s)" % (olex2, os.path.basename(copy)))


def take_out_folder(olex2, say, system=None):
    """The part out of customScripts.py of one Olex2; raises Olex2Error or NeedsAdministrator."""
    system = system or system_of()
    path = os.path.join(olex2, CUSTOM_SCRIPTS)
    if not os.path.isfile(path):
        say("  %s: no customScripts.py, nothing to take out" % olex2)
        return
    state = {"empty": False}

    def change(data, created):
        if not has_block(data):
            return None
        new, state["empty"] = without_block(data)
        return new
    _not_signed(olex2, system)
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
            if action == "setup":
                set_up_folder(folder, say, system)
            else:
                take_out_folder(folder, say, system)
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
    """The part that is done with the rights of an administrator: customScripts.py of `folders`, and nothing else.  The folders
    are full paths of an Olex2 (a folder that is not is not touched).  The exit code says which of them failed: bit k is set when
    the folder k did (30 or more folders: 1 << 30).  No file is written for a report: the program that started this one reads
    customScripts.py again."""
    system = system or system_of()
    mask = 0
    for k, folder in enumerate(folders):
        try:
            if not os.path.isabs(folder) or not is_olex2(folder):
                raise Olex2Error("not the full path of an Olex2")
            needing, failed = run_folders(action, [folder], lambda text: None, system)
            if needing or failed:
                raise Olex2Error("not done")
        except Olex2Error:
            mask |= 1 << min(k, 30)
    return mask


def _again_as_administrator(action, folders, say, elevate, patience):
    """The folders that could not be written, done by this program started again as an administrator (UAC); what each of them
    says, and the folders that were not done.  `folders` is [(folder, why)]."""
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    names = [folder for folder, _ in folders]
    if is_administrator() and elevate is None:
        for folder, why in folders:
            say("  %s: %s (not even as an administrator)" % (folder, why))
        return names
    say("  %s: Windows asks for the rights of an administrator to write there ..." % ", ".join(names))
    failed = []
    for first in range(0, len(names), 30):
        group = names[first:first + 30]
        code, why = (elevate or run_as_administrator)([flag, "--elevated", *group])
        if code is None and why != "no handle":
            say("  not done (%s): nothing of %s was changed" % (
                "the question was answered no" if why == "cancelled" else why, ", ".join(group)))
            failed += group
            continue
        # the file tells what was done (a run whose handle was not given is waited for)
        waited = 0.0
        while code is None and waited < patience and not all(folder_state(action, f) for f in group):
            time.sleep(0.5)
            waited += 0.5
        for k, folder in enumerate(group):
            if folder_state(action, folder) and (code is None or not code >> k & 1):
                say("  %s: takanawa %s (done with the rights of an administrator)" % (
                    folder, "added" if action == "setup" else "taken out"))
            else:
                say("  %s: not changed, even with the rights of an administrator (customScripts.py may be read-only, or "
                    "another program may hold it)" % folder)
                failed.append(folder)
    return failed


def _ask_for_the_rights(action, folders, say, system, exe):
    """macOS and Linux: no program starts itself again with more rights here; the line to run with sudo for each folder."""
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    command = exe or exe_name(system)
    for folder, why in folders:
        say("  %s: %s.  Run with the rights of its owner:  sudo %s %s %s" % (
            folder, why, shlex.quote(command), flag, shlex.quote(folder)))
    if system == MACOS:
        say("  (macOS may also refuse a change inside an application until your terminal is allowed to change it: System "
            "Settings, Privacy & Security, App Management.)")
    return [folder for folder, _ in folders]


def _forget_about_the_script(system, folders, addon_dir, say, find):
    """The script goes with the last part that imports it: not while another Olex2 of the computer has the part."""
    others = [f for f in find() if os.path.normcase(os.path.abspath(f)) not in
              [os.path.normcase(os.path.abspath(x)) for x in folders]]
    for other in others:
        try:
            with open(os.path.join(other, CUSTOM_SCRIPTS), "rb") as f:
                if has_block(f.read()):
                    say("  the script for Olex2 stays (the part is in %s too)" % other)
                    return
        except OSError:
            continue
    for folder in folders:
        try:
            with open(os.path.join(folder, CUSTOM_SCRIPTS), "rb") as f:
                if has_block(f.read()):
                    return              # (it could not be taken out)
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
    exe = fallback_path(ran, system) if action == "setup" else None
    owner, addon_dir = None, None
    try:
        addon_dir = addon_directory(system, environment)
        owner = home_directory(environment)[1] if system != WINDOWS else None
    except Olex2Error as e:
        if action == "setup":
            say(str(e))
            return 1
    discover = find or (lambda: find_olex2(system, environment))
    if folder is not None:
        folder = given_folder(folder, system)
        if not is_olex2(folder):
            say("%s does not look like an Olex2: it needs the folder etc%sscripts, and util%spyUtil or a program of Olex2."
                % (folder, os.sep, os.sep))
            return 1
        folders = [folder]
    else:
        try:
            folders = discover()
        except Olex2Error as e:
            say(str(e))
            return 1
        if not folders:
            say("No Olex2 was found in the usual places.  Give its folder:  %s %s %s" % (
                program, flag, '"C:\\path\\to\\Olex2-1.5"' if system == WINDOWS else
                "/path/to/olex2.app" if system == MACOS else "/path/to/olex2"))
            return 1
    if action == "setup":
        say("%s %s: Olex2 will look for %s on its PATH%s" % (program, flag, program,
                                                             " and, if it is not there, at %s" % exe if exe else ""))
        try:
            if write_addon(addon_dir, exe, owner):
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
    if action == "setup":
        _about_the_path(system, environment, exe, ran if exe is None else None, say, check_quarantine)
        say(FINISH)
    else:
        say(REMOVED % program)
    return 0


def _about_the_path(system, environment, exe, misnamed, say, check_quarantine):
    """What the user has to see to: takanawa on the PATH (as shelxl is), and on macOS the mark of a download."""
    program = exe_name(system)
    found = find_on_path(system, environment)
    if found:
        say("  takanawa is on your PATH (%s): Olex2 finds it there." % found)
    else:
        say("  %s is not found on your PATH: put it (or a link to it) in a folder of the PATH, as for shelxl; Olex2 looks for "
            "it there.%s" % (program, " As a fallback it is also given %s." % exe if exe else ""))
    if misnamed:
        say("  The file that you ran is called %s, not %s: Olex2 is not given its path (it would start the program of "
            "that name).  Put it, or a copy of it, under the name %s on the PATH." % (os.path.basename(misnamed), program,
                                                                                      program))
    if system == MACOS:
        test = check_quarantine or quarantined
        for path in dict.fromkeys(p for p in (found, exe) if p):
            if test(path):
                say("  %s has the mark of a download (com.apple.quarantine): macOS will not let Olex2 start it.  Take the "
                    "mark off yourself:  xattr -d com.apple.quarantine %s" % (path, shlex.quote(path)))
