"""takanawa in Olex2 (Windows): `takanawa.exe --setup-olex2 [folder]` and `takanawa.exe --remove-olex2 [folder]`
(docs/findings/olex2.md).

Olex2 knows its refinement programs from a list written into its Python code, and takes a program only by the exact name of
its file (shelxl.exe, xl.exe, xh.exe ...).  The one place of an Olex2 that its own updates leave alone is
`etc\\scripts\\customScripts.py`, which Olex2 imports when it starts.  `--setup-olex2` therefore

- writes a small script, `takanawa_olex2.py`, to `%LOCALAPPDATA%\\takanawa\\olex2` (ADDON), with the path of the takanawa.exe
  that the user put somewhere; and
- adds to `customScripts.py` of each Olex2 a part between two marks that imports it (`BLOCK`), inside `try ... except
  Exception` so that nothing of takanawa can stop Olex2 from starting.

The script gives Olex2 a refinement program `takanawa` (the choice in the settings of the structure, the way to find the
file, its place in PATH).  `--remove-olex2` takes the part and the script out again.  The part is added at the end of the
file as bytes: what was there, its line ends and its characters stay as they were, a copy of the old file is left beside
it, and what is written is read back as Python 3.8 (the Python of Olex2 1.5) before it counts.  Writing in `C:\\Program Files`
needs the rights of an administrator: the command then starts itself again with them (UAC).

Nothing here imports the calculation (cctbx and the rest): the command works in a fraction of a second.
"""

from __future__ import annotations

import ast
import glob
import os
import re
import subprocess
import sys

EXE_NAME = "takanawa.exe"
ADDON_NAME = "takanawa_olex2.py"
LOG_NAME = "takanawa_olex2.log"
BEGIN = "# >>> takanawa (takanawa.exe --setup-olex2) >>>"
END = "# <<< takanawa (takanawa.exe --setup-olex2) <<<"
CUSTOM_SCRIPTS = os.path.join("etc", "scripts", "customScripts.py")
OLEX2_PYTHON = (3, 8)
BACKUP_SUFFIX = ".takanawa-backup"

# what the end of the command says (the restart and the CIF)
FINISH = ("Restart Olex2 to see takanawa among its refinement programs.  takanawa writes no CIF: make the CIF with "
          "shelxl (an ACTA in the .ins gives a warning, and the refinement goes on).")
REMOVED = ("Restart Olex2.  A structure that was saved with takanawa as its refinement program cannot read its settings "
           "(.phil) in an Olex2 without it: run `takanawa.exe --setup-olex2` again, or choose another program for it.")


# ---- the script that Olex2 imports

# ASCII only, the syntax of Python 3.8, and no exception leaves it (customScripts.py catches only what is its own).
# EXE_LITERAL is replaced by the path of takanawa.exe as a Python string.
ADDON = r'''# takanawa_olex2.py -- written by `takanawa.exe --setup-olex2`, written again by each run of it, taken away by
# `takanawa.exe --remove-olex2`.  It gives Olex2 the refinement program "takanawa" (docs/findings/olex2.md in the takanawa
# repository).  Anything that goes wrong is written to takanawa_olex2.log in this folder; Olex2 starts as it did.
import os
import sys
import traceback

EXE = EXE_LITERAL
NAME = "takanawa"
PHIL_ENTRY = "XLMP"      # a refinement program of Olex2 whose settings nothing else uses


def log(text):
    try:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "takanawa_olex2.log")
        if os.path.exists(path) and os.path.getsize(path) > 20000:
            os.remove(path)
        with open(path, "a") as f:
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
    """`takanawa` among the choices of snum.refinement.program of the settings (params.phil)."""
    import olx
    import libtbx.phil
    found = olx.phil_handler.master_phil.get_without_substitution("snum.refinement.program")
    for definition in (found if isinstance(found, (list, tuple)) else [found]):
        words = definition.words
        if words is None:
            continue
        if NAME not in [str(word.value).lstrip("*") for word in words]:
            words.append(libtbx.phil.tokenizer.word(value=NAME))


def find_by_name(olexex):
    """olexex.which_program gives the full path of takanawa.exe for takanawa and does what it did for the others."""
    original = olexex.which_program
    names = (NAME, os.path.basename(EXE).lower(), "takanawa.exe")

    def which_program(name, *args, **kwargs):
        if str(name).lower() in names:
            return EXE
        return original(name, *args, **kwargs)
    if getattr(original, "takanawa_olex2", False):
        return
    which_program.takanawa_olex2 = True
    olexex.which_program = which_program


def install():
    if not os.path.isfile(EXE):
        log("takanawa.exe is not at %s (moved?): run takanawa.exe --setup-olex2 again" % EXE)
        return
    import ExternalPrgParameters
    import olexex
    dictionary = refinement_programs(ExternalPrgParameters)
    programs = dictionary.programs
    if NAME not in programs:
        program = new_program(ExternalPrgParameters, [os.path.basename(EXE).lower(), "takanawa.exe", "takanawa"])
        copy_methods(program, programs["ShelXL"])
        if hasattr(dictionary, "addProgram"):
            dictionary.addProgram(program)
        else:
            programs[NAME] = program
    add_choice()
    find_by_name(olexex)
    folder = os.path.dirname(EXE)
    path = os.environ.get("PATH", "")
    if folder.lower() not in [part.lower() for part in path.split(os.pathsep)]:
        os.environ["PATH"] = path + os.pathsep + folder if path else folder
    olexex.available_refinement_programs = None
    log("added takanawa (%s)" % EXE)


try:
    install()
except Exception:
    log("could not add takanawa: " + traceback.format_exc())
'''

# the part of customScripts.py; the line ends are those of the file
BLOCK_LINES = (
    BEGIN,
    "# Added by `takanawa.exe --setup-olex2`; `takanawa.exe --remove-olex2` takes it out again.",
    "try:",
    "    import sys as _takanawa_sys",
    "    _takanawa_dir = DIRECTORY_LITERAL",
    "    if _takanawa_dir not in _takanawa_sys.path:",
    "        _takanawa_sys.path.append(_takanawa_dir)",
    "    import takanawa_olex2",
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
    return ADDON.replace("EXE_LITERAL", literal(exe))


def block_text(addon_dir, eol, flags=""):
    """The part of customScripts.py as text with `eol` as its line ends; `flags` is what was done to the file to put it in
    ((eol added), (file created)), so that taking it out gives the file back to the byte."""
    lines = list(BLOCK_LINES)
    lines[0] = BEGIN + flags
    return eol.join(line.replace("DIRECTORY_LITERAL", literal(addon_dir)) for line in lines) + eol


# ---- customScripts.py

class Olex2Error(Exception):
    """Something the command tells the user and goes on (or stops) with."""


class NeedsAdministrator(Olex2Error):
    pass


MARKED = re.compile(rb"(?:\r\n|\n|^)?# >>> takanawa \(takanawa\.exe --setup-olex2\) >>>((?: \([a-z ]+\))*)[ \t]*\r?\n"
                    rb".*?\r?\n# <<< takanawa \(takanawa\.exe --setup-olex2\) <<<[ \t]*(?:\r\n|\n|$)", re.S)
MARK_LINE = re.compile(rb"^# >>> takanawa \(takanawa\.exe --setup-olex2\) >>>((?: \([a-z ]+\))*)[ \t]*\r?$", re.M)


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


def line_end(data):
    """The line end of a file: CRLF where most of its lines end with it, else LF; CRLF for a file without any (Windows)."""
    crlf, lf = data.count(b"\r\n"), data.count(b"\n")
    if lf == 0:
        return "\r\n"
    return "\r\n" if crlf * 2 > lf else "\n"


def has_block(data):
    return MARK_LINE.search(data) is not None


def with_block(data, addon_dir, created=False):
    """`data` (the bytes of customScripts.py) with the part: put at the end, or, where there is one, put in its place with
    the directory of now.  The bytes before it are not touched."""
    found = MARKED.search(data)
    if found is not None:
        flags = found.group(1).decode("ascii")
        eol = line_end(data).encode("ascii")
        head_eol = re.match(rb"\r\n|\n", found.group(0))
        lead = head_eol.group(0) if head_eol else b""
        block = block_text(addon_dir, eol.decode("ascii"), flags).encode("ascii")
        return data[:found.start()] + lead + block + data[found.end():]
    eol = line_end(data)
    flags = ""
    separator = b""
    if created:
        flags = " (file created)"
    elif data and not data.endswith((b"\n", b"\r")):
        flags = " (eol added)"
        separator = eol.encode("ascii")
    return data + separator + block_text(addon_dir, eol, flags).encode("ascii")


def without_block(data):
    """`data` without the part, the file as it was before (bytes), and whether nothing is left of a file the command made."""
    found = MARKED.search(data)
    if found is None:
        return data, False
    flags = found.group(1)
    start = found.start()
    lead = re.match(rb"\r\n|\n", found.group(0))
    head, tail = data[:start], data[found.end():]
    if lead:
        # the line end in front of the first mark was the last line's own; it stays, unless the command added it
        if b"(eol added)" not in flags:
            head += lead.group(0)
    result = head + tail
    return result, b"(file created)" in flags and not result.strip()


def free_name(path):
    """`path` with the suffix of the copy, and a number if there is a copy already: a copy is not written over."""
    name, n = path + BACKUP_SUFFIX, 0
    while os.path.exists(name):
        n += 1
        name = "%s%s.%d" % (path, BACKUP_SUFFIX, n)
    return name


def write_file(path, data):
    """Write `data` in place of the file (through a file beside it, so that nothing of the old one is lost half way)."""
    temporary = path + ".takanawa-new"
    try:
        with open(temporary, "wb") as f:
            f.write(data)
        os.replace(temporary, path)
    except PermissionError as e:
        _remove_quietly(temporary)
        raise NeedsAdministrator(str(e)) from None
    except OSError:
        _remove_quietly(temporary)
        raise


def _remove_quietly(path):
    try:
        os.remove(path)
    except OSError:
        pass


def edit_custom_scripts(olex2, change, say):
    """Read customScripts.py of the Olex2 folder, let `change(bytes, created)` make the new bytes (None: no change), check
    them as Python 3.8, leave a copy of the old file beside it, write, read back and check again (the old file is put back when
    that fails).  Returns the way to the file's copy ('' when there was nothing to write; the file's own way followed by ' (made)'
    when the file did not exist)."""
    path = os.path.join(olex2, CUSTOM_SCRIPTS)
    exists = os.path.isfile(path)
    if exists:
        try:
            with open(path, "rb") as f:
                old = f.read()
        except OSError as e:
            raise Olex2Error("cannot read %s (%s)" % (path, e)) from None
        problem = parses(old)
        if problem:
            raise Olex2Error("%s is not a Python 3.8 program (%s): left as it is; mend or take away the file and run the "
                             "command again" % (path, problem))
    else:
        old = b""
        if not os.path.isdir(os.path.dirname(path)):
            raise Olex2Error("%s: there is no such folder" % os.path.dirname(path))
    new = change(old, not exists)
    if new is None or (exists and new == old):
        return ""
    problem = parses(new)
    if problem:
        raise Olex2Error("what would be written to %s is not a Python 3.8 program (%s): left as it is" % (path, problem))
    copy = ""
    try:
        if exists:
            copy = free_name(path)
            with open(copy, "wb") as f:
                f.write(old)
        write_file(path, new)
        with open(path, "rb") as f:
            written = f.read()
        if written != new or parses(written):
            raise Olex2Error("%s was not written as it should be" % path)
    except NeedsAdministrator:
        if copy:
            _remove_quietly(copy)
        raise
    except Olex2Error:
        _restore(path, old, exists)
        raise
    except PermissionError as e:
        if copy:
            _remove_quietly(copy)
        raise NeedsAdministrator(str(e)) from None
    except OSError as e:
        _restore(path, old, exists)
        raise Olex2Error("cannot write %s (%s)" % (path, e)) from None
    return copy or path + " (made)"


def _restore(path, old, existed):
    try:
        if existed:
            with open(path, "wb") as f:
                f.write(old)
        else:
            _remove_quietly(path)
    except OSError:
        pass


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


def is_olex2(folder):
    """Whether `folder` is an Olex2 (it has the folder of the scripts that Olex2 imports from)."""
    return os.path.isdir(os.path.join(folder, "etc", "scripts"))


def find_olex2(environment=None, registry=None):
    """The Olex2 installed on this computer, all of them: `Olex2-*` in the folders of the programs, and the folders that
    the uninstall entries of Windows name."""
    environment = os.environ if environment is None else environment
    candidates = []
    for base in program_folders(environment):
        candidates += sorted(glob.glob(os.path.join(glob.escape(base), "Olex2-*")))
        candidates.append(os.path.join(base, "Olex2"))
    candidates += registry_locations() if registry is None else registry
    out, seen = [], set()
    for folder in candidates:
        key = os.path.normcase(os.path.abspath(folder))
        if key not in seen and is_olex2(folder):
            seen.add(key)
            out.append(folder)
    return out


# ---- the files of the command

def addon_directory(environment=None):
    environment = os.environ if environment is None else environment
    base = environment.get("LOCALAPPDATA")
    if not base:
        raise Olex2Error("LOCALAPPDATA is not set: cannot tell where to write the script for Olex2")
    return os.path.join(base, "takanawa", "olex2")


def launcher_path(environment=None):
    """The takanawa.exe that the user put somewhere, which Olex2 is given: the launcher of the one file hands its own path
    over in TAKANAWA_LAUNCHER (packaging/onefile/launcher.c), so that the program that was unpacked into a folder of a version
    does not stand in for it.  Without the launcher (a folder of the program) the program itself; None when there is no
    takanawa.exe to give."""
    environment = os.environ if environment is None else environment
    given = environment.get("TAKANAWA_LAUNCHER")
    if given and os.path.isfile(given):
        return os.path.abspath(given)
    if getattr(sys, "frozen", False) and os.path.isfile(sys.executable):
        return os.path.abspath(sys.executable)
    return None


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


# ---- the two commands

def set_up_folder(olex2, addon_dir, say):
    """customScripts.py of one Olex2 with the part; raises Olex2Error or NeedsAdministrator."""
    path = os.path.join(olex2, CUSTOM_SCRIPTS)
    copy = edit_custom_scripts(olex2, lambda data, created: with_block(data, addon_dir, created), say)
    if not copy:
        say("  %s: takanawa was added already" % olex2)
    elif copy.endswith(" (made)"):
        say("  %s: takanawa added (customScripts.py did not exist: made)" % olex2)
    else:
        say("  %s: takanawa added (the old file is kept as %s)" % (olex2, os.path.basename(copy)))


def take_out_folder(olex2, say):
    """The part out of customScripts.py of one Olex2; raises Olex2Error or NeedsAdministrator."""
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
    copy = edit_custom_scripts(olex2, change, say)
    if not copy:
        say("  %s: takanawa was not in it" % olex2)
    elif state["empty"]:
        os.remove(path)
        os.remove(copy)
        say("  %s: takanawa taken out (the file that the command had made is removed)" % olex2)
    else:
        say("  %s: takanawa taken out (the old file is kept as %s)" % (olex2, os.path.basename(copy)))


def run_folders(action, folders, addon_dir, say):
    """`action` ('setup' or 'remove') for each folder: ([folders that need an administrator], [folders that failed])."""
    needing, failed = [], []
    for folder in folders:
        try:
            if action == "setup":
                set_up_folder(folder, addon_dir, say)
            else:
                take_out_folder(folder, say)
        except NeedsAdministrator:
            needing.append(folder)
        except Olex2Error as e:
            say("  %s: %s" % (folder, e))
            failed.append(folder)
    return needing, failed


def is_administrator():
    try:
        import ctypes
        return bool(ctypes.windll.shell32.IsUserAnAdmin())
    except (ImportError, AttributeError, OSError):
        return False


def run_as_administrator(arguments):
    """Start this program again with `arguments` and the rights of an administrator (the question of Windows, UAC) and wait for
    it: (exit code, None), or (None, why) when it was not started (the question was answered no)."""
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
    shell32, kernel32 = ctypes.windll.shell32, ctypes.windll.kernel32
    shell32.ShellExecuteExW.argtypes = [ctypes.POINTER(ExecuteInfo)]
    shell32.ShellExecuteExW.restype = wintypes.BOOL
    kernel32.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    kernel32.GetExitCodeProcess.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
    kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
    if not shell32.ShellExecuteExW(ctypes.byref(info)):
        error = ctypes.GetLastError()
        return None, "cancelled" if error == 1223 else "error %d" % error
    kernel32.WaitForSingleObject(info.hProcess, 0xFFFFFFFF)
    code = wintypes.DWORD()
    kernel32.GetExitCodeProcess(info.hProcess, ctypes.byref(code))
    kernel32.CloseHandle(info.hProcess)
    return code.value, None


def command(action, folder=None, say=print, environment=None, platform=None, elevate=None, find=None):
    """`--setup-olex2` (action 'setup') and `--remove-olex2` ('remove'): the exit code.  `platform`, `elevate` and `find` are
    for the tests: the system (sys.platform), the way to run the command as an administrator ((arguments) -> (code, why)),
    and the way to find the Olex2 (() -> folders)."""
    environment = os.environ if environment is None else environment
    platform = sys.platform if platform is None else platform
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    if platform != "win32":
        say("takanawa %s works on Windows only: it %s an Olex2 installed there." % (
            flag, "registers takanawa.exe in" if action == "setup" else "takes takanawa.exe out of"))
        return 1
    exe = None
    if action == "setup":
        exe = launcher_path(environment)
        if exe is None:
            say("%s needs takanawa.exe: start the takanawa.exe that you put somewhere, not a Python of the sources." % flag)
            return 1
    try:
        addon_dir = addon_directory(environment)
    except Olex2Error as e:
        say(str(e))
        return 1
    if folder is not None:
        if not is_olex2(folder):
            say("%s does not look like an Olex2: it has no folder etc\\scripts." % folder)
            return 1
        folders = [folder]
    else:
        folders = (find or (lambda: find_olex2(environment)))()
        if not folders:
            say("No Olex2 was found in the folders of the programs or in the list of the installed programs.  Give its "
                "folder:  takanawa.exe %s \"C:\\path\\to\\Olex2-1.5\"" % flag)
            return 1
    if action == "setup":
        say("takanawa %s: Olex2 will start %s" % (flag, exe))
        try:
            if write_addon(addon_dir, exe):
                say("  script for Olex2: %s" % os.path.join(addon_dir, ADDON_NAME))
        except Olex2Error as e:
            say(str(e))
            return 1
    needing, failed = run_folders(action, folders, addon_dir, say)
    if needing:
        failed += _again_as_administrator(action, needing, addon_dir, say, elevate, environment)
    if action == "remove":
        _take_out_the_script(folders, addon_dir, say, find, environment)
    if failed:
        return 1
    say(FINISH if action == "setup" else REMOVED)
    return 0


def _again_as_administrator(action, folders, addon_dir, say, elevate, environment):
    """The folders that could not be written, done by this program started again as an administrator (UAC); the folders that
    were not done."""
    flag = "--setup-olex2" if action == "setup" else "--remove-olex2"
    if is_administrator() and elevate is None:
        for folder in folders:
            say("  %s: cannot write it, not even as an administrator" % folder)
        return list(folders)
    say("  %s: Windows asks for the rights of an administrator to write there ..." % ", ".join(folders))
    import tempfile
    report = os.path.join(tempfile.gettempdir(), "takanawa-olex2-%d.txt" % os.getpid())
    arguments = [flag, "--elevated", addon_dir, report, *folders]
    code, why = (elevate or run_as_administrator)(arguments)
    if code is None:
        say("  not done (%s): nothing of %s was changed" % ("the question was answered no" if why == "cancelled" else why,
                                                              ", ".join(folders)))
        return list(folders)
    try:
        with open(report, encoding="utf-8") as f:
            for line in f.read().splitlines():
                say(line)
        os.remove(report)
    except OSError:
        say("  (no report of the run as an administrator; its exit code is %d)" % code)
    return list(folders) if code else []


def elevated_command(action, addon_dir, report, folders):
    """The part that is done with the rights of an administrator: customScripts.py of `folders`, and what it has to say to the
    file `report` (the window of this run closes with it).  `addon_dir` is that of the user who started it (in another user's
    session LOCALAPPDATA is another one)."""
    lines = []
    needing, failed = run_folders(action, folders, addon_dir, lines.append)
    failed += needing
    try:
        with open(report, "w", encoding="utf-8") as f:
            f.write("\n".join(lines + ["  (done with the rights of an administrator)"]) + "\n")
    except OSError:
        pass
    return 1 if failed else 0


def _take_out_the_script(folders, addon_dir, say, find, environment):
    """The script goes with the last part that imports it: not while another Olex2 of the computer has the part."""
    others = [f for f in (find or (lambda: find_olex2(environment)))() if os.path.normcase(os.path.abspath(f)) not in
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
