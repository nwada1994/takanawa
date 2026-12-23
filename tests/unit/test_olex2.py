"""`takanawa --setup-olex2` and `--remove-olex2` (src/takanawa/olex2.py, docs/findings/olex2.md).

Nothing here needs an Olex2 or a particular system: the Olex2 are folders made for the purpose (with an `etc/scripts/customScripts.py`
and a `util/pyUtil`), the three systems are told to the command (`platform`), and the script that Olex2 would import is read in a
Python with fakes of what it uses (`olx`, `olexex`, `ExternalPrgParameters`, `libtbx.phil`).  What Olex2 really does with it is not
tried (the owner's steps are in docs/findings/olex2.md).  The tests keep to folders under `tmp_path`: no test reads or writes the
home folder or the programs of the computer it runs on.
"""

import ast
import errno
import os
import random
import shlex
import subprocess
import sys
import types
from pathlib import Path

import pytest
from olex2_support import (custom_of, environment_of, exe, exe_for, exe_of, make_olex2,  # noqa: F401
                           nothing_of_the_computer, scripts_of, silent)

from takanawa import cli, olex2

JAPANESE = "# 日本語のコメント: 結晶構造\nname = '結晶'\n"
SYSTEMS = [("win32", olex2.WINDOWS), ("darwin", olex2.MACOS), ("linux", olex2.LINUX)]


ORIGINALS = {
    "lf": b"import os\nx = 1\n",
    "crlf": b"import os\r\nx = 1\r\n",
    "cr only": b"import os\rx = 1\r",
    "cr only without newline at the end": b"import os\rx = 1",
    "no newline at the end": b"import os\nx = 1",
    "crlf without newline at the end": b"import os\r\nx = 1",
    "empty": b"",
    "only comments": b"# nothing here\n",
    "utf-8 japanese": JAPANESE.encode("utf-8"),
    "cp932 japanese with a coding line": ("# -*- coding: cp932 -*-\n" + JAPANESE).encode("cp932"),
    "crlf japanese": JAPANESE.replace("\n", "\r\n").encode("utf-8"),
    "bom": b"\xef\xbb\xbfx = 1\n",
    "mixed line ends": b"a = 1\r\nb = 2\nc = 3\r\n",
    "mixed with cr": b"a = 1\rb = 2\rc = 3\r\nd = 4\n",
    "indented end": b"if True:\n    y = 2\n",
    "tabs and a docstring": b'"""doc"""\n\ndef f():\n\treturn 1\n',
    "blank lines at the end": b"x = 1\n\n\n",
}


# ---- the part of customScripts.py: in and out, to the byte

@pytest.mark.parametrize("name", sorted(ORIGINALS))
def test_the_part_goes_in_and_out_and_the_file_is_what_it_was_to_the_byte(tmp_path, name):
    original = ORIGINALS[name]
    folder = make_olex2(tmp_path, custom=original)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    changed = custom_of(folder)
    assert changed.startswith(original)                 # what was there is not touched
    assert olex2.find_block(changed) is not None and changed.count(b"import takanawa_olex2") == 1
    assert changed[len(original):].isascii()            # the part is ASCII; the old text need not be
    assert olex2.parses(changed) is None
    # the line ends of the file: no other kind comes in with the part
    added = changed[len(original):]
    eol = olex2.line_end(original)
    assert added.replace(eol.encode(), b"").count(b"\n") + added.replace(eol.encode(), b"").count(b"\r") == 0
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == original


def test_the_line_end_of_a_file_without_any_is_that_of_the_system():
    assert olex2.with_block(b"", olex2.WINDOWS).count(b"\r\n") == len(olex2.BLOCK_LINES)
    assert b"\r" not in olex2.with_block(b"", olex2.LINUX) and b"\r" not in olex2.with_block(b"", olex2.MACOS)
    assert olex2.line_end(b"a\rb\rc\r\nd\n") == "\r"
    assert olex2.line_end(b"a\r\nb\nc\r\nd\n") == "\n"            # as many as CRLF: LF
    assert olex2.line_end(b"a\r\nb\r\nc\n") == "\r\n"


def test_the_same_run_again_changes_nothing_and_leaves_no_second_copy(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    said = []
    olex2.set_up_folder(str(folder), said.append, olex2.LINUX)
    first = custom_of(folder)
    copies = scripts_of(folder)
    olex2.set_up_folder(str(folder), said.append, olex2.LINUX)
    assert custom_of(folder) == first and first.count(olex2.BEGIN.encode()) == 1
    assert scripts_of(folder) == copies
    assert "already" in said[-1]


def test_a_copy_of_the_old_file_is_left_and_never_written_over(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    path = folder / olex2.CUSTOM_SCRIPTS
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    first = path.with_name("customScripts.py" + olex2.BACKUP_SUFFIX)
    assert first.read_bytes() == b"x = 1\n"
    # a part of another time is put in its place (what stands after it stays); the copy of that file has a number
    older = custom_of(folder)
    path.write_bytes(older.replace(b"Added by", b"Added once by"))
    with pytest.raises(olex2.Olex2Error):                # not what was written between the marks: left as it is
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    path.write_bytes(older + b"y = 2\n")
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert first.read_bytes() == b"x = 1\n"
    second = path.with_name("customScripts.py" + olex2.BACKUP_SUFFIX + ".1")
    assert second.read_bytes() == older + b"y = 2\n" and custom_of(folder) == b"x = 1\ny = 2\n"


def test_a_file_that_is_not_python_3_8_is_not_touched_and_the_reason_is_told(tmp_path):
    # (a file in cp932 without a coding line is one that Olex2 cannot import either)
    for name, text in (("broken", b"def (:\n"), ("newer python", b"match x:\n    case 1:\n        pass\n"),
                       ("unterminated", b"x = (1,\n"), ("cp932", JAPANESE.encode("cp932"))):
        folder = make_olex2(tmp_path / name, custom=text)
        with pytest.raises(olex2.Olex2Error) as e:
            olex2.set_up_folder(str(folder), silent, olex2.LINUX)
        assert "Python 3.8" in str(e.value) and "left as it is" in str(e.value)
        assert custom_of(folder) == text
        assert scripts_of(folder) == ["customScripts.py"]     # no copy, no file beside it


def test_a_file_that_does_not_exist_is_made_and_taken_away_with_the_part(tmp_path):
    folder = make_olex2(tmp_path)
    olex2.set_up_folder(str(folder), silent, olex2.WINDOWS)
    assert olex2.find_block(custom_of(folder)) is not None and b"(file created)" in custom_of(folder)
    assert olex2.parses(custom_of(folder)) is None and b"\r\n" in custom_of(folder)
    olex2.take_out_folder(str(folder), silent, olex2.WINDOWS)
    assert not (folder / olex2.CUSTOM_SCRIPTS).exists()
    assert scripts_of(folder) == []


def test_a_file_that_the_command_made_stays_when_the_user_wrote_in_it_since(tmp_path):
    folder = make_olex2(tmp_path)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(custom_of(folder) + b"mine = 1\n")
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == b"mine = 1\n"


def test_a_folder_without_the_scripts_folder_is_told(tmp_path):
    (tmp_path / "Olex2-1.5").mkdir()
    with pytest.raises(olex2.Olex2Error):
        olex2.set_up_folder(str(tmp_path / "Olex2-1.5"), silent, olex2.LINUX)


# ---- the marks: the part is touched only where it is exactly what was written; no line of the user is ever lost

def written(eol="\n", flags=""):
    return olex2.block_text(eol, flags).encode("ascii")


def broken_files(eol="\n"):
    """customScripts.py files whose part is not in order, each with lines of the user around and (where it can be) in it;
    {name: bytes}."""
    e = eol.encode()
    lines = [line.encode("ascii") for line in olex2.BLOCK_LINES]
    before, after = b"user_before = 1" + e, b"user_after = 2" + e

    def join(ls):
        return e.join(ls) + e
    return {
        "the end mark is gone": before + join(lines[:-1]) + after,
        "the end mark is gone, nothing after": before + join(lines[:-1]),
        "the begin mark is gone": before + join(lines[1:]) + after,
        "two parts": before + join(lines) + b"user_between = 3" + e + join(lines) + after,
        "two begin marks": before + join(lines[:1] + lines) + after,
        "two end marks": before + join(lines + lines[-1:]) + after,
        "the order is turned": before + join([lines[-1]] + lines[1:-1] + [lines[0]]) + after,
        "something is added to the begin mark": before + join([lines[0] + b" # my note"] + lines[1:]) + after,
        "something is put before the begin mark": before + join([b"x = 1  " + lines[0]] + lines[1:]) + after,
        "something is added to the end mark": before + join(lines[:-1] + [lines[-1] + b" # more"]) + after,
        "a line of the user between the marks": before + join(lines[:2] + [b"user_inside = 4"] + lines[2:]) + after,
        "a line of the user right after the begin mark": before + join(lines[:1] + [b"user_inside = 4"] + lines[1:]) + after,
        "a line of the user right before the end mark": before + join(lines[:-1] + [b"user_inside = 4"] + lines[-1:]) + after,
        "a line of the part is changed": before + join([line.replace(b"pass", b"print(1)") for line in lines]) + after,
        "a line of the part is gone": before + join(lines[:1] + lines[2:]) + after,
        "only the end mark": before + lines[-1] + e + after,
        "only the begin mark": before + lines[0] + e + after,
    }


@pytest.mark.parametrize("eol", ["\n", "\r\n", "\r"])
def test_a_part_that_is_not_in_order_is_not_touched_by_either_command_and_the_line_is_told(tmp_path, eol):
    for name, data in broken_files(eol).items():
        assert olex2.parses(data) is None, name                   # (the test files are Python: only the marks are wrong)
        folder = make_olex2(tmp_path / name.replace(" ", "_"), custom=data)
        for command in (olex2.set_up_folder, olex2.take_out_folder):
            with pytest.raises(olex2.MarkError) as e:
                command(str(folder), silent, olex2.LINUX)
            assert "line" in str(e.value), name
            assert custom_of(folder) == data, (name, command.__name__)       # not a byte of it, so no line of the user
            assert scripts_of(folder) == ["customScripts.py"]            # nor a copy or a new file beside it
    # and through the command: the exit code 1, and the line
    folder = make_olex2(tmp_path / "command", custom=broken_files()["the end mark is gone"])
    said = []
    assert olex2.command("remove", str(folder), say=said.append, platform="linux") == 1
    assert "line 2" in "\n".join(said) and "Restart" not in "\n".join(said)


def test_the_line_that_is_told_is_the_one_that_is_wrong(tmp_path):
    files = broken_files()
    with pytest.raises(olex2.MarkError) as e:
        olex2.find_block(files["the end mark is gone"])
    assert "line 2" in str(e.value)                              # the begin mark, which has no end
    with pytest.raises(olex2.MarkError) as e:
        olex2.find_block(files["a line of the user between the marks"])
    assert "line 4" in str(e.value)
    with pytest.raises(olex2.MarkError) as e:
        olex2.find_block(files["something is added to the begin mark"])
    assert "line 2" in str(e.value)
    with pytest.raises(olex2.MarkError) as e:
        olex2.find_block(files["the order is turned"])
    assert "before" in str(e.value)


def test_where_the_part_is_in_order_what_stands_before_and_after_it_is_the_users_and_stays(tmp_path):
    for eol in ("\n", "\r\n", "\r"):
        e = eol.encode()
        before, after = b"user_before = 1" + e, b"user_after = 2" + e + b"user_last = 3"
        folder = make_olex2(tmp_path / ("x" + str(len(eol)) + str(ord(eol[0]))), custom=before + written(eol) + after)
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)                # there already: the same
        assert custom_of(folder) == before + written(eol) + after
        olex2.take_out_folder(str(folder), silent, olex2.LINUX)
        assert custom_of(folder) == before + after


@pytest.mark.parametrize("eol", ["\n", "\r\n", "\r"])
def test_the_line_end_that_was_added_stays_where_the_user_wrote_after_the_part(tmp_path, eol):
    e = eol.encode()
    original = b"first = 1" + e + b"last = 2"                              # no line end at the end
    folder = make_olex2(tmp_path, custom=original)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert b"(eol added)" in custom_of(folder)
    # nothing after the part: the file is what it was
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == original
    # something after the part: the line end stays, and no two lines are joined
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(custom_of(folder) + b"after = 3" + e)
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == original + e + b"after = 3" + e
    # a user line right behind the end mark without a line end of its own in the file
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(custom_of(folder) + b"tail = 4")
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder).endswith(b"after = 3" + e + b"tail = 4") and b"last = 2" + e + b"after" in custom_of(folder)


def test_no_line_of_the_user_is_lost_whatever_the_line_ends_and_where_the_user_wrote(tmp_path):
    """Random files: lines with random line ends (some without one at the end), the part put in, the user writing lines before
    and after it, the part taken out: every line of the user is still there, in its order, and none is joined to another."""
    rng = random.Random(20261222)
    for n in range(150):
        eols = [rng.choice(["\n", "\r\n", "\r"]) for _ in range(rng.randint(0, 6))]
        lines = ["u%d_%d = %d" % (n, k, k) for k in range(len(eols))]
        original = "".join(line + eol for line, eol in zip(lines, eols))
        if lines and rng.random() < 0.4:
            original = original[:-len(eols[-1])]                               # no line end at the end
        folder = make_olex2(tmp_path / ("r%d" % n), custom=original.encode())
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
        data = custom_of(folder)
        found = olex2.find_block(data)
        eol = olex2.line_end(data).encode()
        added_before = [b"before%d = 1" % n] if rng.random() < 0.5 else []
        added_after = [b"after%d = 2" % k for k in range(rng.randint(0, 2))]
        data = data[:found.start] + b"".join(x + eol for x in added_before) + data[found.start:found.end] + \
            eol.join(added_after) + (eol if added_after and rng.random() < 0.7 else b"") + data[found.end:]
        (folder / olex2.CUSTOM_SCRIPTS).write_bytes(data)
        olex2.take_out_folder(str(folder), silent, olex2.LINUX)
        result = custom_of(folder)
        expected = [line.encode() for line in lines] + added_before + added_after
        found_lines = [line for line in result.replace(b"\r\n", b"\n").replace(b"\r", b"\n").split(b"\n") if line]
        assert found_lines == expected, (n, original, result)
        assert olex2.find_block(result) is None


# ---- the form of the part that 0.4.0 wrote: every later form of it has to keep this one (the part stays in the files of the users)

PART_OF_0_4_0 = (
    "# >>> takanawa (takanawa --setup-olex2) >>>",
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
    "# <<< takanawa (takanawa --setup-olex2) <<<",
)


@pytest.mark.parametrize("eol", ["\n", "\r\n"])
def test_the_part_as_0_4_0_wrote_it_is_found_replaced_and_taken_out_by_every_later_version(tmp_path, eol):
    assert PART_OF_0_4_0[1:-1] in olex2.BODIES                     # (to change the part: add a form to BODIES, keep this one)
    e = eol.encode()
    before, after = b"user_before = 1" + e, b"user_after = 2" + e
    data = before + e.join(line.encode() for line in PART_OF_0_4_0) + e + after
    assert olex2.find_block(data) is not None and olex2.find_block(data).number == 2
    folder = make_olex2(tmp_path, custom=data)
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == before + after


def test_a_later_form_of_the_part_takes_the_place_of_the_old_one_which_is_still_taken_out(tmp_path, monkeypatch):
    old = olex2.BODIES[-1]
    new = old[:-1] + ("    pass  # a later form",)
    data = b"a = 1\n" + olex2.block_text("\n").encode() + b"b = 2\n"
    monkeypatch.setattr(olex2, "BODIES", olex2.BODIES + (new,))
    monkeypatch.setattr(olex2, "BLOCK_LINES", (olex2.BEGIN, *new, olex2.END))
    assert olex2.find_block(data) is not None                      # the part of the file is the old form, and is takanawa's
    folder = make_olex2(tmp_path, custom=data)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    changed = custom_of(folder)
    assert changed == b"a = 1\n" + olex2.block_text("\n").encode() + b"b = 2\n" and b"a later form" in changed
    assert changed.count(olex2.BEGIN.encode()) == 1
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == b"a = 1\nb = 2\n"
    # where the old form is not kept the part of an old file is not takanawa's any more: left as it is, with the line told
    monkeypatch.setattr(olex2, "BODIES", (new,))
    with pytest.raises(olex2.MarkError) as e:
        olex2.find_block(data)
    assert "line" in str(e.value)


# ---- the writing: whatever goes wrong, the old file is not lost

def inject(monkeypatch, stage):
    """Make one step of the writing of customScripts.py fail with an OSError."""
    real = types.SimpleNamespace(open=os.open, fdopen=os.fdopen, fsync=os.fsync, replace=os.replace)
    paths, count = {}, {"fsync": 0, "replace": 0}

    def fail(code=errno.EIO):
        raise OSError(code, "injected")

    def opening(path, *args, **kwargs):
        if stage == "open the new file" and str(path).endswith(olex2.NEW_SUFFIX):
            fail(errno.ENOSPC)
        if stage == "open the copy" and olex2.BACKUP_SUFFIX in str(path):
            fail(errno.ENOSPC)
        if stage == "no rights" and str(path).endswith(olex2.NEW_SUFFIX):
            raise PermissionError(errno.EACCES, "denied")
        fd = real.open(path, *args, **kwargs)
        paths[fd] = str(path)
        return fd

    class Failing:
        def __init__(self, f):
            self.f = f

        def __enter__(self):
            self.f.__enter__()
            return self

        def __exit__(self, *args):
            return self.f.__exit__(*args)

        def write(self, data):
            fail(errno.ENOSPC)

        def __getattr__(self, name):
            return getattr(self.f, name)

    def fdopen(fd, *args, **kwargs):
        f = real.fdopen(fd, *args, **kwargs)
        path = paths.get(fd, "")
        if (stage == "write the new file" and path.endswith(olex2.NEW_SUFFIX)) or (
                stage == "write the copy" and olex2.BACKUP_SUFFIX in path):
            return Failing(f)
        return f

    def fsync(fd):
        count["fsync"] += 1
        if (stage == "fsync the new file" and count["fsync"] == 1) or (stage == "fsync the copy" and count["fsync"] == 2):
            fail()
        return real.fsync(fd)

    def replace(source, target):
        count["replace"] += 1
        if stage == "replace" or (stage == "put it back" and count["replace"] == 2):
            fail()
        return real.replace(source, target)
    monkeypatch.setattr(os, "open", opening)
    monkeypatch.setattr(os, "fdopen", fdopen)
    monkeypatch.setattr(os, "fsync", fsync)
    monkeypatch.setattr(os, "replace", replace)


STAGES = ["open the new file", "write the new file", "fsync the new file", "open the copy", "write the copy",
          "fsync the copy", "replace", "no rights"]


@pytest.mark.parametrize("stage", STAGES)
@pytest.mark.parametrize("action", ["setup", "remove"])
def test_a_failure_before_the_new_file_is_put_in_place_leaves_the_old_file_and_the_folder_as_they_were(tmp_path, monkeypatch,
                                                                                                       stage, action):
    original = ORIGINALS["crlf japanese"]
    folder = make_olex2(tmp_path, custom=original)
    if action == "remove":
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
        original = custom_of(folder)
        for leftover in folder.glob("etc/scripts/*" + olex2.BACKUP_SUFFIX):
            leftover.unlink()
    before = scripts_of(folder)
    inject(monkeypatch, stage)
    command = olex2.set_up_folder if action == "setup" else olex2.take_out_folder
    with pytest.raises(olex2.Olex2Error) as e:
        command(str(folder), silent, olex2.LINUX)
    assert isinstance(e.value, olex2.NeedsAdministrator) == (stage == "no rights")
    assert custom_of(folder) == original                         # the bytes of the old file
    assert scripts_of(folder) == before                          # no half copy, no new file
    monkeypatch.undo()
    command(str(folder), silent, olex2.LINUX)                     # and the next run goes through
    assert custom_of(folder) != original


def test_a_file_that_cannot_be_read_back_as_it_was_written_is_put_back_the_same_way(tmp_path, monkeypatch):
    original = b"x = 1\r\n"
    folder = make_olex2(tmp_path, custom=original)
    real = olex2.parses
    calls = []

    def parses(data):
        calls.append(data)
        return "SyntaxError: injected" if len(calls) == 3 else real(data)
    monkeypatch.setattr(olex2, "parses", parses)
    with pytest.raises(olex2.Olex2Error) as e:
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert "was not written as it should be" in str(e.value)
    assert custom_of(folder) == original and scripts_of(folder) == ["customScripts.py"]


def test_where_the_old_file_cannot_be_put_back_the_place_of_the_copy_is_told_and_the_copy_stays(tmp_path, monkeypatch):
    original = b"x = 1\n"
    folder = make_olex2(tmp_path, custom=original)
    real = olex2.parses
    calls = []

    def parses(data):
        calls.append(data)
        return "SyntaxError: injected" if len(calls) == 3 else real(data)
    monkeypatch.setattr(olex2, "parses", parses)
    inject(monkeypatch, "put it back")
    with pytest.raises(olex2.Olex2Error) as e:
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    copy = folder / "etc" / "scripts" / ("customScripts.py" + olex2.BACKUP_SUFFIX)
    assert str(copy) in str(e.value) and "could not be put back" in str(e.value)
    assert copy.read_bytes() == original
    assert not any(name.endswith(olex2.RESTORE_SUFFIX) or name.endswith(olex2.NEW_SUFFIX) for name in scripts_of(folder))


def test_a_new_file_that_was_left_by_a_run_that_stopped_does_not_stop_the_next_one(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    (folder / "etc" / "scripts" / ("customScripts.py" + olex2.NEW_SUFFIX)).write_bytes(b"half")
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert olex2.find_block(custom_of(folder)) is not None
    assert not any(name.endswith(olex2.NEW_SUFFIX) for name in scripts_of(folder))


@pytest.mark.skipif(not hasattr(os, "symlink") or sys.platform == "win32", reason="needs links")
def test_a_customscripts_that_is_a_link_stays_a_link_and_its_target_is_what_changes(tmp_path):
    folder = make_olex2(tmp_path)
    target = tmp_path / "shared" / "my_scripts.py"
    target.parent.mkdir()
    target.write_bytes(b"x = 1\n")
    link = folder / olex2.CUSTOM_SCRIPTS
    link.symlink_to(target)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert link.is_symlink() and os.readlink(link) == str(target)
    assert olex2.find_block(target.read_bytes()) is not None and olex2.find_block(link.read_bytes()) is not None
    copy = target.parent / ("my_scripts.py" + olex2.BACKUP_SUFFIX)
    assert copy.read_bytes() == b"x = 1\n"
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert link.is_symlink() and target.read_bytes() == b"x = 1\n"


@pytest.mark.skipif(sys.platform == "win32", reason="the modes of a file are not those of Windows")
def test_the_mode_of_the_file_is_kept(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    path = folder / olex2.CUSTOM_SCRIPTS
    path.chmod(0o640)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert path.stat().st_mode & 0o777 == 0o640
    assert (path.with_name("customScripts.py" + olex2.BACKUP_SUFFIX)).stat().st_mode & 0o777 == 0o640


def test_a_file_that_cannot_be_removed_is_told_and_not_a_traceback(tmp_path, monkeypatch):
    folder = make_olex2(tmp_path)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    real = os.remove

    def remove(path, *args, **kwargs):
        if str(path).endswith("customScripts.py"):
            raise PermissionError(errno.EACCES, "held by another program")
        return real(path, *args, **kwargs)
    monkeypatch.setattr(os, "remove", remove)
    said = []
    assert olex2.command("remove", str(folder), say=said.append, platform="linux") == 1
    assert "cannot be removed" in "\n".join(said) and "held by another program" in "\n".join(said)


# ---- the part in Olex2: found by its own rule, whatever the system

@pytest.mark.parametrize("path", [
    r"C:\Users\someone\AppData\Local\takanawa\olex2", r'C:\path with "quotes"\and \\ slashes', "C:\\Users\\和田\\AppData\\Local",
    "D:\\temp\\\U0001F600\\x", "plain"])
def test_the_path_of_the_fallback_is_written_into_the_script_as_an_ascii_python_string(path):
    text = olex2.addon_text(path)
    assert text.isascii() and exe_of(text) == path


def run_part(monkeypatch, platform, **environment):
    """Run the part of customScripts.py as Olex2 would, on `platform`; the folders that went into sys.path."""
    for name in ("LOCALAPPDATA", "XDG_DATA_HOME"):
        monkeypatch.delenv(name, raising=False)
    for name, value in environment.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setattr(sys, "platform", platform)
    saved = list(sys.path)
    try:
        exec(olex2.block_text("\n"), {})
        return [os.path.normpath(p) for p in sys.path if p not in saved]          # (Windows: ~/x gives a mixed path)
    finally:
        sys.path[:] = saved
        sys.modules.pop("takanawa_olex2", None)


def put_the_script(directory):
    Path(directory).mkdir(parents=True)
    (Path(directory) / olex2.ADDON_NAME).write_text("LOADED = 1\n")


def test_the_part_is_ascii_python_3_8_with_a_try_and_no_path_in_it():
    text = olex2.block_text("\n")
    assert text.isascii()
    ast.parse(text, feature_version=(3, 8))
    assert "try:" in text and "except Exception:" in text and text.index("try:") < text.index("import takanawa_olex2")
    assert str(Path.home()) not in text and ":\\" not in text
    assert text == olex2.block_text("\n", "") and olex2.block_text("\r\n").count("\r\n") == len(olex2.BLOCK_LINES)
    assert all(len(line) < 100 for line in olex2.BLOCK_LINES)


def test_the_part_finds_the_script_of_the_user_on_each_system_by_the_rule_of_the_command(tmp_path, monkeypatch):
    home = str(tmp_path / "home")
    # Windows: %LOCALAPPDATA%\takanawa\olex2
    windows = tmp_path / "localappdata" / "takanawa" / "olex2"
    put_the_script(windows)
    environment = {"LOCALAPPDATA": str(tmp_path / "localappdata"), "HOME": home}
    assert run_part(monkeypatch, "win32", **environment) == [os.path.normpath(str(windows))]
    assert olex2.addon_directory(olex2.WINDOWS, environment) == str(windows)
    # macOS: ~/Library/Application Support/takanawa/olex2
    mac = tmp_path / "home" / "Library" / "Application Support" / "takanawa" / "olex2"
    put_the_script(mac)
    assert run_part(monkeypatch, "darwin", HOME=home) == [os.path.normpath(str(mac))]
    assert os.path.normpath(olex2.addon_directory(olex2.MACOS, {"HOME": home})) == os.path.normpath(str(mac))
    # Linux: $XDG_DATA_HOME/takanawa/olex2, else ~/.local/share/takanawa/olex2 (a relative XDG_DATA_HOME is not one)
    default = tmp_path / "home" / ".local" / "share" / "takanawa" / "olex2"
    put_the_script(default)
    assert run_part(monkeypatch, "linux", HOME=home) == [os.path.normpath(str(default))]
    assert olex2.addon_directory(olex2.LINUX, {"HOME": home}) == str(default)
    assert run_part(monkeypatch, "linux", HOME=home, XDG_DATA_HOME="relative/share") == [os.path.normpath(str(default))]
    assert olex2.addon_directory(olex2.LINUX, {"HOME": home, "XDG_DATA_HOME": "relative/share"}) == str(default)
    xdg = tmp_path / "xdg"
    put_the_script(xdg / "takanawa" / "olex2")
    assert run_part(monkeypatch, "linux", HOME=home, XDG_DATA_HOME=str(xdg)) == [os.path.normpath(str(xdg / "takanawa" / "olex2"))]
    assert olex2.addon_directory(olex2.LINUX, {"HOME": home, "XDG_DATA_HOME": str(xdg)}) == str(xdg / "takanawa" / "olex2")


def test_the_part_does_nothing_where_the_script_is_not_or_cannot_be_found(tmp_path, monkeypatch):
    home = str(tmp_path / "home")
    assert run_part(monkeypatch, "linux", HOME=home) == []                      # no such script: nothing happens
    assert run_part(monkeypatch, "win32", HOME=home) == []                      # no LOCALAPPDATA
    (tmp_path / "relative" / "takanawa" / "olex2").mkdir(parents=True)
    (tmp_path / "relative" / "takanawa" / "olex2" / olex2.ADDON_NAME).write_text("LOADED = 1\n")
    monkeypatch.chdir(tmp_path)
    assert run_part(monkeypatch, "win32", LOCALAPPDATA="relative") == []        # not a full path: not read from here
    assert "takanawa_olex2" not in sys.modules


def test_a_script_that_is_broken_does_not_stop_the_start_of_olex2(tmp_path, monkeypatch):
    directory = tmp_path / "xdg" / "takanawa" / "olex2"
    directory.mkdir(parents=True)
    (directory / olex2.ADDON_NAME).write_text("def (:\n")          # a SyntaxError is an Exception too
    assert run_part(monkeypatch, "linux", HOME=str(tmp_path / "home"), XDG_DATA_HOME=str(tmp_path / "xdg")) == [
        os.path.normpath(str(directory))]


# ---- finding Olex2

def test_olex2_is_found_in_the_folders_of_the_programs_all_of_them(tmp_path, monkeypatch):
    first = make_olex2(tmp_path / "Program Files", "Olex2-1.5")
    second = make_olex2(tmp_path / "Program Files", "Olex2-1.5-dev")
    third = make_olex2(tmp_path / "Program Files (x86)", "Olex2-1.3")
    make_olex2(tmp_path / "elsewhere", "My Olex2")                           # (not looked in: the user gives the folder)
    (tmp_path / "Program Files" / "Olex2-broken").mkdir()                   # no etc/scripts: not an Olex2
    (tmp_path / "Program Files" / "Other program").mkdir()
    monkeypatch.undo()
    environment = {"ProgramFiles": str(tmp_path / "Program Files"), "ProgramW6432": str(tmp_path / "Program Files"),
                   "ProgramFiles(x86)": str(tmp_path / "Program Files (x86)")}
    found = olex2.find_olex2(olex2.WINDOWS, environment)
    assert [Path(f) for f in found if "Program Files" in str(f)] == [first, second, third]


def test_a_folder_is_an_olex2_when_it_has_the_scripts_and_the_python_code_or_a_program_of_olex2(tmp_path):
    only_scripts = tmp_path / "a"
    (only_scripts / "etc" / "scripts").mkdir(parents=True)
    assert not olex2.is_olex2(str(only_scripts))                              # (any folder with these two names)
    assert not olex2.is_olex2(str(tmp_path / "missing"))
    (only_scripts / "util" / "pyUtil").mkdir(parents=True)
    assert olex2.is_olex2(str(only_scripts))
    for k, name in enumerate(olex2.OLEX2_PROGRAMS):
        folder = tmp_path / ("p%d" % k)
        (folder / "etc" / "scripts").mkdir(parents=True)
        assert not olex2.is_olex2(str(folder))
        (folder / name).write_bytes(b"x")
        assert olex2.is_olex2(str(folder)), name
    only_python = tmp_path / "b"
    (only_python / "util" / "pyUtil").mkdir(parents=True)
    assert not olex2.is_olex2(str(only_python))


def test_olex2_on_macos_is_the_folder_inside_the_application_and_is_found_in_the_applications(tmp_path, monkeypatch):
    home = tmp_path / "home"
    app = make_olex2(home / "Applications", "olex2.app/Contents/MacOS")
    other = make_olex2(tmp_path / "System-wide", "Olex2-1.5.app/Contents/MacOS")
    nothing = tmp_path / "home" / "Applications" / "Other.app" / "Contents" / "MacOS"
    nothing.mkdir(parents=True)
    monkeypatch.setattr(olex2, "MAC_FOLDERS", (str(tmp_path / "System-wide"),))
    found = olex2.find_olex2(olex2.MACOS, {"HOME": str(home)})
    assert [Path(f) for f in found] == [other, app]
    # the application itself, or the folder inside it, is what the user may give
    assert olex2.given_folder(str(app.parents[1]), olex2.MACOS) == str(app)
    assert olex2.given_folder(str(app), olex2.MACOS) == str(app)
    assert olex2.given_folder(str(app.parents[1]), olex2.LINUX) == str(app.parents[1])


def test_olex2_on_linux_is_the_folder_where_it_was_unpacked(tmp_path, monkeypatch):
    home = tmp_path / "home"
    in_home = make_olex2(home, "olex2")
    in_downloads = make_olex2(home / "Downloads", "olex2-1.5")
    make_olex2(tmp_path / "elsewhere", "my-olex")                       # (not looked in: the user gives the folder)
    system = make_olex2(tmp_path / "system", "olex2")
    monkeypatch.setattr(olex2, "LINUX_FOLDERS", (str(tmp_path / "system"),))
    (home / "olex2-data").mkdir()
    found = [Path(f) for f in olex2.find_olex2(olex2.LINUX, {"HOME": str(home)})]
    assert found == [in_home, in_downloads, system]


def test_a_folder_that_is_given_is_cleaned_and_made_a_full_path(tmp_path, monkeypatch):
    folder = make_olex2(tmp_path)
    assert olex2.given_folder(str(folder) + '"', olex2.WINDOWS) == str(folder)                # PowerShell's completion: ...\"
    assert olex2.given_folder(str(folder) + os.sep, olex2.WINDOWS) == str(folder)
    assert olex2.given_folder(' "%s" ' % folder, olex2.WINDOWS) == str(folder)
    monkeypatch.chdir(tmp_path)
    assert olex2.given_folder("Olex2-1.5", olex2.LINUX) == str(folder)
    assert olex2.given_folder(os.path.join("Olex2-1.5", "etc", ".."), olex2.LINUX) == str(folder)


# ---- the file of takanawa that is given to Olex2

def test_the_launcher_is_the_file_the_user_put_somewhere(tmp_path, exe, monkeypatch):
    assert olex2.launcher_path({"TAKANAWA_LAUNCHER": str(exe)}) == str(exe)
    assert olex2.launcher_path({"TAKANAWA_LAUNCHER": str(tmp_path / "gone.exe")}) is None
    assert olex2.launcher_path({"TAKANAWA_LAUNCHER": "takanawa"}) is None               # not a full path
    # without the launcher (pip, conda, the folder of the program, the sources: a script called takanawa, the program itself)
    # there is no file to hand over: Olex2 is told to use the one file
    monkeypatch.setattr(sys, "argv", [str(exe), "--setup-olex2"])
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert olex2.launcher_path({}) is None


def test_only_a_file_with_the_name_of_takanawa_is_given_to_olex2(tmp_path):
    def at(name):
        return str(tmp_path / name)
    assert olex2.fallback_path(at("takanawa"), olex2.LINUX) == at("takanawa")
    assert olex2.fallback_path(at("takanawa"), olex2.MACOS) == at("takanawa")
    assert olex2.fallback_path(at("takanawa.exe"), olex2.WINDOWS) == at("takanawa.exe")
    assert olex2.fallback_path(at("Takanawa.EXE"), olex2.WINDOWS) == at("Takanawa.EXE")
    assert olex2.fallback_path(at("Takanawa"), olex2.LINUX) is None
    for name in ("shelxl.exe", "xh.exe", "xl", "takanawa-0.4.0", "__main__.py"):
        assert olex2.fallback_path(at(name), olex2.WINDOWS) is None
        assert olex2.fallback_path(at(name), olex2.LINUX) is None
    assert olex2.fallback_path(at("takanawa.exe"), olex2.LINUX) is None            # (not the name of takanawa there)
    assert olex2.fallback_path(None, olex2.LINUX) is None


# ---- the two commands

@pytest.mark.parametrize("platform,system", SYSTEMS)
def test_setup_and_remove_of_a_folder_end_to_end_on_each_system(tmp_path, platform, system):
    old = ORIGINALS["crlf japanese"]
    folder = make_olex2(tmp_path, custom=old)
    exe = exe_for(tmp_path, system)
    environment = environment_of(tmp_path, exe, PATH=str(exe.parent))
    said = []
    code = olex2.command("setup", str(folder), say=said.append, environment=environment, platform=platform,
                         check_quarantine=lambda path: False)
    text = "\n".join(said)
    assert code == 0 and "Restart Olex2" in text and "shelxl" in text and "CIF" in text
    assert "takanawa is on your PATH" in text
    addon_dir = Path(olex2.addon_directory(system, environment))
    addon = addon_dir / olex2.ADDON_NAME
    assert addon.exists() and addon_dir.parts[-2:] == ("takanawa", "olex2")
    assert exe_of(addon.read_text()) == str(exe)
    assert olex2.find_block(custom_of(folder)) is not None
    assert str(tmp_path).encode() not in custom_of(folder)                          # no path in customScripts.py
    # again: the same, one part
    said.clear()
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform=platform,
                         check_quarantine=lambda path: False) == 0
    assert custom_of(folder).count(olex2.BEGIN.encode()) == 1 and "already" in "\n".join(said)
    # remove: the file as it was, the script and its folder gone, the settings warning told
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform=platform) == 0
    assert custom_of(folder) == old and not addon.exists() and not addon_dir.exists()
    assert ".phil" in "\n".join(said) and "Restart Olex2" in "\n".join(said)
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform=platform) == 0
    assert "was not in it" in "\n".join(said)


def test_the_script_and_the_part_of_two_users_do_not_meet(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    exe = exe_for(tmp_path, olex2.LINUX)
    homes = [tmp_path / "alice", tmp_path / "bob"]
    for home in homes:
        assert olex2.command("setup", str(folder), say=silent, environment=environment_of(tmp_path, exe, HOME=str(home)),
                             platform="linux") == 0
    assert custom_of(folder).count(olex2.BEGIN.encode()) == 1                        # one part, the same for both
    assert all((home / ".local" / "share" / "takanawa" / "olex2" / olex2.ADDON_NAME).is_file() for home in homes)


def test_takanawa_on_the_path_is_told_and_where_it_is_not_the_user_is_asked_to_put_it_there(tmp_path):
    folder = make_olex2(tmp_path)
    exe = exe_for(tmp_path, olex2.LINUX)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path, exe),
                         platform="linux") == 0                                      # registered; the exit code is 0
    text = "\n".join(said)
    assert "not found on your PATH" in text and "put it" in text and str(exe) in text
    assert text.index("Restart Olex2") > text.index("not found on your PATH")
    said.clear()
    environment = environment_of(tmp_path, exe, PATH=os.pathsep.join(["/nowhere", str(exe.parent)]))
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux") == 0
    assert "takanawa is on your PATH (%s)" % exe in "\n".join(said)
    # a file on the PATH that is not executable is not takanawa
    exe.chmod(0o644)
    said.clear()
    if sys.platform != "win32":
        olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux")
        assert "not found on your PATH" in "\n".join(said)


@pytest.mark.parametrize("platform,system", SYSTEMS)
def test_a_space_in_the_path_of_takanawa_is_told_where_olex2_hands_the_path_on_without_quotes(tmp_path, platform, system):
    # (Olex2 on macOS and Linux gives the program it found, as a full path, to the system without quotes)
    folder = make_olex2(tmp_path)
    place = tmp_path / "my programs"
    place.mkdir()
    exe = place / olex2.exe_name(system)
    exe.write_bytes(b"MZ")
    exe.chmod(0o755)
    for environment in (environment_of(tmp_path, exe),                                  # (the fallback only)
                        environment_of(tmp_path, exe, PATH=str(place))):                # (the one that the PATH has)
        said = []
        assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform=platform,
                             check_quarantine=lambda path: False) == 0
        text = "\n".join(said)
        assert ("%s has a space in its path" % exe in text) == (system != olex2.WINDOWS)
    clean = exe_for(tmp_path, system)
    said = []
    olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path, clean, PATH=str(clean.parent)),
                  platform=platform, check_quarantine=lambda path: False)
    assert "has a space in its path" not in "\n".join(said)


@pytest.mark.parametrize("platform,system", SYSTEMS)
def test_a_takanawa_that_is_not_the_one_file_is_told_that_olex2_needs_the_one_file(tmp_path, platform, system):
    # pip, conda, the folder of the program and the sources have no launcher to hand a file over; Olex2 starts a program with a
    # PYTHONHOME and a library path of its own, which a takanawa of Python does not stand
    folder = make_olex2(tmp_path)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path), platform=platform) == 0
    assert "not the one file of takanawa" in "\n".join(said) and "PYTHONHOME" in "\n".join(said)
    said.clear()
    exe = exe_for(tmp_path, system)
    olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path, exe), platform=platform)
    assert "one file" not in "\n".join(said)


def test_the_setup_works_without_a_known_file_of_takanawa_and_says_where_to_put_it(tmp_path):
    folder = make_olex2(tmp_path)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path), platform="linux") == 0
    assert "not found on your PATH" in "\n".join(said)
    addon = Path(olex2.addon_directory(olex2.LINUX, environment_of(tmp_path))) / olex2.ADDON_NAME
    assert exe_of(addon.read_text()) is None


@pytest.mark.parametrize("platform,system", SYSTEMS)
def test_a_file_of_another_name_is_registered_by_the_names_only_and_is_told(tmp_path, platform, system):
    # a takanawa that was renamed to start as shelxl.exe or xh.exe in a program that wants that name: the setup does not give
    # Olex2 its path (that name is another program's: Olex2 would start that one), and tells how to be found
    folder = make_olex2(tmp_path)
    exe = exe_for(tmp_path, system, name="shelxl.exe")
    said = []
    code = olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path, exe), platform=platform,
                         check_quarantine=lambda path: False)
    text = "\n".join(said)
    assert code == 0 and "shelxl.exe, not %s" % olex2.exe_name(system) in text and "Restart Olex2" in text
    addon = Path(olex2.addon_directory(system, environment_of(tmp_path))) / olex2.ADDON_NAME
    assert exe_of(addon.read_text()) is None


def test_nothing_found_and_a_folder_that_is_not_olex2_are_told(tmp_path):
    exe = exe_for(tmp_path, olex2.LINUX)
    environment = environment_of(tmp_path, exe)
    said = []
    assert olex2.command("setup", None, say=said.append, environment=environment, platform="linux", find=lambda: []) == 1
    assert "Give its folder" in "\n".join(said) and "--setup-olex2" in "\n".join(said)
    said.clear()
    (tmp_path / "plain" / "etc" / "scripts").mkdir(parents=True)                       # (the scripts folder alone)
    assert olex2.command("setup", str(tmp_path / "plain"), say=said.append, environment=environment, platform="linux") == 1
    assert "does not look like an Olex2" in "\n".join(said)
    assert not (tmp_path / "home" / ".local").exists()                                  # nothing was written


@pytest.mark.parametrize("platform", ["win32", "darwin", "linux"])
def test_the_commands_look_for_olex2_where_the_system_keeps_it(tmp_path, monkeypatch, platform):
    exe = exe_for(tmp_path, olex2.system_of(platform))
    environment = environment_of(tmp_path, exe)
    said = []
    assert olex2.command("setup", None, say=said.append, environment=environment, platform=platform) == 1
    assert "No Olex2 was found" in said[0] and "--setup-olex2" in said[0]
    assert {"win32": "Olex2-1.5", "darwin": "olex2.app", "linux": "/path/to/olex2"}[platform] in said[0]
    assert not (tmp_path / "local").exists() and not (tmp_path / "home" / ".local").exists()


def test_a_file_that_is_broken_is_told_and_the_other_olex2_are_done(tmp_path):
    bad, good = make_olex2(tmp_path, "Olex2-1.5", b"def (:\n"), make_olex2(tmp_path, "Olex2-1.4", b"x = 1\n")
    said = []
    code = olex2.command("setup", None, say=said.append, environment=environment_of(tmp_path, exe_for(tmp_path, olex2.LINUX)),
                         platform="linux", find=lambda: [str(bad), str(good)])
    assert code == 1 and "Python 3.8" in "\n".join(said)
    assert custom_of(bad) == b"def (:\n" and olex2.find_block(custom_of(good)) is not None
    assert "Restart Olex2" not in "\n".join(said)


def test_a_part_that_is_not_in_order_ends_the_command_with_1_for_the_folder_and_goes_on_with_the_others(tmp_path):
    data = broken_files()["the end mark is gone"]
    bad, good = make_olex2(tmp_path, "Olex2-1.5", data), make_olex2(tmp_path, "Olex2-1.4", b"x = 1\n")
    for action in ("setup", "remove"):
        said = []
        code = olex2.command(action, None, say=said.append, environment=environment_of(tmp_path), platform="linux",
                             find=lambda: [str(bad), str(good)])
        assert code == 1 and custom_of(bad) == data and "line 2" in "\n".join(said)
        assert "Restart Olex2" not in "\n".join(said)
    assert custom_of(good) == b"x = 1\n"                                 # (set up, then taken out)


def test_the_script_goes_with_the_last_part_that_imports_it(tmp_path):
    one, two = make_olex2(tmp_path, "Olex2-1.5", b"a = 1\n"), make_olex2(tmp_path, "Olex2-1.4", b"b = 2\n")
    environment = environment_of(tmp_path, exe_for(tmp_path, olex2.LINUX))
    find = lambda: [str(one), str(two)]
    assert olex2.command("setup", None, say=silent, environment=environment, platform="linux", find=find) == 0
    assert olex2.find_block(custom_of(one)) and olex2.find_block(custom_of(two))
    addon = Path(olex2.addon_directory(olex2.LINUX, environment)) / olex2.ADDON_NAME
    said = []
    assert olex2.command("remove", str(one), say=said.append, environment=environment, platform="linux", find=find) == 0
    assert olex2.find_block(custom_of(one)) is None and olex2.find_block(custom_of(two)) and addon.exists()
    assert "stays" in "\n".join(said)
    assert olex2.command("remove", None, say=silent, environment=environment, platform="linux", find=find) == 0
    assert custom_of(two) == b"b = 2\n" and not addon.exists()
    # a part that is not in order in another Olex2 keeps the script too (it may still import it)
    (two / olex2.CUSTOM_SCRIPTS).write_bytes(broken_files()["only the begin mark"])
    assert olex2.command("setup", str(one), say=silent, environment=environment, platform="linux", find=find) == 0
    assert olex2.command("remove", str(one), say=silent, environment=environment, platform="linux", find=find) == 0
    assert addon.exists()


# ---- macOS

def test_a_signed_application_is_not_changed_on_macos_and_the_reason_is_told(tmp_path):
    folder = make_olex2(tmp_path, "olex2.app/Contents/MacOS", b"x = 1\n")
    (tmp_path / "olex2.app" / "Contents" / "_CodeSignature").mkdir()
    environment = environment_of(tmp_path, exe_for(tmp_path, olex2.MACOS))
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="darwin") == 1
    text = "\n".join(said)
    assert "signed" in text and "signature" in text and "leaves it as it is" in text and "docs/findings/olex2.md" in text
    assert custom_of(folder) == b"x = 1\n" and scripts_of(folder) == ["customScripts.py"]
    # the script that the part imports is written all the same (by the user, before anything else): the part is added by hand
    assert (Path(olex2.addon_directory(olex2.MACOS, environment)) / olex2.ADDON_NAME).is_file()
    # taking out: where the part is not in the file there is nothing to do (0); where it is, the lines to delete by hand are
    # told (1) and the file is as it was
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="darwin") == 0
    assert "was not in it" in "\n".join(said) and custom_of(folder) == b"x = 1\n"
    by_hand = b"first = 1\n" + olex2.block_text("\n").encode() + b"last = 2\n"
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(by_hand)
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="darwin") == 1
    text = "\n".join(said)
    first, last = 2, 1 + len(olex2.BLOCK_LINES)
    assert "lines %d to %d" % (first, last) in text and "Contents/_CodeSignature" in text and "Restart" not in text
    lines = by_hand.splitlines()
    assert lines[first - 1].decode() == olex2.BEGIN and lines[last - 1].decode() == olex2.END
    assert custom_of(folder) == by_hand and scripts_of(folder) == ["customScripts.py"]
    # a part that is not in order is told by its line, as anywhere
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(broken_files()["the end mark is gone"])
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="darwin") == 1
    assert "line 2" in "\n".join(said)
    # an application without a signature (the zip of olex2.org has none) is changed; the same folder is not "signed" elsewhere
    unsigned = make_olex2(tmp_path / "other", "olex2.app/Contents/MacOS", b"x = 1\n")
    assert olex2.command("setup", str(unsigned), say=silent, environment=environment, platform="darwin") == 0
    assert olex2.find_block(custom_of(unsigned)) is not None
    signed_like = make_olex2(tmp_path / "linux", "olex2", b"x = 1\n")
    (tmp_path / "linux" / "x.app").mkdir()
    assert olex2.command("setup", str(signed_like), say=silent, environment=environment, platform="linux") == 0


def test_a_downloaded_takanawa_is_told_to_lose_its_mark_on_macos_only(tmp_path):
    folder = make_olex2(tmp_path)
    exe = exe_for(tmp_path, olex2.MACOS)
    environment = environment_of(tmp_path, exe)
    said = []
    olex2.command("setup", str(folder), say=said.append, environment=environment, platform="darwin",
                  check_quarantine=lambda path: True)
    text = "\n".join(said)
    assert "com.apple.quarantine" in text and "xattr -d com.apple.quarantine %s" % shlex.quote(str(exe)) in text
    said.clear()
    olex2.command("setup", str(folder), say=said.append, environment=environment, platform="darwin",
                  check_quarantine=lambda path: False)
    assert "quarantine" not in "\n".join(said)
    said.clear()
    olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux",
                  check_quarantine=lambda path: True)
    assert "quarantine" not in "\n".join(said)                                          # (not looked at)


@pytest.mark.skipif(sys.platform != "darwin", reason="xattr is the tool of macOS")
def test_the_quarantine_mark_is_read_with_xattr(tmp_path):
    path = tmp_path / "file"
    path.write_bytes(b"x")
    assert olex2.quarantined(str(path)) is False
    subprocess.run(["/usr/bin/xattr", "-w", "com.apple.quarantine", "0081;00000000;Safari;", str(path)], check=True)
    assert olex2.quarantined(str(path)) is True


# ---- where it cannot write: Linux and macOS give the line to run, Windows asks (UAC)

def deny_the_writing(monkeypatch, only=None):
    real = olex2.write_new_file

    def write_new_file(path, data, *args, **kwargs):
        if only is None or str(only) in str(path):
            raise PermissionError(errno.EACCES, "Permission denied")
        return real(path, data, *args, **kwargs)
    monkeypatch.setattr(olex2, "write_new_file", write_new_file)


@pytest.mark.parametrize("platform", ["linux", "darwin"])
def test_where_it_cannot_write_it_gives_the_line_with_sudo_and_does_not_start_itself_again(tmp_path, monkeypatch, platform):
    folder = make_olex2(tmp_path / "opt folder", "olex2", b"x = 1\n")
    exe = exe_for(tmp_path, olex2.system_of(platform))
    environment = environment_of(tmp_path, exe)
    with monkeypatch.context() as patch:
        deny_the_writing(patch)
        started = []
        said = []
        code = olex2.command("setup", str(folder), say=said.append, environment=environment, platform=platform,
                             elevate=lambda arguments: started.append(arguments) or (0, None))
    text = "\n".join(said)
    assert code == 1 and not started and "Restart Olex2" not in text
    assert "sudo %s --setup-olex2 %s" % (shlex.quote(str(exe)), shlex.quote(str(folder))) in text
    assert "Permission denied" in text
    assert ("App Management" in text) == (platform == "darwin")
    assert custom_of(folder) == b"x = 1\n" and scripts_of(folder) == ["customScripts.py"]
    # the part is there (put by someone with the rights); taking it out is the same
    assert olex2.command("setup", str(folder), say=silent, environment=environment, platform=platform) == 0
    said.clear()
    with monkeypatch.context() as patch:
        deny_the_writing(patch)
        assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform=platform) == 1
    assert "sudo %s --remove-olex2" % shlex.quote(str(exe)) in "\n".join(said)
    assert olex2.find_block(custom_of(folder)) is not None


@pytest.mark.parametrize("platform", ["linux", "darwin"])
def test_the_script_is_written_by_the_user_before_the_line_with_sudo_is_told(tmp_path, monkeypatch, platform):
    folder = make_olex2(tmp_path / "opt folder", "olex2", b"x = 1\n")
    exe = exe_for(tmp_path, olex2.system_of(platform))
    environment = environment_of(tmp_path, exe)
    addon = Path(olex2.addon_directory(olex2.system_of(platform), environment)) / olex2.ADDON_NAME
    deny_the_writing(monkeypatch, only=folder)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform=platform) == 1
    assert "sudo" in "\n".join(said) and addon.is_file() and exe_of(addon.read_text()) == str(exe)
    assert custom_of(folder) == b"x = 1\n"


def as_root_for(monkeypatch, user="alice"):
    """What sudo makes of the process: the rights of root, SUDO_USER, and the home folder of root."""
    monkeypatch.setattr(os, "geteuid", lambda: 0, raising=False)
    monkeypatch.setenv("SUDO_USER", user)


@pytest.mark.parametrize("platform", ["linux", "darwin"])
def test_what_runs_under_sudo_writes_customscripts_and_nothing_else_and_says_what_to_do(tmp_path, monkeypatch, platform):
    system = olex2.system_of(platform)
    folder = make_olex2(tmp_path / "opt", "olex2", b"x = 1\n")
    exe = exe_for(tmp_path, system)
    root_home = tmp_path / "root-home"
    environment = environment_of(tmp_path, exe, HOME=str(root_home), SUDO_USER="alice", XDG_DATA_HOME=str(root_home / "share"))
    monkeypatch.setattr(os, "geteuid", lambda: 0, raising=False)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform=platform) == 0
    text = "\n".join(said)
    assert olex2.find_block(custom_of(folder)) is not None
    assert not root_home.exists()                                     # nothing is written to the home folder of root
    line = "%s --setup-olex2 %s" % (shlex.quote(str(exe)), shlex.quote(str(folder)))
    assert "under sudo" in text and "without sudo" in text and text.split("done that yet:  ")[1].splitlines()[0] == line
    assert "takanawa is on your PATH" not in text and "not found on your PATH" not in text      # (the PATH of sudo is not the user's)
    # taking out is the same: the part only; the script is the user's to take away
    monkeypatch.undo()                                                # (the line that was told, run by the user: the script)
    user = environment_of(tmp_path, exe)
    assert olex2.command("setup", shlex.split(line)[2], say=silent, environment=user, platform=platform) == 0
    addon = Path(olex2.addon_directory(system, user)) / olex2.ADDON_NAME
    assert addon.is_file()
    said.clear()
    monkeypatch.setattr(os, "geteuid", lambda: 0, raising=False)
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform=platform) == 0
    assert olex2.find_block(custom_of(folder)) is None and addon.is_file() and not root_home.exists()
    assert "without sudo, now that the part is out" in "\n".join(said) and "--remove-olex2 %s" % shlex.quote(str(folder)) in "\n".join(said)
    said.clear()
    monkeypatch.undo()                                                # and without sudo it is taken away
    assert olex2.command("remove", str(folder), say=said.append, environment=user, platform=platform) == 0
    assert not addon.exists()


@pytest.mark.skipif(sys.platform == "win32", reason="the owner of a file is not that of Windows")
def test_what_root_writes_keeps_the_owner_of_customscripts(tmp_path, monkeypatch):
    """With sudo the new file and the copy are root's until they are given to the owner of the old one: a file with the mode 600 of
    root is one that Olex2 cannot read."""
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    path = folder / olex2.CUSTOM_SCRIPTS
    path.chmod(0o600)
    owner = (path.stat().st_uid, path.stat().st_gid)
    given = []
    monkeypatch.setattr(os, "fchown", lambda handle, uid, gid: given.append((uid, gid)))
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert given == []                                                # (a user's own file: nothing to give)
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    path.write_bytes(b"y = 2\n")                                       # (not the file that the first copy holds: a new copy)
    path.chmod(0o600)
    as_root_for(monkeypatch)
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert given == [owner, owner]
    assert path.stat().st_mode & 0o777 == 0o600


@pytest.mark.skipif(sys.platform == "win32", reason="the owner of a file is not that of Windows")
def test_a_customscripts_that_root_makes_can_be_read_whatever_the_umask(tmp_path, monkeypatch):
    """Olex2 catches only an ImportError at its import: a file of root with the mode 600 would stop its start."""
    folder = make_olex2(tmp_path)
    path = folder / olex2.CUSTOM_SCRIPTS
    owner = (path.parent.stat().st_uid, path.parent.stat().st_gid)
    as_root_for(monkeypatch)
    given = []
    monkeypatch.setattr(os, "fchown", lambda handle, uid, gid: given.append((uid, gid)))
    before = os.umask(0o077)
    try:
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    finally:
        os.umask(before)
    assert given == [owner] and path.stat().st_mode & 0o777 == 0o644


@pytest.mark.skipif(sys.platform == "win32", reason="the owner of a file is not that of Windows")
def test_what_root_cannot_write_is_told_without_the_line_with_sudo(tmp_path, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    environment = environment_of(tmp_path, exe_for(tmp_path, olex2.LINUX), SUDO_USER="alice")
    as_root_for(monkeypatch)

    def refused(handle, uid, gid):
        raise PermissionError(errno.EPERM, "Operation not permitted")
    monkeypatch.setattr(os, "fchown", refused)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux") == 1
    text = "\n".join(said)
    assert "not even as root" in text and "sudo " not in text
    assert custom_of(folder) == b"x = 1\n" and scripts_of(folder) == ["customScripts.py"]


def test_only_root_that_came_by_sudo_is_under_sudo(monkeypatch):
    environment = {"SUDO_USER": "alice"}
    monkeypatch.setattr(os, "geteuid", lambda: 1000, raising=False)
    assert olex2.under_sudo(environment) is False                     # (SUDO_USER left over in the environment of a user)
    monkeypatch.setattr(os, "geteuid", lambda: 0, raising=False)
    assert olex2.under_sudo(environment) is True
    assert olex2.under_sudo({}) is False and olex2.under_sudo({"SUDO_USER": "root"}) is False   # (root's own session)
    assert olex2.under_sudo({"SUDO_USER": ""}) is False


@pytest.mark.skipif(sys.platform == "win32", reason="the modes of a file are not those of Windows")
def test_the_copy_and_the_file_put_back_have_the_mode_of_the_old_one(tmp_path, monkeypatch):
    original = b"x = 1\n"
    folder = make_olex2(tmp_path, custom=original)
    path = folder / olex2.CUSTOM_SCRIPTS
    path.chmod(0o604)
    real = olex2.parses
    calls = []

    def parses(data):
        calls.append(data)
        return "SyntaxError: injected" if len(calls) == 3 else real(data)
    monkeypatch.setattr(olex2, "parses", parses)
    with pytest.raises(olex2.Olex2Error):
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert path.read_bytes() == original and path.stat().st_mode & 0o777 == 0o604        # (put back, not as umask has it)


def test_where_it_cannot_write_on_windows_it_starts_again_as_an_administrator_and_tells_what_that_did(tmp_path, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    exe = exe_for(tmp_path, olex2.WINDOWS)
    environment = environment_of(tmp_path, exe)
    state = {"admin": False}
    real = olex2.write_new_file

    def write_new_file(path, data, *args, **kwargs):
        if not state["admin"]:
            raise PermissionError(errno.EACCES, "denied")
        return real(path, data, *args, **kwargs)
    monkeypatch.setattr(olex2, "write_new_file", write_new_file)
    monkeypatch.setattr(olex2, "is_administrator", lambda: False)
    calls = []

    def elevate(arguments):
        calls.append(arguments)
        state["admin"] = True
        # what the program does that is started again: the arguments are read by the command line
        assert cli._olex2(arguments) == 0
        return 0, None
    said = []
    code = olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32", elevate=elevate)
    assert code == 0 and olex2.find_block(custom_of(folder)) is not None
    # the arguments carry the folders and nothing else: no folder of the user's, no file for a report
    assert calls == [["--setup-olex2", "--elevated", str(folder)]]
    text = "\n".join(said)
    assert "administrator" in text and "takanawa added (done with the rights of an administrator)" in text
    assert "Restart Olex2" in text
    # the script was written by the user, before: not by the one with the rights
    assert (Path(olex2.addon_directory(olex2.WINDOWS, environment)) / olex2.ADDON_NAME).is_file()
    # the same for remove
    state["admin"] = False
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="win32", elevate=elevate) == 0
    assert olex2.find_block(custom_of(folder)) is None and calls[-1] == ["--remove-olex2", "--elevated", str(folder)]


def test_the_part_that_has_the_rights_checks_what_it_is_given(tmp_path, monkeypatch):
    good = make_olex2(tmp_path, "Olex2-1.5", b"x = 1\n")
    plain = tmp_path / "plain"
    plain.mkdir()
    monkeypatch.chdir(tmp_path)
    # a folder that is not a full path or not an Olex2 is not touched (the exit code is 1)
    for given in (str(plain), "Olex2-1.5", str(tmp_path / "gone")):
        assert olex2.elevated_command("setup", [given], olex2.WINDOWS) == 1
    assert not (plain / "etc").exists() and custom_of(good) == b"x = 1\n"
    assert olex2.elevated_command("setup", [str(good)], olex2.WINDOWS) == 0 and olex2.find_block(custom_of(good)) is not None
    assert olex2.elevated_command("remove", [str(good)], olex2.WINDOWS) == 0 and custom_of(good) == b"x = 1\n"
    # through the command line
    assert cli.main(["--setup-olex2", "--elevated", str(plain)]) == 1
    assert cli.main(["--remove-olex2", "--elevated", str(good)]) == 0


def test_the_question_of_windows_answered_no_changes_nothing_and_says_so(tmp_path, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    deny_the_writing(monkeypatch)
    monkeypatch.setattr(olex2, "is_administrator", lambda: False)
    said = []
    code = olex2.command("setup", str(folder), say=said.append, environment=environment_of(tmp_path, exe_for(tmp_path, olex2.WINDOWS)),
                         platform="win32", elevate=lambda arguments: (None, "cancelled"))
    assert code == 1 and "answered no" in "\n".join(said) and "nothing of" in "\n".join(said)
    assert custom_of(folder) == b"x = 1\n" and scripts_of(folder) == ["customScripts.py"]
    assert "Restart Olex2" not in "\n".join(said)


def test_an_administrator_that_cannot_write_either_says_why_for_each_folder(tmp_path, monkeypatch):
    one, two = make_olex2(tmp_path, "Olex2-1.5", b"x = 1\n"), make_olex2(tmp_path, "Olex2-1.4", b"y = 2\n")
    deny_the_writing(monkeypatch)
    monkeypatch.setattr(olex2, "is_administrator", lambda: True)
    said = []
    code = olex2.command("setup", None, say=said.append, environment=environment_of(tmp_path, exe_for(tmp_path, olex2.WINDOWS)),
                         platform="win32", find=lambda: [str(one), str(two)])
    assert code == 1
    for folder in (one, two):
        lines = [line for line in said if str(folder) in line and "not even as an administrator" in line]
        assert len(lines) == 1 and "Permission denied" in lines[0]


def test_one_folder_that_stays_unwritten_is_named_with_its_reason_and_the_other_is_done(tmp_path, monkeypatch):
    held, free = make_olex2(tmp_path, "Olex2-1.5", b"x = 1\n"), make_olex2(tmp_path, "Olex2-1.4", b"y = 2\n")
    state = {"admin": False}
    real = olex2.write_new_file

    def write_new_file(path, data, *args, **kwargs):
        if not state["admin"] or "Olex2-1.5" in str(path):
            raise PermissionError(errno.EACCES, "denied")
        return real(path, data, *args, **kwargs)
    monkeypatch.setattr(olex2, "write_new_file", write_new_file)
    monkeypatch.setattr(olex2, "is_administrator", lambda: False)

    def elevate(arguments):
        state["admin"] = True
        return cli._olex2(arguments), None
    said = []
    code = olex2.command("setup", None, say=said.append, environment=environment_of(tmp_path, exe_for(tmp_path, olex2.WINDOWS)),
                         platform="win32", elevate=elevate, find=lambda: [str(held), str(free)])
    text = "\n".join(said)
    assert code == 1 and custom_of(held) == b"x = 1\n" and olex2.find_block(custom_of(free)) is not None
    assert "%s: not changed, even with the rights of an administrator" % held in text and "read-only" in text
    assert "%s: takanawa added (done with the rights of an administrator)" % free in text
    assert "Restart Olex2" not in text


def test_a_run_with_the_rights_whose_handle_is_not_given_is_judged_by_the_file_it_leaves(tmp_path, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    state = {"admin": False}
    real = olex2.write_new_file

    def write_new_file(path, data, *args, **kwargs):
        if not state["admin"]:
            raise PermissionError(errno.EACCES, "denied")
        return real(path, data, *args, **kwargs)
    monkeypatch.setattr(olex2, "write_new_file", write_new_file)
    monkeypatch.setattr(olex2, "is_administrator", lambda: False)
    environment = environment_of(tmp_path, exe_for(tmp_path, olex2.WINDOWS))

    def elevate_that_did(arguments):
        state["admin"] = True
        cli._olex2(arguments)
        return None, "no handle"
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32",
                         elevate=elevate_that_did) == 0
    assert "done with the rights of an administrator" in "\n".join(said)
    olex2.take_out_folder(str(folder), silent, olex2.WINDOWS)
    state["admin"] = False
    said.clear()
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32",
                         elevate=lambda arguments: (None, "no handle")) == 1
    assert "did not tell whether it was done" in "\n".join(said) and custom_of(folder) == b"x = 1\n"
    # an exit code that says failure is not covered by a file that looks right
    def elevate_that_failed(arguments):
        state["admin"] = True
        cli._olex2(arguments)
        return 1, None
    said.clear()
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32",
                         elevate=elevate_that_failed) == 1


def test_a_real_run_with_the_rights_is_not_tried_here():
    # (the call of ShellExecuteExW needs Windows and a person to answer the question: the owner's steps in docs/findings/olex2.md)
    assert callable(olex2.run_as_administrator)
    source = Path(olex2.__file__).read_text(encoding="utf-8")
    assert "use_last_error=True" in source and "get_last_error" in source and "GetLastError()" not in source


# ---- the command line

@pytest.mark.parametrize("argv", [
    ["--setup-olex2", "x", "y"], ["--setup-olex2", "-t2"], ["--setup-olex2", "x", "-t2"], ["x", "--setup-olex2"],
    ["--remove-olex2", "--setup-olex2"], ["-t2", "--remove-olex2"], ["--remove-olex2", "a", "b"], ["--setup-olex2", "--setup-olex2"],
    ["--setup-olex2", "--elevated"],
])
def test_the_olex2_commands_stand_alone_or_the_usage_comes_with_the_exit_code_1(argv, capsys):
    assert cli.main(argv) == 1
    out = capsys.readouterr().out
    assert "usage: takanawa name" in out and "--setup-olex2" in out and "--remove-olex2" in out


def test_the_usage_has_a_line_for_each_command(capsys):
    assert cli.main([]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert sum("takanawa --setup-olex2" in line for line in lines) == 1
    assert sum("takanawa --remove-olex2" in line for line in lines) == 1
    assert "Windows" not in "\n".join(lines)


def test_the_commands_work_through_the_command_line_on_every_system(tmp_path, capsys, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    assert cli.main(["--setup-olex2", str(folder)]) == 0
    assert "Restart Olex2" in capsys.readouterr().out and olex2.find_block(custom_of(folder)) is not None
    assert cli.main(["--remove-olex2", str(folder)]) == 0
    assert custom_of(folder) == b"x = 1\n"
    assert cli.main(["--remove-olex2", str(tmp_path / "plain")]) == 1
    assert "does not look like an Olex2" in capsys.readouterr().out


def test_the_commands_do_not_load_the_calculation(tmp_path):
    # (a folder that is not an Olex2: nothing of the computer is read or written)
    code = ("import sys\nfrom takanawa import cli\ncli.main(['--setup-olex2', %r]); cli.main(['--remove-olex2', %r])\n"
            "bad = [m for m in sys.modules if m.split('.')[0] in ('cctbx', 'smtbx', 'iotbx', 'scitbx', 'numpy', 'libtbx')]\n"
            "print('LOADED', bad)\n") % (str(tmp_path / "x"), str(tmp_path / "y"))
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                            env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[2] / "src")})
    assert "LOADED []" in result.stdout, result.stdout + result.stderr


def test_the_part_in_the_findings_is_the_part_that_the_command_writes():
    # the lines that a user is told to add by hand (a signed macOS application: the command does not write there)
    text = (Path(__file__).resolve().parents[2] / "docs" / "findings" / "olex2.md").read_text(encoding="utf-8")
    assert olex2.block_text("\n") in text
