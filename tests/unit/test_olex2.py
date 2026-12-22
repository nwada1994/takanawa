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

from takanawa import cli, olex2

JAPANESE = "# 日本語のコメント: 結晶構造\nname = '結晶'\n"
SYSTEMS = [("win32", olex2.WINDOWS), ("darwin", olex2.MACOS), ("linux", olex2.LINUX)]


def make_olex2(base, name="Olex2-1.5", custom=None):
    """An Olex2 folder; `custom` the bytes of customScripts.py (None: the file is not there)."""
    folder = Path(base) / name
    (folder / "etc" / "scripts").mkdir(parents=True)
    (folder / "util" / "pyUtil").mkdir(parents=True)
    if custom is not None:
        (folder / olex2.CUSTOM_SCRIPTS).write_bytes(custom)
    return folder


def custom_of(folder):
    return (Path(folder) / olex2.CUSTOM_SCRIPTS).read_bytes()


def scripts_of(folder):
    return sorted(os.listdir(Path(folder) / "etc" / "scripts"))


def silent(text):
    return None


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
    "cp932 japanese": JAPANESE.encode("cp932"),
    "crlf japanese": JAPANESE.replace("\n", "\r\n").encode("cp932"),
    "bom": b"\xef\xbb\xbfx = 1\n",
    "mixed line ends": b"a = 1\r\nb = 2\nc = 3\r\n",
    "mixed with cr": b"a = 1\rb = 2\rc = 3\r\nd = 4\n",
    "indented end": b"if True:\n    y = 2\n",
    "tabs and a docstring": b'"""doc"""\n\ndef f():\n\treturn 1\n',
    "blank lines at the end": b"x = 1\n\n\n",
}


@pytest.fixture(autouse=True)
def nothing_of_the_computer(tmp_path, monkeypatch):
    """The home folder, the data folders and the fixed places of the programs are under tmp_path, and nothing of takanawa's
    own environment is inherited."""
    home = tmp_path / "home"
    home.mkdir()
    for name in ("HOME", "USERPROFILE"):
        monkeypatch.setenv(name, str(home))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "localappdata"))
    for name in ("XDG_DATA_HOME", "OLEX2_DIR", "SUDO_USER", "TAKANAWA_LAUNCHER"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("PATH", str(tmp_path / "empty-path"))
    monkeypatch.setattr(olex2, "MAC_FOLDERS", ())
    monkeypatch.setattr(olex2, "LINUX_FOLDERS", ())
    monkeypatch.setattr(olex2, "registry_locations", lambda: [])
    monkeypatch.setattr(olex2, "program_folders", lambda environment: [])
    yield
    sys.modules.pop("takanawa_olex2", None)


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
    for name, text in (("broken", b"def (:\n"), ("newer python", b"match x:\n    case 1:\n        pass\n"),
                       ("unterminated", b"x = (1,\n")):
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
    "D:\\temp\\\U0001F600\\x", "plain", ""])
def test_a_path_is_written_as_an_ascii_python_string(path):
    text = olex2.literal(path)
    assert text.isascii() and ast.literal_eval(text) == path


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


# ---- the script, with fakes of what Olex2 gives it

class Method:
    def __init__(self, name):
        self.name = name


class Program:
    def __init__(self, name, program_type, execs=None, phil_entry_name=None, author=None, reference=None):
        self.name, self.program_type, self.execs = name, program_type, execs
        self.phil_entry_name, self.methods = phil_entry_name, {}

    def addMethod(self, method):
        self.methods[method.name] = method


class Dictionary:
    def __init__(self):
        self.programs = {}

    def addProgram(self, program):
        self.programs[program.name] = program


class Word:
    def __init__(self, value):
        self.value = value


def fakes(monkeypatch):
    """The modules the script imports, as small as the script needs them; returns the pieces to look at."""
    shelxl = Program("ShelXL", "refinement", ["shelxl.exe", "shelxl"], "ShelXL")
    shelxl.addMethod(Method("Least Squares"))
    shelxl.addMethod(Method("CGLS"))
    dictionary = Dictionary()
    dictionary.programs["ShelXL"] = shelxl
    words = [Word("*XL"), Word("ShelXL"), Word("olex2.refine")]
    definition = types.SimpleNamespace(words=words)
    master = types.SimpleNamespace(get_without_substitution=lambda path: [definition] if path == "snum.refinement.program" else [])
    olx = types.ModuleType("olx")
    olx.phil_handler = types.SimpleNamespace(master_phil=master)
    olexex = types.ModuleType("olexex")
    olexex.which_program = lambda prg: None
    olexex.available_refinement_programs = ["ShelXL", "olex2.refine"]
    external = types.ModuleType("ExternalPrgParameters")
    external.Program = Program
    external.get_program_dictionaries = lambda: ({"solution": 1}, dictionary)
    libtbx = types.ModuleType("libtbx")
    phil = types.ModuleType("libtbx.phil")
    phil.tokenizer = types.SimpleNamespace(word=lambda value: Word(value))
    libtbx.phil = phil
    for name, module in (("olx", olx), ("olexex", olexex), ("ExternalPrgParameters", external), ("libtbx", libtbx),
                         ("libtbx.phil", phil)):
        monkeypatch.setitem(sys.modules, name, module)
    return types.SimpleNamespace(dictionary=dictionary, words=words, olexex=olexex, shelxl=shelxl, olx=olx)


def olex2_which_program(prg, path):
    """What `olexex.which_program` of Olex2 1.5 does with a Program (read in the source of Olex2; `olx.file.Which` returns a full
    path as it is, and else looks in the PATH): the first of its execs that is a file."""
    def which(item):
        if os.path.isabs(item):
            return item
        for folder in path.split(os.pathsep):
            if folder and os.path.isfile(os.path.join(folder, item)):
                return os.path.join(folder, item)
        return ""
    for item in prg.execs:
        found = which(item)
        if found and os.path.isfile(found):
            return found
    return None


def exe_of(addon_source):
    """The fallback that a script has written in it (EXE = ...)."""
    tree = ast.parse(addon_source, feature_version=(3, 8))
    return [ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign) and n.targets[0].id == "EXE"][0]


def load_addon(tmp_path, exe):
    """The script as `--setup-olex2` writes it, imported as Olex2 would import it (from its folder)."""
    folder = tmp_path / "addon"
    folder.mkdir(exist_ok=True)
    olex2.write_addon(str(folder), None if exe is None else str(exe))
    saved = list(sys.path)
    sys.path.insert(0, str(folder))
    sys.modules.pop("takanawa_olex2", None)
    try:
        import takanawa_olex2
        return takanawa_olex2, folder
    finally:
        sys.path[:] = saved


@pytest.fixture
def exe(tmp_path):
    path = tmp_path / "Downloads" / "takanawa"
    path.parent.mkdir()
    path.write_bytes(b"MZ")
    path.chmod(0o755)
    return path


def test_the_script_is_ascii_python_3_8_and_has_the_path_of_the_fallback_or_none():
    for exe_path in (r"C:\Users\x\Downloads\takanawa.exe", "C:\\Users\\和田\\ダウンロード\\takanawa.exe", "/home/x/y z/takanawa"):
        text = olex2.addon_text(exe_path)
        assert text.isascii()
        assert exe_of(text) == exe_path
    assert exe_of(olex2.addon_text(None)) is None


def test_the_script_does_what_it_has_to_and_nothing_else(tmp_path, monkeypatch, exe):
    pieces = fakes(monkeypatch)
    original_which = pieces.olexex.which_program
    monkeypatch.setenv("PATH", os.pathsep.join(["a-folder", "an-other"]))
    module, folder = load_addon(tmp_path, exe)
    # 1. the program in the dictionary of the refinement programs, with the methods of ShelXL (as copies); its names are those
    #    of shelxl (takanawa.exe, takanawa), and the full path of the file that ran the setup is the last
    program = pieces.dictionary.programs["takanawa"]
    assert program.program_type == "refinement" and program.phil_entry_name == "XLMP"
    assert program.execs == ["takanawa.exe", "takanawa", str(exe)]
    assert sorted(program.methods) == ["CGLS", "Least Squares"]
    assert program.methods["CGLS"] is not pieces.shelxl.methods["CGLS"]
    assert sorted(pieces.shelxl.methods) == ["CGLS", "Least Squares"] and pieces.dictionary.programs["ShelXL"] is pieces.shelxl
    # 2. the word among the choices of snum.refinement.program (ShelXL's stay)
    assert [w.value for w in pieces.words] == ["*XL", "ShelXL", "olex2.refine", "takanawa"]
    # 3. no takanawa in the PATH: Olex2 starts a program by its name alone, so the folder of the file goes to the end of it
    assert os.environ["PATH"].split(os.pathsep) == ["a-folder", "an-other", str(exe.parent)]
    # 4. the list of the programs that were found is made again, and no function of Olex2 is replaced
    assert pieces.olexex.available_refinement_programs is None
    assert pieces.olexex.which_program is original_which
    assert "added takanawa" in (folder / olex2.LOG_NAME).read_text(encoding="utf-8")


def test_olex2_finds_the_program_by_its_names_in_the_path_or_by_the_full_path_that_it_was_given(tmp_path, monkeypatch, exe):
    pieces = fakes(monkeypatch)
    bare = tmp_path / "bare"
    bare.mkdir()
    monkeypatch.setenv("PATH", str(bare))
    load_addon(tmp_path, exe)
    program = pieces.dictionary.programs["takanawa"]
    # not in the PATH of the process: the full path (and the folder of it is in the PATH now, so that it is started)
    assert olex2_which_program(program, str(bare)) == str(exe)
    assert str(exe.parent) in os.environ["PATH"].split(os.pathsep)
    # in the PATH, as shelxl is: found by its name (which comes before the full path), and the PATH is left as it is
    sys.modules.pop("takanawa_olex2")
    monkeypatch.setenv("PATH", str(exe.parent))
    pieces.dictionary.programs.pop("takanawa")
    load_addon(tmp_path, exe)
    assert os.environ["PATH"] == str(exe.parent)
    assert olex2_which_program(pieces.dictionary.programs["takanawa"], os.environ["PATH"]) == str(exe)


def test_the_script_without_a_fallback_has_only_the_names_and_leaves_the_path_alone(tmp_path, monkeypatch):
    pieces = fakes(monkeypatch)
    monkeypatch.setenv("PATH", "a-folder")
    load_addon(tmp_path, None)
    assert pieces.dictionary.programs["takanawa"].execs == ["takanawa.exe", "takanawa"]
    assert os.environ["PATH"] == "a-folder"
    assert [w.value for w in pieces.words].count("takanawa") == 1


def test_the_script_run_again_adds_nothing_twice(tmp_path, monkeypatch, exe):
    pieces = fakes(monkeypatch)
    monkeypatch.setenv("PATH", "a-folder")
    load_addon(tmp_path, exe)
    sys.modules.pop("takanawa_olex2")
    load_addon(tmp_path, exe)
    assert [w.value for w in pieces.words].count("takanawa") == 1
    assert os.environ["PATH"].count(str(exe.parent)) == 1
    assert list(pieces.dictionary.programs) == ["ShelXL", "takanawa"]


def test_the_choice_is_added_whether_or_not_the_file_is_where_it_was(tmp_path, monkeypatch, exe):
    # a structure saved with takanawa has takanawa in its settings: it has to be a choice also where the program is not found
    pieces = fakes(monkeypatch)
    monkeypatch.setenv("PATH", "a-folder")
    exe.unlink()
    module, folder = load_addon(tmp_path, exe)
    assert [w.value for w in pieces.words][-1] == "takanawa"
    program = pieces.dictionary.programs["takanawa"]
    assert program.execs == ["takanawa.exe", "takanawa"]                      # (the names stay: the PATH may have it)
    assert os.environ["PATH"] == "a-folder"
    assert "is not at" in (folder / olex2.LOG_NAME).read_text(encoding="utf-8")


def test_the_choice_comes_before_the_program_and_one_failing_does_not_stop_the_other(tmp_path, monkeypatch, exe):
    order = []
    pieces = fakes(monkeypatch)
    real_add = pieces.dictionary.addProgram
    pieces.dictionary.addProgram = lambda program: (order.append("program"), real_add(program))
    master = pieces.olx.phil_handler.master_phil
    real_get = master.get_without_substitution
    master.get_without_substitution = lambda path: (order.append("choice"), real_get(path))[1]
    load_addon(tmp_path, exe)
    assert order == ["choice", "program"]
    # no phil: the traceback is in the log, and the program is added all the same
    sys.modules.pop("takanawa_olex2")
    pieces.dictionary.programs.pop("takanawa")
    master.get_without_substitution = lambda path: (_ for _ in ()).throw(RuntimeError("no phil"))
    module, folder = load_addon(tmp_path, exe)
    assert "takanawa" in pieces.dictionary.programs
    assert "RuntimeError" in (folder / olex2.LOG_NAME).read_text(encoding="utf-8")


def test_the_script_does_not_raise_where_olex2_is_not_what_it_knows(tmp_path, monkeypatch, exe):
    fakes(monkeypatch)
    sys.modules["ExternalPrgParameters"].get_program_dictionaries = lambda: ({"a": 1},)
    module, folder = load_addon(tmp_path, exe)
    log = (folder / olex2.LOG_NAME).read_text(encoding="utf-8")
    assert "could not add takanawa" in log and "Traceback" in log and "RuntimeError" in log


def test_the_log_of_the_script_is_utf_8_and_does_not_grow_for_ever(tmp_path, monkeypatch):
    fakes(monkeypatch)
    exe = tmp_path / "ダウンロード" / "takanawa"
    exe.parent.mkdir()
    exe.write_bytes(b"x")
    module, folder = load_addon(tmp_path, exe)
    module.log("path " + str(exe))
    assert "ダウンロード" in (folder / olex2.LOG_NAME).read_text(encoding="utf-8")
    (folder / olex2.LOG_NAME).write_text("x" * 30000)
    module.log("again")
    assert (folder / olex2.LOG_NAME).read_text() == "again\n"


def test_the_script_fills_in_what_the_constructor_of_program_asks_for(tmp_path, monkeypatch, exe):
    pieces = fakes(monkeypatch)

    class Strict(Program):
        def __init__(self, name, program_type, author, reference, execs=None, phil_entry_name=None):
            Program.__init__(self, name, program_type, execs, phil_entry_name)
            self.author, self.reference = author, reference
    sys.modules["ExternalPrgParameters"].Program = Strict
    load_addon(tmp_path, exe)
    assert pieces.dictionary.programs["takanawa"].author


# ---- finding Olex2

def test_olex2_is_found_in_the_folders_of_the_programs_and_in_the_registry_all_of_them(tmp_path, monkeypatch):
    first = make_olex2(tmp_path / "Program Files", "Olex2-1.5")
    second = make_olex2(tmp_path / "Program Files", "Olex2-1.5-dev")
    third = make_olex2(tmp_path / "Program Files (x86)", "Olex2-1.3")
    other = make_olex2(tmp_path / "elsewhere", "My Olex2")
    (tmp_path / "Program Files" / "Olex2-broken").mkdir()                   # no etc/scripts: not an Olex2
    (tmp_path / "Program Files" / "Other program").mkdir()
    environment = {"ProgramFiles": str(tmp_path / "Program Files"), "ProgramFiles(x86)": str(tmp_path / "Program Files (x86)")}
    monkeypatch.undo()
    found = olex2.find_olex2(olex2.WINDOWS, environment, registry=[str(other), str(first), str(tmp_path / "gone")])
    assert [Path(f) for f in found if "Program Files" in str(f) or "My Olex2" in str(f)] == [first, second, third, other]
    assert len([f for f in found if Path(f) == first]) == 1                  # named twice, listed once


def test_the_registry_is_not_asked_where_there_is_none(monkeypatch):
    monkeypatch.undo()
    assert isinstance(olex2.registry_locations(), list)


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


def test_olex2_on_linux_is_the_folder_where_it_was_unpacked_or_named_by_the_environment(tmp_path, monkeypatch):
    home = tmp_path / "home"
    in_home = make_olex2(home, "olex2")
    in_downloads = make_olex2(home / "Downloads", "olex2-1.5")
    elsewhere = make_olex2(tmp_path / "elsewhere", "my-olex")
    linked = make_olex2(tmp_path / "linked", "olex2")
    (linked / "olex2").write_bytes(b"x")
    system = make_olex2(tmp_path / "system", "olex2")
    monkeypatch.setattr(olex2, "LINUX_FOLDERS", (str(tmp_path / "system"),))
    (home / "bin").mkdir()
    if hasattr(os, "symlink") and sys.platform != "win32":
        (home / "bin" / "olex2").symlink_to(linked / "olex2")
    (home / "olex2-data").mkdir()
    environment = {"HOME": str(home), "OLEX2_DIR": str(elsewhere), "PATH": str(home / "bin")}
    found = [Path(f) for f in olex2.find_olex2(olex2.LINUX, environment)]
    assert in_home in found and in_downloads in found and elsewhere in found and system in found
    assert home / "olex2-data" not in found
    if hasattr(os, "symlink") and sys.platform != "win32":
        assert linked in found
    assert len(found) == len(set(os.path.realpath(f) for f in found))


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
    monkeypatch.setattr(sys, "argv", ["python -m takanawa"])
    assert olex2.launcher_path({}) is None
    # a folder of the program (no launcher): the program itself
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert olex2.launcher_path({}) == os.path.abspath(sys.executable)
    monkeypatch.undo()
    # a script called takanawa (pip, conda): the one that ran
    monkeypatch.setattr(sys, "argv", [str(exe), "--setup-olex2"])
    assert olex2.launcher_path({}) == str(exe)
    script = tmp_path / "other" / "tool"
    script.parent.mkdir()
    script.write_bytes(b"x")
    monkeypatch.setattr(sys, "argv", [str(script)])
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

def environment_of(tmp_path, exe=None, **more):
    environment = {"HOME": str(tmp_path / "home"), "LOCALAPPDATA": str(tmp_path / "local"), "PATH": ""}
    if exe is not None:
        environment["TAKANAWA_LAUNCHER"] = str(exe)
    environment.update(more)
    return environment


def exe_for(tmp_path, system, name=None):
    path = tmp_path / "Downloads" / (name or olex2.exe_name(system))
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(b"MZ")
    path.chmod(0o755)
    return path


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
    for action in ("setup", "remove"):
        said = []
        assert olex2.command(action, str(folder), say=said.append, environment=environment, platform="darwin") == 1
        assert "signed" in "\n".join(said) and "signature" in "\n".join(said) and "leaves it as it is" in "\n".join(said)
        assert custom_of(folder) == b"x = 1\n" and scripts_of(folder) == ["customScripts.py"]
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


@pytest.mark.skipif(not hasattr(os, "geteuid") or sys.platform == "win32", reason="needs users")
def test_under_sudo_the_script_goes_to_the_home_of_the_user_and_is_given_to_him(tmp_path, monkeypatch):
    pwd = pytest.importorskip("pwd")
    alice = tmp_path / "home-of-alice"
    alice.mkdir()
    monkeypatch.setattr(os, "geteuid", lambda: 0)
    monkeypatch.setattr(pwd, "getpwnam", lambda name: types.SimpleNamespace(pw_dir=str(alice), pw_uid=1234, pw_gid=5678)
                        if name == "alice" else (_ for _ in ()).throw(KeyError(name)))
    owned = []
    monkeypatch.setattr(os, "chown", lambda path, uid, gid: owned.append((str(path), uid, gid)))
    folder = make_olex2(tmp_path / "opt", "olex2", b"x = 1\n")
    exe = exe_for(tmp_path, olex2.LINUX)
    environment = environment_of(tmp_path, exe, SUDO_USER="alice", HOME="/root-home", XDG_DATA_HOME="/root-home/share")
    assert olex2.command("setup", str(folder), say=silent, environment=environment, platform="linux") == 0
    directory = alice / ".local" / "share" / "takanawa" / "olex2"
    assert (directory / olex2.ADDON_NAME).is_file()
    assert not Path("/root-home").exists()
    given = {path for path, uid, gid in owned if (uid, gid) == (1234, 5678)}
    assert {str(alice / ".local"), str(alice / ".local" / "share"), str(alice / ".local" / "share" / "takanawa"), str(directory),
            str(directory / olex2.ADDON_NAME)} <= given
    # a user that is not known: nothing is written, and the command says what to do
    said = []
    environment["SUDO_USER"] = "nobody-here"
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux") == 1
    assert "nobody-here" in "\n".join(said) and "as that user" in "\n".join(said)
    # without sudo (or as root itself) the home folder of the one who runs it is the one
    del environment["SUDO_USER"]
    assert olex2.home_directory(environment) == ("/root-home", None)


def test_the_files_that_it_makes_have_the_mode_and_the_owner_of_the_old_one_when_it_runs_as_root(tmp_path, monkeypatch):
    if not hasattr(os, "chown") or sys.platform == "win32":
        pytest.skip("needs users")
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    owned = []
    monkeypatch.setattr(os, "geteuid", lambda: 0)
    monkeypatch.setattr(os, "chown", lambda path, uid, gid: owned.append((os.path.basename(str(path)), uid, gid)))
    status = (folder / olex2.CUSTOM_SCRIPTS).stat()
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    names = {name for name, uid, gid in owned if (uid, gid) == (status.st_uid, status.st_gid)}
    assert {"customScripts.py.takanawa-new", "customScripts.py.takanawa-backup"} <= names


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
    # a folder that is not a full path or not an Olex2 is not touched; the exit code says which folder was not done (bit k)
    code = olex2.elevated_command("setup", [str(plain), "Olex2-1.5", str(good), str(tmp_path / "gone")], olex2.WINDOWS)
    assert code == 0b1011 and olex2.find_block(custom_of(good)) is not None
    assert not (plain / "etc").exists()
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
                         elevate=elevate_that_did, patience=0) == 0
    assert "done with the rights of an administrator" in "\n".join(said)
    olex2.take_out_folder(str(folder), silent, olex2.WINDOWS)
    state["admin"] = False
    said.clear()
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32",
                         elevate=lambda arguments: (None, "no handle"), patience=0) == 1
    assert "not changed, even with the rights" in "\n".join(said) and custom_of(folder) == b"x = 1\n"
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
