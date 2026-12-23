"""`--remove-olex2` and the settings of the user in Olex2 (`user.phil`), and the copies of customScripts.py that are not made twice
(src/takanawa/olex2.py, docs/findings/olex2.md).

What the owner met in Olex2 1.5 on Windows: Olex2 keeps the program that was chosen last in `user.phil` of its data folder
(`user.refinement.default_program`), also after `--remove-olex2`; the next new structure then stops with `KeyError: 'takanawa'`.
The command reads that file, tells where it is and what to do, and never writes it.  The folders here are made for the purpose under
`tmp_path` (the data folders of the three systems), and the command is given the environment of a user.
"""

import errno
import os
import random
import shlex
import stat
import sys
from pathlib import Path

import pytest
from olex2_support import (custom_of, environment_of, exe_for, make_olex2,  # noqa: F401
                           nothing_of_the_computer, scripts_of, silent)

from takanawa import cli, olex2

SYSTEMS = [("win32", olex2.WINDOWS), ("darwin", olex2.MACOS), ("linux", olex2.LINUX)]
HASH = "0123456789abcdef0123456789abcdef"

# what Olex2 writes (a part of it) and the forms that are the same for phil
TAKANAWA = "user {\n  refinement {\n    default_program = 'takanawa'\n    default_method = 'Least Squares'\n  }\n}\n"
SHELXL = TAKANAWA.replace("takanawa", "ShelXL")


def data_folder(tmp_path, system, environment, name=HASH):
    """The folder that Olex2 keeps its data for one version in, on `system` (for this user)."""
    if system == olex2.WINDOWS:
        base = Path(environment["APPDATA"]) / "Olex2Data"
    elif system == olex2.MACOS:
        base = Path(environment["HOME"]) / "Library" / "Application Support" / "olex2" / "data"
    else:
        base = Path(environment["HOME"]) / ".config" / "Olex2Data"
    folder = base / name
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def run_remove(tmp_path, platform, environment, folder=None, **more):
    """`--remove-olex2` of an Olex2 that was set up: (exit code, what it said)."""
    system = olex2.system_of(platform)
    if folder is None:
        folder = make_olex2(tmp_path, custom=b"x = 1\n")
    exe = exe_for(tmp_path, system)
    environment = {**environment, "TAKANAWA_LAUNCHER": str(exe), "PATH": str(exe.parent)}
    assert olex2.command("setup", str(folder), say=silent, environment=environment, platform=platform,
                         check_quarantine=lambda path: False) == 0
    said = []
    code = olex2.command("remove", str(folder), say=said.append, environment=environment, platform=platform, **more)
    return code, "\n".join(said)


# ---- the value in a phil file

@pytest.mark.parametrize("text,value", [
    (TAKANAWA, "takanawa"),
    ("user.refinement.default_program = takanawa\n", "takanawa"),
    ('user.refinement.default_program = "takanawa"', "takanawa"),
    ("user.refinement { default_program = takanawa }", "takanawa"),
    ("user { refinement.default_program = 'ShelXL' }", "ShelXL"),
    ("user{refinement{default_program=takanawa}}", "takanawa"),
    ("user { refinement { default_program = takanawa } } # user.refinement.default_program = ShelXL", "takanawa"),
    ("# user.refinement.default_program = takanawa\n", None),
    ("user.refinement.default_program = ShelXL\nuser.refinement.default_program = takanawa\n", "takanawa"),     # the last wins
    ("user.refinement.default_program = takanawa\nuser { refinement { default_program = ShelXL } }\n", "ShelXL"),
    ("user.solution.default_program = takanawa\n", None),                          # not the refinement
    ("snum.refinement.default_program = takanawa\n", None),                        # not the scope of the user
    ("user { solution { default_program = takanawa } refinement { default_method = CGLS } }", None),
    ("user { solution { default_program = takanawa } }\nrefinement { default_program = takanawa }", None),
    ("default_program = takanawa\n", None),
    ("user.refinement.default_program =\n", None),
    ("", None),
    # what is not as a phil file is: passed over, not stopped at
    ("}}}} user.refinement.default_program = takanawa", "takanawa"),
    ("user { { { refinement { default_program = takanawa }", "takanawa"),               # (stray marks and a missing } too)
    ("user { refinement { default_program = takanawa } } } }\nuser { solution { x = 1 } }", "takanawa"),
    ("user.refinement.default_program = 'takanawa", "takanawa"),
    ("= = = { } ; ; user.refinement.default_program = takanawa ;", "takanawa"),
])
def test_the_value_of_default_program_is_found_in_the_forms_of_phil_and_only_there(text, value):
    assert olex2.phil_value(text) == value


def test_any_text_is_passed_over_without_a_stop():
    generator = random.Random(7)
    pieces = ["user", ".", "refinement", "default_program", "=", "{", "}", ";", "'", '"', "#", "\n", " ", "takanawa", "\\", "�",
              "\x00", "ShelXL"]
    for _ in range(300):
        text = "".join(generator.choice(pieces) for _ in range(generator.randrange(0, 60)))
        olex2.phil_value(text)
    olex2.phil_value("{" * 50000 + "user" + "}" * 50000)                              # (no recursion in it)
    olex2.phil_value("'" * 100001)


# ---- the notice of `--remove-olex2`

@pytest.mark.parametrize("platform,system", SYSTEMS)
def test_remove_tells_where_the_settings_still_have_takanawa_and_does_not_write_the_file(tmp_path, platform, system):
    environment = environment_of(tmp_path)
    phil = data_folder(tmp_path, system, environment) / olex2.USER_PHIL
    phil.write_text(TAKANAWA, encoding="utf-8")
    os.utime(phil, (1_600_000_000, 1_600_000_000))
    before = (phil.read_bytes(), phil.stat().st_mtime_ns)
    code, text = run_remove(tmp_path, platform, environment)
    assert code == 0
    lines = text.splitlines()
    first = next(i for i, line in enumerate(lines) if "user.refinement.default_program" in line)
    assert str(phil) in lines[first] and "was not changed" in lines[first]
    assert "ShelXL" in lines[first + 1] and "KeyError: 'takanawa'" in lines[first + 1] and len(lines) == first + 2   # two lines
    assert (phil.read_bytes(), phil.stat().st_mtime_ns) == before
    assert "Restart Olex2" in text and text.index("Restart Olex2") < text.index(str(phil))


@pytest.mark.parametrize("platform,system", SYSTEMS)
def test_remove_says_nothing_of_the_settings_where_another_program_is_chosen_or_there_is_no_file(tmp_path, platform, system):
    environment = environment_of(tmp_path)
    folder = data_folder(tmp_path, system, environment)
    code, text = run_remove(tmp_path / "a", platform, environment)                 # (the folder of the data without a user.phil)
    assert code == 0 and "user.phil" not in text and "default_program" not in text
    (folder / olex2.USER_PHIL).write_text(SHELXL, encoding="utf-8")
    code, text = run_remove(tmp_path / "b", platform, environment)
    assert code == 0 and "default_program" not in text and "Restart Olex2" in text
    assert (folder / olex2.USER_PHIL).read_text(encoding="utf-8") == SHELXL


def test_every_folder_of_a_version_is_looked_into(tmp_path):
    environment = environment_of(tmp_path)
    names = ["aaaa", "bbbb", "cccc", "dddd"]
    wanted = {}
    for name, text in zip(names, (TAKANAWA, SHELXL, TAKANAWA, "user.refinement.default_program = takanawa\n")):
        wanted[name] = data_folder(tmp_path, olex2.WINDOWS, environment, name) / olex2.USER_PHIL
        wanted[name].write_text(text, encoding="utf-8")
    (data_folder(tmp_path, olex2.WINDOWS, environment, "eeee") / "other.phil").write_text(TAKANAWA, encoding="utf-8")
    code, text = run_remove(tmp_path, "win32", environment)
    assert code == 0
    assert str(wanted["aaaa"]) in text and str(wanted["cccc"]) in text and str(wanted["dddd"]) in text
    assert str(wanted["bbbb"]) not in text and "other.phil" not in text
    # a long list is cut
    for i in range(10):
        (data_folder(tmp_path, olex2.WINDOWS, environment, "f%d" % i) / olex2.USER_PHIL).write_text(TAKANAWA, encoding="utf-8")
    assert "and 10 more" in "\n".join(olex2.default_program_notice(olex2.WINDOWS, environment))


def test_the_places_of_the_data_of_olex2_are_those_of_its_sources(tmp_path):
    places = [(olex2.WINDOWS, lambda e: Path(e["APPDATA"]) / "Olex2Data"),
              (olex2.MACOS, lambda e: Path(e["HOME"]) / "Library" / "Application Support" / "olex2" / "data"),
              (olex2.LINUX, lambda e: Path(e["HOME"]) / ".config" / "Olex2Data"),
              (olex2.LINUX, lambda e: Path(e["HOME"]) / "Olex2Data")]
    for i, (system, base) in enumerate(places):
        environment = environment_of(tmp_path / str(i))
        folder = base(environment) / HASH
        folder.mkdir(parents=True)
        (folder / olex2.USER_PHIL).write_text(TAKANAWA, encoding="utf-8")
        assert olex2.user_phil_files(system, environment) == [str(folder / olex2.USER_PHIL)]
        if system == olex2.MACOS:                                   # (the folder of macOS is not one of the others)
            assert olex2.user_phil_files(olex2.WINDOWS, environment) == []
            assert olex2.user_phil_files(olex2.LINUX, environment) == []
    # the configuration folder that XDG names (the one of the home folder is looked into too)
    environment = environment_of(tmp_path / "x")
    config = tmp_path / "config"
    (config / "Olex2Data" / "xx").mkdir(parents=True)
    (config / "Olex2Data" / "xx" / olex2.USER_PHIL).write_text(TAKANAWA, encoding="utf-8")
    assert olex2.user_phil_files(olex2.LINUX, {**environment, "XDG_CONFIG_HOME": str(config)}) == [
        str(config / "Olex2Data" / "xx" / olex2.USER_PHIL)]
    assert olex2.user_phil_files(olex2.WINDOWS, {**environment, "APPDATA": str(tmp_path / "no")}) == []
    assert olex2.user_phil_files(olex2.WINDOWS, {"HOME": str(tmp_path / "x" / "none")}) == []              # no APPDATA at all


def test_the_data_folder_that_the_user_gave_to_olex2_is_looked_into_too(tmp_path):
    environment = environment_of(tmp_path)
    given = tmp_path / "mine"
    (given / "Olex2Data" / "h").mkdir(parents=True)
    (given / "Olex2Data" / "h" / olex2.USER_PHIL).write_text(TAKANAWA, encoding="utf-8")
    environment["OLEX2_DATADIR"] = str(given)
    assert olex2.user_phil_files(olex2.WINDOWS, environment) == [str(given / "Olex2Data" / "h" / olex2.USER_PHIL)]
    assert olex2.user_phil_files(olex2.MACOS, environment) == []                        # (macOS: data/, not Olex2Data/)
    (given / olex2.USER_PHIL).write_text(TAKANAWA, encoding="utf-8")
    assert olex2.user_phil_files(olex2.WINDOWS, environment) == [str(given / "Olex2Data" / "h" / olex2.USER_PHIL)]
    environment["OLEX2_DATADIR_STATIC"] = "TRUE"                                       # the folder itself (no hash)
    assert olex2.user_phil_files(olex2.WINDOWS, environment)[0] == str(given / olex2.USER_PHIL)


def test_a_file_that_is_not_as_expected_is_not_told_and_changes_nothing(tmp_path, monkeypatch):
    environment = environment_of(tmp_path)
    folder = data_folder(tmp_path, olex2.WINDOWS, environment)
    phil = folder / olex2.USER_PHIL
    cases = {
        "bad characters": b"user { refinement { default_program = '\xff\xfe\x80takanawa\xff' } }",
        "bad characters before": b"\xff\xfe\x80\x00\n\xc3\x28 user.refinement.default_program = takanawa\n",
        "binary": bytes(random.Random(3).randrange(256) for _ in range(5000)),
        "empty": b"",
        "too large": TAKANAWA.encode() + b"# " + b"x" * olex2.PHIL_LIMIT + b"\n",
        "nothing but quotes": b"'" * 200000,
        "utf-16": TAKANAWA.encode("utf-16"),
    }
    for name, data in cases.items():
        phil.write_bytes(data)
        code, text = run_remove(tmp_path / name.replace(" ", "_"), "win32", environment)
        assert code == 0, name
        assert phil.read_bytes() == data, name
        if name != "bad characters before":                      # (there the value is found beside the bad characters)
            assert "default_program" not in text, name
    # the value that stands in a file with bad characters elsewhere is still found (they are only passed over)
    phil.write_bytes(cases["bad characters before"])
    assert olex2.default_program_notice(olex2.WINDOWS, environment)


def test_a_user_phil_that_is_not_a_file_or_cannot_be_read_is_not_told_and_does_not_stop(tmp_path, monkeypatch):
    environment = environment_of(tmp_path)
    folder = data_folder(tmp_path, olex2.WINDOWS, environment)
    (folder / olex2.USER_PHIL).mkdir()                                                  # a folder
    code, text = run_remove(tmp_path / "a", "win32", environment)
    assert code == 0 and "default_program" not in text
    (folder / olex2.USER_PHIL).rmdir()
    phil = folder / olex2.USER_PHIL
    phil.write_text(TAKANAWA, encoding="utf-8")
    real = open

    def refused(path, *args, **kwargs):
        if str(path).endswith(olex2.USER_PHIL):
            raise PermissionError(errno.EACCES, "denied")
        return real(path, *args, **kwargs)
    with monkeypatch.context() as m:
        m.setattr("builtins.open", refused)
        code, text = run_remove(tmp_path / "b", "win32", environment)
    assert code == 0 and "default_program" not in text and "Restart Olex2" in text
    # whatever else is wrong in the search, the exit code and the end of the command are what they were
    with monkeypatch.context() as m:
        m.setattr(olex2, "user_phil_files", lambda system, environment: 1 / 0)
        code, text = run_remove(tmp_path / "c", "win32", environment)
    assert code == 0 and "default_program" not in text and "Restart Olex2" in text


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs a named pipe")
def test_a_user_phil_that_is_a_pipe_is_not_opened(tmp_path):
    environment = environment_of(tmp_path)
    folder = data_folder(tmp_path, olex2.LINUX, environment)
    os.mkfifo(folder / olex2.USER_PHIL)
    assert olex2.user_phil_files(olex2.LINUX, environment) == []                       # (opening it would wait for ever)
    code, text = run_remove(tmp_path, "linux", environment)
    assert code == 0 and "default_program" not in text


@pytest.mark.skipif(sys.platform == "win32" or (hasattr(os, "geteuid") and os.geteuid() == 0), reason="modes are not enforced here")
def test_a_user_phil_without_the_right_to_read_is_not_told(tmp_path):
    environment = environment_of(tmp_path)
    phil = data_folder(tmp_path, olex2.LINUX, environment) / olex2.USER_PHIL
    phil.write_text(TAKANAWA, encoding="utf-8")
    phil.chmod(0)
    try:
        code, text = run_remove(tmp_path, "linux", environment)
    finally:
        phil.chmod(stat.S_IRUSR | stat.S_IWUSR)
    assert code == 0 and "default_program" not in text


def test_the_notice_is_for_a_remove_that_succeeded_and_not_for_the_others(tmp_path, monkeypatch):
    environment = environment_of(tmp_path)
    phil = data_folder(tmp_path, olex2.LINUX, environment) / olex2.USER_PHIL
    phil.write_text(TAKANAWA, encoding="utf-8")
    exe = exe_for(tmp_path, olex2.LINUX)
    environment = {**environment, "TAKANAWA_LAUNCHER": str(exe), "PATH": str(exe.parent)}
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    said = []
    # setup: no notice (takanawa is meant to be chosen then)
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux",
                         check_quarantine=lambda path: False) == 0
    assert "default_program" not in "\n".join(said)
    # a remove that fails (the marks of the part are not in order): nothing is told of the settings, the code is 1
    good = custom_of(folder)
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(good.replace(olex2.END.encode(), b"# gone"))
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="linux") == 1
    assert "default_program" not in "\n".join(said)
    (folder / olex2.CUSTOM_SCRIPTS).write_bytes(good)
    # a remove under sudo: the folders of the user are not those of root
    said.clear()
    with monkeypatch.context() as under_sudo:
        under_sudo.setattr(os, "geteuid", lambda: 0, raising=False)
        assert olex2.command("remove", str(folder), say=said.append, environment={**environment, "SUDO_USER": "alice"},
                             platform="linux") == 0
    assert "default_program" not in "\n".join(said) and "without sudo" in "\n".join(said)
    # the one that ends well says it
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="linux") == 0
    assert str(phil) in "\n".join(said)


def test_the_remove_that_windows_asks_the_administrator_for_tells_it_the_same(tmp_path, monkeypatch):
    environment = environment_of(tmp_path)
    phil = data_folder(tmp_path, olex2.WINDOWS, environment) / olex2.USER_PHIL
    phil.write_text(TAKANAWA, encoding="utf-8")
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    exe = exe_for(tmp_path, olex2.WINDOWS)
    environment = {**environment, "TAKANAWA_LAUNCHER": str(exe)}
    state = {"admin": False}
    real = olex2.write_new_file

    def write_new_file(path, data, *args, **kwargs):
        if not state["admin"]:
            raise PermissionError(errno.EACCES, "denied")
        return real(path, data, *args, **kwargs)
    monkeypatch.setattr(olex2, "write_new_file", write_new_file)
    monkeypatch.setattr(olex2, "is_administrator", lambda: False)

    def elevate(arguments):
        state["admin"] = True
        try:
            return cli._olex2(arguments), None
        finally:
            state["admin"] = False
    assert olex2.command("setup", str(folder), say=silent, environment=environment, platform="win32", elevate=elevate) == 0
    # the question answered no: the part is still in, and the settings are not told (takanawa is still there to be chosen)
    said = []
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="win32",
                         elevate=lambda arguments: (None, "cancelled")) == 1
    assert olex2.find_block(custom_of(folder)) is not None and "default_program" not in "\n".join(said)
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="win32", elevate=elevate) == 0
    assert str(phil) in "\n".join(said) and "done with the rights of an administrator" in "\n".join(said)


# ---- the messages

def test_the_messages_of_the_end_say_what_the_owner_met_in_olex2(tmp_path):
    environment = environment_of(tmp_path)
    code, text = run_remove(tmp_path, "linux", environment)
    assert code == 0
    assert "KeyError: 'takanawa'" in olex2.REMOVED and "ShelXL" in olex2.REMOVED and "olex2.refine" in olex2.REMOVED
    assert "before" in olex2.REMOVED and ".phil" in olex2.REMOVED
    assert "KeyError: 'takanawa'" in text
    said = []
    folder = make_olex2(tmp_path / "s", custom=b"")
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="linux",
                         check_quarantine=lambda path: False) == 0
    text = "\n".join(said)
    assert "Failed to start the refinement" in olex2.CLIENT and "Client" in olex2.CLIENT and "untick" in olex2.CLIENT
    assert olex2.CLIENT in text and text.index("Restart Olex2") < text.index(olex2.CLIENT)


# ---- the copies of customScripts.py

def copies_of(folder):
    return sorted(name for name in scripts_of(folder) if olex2.BACKUP_SUFFIX in name)


def test_a_file_is_copied_once_whatever_the_number_of_setups_and_removes(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    said = []
    for _ in range(4):
        olex2.set_up_folder(str(folder), said.append, olex2.LINUX)
        olex2.take_out_folder(str(folder), said.append, olex2.LINUX)
    olex2.set_up_folder(str(folder), said.append, olex2.LINUX)
    # the file without the part, and the file with it: two copies, not nine
    assert copies_of(folder) == ["customScripts.py" + olex2.BACKUP_SUFFIX, "customScripts.py" + olex2.BACKUP_SUFFIX + ".1"]
    base = folder / "etc" / "scripts" / ("customScripts.py" + olex2.BACKUP_SUFFIX)
    assert base.read_bytes() == b"x = 1\n" and base.with_name(base.name + ".1").read_bytes() == custom_of(folder)
    # and what is told names the copy that holds the same bytes
    kept = [line for line in said if "kept as" in line]
    assert len(kept) == 9
    assert all(line.endswith("kept as customScripts.py%s)" % olex2.BACKUP_SUFFIX) for line in kept[0::2])
    assert all(line.endswith("kept as customScripts.py%s.1)" % olex2.BACKUP_SUFFIX) for line in kept[1::2])
    assert custom_of(folder) != b"x = 1\n"


def test_the_copy_that_is_the_same_is_found_where_the_numbers_have_gaps_and_the_base_is_gone(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    scripts = folder / "etc" / "scripts"
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX)).write_bytes(b"other\n")
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".1")).write_bytes(b"another\n")
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".7")).write_bytes(b"x = 1\n")
    said = []
    olex2.set_up_folder(str(folder), said.append, olex2.LINUX)
    assert copies_of(folder) == ["customScripts.py%s%s" % (olex2.BACKUP_SUFFIX, suffix) for suffix in ("", ".1", ".7")]
    assert "kept as customScripts.py%s.7" % olex2.BACKUP_SUFFIX in said[-1]
    # none of them is the file: a new one, with the first number that is free
    olex2.take_out_folder(str(folder), said.append, olex2.LINUX)
    assert (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".2")).read_bytes() != b"x = 1\n"


def test_a_copy_that_only_looks_the_same_is_not_the_same(tmp_path):
    scripts_text = b"x = 1\n"
    folder = make_olex2(tmp_path, custom=scripts_text)
    scripts = folder / "etc" / "scripts"
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX)).write_bytes(b"x = 2\n")            # the same size, other bytes
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".1")).write_bytes(b"x = 1\r\n")    # the same but for the line end
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".x")).write_bytes(scripts_text)   # not a number
    (scripts / ("other.py" + olex2.BACKUP_SUFFIX)).write_bytes(scripts_text)                  # another file's
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".2")).mkdir()                      # a folder
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".3")).read_bytes() == scripts_text
    assert olex2.same_copy(str(scripts / "customScripts.py"), scripts_text) == str(scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".3"))
    assert olex2.same_copy(str(scripts / "nothing.py"), scripts_text) is None
    assert olex2.same_copy(str(tmp_path / "no folder" / "x.py"), scripts_text) is None


@pytest.mark.skipif(not hasattr(os, "symlink") or sys.platform == "win32", reason="needs links")
def test_a_link_is_not_taken_for_a_copy(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    scripts = folder / "etc" / "scripts"
    (tmp_path / "same.txt").write_bytes(b"x = 1\n")
    (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX)).symlink_to(tmp_path / "same.txt")
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".1")).read_bytes() == b"x = 1\n"
    assert not (scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX + ".1")).is_symlink()


@pytest.mark.parametrize("stage", ["write the new file", "replace", "read back"])
def test_a_copy_that_was_there_is_not_taken_away_when_the_writing_fails(tmp_path, monkeypatch, stage):
    from test_olex2 import inject
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    copy = folder / "etc" / "scripts" / ("customScripts.py" + olex2.BACKUP_SUFFIX)
    copy.write_bytes(b"x = 1\n")
    if stage == "read back":                                 # (the new file is read back as wrong: the old one is put back)
        real = olex2.parses
        calls = []

        def parses(data):
            calls.append(data)
            return "SyntaxError: injected" if len(calls) == 3 else real(data)
        monkeypatch.setattr(olex2, "parses", parses)
    else:
        inject(monkeypatch, stage)
    with pytest.raises(olex2.Olex2Error):
        olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    assert custom_of(folder) == b"x = 1\n" and copy.read_bytes() == b"x = 1\n"
    assert scripts_of(folder) == ["customScripts.py", copy.name]


def test_the_file_that_the_command_made_is_taken_away_with_its_copy_but_not_with_one_that_was_there(tmp_path):
    folder = make_olex2(tmp_path)
    scripts = folder / "etc" / "scripts"
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    made = custom_of(folder)
    old = scripts / ("customScripts.py" + olex2.BACKUP_SUFFIX)
    old.write_bytes(made)                                       # (the same bytes: the copy of the remove is this one)
    said = []
    olex2.take_out_folder(str(folder), said.append, olex2.LINUX)
    assert scripts_of(folder) == [old.name] and old.read_bytes() == made and "is removed" in said[-1]
    # with no such copy, it goes with its copy (as before)
    old.unlink()
    olex2.set_up_folder(str(folder), silent, olex2.LINUX)
    olex2.take_out_folder(str(folder), silent, olex2.LINUX)
    assert scripts_of(folder) == []


@pytest.mark.parametrize("platform", ["linux", "darwin"])
def test_what_runs_under_sudo_makes_no_second_copy_either(tmp_path, monkeypatch, platform):
    system = olex2.system_of(platform)
    folder = make_olex2(tmp_path / "opt", "olex2", b"x = 1\n")
    exe = exe_for(tmp_path, system)
    environment = environment_of(tmp_path, exe, HOME=str(tmp_path / "root-home"), SUDO_USER="alice")
    monkeypatch.setattr(os, "geteuid", lambda: 0, raising=False)
    said = []
    for action in ("setup", "remove", "setup", "remove"):
        assert olex2.command(action, str(folder), say=said.append, environment=environment, platform=platform) == 0
    assert copies_of(folder) == ["customScripts.py" + olex2.BACKUP_SUFFIX, "customScripts.py" + olex2.BACKUP_SUFFIX + ".1"]
    assert [line for line in said if "kept as" in line][2].endswith("kept as customScripts.py%s)" % olex2.BACKUP_SUFFIX)


def test_what_runs_with_the_rights_of_an_administrator_makes_no_second_copy_either(tmp_path, monkeypatch):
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

    def elevate(arguments):
        state["admin"] = True
        try:
            return cli._olex2(arguments), None
        finally:
            state["admin"] = False
    for action in ("setup", "remove", "setup", "remove", "setup"):
        assert olex2.command(action, str(folder), say=silent, environment=environment, platform="win32", elevate=elevate) == 0
    assert copies_of(folder) == ["customScripts.py" + olex2.BACKUP_SUFFIX, "customScripts.py" + olex2.BACKUP_SUFFIX + ".1"]
    assert (folder / "etc" / "scripts" / ("customScripts.py" + olex2.BACKUP_SUFFIX)).read_bytes() == b"x = 1\n"
