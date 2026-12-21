"""`takanawa.exe --setup-olex2` and `--remove-olex2` (src/takanawa/olex2.py, docs/findings/olex2.md).

Nothing here needs Windows or an Olex2: the Olex2 are folders made for the purpose (with an `etc/scripts/customScripts.py`), and
the script that Olex2 would import is read in a Python with fakes of what it uses (`olx`, `olexex`, `ExternalPrgParameters`,
`libtbx.phil`).  What Olex2 really does with it is not tried (the owner's steps are in docs/findings/olex2.md).
"""

import ast
import os
import subprocess
import sys
import types
from pathlib import Path

import pytest

from takanawa import cli, olex2

JAPANESE = "# 日本語のコメント: 結晶構造\nname = '結晶'\n"


def make_olex2(base, name="Olex2-1.5", custom=None):
    """An Olex2 folder; `custom` the bytes of customScripts.py (None: the file is not there)."""
    folder = Path(base) / name
    (folder / "etc" / "scripts").mkdir(parents=True)
    if custom is not None:
        (folder / olex2.CUSTOM_SCRIPTS).write_bytes(custom)
    return folder


def custom_of(folder):
    return (Path(folder) / olex2.CUSTOM_SCRIPTS).read_bytes()


ORIGINALS = {
    "lf": b"import os\nx = 1\n",
    "crlf": b"import os\r\nx = 1\r\n",
    "no newline at the end": b"import os\nx = 1",
    "crlf without newline at the end": b"import os\r\nx = 1",
    "empty": b"",
    "only comments": b"# nothing here\n",
    "utf-8 japanese": JAPANESE.encode("utf-8"),
    "cp932 japanese": JAPANESE.encode("cp932"),
    "crlf japanese": JAPANESE.replace("\n", "\r\n").encode("cp932"),
    "bom": b"\xef\xbb\xbfx = 1\n",
    "mixed line ends": b"a = 1\r\nb = 2\nc = 3\r\n",
    "indented end": b"if True:\n    y = 2\n",
    "tabs and a docstring": b'"""doc"""\n\ndef f():\n\treturn 1\n',
    "blank lines at the end": b"x = 1\n\n\n",
}


@pytest.fixture
def addon_dir(tmp_path):
    return str(tmp_path / "data" / "takanawa" / "olex2")


# ---- the part of customScripts.py

@pytest.mark.parametrize("name", sorted(ORIGINALS))
def test_the_part_goes_in_and_out_and_the_file_is_what_it_was_to_the_byte(tmp_path, addon_dir, name):
    original = ORIGINALS[name]
    folder = make_olex2(tmp_path, custom=original)
    olex2.set_up_folder(str(folder), addon_dir, lambda text: None)
    changed = custom_of(folder)
    assert changed.startswith(original)                 # what was there is not touched
    assert olex2.has_block(changed) and changed.count(b"import takanawa_olex2") == 1
    assert changed[len(original):].isascii()            # the part is ASCII; the old text need not be
    assert olex2.parses(changed) is None
    # the line ends of the file: no other kind comes in with the part
    added = changed[len(original):]
    crlf = olex2.line_end(original) == "\r\n"
    assert (b"\r\n" in added) == crlf and (b"\n" not in added.replace(b"\r\n", b"")) == crlf
    olex2.take_out_folder(str(folder), lambda text: None)
    assert custom_of(folder) == original


def test_the_same_run_again_changes_nothing_and_leaves_no_second_copy(tmp_path, addon_dir):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    said = []
    olex2.set_up_folder(str(folder), addon_dir, said.append)
    first = custom_of(folder)
    copies = sorted(os.listdir(folder / "etc" / "scripts"))
    olex2.set_up_folder(str(folder), addon_dir, said.append)
    assert custom_of(folder) == first and first.count(olex2.BEGIN.encode()) == 1
    assert sorted(os.listdir(folder / "etc" / "scripts")) == copies
    assert "already" in said[-1]


def test_a_copy_of_the_old_file_is_left_and_never_written_over(tmp_path):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    path = folder / olex2.CUSTOM_SCRIPTS
    olex2.set_up_folder(str(folder), "one", lambda text: None)
    first = path.with_name("customScripts.py" + olex2.BACKUP_SUFFIX)
    assert first.read_bytes() == b"x = 1\n"
    olex2.set_up_folder(str(folder), "two", lambda text: None)              # the folder changed: the part is made again
    assert first.read_bytes() == b"x = 1\n"
    second = path.with_name("customScripts.py" + olex2.BACKUP_SUFFIX + ".1")
    assert second.exists() and b'"one"' in second.read_bytes()
    assert custom_of(folder).count(olex2.BEGIN.encode()) == 1 and b'"two"' in custom_of(folder)
    olex2.take_out_folder(str(folder), lambda text: None)
    assert custom_of(folder) == b"x = 1\n"


def test_a_file_that_is_not_python_3_8_is_not_touched_and_the_reason_is_told(tmp_path, addon_dir):
    for name, text in (("broken", b"def (:\n"), ("newer python", b"match x:\n    case 1:\n        pass\n"),
                       ("unterminated", b"x = (1,\n")):
        folder = make_olex2(tmp_path / name, custom=text)
        with pytest.raises(olex2.Olex2Error) as e:
            olex2.set_up_folder(str(folder), addon_dir, lambda text: None)
        assert "Python 3.8" in str(e.value) and "left as it is" in str(e.value)
        assert custom_of(folder) == text
        assert sorted(os.listdir(folder / "etc" / "scripts")) == ["customScripts.py"]     # no copy, no file beside it


def test_a_file_that_does_not_exist_is_made_and_taken_away_with_the_part(tmp_path, addon_dir):
    folder = make_olex2(tmp_path)
    olex2.set_up_folder(str(folder), addon_dir, lambda text: None)
    assert olex2.has_block(custom_of(folder)) and b"(file created)" in custom_of(folder)
    assert olex2.parses(custom_of(folder)) is None
    olex2.take_out_folder(str(folder), lambda text: None)
    assert not (folder / olex2.CUSTOM_SCRIPTS).exists()
    assert os.listdir(folder / "etc" / "scripts") == []


def test_a_folder_without_the_scripts_folder_is_told(tmp_path, addon_dir):
    (tmp_path / "Olex2-1.5").mkdir()
    with pytest.raises(olex2.Olex2Error):
        olex2.set_up_folder(str(tmp_path / "Olex2-1.5"), addon_dir, lambda text: None)


@pytest.mark.parametrize("path", [
    r"C:\Users\someone\AppData\Local\takanawa\olex2", r'C:\path with "quotes"\and \\ slashes', "C:\\Users\\和田\\AppData\\Local",
    "D:\\temp\\\U0001F600\\x", "plain", ""])
def test_a_path_is_written_as_an_ascii_python_string(path):
    text = olex2.literal(path)
    assert text.isascii() and ast.literal_eval(text) == path
    assert ast.literal_eval(olex2.literal(path)) == path


def test_the_part_imports_the_script_inside_try_and_except_and_is_ascii_python_3_8(tmp_path):
    text = olex2.block_text("C:\\Users\\和田\\x", "\n")
    assert text.isascii()
    ast.parse(text, feature_version=(3, 8))
    assert "try:" in text and "except Exception:" in text and text.index("try:") < text.index("import takanawa_olex2")
    # run: the folder goes into sys.path, the script is imported; an import that fails is of no consequence
    real = tmp_path / "olex2"
    real.mkdir()
    (real / "takanawa_olex2.py").write_text("LOADED = 1\n")
    saved = list(sys.path)
    try:
        exec(olex2.block_text(str(real), "\n"), {})
        assert str(real) in sys.path and sys.modules["takanawa_olex2"].LOADED == 1
        sys.modules.pop("takanawa_olex2")
        exec(olex2.block_text(str(tmp_path / "nothing here"), "\n"), {})            # no such script: nothing happens
    finally:
        sys.path[:] = saved
        sys.modules.pop("takanawa_olex2", None)


def test_a_script_that_is_broken_does_not_stop_the_start_of_olex2(tmp_path):
    (tmp_path / "takanawa_olex2.py").write_text("def (:\n")       # a SyntaxError is an Exception too
    saved = list(sys.path)
    try:
        exec(olex2.block_text(str(tmp_path), "\n"), {})
    finally:
        sys.path[:] = saved
        sys.modules.pop("takanawa_olex2", None)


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
    shelxl = Program("ShelXL", "refinement", ["shelxl.exe"], "ShelXL")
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
    olexex.which_program = lambda name, *args, **kwargs: "original:" + name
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
    return types.SimpleNamespace(dictionary=dictionary, words=words, olexex=olexex, shelxl=shelxl)


def load_addon(tmp_path, exe):
    """The script as `--setup-olex2` writes it, imported as Olex2 would import it (from its folder)."""
    folder = tmp_path / "addon"
    folder.mkdir(exist_ok=True)
    olex2.write_addon(str(folder), str(exe))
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
    path = tmp_path / "Downloads" / "takanawa.exe"
    path.parent.mkdir()
    path.write_bytes(b"MZ")
    return path


@pytest.fixture(autouse=True)
def forget_the_script():
    yield
    sys.modules.pop("takanawa_olex2", None)


def test_the_script_is_ascii_python_3_8_and_has_the_path_of_the_exe(tmp_path):
    for exe_path in (r"C:\Users\x\Downloads\takanawa.exe", "C:\\Users\\和田\\ダウンロード\\takanawa.exe"):
        text = olex2.addon_text(exe_path)
        assert text.isascii()
        tree = ast.parse(text, feature_version=(3, 8))
        assigned = [n.value for n in tree.body if isinstance(n, ast.Assign) and n.targets[0].id == "EXE"]
        assert ast.literal_eval(assigned[0]) == exe_path


def test_the_script_does_the_five_things(tmp_path, monkeypatch, exe):
    pieces = fakes(monkeypatch)
    monkeypatch.setenv("PATH", os.pathsep.join(["a-windows", "an-other"]))
    module, folder = load_addon(tmp_path, exe)
    # 1. the program in the dictionary of the refinement programs, with the methods of ShelXL (as copies)
    program = pieces.dictionary.programs["takanawa"]
    assert program.program_type == "refinement" and program.phil_entry_name == "XLMP"
    assert "takanawa.exe" in program.execs
    assert sorted(program.methods) == ["CGLS", "Least Squares"]
    assert program.methods["CGLS"] is not pieces.shelxl.methods["CGLS"]
    assert sorted(pieces.shelxl.methods) == ["CGLS", "Least Squares"] and pieces.dictionary.programs["ShelXL"] is pieces.shelxl
    # 2. the word among the choices of snum.refinement.program (ShelXL's stay)
    assert [w.value for w in pieces.words] == ["*XL", "ShelXL", "olex2.refine", "takanawa"]
    # 3. olexex.which_program: takanawa.exe's full path for takanawa, what it did for the others
    assert pieces.olexex.which_program("takanawa") == str(exe)
    assert pieces.olexex.which_program("takanawa.exe") == str(exe)
    assert pieces.olexex.which_program("shelxl.exe") == "original:shelxl.exe"
    # 4. the folder at the end of PATH
    assert os.environ["PATH"].split(os.pathsep) == ["a-windows", "an-other", str(exe.parent)]
    # 5. the list of the programs that were found is made again
    assert pieces.olexex.available_refinement_programs is None
    assert "added takanawa" in (folder / olex2.LOG_NAME).read_text()


def test_the_script_run_again_adds_nothing_twice(tmp_path, monkeypatch, exe):
    pieces = fakes(monkeypatch)
    monkeypatch.setenv("PATH", "C:\\Windows")
    load_addon(tmp_path, exe)
    first = pieces.olexex.which_program
    sys.modules.pop("takanawa_olex2")
    load_addon(tmp_path, exe)
    assert [w.value for w in pieces.words].count("takanawa") == 1
    assert os.environ["PATH"].count(str(exe.parent)) == 1
    assert list(pieces.dictionary.programs) == ["ShelXL", "takanawa"]
    assert pieces.olexex.which_program is first             # not wrapped a second time


def test_the_script_writes_to_its_log_and_does_not_raise_where_it_cannot_do_it(tmp_path, monkeypatch, exe):
    # no takanawa.exe where it was: nothing is added, and the log says why
    pieces = fakes(monkeypatch)
    exe.unlink()
    module, folder = load_addon(tmp_path, exe)
    assert "takanawa" not in pieces.dictionary.programs
    assert "is not at" in (folder / olex2.LOG_NAME).read_text()
    # an Olex2 that is not what the script knows (no such dictionary): the traceback is in the log, the import went through
    sys.modules.pop("takanawa_olex2")
    exe.write_bytes(b"MZ")
    sys.modules["ExternalPrgParameters"].get_program_dictionaries = lambda: ({"a": 1},)
    module, folder = load_addon(tmp_path, exe)
    log = (folder / olex2.LOG_NAME).read_text()
    assert "could not add takanawa" in log and "Traceback" in log and "RuntimeError" in log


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

def test_olex2_is_found_in_the_folders_of_the_programs_and_in_the_registry_all_of_them(tmp_path):
    first = make_olex2(tmp_path / "Program Files", "Olex2-1.5")
    second = make_olex2(tmp_path / "Program Files", "Olex2-1.5-dev")
    third = make_olex2(tmp_path / "Program Files (x86)", "Olex2-1.3")
    other = make_olex2(tmp_path / "elsewhere", "My Olex2")
    (tmp_path / "Program Files" / "Olex2-broken").mkdir()                   # no etc/scripts: not an Olex2
    (tmp_path / "Program Files" / "Other program").mkdir()
    environment = {"ProgramFiles": str(tmp_path / "Program Files"), "ProgramFiles(x86)": str(tmp_path / "Program Files (x86)")}
    found = olex2.find_olex2(environment, registry=[str(other), str(first), str(tmp_path / "gone")])
    assert [Path(f) for f in found if "Program Files" in str(f) or "My Olex2" in str(f)] == [first, second, third, other]
    assert len([f for f in found if Path(f) == first]) == 1                  # named twice, listed once


def test_the_registry_is_not_asked_where_there_is_none():
    assert isinstance(olex2.registry_locations(), list)


def test_the_launcher_is_the_exe_the_user_put_somewhere(tmp_path, exe, monkeypatch):
    assert olex2.launcher_path({"TAKANAWA_LAUNCHER": str(exe)}) == str(exe)
    assert olex2.launcher_path({"TAKANAWA_LAUNCHER": str(tmp_path / "gone.exe")}) is None
    assert olex2.launcher_path({}) is None
    # a folder of the program (no launcher): the program itself
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert olex2.launcher_path({}) == os.path.abspath(sys.executable)


# ---- the two commands

def env_of(tmp_path, exe):
    return {"LOCALAPPDATA": str(tmp_path / "local"), "TAKANAWA_LAUNCHER": str(exe)}


def test_setup_and_remove_of_a_folder_end_to_end(tmp_path, exe):
    old = ORIGINALS["crlf japanese"]
    folder = make_olex2(tmp_path, custom=old)
    said = []
    environment = env_of(tmp_path, exe)
    code = olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32")
    text = "\n".join(said)
    assert code == 0 and "Restart Olex2" in text and "shelxl" in text and "CIF" in text
    addon = tmp_path / "local" / "takanawa" / "olex2" / olex2.ADDON_NAME
    assert addon.exists() and str(exe) in ast.literal_eval(
        [line for line in addon.read_text().splitlines() if line.startswith("EXE = ")][0][6:]) and olex2.has_block(custom_of(folder))
    assert str(addon.parent).replace("\\", "\\\\").encode() in custom_of(folder)
    # again: the same, one part
    said.clear()
    assert olex2.command("setup", str(folder), say=said.append, environment=environment, platform="win32") == 0
    assert custom_of(folder).count(olex2.BEGIN.encode()) == 1 and "already" in "\n".join(said)
    # remove: the file as it was, the script and its folder gone, the settings warning told
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="win32") == 0
    assert custom_of(folder) == old and not addon.exists() and not addon.parent.exists()
    assert ".phil" in "\n".join(said) and "Restart Olex2" in "\n".join(said)
    said.clear()
    assert olex2.command("remove", str(folder), say=said.append, environment=environment, platform="win32") == 0
    assert "was not in it" in "\n".join(said)


def test_every_olex2_that_is_found_gets_the_part_and_the_script_goes_with_the_last(tmp_path, exe):
    one, two = make_olex2(tmp_path, "Olex2-1.5", b"a = 1\n"), make_olex2(tmp_path, "Olex2-1.4", b"b = 2\n")
    environment = env_of(tmp_path, exe)
    find = lambda: [str(one), str(two)]
    assert olex2.command("setup", None, say=lambda text: None, environment=environment, platform="win32", find=find) == 0
    assert olex2.has_block(custom_of(one)) and olex2.has_block(custom_of(two))
    addon = tmp_path / "local" / "takanawa" / "olex2" / olex2.ADDON_NAME
    said = []
    assert olex2.command("remove", str(one), say=said.append, environment=environment, platform="win32", find=find) == 0
    assert not olex2.has_block(custom_of(one)) and olex2.has_block(custom_of(two)) and addon.exists()
    assert "stays" in "\n".join(said)
    assert olex2.command("remove", None, say=lambda text: None, environment=environment, platform="win32", find=find) == 0
    assert custom_of(two) == b"b = 2\n" and not addon.exists()


def test_nothing_found_and_a_folder_that_is_not_olex2_are_told(tmp_path, exe):
    environment = env_of(tmp_path, exe)
    said = []
    assert olex2.command("setup", None, say=said.append, environment=environment, platform="win32", find=lambda: []) == 1
    assert "Give its folder" in "\n".join(said) and "--setup-olex2" in "\n".join(said)
    said.clear()
    (tmp_path / "plain").mkdir()
    assert olex2.command("setup", str(tmp_path / "plain"), say=said.append, environment=environment, platform="win32") == 1
    assert "does not look like an Olex2" in "\n".join(said)
    assert not (tmp_path / "local").exists()                      # nothing was written


def test_a_file_that_is_broken_is_told_and_the_other_olex2_are_done(tmp_path, exe):
    bad, good = make_olex2(tmp_path, "Olex2-1.5", b"def (:\n"), make_olex2(tmp_path, "Olex2-1.4", b"x = 1\n")
    said = []
    code = olex2.command("setup", None, say=said.append, environment=env_of(tmp_path, exe), platform="win32",
                         find=lambda: [str(bad), str(good)])
    assert code == 1 and "Python 3.8" in "\n".join(said)
    assert custom_of(bad) == b"def (:\n" and olex2.has_block(custom_of(good))
    assert "Restart Olex2" not in "\n".join(said)


def test_where_it_cannot_write_it_starts_again_as_an_administrator_and_tells_what_that_did(tmp_path, exe, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    environment = env_of(tmp_path, exe)
    real_write = olex2.write_file
    state = {"admin": False}

    def write_file(path, data):
        if not state["admin"]:
            raise olex2.NeedsAdministrator("denied")
        return real_write(path, data)
    monkeypatch.setattr(olex2, "write_file", write_file)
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
    assert code == 0 and olex2.has_block(custom_of(folder))
    # the arguments carry the folder of the script of the user who started it, a file for the report, and the folders
    arguments = calls[0]
    assert arguments[:2] == ["--setup-olex2", "--elevated"] and arguments[2] == str(tmp_path / "local" / "takanawa" / "olex2")
    assert arguments[4:] == [str(folder)]
    text = "\n".join(said)
    assert "administrator" in text and "takanawa added" in text and "Restart Olex2" in text


def test_the_question_of_windows_answered_no_changes_nothing_and_says_so(tmp_path, exe, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    monkeypatch.setattr(olex2, "write_file", lambda path, data: (_ for _ in ()).throw(olex2.NeedsAdministrator("denied")))
    monkeypatch.setattr(olex2, "is_administrator", lambda: False)
    said = []
    code = olex2.command("setup", str(folder), say=said.append, environment=env_of(tmp_path, exe), platform="win32",
                         elevate=lambda arguments: (None, "cancelled"))
    assert code == 1 and "answered no" in "\n".join(said) and "nothing of" in "\n".join(said)
    assert custom_of(folder) == b"x = 1\n" and sorted(os.listdir(folder / "etc" / "scripts")) == ["customScripts.py"]
    assert "Restart Olex2" not in "\n".join(said)


def test_an_administrator_that_cannot_write_either_is_told(tmp_path, exe, monkeypatch):
    folder = make_olex2(tmp_path, custom=b"x = 1\n")
    monkeypatch.setattr(olex2, "write_file", lambda path, data: (_ for _ in ()).throw(olex2.NeedsAdministrator("denied")))
    monkeypatch.setattr(olex2, "is_administrator", lambda: True)
    said = []
    assert olex2.command("setup", str(folder), say=said.append, environment=env_of(tmp_path, exe), platform="win32") == 1
    assert "not even as an administrator" in "\n".join(said)


def test_where_the_system_is_not_windows_it_says_so_and_exits_with_1(tmp_path, exe):
    said = []
    assert olex2.command("setup", None, say=said.append, environment=env_of(tmp_path, exe), platform="linux") == 1
    assert "Windows only" in said[0]
    assert olex2.command("remove", None, say=said.append, environment=env_of(tmp_path, exe), platform="darwin") == 1
    assert "Windows only" in said[1]


def test_without_takanawa_exe_the_setup_says_what_it_needs(tmp_path):
    said = []
    assert olex2.command("setup", None, say=said.append, environment={"LOCALAPPDATA": str(tmp_path)}, platform="win32") == 1
    assert "needs takanawa.exe" in said[0]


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


def test_off_windows_the_commands_say_so_through_the_command_line(capsys, monkeypatch):
    monkeypatch.setattr(sys, "platform", "linux")
    assert cli.main(["--setup-olex2"]) == 1
    assert "Windows only" in capsys.readouterr().out
    assert cli.main(["--remove-olex2", "C:\\Olex2"]) == 1
    assert "Windows only" in capsys.readouterr().out


def test_the_commands_do_not_load_the_calculation():
    code = ("import sys\nfrom takanawa import cli\ncli.main(['--setup-olex2']); cli.main(['--remove-olex2', 'x'])\n"
            "bad = [m for m in sys.modules if m.split('.')[0] in ('cctbx', 'smtbx', 'iotbx', 'scitbx', 'numpy', 'libtbx')]\n"
            "print('LOADED', bad)\n")
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                            env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[2] / "src")})
    assert "LOADED []" in result.stdout, result.stdout + result.stderr
