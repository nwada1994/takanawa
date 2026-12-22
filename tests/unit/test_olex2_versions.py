"""The script that `--setup-olex2` writes, run in an Olex2 of each of the two forms that Program takes (docs/findings/olex2.md, 3.2).

The Olex2 here is not the real one: its classes have the arguments of the real ones, in the real order, with the real ones
required, and the pieces that use a program afterwards (the list of the programs that were found, the choice of one, the
settings, the CIF, the run) touch what the real ones touch.  What the real ones do was read in their sources, the branches
1.5-ac6 and 1.5-ac7 of svn.olex2.org/olex2-gui (the same Program, dictionary and consumers in both) and the trunk; no code of
Olex2 is copied here.

    1.5     Program(name, program_type, author, reference, brief_reference, execs=None, versions=None, phil_entry_name=None)
    trunk   Program(name, program_type, author, references, execs=None, versions=None, phil_entry_name=None)
            (`reference` and `brief_reference` are properties that make the texts of the keys in `references`)

What the real Olex2 does with the script is not tried here (docs/findings/olex2.md, 5).
"""

import inspect
import os
import sys
import types
from pathlib import Path

import libtbx.phil
import pytest
from olex2_support import custom_of, environment_of, exe, make_olex2, nothing_of_the_computer, silent  # noqa: F401

from takanawa import olex2

VERSIONS = ["1.5", "trunk"]
# the arguments of Program, and whether the argument has no default
ARGUMENTS = {
    "1.5": [("name", True), ("program_type", True), ("author", True), ("reference", True), ("brief_reference", True),
            ("execs", False), ("versions", False), ("phil_entry_name", False)],
    "trunk": [("name", True), ("program_type", True), ("author", True), ("references", True), ("execs", False),
              ("versions", False), ("phil_entry_name", False)],
}
# the settings of a structure: the choice of the refinement program, and the line of options that each program has of its own
PHIL = """
snum {
  refinement {
    program = XL XH ShelXH-1997 ShelXL ShelXL-1997 '*olex2.refine' Unknown
      .type = choice
    method = 'Least Squares' CGLS '*Gauss-Newton' 'Levenberg-Marquardt' Unknown
      .type = choice
    ShelXL { command_line = ''
      .type = str }
    XLMP { command_line = ''
      .type = str }
  }
}
"""
PAPER = ("Sheldrick, G.M. (2015). Acta Cryst. C71, 3-8.", "Sheldrick, 2015")


class Method:
    """A method of a program: its name, the name that the list shows, and the order that addMethod gives it."""

    def __init__(self, name):
        self.name = self.display = name


class Program15:
    def __init__(self, name, program_type, author, reference, brief_reference, execs=None, versions=None, phil_entry_name=None):
        self.name, self.program_type, self.author = name, program_type, author
        self.reference, self.brief_reference = reference, brief_reference
        self.execs, self.versions, self.phil_entry_name = execs, versions, phil_entry_name
        self.methods, self.counter = {}, 0

    def addMethod(self, method):
        method.order = self.counter
        self.methods.setdefault(method.name, method)
        self.counter += 1

    def __iter__(self):
        return iter(self.methods.values())


class ProgramTrunk(Program15):
    def __init__(self, name, program_type, author, references, execs=None, versions=None, phil_entry_name=None):
        self.name, self.program_type, self.author = name, program_type, author
        self.references = tuple(references)
        self.execs, self.versions, self.phil_entry_name = execs, versions, phil_entry_name
        self.methods, self.counter = {}, 0

    @property
    def reference(self):
        return ";\n".join(PAPER[0] for key in self.references)

    @property
    def brief_reference(self):
        return "; ".join(PAPER[1] for key in self.references)


class Dictionary:
    """The programs of a kind by name: addProgram, `in` by a name, and iteration over the programs."""

    def __init__(self):
        self.programs, self.counter = {}, 0

    def addProgram(self, program):
        program.order = self.counter
        self.programs.setdefault(program.name, program)
        self.counter += 1

    def __contains__(self, name):
        return name in self.programs if isinstance(name, str) else name in list(self.programs.values())

    def __iter__(self):
        return iter(self.programs.values())


class Olex2:
    """An Olex2 that is started: its modules are where `import` finds them.  `version` is "1.5" or "trunk"; with `late` olexex
    is not imported yet when customScripts.py runs (the trunk may do that on purpose)."""

    def __init__(self, version, monkeypatch, late=False):
        self.version, self.monkeypatch = version, monkeypatch
        self.master = libtbx.phil.parse(PHIL)
        self.Program = Program15 if version == "1.5" else ProgramTrunk
        self.dictionaries, self.olexex = None, None
        external = types.ModuleType("ExternalPrgParameters")
        external.Program = self.Program
        external.get_program_dictionaries = self.get_program_dictionaries
        olx = types.ModuleType("olx")
        olx.phil_handler = types.SimpleNamespace(master_phil=self.master)
        olx.file = types.SimpleNamespace(Which=self.which)
        monkeypatch.setitem(sys.modules, "ExternalPrgParameters", external)
        monkeypatch.setitem(sys.modules, "olx", olx)
        monkeypatch.delitem(sys.modules, "olexex", raising=False)
        if not late:
            self.import_olexex()

    # ExternalPrgParameters: the programs are made when they are asked for first, and kept
    def get_program_dictionaries(self):
        if self.dictionaries is None:
            least_squares, cgls = Method("Least Squares"), Method("CGLS")
            solution, refinement = Dictionary(), Dictionary()
            for name, execs, entry in (("ShelXL", ["shelxl.exe", "shelxl"], "ShelXL"), ("XL", ["xl.exe", "xl"], "ShelXL97"),
                                       ("XLMP", ["xlmp.exe", "xlmp"], "XLMP"), ("olex2.refine", None, "cctbx")):
                program = self.new(name, execs, entry)
                if execs:
                    program.addMethod(least_squares)                       # (the methods are those of several programs)
                    program.addMethod(cgls)
                else:
                    program.addMethod(Method("Gauss-Newton"))
                refinement.addProgram(program)
            self.dictionaries = (solution, refinement)
        return self.dictionaries

    def new(self, name, execs, entry):
        if self.version == "1.5":
            return self.Program(name, "refinement", "G.M.Sheldrick", PAPER[0], PAPER[1], execs=execs, phil_entry_name=entry)
        return self.Program(name, "refinement", "G.M.Sheldrick", ("shelxl",), execs=execs, phil_entry_name=entry)

    # olx.file.Which: a full path as it is, a name in the folders of the PATH of this process
    def which(self, item):
        if os.path.isabs(item):
            return item
        for folder in os.environ.get("PATH", "").split(os.pathsep):
            if folder and os.path.isfile(os.path.join(folder, item)):
                return os.path.join(folder, item)
        return ""

    def import_olexex(self):
        """olexex of Olex2: the list of the programs that were found (those whose file is found), made once and kept."""
        module = types.ModuleType("olexex")
        module.available_refinement_programs = None
        self.olexex = module
        self.monkeypatch.setitem(sys.modules, "olexex", module)

    def which_program(self, program):
        for item in program.execs or []:
            found = self.which(item)
            if found and os.path.isfile(found):
                return found
        return None

    def list(self):
        if self.olexex.available_refinement_programs is None:
            programs = self.get_program_dictionaries()[1]
            self.olexex.available_refinement_programs = sorted(
                p.name for p in programs if "olex2" in p.name or self.which_program(p))
        return self.olexex.available_refinement_programs

    # what Olex2 asks of a program that is chosen and run: whatever is missing raises here
    def choose(self, name):
        program = self.get_program_dictionaries()[1].programs[name]
        method = min(program, key=lambda m: m.order)
        shown = ";".join("%s<-%s" % (program.methods[m].display, m) for m in sorted(program.methods))
        entry = self.master.get_without_substitution("snum.%s.%s.command_line" % (program.program_type, program.phil_entry_name))
        page = "%s - %s" % (program.author, program.reference.replace(";\n", "<br>"))
        cif = "%s  (%s)" % (program.name, program.brief_reference)
        # what the CIF has in its list of references for the program, and what it knows of all of them (to take them away)
        cited = program.references if self.version == "trunk" else (program.reference,)
        known = {"".join(p.reference.split()) for d in self.get_program_dictionaries() for p in d}
        return types.SimpleNamespace(method=method.name, shown=shown, entry=entry, page=page, cif=cif, cited=cited, known=known,
                                     shelx=self.which_program(program), versions=program.versions, order=program.order)

    def choices(self):
        return [str(word.value).lstrip("*") for d in self.master.get_without_substitution("snum.refinement.program")
                for word in d.words]

    def accepts(self, name):
        """Whether the settings of a structure that has this program in them are read: the choice is a choice."""
        try:
            self.master.fetch(source=libtbx.phil.parse("snum.refinement.program=%s" % name)).extract()
        except Exception:
            return False
        return True


def set_up(tmp_path, exe_path=None):
    """An Olex2 folder that the command has set up as a user does (`exe_path` is the file that runs it)."""
    folder = make_olex2(tmp_path, custom=b"import os\n")
    environment = environment_of(tmp_path, exe_path)
    assert olex2.command("setup", str(folder), say=silent, environment=environment, platform="linux") == 0
    return folder


def run_customscripts(monkeypatch, folder):
    """What Olex2 does when it starts: import customScripts.py of its folder (on Linux; the part of it asks which system it is)."""
    sys.modules.pop("takanawa_olex2", None)
    saved = list(sys.path)
    try:
        with monkeypatch.context() as patch:
            patch.setattr(sys, "platform", "linux")
            exec(compile(custom_of(folder), "customScripts.py", "exec"), {"__name__": "customScripts"})
    finally:
        sys.path[:] = saved


def start(tmp_path, monkeypatch, version, folder, path="", late=False):
    """Olex2 of `version` started with `path` for the PATH of its process: customScripts.py of the folder runs."""
    monkeypatch.setenv("PATH", path)
    olex = Olex2(version, monkeypatch, late)
    run_customscripts(monkeypatch, folder)
    return olex


def log_of(tmp_path):
    return (Path(olex2.addon_directory(olex2.LINUX, environment_of(tmp_path))) / olex2.LOG_NAME).read_text(encoding="utf-8")


@pytest.mark.parametrize("version", VERSIONS)
def test_the_fake_programs_have_the_arguments_of_the_real_ones(version, monkeypatch):
    parameters = inspect.signature(Olex2(version, monkeypatch).Program).parameters
    assert [(name, p.default is p.empty) for name, p in parameters.items()] == ARGUMENTS[version]


@pytest.mark.parametrize("version", VERSIONS)
def test_takanawa_is_registered_listed_chosen_and_taken_out_again(tmp_path, monkeypatch, exe, version):
    folder = set_up(tmp_path, exe)
    olex = start(tmp_path, monkeypatch, version, folder, path=str(exe.parent))
    # registered among the refinement programs, with the methods of ShelXL (as copies, each with its order), the names that are
    # looked for in the PATH and the file that ran the command, and the settings of XLMP
    programs = olex.get_program_dictionaries()[1]
    assert list(programs.programs) == ["ShelXL", "XL", "XLMP", "olex2.refine", "takanawa"]
    takanawa, shelxl = programs.programs["takanawa"], programs.programs["ShelXL"]
    assert takanawa.program_type == "refinement" and takanawa.phil_entry_name == "XLMP" and takanawa.versions is None
    assert takanawa.execs == ["takanawa.exe", "takanawa", str(exe)]
    assert sorted(takanawa.methods) == sorted(shelxl.methods) == ["CGLS", "Least Squares"]
    assert all(takanawa.methods[name] is not shelxl.methods[name] for name in takanawa.methods)
    assert [m.order for m in takanawa] == [0, 1] and [m.order for m in shelxl] == [0, 1] and takanawa.order == 4
    # in the list (found in the PATH as shelxl would be: shelxl itself is not there), as a choice of the settings, and a
    # structure that was saved with it is read
    assert olex.list() == ["olex2.refine", "takanawa"]
    assert olex.choices() == ["XL", "XH", "ShelXH-1997", "ShelXL", "ShelXL-1997", "olex2.refine", "Unknown", "takanawa"]
    assert olex.accepts("takanawa") and not olex.accepts("takanawa2")
    # chosen and run: all that Olex2 asks of the program has an answer, and ShelXL is as it was
    chosen = olex.choose("takanawa")
    assert chosen.method == "Least Squares" and chosen.shown == "CGLS<-CGLS;Least Squares<-Least Squares"
    assert len(chosen.entry) == 1 and chosen.shelx == str(exe) and chosen.versions is None
    assert chosen.page.startswith("takanawa - ") and chosen.cif.startswith("takanawa ")
    if version == "1.5":          # (the text goes into the references of the CIF; it is one that the CIF takes away if not used)
        assert [type(text) for text in chosen.cited] == [str] and chosen.cited[0]
        assert "".join(chosen.cited[0].split()) in chosen.known
    else:                         # (no paper: none is cited)
        assert chosen.cited == ()
    assert olex.choose("ShelXL").method == "Least Squares" and shelxl.execs == ["shelxl.exe", "shelxl"]
    # taken out: the next start has none of it, in the list or among the choices
    assert olex2.command("remove", str(folder), say=silent, environment=environment_of(tmp_path, exe), platform="linux") == 0
    assert custom_of(folder) == b"import os\n"
    again = start(tmp_path, monkeypatch, version, folder, path=str(exe.parent))
    assert list(again.get_program_dictionaries()[1].programs) == ["ShelXL", "XL", "XLMP", "olex2.refine"]
    assert "takanawa" not in again.choices() and not again.accepts("takanawa") and again.list() == ["olex2.refine"]


@pytest.mark.parametrize("version", VERSIONS)
def test_the_list_that_olex2_made_before_the_script_ran_is_made_again(tmp_path, monkeypatch, exe, version):
    folder = set_up(tmp_path, exe)
    monkeypatch.setenv("PATH", str(exe.parent))
    olex = Olex2(version, monkeypatch)
    olex.get_program_dictionaries()
    assert olex.list() == ["olex2.refine"]
    run_customscripts(monkeypatch, folder)
    assert olex.olexex.available_refinement_programs is None and olex.list() == ["olex2.refine", "takanawa"]


def test_the_trunk_that_imports_olexex_later_is_not_made_to_import_it_early(tmp_path, monkeypatch, exe):
    folder = set_up(tmp_path, exe)
    seen = []
    olex = start(tmp_path, monkeypatch, "trunk", folder, path=str(exe.parent), late=True)
    seen.append("olexex" in sys.modules)
    assert seen == [False] and "takanawa" in olex.get_program_dictionaries()[1].programs and olex.choices()[-1] == "takanawa"
    olex.import_olexex()                                              # (what the trunk does later)
    assert olex.list() == ["olex2.refine", "takanawa"]


@pytest.mark.parametrize("version", VERSIONS)
def test_a_program_that_asks_for_something_unknown_is_told_by_the_name_and_olex2_goes_on(tmp_path, monkeypatch, exe, capsys,
                                                                                         version):
    folder = set_up(tmp_path, exe)

    class Newer:                                                       # (a Program of a later Olex2)
        def __init__(self, name, program_type, author, reference, brief_reference, licence, execs=None, versions=None,
                     phil_entry_name=None):
            raise AssertionError("takanawa does not know what to give for the licence")
    olex = Olex2(version, monkeypatch)
    olex.get_program_dictionaries()
    sys.modules["ExternalPrgParameters"].Program = Newer
    run_customscripts(monkeypatch, folder)
    first = capsys.readouterr().out.splitlines()[0]
    assert first.startswith("takanawa_olex2: could not add takanawa") and "licence" in first
    assert "licence" in log_of(tmp_path) and "Traceback" in log_of(tmp_path)
    assert "takanawa" not in olex.get_program_dictionaries()[1].programs
    assert olex.choices()[-1] == "takanawa"                            # (the choice is added all the same)
    assert olex.choose("ShelXL").method == "Least Squares"


@pytest.mark.parametrize("version", VERSIONS)
def test_the_script_run_again_adds_nothing_twice_and_the_path_only_where_it_has_to_be(tmp_path, monkeypatch, exe, version):
    folder = set_up(tmp_path, exe)
    bare = tmp_path / "bare"
    bare.mkdir()
    olex = start(tmp_path, monkeypatch, version, folder, path=os.pathsep.join(["a-folder", str(bare)]))
    # no takanawa in the PATH: Olex2 starts a program by its name alone, so the folder of the fallback goes to the end of it
    assert os.environ["PATH"].split(os.pathsep) == ["a-folder", str(bare), str(exe.parent)]
    assert olex.list() == ["olex2.refine", "takanawa"]
    run_customscripts(monkeypatch, folder)
    assert os.environ["PATH"].split(os.pathsep).count(str(exe.parent)) == 1
    assert list(olex.get_program_dictionaries()[1].programs).count("takanawa") == 1 and olex.choices().count("takanawa") == 1
    # one that is in the PATH is found by its name, which comes before the full path, and the PATH stays as it is
    third = start(tmp_path, monkeypatch, version, folder, path=str(exe.parent))
    assert os.environ["PATH"] == str(exe.parent)
    assert third.which_program(third.get_program_dictionaries()[1].programs["takanawa"]) == str(exe)


@pytest.mark.parametrize("version", VERSIONS)
def test_without_a_fallback_the_names_are_all_and_the_path_is_left_alone(tmp_path, monkeypatch, version):
    olex = start(tmp_path, monkeypatch, version, set_up(tmp_path), path="a-folder")
    assert olex.get_program_dictionaries()[1].programs["takanawa"].execs == ["takanawa.exe", "takanawa"]
    assert os.environ["PATH"] == "a-folder" and olex.choices().count("takanawa") == 1


@pytest.mark.parametrize("version", VERSIONS)
def test_the_choice_is_added_where_the_file_is_not_where_it_was_and_the_names_stay(tmp_path, monkeypatch, exe, version):
    # a structure that was saved with takanawa has takanawa in its settings: it has to be a choice also where the file is gone
    folder = set_up(tmp_path, exe)
    exe.unlink()
    olex = start(tmp_path, monkeypatch, version, folder, path="a-folder")
    assert olex.choices()[-1] == "takanawa" and os.environ["PATH"] == "a-folder"
    assert olex.get_program_dictionaries()[1].programs["takanawa"].execs == ["takanawa.exe", "takanawa"]
    assert "is not at" in log_of(tmp_path)


@pytest.mark.parametrize("version", VERSIONS)
def test_one_of_the_two_things_failing_does_not_stop_the_other(tmp_path, monkeypatch, exe, version):
    folder = set_up(tmp_path, exe)
    # no settings: the traceback is in the log, and the program is added all the same
    olex = Olex2(version, monkeypatch)
    sys.modules["olx"].phil_handler.master_phil = types.SimpleNamespace(
        get_without_substitution=lambda path: (_ for _ in ()).throw(RuntimeError("no phil")))
    run_customscripts(monkeypatch, folder)
    assert "takanawa" in olex.get_program_dictionaries()[1].programs and "RuntimeError" in log_of(tmp_path)
    # no refinement programs: the choice is added all the same, and Olex2 starts
    olex = Olex2(version, monkeypatch)
    olex.get_program_dictionaries()
    sys.modules["ExternalPrgParameters"].get_program_dictionaries = lambda: ({}, {})
    run_customscripts(monkeypatch, folder)
    assert olex.choices()[-1] == "takanawa" and "could not add takanawa" in log_of(tmp_path)


def test_the_log_of_the_script_is_utf_8_and_does_not_grow_for_ever(tmp_path, monkeypatch):
    exe_path = tmp_path / "ダウンロード" / "takanawa"
    exe_path.parent.mkdir()
    exe_path.write_bytes(b"x")
    exe_path.chmod(0o755)
    folder = set_up(tmp_path, exe_path)
    start(tmp_path, monkeypatch, "1.5", folder)
    assert "ダウンロード" in log_of(tmp_path)
    (Path(olex2.addon_directory(olex2.LINUX, environment_of(tmp_path))) / olex2.LOG_NAME).write_text("x" * 30000)
    start(tmp_path, monkeypatch, "1.5", folder)
    assert len(log_of(tmp_path)) < 1000
