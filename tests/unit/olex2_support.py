"""What the tests of `--setup-olex2` share (test_olex2.py, test_olex2_versions.py): the folders that stand for an Olex2, the
environment of a user, and the fixture that keeps every test to folders under `tmp_path`."""

import ast
import os
import sys
from pathlib import Path

import pytest

from takanawa import olex2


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


def exe_of(addon_source):
    """The fallback that a script has written in it (EXE = ...)."""
    tree = ast.parse(addon_source, feature_version=(3, 8))
    return [ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign) and n.targets[0].id == "EXE"][0]


def environment_of(tmp_path, exe=None, **more):
    environment = {"HOME": str(tmp_path / "home"), "LOCALAPPDATA": str(tmp_path / "local"), "APPDATA": str(tmp_path / "roaming"),
                   "PATH": ""}
    if exe is not None:
        environment["TAKANAWA_LAUNCHER"] = str(exe)
    environment.update(more)
    return environment


def exe_for(tmp_path, system, name=None):
    """A file that stands for the one file of takanawa (a folder `Downloads`)."""
    path = tmp_path / "Downloads" / (name or olex2.exe_name(system))
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(b"MZ")
    path.chmod(0o755)
    return path


@pytest.fixture(autouse=True)
def nothing_of_the_computer(tmp_path, monkeypatch):
    """The home folder, the data folders and the fixed places of the programs are under tmp_path, and nothing of takanawa's
    own environment is inherited."""
    home = tmp_path / "home"
    home.mkdir()
    for name in ("HOME", "USERPROFILE"):
        monkeypatch.setenv(name, str(home))
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "localappdata"))
    monkeypatch.setenv("APPDATA", str(tmp_path / "appdata"))                # (the data folders of Olex2: user.phil)
    for name in ("XDG_DATA_HOME", "XDG_CONFIG_HOME", "OLEX2_DATADIR", "OLEX2_DATADIR_STATIC", "SUDO_USER", "TAKANAWA_LAUNCHER"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("PATH", str(tmp_path / "empty-path"))
    monkeypatch.setattr(olex2, "MAC_FOLDERS", ())
    monkeypatch.setattr(olex2, "LINUX_FOLDERS", ())
    for name in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)"):
        monkeypatch.delenv(name, raising=False)
    yield
    sys.modules.pop("takanawa_olex2", None)


@pytest.fixture
def exe(tmp_path):
    """A file that stands for takanawa, in a folder of its own (`Downloads`)."""
    path = tmp_path / "Downloads" / "takanawa"
    path.parent.mkdir()
    path.write_bytes(b"MZ")
    path.chmod(0o755)
    return path
