"""The version of the package: pyproject.toml and takanawa.__version__ are the same string, because the
executable reports __version__ (usage text, the .res and the .lst) while the release is named from
pyproject.toml (.github/workflows/build.yml)."""
import re
import tomllib
from pathlib import Path

import takanawa

ROOT = Path(__file__).resolve().parents[2]


def project_version():
    with open(ROOT / "pyproject.toml", "rb") as handle:
        return tomllib.load(handle)["project"]["version"]


def test_pyproject_and_the_package_say_the_same_version():
    assert takanawa.__version__ == project_version()


def test_the_version_is_a_plain_release_number():
    # the tag of a release is v<version> and its files are named takanawa-<version>-<platform>
    assert re.fullmatch(r"\d+\.\d+\.\d+", project_version())
