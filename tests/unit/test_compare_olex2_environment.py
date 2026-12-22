"""The environment that scripts/dev/compare_binary.py gives the one file for `--olex2-environment` (the library folder that Olex2 puts on
the library path): on macOS a library of a name that the OS has too is a copy of the folder's own library, not one with nothing in it,
since dyld puts it in the place of the OS's library for the launcher and for everything in the shared cache that uses that
(docs/findings/olex2.md, 3.6)."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
import compare_binary  # noqa: E402

CC = os.environ.get("CC") or "cc"
MAC = sys.platform == "darwin"


def make_folder(base):
    """A folder of PyInstaller's kind: libraries in _internal (one more copy of a name in a folder below it, a link, a file that is
    not a library, a link to nothing)."""
    internal = base / "_internal"
    (internal / "numpy" / ".dylibs").mkdir(parents=True)
    (internal / "libplain.dylib").write_bytes(b"plain")
    (internal / "numpy" / ".dylibs" / "libplain.dylib").write_bytes(b"another plain")
    (internal / "libos.1.2.dylib").write_bytes(b"the real os")
    (internal / "libother.so.3").write_bytes(b"other")
    (internal / "notalib.txt").write_bytes(b"text")
    try:
        (internal / "libos.1.dylib").symlink_to("libos.1.2.dylib")
        (internal / "libgone.dylib").symlink_to("nothing-here")
    except OSError:                                         # Windows without the right to make links
        pytest.skip("no symbolic links")
    return base


def test_a_library_of_a_name_that_the_os_has_is_planned_as_a_copy_and_the_rest_with_nothing_in_them(tmp_path):
    folder = make_folder(tmp_path)
    plan = compare_binary.library_plan(folder, lambda name: name in ("libos.1.dylib", "libos.1.2.dylib", "libgone.dylib"))
    assert plan == {"libgone.dylib": None,                  # a link to nothing: there is nothing to copy
                    "libother.so.3": None,
                    "libos.1.2.dylib": folder.resolve() / "_internal/libos.1.2.dylib",
                    "libos.1.dylib": folder.resolve() / "_internal/libos.1.2.dylib",        # the link is followed
                    "libplain.dylib": None}
    assert set(compare_binary.library_plan(folder, lambda name: False).values()) == {None}


def test_a_name_is_planned_once_when_the_folder_has_it_twice(tmp_path):
    folder = make_folder(tmp_path)
    assert list(compare_binary.library_plan(folder, lambda name: False)).count("libplain.dylib") == 1
    # the first one in the order of the names of the paths
    plan = compare_binary.library_plan(folder, lambda name: name == "libplain.dylib")
    assert plan["libplain.dylib"] == folder.resolve() / "_internal/libplain.dylib"


@pytest.mark.skipif(MAC, reason="not macOS")
def test_no_library_is_the_os_s_where_the_os_is_not_macos():
    assert not compare_binary.os_has_library("libc++.1.dylib")
    assert not compare_binary.os_has_library("libz.so.1")


@pytest.mark.skipif(not MAC, reason="dyld of macOS")
def test_the_os_libraries_of_macos_are_found_in_dyld_s_shared_cache():
    # none of these is a file of /usr/lib on a macOS of today
    for name in ("libc++.1.dylib", "libz.1.dylib", "libexpat.1.dylib", "libffi.dylib"):
        assert compare_binary.os_has_library(name), name
    for name in ("libpython3.14.dylib", "libopenblas.0.dylib", "libzstd.1.dylib", "libnothing.dylib"):
        assert not compare_binary.os_has_library(name), name


@pytest.mark.skipif(not MAC or shutil.which(CC.split()[0]) is None, reason="needs macOS and a C compiler")
def test_the_library_folder_of_the_olex2_environment_has_the_real_library_for_a_name_of_the_os(tmp_path, capsys):
    folder = tmp_path / "folder"
    (folder / "_internal").mkdir(parents=True)
    source = tmp_path / "real.c"
    source.write_text("int real_function(void) { return 7; }\n")
    subprocess.run([*CC.split(), "-dynamiclib", str(source), "-o", str(folder / "_internal" / "libz.1.2.3.dylib")], check=True)
    (folder / "_internal" / "libz.1.dylib").symlink_to("libz.1.2.3.dylib")
    shutil.copy(folder / "_internal" / "libz.1.2.3.dylib", folder / "_internal" / "libpython9.dylib")
    environment = compare_binary.olex2_environment(folder, tmp_path / "work")
    library = Path(environment["DYLD_LIBRARY_PATH"])
    assert sorted(p.name for p in library.iterdir()) == ["libpython9.dylib", "libz.1.2.3.dylib", "libz.1.dylib"]
    # libz.1.dylib is a name of the OS: the real one; the others (libz.1.2.3.dylib is not in the OS) have nothing in them
    assert (library / "libz.1.dylib").read_bytes() == (folder / "_internal" / "libz.1.2.3.dylib").read_bytes()
    assert not (library / "libz.1.dylib").is_symlink()
    for name in ("libpython9.dylib", "libz.1.2.3.dylib"):
        assert (library / name).read_bytes() != (folder / "_internal" / "libz.1.2.3.dylib").read_bytes(), name
    assert "libz.1.dylib" in capsys.readouterr().out
    assert set(environment) >= {"PYTHONHOME", "LIBTBX_BUILD", "OLEX2_DIR"}
