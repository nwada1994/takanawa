"""The libraries that the folder of PyInstaller is made without (packaging/left_out.py, which packaging/takanawa.spec applies and
scripts/dev/check_left_out.py checks), and the MKL_THREADING_LAYER that packaging/entry.py sets on Windows."""
import os
import runpy
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packaging"))
sys.path.insert(0, str(ROOT / "scripts/dev"))
import check_left_out  # noqa: E402
import left_out  # noqa: E402

# what the Windows folder has of Intel MKL and must keep: the interface (mkl_rt), the core and the Intel OpenMP layer, and the
# parts for each kind of CPU
KEPT = ("mkl_rt.2.dll", "mkl_core.2.dll", "mkl_intel_thread.2.dll", "libiomp5md.dll", "mkl_def.2.dll", "mkl_avx2.2.dll",
        "mkl_avx512.2.dll", "mkl_avx10.2.dll", "mkl_mc3.2.dll", "libblas.dll", "libcblas.dll", "liblapack.dll", "python314.dll",
        "_multiarray_umath.cp314-win_amd64.pyd", "libgfortran.so.5", "libopenblas.0.dylib", "libz.dylib", "libexpat.1.dylib")
MKL = ("mkl_scalapack_lp64.2.dll", "mkl_scalapack_ilp64.2.dll", "mkl_blacs_intelmpi_lp64.2.dll", "mkl_blacs_msmpi_lp64.2.dll",
       "mkl_cdft_core.2.dll", "mkl_tbb_thread.2.dll", "tbb12.dll", "tbbmalloc.dll", "tbbbind_2_5.dll", "hwloc.dll",
       "hwloc-15.dll", "tcm.dll", "libxml2.dll", "mkl_sequential.2.dll", "mkl_vml_avx2.2.dll", "mkl_vml_def.2.dll", "mkl_vml_mc3.2.dll", "MKL_VML_AVX512.2.DLL")
SQLITE_AND_ICU = ("libsqlite3.so.0", "libsqlite3.3.55.0.dylib", "libsqlite3.dylib", "libicudata.79.1.dylib", "libicuuc.so.78",
                  "libicui18n.79.dylib", "libicutest.79.1.dylib", "sqlite3.dll", "icudt79.dll", "icuuc79.dll", "icuin79.dll",
                  "icuio79.dll", "icutu79.dll", "ICUDT79.DLL")


@pytest.mark.parametrize("system", ["win32", "linux", "darwin"])
def test_sqlite_and_icu_are_left_out_everywhere(system):
    for name in SQLITE_AND_ICU:
        assert left_out.is_left_out(name, system), name
        assert left_out.is_left_out("_internal/" + name, system), name
        assert left_out.is_left_out("_internal\\bin\\" + name, system), name


def test_the_unused_parts_of_mkl_are_left_out_on_windows_only():
    for name in MKL:
        assert left_out.is_left_out(name, "win32"), name
        assert not left_out.is_left_out(name, "linux"), name
        assert not left_out.is_left_out(name, "darwin"), name


@pytest.mark.parametrize("system", ["win32", "linux", "darwin"])
def test_what_the_computation_needs_stays(system):
    for name in KEPT:
        assert not left_out.is_left_out(name, system), name


def test_the_spec_applies_the_list_to_the_binaries_and_the_data_and_leaves_sqlite3_out():
    spec = (ROOT / "packaging/takanawa.spec").read_text(encoding="utf-8")
    assert '"sqlite3"' in spec
    assert "left_out.is_left_out(entry[0], sys.platform)" in spec
    assert "a.binaries = [e for e in a.binaries if not leave_out(e)]" in spec
    assert "a.datas = [e for e in a.datas if not leave_out(e)]" in spec


# ---- scripts/dev/check_left_out.py ----------------------------------------------------------------

def folder_with(tmp_path, *names, size=10):
    folder = tmp_path / "takanawa_x"
    for name in names:
        path = folder / "_internal" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"x" * size)
    return folder


def test_the_check_passes_a_folder_without_them(tmp_path, capsys):
    folder = folder_with(tmp_path, "mkl_rt.2.dll", "mkl_core.2.dll", "libiomp5md.dll", "takanawa.exe")
    assert check_left_out.main([str(folder), "--system", "win32", "--no-dependencies"]) == 0
    out = capsys.readouterr().out
    assert "ok: nothing that is left out is in the folder" in out
    assert "MKL files in the folder (3): libiomp5md.dll mkl_core.2.dll mkl_rt.2.dll" in out


def test_the_check_names_each_file_that_is_left_in(tmp_path, capsys):
    folder = folder_with(tmp_path, "mkl_rt.2.dll", "mkl_vml_avx2.2.dll", "tbb12.dll", "icudt79.dll")
    assert check_left_out.main([str(folder), "--system", "win32", "--no-dependencies"]) == 1
    out = capsys.readouterr().out
    for name in ("mkl_vml_avx2.2.dll", "tbb12.dll", "icudt79.dll"):
        assert "_internal%s%s is in the folder" % (os.sep, name) in out
    assert "mkl_rt.2.dll is in the folder" not in out
    assert "3 problems" in out


def test_the_mkl_names_are_not_looked_for_in_the_folder_of_another_system(tmp_path):
    folder = folder_with(tmp_path, "tbb12.dll", "libz.so.1")
    assert check_left_out.main([str(folder), "--system", "linux", "--no-dependencies"]) == 0


def test_the_check_stops_an_executable_that_is_too_large(tmp_path, capsys):
    folder = folder_with(tmp_path, "mkl_rt.2.dll")
    exe = tmp_path / "takanawa.exe"
    exe.write_bytes(b"x" * 2_000_000)
    assert check_left_out.main([str(folder), "--system", "win32", "--no-dependencies", "--exe", str(exe), "--max-mb", "2.5"]) == 0
    assert check_left_out.main([str(folder), "--system", "win32", "--no-dependencies", "--exe", str(exe), "--max-mb", "1.5"]) == 1
    assert "is 2.0 MB, not less than 1.5 MB" in capsys.readouterr().out


@pytest.mark.skipif(sys.platform == "win32", reason="reads the Mach-O or ELF files of the system")
def test_the_check_reads_what_a_library_asks_for(tmp_path, capsys):
    """The files of this python's own folder (not made for the check) are read, and none of them asks for ICU or SQLite."""
    lib = Path(sys.base_prefix) / "lib"
    folder = tmp_path / "f"
    folder.mkdir()
    found = [p for p in sorted(lib.glob("lib*")) if p.is_file() and not p.is_symlink() and check_left_out.LIBRARY.search(p.name)
             and check_left_out.needed_names(p, sys.platform) is not None][:1]
    if not found:
        pytest.skip("no shared library to read")
    (folder / found[0].name).symlink_to(found[0])  # a link is not read
    (folder / ("copy_" + found[0].name)).write_bytes(found[0].read_bytes())
    assert check_left_out.main([str(folder)]) == 0
    assert "read what 1 shared libraries ask for" in capsys.readouterr().out


# ---- packaging/entry.py ----------------------------------------------------------------------------

def run_entry(monkeypatch, platform, user_value):
    import takanawa.cli
    monkeypatch.setattr(takanawa.cli, "main", lambda: 0)
    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setenv("MKL_THREADING_LAYER", "restored at the end of the test")
    if user_value is None:
        monkeypatch.delenv("MKL_THREADING_LAYER")
    else:
        monkeypatch.setenv("MKL_THREADING_LAYER", user_value)
    with pytest.raises(SystemExit) as stop:
        runpy.run_path(str(ROOT / "packaging/entry.py"), run_name="__main__")
    assert stop.value.code == 0
    return os.environ.get("MKL_THREADING_LAYER")


@pytest.mark.parametrize("user_value", [None, "INTEL", "TBB", "GNU", "SEQUENTIAL", "tbb"])
def test_on_windows_the_entry_sets_the_intel_threading_layer_whatever_the_user_had(monkeypatch, user_value):
    assert run_entry(monkeypatch, "win32", user_value) == "INTEL"


@pytest.mark.parametrize("platform", ["linux", "darwin"])
def test_elsewhere_the_entry_leaves_the_variable_alone(monkeypatch, platform):
    assert run_entry(monkeypatch, platform, "TBB") == "TBB"
    assert run_entry(monkeypatch, platform, None) is None
