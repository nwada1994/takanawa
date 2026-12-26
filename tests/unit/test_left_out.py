"""The libraries that the folder of PyInstaller is made without (packaging/left_out.py, which packaging/takanawa.spec applies and
scripts/dev/check_left_out.py checks), and the MKL_THREADING_LAYER that packaging/entry.py sets on Windows."""
import os
import runpy
import shutil
import subprocess
import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packaging"))
sys.path.insert(0, str(ROOT / "scripts/dev"))
import check_left_out  # noqa: E402
import left_out  # noqa: E402

# what the Windows folder has of Intel MKL and must keep: the interface (mkl_rt), the core and the Intel OpenMP layer, and the
# parts for each kind of CPU; each of MKL's names also in the form with .3.dll that docs/findings/ci-build.md (section 13) gives
KEPT = ("mkl_rt.2.dll", "mkl_core.2.dll", "mkl_intel_thread.2.dll", "libiomp5md.dll", "mkl_def.2.dll", "mkl_avx2.2.dll",
        "mkl_avx512.2.dll", "mkl_avx10.2.dll", "mkl_mc3.2.dll", "mkl_rt.3.dll", "mkl_core.3.dll", "mkl_intel_thread.3.dll",
        "mkl_def.3.dll", "mkl_avx2.3.dll", "mkl_avx512.3.dll", "mkl_avx10.3.dll", "mkl_mc3.3.dll", "libblas.dll", "libcblas.dll",
        "liblapack.dll", "python314.dll", "_multiarray_umath.cp314-win_amd64.pyd", "libgfortran.so.5", "libopenblas.0.dylib",
        "libz.dylib", "libexpat.1.dylib")
MKL = ("mkl_scalapack_lp64.2.dll", "mkl_scalapack_ilp64.2.dll", "mkl_blacs_intelmpi_lp64.2.dll", "mkl_blacs_msmpi_lp64.2.dll",
       "mkl_cdft_core.2.dll", "mkl_tbb_thread.2.dll", "tbb12.dll", "tbbmalloc.dll", "tbbbind_2_5.dll", "hwloc.dll",
       "hwloc-15.dll", "tcm.dll", "libxml2.dll", "mkl_sequential.2.dll", "mkl_vml_avx2.2.dll", "mkl_vml_def.2.dll", "mkl_vml_mc3.2.dll",
       "MKL_VML_AVX512.2.DLL", "mkl_scalapack_lp64.3.dll", "mkl_blacs_intelmpi_lp64.3.dll", "mkl_cdft_core.3.dll",
       "mkl_tbb_thread.3.dll", "mkl_sequential.3.dll", "mkl_vml_avx2.3.dll", "mkl_vml_def.3.dll", "mkl_vml_mc3.3.dll",
       "MKL_VML_AVX512.3.DLL")
LIBICONV = ("iconv.dll", "charset.dll")     # the LGPL DLLs of Windows (libxml2 used them; the folder has no other LGPL library)
SQLITE_AND_ICU = ("libsqlite3.so.0", "libsqlite3.3.55.0.dylib", "libsqlite3.dylib", "libicudata.79.1.dylib", "libicuuc.so.78",
                  "libicui18n.79.dylib", "libicutest.79.1.dylib", "sqlite3.dll", "icudt79.dll", "icuuc79.dll", "icuin79.dll",
                  "icuio79.dll", "icutu79.dll", "ICUDT79.DLL")


@pytest.mark.parametrize("system", ["win32", "linux", "darwin"])
def test_sqlite_and_icu_are_left_out_everywhere(system):
    for name in SQLITE_AND_ICU:
        assert left_out.is_left_out(name, system), name
        assert left_out.is_left_out("_internal/" + name, system), name
        assert left_out.is_left_out("_internal\\bin\\" + name, system), name


NVIDIA = ("libcuda.so.1", "libcuda.so", "libcuda.1.dylib", "libcudart.so.12", "libcublas.so.12", "libcublasLt.so.12", "libnvrtc.so.12",
          "libnvJitLink.so.12", "libnvidia-ptxjitcompiler.so.1", "libnvvm.so.4", "libcudnn.so.9", "libnccl.so.2", "nvcuda.dll",
          "cudart64_12.dll", "cublas64_12.dll", "cublasLt64_12.dll", "nvrtc64_120_0.dll", "nvrtc-builtins64_129.dll",
          "nvJitLink_120_0.dll", "nvml.dll", "cudnn64_9.dll", "NVCUDA.DLL")


@pytest.mark.parametrize("system", ["win32", "linux", "darwin"])
def test_nvidias_libraries_never_go_into_the_folder(system):
    """`takanawa --gpu` opens the driver that the user has and loads PTX: no CUDA library comes with takanawa, and a libcuda
    that did come would be opened in place of the driver."""
    for name in NVIDIA:
        assert left_out.is_left_out(name, system), name
        assert left_out.is_left_out("_internal/" + name, system), name
        assert left_out.is_left_out("_internal\\bin\\" + name, system), name


def test_what_takanawa_needs_is_not_taken_for_an_nvidia_library():
    """Names that look near but are not NVIDIA's CUDA (and the parts that takanawa keeps) stay."""
    for name in ("product.ptx", "_rows.so", "_rows.dylib", "_rows.dll", "libopenblas.0.dylib", "libgfortran.so.5", "python314.dll",
                 "numpy_cuda_notes.txt", "scudda.so", "libcurl.so.4", "libnvme.so"):
        for system in ("win32", "linux", "darwin"):
            assert not left_out.is_left_out(name, system), (name, system)
    assert not left_out.is_left_out("takanawa/product.ptx", "linux")


def test_the_unused_parts_of_mkl_are_left_out_on_windows_only():
    for name in MKL:
        assert left_out.is_left_out(name, "win32"), name
        assert not left_out.is_left_out(name, "linux"), name
        assert not left_out.is_left_out(name, "darwin"), name


def test_libiconv_is_left_out_on_windows_only():
    for name in LIBICONV:
        assert left_out.is_left_out(name, "win32"), name
        assert left_out.is_left_out("_internal/" + name, "win32"), name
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
    assert 'os.environ.get("TAKANAWA_KEEP_LEFT_OUT") == "1"' in spec      # only the value 1 keeps everything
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


MAGIC = {"win32": b"MZ", "linux": b"\x7fELF", "darwin": b"\xcf\xfa\xed\xfe"}
LIBRARY_NAME = {"win32": "helper.dll", "linux": "libhelper.so.1", "darwin": "libhelper.dylib"}


class _Import:
    def __init__(self, dll):
        self.dll = dll.encode("latin-1")


def fake_pefile(monkeypatch, imports=(), delay=(), broken=False):
    """A stand-in for the pefile module (PyInstaller brings the real one on Windows), which checks what check_left_out.py asks of
    it: as pefile does, a directory is read only when it is asked for, so the delay-load table is there only when it is asked for."""
    module = types.ModuleType("pefile")

    class PEFormatError(Exception):
        pass

    class PE:
        def __init__(self, path, fast_load=False):
            if broken:
                raise PEFormatError("Invalid NT Headers signature")

        def parse_data_directories(self, directories):
            if module.DIRECTORY_ENTRY["IMAGE_DIRECTORY_ENTRY_IMPORT"] in directories:
                self.DIRECTORY_ENTRY_IMPORT = [_Import(name) for name in imports]
            if module.DIRECTORY_ENTRY["IMAGE_DIRECTORY_ENTRY_DELAY_IMPORT"] in directories:
                self.DIRECTORY_ENTRY_DELAY_IMPORT = [_Import(name) for name in delay]

        def close(self):
            pass

    module.PEFormatError = PEFormatError
    module.PE = PE
    module.DIRECTORY_ENTRY = {"IMAGE_DIRECTORY_ENTRY_IMPORT": 1, "IMAGE_DIRECTORY_ENTRY_DELAY_IMPORT": 13}
    monkeypatch.setitem(sys.modules, "pefile", module)


def binary_folder(tmp_path, system, *names):
    """A folder whose files start with the magic of `system` and go on with zeros (so a tool cannot read them)."""
    folder = tmp_path / "takanawa_x"
    for name in names:
        path = folder / "_internal" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(MAGIC[system] + b"\0" * 64)
    return folder


@pytest.mark.parametrize("system", ["win32", "linux", "darwin"])
def test_a_shared_library_that_cannot_be_read_is_named_and_fails(tmp_path, capsys, monkeypatch, system):
    if system == "win32":
        fake_pefile(monkeypatch, broken=True)
    elif not shutil.which({"linux": "objdump", "darwin": "otool"}[system]):
        pytest.skip("the tool that reads this system's libraries is not here")
    folder = binary_folder(tmp_path, system, LIBRARY_NAME[system])
    assert check_left_out.main([str(folder), "--system", system]) == 1
    assert "_internal%s%s is a shared library and cannot be read" % (os.sep, LIBRARY_NAME[system]) in capsys.readouterr().out


def test_a_folder_in_which_no_shared_library_can_be_read_fails_unless_the_dependencies_are_not_read(tmp_path, capsys):
    # a file with the name of a library that is text is not a binary, so it is not read and does not count
    folder = folder_with(tmp_path, "takanawa.exe", "libtext.so")
    assert check_left_out.main([str(folder), "--system", "linux"]) == 1
    assert "no shared library of the folder could be read" in capsys.readouterr().out
    assert check_left_out.main([str(folder), "--system", "linux", "--no-dependencies"]) == 0


def test_the_delay_load_imports_of_a_windows_library_are_read_as_the_import_table_is(tmp_path, capsys, monkeypatch):
    fake_pefile(monkeypatch, imports=("KERNEL32.dll",), delay=("mkl_tbb_thread.2.dll",))
    folder = binary_folder(tmp_path, "win32", "mkl_rt.2.dll")
    assert check_left_out.main([str(folder), "--system", "win32"]) == 1
    assert "_internal%smkl_rt.2.dll asks for mkl_tbb_thread.2.dll, which is left out" % os.sep in capsys.readouterr().out


def test_a_windows_library_whose_imports_are_all_kept_passes(tmp_path, monkeypatch):
    fake_pefile(monkeypatch, imports=("KERNEL32.dll",), delay=("mkl_def.2.dll",))
    folder = binary_folder(tmp_path, "win32", "mkl_rt.2.dll")
    assert check_left_out.main([str(folder), "--system", "win32"]) == 0


# ---- packaging/entry.py ----------------------------------------------------------------------------

def run_entry(monkeypatch, platform, user_value):
    import gc

    import takanawa.cli
    monkeypatch.setattr(takanawa.cli, "main", lambda: 0)
    # (`entry` ends the process with os._exit and holds the collector back: neither in the process of the tests)
    monkeypatch.setattr(takanawa.cli, "leave", sys.exit)
    monkeypatch.setattr(takanawa.cli, "_started_by_entry", False)
    monkeypatch.setattr(gc, "disable", lambda: None)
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


def test_the_entry_sets_the_variable_before_takanawa_cli_is_imported(tmp_path):
    """A stand-in takanawa.cli records the variable when it is imported (numpy, which reads it, is imported by takanawa.cli),
    and entry.py runs as on Windows (sys.platform is set to win32 in a child process, so as not to touch this one)."""
    package = tmp_path / "takanawa"
    package.mkdir()
    (package / "__init__.py").write_text("", encoding="utf-8")
    (package / "cli.py").write_text(
        "import os\n"
        "AT_IMPORT = os.environ.get('MKL_THREADING_LAYER')\n"
        "def main():\n"
        "    print('at import', AT_IMPORT, 'in main', os.environ.get('MKL_THREADING_LAYER'))\n"
        "    return 0\n"
        "def entry():\n"
        "    raise SystemExit(main())\n", encoding="utf-8")
    driver = "import runpy, sys\nsys.platform = 'win32'\nrunpy.run_path(%r, run_name='__main__')\n" % str(ROOT / "packaging/entry.py")
    env = dict(os.environ, PYTHONPATH=str(tmp_path), MKL_THREADING_LAYER="TBB")
    result = subprocess.run([sys.executable, "-c", driver], env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "at import INTEL in main INTEL"
