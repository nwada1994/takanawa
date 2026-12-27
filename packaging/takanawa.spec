# PyInstaller spec: a folder with Python and cctbx inside, and the executable
# `takanawa` (`takanawa.exe` on Windows) in it, built on each OS from that OS's
# conda environment (PyInstaller cannot build for another OS):
#   bin/takanawa_applesilicon/    macOS arm64
#   bin/takanawa_linux_x86_64/    Linux x86_64
#   bin/takanawa_linux_arm64/     Linux arm64 (aarch64)
#   bin/takanawa_windows_x86_64/  Windows x86_64
# scripts/build_binary.sh builds it (the Mac and Linux of the project env, and the
# environments that .github/workflows/build.yml makes on the GitHub runners).
#
# Why a folder (onedir) and not one file (onefile): a onefile executable unpacks
# its whole content to a temporary folder at every start, and macOS checks each
# new file it finds there, which makes every start slow. The folder runs in
# place. What is handed out is one file all the same: packaging/onefile packs the
# folder into an executable that unpacks it once, into the user's cache.
#
# A conda environment on Windows is laid out differently from Mac and Linux:
# cctbx's Boost.Python extensions are `Lib/*.pyd` (not `lib/pythonX.Y/lib-dynload/*.so`),
# the DLLs they use are in `Library/bin`, and libtbx's environment file is
# `Library/share/cctbx/libtbx_env` (libtbx looks for it there on win32).
import fnmatch
import glob
import os
import platform
import sys

folder, arch = {("Darwin", "arm64"): ("takanawa_applesilicon", "arm64"),
                ("Linux", "x86_64"): ("takanawa_linux_x86_64", None),
                ("Linux", "aarch64"): ("takanawa_linux_arm64", None),
                ("Windows", "amd64"): ("takanawa_windows_x86_64", None),
                }[(platform.system(), platform.machine().lower())]

prefix = sys.prefix
here = os.path.dirname(os.path.abspath(SPEC))
root = os.path.dirname(here)
if sys.platform == "win32":
    extension_dir = os.path.join(prefix, "Lib")
    extension_glob = "*_ext*.pyd"
    libtbx_env = os.path.join(prefix, "Library", "share", "cctbx", "libtbx_env")
    libtbx_env_dest = os.path.join("Library", "share", "cctbx")
else:
    extension_dir = os.path.join(prefix, "lib", "python%d.%d" % sys.version_info[:2], "lib-dynload")
    extension_glob = "*_ext*.so"
    libtbx_env = os.path.join(prefix, "share", "cctbx", "libtbx_env")
    libtbx_env_dest = os.path.join("share", "cctbx")

# cctbx loads its Boost.Python extensions by name (boost_adaptbx import_ext),
# which PyInstaller cannot see; list the families takanawa uses.
families = ("cctbx_", "scitbx_", "smtbx_", "boost_python_meta", "boost_optional",
            "boost_rational", "boost_tuple", "std_pair", "iotbx_shelx", "iotbx_cif",
            "xcif")
extensions = sorted(
    os.path.basename(f).split(".")[0]
    for f in glob.glob(os.path.join(extension_dir, extension_glob))
    if os.path.basename(f).startswith(families))
assert extensions, "no cctbx extension modules in " + extension_dir

# takanawa's C++ kernel (scripts/build_native.sh, which scripts/build_binary.sh runs first); native_rows.py looks for it
# beside itself
kernel = sorted(f for suffix in ("dylib", "so", "dll")
                for f in glob.glob(os.path.join(root, "src", "takanawa", "_rows*." + suffix)))
assert kernel, "the C++ kernel is not built (scripts/build_native.sh)"

# takanawa's CUDA kernels as PTX (src/takanawa/cg.ptx, matrix.ptx, product.ptx, rows.ptx and solve.ptx, in git, made by scripts/build_ptx.sh): text that the NVIDIA
# driver compiles for the card, which `takanawa --gpu` loads (gpu.py and gpu_rows.py look for them beside themselves).  Nothing of NVIDIA's goes into the
# folder: no CUDA runtime, no cuBLAS, and not the driver (libcuda.so.1, nvcuda.dll), which is the user's own
# (packaging/left_out.py leaves such names out whatever brings them, scripts/dev/check_left_out.py checks the folder).
ptx = [os.path.join(root, "src", "takanawa", name) for name in ("cg.ptx", "matrix.ptx", "product.ptx", "rows.ptx", "solve.ptx")]
for f in ptx:
    assert os.path.isfile(f), "the PTX of a CUDA kernel is missing (git has it; scripts/build_ptx.sh makes it): " + f

a = Analysis(
    [os.path.join(here, "entry.py")],
    pathex=[os.path.join(root, "src")],
    hiddenimports=extensions,
    # libtbx reads its environment from <prefix>/share/cctbx/libtbx_env
    # (<prefix>/Library/share/cctbx/libtbx_env on Windows)
    datas=[(libtbx_env, libtbx_env_dest)] + [(f, "takanawa") for f in ptx],
    binaries=[(f, "takanawa") for f in kernel],
    # GPL/LGPL code that takanawa never loads stays out of the executable:
    # readline (GPL-3), ANN (LGPL-2.1), CMA-ES (LGPL-2.1), CCP4's MTZ library
    # (LGPL-3), and rstbx, which links ANN.
    # certifi (MPL-2.0 with cacert.pem) is not used: libtbx.env_config imports it
    # only inside the build-time dispatcher writer, in a try/except ImportError.
    # sqlite3 is not used (nothing of takanawa, cctbx or libtbx imports it); its libraries come by another way, below.
    excludes=["tkinter", "matplotlib", "IPython", "wx", "PyQt5", "PySide2",
              "mmtbx", "pytest", "readline", "rlcompleter", "annlib_ext",
              "annlib_adaptbx", "cma_es", "cma_es_ext", "iotbx.mtz",
              "iotbx_mtz_ext", "rstbx", "certifi", "sqlite3",
              # setuptools is in the environment for the tools that build cctbx and is found by the analysis, and PyInstaller's runtime hook for
              # it then imports it at every start of the executable: 76 ms, more than half of the start of the one file.  A refinement never uses it
              "setuptools", "pkg_resources", "_distutils_hack", "wheel"],
    noarchive=False,
)
# numpy's hook collects every shared library of numpy's conda dependencies,
# python's among them, which brings in GNU readline (GPL-3); drop it.
gpl = ("libreadline", "libhistory")
a.binaries = [e for e in a.binaries if not os.path.basename(e[0]).startswith(gpl)]
a.datas = [e for e in a.datas if not os.path.basename(e[0]).startswith(gpl)]
# Windows: the Microsoft runtime is not put in the folder. The conda packages vc14_runtime,
# vcomp14 and ucrt carry Microsoft's terms, which forbid shipping them with an application
# (spec §11, D-139). Users install Microsoft's Visual C++ Redistributable instead
# (packaging/readme/windows_x86_64.txt, section 1). The names are the DLLs of those packages
# and the API-set stubs of the Universal CRT (the runner's System32 supplies them for the build).
if sys.platform == "win32":
    microsoft_runtime = ("vcruntime140*.dll", "msvcp140*.dll", "vcomp140*.dll", "concrt140*.dll",
                         "vccorlib140*.dll", "vcamp140*.dll", "ucrtbase.dll", "api-ms-win-*.dll")
    a.binaries = [e for e in a.binaries
                  if not any(fnmatch.fnmatch(os.path.basename(e[0]).lower(), p) for p in microsoft_runtime)]
# Libraries that nothing of takanawa uses (packaging/left_out.py): SQLite and ICU, and on Windows the parts of Intel MKL that
# are not the Intel OpenMP threading layer and the dense BLAS and LAPACK. numpy's hook collects them as dependencies, so
# excluding the module sqlite3 does not keep them out. What is left out is listed in the build log, and
# scripts/dev/check_left_out.py checks the folder.  TAKANAWA_KEEP_LEFT_OUT=1 leaves nothing out: the folder to measure against
# (docs/findings/ci-build.md, section 13).
sys.path.insert(0, here)
import left_out
keep_all = os.environ.get("TAKANAWA_KEEP_LEFT_OUT") == "1"
def leave_out(entry):
    return not keep_all and left_out.is_left_out(entry[0], sys.platform)
left = [e for e in list(a.binaries) + list(a.datas) if leave_out(e)]
a.binaries = [e for e in a.binaries if not leave_out(e)]
a.datas = [e for e in a.datas if not leave_out(e)]
print("LEFT OUT of the folder (packaging/left_out.py): %d files" % len(left))
for e in sorted(left):
    print("LEFT OUT %10s  %s" % (os.path.getsize(e[1]) if os.path.isfile(e[1]) else "-", e[0]))
# The modules of the program (366 of the 1500 in the archive are loaded by a run) are stored in it, not compressed: inflating them took 33 ms of
# every start.  The one file packs the folder with its own deflate (packaging/onefile), so it is no larger (98.3 MB, not 99.0 MB); the folder it
# unpacks is 19 MB larger.  `_COMPRESSION_LEVEL` is the setting that PyInstaller's PYINSTALLER_ZLIB_COMPRESSION_LEVEL gives (6.22); a PyInstaller
# without it stops the build here, to be looked at.
from PyInstaller.archive import writers
assert hasattr(writers.ZlibArchiveWriter, "_COMPRESSION_LEVEL"), "PyInstaller has no longer the compression level of its PYZ archive under this name"
writers.ZlibArchiveWriter._COMPRESSION_LEVEL = 0
pyz = PYZ(a.pure)
exe = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name="takanawa",
    console=True,
    upx=False,
    target_arch=arch,
)
coll = COLLECT(
    exe, a.binaries, a.datas,
    upx=False,
    name=folder,
)
