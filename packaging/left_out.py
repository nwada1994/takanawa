"""The shared libraries that the folder of PyInstaller is made without (packaging/takanawa.spec leaves them out;
scripts/dev/check_left_out.py, which .github/workflows/build.yml runs, checks that none is left in the folder).

PyInstaller's hook for numpy collects every shared library of numpy's conda dependencies, which brings in the libraries of
Python's own dependencies that takanawa and cctbx do not use.  The dependencies of Python that come in this way are SQLite and
ICU only (and NVIDIA's CUDA libraries, which nothing brings in today, for `takanawa --gpu` uses the user's driver only); MKL, TBB, hwloc and libxml2 come in as dependencies of numpy's BLAS (mkl), and are in the list for Windows only, and so
is libiconv, which libxml2 uses.  The names are matched without regard to case, on the file name only, with the wildcards of
fnmatch.
"""
import fnmatch
import re

# SQLite and the ICU that it is built with (about 19 MB packed on Windows, 13 to 19 MB on the others).  Python's sqlite3 is
# not imported by takanawa, cctbx or libtbx, and the folder has no _sqlite3 extension; nothing else in the folder links ICU
# (on Windows libxml2 does, and it is left out too, below).
SQLITE_AND_ICU = (
    "libsqlite3*",          # Linux, macOS
    "libicu*",              # Linux, macOS
    "sqlite3.dll",          # Windows
    "icu*.dll",             # Windows: icudt (the data, 33.6 MB), icuuc, icuin, icuio, icutu, icutest
)

# NVIDIA's libraries, on every system: none is part of takanawa's folder.  `takanawa --gpu` opens the driver that the user has
# (libcuda.so.1 of the NVIDIA driver on Linux, nvcuda.dll of System32 on Windows) and the kernel is PTX that the driver compiles,
# so no CUDA runtime, cuBLAS, NVRTC or the like is needed, and none that came in by accident (a conda package that depends on
# one) may stay: a libcuda.so.1 inside the folder would be opened instead of the driver, the folder being in the library path of
# the one file's launcher.  (The names of the files of NVIDIA's CUDA 12 and 13 on Linux and Windows.)
NVIDIA = (
    "libcuda.so*", "libcuda.dylib", "libcuda.*.dylib",
    "libcudart*", "libcublas*", "libnvrtc*", "libnvjitlink*", "libnvidia-*", "libnvvm*", "libcudnn*", "libcufft*", "libcurand*",
    "libcusolver*", "libcusparse*", "libnpp*", "libnvtoolsext*", "libnvperf*", "libnccl*", "libnvml*",
    "nvcuda.dll", "nvcuda64.dll", "cudart*.dll", "cublas*.dll", "nvrtc*.dll", "nvjitlink*.dll", "nvml.dll", "cudnn*.dll",
    "cufft*.dll", "curand*.dll", "cusolver*.dll", "cusparse*.dll", "nppc*.dll", "nvtoolsext*.dll", "nccl*.dll",
)

# Windows: Intel MKL has the BLAS and LAPACK that numpy, scipy and cctbx call in one library, mkl_rt, which opens its parts by
# name when it needs them.  takanawa uses the Intel OpenMP threading layer (MKL_THREADING_LAYER=INTEL, which packaging/entry.py
# sets) and the dense BLAS and LAPACK only, so these are never opened: the MPI parts (ScaLAPACK, BLACS, cluster FFT), the
# other threading layers (TBB, sequential), TBB with its thread manager (tcm) and hwloc, which only the TBB layer needs, and the
# vector math (VML).  libxml2 goes with hwloc, which uses it, and it is the library that asks for ICU
# (scripts/dev/check_left_out.py finds out when a library that stays asks for something that is left out).
MKL_NOT_USED = (
    "mkl_scalapack_*",
    "mkl_blacs_*",
    "mkl_cdft_core*",
    "mkl_tbb_thread*",
    "tbb*",
    "tcm*",
    "hwloc*",
    "libxml2*",
    "mkl_sequential*",
    "mkl_vml_*",
)


# Windows: libiconv (LGPL-2.1, the conda package libiconv: these two DLLs, and no versioned names in the folder).  libxml2, which
# used it, is left out above, and no other file of the folder asks for iconv (`check_left_out.py --who iconv.dll`), so these go
# too.  Then the Windows folder has no LGPL library: the LGPL that cctbx-base's license states is for parts that the folder does
# not have (scripts/dev/lgpl_sources.py, LGPL_NOT_IN_FOLDER).
LIBICONV = (
    "iconv.dll",            # Windows
    "charset.dll",          # Windows
)


def patterns(system):
    """The patterns of the files left out of the folder of `system` (sys.platform)."""
    return SQLITE_AND_ICU + NVIDIA + (MKL_NOT_USED + LIBICONV if system == "win32" else ())


def is_left_out(path, system):
    """Whether the file at `path` (with / or \\) is left out of the folder of `system`."""
    name = re.split(r"[\\/]", str(path))[-1].lower()
    return any(fnmatch.fnmatchcase(name, pattern) for pattern in patterns(system))
