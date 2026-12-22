"""The BLAS and LAPACK functions of the library that numpy has loaded (OpenBLAS, or MKL in the Windows environments), and
the number of its threads.

They are called with ctypes, which lets the GIL go: numpy's own product makes the full matrix where half is enough, and
scipy.linalg takes 0.1 s to import.  Only a library that is already in the process is used (a second copy of a BLAS can
stop a Windows process).
"""

from __future__ import annotations

import contextlib
import ctypes
import os
import re
import sys

NAMES = ("openblas", "mkl_rt")
_functions = {}
_libraries = None


def _loaded():
    """The paths of the libraries in this process."""
    if sys.platform == "darwin":
        dyld = ctypes.CDLL(None)
        dyld._dyld_image_count.restype = ctypes.c_uint32
        dyld._dyld_get_image_name.restype = ctypes.c_char_p
        dyld._dyld_get_image_name.argtypes = [ctypes.c_uint32]
        names = (dyld._dyld_get_image_name(i) for i in range(dyld._dyld_image_count()))
        return [name.decode() for name in names if name]
    if sys.platform == "win32":
        pointer, number = ctypes.c_void_p, ctypes.c_ulong
        kernel32, psapi = ctypes.WinDLL("kernel32"), ctypes.WinDLL("psapi")
        kernel32.GetCurrentProcess.restype = pointer
        psapi.EnumProcessModules.argtypes = [pointer, ctypes.POINTER(pointer), number, ctypes.POINTER(number)]
        psapi.GetModuleFileNameExW.argtypes = [pointer, pointer, ctypes.c_wchar_p, number]
        process, modules, needed = kernel32.GetCurrentProcess(), (pointer * 4096)(), number()
        if not psapi.EnumProcessModules(process, modules, ctypes.sizeof(modules), ctypes.byref(needed)):
            return []
        names, buffer = [], ctypes.create_unicode_buffer(32767)
        for module in modules[:min(needed.value // ctypes.sizeof(pointer), len(modules))]:
            if psapi.GetModuleFileNameExW(process, module, buffer, len(buffer)):
                names.append(buffer.value)
        return names
    try:
        with open("/proc/self/maps") as maps:
            lines = [line.split(None, 5) for line in maps]
    except OSError:
        return []
    return [re.sub(r" \(deleted\)$", "", parts[5].strip()) for parts in lines if len(parts) == 6]


def libraries():
    """The BLAS libraries in this process, as ctypes libraries (found once: numpy has loaded its own by then)."""
    global _libraries
    if _libraries is None:
        _libraries = []
        if sys.platform == "darwin" and os.environ.get("TAKANAWA_FP32_BLAS") == "accelerate":
            # a measure for the single precision study (docs/findings/fp32.md), not a feature: D-128 keeps Accelerate out
            _libraries.append(ctypes.CDLL("/System/Library/Frameworks/Accelerate.framework/Accelerate"))
        for path in dict.fromkeys(_loaded()):
            if any(name in os.path.basename(path).lower() for name in NAMES):
                with contextlib.suppress(OSError):
                    _libraries.append(ctypes.CDLL(path))
    return _libraries


def function(*names):
    """The first of `names` that a library has, or None."""
    if names not in _functions:
        _functions[names] = next((getattr(library, name) for library in libraries() for name in names
                                  if hasattr(library, name)), None)
        if _functions[names] is not None:
            _functions[names].restype = None
    return _functions[names]


def dsyrk():
    """cblas_dsyrk with its argument types, or None."""
    found = function("cblas_dsyrk")
    if found is not None:
        number, pointer, real = ctypes.c_int, ctypes.c_void_p, ctypes.c_double
        found.argtypes = [number] * 5 + [real, pointer, number, real, pointer, number]
    return found


def ssyrk():
    """cblas_ssyrk with its argument types, or None."""
    found = function("cblas_ssyrk")
    if found is not None:
        number, pointer, real = ctypes.c_int, ctypes.c_void_p, ctypes.c_float
        found.argtypes = [number] * 5 + [real, pointer, number, real, pointer, number]
    return found


def ssyr2k():
    """cblas_ssyr2k with its argument types, or None."""
    found = function("cblas_ssyr2k")
    if found is not None:
        number, pointer, real = ctypes.c_int, ctypes.c_void_p, ctypes.c_float
        found.argtypes = [number] * 5 + [real, pointer, number, pointer, number, real, pointer, number]
    return found


def dspmv():
    """cblas_dspmv with its argument types, or None."""
    found = function("cblas_dspmv")
    if found is not None:
        number, pointer, real = ctypes.c_int, ctypes.c_void_p, ctypes.c_double
        found.argtypes = [number] * 3 + [real, pointer, pointer, number, real, pointer, number]
    return found


@contextlib.contextmanager
def threads(count):
    """The BLAS with `count` threads inside the block."""
    changed = []
    for library in libraries():
        for setter, getter in (("openblas_set_num_threads", "openblas_get_num_threads"),
                               ("MKL_Set_Num_Threads", "MKL_Get_Max_Threads")):
            if hasattr(library, setter) and hasattr(library, getter):
                changed.append((getattr(library, setter), getattr(library, getter)()))
                getattr(library, setter)(count)
                break
    try:
        yield
    finally:
        for setter, before in changed:
            setter(before)
