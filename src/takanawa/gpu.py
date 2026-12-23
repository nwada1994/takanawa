"""An NVIDIA GPU for the product of the normal equations, through the CUDA driver (docs/findings/gpu.md; `takanawa --gpu`).

Only the driver is used, by `ctypes`: `libcuda.so.1` (Linux) or `nvcuda.dll` of System32 (Windows), opened when it is asked
for, so that this module imports on a machine without one (macOS, a PC without an NVIDIA card) and says why the GPU cannot be
used.  No CUDA runtime library and no NVIDIA package of Python is needed.  The kernel is takanawa's own (native/product.cu),
compiled to PTX (scripts/build_ptx.sh, product.ptx in git), which the driver compiles for the card when the module is loaded.

What the kernel makes: for a block of rows A (n x p float32, row-major, the rows already multiplied by sqrt(w)), the upper
triangle of A^T A added, as double, to the p x p double sum D that stays on the card; so the sum over the blocks is made on the
card, in the order in which the blocks are submitted (`Product.add`).  A block that the host made in double (a block of rows
beyond float's range) is added with `Product.add_double`.  `Product.finish` brings D back.

What `takanawa --gpu` asks for is kept in `PLAN` (`configure`, `begin`, `plan`, `choose`, `end_cycles`, `finish`): `plan` is
called once the structure is known (job.refine_files, before the first evaluation) and decides from its size whether the card is
faster than the CPU: a small structure never touches the card, and the card of a big one is opened in a thread of its own while the
run goes on to its first sum.  The first sum (`choose`) takes the card, and writes one line of the .lst (`GPU: ...`) or, when no
card can be used, one line on the screen and in the .lst; a failure in the middle of the run gives the card back, says so in one
line and leaves the rest of the work to the CPU.  Without `--gpu` nothing of this runs.

Threads: a CUDA context is current for one thread at a time, so every thread that calls into the driver binds the context first
(`Device.bind`; the primary context of the device is shared by all the threads).  Streams may be given commands by several
threads, but the order of the commands is then the order in which the calls return: `Product.add` is called by one thread at a
time (native_rows.InOrder), in the order of the blocks.  Waits are polled (`Device.poll`) with a limit, not blocked in the
driver, so that a card that does not answer does not stop the run for ever.
"""

from __future__ import annotations

import atexit
import collections
import ctypes
import logging
import os
import sys
import threading
import time
import weakref
from pathlib import Path

import numpy as np

LOG = logging.getLogger("takanawa.gpu")

PTX = Path(__file__).resolve().parent / "product.ptx"      # scripts/build_ptx.sh
USED = collections.Counter()        # what this process made on the card: sums, blocks, blocks in double (for tests and probes)

# The first driver that reads each `.version` of PTX (the PTX ISA documentation, Release History: "PTX ISA 8.0, CUDA 12.0,
# driver r525").  An older driver answers CUDA_ERROR_UNSUPPORTED_PTX_VERSION.
PTX_DRIVER = {"8.0": 525}
WAIT_LIMIT = 60.0       # seconds that a wait for the card may take (a block takes milliseconds); then the card is given up
# The structure is too small for the card when W = cycles x n x p x (p + ROWS) is below SMALL x (threads / 6)^0.6: what the card saves
# the CPU (the rows of the normal equations, ~ n p, and their product, ~ n p^2: 1.34e-12 W seconds on 6 threads) does not pay for its
# fixed cost of 0.15 s (the start, the first copies, the sum back).  Measured on a GTX 1080 Ti and a Ryzen 5 3500: docs/findings/gpu.md
SMALL = 1.2e11
ROWS = 1700             # the rows cost as much as the product of a block with p + 1700 columns, per row of the data
THREADS_EXPONENT = 0.6  # the CPU's time that the card saves, against the number of threads (the part that is not threaded does not shrink)
HEADROOM = 256 * 2 ** 20            # free memory that is left on the card besides what the product asks for
LOAD_LIBRARY_SEARCH_SYSTEM32 = 0x800
EARLY_STAGE = None      # what `begin` starts at the start of a run: None (nothing: `plan` does it), "driver" (cuInit) or "card"


_c_int, _c_uint, _c_size, _c_void = ctypes.c_int, ctypes.c_uint, ctypes.c_size_t, ctypes.c_void_p
_ptr = ctypes.POINTER
_dev_ptr = ctypes.c_uint64          # CUdeviceptr: unsigned long long (cuda.h, CUdeviceptr_v2)

# The names are those of the driver's symbols: the `_v2` ones are what cuda.h's `#define` makes of the plain names
# (cuda.h of CUDA 12.9: cuMemAlloc -> cuMemAlloc_v2, cuMemFree -> cuMemFree_v2, cuMemGetInfo -> cuMemGetInfo_v2,
# cuDeviceTotalMem -> cuDeviceTotalMem_v2, cuMemcpyHtoDAsync -> cuMemcpyHtoDAsync_v2, cuMemcpyDtoH -> cuMemcpyDtoH_v2,
# cuStreamDestroy -> cuStreamDestroy_v2, cuEventDestroy -> cuEventDestroy_v2, cuDevicePrimaryCtxRelease ->
# cuDevicePrimaryCtxRelease_v2, cuDevicePrimaryCtxSetFlags -> cuDevicePrimaryCtxSetFlags_v2); the others keep their name.
_FUNCTIONS = {
    "cuInit": [_c_uint],
    "cuDriverGetVersion": [_ptr(_c_int)],
    "cuGetErrorName": [_c_int, _ptr(ctypes.c_char_p)],
    "cuGetErrorString": [_c_int, _ptr(ctypes.c_char_p)],
    "cuDeviceGetCount": [_ptr(_c_int)],
    "cuDeviceGet": [_ptr(_c_int), _c_int],
    "cuDeviceGetName": [ctypes.c_char_p, _c_int, _c_int],
    "cuDeviceTotalMem_v2": [_ptr(_c_size), _c_int],
    "cuDeviceGetAttribute": [_ptr(_c_int), _c_int, _c_int],
    "cuDevicePrimaryCtxSetFlags_v2": [_c_int, _c_uint],
    "cuDevicePrimaryCtxRetain": [_ptr(_c_void), _c_int],
    "cuDevicePrimaryCtxRelease_v2": [_c_int],
    "cuCtxSetCurrent": [_c_void],
    "cuCtxGetCurrent": [_ptr(_c_void)],
    "cuCtxSynchronize": [],
    "cuMemGetInfo_v2": [_ptr(_c_size), _ptr(_c_size)],
    "cuMemAlloc_v2": [_ptr(_dev_ptr), _c_size],
    "cuMemFree_v2": [_dev_ptr],
    "cuMemHostAlloc": [_ptr(_c_void), _c_size, _c_uint],
    "cuMemFreeHost": [_c_void],
    "cuMemcpyHtoDAsync_v2": [_dev_ptr, _c_void, _c_size, _c_void],
    "cuMemcpyHtoD_v2": [_dev_ptr, _c_void, _c_size],
    "cuMemcpyDtoH_v2": [_c_void, _dev_ptr, _c_size],
    "cuMemcpyDtoHAsync_v2": [_c_void, _dev_ptr, _c_size, _c_void],
    "cuMemsetD32Async": [_dev_ptr, _c_uint, _c_size, _c_void],
    "cuModuleLoadDataEx": [_ptr(_c_void), ctypes.c_char_p, _c_uint, _ptr(_c_int), _ptr(_c_void)],
    "cuModuleGetFunction": [_ptr(_c_void), _c_void, ctypes.c_char_p],
    "cuModuleGetGlobal_v2": [_ptr(_dev_ptr), _ptr(_c_size), _c_void, ctypes.c_char_p],
    "cuModuleUnload": [_c_void],
    "cuStreamCreate": [_ptr(_c_void), _c_uint],
    "cuStreamSynchronize": [_c_void],
    "cuStreamQuery": [_c_void],
    "cuStreamWaitEvent": [_c_void, _c_void, _c_uint],
    "cuStreamDestroy_v2": [_c_void],
    "cuEventCreate": [_ptr(_c_void), _c_uint],
    "cuEventRecord": [_c_void, _c_void],
    "cuEventSynchronize": [_c_void],
    "cuEventQuery": [_c_void],
    "cuEventElapsedTime": [_ptr(ctypes.c_float), _c_void, _c_void],
    "cuEventDestroy_v2": [_c_void],
    "cuLaunchKernel": [_c_void, _c_uint, _c_uint, _c_uint, _c_uint, _c_uint, _c_uint, _c_uint, _c_void,
                       _ptr(_c_void), _ptr(_c_void)],
}
# the values of cuda.h (CUDA 12.9)
CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT = 16
CU_DEVICE_ATTRIBUTE_CLOCK_RATE = 13
CU_DEVICE_ATTRIBUTE_COMPUTE_MODE = 20
CU_DEVICE_ATTRIBUTE_MEMORY_CLOCK_RATE = 36
CU_DEVICE_ATTRIBUTE_GLOBAL_MEMORY_BUS_WIDTH = 37
CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR = 75
CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR = 76
CU_DEVICE_ATTRIBUTE_ASYNC_ENGINE_COUNT = 40
CU_DEVICE_ATTRIBUTE_KERNEL_EXEC_TIMEOUT = 17
CU_DEVICE_ATTRIBUTE_INTEGRATED = 18
CU_DEVICE_ATTRIBUTE_PCI_BUS_ID = 33
CU_DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK = 8
CU_COMPUTEMODE_PROHIBITED = 2
CU_CTX_SCHED_BLOCKING_SYNC = 0x04
CU_EVENT_BLOCKING_SYNC = 0x1
CU_EVENT_DISABLE_TIMING = 0x2
CU_STREAM_NON_BLOCKING = 0x1
CU_JIT_INFO_LOG_BUFFER = 3
CU_JIT_INFO_LOG_BUFFER_SIZE_BYTES = 4
CU_JIT_ERROR_LOG_BUFFER = 5
CU_JIT_ERROR_LOG_BUFFER_SIZE_BYTES = 6
CUDA_ERROR_NOT_READY = 600
CUDA_ERROR_UNSUPPORTED_PTX_VERSION = 222
CUDA_ERROR_NO_BINARY_FOR_GPU = 209
CUDA_ERROR_INVALID_PTX = 218

# FP32 cores of a multiprocessor by compute capability (CUDA C++ Programming Guide, "Compute Capabilities", table of the
# arithmetic instructions: results per clock cycle per multiprocessor of the 32-bit floating-point add, multiply, FMA)
CORES_PER_SM = {(5, 0): 128, (5, 2): 128, (5, 3): 128, (6, 0): 64, (6, 1): 128, (6, 2): 128, (7, 0): 64, (7, 2): 64,
                (7, 5): 64, (8, 0): 64, (8, 6): 128, (8, 7): 128, (8, 9): 128, (9, 0): 128}


class GpuError(RuntimeError):
    """A call of the driver failed (`code` is the CUresult), or the GPU cannot be used (`code` None)."""

    def __init__(self, message, code=None):
        super().__init__(message)
        self.code = code


class Cancelled(GpuError):
    """The card was being opened in the thread that `begin` starts, and the run no longer wants it (a small structure)."""


class Driver:
    """The functions of the driver library with their argument types (a 64-bit value is never cut to an int)."""

    def __init__(self, library):
        self.library = library
        for name, argtypes in _FUNCTIONS.items():
            function = getattr(library, name)
            function.argtypes = argtypes
            function.restype = _c_int
            setattr(self, name, function)

    def message(self, code):
        name, text = ctypes.c_char_p(), ctypes.c_char_p()
        if self.cuGetErrorName(code, ctypes.byref(name)) or self.cuGetErrorString(code, ctypes.byref(text)):
            return "CUDA error %d" % code
        return "%s (%s)" % (name.value.decode(), text.value.decode())

    def check(self, code, what):
        if code:
            raise GpuError("%s: %s" % (what, self.message(code)), code)


_library = None         # the Driver with its functions bound (the library is open); `driver()` adds cuInit
_driver = None          # ... and the answer of cuInit and cuDeviceGetCount
_library_reason = _driver_reason = None
_driver_lock = threading.RLock()


def _system_directory():
    """The System32 folder of Windows (GetSystemDirectoryW; not an environment variable or the working folder)."""
    buffer = ctypes.create_unicode_buffer(520)
    length = ctypes.WinDLL("kernel32").GetSystemDirectoryW(buffer, 520)
    if not 0 < length < 520:
        raise OSError("Windows does not tell where System32 is")
    return buffer.value


def _open_library():
    """The driver's library, opened where only the system puts it: `libcuda.so.1` through the loader of Linux; on Windows
    `nvcuda.dll` by its full path in System32, with the dependencies searched in System32 only (LOAD_LIBRARY_SEARCH_SYSTEM32),
    so that a file of that name in the working folder, next to the executable or on the PATH is never opened.  The functions of
    the driver are `__stdcall` on Windows (`CUDAAPI` of cuda.h; the x64 compiler ignores it), hence WinDLL."""
    if sys.platform == "darwin":
        raise OSError("macOS has no CUDA driver")
    if sys.platform == "win32":
        name = "nvcuda.dll"
        try:
            return ctypes.WinDLL(os.path.join(_system_directory(), name), winmode=LOAD_LIBRARY_SEARCH_SYSTEM32)
        except OSError as e:
            LOG.debug("%s cannot be opened: %s", name, e)
            raise OSError("the NVIDIA driver (%s) is not installed" % name) from None
    name = "libcuda.so.1"
    try:
        return ctypes.CDLL(name)
    except OSError as e:
        LOG.debug("%s cannot be opened: %s", name, e)
        raise OSError("the NVIDIA driver (%s) is not installed" % name) from None


def library():
    """The Driver with its functions bound, or raises GpuError with the reason that there is none: the library is not there (no
    driver, macOS).  Fast: nothing of the card is touched."""
    global _library, _library_reason
    with _driver_lock:
        if _library is not None:
            return _library
        if _library_reason is not None:
            raise GpuError(_library_reason)
        try:
            _library = Driver(_open_library())
        except (OSError, AttributeError) as e:
            _library_reason = str(e)
            raise GpuError(_library_reason) from None
        return _library


def driver():
    """The Driver after `cuInit`, or raises GpuError with the reason that there is none (the library is not there, `cuInit`
    fails, the driver sees no NVIDIA GPU)."""
    global _driver, _driver_reason
    with _driver_lock:
        if _driver is not None:
            return _driver
        if _driver_reason is not None:
            raise GpuError(_driver_reason)
        try:
            loaded = library()
        except GpuError as e:
            _driver_reason = str(e)
            raise
        try:
            code = loaded.cuInit(0)
            if code:
                raise OSError("the NVIDIA driver does not start: " + loaded.message(code))
            count = _c_int()
            loaded.check(loaded.cuDeviceGetCount(ctypes.byref(count)), "cuDeviceGetCount")
            if count.value == 0:
                raise OSError("the driver sees no NVIDIA GPU")
        except (OSError, GpuError) as e:
            _driver_reason = str(e)
            raise GpuError(_driver_reason) from None
        _driver = loaded
        return _driver


_disabled = None


def disable(reason):
    """The GPU is not used again in this process (a failure of the driver in the middle of a run: the caller made the work
    again on the CPU, and does not try the card for every cycle); `enable()` takes it back."""
    global _disabled
    _disabled = reason


def enable():
    global _disabled
    _disabled = None


def unavailable():
    """None when a GPU can be used, else the reason, in words that can be shown to the user."""
    if _disabled:
        return _disabled
    try:
        driver()
    except GpuError as e:
        return str(e)
    if not PTX.exists():
        return "the kernel (%s) is missing: scripts/build_ptx.sh" % PTX.name
    return None


class Info:
    """What the driver says of a device without making a context on it."""

    def __init__(self, drv, ordinal):
        self.ordinal = ordinal
        handle = _c_int()
        drv.check(drv.cuDeviceGet(ctypes.byref(handle), ordinal), "cuDeviceGet")
        self.handle = handle.value
        name = ctypes.create_string_buffer(256)
        drv.check(drv.cuDeviceGetName(name, 256, handle.value), "cuDeviceGetName")
        self.name = name.value.decode()
        total = _c_size()
        drv.check(drv.cuDeviceTotalMem_v2(ctypes.byref(total), handle.value), "cuDeviceTotalMem")
        self.total_memory = total.value
        self.attributes = {}
        for key, number in (("sms", CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT), ("clock_khz", CU_DEVICE_ATTRIBUTE_CLOCK_RATE),
                            ("major", CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR),
                            ("minor", CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR),
                            ("memory_clock_khz", CU_DEVICE_ATTRIBUTE_MEMORY_CLOCK_RATE),
                            ("bus_width", CU_DEVICE_ATTRIBUTE_GLOBAL_MEMORY_BUS_WIDTH),
                            ("compute_mode", CU_DEVICE_ATTRIBUTE_COMPUTE_MODE),
                            ("copy_engines", CU_DEVICE_ATTRIBUTE_ASYNC_ENGINE_COUNT),
                            ("integrated", CU_DEVICE_ATTRIBUTE_INTEGRATED),
                            ("pci_bus", CU_DEVICE_ATTRIBUTE_PCI_BUS_ID)):
            value = _c_int()
            drv.check(drv.cuDeviceGetAttribute(ctypes.byref(value), number, handle.value), "cuDeviceGetAttribute")
            self.attributes[key] = value.value
        a = self.attributes
        self.capability = (a["major"], a["minor"])
        cores = CORES_PER_SM.get(self.capability, 128)
        # peak FP32 of the card in GFLOPS: multiprocessors x cores x 2 (an FMA is 2 flops) x the clock; the memory bandwidth in GB/s
        self.gflops = a["sms"] * cores * 2 * a["clock_khz"] / 1e6
        self.bandwidth = 2 * a["memory_clock_khz"] * 1e3 * a["bus_width"] / 8 / 1e9

    def __str__(self):
        return "%s (device %d, compute capability %d.%d, %d GB, about %.0f GFLOPS FP32)" % (
            self.name, self.ordinal, self.capability[0], self.capability[1], round(self.total_memory / 2 ** 30),
            self.gflops)


def devices():
    """The Info of every device the driver shows (CUDA_VISIBLE_DEVICES and CUDA_DEVICE_ORDER act in the driver, before this)."""
    drv = driver()
    count = _c_int()
    drv.check(drv.cuDeviceGetCount(ctypes.byref(count)), "cuDeviceGetCount")
    return [Info(drv, i) for i in range(count.value)]


def ranked(candidates=None):
    """The devices that can run the kernel, the best first: the highest peak FP32 (SMs x cores x clock), then the most memory,
    then the lowest number the driver gives.  A device that cannot run the kernel is left out: a compute capability below 6.1
    (the PTX is for 6.1 and later), the compute mode prohibited, an integrated GPU (it shares the memory of the host).  The
    driver's own order and the choice of the cards are the user's (CUDA_DEVICE_ORDER, CUDA_VISIBLE_DEVICES): takanawa sets
    neither."""
    usable = [d for d in (devices() if candidates is None else candidates)
              if d.capability >= (6, 1) and d.attributes["compute_mode"] != CU_COMPUTEMODE_PROHIBITED
              and not d.attributes["integrated"]]
    return sorted(usable, key=lambda d: (-round(d.gflops), -d.total_memory, d.ordinal))


def best_device(candidates=None):
    """The first of `ranked`, or None when no device can run the kernel."""
    usable = ranked(candidates)
    return usable[0] if usable else None


def _address(array):
    return array.ctypes.data


class Device:
    """The primary context of one device with the module of the kernel, two streams (one for the copies, one for the kernels)
    and the functions of the kernel.  Made once for the process (`device()`); `close` returns everything."""

    def __init__(self, info=None):
        self.drv = drv = driver()
        self.info = best_device() if info is None else info
        if self.info is None:
            raise GpuError("no NVIDIA GPU that can run the kernel (compute capability 6.1 or higher)")
        self._local = threading.local()
        self.products = []
        self.extras = weakref.WeakSet()  # what else holds memory on the card (gpu_rows.Rows): `close` and `forget` are theirs
        self.context = _c_void()
        self.module = _c_void()
        self.copy_stream = _c_void()
        self.compute_stream = _c_void()
        self.closed = False
        self.hung = False               # the card did not answer in time (`poll`): nothing more is asked of it
        self.pid = os.getpid()          # a forked child must not touch the card of its parent
        self.jit_seconds = self.start_seconds = None
        started = time.perf_counter()
        handle = self.info.handle
        try:
            # waiting threads sleep (blocking synchronisation) instead of spinning: the threads that make the rows need the cores
            # (set before the context is retained; the driver 580 also takes the call on a context that is active already)
            drv.cuDevicePrimaryCtxSetFlags_v2(handle, CU_CTX_SCHED_BLOCKING_SYNC)
            drv.check(drv.cuDevicePrimaryCtxRetain(ctypes.byref(self.context), handle), "cuDevicePrimaryCtxRetain")
            self._retained = True
            self.bind()
            self.context_seconds = time.perf_counter() - started
            _stop_if_cancelled()
            self._load_module()
            _stop_if_cancelled()
            from . import gpu_rows
            gpu_rows.attach(self)           # the kernels of the rows (a card that does not take them does the product only)
            _stop_if_cancelled()
            self.copy_stream, self.compute_stream = _c_void(), _c_void()
            for stream in (self.copy_stream, self.compute_stream):
                drv.check(drv.cuStreamCreate(ctypes.byref(stream), CU_STREAM_NON_BLOCKING), "cuStreamCreate")
        except BaseException:
            self.close()
            raise
        self.start_seconds = time.perf_counter() - started
        atexit.register(self.close)

    def _load_module(self):
        drv = self.drv
        started = time.perf_counter()
        text = PTX.read_bytes() + b"\0"
        info_log, error_log = ctypes.create_string_buffer(8192), ctypes.create_string_buffer(8192)
        options = (_c_int * 4)(CU_JIT_INFO_LOG_BUFFER, CU_JIT_INFO_LOG_BUFFER_SIZE_BYTES, CU_JIT_ERROR_LOG_BUFFER,
                                CU_JIT_ERROR_LOG_BUFFER_SIZE_BYTES)
        values = (_c_void * 4)(ctypes.addressof(info_log), 8192, ctypes.addressof(error_log), 8192)
        code = drv.cuModuleLoadDataEx(ctypes.byref(self.module), text, 4, options, values)
        if code:
            raise GpuError(self._load_error(code, error_log.value.decode()), code)
        self.jit_log = info_log.value.decode()
        self.product = _c_void()
        self.add_double = _c_void()
        drv.check(drv.cuModuleGetFunction(ctypes.byref(self.product), self.module, b"tk_product_upper"), "cuModuleGetFunction")
        drv.check(drv.cuModuleGetFunction(ctypes.byref(self.add_double), self.module, b"tk_add_upper_double"),
                  "cuModuleGetFunction")
        # threads per block and the side of a tile: the kernel says (`tk_config` in product.cu)
        address, size = _dev_ptr(), _c_size()
        drv.check(drv.cuModuleGetGlobal_v2(ctypes.byref(address), ctypes.byref(size), self.module, b"tk_config"),
                  "cuModuleGetGlobal")
        config = (_c_int * 3)()
        drv.check(drv.cuMemcpyDtoH_v2(ctypes.addressof(config), address.value, 12), "cuMemcpyDtoH")
        self.threads, self.tile_rows, self.tile_columns = config
        self.jit_seconds = time.perf_counter() - started

    def _load_error(self, code, log):
        """What the driver's refusal of the kernel says to the user: for a PTX that is newer than the driver (CUDA 12.0's
        PTX, `.version 8.0`, is read by r525 and newer) the driver that is needed."""
        if code == CUDA_ERROR_UNSUPPORTED_PTX_VERSION:
            version = ptx_version()
            needs = PTX_DRIVER.get(version)
            return "the NVIDIA driver is too old for the kernel (PTX %s%s)" % (
                version, ", driver r%d or newer is needed" % needs if needs else "")
        if code == CUDA_ERROR_NO_BINARY_FOR_GPU:
            return "the kernel cannot be compiled for this GPU (%s)" % self.info.name
        return "the driver cannot load the kernel: %s %s" % (self.drv.message(code), log.strip())

    def bind(self):
        """Make the context current in the calling thread (cuCtxSetCurrent), once per thread."""
        if not getattr(self._local, "bound", False):
            self.drv.check(self.drv.cuCtxSetCurrent(self.context), "cuCtxSetCurrent")
            self._local.bound = True

    def memory(self):
        """(free, total) bytes of the device (cuMemGetInfo)."""
        self.bind()
        free, total = _c_size(), _c_size()
        self.drv.check(self.drv.cuMemGetInfo_v2(ctypes.byref(free), ctypes.byref(total)), "cuMemGetInfo")
        return free.value, total.value

    def alloc(self, nbytes):
        self.bind()
        pointer = _dev_ptr()
        self.drv.check(self.drv.cuMemAlloc_v2(ctypes.byref(pointer), nbytes), "cuMemAlloc (%.0f MB)" % (nbytes / 2 ** 20))
        return pointer.value

    def free(self, pointer):
        if pointer:
            self.bind()
            self.drv.cuMemFree_v2(pointer)

    def alloc_host(self, nbytes):
        """Page-locked host memory (cuMemHostAlloc, no flags): the address."""
        self.bind()
        pointer = _c_void()
        self.drv.check(self.drv.cuMemHostAlloc(ctypes.byref(pointer), nbytes, 0), "cuMemHostAlloc (%.0f MB)" % (nbytes / 2 ** 20))
        return pointer.value

    def free_host(self, pointer):
        if pointer:
            self.bind()
            self.drv.cuMemFreeHost(pointer)

    def event(self, timing=False):
        self.bind()
        event = _c_void()
        flags = CU_EVENT_BLOCKING_SYNC if timing else CU_EVENT_BLOCKING_SYNC | CU_EVENT_DISABLE_TIMING
        self.drv.check(self.drv.cuEventCreate(ctypes.byref(event), flags), "cuEventCreate")
        return event

    def destroy_event(self, event):
        if event:
            self.drv.cuEventDestroy_v2(event)

    def launch(self, function, grid, block, arguments, stream):
        """cuLaunchKernel with `arguments` a list of ctypes values (c_uint64 for a device pointer, c_int)."""
        values = (_c_void * len(arguments))(*[ctypes.addressof(a) for a in arguments])
        self.drv.check(self.drv.cuLaunchKernel(function, grid[0], grid[1], grid[2], block[0], block[1], block[2], 0, stream,
                                               values, None), "cuLaunchKernel")

    def poll(self, query, what):
        """Wait until `query()` (cuEventQuery or cuStreamQuery of the driver) says that the work is done, or raise GpuError at
        the first error of the card, or when it has not answered in WAIT_LIMIT seconds.  The driver has no time limit on the calls
        that block (cuStreamSynchronize, cuEventSynchronize: Driver API, "Stream Management", "Event Management"), and
        CUDA_ERROR_NOT_READY of the queries is the way to wait for a limited time.  A card that has not answered is given up,
        and nothing more is asked of it (`hung`, `close`)."""
        code = query()
        if code == 0:
            return
        deadline = time.monotonic() + WAIT_LIMIT
        delay = 5e-5
        while code == CUDA_ERROR_NOT_READY:
            if time.monotonic() > deadline:
                self.hung = True
                raise GpuError("the GPU did not finish %s in %d seconds" % (what, WAIT_LIMIT))
            time.sleep(delay)
            delay = min(delay * 2, 5e-4)
            code = query()
        self.drv.check(code, what)

    def wait_event(self, event):
        self.bind()
        self.poll(lambda: self.drv.cuEventQuery(event), "the work of a block")

    def synchronize(self, *streams):
        self.bind()
        for stream in streams or (self.copy_stream, self.compute_stream):
            self.poll(lambda stream=stream: self.drv.cuStreamQuery(stream), "the work on the card")

    def release_extras(self):
        """Give back what the rows hold on the card (the end of a run)."""
        for extra in list(self.extras):
            extra.close()

    def close(self):
        """Return the module, the streams and the context (and the buffers that the Product made on it): the work that is
        queued on the streams is waited for first, so that nothing is freed under a running kernel.  Never raises.  A card that
        did not answer (`hung`) is not asked for anything: what it holds stays with it until the process ends.  A child that
        was forked from the process that opened the card does nothing."""
        if self.closed:
            return
        self.closed = True
        global _device
        if self.hung or os.getpid() != self.pid:
            for product in list(self.products) + list(self.extras):
                product.forget()
            self.products = []
            if _device is self:
                _device = None
            return
        drv = self.drv
        try:
            drv.cuCtxSetCurrent(self.context)
            for stream in (self.copy_stream, self.compute_stream):
                if stream:
                    self.poll(lambda stream=stream: drv.cuStreamQuery(stream), "the work that is queued")
            self.release_extras()
            for product in list(self.products):
                product.close()
            for stream in (self.copy_stream, self.compute_stream):
                if stream:
                    drv.cuStreamDestroy_v2(stream)
            from . import gpu_rows
            gpu_rows.detach(self)
            if self.module:
                drv.cuModuleUnload(self.module)
            if getattr(self, "_retained", False):
                drv.cuDevicePrimaryCtxRelease_v2(self.info.handle)
        except Exception:       # noqa: BLE001
            LOG.debug("closing the GPU failed", exc_info=True)
        if _device is self:
            _device = None


_device = None
_device_lock = threading.Lock()
_thread = None                  # the thread that opens the card while the input is read (`begin`)
_cancel = threading.Event()


def _stop_if_cancelled():
    """Called between the steps of opening the card, in the thread of `begin` only: the run does not want the card (a small
    structure), so the rest of the steps is not made."""
    if _cancel.is_set() and threading.current_thread() is _thread:
        raise Cancelled("the GPU is not wanted")


def ptx_version():
    """The `.version` of the PTX, as text ("8.0")."""
    for line in PTX.read_text(encoding="latin-1").splitlines():
        if line.startswith(".version"):
            return line.split()[1]
    return "?"


def device(info=None):
    """The Device of the process: the open one, or one made now (raises GpuError when the GPU cannot be used).  Without `info`
    the best device that can be opened is taken, the next best when one cannot be (a card that another process holds for
    itself, a driver that cannot compile the kernel for it); with `info` that one, and the open Device of another card is given
    back first.  The lock makes a caller wait for the thread of `begin` that is opening it."""
    global _device
    with _device_lock:
        if _device is not None and not _device.closed:
            if info is None or info.ordinal == _device.info.ordinal:
                return _device
            _device.close()
        reason = unavailable()
        if reason:
            raise GpuError(reason)
        try:
            order = ranked() if info is None else [info]
            if not order:
                raise GpuError("no NVIDIA GPU that can run the kernel (compute capability 6.1 or higher)")
            failures = []
            for candidate in order:
                try:
                    _device = Device(candidate)
                    break
                except Cancelled:
                    raise
                except GpuError as e:
                    LOG.debug("%s cannot be used: %s", candidate.name, e)
                    failures.append(str(e) if len(order) == 1 else "%s: %s" % (candidate.name, e))
            else:
                raise GpuError("; ".join(failures))
        except Cancelled:
            raise
        except GpuError as e:
            disable(str(e))                 # the module does not load, the card is busy, ...: not tried again for every cycle
            raise
        return _device


def release():
    """Return everything of the GPU that this process holds."""
    if _device is not None:
        _device.close()


_go = threading.Event()         # the structure is big enough for the card: the thread of `begin` goes on to make the context


def _open_the_card(stage):
    """The thread of `begin`/`start_card`: with `stage` "driver" only the driver is started (cuInit, the devices), and the
    context and the kernel wait for `_go`; with "card" the card is opened at once."""
    try:
        if stage == "driver":
            driver()
            _go.wait()
            _stop_if_cancelled()
        device()
    except Cancelled:
        LOG.debug("the GPU is not wanted")
    except GpuError as e:
        LOG.debug("the GPU is not opened: %s", e)
    except BaseException:       # noqa: BLE001
        LOG.debug("the GPU is not opened", exc_info=True)


def _start_thread(stage):
    global _thread
    if _thread is not None and _thread.is_alive():
        return
    _cancel.clear()
    _thread = threading.Thread(target=_open_the_card, args=(stage,), name="takanawa-gpu-start", daemon=True)
    _thread.start()


def begin(stage=None):
    """The start of a run that was asked for the card: whether the driver's library is there (a dlopen, 1 ms; if not, the reason is
    `PLAN.early` and nothing more is done).  `stage` "driver" or "card" also starts a thread that opens the driver (cuInit, 0.04 s,
    0.26 s for the first start of a card that was asleep) or the card too (the context 0.05 s and the module 0.001 s with the
    driver's cache, 0.08 s without) while the input is read; by default nothing is started before the structure is known
    (`plan`), because what a start leaves open costs a small structure 0.02 to 0.05 s at its end (docs/findings/gpu.md)."""
    _cancel.clear()
    _go.clear()
    PLAN.early = None
    try:
        library()
    except GpuError as e:
        PLAN.early = str(e)
        return
    if stage:
        _start_thread(stage)


def start_card():
    """The structure is big enough for the card: the context and the kernel are made in a thread of their own (the one of `begin`
    when it waits), while the run goes on with what comes before its first sum."""
    if _device is not None and not _device.closed:
        return
    _go.set()
    _start_thread("card")


def cancel_start():
    """The run does not want the card any more: what is not made yet of its opening is not made, and the thread is waited for
    (a step takes up to 0.08 s)."""
    thread = _thread
    if thread is not None and thread.is_alive():
        _cancel.set()
        _go.set()
        thread.join(timeout=5)


def finish():
    """The end of a run: the thread that opens the card is stopped, and what `--gpu` asked of the run is forgotten.  The card
    stays open for the process (a second run in it starts at once) and is given back when the process ends."""
    cancel_start()
    configure(False)
    if _device is not None and not _device.closed and not _device.hung:
        _device.release_extras()


def memory_needed(p, rows, workers):
    """The bytes that a Product of p parameters takes on the card, and that must be free besides the headroom: the sum D and the
    scratch for a block made again in double (8 p^2 each) and a slot of `rows` rows of float32 for each of the threads and two
    more (docs/findings/gpu.md, "Memory")."""
    return 16 * p * p + (workers + 2) * 4 * rows * p + HEADROOM


class Slot:
    """A block of rows on its way to the card: page-locked host memory that the threads write the rows into (`host`, rows x
    p float32), the same on the card (`pointer`), and the event of the kernel that read it."""

    def __init__(self, device, rows, p):
        self.device, self.rows, self.p = device, rows, p
        self.host_pointer = self.pointer = 0
        self.copied = self.done = None
        self.busy = False
        try:
            self.host_pointer = device.alloc_host(4 * rows * p)
            self.host = np.ctypeslib.as_array((ctypes.c_float * (rows * p)).from_address(self.host_pointer)).reshape(rows, p)
            self.pointer = device.alloc(4 * rows * p)
            self.copied, self.done = device.event(), device.event()
        except BaseException:
            self.close()
            raise

    def close(self):
        self.device.destroy_event(self.copied)
        self.device.destroy_event(self.done)
        self.device.free(self.pointer)
        self.device.free_host(self.host_pointer)
        self.host = None
        self.copied = self.done = None
        self.pointer = self.host_pointer = 0


class Product:
    """The sum of the products of the blocks of rows of one refinement (p parameters, blocks of at most `rows` rows): the
    p x p double sum D on the card and the slots of the blocks.  Kept from one cycle to the next (the page-locked memory takes
    long to make), made again when p or the rows change."""

    def __init__(self, device, p, rows):
        self.device, self.p, self.rows = device, p, rows
        self.d_pointer = self.scratch = 0
        self.slots, self.idle = [], []
        self.lock = threading.Lock()
        self.grid = ((p + device.tile_columns - 1) // device.tile_columns, (p + device.tile_rows - 1) // device.tile_rows, 1)
        self.closed = False
        device.products.append(self)
        try:
            self.d_pointer = device.alloc(8 * p * p)
        except BaseException:
            self.close()
            raise

    def memory(self):
        """The bytes on the card and in page-locked host memory that this Product holds."""
        per = 4 * self.rows * self.p
        return 8 * self.p * self.p * (1 + (self.scratch != 0)) + len(self.slots) * per, len(self.slots) * per

    def take(self):
        """A free slot (made when there is none; the driver's calls are made by the calling thread)."""
        self.device.bind()
        with self.lock:
            if self.idle:
                return self.idle.pop()
        slot = Slot(self.device, self.rows, self.p)
        with self.lock:
            self.slots.append(slot)
        return slot

    def reuse(self, slot):
        """The thread is going to write into the slot: wait for the kernel that read it last."""
        if slot.busy:
            self.device.wait_event(slot.done)
            slot.busy = False

    def start(self):
        """D = 0, before the first block (queued in the stream of the kernels)."""
        d = self.device
        d.bind()
        d.drv.check(d.drv.cuMemsetD32Async(self.d_pointer, 0, 2 * self.p * self.p, d.compute_stream), "cuMemsetD32Async")

    def add(self, slot, n):
        """Queue D += the upper triangle of the product of the first n rows of the slot: the copy to the card in the stream
        of the copies, the kernel after it in the stream of the kernels.  Called in the order of the blocks, by one thread."""
        d, drv = self.device, self.device.drv
        d.bind()
        drv.check(drv.cuMemcpyHtoDAsync_v2(slot.pointer, slot.host_pointer, 4 * n * self.p, d.copy_stream), "cuMemcpyHtoDAsync")
        drv.check(drv.cuEventRecord(slot.copied, d.copy_stream), "cuEventRecord")
        drv.check(drv.cuStreamWaitEvent(d.compute_stream, slot.copied, 0), "cuStreamWaitEvent")
        d.launch(d.product, self.grid, (d.threads, 1, 1),
                 [_dev_ptr(slot.pointer), _dev_ptr(self.d_pointer), _c_int(n), _c_int(self.p)], d.compute_stream)
        drv.check(drv.cuEventRecord(slot.done, d.compute_stream), "cuEventRecord")
        slot.busy = True
        USED["blocks"] += 1

    def add_double(self, matrix):
        """D += the upper triangle of `matrix` (p x p float64, C order), for a block that the host made in double.  Waits
        for it (it is rare), so that the matrix may be freed when this returns."""
        d, drv = self.device, self.device.drv
        d.bind()
        if not self.scratch:
            self.scratch = d.alloc(8 * self.p * self.p)
        drv.check(drv.cuMemcpyHtoD_v2(self.scratch, _address(matrix), 8 * self.p * self.p), "cuMemcpyHtoD")
        count = self.p * self.p
        d.launch(d.add_double, ((count + 255) // 256, 1, 1), (256, 1, 1),
                 [_dev_ptr(self.d_pointer), _dev_ptr(self.scratch), _c_int(self.p)], d.compute_stream)
        d.synchronize(d.compute_stream)
        USED["blocks in double"] += 1

    def finish(self, out):
        """Wait for everything queued, and copy D into `out` (p x p float64, C order)."""
        d, drv = self.device, self.device.drv
        d.synchronize()
        drv.check(drv.cuMemcpyDtoH_v2(_address(out), self.d_pointer, 8 * self.p * self.p), "cuMemcpyDtoH")
        for slot in self.slots:
            slot.busy = False
        with self.lock:
            self.idle = list(self.slots)
        USED["sums"] += 1

    def abandon(self):
        """After a failure: wait for what is queued, so that no buffer is under a running kernel, and mark every slot free."""
        try:
            self.device.synchronize()
        except GpuError:
            pass
        for slot in self.slots:
            slot.busy = False
        with self.lock:
            self.idle = list(self.slots)

    def forget(self):
        """The card did not answer (`Device.hung`): nothing is returned to it, what it holds stays with it until the process ends."""
        self.closed = True
        self.slots, self.idle = [], []
        self.scratch = self.d_pointer = 0

    def close(self):
        if self.closed:
            return
        self.closed = True
        d = self.device
        try:
            d.bind()
            for stream in (d.copy_stream, d.compute_stream):
                if stream:
                    d.poll(lambda stream=stream: d.drv.cuStreamQuery(stream), "the work that is queued")
            for slot in self.slots:
                slot.close()
            d.free(self.scratch)
            d.free(self.d_pointer)
        except Exception:       # noqa: BLE001
            LOG.debug("closing the product failed", exc_info=True)
        self.slots, self.idle = [], []
        self.scratch = self.d_pointer = 0
        if self in d.products:
            d.products.remove(self)


def product(p, rows, workers=6):
    """The Product of the process for p parameters and blocks of at most `rows` rows, on the best card that has the memory (the
    one that is kept when p and `rows` are those of the last).  The card that is open (the best that could be opened) comes
    first; when its free memory is not enough, or something fails on it, the others of `ranked()` follow; GpuError when none
    can be used, with what each said."""
    need = memory_needed(p, rows, workers)
    first = device()                    # waits for the thread of `begin`; raises with the reason when no card opens
    order = [first.info] + [info for info in ranked() if info.ordinal != first.info.ordinal]
    failures = []
    for info in order:
        try:
            d = device(info)
            for kept in d.products:
                if kept.p == p and kept.rows == rows and not kept.closed:
                    return kept
            free, total = d.memory()
            if free < need:
                raise GpuError("%d MiB of the %d MiB of memory are free, and %d MiB are needed" % (
                    free // 2 ** 20, total // 2 ** 20, need // 2 ** 20))
            for kept in list(d.products):
                kept.close()
            return Product(d, p, rows)
        except Cancelled:
            raise
        except GpuError as e:
            LOG.debug("%s cannot do the product: %s", info.name, e)
            failures.append(str(e) if len(order) == 1 else "%s: %s" % (info.name, e))
    raise GpuError("; ".join(failures))


# ---- what `takanawa --gpu` asks of a run, and what is decided (job.run, refine.Refinement.run, native_rows.normal_sums)

NOT_FOUND = "--gpu: no GPU used (%s); the CPU does the work"
FAILED = "--gpu: the GPU failed in the product of cycle %d (%s); the CPU does the rest of the work"
USED_LINE = "GPU: %s (product of the normal equations)"
SMALL_LINE = "GPU: not used, the CPU is faster for a structure of this size"
NOT_USED_LINE = "GPU: not used, %s"


def environment_always():
    """TAKANAWA_GPU=always: as `--gpu`, and a small structure is not left to the CPU (for the tests, docs/development.md)."""
    return os.environ.get("TAKANAWA_GPU", "") == "always"


class Plan:
    """What `--gpu` asks of the run in hand: whether the card is wanted, the number of cycles, and what was decided (`state`:
    None before the first sum of the normal equations or a reason not to use the card, "gpu", "cpu" once decided).  `inform` and
    `warn` are called with the text of a line of the .lst (`GPU: ...`) and of a warning (the screen and the .lst)."""

    def __init__(self, wanted=False, always=False, inform=None, warn=None):
        self.wanted, self.always = wanted, always
        self.inform, self.warn = inform, warn
        self.early = None           # why the card cannot be used, known before it is opened (no driver: `begin`)
        self.cycles = None
        self.state = None
        self.sums = 0               # sums of the normal equations that were asked for (the cycle in which a failure happened)
        self.name = None


PLAN = Plan()


def configure(wanted, always=False, inform=None, warn=None):
    """The start (and, with `wanted` False, the end) of a run: what `--gpu` asks."""
    global PLAN
    PLAN = Plan(wanted, always, inform, warn)


def wanted():
    return PLAN.wanted or environment_always()


def _say(callback, text):
    LOG.info("%s", text)
    if callback is not None:
        callback(text)


def _give_up(text):
    PLAN.state = "cpu"
    cancel_start()
    _say(PLAN.warn, text)


def is_small(cycles, n, p, workers):
    """Whether the card would be slower than the CPU for `cycles` sums of n measurements and p parameters, with `workers`
    threads on the CPU: the rows and the product that the card saves the CPU take 1.34e-12 W s on 6 threads (W = cycles n p (p +
    ROWS)) and the start and the copies of the card 0.15 s (SMALL, THREADS_EXPONENT: docs/findings/gpu.md)."""
    return cycles * n * p * (p + ROWS) < SMALL * (max(workers, 1) / 6) ** THREADS_EXPONENT


def plan(n_cycles, double_reason, native, p, n, workers):
    """The structure is known (job.refine_files, before the first evaluation, 0.4 s ahead of the first sum for the largest
    structures): n_cycles, the number p of parameters, the number n of measurements and the threads of the CPU.  Decides at once
    what can be decided: no card (the reason is said), no sum in single precision at all (L.S. 0, DAMP below 0.7, TAKANAWA_DOUBLE,
    no C++ kernel: the card is left alone and the .lst says why), a structure too small (one line), or the card is wanted and
    its context and kernel are made now, in the background.  `double_reason` is why the run is double or None, `native` that the
    C++ kernel and the BLAS's ssyrk are there."""
    if not wanted() or PLAN.state is not None:
        return
    PLAN.cycles = n_cycles
    if PLAN.early:
        _give_up(NOT_FOUND % PLAN.early)
    elif n_cycles == 0:
        not_used("there is no least-squares cycle (L.S. 0)")
    elif double_reason:
        not_used("the product is made in double precision (%s)" % double_reason)
    elif not native:
        not_used("the product is made in double precision (the C++ kernel is missing)")
    elif not (PLAN.always or environment_always()) and is_small(n_cycles, n, p, workers):
        PLAN.state = "cpu"
        cancel_start()
        _say(PLAN.inform, SMALL_LINE)
    else:
        start_card()


def end_cycles(double_reason):
    """The end of the cycles: when no sum was made in single precision (the first cycle had to be made again in double), the
    .lst says that the card was not used."""
    if wanted() and PLAN.state is None:
        not_used("the product was made in double precision" + (" (%s)" % double_reason if double_reason else ""))


def not_used(reason):
    """The run makes no sum in single precision: the card is not used, and the .lst says why (or, where there is no card, that)."""
    if not wanted() or PLAN.state is not None:
        return
    if PLAN.early:
        _give_up(NOT_FOUND % PLAN.early)
        return
    PLAN.state = "cpu"
    cancel_start()
    _say(PLAN.inform, NOT_USED_LINE % reason)


NOT_CHOSEN = object()       # for `normal_sums`: the card has not been chosen for this sum yet


def choose(p, n, rows, workers):
    """The Product to make this sum of the normal equations on (p parameters, n measurements, blocks of `rows` rows, `workers`
    threads), or None for the CPU: when the card is not wanted, was given up, or the structure is too small.  The first call
    decides and writes the line of the .lst (or the warning); later calls give the Product again (a kept one); a card that fails
    now is given up for the rest of the run (`failed`)."""
    plan = PLAN
    if plan.state == "cpu" or not wanted():
        return None
    plan.sums += 1
    first = plan.state is None
    if first:
        if plan.early:
            _give_up(NOT_FOUND % plan.early)
            return None
        if not (plan.always or environment_always()) and plan.cycles is not None and is_small(plan.cycles, n, p, workers):
            plan.state = "cpu"
            cancel_start()
            _say(plan.inform, SMALL_LINE)
            return None
    try:
        _go.set()
        made = product(p, rows, workers)
    except GpuError as e:
        if first:
            _give_up(NOT_FOUND % e)
            return None
        failed(e)
        return None
    if first:
        plan.state = "gpu"
        plan.name = made.device.info.name
        _say(plan.inform, USED_LINE % plan.name)
    return made


def failed(error):
    """The card failed in the middle of the run: it is given back, not asked again in this process, the .lst and the screen say
    so in one line, and the sum (and the sums that follow) is made by the CPU."""
    release()
    disable(str(error))
    PLAN.state = "cpu"
    _say(PLAN.warn, FAILED % (PLAN.sums, error))
