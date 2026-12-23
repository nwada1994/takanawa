"""An NVIDIA GPU for the product of the normal equations, through the CUDA driver (docs/findings/gpu.md).

Only the driver is used, by `ctypes`: `libcuda.so.1` (Linux) or `nvcuda.dll` (Windows), opened when it is asked for, so
that this module imports on a machine without one (macOS, a PC without an NVIDIA card) and `unavailable()` says why the GPU
cannot be used.  No CUDA runtime library and no NVIDIA package of Python is needed.  The kernel is takanawa's own
(native/product.cu), compiled to PTX (scripts/build_ptx.sh), which the driver compiles for the card when the module is loaded.

What the kernel makes: for a block of rows A (n x p float32, row-major, the rows already multiplied by sqrt(w)), the upper
triangle of A^T A added, as double, to the p x p double sum D that stays on the card; so the sum over the blocks is made on the
card, in the order in which the blocks are submitted (`Product.add`).  A block that the host made in double (a block of rows
beyond float's range) is added with `Product.add_double`.  `Product.finish` brings D back.

Threads: a CUDA context is current for one thread at a time, so every thread that calls into the driver binds the context first
(`Device.bind`; the primary context of the device is shared by all the threads).  Streams may be given commands by several
threads, but the order of the commands is then the order in which the calls return: `Product.add` is called by one thread at a
time (native_rows.InOrder), in the order of the blocks.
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
from pathlib import Path

import numpy as np

LOG = logging.getLogger("takanawa.gpu")

PTX = Path(__file__).resolve().parent / "_product.ptx"      # scripts/build_ptx.sh
USED = collections.Counter()        # what this process made on the card: sums, blocks, blocks in double (for tests and probes)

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

# FP32 cores of a multiprocessor by compute capability (CUDA C++ Programming Guide, "Compute Capabilities", table of the
# arithmetic instructions: results per clock cycle per multiprocessor of the 32-bit floating-point add, multiply, FMA)
CORES_PER_SM = {(5, 0): 128, (5, 2): 128, (5, 3): 128, (6, 0): 64, (6, 1): 128, (6, 2): 128, (7, 0): 64, (7, 2): 64,
                (7, 5): 64, (8, 0): 64, (8, 6): 128, (8, 7): 128, (8, 9): 128, (9, 0): 128}


class GpuError(RuntimeError):
    """A call of the driver failed (`code` is the CUresult), or the GPU cannot be used (`code` None)."""

    def __init__(self, message, code=None):
        super().__init__(message)
        self.code = code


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


_driver = None
_driver_reason = None


def driver():
    """The Driver, or raises GpuError with the reason that there is none (the library is not there, `cuInit` fails)."""
    global _driver, _driver_reason
    if _driver is not None:
        return _driver
    if _driver_reason is not None:
        raise GpuError(_driver_reason)
    try:
        if sys.platform == "darwin":
            raise OSError("macOS has no CUDA driver")
        name = "nvcuda.dll" if sys.platform == "win32" else "libcuda.so.1"
        try:
            library = ctypes.CDLL(name)
        except OSError as e:
            raise OSError("the NVIDIA driver (%s) is not installed: %s" % (name, e)) from None
        loaded = Driver(library)
        code = loaded.cuInit(0)
        if code:
            raise OSError("cuInit failed: " + loaded.message(code))
        count = _c_int()
        loaded.check(loaded.cuDeviceGetCount(ctypes.byref(count)), "cuDeviceGetCount")
        if count.value == 0:
            raise OSError("the driver sees no NVIDIA GPU")
        _driver = loaded
    except (OSError, AttributeError, GpuError) as e:
        _driver_reason = str(e)
        raise GpuError(_driver_reason) from None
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


def best_device(candidates=None):
    """The Info of the device to take: the one with the highest peak FP32 (SMs x cores x clock), then the most memory, then
    the first the driver lists.  A device that cannot run the kernel (compute capability below 6.1, compute mode prohibited,
    an integrated GPU that shares the memory of the host) is left out; None when none is left."""
    usable = [d for d in (devices() if candidates is None else candidates)
              if d.capability >= (6, 1) and d.attributes["compute_mode"] != CU_COMPUTEMODE_PROHIBITED]
    if not usable:
        return None
    return max(usable, key=lambda d: (round(d.gflops), d.total_memory, -d.ordinal))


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
        self.context = _c_void()
        self.module = _c_void()
        self.copy_stream = _c_void()
        self.compute_stream = _c_void()
        self.closed = False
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
            self._load_module()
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
            raise GpuError("the driver cannot load the kernel: %s %s" % (drv.message(code), error_log.value.decode()), code)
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

    def synchronize(self, *streams):
        self.bind()
        for stream in streams or (self.copy_stream, self.compute_stream):
            self.drv.check(self.drv.cuStreamSynchronize(stream), "cuStreamSynchronize")

    def close(self):
        """Return the module, the streams and the context (and the buffers that the Product made on it): the work that is
        queued on the streams is waited for first, so that nothing is freed under a running kernel.  Never raises."""
        if self.closed:
            return
        self.closed = True
        drv = self.drv
        try:
            drv.cuCtxSetCurrent(self.context)
            for stream in (self.copy_stream, self.compute_stream):
                if stream:
                    drv.cuStreamSynchronize(stream)
            for product in list(self.products):
                product.close()
            for stream in (self.copy_stream, self.compute_stream):
                if stream:
                    drv.cuStreamDestroy_v2(stream)
            if self.module:
                drv.cuModuleUnload(self.module)
            if getattr(self, "_retained", False):
                drv.cuDevicePrimaryCtxRelease_v2(self.info.handle)
        except Exception:       # noqa: BLE001
            LOG.debug("closing the GPU failed", exc_info=True)
        global _device
        if _device is self:
            _device = None


_device = None
_device_lock = threading.Lock()


def device():
    """The Device of the process (made at the first call; raises GpuError when the GPU cannot be used)."""
    global _device
    with _device_lock:
        if _device is None or _device.closed:
            reason = unavailable()
            if reason:
                raise GpuError(reason)
            try:
                _device = Device()
            except GpuError as e:
                disable(str(e))             # the module does not load, the card is busy, ...: not tried again for every cycle
                raise
        return _device


def release():
    """Return everything of the GPU that this process holds."""
    if _device is not None:
        _device.close()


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
            self.device.bind()
            self.device.drv.check(self.device.drv.cuEventSynchronize(slot.done), "cuEventSynchronize")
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

    def close(self):
        if self.closed:
            return
        self.closed = True
        d = self.device
        try:
            d.bind()
            for stream in (d.copy_stream, d.compute_stream):
                if stream:
                    d.drv.cuStreamSynchronize(stream)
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


def product(p, rows):
    """The Product of the process for p parameters and blocks of at most `rows` rows (a new one when they differ from the last)."""
    d = device()
    for kept in d.products:
        if kept.p == p and kept.rows == rows and not kept.closed:
            return kept
    for kept in list(d.products):
        kept.close()
    return Product(d, p, rows)
