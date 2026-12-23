"""A driver of the CUDA kind that runs on the CPU, for the tests of gpu.py on every machine (also the runners of GitHub, which
have no NVIDIA card): the functions of the driver that takanawa calls, with the same arguments (`ctypes.byref` objects for
the values that the driver gives back), a device that is an address of host memory, and a kernel that makes the product with
numpy.  It is not a copy of the real kernel (the sums differ in the last bits); what it checks is everything around it: the
order of the calls, the cards and their memory, the errors, the waits.

    fake = FakeDriver([dict(name="Card A", gflops=..., ...), ...])
    fake.fail("cuMemAlloc_v2", after=2, code=2)         # the third call of cuMemAlloc_v2 and the ones after it fail with 2
    fake.stuck("cuStreamQuery")                         # the queries never say that the work is done
    gpu_fake.install(monkeypatch, fake)                 # gpu.py uses it; `install` also puts back what gpu.py keeps
"""

import ctypes
import threading

import numpy as np

from takanawa import gpu

ERRORS = {
    2: ("CUDA_ERROR_OUT_OF_MEMORY", "out of memory"),
    100: ("CUDA_ERROR_NO_DEVICE", "no CUDA-capable device is detected"),
    500: ("CUDA_ERROR_NOT_FOUND", "named symbol not found"),
    209: ("CUDA_ERROR_NO_BINARY_FOR_GPU", "no kernel image is available for execution on the device"),
    222: ("CUDA_ERROR_UNSUPPORTED_PTX_VERSION", "the provided PTX was compiled with an unsupported toolchain."),
    304: ("CUDA_ERROR_OPERATING_SYSTEM", "OS call failed or operation not supported on this OS"),
    600: ("CUDA_ERROR_NOT_READY", "device not ready"),
    719: ("CUDA_ERROR_LAUNCH_FAILED", "unspecified launch failure"),
    999: ("CUDA_ERROR_UNKNOWN", "unknown error"),
}

NOT_READY = 600


def card(name="NVIDIA Fake 1", sms=28, cores_clock_khz=1_480_000, capability=(6, 1), total=11 * 2 ** 30, free=None,
         compute_mode=0, integrated=0, retain_error=0, memory_clock_khz=5_505_000, bus_width=352):
    """The description of one device: its name, multiprocessors, clock, compute capability, memory (total and free),
    the compute mode (2 is prohibited) and whether it is an integrated GPU; `retain_error` is the error that making its
    context gives."""
    return dict(name=name, sms=sms, clock=cores_clock_khz, capability=capability, total=total, free=total - 2 ** 28 if free is None else free,
                compute_mode=compute_mode, integrated=integrated, retain_error=retain_error,
                memory_clock=memory_clock_khz, bus_width=bus_width)


class FakeDriver:
    """The library of the driver: `FakeDriver(devices)`; `max_ptx` is the highest PTX `.version` that it reads."""

    def __init__(self, devices=None, max_ptx=(8, 8), init_error=0, rows=False):
        self.rows = rows                # the kernels of the rows (rows.cu) are there, made by gpu_rows_fake.py
        self.devices = devices if devices is not None else [card()]
        self.max_ptx = max_ptx
        self.init_error = init_error
        self.lock = threading.RLock()
        self.calls = {}
        self.failures = {}              # name -> (calls to let through, error code)
        self.stuck_names = set()
        self.memory = {}                # address -> numpy array (the memory of the card and the page-locked memory)
        self.allocated = {}             # device -> bytes allocated on it
        self.current = threading.local()
        self.contexts = {}              # context handle -> device
        self.retained = {}              # device -> number of retains
        self.config = np.array([256, 128, 64], dtype=np.int32)
        self.log = []                   # what was called, in order: (name, device or None)
        self.launched = 0
        self.ptx_versions = []
        self.leaks = False              # a card that did not answer is not asked to give its memory back

    # -- what the tests control

    def fail(self, name, after=0, code=719):
        """The calls of `name` after the first `after` of them (counted from now) answer `code`."""
        with self.lock:
            self.failures[name] = (self.calls.get(name, 0) + after, code)

    def stuck(self, *names):
        self.stuck_names.update(names)

    def count(self, name):
        return self.calls.get(name, 0)

    def bytes_held(self, device=None):
        with self.lock:
            return sum(self.allocated.values()) if device is None else self.allocated.get(device, 0)

    # -- the library, as ctypes shows it

    def __getattr__(self, name):
        if not name.startswith("cu"):
            raise AttributeError(name)
        implementation = getattr(type(self), "_" + name, None)
        if implementation is None:
            raise AttributeError(name)      # a function of the driver that gpu.py binds and the fake does not have

        def call(*args):
            with self.lock:
                count = self.calls[name] = self.calls.get(name, 0) + 1
                self.log.append(name)
                limit = self.failures.get(name)
                if limit is not None and count > limit[0]:
                    return limit[1]
            # a handle that gpu.py keeps as a ctypes object (a c_void_p) comes as its number, as the driver would see it
            args = [a.value if isinstance(a, ctypes._SimpleCData) else a for a in args]
            return implementation(self, *args)
        call.__name__ = name
        setattr(self, name, call)
        return call

    @staticmethod
    def _out(argument):
        return argument._obj        # the ctypes object that `ctypes.byref` points to

    def _device(self):
        return self.contexts.get(getattr(self.current, "context", None))

    # -- initialisation and the devices

    def _cuInit(self, flags):
        return self.init_error

    def _cuDriverGetVersion(self, out):
        self._out(out).value = 12000
        return 0

    def _cuGetErrorName(self, code, out):
        if code not in ERRORS:
            return 400
        self._out(out).value = ERRORS[code][0].encode()
        return 0

    def _cuGetErrorString(self, code, out):
        if code not in ERRORS:
            return 400
        self._out(out).value = ERRORS[code][1].encode()
        return 0

    def _cuDeviceGetCount(self, out):
        self._out(out).value = len(self.devices)
        return 0

    def _cuDeviceGet(self, out, ordinal):
        self._out(out).value = ordinal
        return 0

    def _cuDeviceGetName(self, buffer, size, handle):
        buffer.value = self.devices[handle]["name"].encode()
        return 0

    def _cuDeviceTotalMem_v2(self, out, handle):
        self._out(out).value = self.devices[handle]["total"]
        return 0

    def _cuDeviceGetAttribute(self, out, attribute, handle):
        d = self.devices[handle]
        values = {gpu.CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT: d["sms"], gpu.CU_DEVICE_ATTRIBUTE_CLOCK_RATE: d["clock"],
                  gpu.CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR: d["capability"][0],
                  gpu.CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR: d["capability"][1],
                  gpu.CU_DEVICE_ATTRIBUTE_MEMORY_CLOCK_RATE: d["memory_clock"],
                  gpu.CU_DEVICE_ATTRIBUTE_GLOBAL_MEMORY_BUS_WIDTH: d["bus_width"],
                  gpu.CU_DEVICE_ATTRIBUTE_COMPUTE_MODE: d["compute_mode"], gpu.CU_DEVICE_ATTRIBUTE_ASYNC_ENGINE_COUNT: 2,
                  gpu.CU_DEVICE_ATTRIBUTE_INTEGRATED: d["integrated"], gpu.CU_DEVICE_ATTRIBUTE_PCI_BUS_ID: handle + 1}
        self._out(out).value = values[attribute]
        return 0

    def _cuDevicePrimaryCtxSetFlags_v2(self, handle, flags):
        return 0

    def _cuDevicePrimaryCtxRetain(self, out, handle):
        if self.devices[handle]["retain_error"]:
            return self.devices[handle]["retain_error"]
        self.retained[handle] = self.retained.get(handle, 0) + 1
        context = 0x7000 + handle
        self.contexts[context] = handle
        self._out(out).value = context
        return 0

    def _cuDevicePrimaryCtxRelease_v2(self, handle):
        self.retained[handle] = self.retained.get(handle, 0) - 1
        return 0

    def _cuCtxSetCurrent(self, context):
        self.current.context = context
        return 0

    def _cuCtxGetCurrent(self, out):
        self._out(out).value = getattr(self.current, "context", None)
        return 0

    def _cuCtxSynchronize(self):
        return 0

    # -- memory

    def _cuMemGetInfo_v2(self, free, total):
        device = self._device()
        d = self.devices[device]
        self._out(total).value = d["total"]
        self._out(free).value = d["free"] - self.allocated.get(device, 0)
        return 0

    def _cuMemAlloc_v2(self, out, size):
        device = self._device()
        with self.lock:
            if size > self.devices[device]["free"] - self.allocated.get(device, 0):
                return 2
            array = np.zeros(size, dtype=np.uint8)
            self.memory[array.ctypes.data] = (array, device)
            self.allocated[device] = self.allocated.get(device, 0) + size
            self._out(out).value = array.ctypes.data
        return 0

    def _cuMemFree_v2(self, pointer):
        with self.lock:
            array, device = self.memory.pop(pointer)
            self.allocated[device] -= array.size
        return 0

    def _cuMemHostAlloc(self, out, size, flags):
        array = np.zeros(size, dtype=np.uint8)
        with self.lock:
            self.memory[array.ctypes.data] = (array, None)
        self._out(out).value = array.ctypes.data
        return 0

    def _cuMemFreeHost(self, pointer):
        with self.lock:
            self.memory.pop(pointer)
        return 0

    def _copy(self, destination, source, size):
        ctypes.memmove(destination, source, size)
        return 0

    def _cuMemcpyHtoDAsync_v2(self, destination, source, size, stream):
        return self._copy(destination, source, size)

    def _cuMemcpyHtoD_v2(self, destination, source, size):
        return self._copy(destination, source, size)

    def _cuMemcpyDtoH_v2(self, destination, source, size):
        return self._copy(destination, source, size)

    def _cuMemcpyDtoHAsync_v2(self, destination, source, size, stream):
        return self._copy(destination, source, size)

    def _cuMemsetD32Async(self, pointer, value, count, stream):
        ctypes.memset(pointer, value & 0xFF, 4 * count)        # (the product starts from 0)
        return 0

    # -- the module and the kernel

    def _cuModuleLoadDataEx(self, out, image, count, options, values):
        text = image.decode("latin-1")
        version = next(line.split()[1] for line in text.splitlines() if line.startswith(".version"))
        self.ptx_versions.append(version)
        if tuple(int(x) for x in version.split(".")) > self.max_ptx:
            return 222
        self._out(out).value = 0x5000
        return 0

    FUNCTIONS = {b"tk_product_upper": 0x5001, b"tk_add_upper_double": 0x5002}
    ROWS_FUNCTIONS = {b"tk_rows_f": 0x5003, b"tk_rows_heavy": 0x5004, b"tk_rows_gather": 0x5005, b"tk_rows_sums": 0x5006}

    def _cuModuleGetFunction(self, out, module, name):
        functions = {**self.FUNCTIONS, **(self.ROWS_FUNCTIONS if self.rows else {})}
        if name not in functions:
            return 500          # CUDA_ERROR_NOT_FOUND: this driver does not know the kernels of the rows (gpu_rows.attach)
        self._out(out).value = functions[name]
        return 0

    def _cuModuleGetGlobal_v2(self, address, size, module, name):
        self._out(address).value = self.config.ctypes.data
        self._out(size).value = 12
        return 0

    def _cuModuleUnload(self, module):
        return 0

    def _cuLaunchKernel(self, function, gx, gy, gz, bx, by, bz, shared, stream, params, extra):
        def argument(i, kind):
            return kind.from_address(params[i]).value
        if function in self.ROWS_FUNCTIONS.values():
            import gpu_rows_fake
            gpu_rows_fake.launch({v: k for k, v in self.ROWS_FUNCTIONS.items()}[function].decode(), params)
        elif function == 0x5001:
            a, d, n, p = (argument(0, ctypes.c_uint64), argument(1, ctypes.c_uint64), argument(2, ctypes.c_int),
                          argument(3, ctypes.c_int))
            rows = np.ctypeslib.as_array((ctypes.c_float * (n * p)).from_address(a)).reshape(n, p)
            sums = np.ctypeslib.as_array((ctypes.c_double * (p * p)).from_address(d)).reshape(p, p)
            sums += np.triu((rows.T @ rows).astype(np.float64))
        else:
            d, s, p = argument(0, ctypes.c_uint64), argument(1, ctypes.c_uint64), argument(2, ctypes.c_int)
            sums = np.ctypeslib.as_array((ctypes.c_double * (p * p)).from_address(d)).reshape(p, p)
            sums += np.triu(np.ctypeslib.as_array((ctypes.c_double * (p * p)).from_address(s)).reshape(p, p))
        self.launched += 1
        return 0

    # -- streams and events (the work is done when it is asked for)

    def _handle(self, out):
        with self.lock:
            self._next = getattr(self, "_next", 0x9000) + 1
            self._out(out).value = self._next
        return 0

    def _cuStreamCreate(self, out, flags):
        return self._handle(out)

    def _cuEventCreate(self, out, flags):
        return self._handle(out)

    def _cuStreamSynchronize(self, stream):
        return 0

    def _cuStreamQuery(self, stream):
        return NOT_READY if "cuStreamQuery" in self.stuck_names else 0

    def _cuEventQuery(self, event):
        return NOT_READY if "cuEventQuery" in self.stuck_names else 0

    def _cuEventSynchronize(self, event):
        return 0

    def _cuStreamWaitEvent(self, stream, event, flags):
        return 0

    def _cuEventRecord(self, event, stream):
        return 0

    def _cuEventElapsedTime(self, out, start, end):
        self._out(out).value = 0.0
        return 0

    def _cuStreamDestroy_v2(self, stream):
        return 0

    def _cuEventDestroy_v2(self, event):
        return 0


def reset_module(monkeypatch):
    """gpu.py's own state (the driver, the card that is open, what was given up) put away for a test, and back afterwards."""
    for name, value in (("_library", None), ("_library_reason", None), ("_driver", None), ("_driver_reason", None),
                        ("_disabled", None), ("_device", None), ("_thread", None), ("PLAN", gpu.Plan())):
        monkeypatch.setattr(gpu, name, value)
    gpu._cancel.clear()


def install(monkeypatch, fake):
    """gpu.py talks to `fake`.  The state of gpu.py is reset (and put back by monkeypatch); the card that the test opens is
    given back at the end of the test (`close` of the device)."""
    reset_module(monkeypatch)
    monkeypatch.setattr(gpu, "_open_library", lambda: fake)
    return fake


def close(fake):
    """The end of a test: the card that was opened is given back, and the fake has nothing left on its devices."""
    gpu.release()
    if not fake.leaks:
        assert fake.bytes_held() == 0
