"""A driver of the CUDA kind that runs on the CPU, for the tests of gpu.py on every machine (also the runners of GitHub, which
have no NVIDIA card): the functions of the driver that takanawa calls, with the same arguments (`ctypes.byref` objects for
the values that the driver gives back), a device that is an address of host memory, and a kernel that makes the product with
numpy.  It is not a copy of the real kernel (the sums differ in the last bits); what it checks is everything around it: the
order of the calls, the cards and their memory, the errors, the waits.

    fake = FakeDriver([dict(name="Card A", gflops=..., ...), ...])
    fake.fail("cuMemAlloc_v2", after=2, code=2)         # the third call of cuMemAlloc_v2 and the ones after it fail with 2
    fake.fail("cuLaunchKernel", after=2, code=719, sticky=True)     # ... and then every call of the driver fails with 719
    fake.raises("cuMemAlloc_v2", OSError("..."), after=1)           # the call raises (what ctypes does for a bad pointer)
    fake.stuck("cuStreamQuery")                         # the queries never say that the work is done
    gpu_fake.install(monkeypatch, fake)                 # gpu.py uses it; `install` also puts back what gpu.py keeps

`FakeDriver(lazy=True)` is a card that is slow to start: the copies, the kernels and the memsets are kept in the queue of their
stream and run only when something asks for them (a query or a synchronisation, `cuStreamWaitEvent` for the stream that waits,
in the order of the events), reading the host memory and the card's at that time, as a real card does.  A host buffer that is
written again before its copy has run, or a kernel that runs before the copy it waits for, gives wrong sums; memory that is freed
under queued work is in `violations`.

`FakeDriver(delay_pageable=True)` is a driver whose copy from memory that is not page-locked (`cuMemcpyHtoD`) returns once the bytes
are in its own staging memory, as the Driver API says ("API synchronization behavior"), and whose DMA to the card lands only when the
legacy default stream or the whole context is waited for (`cuCtxSynchronize`, `cuStreamSynchronize(0)`, a copy of the card's
memory to the host, `cuMemFree`), never for the wait for a stream that was made with CU_STREAM_NON_BLOCKING (which the legacy stream does
not order with: "Stream synchronization behavior").  A kernel of such a stream that reads what the copy was to bring reads what was there
before.  `run_first` (a stream) is the stream that the card runs first whenever the host waits for another one, and `ignore_waits` the
events whose `cuStreamWaitEvent` does nothing: a wait that is missing then shows in the sums.
"""

import ctypes
import threading

import numpy as np

from takanawa import gpu, gpu_solve

def read_bands(address, p):
    """The sum D of the card, which is the upper triangle in bands of gpu.TILE_ROWS rows (product.cu `d_index`), as (the doubles that it
    is made of, the p x p matrix of its upper triangle)."""
    flat = np.ctypeslib.as_array((ctypes.c_double * gpu.band_elements(p)).from_address(address))
    square = np.zeros((p, p))
    for band in range(-(-p // gpu.TILE_ROWS)):
        top = band * gpu.TILE_ROWS
        rows = min(gpu.TILE_ROWS, p - top)
        start = gpu.TILE_ROWS * band * p - (gpu.TILE_ROWS * gpu.TILE_ROWS // 2) * band * (band - 1)
        square[top:top + rows, top:] = flat[start:start + gpu.TILE_ROWS * (p - top)].reshape(gpu.TILE_ROWS, p - top)[:rows]
    return flat, square


def write_bands(flat, square, p):
    """The upper triangle of `square` into the doubles of D (`read_bands` reversed)."""
    for band in range(-(-p // gpu.TILE_ROWS)):
        top = band * gpu.TILE_ROWS
        rows = min(gpu.TILE_ROWS, p - top)
        start = gpu.TILE_ROWS * band * p - (gpu.TILE_ROWS * gpu.TILE_ROWS // 2) * band * (band - 1)
        flat[start:start + gpu.TILE_ROWS * (p - top)].reshape(gpu.TILE_ROWS, p - top)[:rows] = square[top:top + rows, top:]


ERRORS = {
    2: ("CUDA_ERROR_OUT_OF_MEMORY", "out of memory"),
    100: ("CUDA_ERROR_NO_DEVICE", "no CUDA-capable device is detected"),
    500: ("CUDA_ERROR_NOT_FOUND", "named symbol not found"),
    209: ("CUDA_ERROR_NO_BINARY_FOR_GPU", "no kernel image is available for execution on the device"),
    218: ("CUDA_ERROR_INVALID_PTX", "a PTX JIT compilation failed"),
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

    def __init__(self, devices=None, max_ptx=(8, 8), init_error=0, lazy=False, missing=(), rows=False, delay_pageable=False, solve=None, matrix=None,
                 cg=False):
        self.rows = rows                # the kernels of the rows (rows.cu) are there, made by gpu_rows_fake.py
        self.cg = cg                    # the kernels of the conjugate gradients of CGLS (cg.cu), made by gpu_cg_fake.py
        self.solve = rows if solve is None else solve       # the kernels of the solution (solve.cu), made by gpu_solve_fake.py
        # the kernels of the matrix that stays on the card (matrix.cu), made by gpu_matrix_fake.py
        self.matrix = self.solve if matrix is None else matrix
        self.matrix_launches = {}       # the kernels of the matrix that ran: name -> times
        self.delay_pageable = delay_pageable
        self.dma = []                   # the copies from pageable memory that have returned and not landed (delay_pageable)
        self.run_first = None           # a stream that the card runs first when the host waits for another one
        self.ignore_waits = set()       # events whose cuStreamWaitEvent does nothing
        self.devices = devices if devices is not None else [card()]
        self.max_ptx = max_ptx
        self.init_error = init_error
        self.lazy = lazy
        self.missing = set(missing)     # functions that this (old) driver does not have: ctypes says "undefined symbol"
        self.lock = threading.RLock()
        self.exec_lock = threading.RLock()      # the card runs one thing at a time, in the order of its queues
        self.queues = {}                # stream -> [(the addresses that the work touches, what it does)] (lazy)
        self.asked = set()              # the streams and events that a query found at work (lazy: the first answer is "not ready")
        self.records = {}               # event -> the number of times that it was recorded
        self.completed = {}             # event -> the number of those records that the card has reached
        self.event_stream = {}
        self.violations = []            # memory that was freed while work that touches it was queued
        self.poison = None              # a function that changes the sum D after each product kernel (a card that is wrong)
        self.broken = 0                 # after a call of `fail(..., sticky=True)`: the error that every call of the driver answers
        self.calls = {}
        self.failures = {}              # name -> (calls to let through, error code, sticky)
        self.exceptions = {}            # name -> (calls to let through, the exception that the call raises)
        self.stuck_names = set()
        self.memory = {}                # address -> numpy array (the memory of the card and the page-locked memory)
        self.allocated = {}             # device -> bytes allocated on it
        self.current = threading.local()
        self.contexts = {}              # context handle -> device
        self.retained = {}              # device -> number of retains
        self.config = np.array([256, 128, 64], dtype=np.int32)
        self.log = []                   # what was called, in order: (name, device or None)
        self.launched = 0
        self.solve_launches = {}        # the kernels of the solution (gpu_solve_fake.py) that ran: name -> times
        self.ptx_versions = []
        self.leaks = False              # a card that did not answer is not asked to give its memory back

    # -- what the tests control

    def fail(self, name, after=0, code=719, sticky=False, once=False):
        """The calls of `name` after the first `after` of them (counted from now) answer `code` (with `once` the first of them
        only); with `sticky` the first of them breaks the context: every call of the driver that follows (but the questions about
        the errors) answers `code` too, as the driver does after an error that it cannot recover from (the launch failure, an
        illegal address)."""
        with self.lock:
            self.failures[name] = (self.calls.get(name, 0) + after, code, sticky, once)

    def raises(self, name, exception, after=0):
        """The calls of `name` after the first `after` of them raise `exception` (ctypes: an ArgumentError, an OSError)."""
        with self.lock:
            self.exceptions[name] = (self.calls.get(name, 0) + after, exception)

    def stuck(self, *names):
        self.stuck_names.update(names)

    def count(self, name):
        return self.calls.get(name, 0)

    def bytes_held(self, device=None):
        with self.lock:
            return sum(self.allocated.values()) if device is None else self.allocated.get(device, 0)

    # -- the library, as ctypes shows it

    def __getattr__(self, name):
        if not name.startswith("cu") or name in self.__dict__.get("missing", ()):
            raise AttributeError(name)
        implementation = getattr(type(self), "_" + name, None)
        if implementation is None:
            raise AttributeError(name)      # a function of the driver that gpu.py binds and the fake does not have

        def call(*args):
            with self.lock:
                count = self.calls[name] = self.calls.get(name, 0) + 1
                self.log.append(name)
                if self.broken and name not in ("cuGetErrorName", "cuGetErrorString"):
                    return self.broken
                limit = self.failures.get(name)
                if limit is not None and count > limit[0] and (not limit[3] or count == limit[0] + 1):
                    if limit[2]:
                        self.broken = limit[1]
                        self.queues.clear()         # the card runs nothing any more
                    return limit[1]
                raised = self.exceptions.get(name)
                if raised is not None and count > raised[0]:
                    raise raised[1]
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
        name = self.devices[handle]["name"]
        buffer.value = name if isinstance(name, bytes) else name.encode()        # (bytes: a name that is not UTF-8)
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

    def _queued_on(self, pointer, size):
        """Whether work that touches the memory at `pointer` is in a queue (lazy)."""
        return any(pointer <= address < pointer + size for queue in self.queues.values() for touches, _ in queue
                   for address in touches)

    def _land(self):
        """The copies from pageable memory that returned and are on their way land (the legacy stream, the whole context)."""
        with self.lock:
            dma, self.dma = self.dma, []
        for action in dma:
            action()

    def _pinned(self, address):
        return any(device is None and base <= address < base + array.size for base, (array, device) in list(self.memory.items()))

    def _cuMemFree_v2(self, pointer):
        self._land()
        with self.lock:
            array, device = self.memory.pop(pointer)
            self.allocated[device] -= array.size
            if self._queued_on(pointer, array.size):
                self.violations.append("device memory freed under queued work")
        return 0

    def _cuMemHostAlloc(self, out, size, flags):
        array = np.zeros(size, dtype=np.uint8)
        with self.lock:
            self.memory[array.ctypes.data] = (array, None)
        self._out(out).value = array.ctypes.data
        return 0

    def _cuMemFreeHost(self, pointer):
        with self.lock:
            array, _ = self.memory.pop(pointer)
            if self._queued_on(pointer, array.size):
                self.violations.append("page-locked memory freed under queued work")
        return 0

    def _enqueue(self, stream, touches, action):
        """The work goes to the queue of `stream` (lazy), or is done now."""
        if not self.lazy:
            action()
            return
        with self.lock:
            self.queues.setdefault(stream, []).append((touches, action))

    def _run(self, stream, until=None):
        """Do the work that is queued on `stream`, in order; with `until` = (event, record number) up to the record of that event."""
        with self.exec_lock:
            while True:
                with self.lock:
                    queue = self.queues.get(stream)
                    if not queue or (until is not None and self.completed.get(until[0], 0) >= until[1]):
                        return
                    _, action = queue.pop(0)
                action()

    def _run_all(self):
        for stream in list(self.queues):
            self._run(stream)

    def _copy(self, destination, source, size):
        ctypes.memmove(destination, source, size)
        return 0

    def _cuMemcpyHtoDAsync_v2(self, destination, source, size, stream):
        self._enqueue(stream, (destination, source), lambda: self._copy(destination, source, size))
        return 0

    def _cuMemcpyHtoD_v2(self, destination, source, size):
        if self.delay_pageable and not self._pinned(source):
            staged = ctypes.create_string_buffer(ctypes.string_at(source, size), size)      # (the source is free to change now)
            with self.lock:
                self.dma.append(lambda: ctypes.memmove(destination, staged, size))
            return 0
        return self._copy(destination, source, size)

    def _cuMemcpyDtoH_v2(self, destination, source, size):
        self._land()
        return self._copy(destination, source, size)

    def _cuMemcpyDtoHAsync_v2(self, destination, source, size, stream):
        self._enqueue(stream, (destination, source), lambda: self._copy(destination, source, size))
        return 0

    def _cuMemsetD32Async(self, pointer, value, count, stream):
        self._enqueue(stream, (pointer,), lambda: ctypes.memset(pointer, value & 0xFF, 4 * count))        # (the product starts from 0)
        return 0

    # -- the module and the kernel

    def _cuModuleLoadDataEx(self, out, image, count, options, values):
        text = image.decode("latin-1")
        version = next(line.split()[1] for line in text.splitlines() if line.startswith(".version"))
        if b"tk_rows_f" in image and not self.rows:
            return 218          # a card that does not take the kernels of the rows (the module of rows.ptx does not load)
        if b"tk_sweep_gather" in image and not self.solve:
            return 218          # nor those of the solution (the module of solve.ptx)
        if b"tk_d_reduce" in image and not self.matrix:
            return 218          # nor those of the matrix (matrix.ptx)
        if b"tk_cg_columns" in image and not self.cg:
            return 218          # nor those of the conjugate gradients of CGLS (cg.ptx)
        self.ptx_versions.append(version)
        if tuple(int(x) for x in version.split(".")) > self.max_ptx:
            return 222
        self._out(out).value = 0x5000
        return 0

    FUNCTIONS = {b"tk_product_upper": 0x5001, b"tk_add_band_double": 0x5002, b"tk_product_exact": 0x5007}
    ROWS_FUNCTIONS = {b"tk_rows_f": 0x5003, b"tk_rows_heavy": 0x5004, b"tk_rows_gather": 0x5005, b"tk_rows_sums": 0x5006}
    SOLVE_FUNCTIONS = {b"tk_sweep_gather": 0x5011, b"tk_sweep_pivot": 0x5012, b"tk_sweep_scale": 0x5013, b"tk_sweep_update": 0x5014,
                       b"tk_symv_rows": 0x5015, b"tk_symv_columns": 0x5016, b"tk_fc_double": 0x5017}

    CG_FUNCTIONS = {b"tk_cg_columns": 0x5031, b"tk_cg_pack": 0x5032, b"tk_cg_dot": 0x5033, b"tk_cg_axpy": 0x5034,
                    b"tk_cg_weight": 0x5035}

    MATRIX_FUNCTIONS = {b"tk_d_finite": 0x5021, b"tk_d_gather": 0x5022, b"tk_d_scatter": 0x5023, b"tk_d_reduce": 0x5024,
                        b"tk_d_rank1": 0x5025, b"tk_d_float": 0x5026, b"tk_d_symv": 0x5027}

    def _cuModuleGetFunction(self, out, module, name):
        functions = {**self.FUNCTIONS, **(self.ROWS_FUNCTIONS if self.rows else {}), **(self.SOLVE_FUNCTIONS if self.solve else {}),
                     **(self.MATRIX_FUNCTIONS if self.matrix else {}), **(self.CG_FUNCTIONS if self.cg else {})}
        if name not in functions:
            return 500          # CUDA_ERROR_NOT_FOUND: this driver does not know the kernels of the rows (gpu_rows.attach)
        self._out(out).value = functions[name]
        return 0

    def _cuModuleGetGlobal_v2(self, address, size, module, name):
        if name == b"tk_cg_config":
            self.cg_config = np.array([256, 32], dtype=np.int32)
            self._out(address).value = self.cg_config.ctypes.data
            self._out(size).value = 8
            return 0
        if name == b"tk_matrix_config":
            self.matrix_config = np.array([gpu.TILE_ROWS, 256], dtype=np.int32)
            self._out(address).value = self.matrix_config.ctypes.data
            self._out(size).value = 8
            return 0
        if name == b"tk_solve_config":
            self.solve_config = np.array([gpu_solve.NB, gpu.TILE_ROWS, 64, 256], dtype=np.int32)
            self._out(address).value = self.solve_config.ctypes.data
            self._out(size).value = 16
            return 0
        self._out(address).value = self.config.ctypes.data
        self._out(size).value = 12
        return 0

    def _cuModuleUnload(self, module):
        return 0

    def _cuLaunchKernel(self, function, gx, gy, gz, bx, by, bz, shared, stream, params, extra):
        def argument(i, kind):
            return kind.from_address(params[i]).value
        # (the driver copies the arguments when the kernel is launched, the work is done when the card gets to it)
        if function in self.CG_FUNCTIONS.values():
            import gpu_cg_fake
            name = {v: k for k, v in self.CG_FUNCTIONS.items()}[function].decode()
            arguments = gpu_cg_fake.copy_of(params, name)

            def work():
                gpu_cg_fake.launch(name, gx, arguments)
            touches = gpu_cg_fake.touches(name, arguments)
        elif function in self.MATRIX_FUNCTIONS.values():
            import gpu_matrix_fake
            name = {v: k for k, v in self.MATRIX_FUNCTIONS.items()}[function].decode()
            arguments = gpu_matrix_fake.copy_of(params, name)

            def work():
                gpu_matrix_fake.launch(name, arguments)
                self.matrix_launches[name] = self.matrix_launches.get(name, 0) + 1
            touches = gpu_matrix_fake.touches(name, arguments)
        elif function in self.SOLVE_FUNCTIONS.values():
            import gpu_solve_fake
            name = {v: k for k, v in self.SOLVE_FUNCTIONS.items()}[function].decode()
            arguments = gpu_solve_fake.copy_of(params, name)

            def work():
                gpu_solve_fake.launch(name, arguments)
                self.solve_launches[name] = self.solve_launches.get(name, 0) + 1
            touches = gpu_solve_fake.touches(name, arguments)
        elif function in self.ROWS_FUNCTIONS.values():
            import gpu_rows_fake
            name = {v: k for k, v in self.ROWS_FUNCTIONS.items()}[function].decode()
            arguments = gpu_rows_fake.copy_of(params)

            def work():
                gpu_rows_fake.launch(name, arguments)
            touches = gpu_rows_fake.touches(arguments)
        elif function in (0x5001, 0x5007):
            a, d, n, p = (argument(0, ctypes.c_uint64), argument(1, ctypes.c_uint64), argument(2, ctypes.c_int),
                          argument(3, ctypes.c_int))

            def work():
                rows = np.ctypeslib.as_array((ctypes.c_float * (n * p)).from_address(a)).reshape(n, p)
                flat, sums = read_bands(d, p)
                if function == 0x5007:      # (the product of the final su: float rows, sums that keep their rounding errors)
                    sums += np.triu(rows.astype(np.float64).T @ rows.astype(np.float64))
                else:
                    sums += np.triu((rows.T @ rows).astype(np.float64))
                if self.poison is not None:
                    self.poison(sums)
                write_bands(flat, sums, p)
            touches = (a, d)
        else:
            d, s, first, rows, p = (argument(0, ctypes.c_uint64), argument(1, ctypes.c_uint64), argument(2, ctypes.c_int),
                                    argument(3, ctypes.c_int), argument(4, ctypes.c_int))

            def work():
                flat, sums = read_bands(d, p)
                band = np.ctypeslib.as_array((ctypes.c_double * (rows * p)).from_address(s)).reshape(rows, p)
                for r in range(rows):
                    sums[first + r, first + r:] += band[r, first + r:]
                write_bands(flat, sums, p)
            touches = (d, s)

        def launched():
            work()
            self.launched += 1
        self._enqueue(stream, touches, launched)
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

    def _first(self, stream):
        """The stream that goes first (`run_first`) when the host waits for another one."""
        if self.run_first is not None and stream != self.run_first:
            self._run(self.run_first)

    def _cuStreamSynchronize(self, stream):
        if not stream:
            self._land()
        self._first(stream)
        self._run(stream)
        return 0

    def _cuStreamQuery(self, stream):
        if "cuStreamQuery" in self.stuck_names:
            return NOT_READY
        if self._still_at_work(stream, bool(self.queues.get(stream))):
            return NOT_READY
        self._first(stream)
        self._run(stream)
        return 0

    def _cuEventQuery(self, event):
        if "cuEventQuery" in self.stuck_names:
            return NOT_READY
        if self._still_at_work(event, self.completed.get(event, 0) < self.records.get(event, 0)):
            return NOT_READY
        self._reach(event, self.records.get(event, 0))
        return 0

    def _still_at_work(self, key, queued):
        """The first query of a stream or an event with work in its queue finds it unfinished, as on a real card (lazy)."""
        if not (self.lazy and queued) or key in self.asked:
            self.asked.discard(key)
            return False
        self.asked.add(key)
        return True

    def _cuEventSynchronize(self, event):
        self._reach(event, self.records.get(event, 0))
        return 0

    def _cuCtxSynchronize(self):
        self._land()
        self._run_all()
        return 0

    def _reach(self, event, record):
        """Do the work of the stream of `event` up to its `record`-th record."""
        stream = self.event_stream.get(event)
        if stream is not None:
            self._run(stream, until=(event, record))

    def _cuStreamWaitEvent(self, stream, event, flags):
        """The work that is queued on `stream` after this waits for the record that `event` has now (its own stream is run up to it)."""
        record = self.records.get(event, 0)
        if record and event not in self.ignore_waits:
            self._enqueue(stream, (), lambda: self._reach(event, record))
        return 0

    def _cuEventRecord(self, event, stream):
        with self.lock:
            record = self.records[event] = self.records.get(event, 0) + 1
            self.event_stream[event] = stream

        def reached():
            self.completed[event] = record
        self._enqueue(stream, (), reached)
        return 0

    def _cuEventElapsedTime(self, out, start, end):
        self._out(out).value = 0.0
        return 0

    def _cuStreamDestroy_v2(self, stream):
        return 0

    def _cuEventDestroy_v2(self, event):
        return 0


def end_the_opening_thread():
    """No thread that opens a card goes on into the next test: on a busy machine a real card may take longer to open than
    `gpu.finish` waits, and the thread would then open it in the middle of a test with the fake one."""
    late = gpu._thread
    if late is not None and late.is_alive():
        gpu._cancel.set()
        gpu._go.set()
        late.join(60)


def reset_module(monkeypatch):
    """gpu.py's own state (the driver, the card that is open, what was given up) put away for a test, and back afterwards."""
    end_the_opening_thread()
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
    end_the_opening_thread()
    gpu.release()
    if not fake.leaks:
        assert fake.bytes_held() == 0
