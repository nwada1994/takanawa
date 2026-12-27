# Development

How to run takanawa from source, build the executables and run the tests. What takanawa is and how to use it: `README.md`.

## Setup (from source)

Everything lives inside this directory: micromamba in `.tools/`, the package
cache in `.mamba/`, the conda environment (conda-forge `cctbx-base`) in `env/`.
It runs on Apple Silicon, on Linux (x86_64 and arm64) and on Windows (x86_64); the last two
are tried only on GitHub Actions (the unit tests, and the executable on COD inputs, see below).
The bootstrap script is for Apple Silicon and Linux x86_64; on Linux arm64 and Windows the same
`environment.yml` is made into an environment by micromamba, as in `.github/workflows/tests.yml`.

The script also builds takanawa's C++ kernel (`scripts/build_native.sh`: one file, no dependencies), so a C++
compiler is needed: the command line tools of Xcode, or gcc. Without the kernel takanawa works, up to about 2.5 times
slower.

```sh
scripts/bootstrap.sh                          # Python as in environment.yml
TAKANAWA_PYTHON=3.12 scripts/bootstrap.sh     # another Python for the env
```

`env/bin/takanawa name` runs it, in the directory of the structure.

## The GPU (`takanawa --gpu`)

`--gpu` makes the rows of the normal equations, their product and the sum over the blocks of reflections, and the inverse of the matrix of
a cycle, on an NVIDIA card (spec D-156, D-158, `docs/findings/gpu.md`). The kernels are `src/takanawa/native/product.cu` (the product), `rows.cu` (the rows)
`solve.cu` (the inverse), `matrix.cu` (the matrix that stays on the card) and `cg.cu` (the conjugate gradients of CGLS); what runs is their PTX, `src/takanawa/product.ptx`, `rows.ptx`, `solve.ptx`, `matrix.ptx` and `cg.ptx`, which **are in git**: the NVIDIA driver compiles that text for the card when `--gpu` starts, so nothing of NVIDIA (no CUDA toolkit,
no cuBLAS) is needed to run takanawa, build the executable or run the tests, and the executable has none. `gpu.py` reaches the
driver by `ctypes` (`libcuda.so.1`, `nvcuda.dll` of System32) and uses nothing else.

Making the PTX is needed only when one of these `.cu` files changes, on a Linux x86_64 machine, with the conda-forge packages of CUDA 12.0
in a folder of their own (not in `env/`, and not in git):

```sh
.tools/bin/micromamba create -p .tools/cuda120 -c conda-forge --override-channels cuda-nvcc=12.0 gxx_linux-64=12 cuda-cudart-dev=12.0
scripts/build_ptx.sh          # writes src/takanawa/product.ptx; CUDA_TOOLS=<folder> if it is elsewhere than .tools/cuda120
scripts/build_ptx.sh rows     # writes src/takanawa/rows.ptx
scripts/build_ptx.sh solve    # writes src/takanawa/solve.ptx
scripts/build_ptx.sh matrix   # writes src/takanawa/matrix.ptx
scripts/build_ptx.sh cg       # writes src/takanawa/cg.ptx
```

CUDA 12.0's nvcc is the one that is used because its PTX has `.version 8.0`, which the drivers of r525 (CUDA 12.0, 2022) and
newer read; CUDA 12.9's PTX is the same but for `.version 8.8`, which needs r575. CUDA 13 cannot make code for Pascal (the
GTX 10 cards). The first lines of the PTX say what it was made from (the SHA-256 of the source with its line ends made LF), and
`tests/unit/test_gpu_ptx.py` fails when the two differ, so a change of the source that was not followed by `scripts/build_ptx.sh`
is found by every test run (also on a runner without a card). The order of the additions of the kernel is fixed in the source and
in the PTX (`fma.rn`, `add.rn`, no atomic), so by the way it is made the sums are the same for any `-t`, any run and any card
(it was tried on one card, a GTX 1080 Ti).

`TAKANAWA_GPU=always` in the environment is `--gpu` and also takes the card for a structure that is too small for it (without
it such a structure is left to the CPU, with one line in the `.lst`): for the tests, which are of small structures.  It is not
a switch for users.  `scripts/dev/full_tests.sh` with it runs every test on the card (on the Linux machine that has one: each of
the six processes opens its own context, about 160 MiB, and the card is shared):

```sh
TAKANAWA_GPU=always scripts/dev/full_tests.sh ~/tmp/tk/gpu-always      # the tests of the default set and then the slow ones
```

The tests that talk to the driver run on every machine with a fake driver (`tests/unit/gpu_fake.py`: a table of the functions of
the driver that takanawa calls, devices that are host memory, a kernel that makes the product with numpy): the choice among
several cards, a card without memory, a driver that is too old, errors in the middle of a sum (also an error after which every
call fails, and exceptions that ctypes raises), a card that does not answer, the thread that opens the card.  The fake can be a
card that is slow to start (`FakeDriver(lazy=True)`: the copies and the kernels wait in the queue of their stream and run only
when a query, a synchronisation or `cuStreamWaitEvent` asks for them, reading the host memory then, so that a wait that is
missing in `gpu.py` gives wrong sums; most of the tests of `test_gpu.py` run with both fakes).  Three more options show what a
test of the real card cannot: `delay_pageable=True` (a copy out of memory that is not page-locked returns before it has landed, and
lands when the legacy stream or the whole context is waited for, as the Driver API says; a copy that is not in the stream of its
kernel gives wrong sums), `run_first` (the stream that the card runs first when the host waits for another one) and
`ignore_waits` (events whose `cuStreamWaitEvent` does nothing: a wait between the rows and the product that is missing shows).
`FakeDriver(rows=True)` has the kernels of the rows too, made on the CPU by `gpu_rows_fake.py` from the C++ kernel in double
(`tests/unit/test_gpu_rows.py`: the arrangement, the numbers of the least squares, the failures, the order of the streams).  The
tests marked `needs_gpu` (`tests/unit/test_gpu.py`, the `real` card of `test_gpu_rows.py`) run the real kernel and are skipped where
there is no card.  `scripts/dev/probe_gpu_product.py` measures the kernel, the start and the parts of a run;
`scripts/dev/probe_gpu_rows.py` the rows (accuracy against the CPU's, the time of each kernel, the memory of the card; `--log FILE`
keeps the DEBUG log of `takanawa.gpu` and `takanawa.single`, which is where a run that went to the CPU says why).

## Building the executable

The executable (not in git) is built with
`scripts/build_binary.sh`, on the OS it is for (PyInstaller cannot build for another OS): first a folder with Python and
cctbx inside, `bin/takanawa_<platform>/` (`applesilicon`, about 170 MB, `linux_x86_64`, `linux_arm64`, and `windows_x86_64`
in Git Bash), then the one file that this folder is packed into, `bin/one_file/<platform>/takanawa` (`packaging/onefile/`).
The files of the Releases page are built that way, on GitHub's runners.

All four are built on GitHub's runners (an arm64 macOS runner for Apple Silicon) by a
workflow that is started by hand (`.github/workflows/build.yml`: the unit tests, PyInstaller,
and the executable against the env version on COD inputs; any difference fails
the job). `-f draft_release=true` makes a draft release `v<version>` (the version of
`pyproject.toml`, which `src/takanawa/__init__.py` has too) with the four archives, the LGPL sources
and `SHA256SUMS.txt`, to be looked at and published by hand. Without it the archives are artifacts,
and only those of Linux and Windows are built, the Apple Silicon one with `-f applesilicon=true` as
well:

```sh
env/bin/gh workflow run build.yml -f draft_release=true    # a draft release (the archives are not artifacts)
env/bin/gh workflow run build.yml [-f retention_days=7]    # artifacts of Linux and Windows, kept 1 day by default
env/bin/gh workflow run build.yml -f applesilicon=true     # artifacts, the Apple Silicon one too
env/bin/gh run list --workflow build.yml --limit 1         # the run id
env/bin/gh run watch <run id>
env/bin/gh run download <run id> -n takanawa_<platform>-<YYYYMMDD>   # artifacts: the .tar.gz or .zip (also results-*, licenses-*)
env/bin/gh api repos/<owner>/<repo>/actions/runs/<run id>/artifacts --jq '.artifacts[].id' \
  | xargs -I{} env/bin/gh api -X DELETE repos/<owner>/<repo>/actions/artifacts/{}   # then delete them
```

(The workflow file has to be on the default branch to be started this way; from another branch add
`-r <branch>`. A release is the way to hand the archives out; delete the artifacts of the other way once
they are taken.)
The runs on the Mac and on the runners are compared in `docs/findings/ci-build.md`, and the release
in `docs/findings/ci-release.md`.

## Tests

```sh
env/bin/python -m pytest                        # unit tests (+ regression if data present,
                                                #  + comparison with shelxl if installed)
env/bin/python -m pytest -m slow                # slow regression (minutes)
env/bin/python scripts/extract.py tests/data/X.cif   # write the embedded .res/.hkl
env/bin/python scripts/regress.py tests/data/*.cif   # deposited CIF -> refine -> compare
```

By default takanawa makes the rows of the normal equations and the product of each block of rows in single precision
(`src/takanawa/single.py`, `docs/findings/fp32.md`; the final su and the su of the last cycle, `L.S. 0` and a `DAMP` below 0.7 are
double, and a cycle whose matrix has no Cholesky factor or has a column that the scale factor leaves nothing of is made again in
double). With
`TAKANAWA_DOUBLE=1` in the environment everything is double: for comparing the two routes, and for a test that fixes a
value of the double route. `scripts/dev/compare_single.py` runs the two on prepared inputs and gives the differences.

Test data: the COD structures in `tests/data/cod/` (CC0, sources in
`tests/data/cod/README.md`) are committed. SHELXL CIFs from the CCDC are placed
in `tests/data/` by hand and are not committed, nor are values derived from
them; see `tests/data/README.md`. The tests that need them, or shelxl, skip
themselves when these are missing.
