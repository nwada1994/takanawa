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
