# takanawa

SHELXL-compatible refinement of small-molecule crystal structures, built on
cctbx/smtbx (the engine behind olex2.refine). takanawa reads SHELXL `.ins/.res`
and `.hkl` files as they are, builds the model with SHELXL's semantics, refines
it with smtbx, and reports the results the way SHELXL does.

ShelXle can call it the way it calls shelxl, for the refinements
made while a structure is being built, and it gives the same R1, wR2, GooF,
coordinates, occupancies and ADPs from the same input. It does not replace
shelxl: the final refinement and the CIF stay with shelxl, so an .ins with
ACTA is refused. SHELXL's behaviour is taken from its manual and from running
shelxl; its binary is never analysed and its code never reused.

takanawa is a personal project and is not affiliated with, or endorsed by, the
authors of SHELX. To compare with it you need your own licensed copy of
shelxl; takanawa itself runs without it.

## Download

The executable (Python and cctbx inside, nothing to install) is on the Releases page of the
repository, one file per system:

| System | File |
|---|---|
| macOS on Apple Silicon | `takanawa-<version>-applesilicon.tar.gz` |
| Linux x86_64 | `takanawa-<version>-linux_x86_64.tar.gz` |
| Linux arm64 | `takanawa-<version>-linux_arm64.tar.gz` |
| Windows x86_64 | `takanawa-<version>-windows_x86_64.zip` |

Each archive has one file in it, `takanawa` (`takanawa.exe`); put it anywhere and give ShelXle its path in place of shelxl.
(0.1.0 is a folder instead: keep it together.) The first start unpacks the program once into your cache folder
(`~/Library/Caches/takanawa`, `~/.cache/takanawa`, `%LOCALAPPDATA%\takanawa`, or the folder that `TAKANAWA_UNPACK_DIR`
names). That start and the first refinement can take half a minute each, while the system checks the new files; later ones
start at once. `takanawa` without a name says where that folder is, with
`README.txt` and the licenses in it.

The program is not signed, so the system asks about it once. On macOS a downloaded copy needs
`xattr -d com.apple.quarantine takanawa` once, and a copy that Terminal fetches needs nothing:

```sh
curl -L https://github.com/nwada1994/takanawa/releases/download/v0.2.0/takanawa-0.2.0-applesilicon.tar.gz | tar xz
```

On Windows SmartScreen asks once ("More info", then "Run"). The Windows zip does not contain Microsoft's Visual C++ run-time:
install the latest Microsoft Visual C++ Redistributable (x64) before the first run, even if an older one
is installed. The release also has `SHA256SUMS.txt` and, for the systems whose program contains an LGPL
library (libquadmath on macOS and Linux x86_64, libiconv on Windows), its complete source as
`takanawa-<version>-<platform>-lgpl-sources.tar.gz`.

The oldest macOS and glibc are the versions that the program files declare (macOS 11.0
and glibc 2.17 for 0.1.0 and 0.2.0; the text of the release has them). Each program has been tried only on the
system it was built on (macOS 15 for Apple Silicon, Ubuntu 22.04 for Linux), not on the oldest one.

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

## Usage

As shelxl: in the directory of the structure,

```sh
takanawa name            # name.ins + name.hkl -> name.res, name.lst, name.fcf
takanawa name -t4        # shelxl's flags -a -b -c -g -m -t are accepted
```

`env/bin/takanawa` runs it from the project environment. The executable (not in git) is built with
`scripts/build_binary.sh`, on the OS it is for (PyInstaller cannot build for another OS): first a folder with Python and
cctbx inside, `bin/takanawa_<platform>/` (`applesilicon`, about 200 MB, `linux_x86_64`, `linux_arm64`, and `windows_x86_64`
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

What it does not do yet stops with an error line (`** ... **`) rather than
giving a different result: among others ACTA, R_free (the second number of
L.S.), AFIX m > 16 (a FRAG fit), SPEC, MOVE, BUMP, twins of forms not compared with shelxl, and ABIN
with HKLF 5 data or a twin other than an inversion twin. `docs/spec.md` section 5
lists every instruction and its state.

Development:

```sh
env/bin/python -m pytest                        # unit tests (+ regression if data present,
                                                #  + comparison with shelxl if installed)
env/bin/python -m pytest -m slow                # slow regression (minutes)
env/bin/python scripts/extract.py tests/data/X.cif   # write the embedded .res/.hkl
env/bin/python scripts/regress.py tests/data/*.cif   # deposited CIF -> refine -> compare
```

Test data: the COD structures in `tests/data/cod/` (CC0, sources in
`tests/data/cod/README.md`) are committed. SHELXL CIFs from the CCDC are placed
in `tests/data/` by hand and are not committed, nor are values derived from
them; see `tests/data/README.md`. The tests that need them, or shelxl, skip
themselves when these are missing.

## Documentation

- `docs/spec.md` — specification: the policy section, the decisions of the owner (section 13.1) and the list of open questions (section 13.2)
- `docs/findings/` — what was learned about cctbx/smtbx and SHELXL behaviour, in Japanese; `docs/findings/README.md` gives one line in English for each file
- `AGENTS.md` — how the work is done with Claude Code (in Japanese)
- GitHub issues — what to do next (each one is closed with a short note when its step is done)

The project was developed in a private repository before it was published.
`decisions Dn` in the documents refers to a file of that repository's history,
and `takanawa_private#n` to its issues; neither is public.

## License

takanawa is under the BSD 3-Clause License (`LICENSE`). The executables
also contain Python, cctbx/smtbx and other parts under their own licenses; their
texts are in the `licenses/` folder of what each executable unpacks
(`THIRD_PARTY_LICENSES.txt`, and `packaging/licenses/` here).
