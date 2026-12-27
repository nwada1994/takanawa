# License texts for the takanawa executable folders

`scripts/build_binary.sh` copies one folder of this directory into the `licenses/` folder of the
executable folder for the same platform:

| this folder | copied to |
|---|---|
| `applesilicon/` | `bin/takanawa_applesilicon/licenses/` |
| `linux_x86_64/` | `bin/takanawa_linux_x86_64/licenses/` |
| `linux_arm64/` | `bin/takanawa_linux_arm64/licenses/` |
| `windows_x86_64/` | `bin/takanawa_windows_x86_64/licenses/` |

`data/` is copied into the `licenses/` folder of every platform: the data that takanawa itself holds
and that is not under takanawa's license (below, "Data").

The license texts of the platform folders are the files of conda-forge packages, copied unchanged and committed here, so
that a build does not depend on the local env. `NOTICE.txt` in each folder is written for takanawa
(it names the library, its version and file, and where its source is: for the LGPL libraries, the
`takanawa-<version>-<platform>-lgpl-sources.tar.gz` that is attached to the GitHub release of the same
version, made by `scripts/dev/lgpl_sources.py` from the recipe and the upstream sources of the conda-forge
package that the library came from; the build stops if the LGPL libraries of a folder are not the ones its
`NOTICE.txt` names). The texts are LF line endings (`.gitattributes`).

`common/` would hold the texts of a package whose conda package carries no license text, copied from the
source named in the note (`PACKAGE_TEXTS` in `packaging/third_party_licenses.py`). It holds no file now:
the one such text, the section "SQLite Is Public Domain" of https://www.sqlite.org/copyright.html (for
libsqlite, whose conda package states its license as `blessing` and has no text), went with libsqlite,
which no folder has (`packaging/left_out.py`).

Every folder also gets `licenses/THIRD_PARTY_LICENSES.txt` at build time (not in git): it lists every
part of the folder (libraries, DLLs, extension modules, the modules inside the executable, the Python
interpreter and the PyInstaller bootloader) under its conda-forge package, with the license that the
package states and the license texts, taken from the package: `info/licenses` and `share/licenses`, and
always the license files among the installed files (the texts of the parts a package vendors); `common/`
when a package has no text at all. A part without a text fails the build.

## Where each file comes from

Each file is in the `info/` part (`info/licenses/`) or the `pkg/` part (`share/licenses/`) of a conda
package. The packages are the ones that the CI environment (`environment.yml`, run 48029680399,
2026-12-08) and the Mac env (`env/`) installed. The GCC runtime exception text is in the `pkg` part of
the `libgcc` package, under `share/licenses/gcc-libs/`, not in `info/licenses/`.

| file | folder | package | version and build | path in the package | sha256 |
|---|---|---|---|---|---|
| `COPYING.LIB` | `applesilicon/` | libiconv (osx-arm64) | 1.18 `he4c29f2_3` | `info/licenses/COPYING.LIB` | `20e50fe7aae3e56378ebf0417d9de904f55a0e61e4df315333e632a4d3555d95` |
| `RUNTIME.LIBRARY.EXCEPTION` | `applesilicon/` | libgcc (osx-arm64) | 16.2.0 `h3cf6597_7` | `share/licenses/gcc-libs/RUNTIME.LIBRARY.EXCEPTION` | `9d6b43ce4d8de0c878bf16b54d8e7a10d9bd42b75178153e3af6a815bdc90f74` |
| `COPYING.LIB` | `linux_x86_64/` | libiconv (linux-64) | 1.18 `h0cb94f2_3` | `info/licenses/COPYING.LIB` | `20e50fe7aae3e56378ebf0417d9de904f55a0e61e4df315333e632a4d3555d95` |
| `RUNTIME.LIBRARY.EXCEPTION` | `linux_x86_64/` | libgcc (linux-64) | 16.2.0 `ha9f2e26_7` | `share/licenses/gcc-libs/RUNTIME.LIBRARY.EXCEPTION` | `9d6b43ce4d8de0c878bf16b54d8e7a10d9bd42b75178153e3af6a815bdc90f74` |
| `RUNTIME.LIBRARY.EXCEPTION` | `linux_arm64/` | libgcc (linux-aarch64) | 16.2.0 `h205dda4_7` | `share/licenses/gcc-libs/RUNTIME.LIBRARY.EXCEPTION` | `9d6b43ce4d8de0c878bf16b54d8e7a10d9bd42b75178153e3af6a815bdc90f74` |
| `mkl/license.txt` | `windows_x86_64/` | mkl (win-64) | 2026.2.1 `h5461014_12` (2026.3.0 `h5461014_544` has the same text) | `info/licenses/mkl/info/licenses/license.txt` | `7721633d0ddff43fae25ebfd405f8166a0ce730cbcec44f2f3ad9d5eb8ac9a6f` |
| `mkl/tpp.txt` | `windows_x86_64/` | mkl (win-64) | 2026.2.1 `h5461014_12` (2026.3.0 `h5461014_544` has the same text) | `info/licenses/mkl/info/licenses/tpp.txt` | `e7dad56601956b5f1fd3317420ad399136a6bfc1c3b9cb6d54eb358a6e1afea2` |

- `COPYING.LIB` is the GNU Lesser General Public License, version 2.1 (LGPL-2.1). The same file is in the
  libiconv packages of the three platforms (checked byte for byte).
- `RUNTIME.LIBRARY.EXCEPTION` is the GCC Runtime Library Exception, version 3.1. The same file is in the
  libgcc packages of the three platforms (checked byte for byte).
- `mkl/license.txt` is the Intel Simplified Software License (Version October 2022). `mkl/tpp.txt` is the
  Intel "third-party programs" file that that license refers to (its notices for HPCG and other
  components). It is copied with the license because the license refers to it.
- The Linux and Windows files are from the packages that the CI environment installed (run 48029680399),
  downloaded from `https://conda.anaconda.org/conda-forge/<subdir>/`: linux-64 libgcc `ha9f2e26_7` and
  libiconv `h0cb94f2_3`, linux-aarch64 libgcc `h205dda4_7`, win-64 libiconv `hc1393d2_3` and mkl
  `h5461014_12`. The Mac files are from the env's package cache (`.mamba/pkgs/`).

## Data

`data/` holds what goes with `src/takanawa/shelx/dispersion_table.py`, the f' and f'' of Cu, Mo and Ag K-alpha
(spec §6.3; written by `scripts/dev/make_dispersion_table.py`):

| file | what it is | sha256 |
|---|---|---|
| `IUCr-dispersion-table.txt` | written for takanawa: the source (COMCIFS Enumeration_Templates, `templ_enum.cif`, the commit), the license (CC BY 4.0) and what was changed | (not a copy) |
| `CC-BY-4.0.txt` | the file `LICENSE` of that repository at the same commit, unchanged: the legal code of CC BY 4.0 | `f5b745ef98087f531e719ee8ca6a96809444573ecc7173c6fa68eaad39b3cc3f` |

The commit is in the script, the module and the notice: change them together.

## Not in this folder

- The GPL-3.0 text is not in the conda packages. `NOTICE.txt` gives its URL.
- The PyInstaller bootloader's text (GPL-2.0-or-later with the bootloader exception) is not here; it is
  in `THIRD_PARTY_LICENSES.txt`, from the conda package `pyinstaller`.
- The Microsoft runtime DLLs (Windows: vcruntime140, msvcp140, vcomp140, concrt140, vccorlib140, vcamp140,
  ucrtbase and api-ms-win-*) are not in the folder at all; `packaging/takanawa.spec` drops them on Windows.
  Their conda packages (`vc14_runtime`, `vcomp14`, `ucrt`) carry Microsoft's terms, which forbid shipping
  them with an application. Users install Microsoft's Visual C++ Redistributable (`windows_x86_64/NOTICE.txt`,
  item 2).
- The LGPL-2.1 text of libquadmath (Mac and Linux x86_64) is `COPYING.LIB` of the folder: the package that
  carries libquadmath (libgcc) has no LGPL text, so the libiconv text is used.
