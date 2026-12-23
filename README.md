# takanawa: open-source, SHELXL-compatible crystal structure refinement

takanawa is an open-source (BSD-3-Clause) alternative to SHELXL for the least-squares refinement of small-molecule
crystal structures from single-crystal X-ray diffraction data, for the refinements made while a structure is being built.
It reads SHELXL `.ins/.res` and `.hkl` files as they are, builds the model with SHELXL's semantics, refines it with
cctbx/smtbx (the engine behind olex2.refine), and writes `.res`, `.lst` and `.fcf` the way SHELXL does. ShelXle can call
it the way it calls shelxl. It runs on macOS, Linux and Windows.

**It does not replace shelxl for the final refinement:** that and the CIF stay with shelxl. takanawa writes no CIF: an
`.ins` with ACTA is read as shelxl reads it, a warning says that no CIF is written, and the refinement goes on.

## When to use it, and when not

Use it for

- refinement on F² while a model is being built, from ShelXle or from the command line (HKLF 4 data, and HKLF 5 in the
  forms that were checked)
- disordered structures: PART, free variables, and the restraints DFIX, DANG, SADI, SAME, FLAT, CHIV, DELU, SIMU, RIGU, ISOR and SUMP
- riding hydrogen atoms (AFIX, HFIX), EADP and EXYZ, twins (TWIN, BASF: any law that shelxl takes), EXTI, SWAT, and solvent masks (ABIN)
- a first look at the absolute structure: the Flack parameter by the classical fit and by Parsons' method
- large structures such as crystalline sponges, where the time of a run matters (see the times below)
- scripts and pipelines that need a refinement program whose source can be read and changed

Use something else for

- the final refinement and the CIF for publication: shelxl (ACTA gives a warning that no CIF is written)
- structure solution, powder or neutron data, and macromolecules
- inputs with an instruction that takanawa does not support yet, among others R_free with HKLF 5 data,
  AFIX m > 16 (a FRAG fit), SPEC, MOVE, BUMP, and twins of forms not compared with shelxl (components that symmetry
  makes equal; matrices with numbers that are not integers or multiples of 1/16 whose products with an index fall
  within 0.00001 of a half, or that make an index that is neither an integer nor a half on a glide or centring plane)

An unsupported instruction that would change the result stops the run with an error line instead of giving a different
result. Some of the instructions above are accepted only in the forms that were compared with shelxl; `docs/spec.md`
section 5 lists every instruction and its state.

## How close it is to SHELXL

The 18 structures of `tests/data/cod/` (from the Crystallography Open Database, 3 to 515 parameters, centrosymmetric,
chiral and polar) were refined by takanawa 0.2.0 and by SHELXL from the same `.ins` and `.hkl`, with 10 cycles and the
same DISP values:

| Value | Largest difference in the 18 structures |
|---|---|
| R1 (Fo > 4σ, and all data), numbers of reflections and parameters | none in the printed digits |
| wR2 | 0.0001 |
| GooF | 0.002 |
| Coordinates (fractional) | 0.000002 |

The standard uncertainties agree within 1% or the printed digits, except those of one to three atoms along a polar axis in
each of 4 polar structures (up to about 0.0002 Å). `env/bin/python -m pytest -m slow tests/shelxl/test_cod.py` repeats the comparison where shelxl is installed.

Wall time in seconds on the author's Mac (Apple M1, 8 threads). SHELXL 2025/1 runs there in a virtual machine, whose
start (about 1 s) is included:

| Structure | Parameters | Reflections | L.S. | takanawa 0.2.0 | SHELXL |
|---|---:|---:|---:|---:|---:|
| COD 2243923 | 67 | 1051 | 10 | 0.5 | 1.1 |
| COD 2244034 | 344 | 4420 | 20 | 1.1 | 1.5 |
| COD 2023249 | 515 | 7726 | 20 | 1.8 | 2.0 |
| CCDC 2333601 (crystalline sponge) | 1529 | 30485 | 10 | 8.6 | 11 |
| CCDC 2506278 | 2442 | 89240 | 10 | 39 | 64 |

## Download

The executable (Python and cctbx inside, nothing to install) is on the
[Releases page](https://github.com/nwada1994/takanawa/releases), one file per system:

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
curl -L https://github.com/nwada1994/takanawa/releases/download/v0.3.0/takanawa-0.3.0-applesilicon.tar.gz | tar xz
```

On Windows SmartScreen asks once ("More info", then "Run"). The Windows zip does not contain Microsoft's Visual C++ run-time:
install the latest Microsoft Visual C++ Redistributable (x64) before the first run, even if an older one
is installed. The release also has `SHA256SUMS.txt` and, for the systems whose program contains an LGPL
library (libquadmath on macOS and Linux x86_64), its complete source as
`takanawa-<version>-<platform>-lgpl-sources.tar.gz`.

The oldest macOS and glibc are the versions that the program files declare (macOS 11.0
and glibc 2.17 for 0.1.0 to 0.3.0; the text of the release has them). Each program has been tried on the
system it was built on (macOS 15 for Apple Silicon, Ubuntu 22.04 for Linux), and the Windows one also on Windows 11 with
an Intel processor and from Olex2 1.5, but not on the oldest system.

## Usage

As shelxl: in the directory of the structure,

```sh
takanawa name            # name.ins + name.hkl -> name.res, name.lst, name.fcf
takanawa name -t4        # shelxl's flags -a -b -c -g -m -t are accepted
```

In ShelXle, give the path of takanawa in place of shelxl.

In Olex2 (Windows, macOS, Linux), put takanawa on your PATH as you would shelxl, and run `takanawa --setup-olex2`
(`takanawa.exe` on Windows) once, with Olex2 closed. It adds takanawa to the refinement programs of the Olex2 that it
finds, by adding a part, between two marks, to `etc/scripts/customScripts.py` (which Olex2 does not update) and writing a
small script in your own data folder; a copy of the old `customScripts.py` stays beside it. Restart Olex2.
`takanawa --remove-olex2` takes it out again (a structure saved with takanawa as its refinement program cannot read its
settings in an Olex2 without it; and Olex2 keeps the program chosen last as that of new structures, so before taking
takanawa out choose ShelXL or olex2.refine in Olex2 and close it, or, if it is out already, choose ShelXL once: otherwise
opening a new structure ends with `KeyError: 'takanawa'`; the command says so when `user.phil` of Olex2 still has takanawa,
and does not change it). `takanawa --setup-olex2 /path/to/Olex2` (on macOS, the `olex2.app`) names an Olex2 that
is not found. Where the file cannot be written: Windows asks for the rights of an administrator; macOS and Linux print the
`sudo` line to run; a signed macOS application is left as it is. Olex2 starts a program by its file name from its own PATH,
so an Olex2 that was not started from a shell (macOS, from the Finder) is also given the path of the file that ran the
command. Use the one file of takanawa in Olex2 (not pip or conda): Olex2 starts a program with a `PYTHONHOME`,
`LIBTBX_BUILD` and library path of its own, which the one file takes away. On macOS and Linux Olex2 does not start a takanawa whose path has a space
in it. `--remove-olex2 <folder>` also takes the script away, unless another Olex2 in the usual places has the part. A copy of
`customScripts.py` is not made again when a copy with the same content is there.
takanawa still writes no CIF. If the box Client in the Refine part of Olex2 is ticked, Olex2 may stop with `Failed to
start the refinement` before it starts takanawa (any program): untick it. Olex2 does not hand its Threads setting to
takanawa (only to shelxl, xl, shelxt and xt), so takanawa uses all the processors; to set the number, write `-t8` in the
Command line field of the settings of the method (L.S. or CGLS). The commands were tried in Olex2 1.5 on Windows; on macOS
and Linux only with folders made like the distributions of Olex2 1.5 and stand-ins for its Python, not in Olex2 itself
(`docs/findings/olex2.md` has the steps for trying them).

In a script, do not rely on the exit code: as with shelxl it is 0 even when the run stops with an error. Errors and
warnings are lines of the form `** ... **` on the standard output, and those that begin with `** Warning:` do not stop
the run. A warning (an ACTA in the `.ins`: takanawa writes no CIF), an error (as shelxl, ACTA does not go with CGLS or
`L.S. 0`), and the final R values of a run that went through:

```
 ** Warning: ACTA is read but takanawa writes no CIF: make the CIF with shelxl (line 10) **
```

```
 ** L.S. 0 incompatible with ACTA **
```

```
 wR2 = 0.0572, GooF = S = 0.998, Restrained GooF = 0.998 for all data
 R1 = 0.0196 for 980 Fo > 4sig(Fo) and 0.0220 for all 1051 data
```

Without DISP lines in the `.ins`, f' and f'' come from the Sasaki table, which differs a little from SHELXL's values;
takanawa says so in a warning.

For CH3 and OH groups without coordinates (HFIX 137 and 147), SHELXL estimates the scale of the data for its search of the
torsion angle, and takanawa takes the first free variable. Where that is not the scale of the data, the angle differs: 10 % off
moves a hydrogen atom by up to 0.08 Å, 20 % by 0.15 Å, and at 30 % or more an OH group can be in another maximum (1 Å or
more; a CH3 group by up to 0.2 Å).

## From source

```sh
scripts/bootstrap.sh     # micromamba, cctbx-base from conda-forge and the C++ kernel, all inside this directory
env/bin/takanawa name
```

`docs/development.md` has the details: the other systems, building the executable, the tests and the test data.

## How it was made

SHELXL's behaviour is taken from its manual and from running shelxl; its binary is never analysed and its code never
reused. takanawa is a personal project and is not affiliated with, or endorsed by, the authors of SHELX. To compare with
it you need your own licensed copy of shelxl; takanawa itself runs without it.

## Documentation

- `docs/spec.md` — specification: the policy section, the decisions of the owner (section 13.1) and the list of open questions (section 13.2)
- `docs/development.md` — setup from source, building the executables, tests and test data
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
