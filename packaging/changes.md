# Changes by version

The text under a version goes into the notes of its GitHub release (scripts/dev/release_notes.py).

## 0.4.0

**Smaller.** The one file and the folder that it unpacks into are smaller on all four systems: Windows 254 MB (743 MB unpacked) to 177 MB (546 MB), Linux x86_64 121 MB (343 MB) to 105 MB (300 MB), Linux arm64 112 MB (328 MB) to 95 MB (283 MB), macOS 75 MB (213 MB) to 59 MB (172 MB). SQLite and ICU, which nothing of takanawa uses, are left out everywhere; on Windows also the parts of Intel MKL for MPI, the TBB and sequential threading layers and the vector math (and TBB and libxml2 with them), and libiconv, the LGPL library that libxml2 used, so that the Windows program has no LGPL library any more. The output and the speed are the same as before, byte for byte on the inputs tried. Where the environment names another threading layer of MKL (`MKL_THREADING_LAYER=TBB`, `GNU` or `SEQUENTIAL`), takanawa for Windows uses the Intel OpenMP one all the same, since that is the one in the folder.

**Accepted now**

- An `.ins` with `ACTA`. It no longer stops the run: one warning says that takanawa writes no CIF (make the CIF with SHELXL), and the refinement goes on. As in SHELXL, an ACTA before HKLF gives a `BOND` table, an `FMAP 2` with its Q peaks (where the input has no `FMAP`; with a general twin this map is not calculated, and a warning says so: it is not verified there), and a `.fcf` of `LIST 4` (where it has no `LIST`); the second column of `Reflection statistics` counts down to the d of the `ACTA` 2θ (or to the resolution of the data, where they stop short of 0.833 Å); `Cell contents from UNIT …` and, for data without an equivalent reflection, `Input data appear to be merged …` are on the terminal as well. The stops are SHELXL's, with its words: `CGLS`, `L.S. 0` (or no `L.S.`) and an `FMAP` other than 2 are `… incompatible with ACTA`, and a bad number is `PARAMETER OUT OF RANGE`, `WRONG NUMBER OF NUMERICAL PARAMETERS` or `ATOM NAMES NOT ALLOWED`. The `.res` keeps the ACTA line; an existing `name.cif` is not touched. The exit code is 0, as always.
- Olex2 on Windows, macOS and Linux: `takanawa --setup-olex2 [folder]` (`takanawa.exe` on Windows) adds takanawa to the refinement programs of the Olex2 that it finds (or of the folder given), through `etc/scripts/customScripts.py`, and `--remove-olex2` takes it out again. Put takanawa on your PATH as you would shelxl: Olex2 is given the names `takanawa.exe` and `takanawa`, and, as a fallback, the path of the file that ran the command. The part in `customScripts.py` is the same on the three systems and has no path in it; it finds the small script in your own data folder. The command touches the part only where its two marks are in order (else it names the line and writes nothing), keeps a copy of the old `customScripts.py` (it stays), writes through a file beside it with `fsync`, and does not change a signed macOS application. Where the file cannot be written: Windows asks for the rights of an administrator (UAC), macOS and Linux print the `sudo` line. Restart Olex2 afterwards. Use the one file of takanawa in Olex2: Olex2 starts a program with a `PYTHONHOME` and a `LIBTBX_BUILD` (and, on Linux and macOS, a library path) of its own, which the one file takes away before it starts, and which a takanawa from pip or conda does not stand. On macOS and Linux a path of takanawa with a space in it is not started by Olex2 (the command says so). `--remove-olex2 <folder>` takes the script away too, unless another Olex2 in the usual places has the part: an Olex2 that was set up by its folder, elsewhere, then has the part but nothing to import (run `--setup-olex2` again). This was tried only with folders made like the Windows, macOS and Linux distributions of Olex2 1.5 and with stand-ins for Olex2's own Python, not in Olex2 itself.
- R_free: `L.S. n -m` and `CGLS n -m` (every m-th reflection, in the order of the `.fcf`, is left out of the refinement), and `L.S. n -1` (the reflections whose measurements all have a negative batch number in the `.hkl`). The `R1(Free)` line, the `Nfree` lines, the `x` of the `.fcf`, the starred rows of the table of the most disagreeable reflections and the other effects are those of SHELXL. The `Sigma-A` line is written, but with resolution shells that are only near SHELXL's: its values can differ in the third or fourth decimal, and more with fewer than about 100 free reflections. With `ABIN` the free reflections have no A + iB, as in SHELXL, so R1(Free) is no measure of the model, and name.fab needs the lines of the classes of the reflections of the refinement only. A positive nrf (`L.S. n nrf`) makes `ANIS` act only after nrf cycles. These still stop with a message: R_free with HKLF 5 data, with so few reflections that n - p (or n_F - p, Friedel opposites counted once) is 1 or less, a nrf that is not a whole number, and a positive nrf with `ANIS` when nrf is the number of cycles, when the U of an `ANIS` atom is fixed or tied to a free variable, together with `DELU`, `SIMU`, `ISOR`, `RIGU` or `EADP`, or for an atom of a negative PART near a special position. Of several `L.S.` and `CGLS` lines the last decides all its numbers (a number left out is 0, a bare `L.S.` is `L.S. 0`), as in SHELXL; before, a bare line was ignored.
- `SAME` with atoms of several PARTs, in its list or among the atoms that follow it (a disordered guest). A range whose end is a name in two PARTs needs the PART written: `C3^a > C6^b`.
- `ABIN` with HKLF 5 data (twinned data of TWINABS), with `BASF`, `EXTI` and `TWST`: every line of a group, the components too, takes the A + iB of its own index from name.fab. A line whose class name.fab lacks stops the run as in SHELXL, naming it with its twin component.

**Corrected**

- `SAME` leaves out the distances from atoms that follow one without a bond, as SHELXL does.
- `BIND m n` with two PART numbers acts on `DFIX`, `DANG`, `SADI` and `FLAT` as in SHELXL: distances between the two PARTs are restrained as well, and `FLAT` makes one plane. With three PARTs and two or more `BIND`, `FLAT` and `SAME` group the PARTs as SHELXL does (`BIND 1 2` and `BIND 2 3` make the planes {2, 3} and {1}, not one plane of all three). Four PARTs or more stop with a message that names them when a `BIND` links a PART to some of a group of linked PARTs only (a chain or a star); PARTs that no `BIND` links do not stop it. The planes of a `FLAT` over several PARTs are listed in the `.lst` in the order of SHELXL, and so are the groups of equal distances of `SAME` in the summary of restraints.
- `CHIV` of a centre in a PART, with `BIND m n`: one volume of the partners of its own PART and of PART 0, as in SHELXL (it stopped before); a partner of another PART that `BIND` links is left out of it, and with fewer than 3 partners left (3 or more in the bond table) no volume is made and nothing is said, as in SHELXL (also for a centre in PART 0 with partners in several PARTs, without a `BIND`). `SAME` uses the 1,3 distance of two PARTs that `BIND` links with their signs (`BIND -1 3`).
- The same atom name in PART 1 and PART -1 of a residue, or in PART 0 and another PART, now stops with `DUPLICATE ATOM`, as in SHELXL.
- `ABIN` when the part in name.fab has anomalous scattering (B of A + iB is not 0) and so has the model: in a zone whose indices a rotation or screw axis and the centre of symmetry (or the Friedel opposite) both carry to their opposites (hk0 of Pbca, P4₂/n, I4₁/a and Fddd; P4, P2₁2₁2₁ and P4₁2₁2 too, and the hexagonal and cubic groups; not P2₁/c, C2/c, R-3, P-1, P2₁, C2 or R3) takanawa took the conjugate of A + iB where SHELXL does not, or the other way round. SHELXL carries a line of name.fab to the other indices of its class by the last operation of the SYMM lines, in the order they are written, that reaches the index, and takes the conjugate when that operation is the product with the inversion; takanawa now does the same, so the order of the SYMM lines in the `.ins` counts. With B = 0 nothing changes.
- `ABIN` with f'' in the part in name.fab and in the model (B of A + iB is not 0), in a group without a centre of symmetry: the classical Flack x took the structure factor of the inverted structure at -h as F(-h) + A + iB of the line at -h, where SHELXL has F(-h) + the complex conjugate of A + iB at h (and the same for the second component of an inversion twin, in the least squares and in the `.fcf`). x and its s.u. were up to 0.14 away from SHELXL's (seen in P2₁, C2, P2₁2₁2₁, P4, P4₁2₁2, P6₁ and P2₁3; not in R3); the inversion twin with ABIN had a wrong R1 and BASF. A part with no anomalous scattering (a density from SQUEEZE) is not affected: its A + iB at -h is the conjugate of the one at h.
- The Parsons Flack x (0.3.0) repeated its fit until the slope stayed, from the slope 1; SHELXL does 10 steps from the slope 0 (x = 1/2) and stops, settled or not. Where the fit settles slowly (noisy data, often 20 to 90 steps) x, and rarely the s.u., differed in the third decimal (up to 0.02 in x on synthetic noisy data); it is the same with and without ABIN, in any space group without a centre. The values on real structures do not change by more than 0.0003 (12 to 32 steps to settle).

## 0.3.0

**Flack x by Parsons' method.** The `.lst` and the terminal now have the second value of the Flack parameter, as SHELXL writes it: `-0.006(2) from 652 selected quotients (Parsons' method)`, and the remarks that go with it (too few quotients or Friedel pairs, which of the two values has the lower s.u., absolute structure not reliable, probably wrong, or a possible inversion twin). On 14 COD structures that were not used to find the rules, the number of quotients, the values and the remarks are those of SHELXL. General twins and HKLF 5 data have no value yet; a warning says so.

**Corrected**

- `SIMU` between isotropic atoms was six restraints in place of SHELXL's one, so it pulled too hard (about three times the weight), and the number of restraints and the restrained GooF were wrong. Between an isotropic and an anisotropic atom the values now follow SHELXL as well. If you refined isotropic atoms with `SIMU` with 0.1.0 or 0.2.0, run them again.
- The s.u. of the classical Flack x was too small when x is far from 0 (a wrong hand, a twin refined without `TWIN`). For x near 0 it was right.

## 0.2.0

**Faster.** The structure factors, their derivatives and the normal equations are now made in one pass over the reflections by takanawa's own C++ code, in threads on every system. On the author's Mac (Apple M1, 8 threads), wall time in seconds; SHELXL 2025/1 runs there in a virtual machine, whose start (about 1 s) is included:

| Structure | Parameters | Reflections | L.S. | 0.1.0 | 0.2.0 | SHELXL |
|---|---:|---:|---:|---:|---:|---:|
| COD 2243923 | 67 | 1051 | 10 | 0.8 | 0.5 | 1.1 |
| COD 2244034 | 344 | 4420 | 20 | 2.5 | 1.1 | 1.5 |
| COD 2023249 | 515 | 7726 | 20 | 3.7 | 1.8 | 2.0 |
| CCDC 2333601 (crystalline sponge) | 1529 | 30485 | 10 | 19 | 8.6 | 11 |
| CCDC 2506278 | 2442 | 89240 | 10 | 74 | 39 | 64 |

Twins, HKLF 5, EXTI, SWAT and ABIN use the same code. The results are those of 0.1.0; the small differences that the `.lst` had between values of `-t` (signed zeros, the atom named after convergence) are gone on the five structures checked (macOS).

**One file.** The program is now one file, `takanawa` (`takanawa.exe`), instead of a folder with several hundred. On macOS the question about a downloaded program comes once, for this file, and no longer for the libraries in the folder.

**Accepted now**

- Atom lines as SHELXT writes them, with the peak height after Uiso.
- Residue names on restraints in structures with several molecules of the same class: `SAME_TOL`, `FLAT_TOL`, `CHIV_TOL`, the same with `*` or a residue number, and these with PART. `CONN`, `BIND` and `FREE` together with riding hydrogen atoms.
- `AFIX 66` (and 56, 59, 69) in the forms of a disordered guest: hydrogen atoms between the ring atoms or from `HFIX 43`, PART, anisotropic U, free-variable occupancies, restraints and `EADP` on the ring.
- Twins by inversion (`TWIN` and `BASF`) and extinction (`EXTI`), alone or together, with the restraints, constraints, AFIX, HFIX, PART and free occupancies of an ordinary refinement.
- `ABIN` for space groups without a centre of symmetry, and together with an inversion twin.

**Corrected**

- A range `A > B` in ISOR, SIMU, DELU, RIGU, EADP or FLAT whose ends are in different PARTs lost atoms or the whole restraint without a message in 0.1.0. It now takes the same atoms as SHELXL. If you refined such an input with 0.1.0, run it again.
- `CONN` with a name that is in two PARTs changed both atoms; SHELXL changes the first one only.
- `_shelx_F_calc_maximum` in the `.fcf` of an inversion twin was slightly too large for structures with anomalous scattering.
- HFIX inside a rigid group `AFIX 6` or `AFIX 9` freed the atoms after it; the group now stays rigid.
- Two forms that 0.1.0 took now stop with an error: `CHIV` with a range `A > B`, as in SHELXL, and `SAME` with a range from PART n to PART -n, which 0.1.0 left out without a message.
