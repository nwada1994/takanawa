# Changes by version

The text under a version goes into the notes of its GitHub release (scripts/dev/release_notes.py).

## 0.5.0

**Faster, with and without a graphics card.** Seconds for 10 cycles on a 6-core Ryzen 5 3500 (`-t6`), the last column with a GeForce GTX 1080 Ti:

| Parameters | SHELXL 2025/1 | 0.4.0 | 0.5.0 | 0.5.0 `--gpu` |
|---:|---:|---:|---:|---:|
| 344 | 0.2 | 0.9 | 0.7 | (CPU) |
| 515 | 0.5 | 1.5 | 0.9 | (CPU) |
| 1529 | 14 | 8.1 | 5.2 | 2.7 |
| 2442 | 103 | 26 | 19 | 5.2 |
| 6611, many restraints | 1081 | 245 | 156 | 26 |

Below about 800 parameters SHELXL is still faster, by less than a second. (These are the times of the Python version; the one file takes 0.1 to 0.6 s more.)

**`takanawa name --gpu`: the normal equations on an NVIDIA card.** The rows of the normal matrix (F and its derivatives, the weights, the corrections for extinction and SWAT, twins and HKLF 5 data), their product and the solution of each cycle are made on the card, in single precision with safeguards that go back to double precision on the CPU. The refined values are those of a run without `--gpu` to far less than their s.u.

- What it needs: a card of the GTX 10 generation or newer and the NVIDIA driver r525 or newer (Linux 525.60, Windows 527.41). Nothing else is installed, and it is the same executable. The card needs about 0.3 GB for 2400 parameters, 0.7 GB for 6600 and 1.1 GB for 10000.
- It can stay set in the Command line of ShelXle or Olex2: a structure that is too small for the card (roughly below 600 parameters at 10 cycles) is left to the CPU, with one line in name.lst.
- Where no card can be used (no driver, a driver that is too old, too little free memory on the card, an error in the middle of the run), takanawa goes on with the CPU and says so in one line on the screen and in name.lst. On a Mac it always says so: macOS has no CUDA.
- With several cards the faster one is used (`CUDA_VISIBLE_DEVICES` chooses among them as for any CUDA program). Without `--gpu` the card is not touched.
- Tried on a GeForce GTX 1080 Ti (Linux; the times above) and, with one structure of 824 parameters, on a card of the RTX 30 generation (Windows 11). Not tried yet: newer cards, large structures on Windows, a computer with two or more cards, and Olex2 (write `--gpu` in the Command line field of the settings of the method). Please report how it goes.

**What else is faster:** the start of the program, the restraints (they are put into the normal matrix without the zeros of their rows), the rows and the product on the CPU, reading an HKLF 4 file, the tables of a cycle, the difference map and its peaks, the .fcf and the statistics of the reflections.

**Less main memory for large structures.** The threads share the matrices of the normal equations instead of holding one each. A structure of 6611 parameters took 5.8 GB in 0.4.0 (6 threads) and takes 1.6 GB. A larger one needs about 1.2 GB + 20 p² bytes for p parameters: 3.2 GB for 10000, about 14 GB for 25000.

**What can differ from 0.4.0:** the last printed digits, from 1000 parameters on, by far less than an s.u. And the refinement now starts from the scale factor of FVAR, as SHELXL does: the wR2 and GooF printed for the first cycle can be other ones than before (they are SHELXL's), and a structure that is still far from the end no longer loses its first cycles.

**Corrected**

- Windows: after several first starts of the one file at the same moment, a folder `<version>~new<number>` could stay in the cache folder (a virus scanner held a file of the one that was not needed); it is now removed.

## 0.4.0

**Faster for larger structures.** The normal matrix is now calculated in single precision. On an Apple M1 (8 threads, 10 cycles) a structure of 2442 parameters takes 27 s instead of 39 s and one of 1529 parameters 7.0 s instead of 8.7 s; below about 500 parameters little changes. The last matrix, which gives the s.u.s, stays in double precision, and so does every cycle where single precision is not safe: `DAMP` below 0.7, a matrix that cannot be factorised, a parameter that the data do not determine. On 19 structures the refined values differ from those of double precision by less than 0.0001 s.u. The last printed digit can differ from 0.3.0. `TAKANAWA_DOUBLE=1` in the environment turns single precision off.

**Smaller.** The one file (and the folder that it unpacks into):

| System | 0.3.0 | 0.4.0 |
|---|---:|---:|
| Windows | 254 MB (743 MB) | 177 MB (546 MB) |
| Linux x86_64 | 121 MB (343 MB) | 105 MB (300 MB) |
| Linux arm64 | 112 MB (328 MB) | 95 MB (283 MB) |
| macOS | 75 MB (213 MB) | 60 MB (178 MB) |

**New**

- **Olex2.** `takanawa --setup-olex2` adds takanawa to the refinement programs of Olex2, and `takanawa --remove-olex2` takes it out again (the README has the steps). Tried in Olex2 1.5 on Windows; on macOS and Linux only with stand-ins for Olex2, so please report how it goes there.
- **ACTA** no longer stops the run. A warning says that takanawa writes no CIF, and the refinement goes on; the rest of what ACTA does to the output is as in SHELXL.
- **General twins.** `TWIN` takes any matrix that SHELXL takes, with any number of components, in any space group, together with the restraints, AFIX, PART, EXTI, TWST and the other instructions that an inversion twin takes. Before, only two forms were accepted. Still refused, with a message: components that symmetry makes equal, `CGLS`, `SWAT`, `XNPD`, EXTI with fixed fractions, and a few matrices whose numbers are not integers and that make indices SHELXL rounds in a way that was not found.
- **ABIN** with HKLF 5 data and with general twins.
- **R_free**: `L.S. n -m`, `CGLS n -m` and `L.S. n -1`, for HKLF 4 data.
- **SAME** with atoms of several PARTs (a disordered guest). A range that ends at a name found in two PARTs needs the PART written: `C3^a > C6^b`.
- **Riding hydrogen atoms** on a parent that is bonded to atoms of several PARTs. A combination that was not compared with SHELXL stops with a message that names the group.
- `ISOR` on isotropic atoms at special positions and on anisotropic atoms on a two-fold axis; `SWAT` together with `SAME`, free variables of the occupancies, `AFIX 13` with `AFIX 33`, and `DFIX` or `DANG` with a free variable as the target; `SHEL` with its limits in either order.

**Corrected: 0.3.0 gave another result than SHELXL without a message**

- Riding hydrogen atoms on a parent bonded to atoms of several PARTs could be put on atoms that SHELXL does not use (for example `AFIX 43` in PART 0 on a parent with one bond to PART 1 and one to PART 2).
- `CH3` (`AFIX 33`), `=CH2` (`AFIX 93`) and OH (`HFIX 83`) could be turned about their bond: next to a disorder, where the parent's neighbour sits on a special position (the CH of an isopropyl group on a mirror plane, `SMe2`), and where three atoms are in line.
- `AFIX 37` and `38` did not refine the torsion angle, or started it wrongly on an acetyl group.
- A group with a refined distance or torsion angle, with coordinates for some of its hydrogen atoms and `0 0 0` for the others, started at the origin of the cell. It now stops with a message.
- `BIND m n` with two PART numbers did not act on `DFIX`, `DANG`, `SADI`, `FLAT` and `SAME` as in SHELXL.
- `SAME` restrained some distances from atoms with no bond that SHELXL leaves out.
- `ABIN` whose part in `name.fab` has anomalous scattering, when the model has it too: wrong A + iB for some reflections in groups such as Pbca, P4₂/n and P2₁2₁2₁, and a wrong classical Flack x. A solvent mask (SQUEEZE) is not affected.
- The Flack x by Parsons' method could differ in the third decimal where its fit settles slowly.
- The R1 of the resolution groups in the `Analysis of variance` was up to 0.01 too large where reflections have a negative Fo². The R1 of the refinement was right.

**Corrected: messages**

- `CHIV` of a centre in a PART with `BIND m n` no longer stops.
- Limits that leave no reflection stop with `NO REFLECTION DATA`, and an atom name used twice in PARTs that SHELXL does not tell apart with `DUPLICATE ATOM`, as in SHELXL.

**Known differences from SHELXL**

- CH3 and OH groups without coordinates (`HFIX 137`, `147`): SHELXL estimates the scale of the data for its search of the torsion angle, and takanawa takes the first free variable. Where that is 10 % off, a hydrogen atom is up to 0.08 Å from SHELXL's, at 20 % up to 0.15 Å, and at 30 % or more an OH group can point elsewhere (1 Å or more). Refine the scale first, then place these groups.
- The `Sigma-A` line of R_free differs in the third or fourth decimal, and more with fewer than about 100 free reflections.
- `LIST 4` of a general twin can have rows with the same index in another order; a warning says so.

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
