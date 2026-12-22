# Changes by version

The text under a version goes into the notes of its GitHub release (scripts/dev/release_notes.py).

## 0.4.0

**Accepted now**

- `SAME` with atoms of several PARTs, in its list or among the atoms that follow it (a disordered guest). A range whose end is a name in two PARTs needs the PART written: `C3^a > C6^b`.
- Riding hydrogen atoms on a parent that is bonded to atoms of two or more PARTs: `AFIX 13`, `23`, `33`, `43`, `83`, `93`, `133`, `143` and `163`, and `HFIX 13`, `23`, `33`, `43`, `93` and `163` (takanawa stopped some of these with `BAD AFIX` where SHELXL goes on, and placed others on atoms that SHELXL does not use). `HFIX 83` is accepted too, but where SHELXL puts its hydrogen atom was not compared. A group in PART n counts the bonds of its parent to the atoms of PART 0 and PART n only; a group in PART 0 counts those to the atoms of PART 0 and of the positive PART of the lowest number (the atoms of a negative PART only when no PART is positive); `BIND m n` of two positive numbers adds the other PART to the one it links, not through a third PART, all as SHELXL does. A group is taken as it was where its PART leaves no bond of the parent out (a metal too far to count in every PART, or the ordinary disordered methyl of `AFIX 137` in PART 1 and PART 2 on a parent bonded to PART 0 atoms only). Where the PARTs do leave a bond of the parent out, `AFIX` with n = 4 and `137`, `138`, `147`, `148` are taken only as the one group of its parent that refines a distance or a torsion angle (`137` and `138` where the bond the group counts is the nearest of the parent). In that case two such groups on one parent, a torsion angle where a bond of another PART is as near, the other AFIX, two groups that count different bonds of PART 0, and a `BIND` that takanawa cannot match (a negative number, or a PART that is added without all the PARTs of the parent) stop with a message that names the group.
- `ISOR` on an isotropic atom at a special position, in any PART (it has no restraint), and on an anisotropic atom on a two-fold axis in any positive PART. SIMU, DELU and RIGU are as before.
- `SWAT` with `SAME`, with free variables of the occupancies (the PART of a disorder), with `AFIX 13` together with `AFIX 33`, with a `DFIX` or `DANG` whose target is a free variable and with a free variable that nothing uses, for HKLF 4 data. `SUMP`, `EXYZ` and the AFIX and HFIX forms that were not compared still stop.
- `SHEL` with its two limits in either order (`SHEL 0.9 999` is `SHEL 999 0.9`).

**Corrected**

- `SAME` leaves out the distances from atoms that follow one without a bond, as SHELXL does.
- `BIND m n` with two PART numbers acts on `DFIX`, `DANG`, `SADI` and `FLAT` as in SHELXL: distances between the two PARTs are restrained as well, and `FLAT` makes one plane. With three PARTs and two or more `BIND`, `FLAT` and `SAME` group the PARTs as SHELXL does (`BIND 1 2` and `BIND 2 3` make the planes {2, 3} and {1}, not one plane of all three). Four PARTs or more stop with a message that names them when a `BIND` links a PART to some of a group of linked PARTs only (a chain or a star); PARTs that no `BIND` links do not stop it. The planes of a `FLAT` over several PARTs are listed in the `.lst` in the order of SHELXL, and so are the groups of equal distances of `SAME` in the summary of restraints.
- `CHIV` of a centre in a PART, with `BIND m n`: one volume of the partners of its own PART and of PART 0, as in SHELXL (it stopped before); a partner of another PART that `BIND` links is left out of it, and with fewer than 3 partners left (3 or more in the bond table) no volume is made and nothing is said, as in SHELXL (also for a centre in PART 0 with partners in several PARTs, without a `BIND`). `SAME` uses the 1,3 distance of two PARTs that `BIND` links with their signs (`BIND -1 3`).
- `SHEL`, `OMIT` or the systematic absences that leave no reflection (also for HKLF 5 data) stop with ` ** NO REFLECTION DATA **`, as SHELXL does, instead of an error from the program (`IndexError`).
- Riding hydrogen atoms on a parent that is bonded to atoms of two or more PARTs took every bond of PART 0 and of all the PARTs when their number happened to fit, and so were placed on atoms that SHELXL does not use or where SHELXL stops with `BAD AFIX` (for example `AFIX 43` in PART 0 on a parent with one bond to an atom of PART 1 and one to an atom of PART 2: SHELXL counts one bond), and `BIND m n` was left out of the count (takanawa stopped with `BAD AFIX` where SHELXL goes on, and went on where SHELXL stops). `BAD CONNECTIVITY OR GEOMETRY FOR AFIX` names only the bonds that the group counts, as SHELXL does (it named all the bonds of the parent), and the messages of `BAD AFIX` give the atoms of a negative PART their letter (`C4A^a` for PART -1).
- A `CH3` (`AFIX 33`) and a `=CH2` (`AFIX 93`) in PART n take the substituent of X that they are staggered on, or planar with, from the atoms of PART 0 and PART n (and of the PARTs that a `BIND` links to it, with the signs it is written with: `BIND 1 2` does not link PART -1 and PART -2), as SHELXL does; they took the nearest of every PART (the hydrogen atoms were turned about the bond when the nearest was in another PART). Where X has no such substituent the CH3 stops with `NOT BONDED TO SUITABLE ATOM FOR AFIX`, as SHELXL does.
- A `CH3` (`AFIX 33`, `HFIX 33`), a `=CH2` (`AFIX 93`, `HFIX 93`) and an OH that takanawa places (`HFIX 83`, `AFIX 83` with no coordinates) are oriented by the substituent of X that SHELXL takes, and stop where SHELXL stops. Where X sits on a special position (a mirror plane, a two-fold axis, an inversion centre) and the equivalent of the parent is a substituent of X (the CH of an isopropyl group, `SMe2`, `Me2O`), that equivalent counts, as in SHELXL (it was left out before). Where the substituent of X lies in line with the parent and X (the cosine of the angle X-P-Z at P above 0.995 or 0.999, by the form), SHELXL takes another substituent or stops with `BAD CONNECTIVITY OR GEOMETRY FOR AFIX`, `BAD AFIX 33` or `BAD AFIX 93`, and takanawa does the same (it went on with the substituent in line). A CH3 or `=CH2` on a parent bonded to a symmetry equivalent of X stops as SHELXL does (`H3A NOT BONDED TO SUITABLE ATOM FOR AFIX` for a CH3 or an OH with no coordinates, `BAD AFIX 33` or `93 … C2_$1` otherwise; it was put on the equivalent of the substituent); `HFIX 137` and `HFIX 147` on such a parent, where SHELXL fails, are refused. An `HFIX 83` or `AFIX 83` with no coordinates on an X with no substituent stops with `NOT BONDED TO SUITABLE ATOM FOR AFIX`, as SHELXL does. A group in PART n no longer counts a bond to an atom of PART -n (SHELXL does not).
- The same atom name in PART 1 and PART -1 of a residue, or in PART 0 and another PART, now stops with `DUPLICATE ATOM`, as in SHELXL.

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
