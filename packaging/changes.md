# Changes by version

The text under a version goes into the notes of its GitHub release (scripts/dev/release_notes.py).

## 0.6.0

**`ACTA` writes name.cif**, with the items that SHELXL writes, the `.res` and the `.hkl`. An item that takanawa cannot give is `?`, with a warning. The absorption coefficient (mu) is computed with the values of NIST and differs a little from SHELXL's.

**f' and f'' without `DISP` are SHELXL's for Cu, Mo and Ag.** For these radiations (a wavelength within 0.01 Å of K-alpha), an element without `DISP` now takes f' and f'' from International Tables Vol. C, Table 4.2.6.8, as the IUCr publishes it; 0.5.0 took those of Sasaki. The R values, the refined values and the CIF come closer to SHELXL's (on 102 structures of the COD, R1 agreed to 4 places in 101, before in 59), so such inputs give slightly other results than in 0.5.0. Other wavelengths, and inputs with `DISP`, are as before, but for wavelengths outside Sasaki's table (below 0.1 Å, as with electrons, or above 2.9 Å): 0.5.0 took the meaningless value -9999 for an element without `DISP` there, and now it is the value of Mo K-alpha, as in SHELXL.

**`CGLS`** is solved by conjugate gradients on the rows of the Jacobian, without the normal matrix: two to three times as fast as before on large structures, and up to four times with `--gpu`, and where both converge it ends where `L.S.` ends. It is now taken with EXTI, TWIN and HKLF 5. The `Conjugate gradient solution` lines of the .lst give takanawa's own iterations, ratio of residuals and bytes.

**The transformation matrix of `HKLF` is now taken**, and computed as SHELXL does: reflections whose transformed indices are not integers are rejected and counted, a singular matrix stops, and one that changes the hand of the axes gets SHELXL's warning. Ten numbers on `HKLF` (r33 = 1) and numbers after sm (which have no effect, with a warning) are accepted too.

**Corrected: 0.5.0 gave another result than SHELXL without a message.** Run a structure again if it has one of these:

- `EXYZ` with the first atom in a general position and another atom written on a special position (or within 0.2 Å of one) with the sof 11.0: 0.5.0 gave that atom the sof 1. It now gets the sof of the position where it is written, as in SHELXL (10.5 on a mirror plane).
- A CH3 or =CH2 (HFIX or AFIX 33, 93) whose neighbour X has a substituent that another riding group does not count the bond to: another substituent was taken, and the H atoms were off (0.05 Å in the structure that was tried, up to 0.14 Å). Other inputs of this kind stopped with `InvalidConstraint ... bad connectivity`; they run now.
- `CONN`, `BIND` or `FREE` that change the bonds of the atom X next to the parent of an `HFIX 137` (or `AFIX 137`): the H atoms took each other's names.
- AFIX 153 (BH of a boron cage) where the riding group of a neighbour does not count one of the five bonds: the H atom was placed by the other four, about 1.1 Å off.
- An AFIX 7 or 8 of H or F atoms on a parent whose only other bond goes to a free H atom (CHF3 written as such a group) was turned about that bond; SHELXL does not turn it, and takanawa no longer does.
- An AFIX 7 or 8 on a parent with a free H atom and a bond that the riding group of the other atom does not count was turned about the bond to the H atom; it is now turned about the other bond.
- `SWAT`: the difference map was weighted without the factor A, which SHELXL includes. The weak Q peaks could differ from SHELXL's: their positions (by up to 0.002 Å in the inputs tried), the order of peaks of the same height and the last peaks of the list. The refined values, the R values and the .fcf are the same as in 0.5.0.
- Reflections with sin(theta) > 1 for the wavelength of CELL: they were used; they are now rejected, as in SHELXL, with a warning that gives their number.
- HKLF 5 where the last observation is left out (OMIT, SHEL): the resolution in the header of the .fcf now counts the component lines that are left over, as SHELXL does.
- `HKLF` with a negative sm: the sigmas were used with their negative sign; they are now taken by their size.
- `SIMU` that names H or D atoms (by name, `$H`, or at the start of a range): they were left out, and are restrained now. An H atom at the end of a range is not restrained, as in SHELXL.
- `SIMU`, `RIGU`, `DELU` and `ISOR` with an element (`$C`) in a structure with residues. Without a suffix they take the atoms of all residues (0.5.0: of residue 0), with `_n` those of residue 0 (0.5.0: of residue n), and with a class or `*` none (0.5.0: of each residue).
- `SIMU`, `RIGU`, `DELU` and `ISOR` without atom names, with `_0`, or with `_n` where residue n has no atom other than H: they apply to all atoms (0.5.0: the atoms of residue 0, or none).
- `SADI` and `CHIV` with a class or `*` when a residue lacks one of the names: only the pairs with the name (`SADI`) or the name (`CHIV`) are left out (0.5.0: the whole residue).
- A residue number on an atom name of a line with a class or `*`, as `DFIX_LIG 1.5 C1_1 C2`: it is not used, and the name is the atom of each residue that the line is applied to (0.5.0: the atom of the residue of the number). This is so for `DFIX`, `DANG`, `SADI`, `CHIV`, `DELU`, `SIMU`, `RIGU`, `ISOR`, `EADP`, `EXYZ`, `BIND`, `FREE`, `CONF`, `RTAB`, `MPLA`, `HTAB` and `FLAT` (where 0.5.0 stopped), and each such line gets a warning. `SAME`, `CONN`, `HFIX` and `ANIS` use the number, as before.
- `EADP_LIG C1_1 C1_2 C1_3`, meant as one group over three residues: as the numbers are not used, each residue has only its C1 and nothing is constrained (0.5.0 gave the three atoms one U, so the number of parameters changes). Write `EADP C1_1 C1_2 C1_3`.
- `CONN` reads its names as SHELXL does, on every line. A name without a residue number is only its first atom in the file among the residues of the line, not one atom in each residue, and a line without a suffix looks in all residues (0.5.0: in the residue where the line stands, so that in a structure with residues another atom can be taken now, also where 0.5.0 found none and said so). `C2 > C4` runs from the first C2 to the first C4 in the file, and a name that follows a range takes it on (`C1 > C2 C5` is C1 to C5; 0.5.0: C1, C2 and C5). `_0` names nothing, and on a line `CONN_0` only names with a residue number are found (0.5.0: the atoms of residue 0). H and D atoms are not found by their names (0.5.0: a range could end at one). This changes which atoms are bonded, and with that the bond tables and the restraints that follow the bonds (`DELU`, `SIMU`, `RIGU`, `CHIV`). A line that may not do what it says gets a warning. To change the same atom in every residue, write one line for each residue (`CONN_1`, `CONN_2`, ...).
- `EXTI` at a very short wavelength (electron diffraction, about 0.02 Å): it stayed at its input value or stopped on the way, and is refined now. SHELXL moves EXTI there by much smaller steps, so the values after the same few cycles can differ (both end at the same place), and the s.u. of parameters correlated with EXTI can be up to 9 % larger than SHELXL's.
- `CONN` with an element and a PART mark (`CONN 0 $C^b`): only the atoms of that PART (0.5.0: of all PARTs).
- `HTAB`, `RTAB`, `CONF` and `MPLA` with `*` leave out residue 0, as the restraints do (0.5.0 took it).
- `HTAB D A` with a class or `*`: where several residues have both atoms, there is no row for any of them, only the line `No suitable H-bond found for ...`, with a warning (0.5.0: the row of the first residue, with a note; with three residues or more the distance on the line differs from SHELXL's, whose value follows no rule that was found). Write `HTAB_1`, `HTAB_2`, ... for the rows. Where one residue alone has both atoms, its row is written (0.5.0: none, if it was not the first). The lines with a class or `*` come after the others in the table.

**Restraint lines that do not do what they say get a warning**, on the screen and in name.lst, with the line number: a name or a class that is not there, a line that restrains nothing (and why, when its atoms are isotropic), a restraint written twice, pairs of atoms in different PARTs, a line without atom names that applies to all atoms, a residue number on an atom name of a line with a class or `*`, which is not used, and an `EADP` or `EXYZ` that constrains nothing without its numbers. A `SIMU` without atom names gets a line that says how many pairs of how many atoms it restrains.

**Now accepted:** `CHIV` without atom names (it restrains nothing), several `DELU` that select the same pair (restrained once, with the smallest sigma), `_0` on an atom name of a line with a class or `*` (not for `SAME`; on `CONN` it names nothing), `$El` on `DELU`, `SIMU`, `RIGU` and `ISOR` for an element of `SFAC` that no atom has (`ISOR $O`: it selects no atom, and a line without a class or `*` that names nothing else applies to all atoms, with a warning), and on `CONN` a range that runs backwards (its start alone is taken), a name after `>` that is not there, `> >`, `A > B > C`, and `_0`, `_+` and `_-` (they name nothing), all as in SHELXL.

**Riding H atoms on a parent bonded to atoms of more than one PART** are calculated as SHELXL does in the forms where 0.5.0 stopped: PART n with PART -n, `BIND` with negative or mixed PART numbers, a parent that is itself in a PART and bonded to another PART through `BIND`, two groups of one parent, a torsion angle refined where a bond of another PART is nearer than the one that the group counts, and n = 0, 1 and 2 without coordinates. A warning tells where SHELXL could turn the torsion angle about another bond.

**`EADP` and `EXYZ` now take atoms on special positions**, as SHELXL does. The first atom of the group in the file gives every atom its U, with the constraints of its own site, also where the sites of the others would not allow the values (there is no message, as in SHELXL). The atoms of `EXYZ` take the coordinates of the first one, and a sof of 11.0 is the share of the position where the atom is written (10.5 on a mirror plane, 11.0 in a general position).

**A fixed or free-variable isotropic U of an atom on a special position** (as `10.05` or `21.0`) is now taken. For an anisotropic U it still stops.

**`CONN`, `BIND` and `FREE` with riding hydrogen atoms** are taken: the hydrogen atoms, and the groups that turn about a bond (AFIX 7, 8), are placed with the edited connectivity table, as in SHELXL (0.5.0 stopped where an edit changed the bonds of a parent). Where SHELXL stops, takanawa stops with its words. The text of `BAD AFIX` now names every bond of the parent, as SHELXL does. AFIX 7 and 8 also run with a `BIND m n` of PART numbers, on a parent without a bond, where the group is not turned, as in SHELXL, and for a methyl of two PARTs written as two such groups. Where SHELXL would turn such a group about another bond (an SO3, PO3 or CHCl3 written as AFIX 7, or a parent bonded to F atoms only), takanawa keeps its own and says so in a warning.

**`BLOC` is now taken.** Each cycle refines the positions, or the sof and U, of the atoms of its block, as SHELXL does, with 0.75 of the shifts in every cycle, and the su of distances and angles are the largest that a block gives. It is not faster than the full matrix. takanawa warns where its result differs from SHELXL's: where SHELXL adds derivatives to wrong parameters (the U of a later atom of an `EADP` group in a cycle without the x, y, z of the first, as with `BLOC 1; BLOC -2`; a riding H atom named without its parent), and, in a polar space group, where the coordinates are split over blocks. It also warns where a block names only some atoms of an `EADP` group. U or coordinates tied to free variables (as `21.0`) or partly fixed still stop with `BLOC`. With `--gpu` the last M cycles (M the number of blocks) are computed on the CPU. H atoms and atoms of a rigid group that the block does not name are not moved with their parent, as in SHELXL: name them in the same block (a warning says so where they are left behind).

**`SWAT` is computed as SHELXL does over more of its range and with more kinds of input.** g above 1 (with SHELXL's warning from 1.2), a start at U = 0 and a g or U that falls below 0 during the cycles no longer stop the run, and `SWAT` is now taken with `CGLS`, `BLOC`, `TWIN` and `BASF`, HKLF 5, `EXYZ`, `SUMP` on free variables or `BASF`, and every `AFIX` and `HFIX` (with HKLF 5 data fewer of them, as for `EXTI`). A cycle that would take both g and U to 0 or below still stops the run, with a message (SHELXL goes on there). From some starting values the cycles can end at other values than SHELXL's; where g and U are not determined at the end of the cycles, takanawa now says so in most cases: try other starting values. Still refused: a negative U, g = U = 0, `EXTI`, `XNPD`, `SUMP` on g or U, `ABIN`, coordinates or U tied to free variables, and partly fixed U or coordinates.

**Also accepted now:** `SFAC` with the coefficients of the scattering factor (the long form, used for electron diffraction), also mixed with the short form. A line whose factor at θ = 0 is 0 or less, a name that is not an element and a covalent radius of 0 or less stop with a message. A refinement in which no parameter of an atom is refined (only the scale factor, with or without `EXTI` or `BASF`) runs; it stopped with `max() argument is an empty array`.

**Now stops, as SHELXL does** (0.5.0 went on):

- `DFIX_LIG 1.5 C1_1 C1_2`, a line with a class or `*` that was meant to restrain atoms of two residues: the numbers are not used, both names are the C1 of one residue, and the run stops with `DUPLICATE ATOMS C1_1 IN DFIX INSTRUCTION`. Write such a line without the class: `DFIX 1.5 C1_1 C1_2`.
- `DFIX` or `DANG` without atom names.
- `ACTA` with `MERG 3` in a structure without a centre of symmetry.
- A `DFIX`, `DANG` or `SADI` with a class or `*` and an odd number of names, when a missing name left out every residue (on other lines 0.5.0 stopped at an odd number already).
- A `SADI` that pairs an atom with itself.
- A name without a residue number on a line with `_0`, and an element on `CHIV`.
- `CONN` with `$El` before or after `>` (`C1 > $C`, `$C > C3`), and with a range whose start is not found (`H1 > C3` for an H atom, `CONN_0 0 C1 > C3`).

**Also stops now:** an AFIX 7 or 8 on a parent with two bonds of which the riding group of the other atom does not count the shorter one (0.5.0 turned the group about the longer one without a message).

**Faster:** restraint lines without atom names in structures with many residues (with 1000 residues and 10000 atoms, about 1 s less for each such line).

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
