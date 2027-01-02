# Findings

What was learned about SHELXL's behaviour (from its manual and from running it) and about cctbx/smtbx,
one file per topic. The files are in Japanese; this index gives one line in English for each.
`decisions Dn` refers to a document of the private predecessor repository, `takanawa_private#n` to its
issues, D-n and I-n to the tables of `docs/spec.md` §13.

## Input and syntax

- [`cif-output.md`](cif-output.md): How takanawa writes name.cif for an input with ACTA: the rule of each item as SHELXL 2025/1 has it, what is written `?`, and the item-by-item comparison on COD and CCDC structures. (issue #11, D-162, D-168)
- [`command-line.md`](command-line.md): SHELXL's command-line behaviour and what it writes on errors, including file names and exit codes. (I-15)
- [`acta.md`](acta.md): What SHELXL does with an ACTA (it works as if BOND, FMAP 2 and LIST 4 were given, counts the second column of the reflection statistics at the d of the CIF's full data, and stops for CGLS, L.S. 0 and an FMAP other than 2), the reading of its numbers, how takanawa follows it, and what is left out with a general twin (the FMAP 2) and why. (issue #9, D-148)
- [`frag-lines.md`](frag-lines.md): Which instructions SHELXL rejects inside a FRAG ... FEND block, and how the block is kept in .res. (step 13)
- [`sfac-long.md`](sfac-long.md): The long form of SFAC (coefficients of the scattering factor): how SHELXL reads it and where each number acts, what takanawa accepts, and EXTI at the wavelength of electrons (a column that D-50 had dropped; SHELXL's smaller steps and su); also lines with a = 0 or f(0) = 0, and a refinement with no atom parameter. (issue #11, D-167, D-170)
- [`syntax.md`](syntax.md): How SHELXL reads instruction names, bracketed standard uncertainties and the number of values each instruction takes. (D-23)
- [`move-omit-atoms.md`](move-omit-atoms.md): MOVE (which atoms it moves, codes, what stops it) and OMIT with atom names, plus four small differences: the CIF occupancy of riding H on a mirror, the special position constraint section of the .lst, the labels of CH2 H, and the boundary of OMIT s 2theta. (issue #11, D-167)
- [`unit.md`](unit.md): The UNIT instruction: SHELXL's warnings for cell contents, the F(000) value, and the errors for missing or repeated UNIT.

## Model building, AFIX and hydrogens

- [`afix-shapes.md`](afix-shapes.md): How AFIX m = 5, 6, 10 and 11 fit an ideal rigid shape to a group of atoms, and which forms are accepted. (step 23)
- [`afix.md`](afix.md): What each AFIX code does in SHELXL, which codes make constraints, and which ones iotbx reads and ignores.
- [`anis.md`](anis.md): How ANIS makes atoms anisotropic: the atom names and ranges it accepts, and the known differences from SHELXL.
- [`bond-table.md`](bond-table.md): The connectivity table built from covalent radii for riding H and bonding rules, with the CONN, BIND and FREE edits. (step 13-2)
- [`cif-inputs.md`](cif-inputs.md): What stopped the .res files of two deposited structures (SHEL in either order, ISOR at special positions, SWAT with SAME and free variables, riding H of a disordered parent for every AFIX m, in PART n and in PART 0, with BIND m n, the groups that refine a distance or a torsion angle, and the substituent of X that a CH3 or =CH2 is oriented by) and the rules found; riding H with the connectivity table that CONN, BIND and FREE edit, and the axis that AFIX 7/8 turn about.
- [`hfix.md`](hfix.md): HFIX and riding hydrogens: how SHELXL names and places H atoms, the zero-coordinate cases, and X–H distances. (I-11, I-21)
- [`hfix-c7-search.md`](hfix-c7-search.md): A case study of a CH3 torsion start that differs from SHELXL, checked against the structure factors SHELXL wrote.
- [`hfix-dummy-symmetry.md`](hfix-dummy-symmetry.md): Why hydrogens placed before refinement can start in a wrong position on a mirror plane, and the fix.
- [`hfix-generation-lifecycle.md`](hfix-generation-lifecycle.md): A diagnostic that separates the generation error from the history of a zero-step HFIX setup. (D-50)
- [`hfix-initial-map.md`](hfix-initial-map.md): The coefficients of the initial difference map used for CH3 and OH torsion searches, changed to match SHELXL.
- [`hfix-merge.md`](hfix-merge.md): Merging the HFIX and ANIS work into main, with the test results and the differences recorded as known limits.
- [`hfix-normal-scaling-review.md`](hfix-normal-scaling-review.md): An independent review of how the normal matrix is projected for parameters whose derivatives are zero. (D-50)
- [`hfix-projection-resume.md`](hfix-projection-resume.md): Diagnosis of the unit dependence in the HFIX projection, and how to tell true zero derivatives from small ones. (D-50)
- [`hfix-unit-solver-design.md`](hfix-unit-solver-design.md): Design and numerical checks for a unit-invariant solve of the normal equations with true zero derivatives. (D-50)
- [`hfix-zero-provenance.md`](hfix-zero-provenance.md): Using the symmetry history of generated hydrogens as a proof of true zero derivatives, and where that proof fails. (D-50)
- [`riding-hydrogens.md`](riding-hydrogens.md): Riding hydrogens: X–H distances at low temperature, the H order in CH2 and CH3 groups, and the U = −T rule.

## Restraints

- [`bump.md`](bump.md): A search for a public source of the BUMP lower bound; none matched SHELXL, so BUMP stays an error. (step 19-1)
- [`chiv.md`](chiv.md): The CHIV restraint: its definition, partner atoms, targets, weights and counts, checked against SHELXL. (step 15-1)
- [`delu.md`](delu.md): The DELU restraint: the direction factor for non-orthogonal cells, the bond pairs, sigma, and the checks against SHELXL.
- [`dfix-weights.md`](dfix-weights.md): DFIX and DANG weights, counts, su and negative targets, and how the Restrained GooF term is formed. (step 14-1)
- [`flat.md`](flat.md): The FLAT restraint: the volume definition, sigma and weight, and how rows and table entries are named. (step 15-2)
- [`restraint-combinations.md`](restraint-combinations.md): Tests of several restraint kinds in one input, on synthetic and saved real structures, and the differences found. (step 19-3)
- [`restraint-names.md`](restraint-names.md): How restraint instructions resolve atom names: residues, class, wildcards, PART and EQIV; which lines SHELXL takes without a word and takanawa warns about. (step 13-1, issue #11)
- [`restraint-weight-rule.md`](restraint-weight-rule.md): The weight rule for restraints whose sigma depends on the difference, found from the SUMP tests. (step 18-1e)
- [`restraints-survey.md`](restraints-survey.md): The first survey of restraints: how they are used, the objective scale, the counts and the open questions. (I-14)
- [`rigu.md`](rigu.md): The RIGU restraint: the local frame, the per-component sigma, and the rules checked against SHELXL.
- [`rigu-triclinic.md`](rigu-triclinic.md): The RIGU and DELU coordinate formulas for triclinic cells, the formula that was found, and what remains. (step 16-3)
- [`sadi.md`](sadi.md): The SADI restraint: grouping of equal-sigma distances, weights, counts and the Restrained GooF term. (step 14-2)
- [`same.md`](same.md): The SAME restraint: how reference and following atoms are paired, and how the 1,2 and 1,3 distance groups form; atoms in several PARTs, and how FLAT, SAME and CHIV group PARTs that `BIND m n` links (3 PARTs or more). (step 17, 0.4.0)
- [`simu-isor.md`](simu-isor.md): The SIMU and ISOR restraints: their definitions, atom pairs, terminal atoms, weights and counts.
- [`sump.md`](sump.md): The SUMP restraint: its definition, weight and checks against SHELXL on small inputs. (step 18-1)

## Constraints and special positions

- [`constraints-survey.md`](constraints-survey.md): The survey before stage 3: which constraint forms appear in the data, and how the work is split. (step 20-0)
- [`eadp-exyz.md`](eadp-exyz.md): EADP and EXYZ for general-position atoms: how the first atom sets the values, the names and the checks. (step 21)
- [`eadp-special.md`](eadp-special.md): EADP and EXYZ for atoms on special positions: the first atom gives every atom its U with the constraints of its own site, whatever the other sites allow; the sof 11 of an EXYZ atom is that of where it is written; coded isotropic U on a special position. (issue #11, D-167)
- [`exyz-without-eadp.md`](exyz-without-eadp.md): EXYZ groups without EADP: SHELXL's rule for which atoms are refined, and the error takanawa now gives. (step 29)
- [`fv-disorder.md`](fv-disorder.md): A difference in a disorder whose occupancies share free variables, with the cause of the su difference and open questions. (I-22)
- [`linear-constraints.md`](linear-constraints.md): Linear constraints for U values and fixed Uij tied to free variables: the one-term transformation and its checks.
- [`negative-part.md`](negative-part.md): Atoms with a negative PART near a special position: how SHELXL places them, and which forms are accepted. (step 22b)
- [`occupancy-chain.md`](occupancy-chain.md): An iotbx and smtbx bug that swaps the occupancies of atoms sharing a free variable, and the workaround.
- [`partly-fixed-coordinates.md`](partly-fixed-coordinates.md): Coordinates with some parts fixed (10 + p codes): the accepted forms and the rule for fixed values. (step 22c)
- [`special-positions.md`](special-positions.md): How atoms are moved onto special positions with a 0.2 Å rule, and the open question about SPEC del.
- [`special-restraints.md`](special-restraints.md): Restraints that involve special-position atoms: the site-symmetry cases that are accepted and the errors for the rest. (step 22a)
- [`special-sof.md`](special-sof.md): Fixed sof values written on special positions, and the multiplicity-based value that SHELXL uses. (D-36)

## Reflections, merging and statistics

- [`fo4sig-count.md`](fo4sig-count.md): Why the count of reflections with Fo > 4σ differs by one from SHELXL, from a tie on the 2σ boundary.
- [`hklf-matrix.md`](hklf-matrix.md): The transformation matrix of HKLF in SHELXL: which number is which, the counts of numbers it reads, singular and hand-changing matrices, the limit of an index that is not integral, what is done before and after the transformation, sm and m, HKLF 5, reflections with sin(theta) > 1 (with or without a matrix), indices out of range, and how takanawa follows it. (issue #11, D-167, D-174)
- [`i1-final-noise.md`](i1-final-noise.md): Last-digit differences in GooF and wR2, separated by same-model tests from the noise in SHELXL's final statistics. (I-1)
- [`i1-final-statistics.md`](i1-final-statistics.md): A limited check of the final-statistics differences, using SHELXL's listing-4 values and the final FVAR. (I-1)
- [`merging.md`](merging.md): How equivalent reflections are merged and sigma-floored like SHELXL, and the remaining differences.
- [`omit.md`](omit.md): OMIT h k l: how the written index is matched against the representative index, and the warning when nothing is omitted. (D-24)
- [`small-statistics.md`](small-statistics.md): Edge cases of R(int) and of the WGHT scale in L.S. 0, checked on small inputs. (I-1)

## Refinement, weights and convergence

- [`bloc.md`](bloc.md): BLOC: which parameters each cycle refines (the block of cycle c is (c-1) mod max|n| + 1; riding and rigid groups; the atom that owns a shared parameter), how SHELXL's su come from the cycles, the 0.75 of every shift with BLOC, where SHELXL adds derivatives to wrong parameters (an EADP follower, a riding H named without its parent), how in a polar space group SHELXL can hold the heavy atoms of a block where they started (its origin rule was not found), memory and `--gpu`, and the comparisons. (issue #11, D-161, D-162)
- [`cgls.md`](cgls.md): CGLS solved by conjugate gradients on the rows of the Jacobian, without the normal matrix, on the CPU and the card: what SHELXL's listing shows of its own method, how the rows are kept (8-bit integers, memory), the preconditioner and the stopping rule, the agreement with the full matrix and with SHELXL (twins and HKLF 5 included), perturbed starting models, the times with their breakdown and why they stop where they do. (D-171, issue #11)
- [`convergence-29.md`](convergence-29.md): Two real structures where takanawa alone fails to converge: the hypotheses tested and the diagnosis. (step 29)
- [`damp.md`](damp.md): DAMP: how SHELXL scales the diagonal of the normal matrix by (1 + damp/1000), its defaults, and the checks. (D-55, I-28, step 12d)
- [`i28-shift-scale.md`](i28-shift-scale.md): SHELXL's shift scale in each cycle: the first-cycle rule and the later limit, fitted to SHELXL output. (I-28, step 12b)
- [`ls0-and-sigma0.md`](ls0-and-sigma0.md): L.S. 0 osf handling, negative and zero sigma values, the .fcf scale, and the scale factor that the first build starts from (the osf of the input; a collapse to 0 with 1/sigma^2 weights). (D-30, D-32, I-25)
- [`lsx-nextra.md`](lsx-nextra.md): The third number of L.S. and CGLS (nextra), which adds parameters to GooF and similar statistics. (D-138; earlier D-91)
- [`npd.md`](npd.md): Non-positive-definite U values and the limits SHELXL applies in each cycle, with the rule and the warnings. (I-26)
- [`npd-exponent-cut.md`](npd-exponent-cut.md): Cutting the Debye-Waller exponent at 1 per reflection for strongly negative U, and its effect on the checks. (step 12a, D-44, D-54)
- [`origin-rows.md`](origin-rows.md): Origin-fixing rows for polar space groups, rebuilt so that the su values match SHELXL. (D-127, I-9, I-22, I-37, step R-4)
- [`shift-rule.md`](shift-rule.md): Remaining checks of SHELXL's shift rule, and the decision to keep the simple rule in the product. (D-10, D-55, step 12c-1)
- [`singular-normal-matrix.md`](singular-normal-matrix.md): Dropping the columns of the normal matrix that machine precision cannot resolve, for HFIX-type parameters. (D-50)
- [`stop-fin.md`](stop-fin.md): How a name.fin file stops a refinement, at which cycle SHELXL stops, and what it leaves in the files. (I-15)
- [`su-2333601.md`](su-2333601.md): The cause of su differences in a polar structure, traced to the strength of the origin-fixing rows. (I-37, step R-2)
- [`unused-fvar.md`](unused-fvar.md): Unused FVAR parameters: how SHELXL counts them in the parameter count and the mean shift/esd denominator. (step 18-1d, D-76)
- [`weighting.md`](weighting.md): The b term of the WGHT weight: which scale SHELXL uses, and why the smtbx form matches it.
- [`wght-suggestion.md`](wght-suggestion.md): How SHELXL suggests the next WGHT at the end of .res, and how closely takanawa's search matches it. (I-18, I-24)
- [`xnpd.md`](xnpd.md): What the XNPD instruction does to non-positive-definite U values, as observed on small inputs.

## Difference Fourier and Q peaks

- [`fourier.md`](fourier.md): The difference Fourier: the Highest peak and Deepest hole values, the coefficients, the grid and the peak rules. (D-39)
- [`map-extrema.md`](map-extrema.md): Separating the Highest and Deepest extremes from the Q-peak list: local extrema are interpolated before choosing.
- [`map-labels.md`](map-labels.md): The full residue-suffixed name of the nearest atom in the Highest and Deepest lines.
- [`qgrid-index-support.md`](qgrid-index-support.md): A test of whether the representative-reflection index range changes the automatic map grid; no product change. (D-42)
- [`qgrid-resume.md`](qgrid-resume.md): Checking candidate extensions of the automatic map grid, which were rejected as a general rule. (D-42)
- [`qpeaks.md`](qpeaks.md): Work log of the Q-peak list: peaks near atoms, layer axes, the differences still open at the time, and the speed of the nearest-image searches (a lower bound leaves out the images that cannot be nearest; the output is unchanged). (D-39, D-42, D-47)
- [`qpeaks-centric.md`](qpeaks-centric.md): Q-peak list differences for centrosymmetric inputs, and whether the map or the peak search causes them. (step 29)
- [`qpeaks-end-boundary.md`](qpeaks-end-boundary.md): Q-peak tests with the END line removed, and the Gaussian merge boundary of the peak list.
- [`qpeaks-merge.md`](qpeaks-merge.md): Merging the Q-peak work into main, with the tests and the differences recorded as known limits.
- [`qpeaks-near-atoms.md`](qpeaks-near-atoms.md): Q peaks near atoms: the cut-off rule for obtuse cells, and upper limits for differing automatic grids. (D-108, D-109, step 29)

## Twins, EXTI, SWAT, HKLF 5, ABIN

- [`exti.md`](exti.md): The EXTI extinction parameter: its weights, the accepted forms, and the checks on .lst and .fcf. (step 27a, D-100)
- [`hklf5-abin-twst.md`](hklf5-abin-twst.md): Survey of HKLF 5, ABIN and TWST: takanawa's current code, smtbx parts, and SHELXL's behaviour; the steps after it, among them ABIN with HKLF 5 and which operation of the .ins carries a line of name.fab to another index of its class. (D-129, step T-0, issue #9)
- [`inversion-twin.md`](inversion-twin.md): Inversion twins (TWIN and BASF): the accepted forms, the comparison method, and the open differences. (step 28a)
- [`sponge-combinations.md`](sponge-combinations.md): TWIN and BASF, ABIN without a centre of symmetry, and EXTI with the restraints, riding groups and free occupancies of crystal-sponge inputs. (sponge combinations A, B and C)
- [`stage4-survey.md`](stage4-survey.md): The survey at the start of stage 4 (EXTI, SWAT, TWIN and BASF): observations and proposed steps, not decisions. (step 26-0)
- [`swat.md`](swat.md): The SWAT solvent correction: its formula, the least-squares cycles, the weights and the accepted forms. (step 27b)
- [`twin.md`](twin.md): General HKLF 4 twins (a matrix that is not the inversion): what 0.4.0 accepts (any law that shelxl takes, 2 or more components, a negative n, centrosymmetric and centred groups, the instructions of the inversion twin, L.S. 0, ABIN), the rules found with shelxl (the form factors of the measured index, the extinguished components, the nearest integer, the representative, what shelxl stops for, ABIN's line at its own index), measurements whose first component is a systematic absence (written under the index of the first component that is present, the blocks of 623 lines of LIST 4, the last member's line for a Fourier class), the torsion search of CH3 and OH groups in a twin, the decimal ties that shelxl rounds either way, what is still stopped, and the first comparison set registered before the checks. (step 28b, issue #9)

## Output (.lst, .res, .fcf, standard output)

- [`absolute-structure.md`](absolute-structure.md): Flack and Parsons lines in .lst: the classical fit, the accepted forms, and, since 0.3.0, the selection, weights and su of Parsons' method and the conditions of shelxl's remarks. (D-107, D-145, issue #8)
- [`bond-listing.md`](bond-listing.md): The bond distance and angle table in .lst, with su rules, the connectivity table and the operator legend. (step L-3)
- [`fcf.md`](fcf.md): The .fcf file (LIST 4 and 6): its format, symmetry operators, phases, F(000) and comparison with SHELXL.
- [`listing.md`](listing.md): The standard-output and .lst lines that the GUI reads, and how their values are formed. (D-90)
- [`listing-atoms.md`](listing-atoms.md): The ATOM table, the parameter list and the correlation table in .lst, with the su rules. (step L-6c)
- [`listing-basics.md`](listing-basics.md): Basic .lst and standard-output lines: input echo, V line, cycle lines, memory and map lines. (step L-2)
- [`listing-diagnostics.md`](listing-diagnostics.md): Diagnostic .lst sections: Analysis of variance, Q-peak tables, the opening restraint summary and H generation. (step L-6e, D-122)
- [`listing-format.md`](listing-format.md): The .lst sections that hold values, and the blank lines, trailing spaces and MORE 0 handling. (step L-6a, D-117)
- [`listing-geometry.md`](listing-geometry.md): Geometry tables in .lst (CONF, RTAB, MPLA and HTAB) and the HTAB line in .res. (step L-6d, D-121)
- [`listing-reflections.md`](listing-reflections.md): Reflection sections of .lst: rejected reflections, reflections read, inconsistent equivalents and statistics. (step L-6b, D-118)
- [`listing-sections.md`](listing-sections.md): The first survey of SHELXL's .lst sections against takanawa's output. (step L-0)
- [`listing-sections-2.md`](listing-sections-2.md): A recount of the .lst sections and the plan for the remaining L-6 steps. (step L-6-0)
- [`output-review.md`](output-review.md): Review of all the output steps: fixes for MORE, restraint name order, su rules and tests. (step L-6r, D-124)
- [`res-layout.md`](res-layout.md): The layout of .res: the two TITL lines, blank lines, AFIX 0, and where WGHT and FVAR go. (D-27, D-33, I-20)
- [`restraint-table.md`](restraint-table.md): The Disagreeable restraints table and Summary: the layout survey, and when the table cannot be written safely. (step 19-2)
- [`restraint-tables-full.md`](restraint-tables-full.md): Writing the restraint tables in every cycle instead of omitting them, with warnings for uncertain rows. (step L-1, D-93)
- [`same-order.md`](same-order.md): The row and group order of SAME and SADI in the restraint table, checked on synthetic and saved inputs. (step 19-2)
- [`small-res.md`](small-res.md): Remaining .res details: the AFIX close line and the last digits of special-position U values. (I-20)
- [`warnings.md`](warnings.md): Warning lines in .lst and standard output: NPD, split atoms, EXTI and SWAT advice, and their conditions. (step L-4, D-106)

## Speed and executables

- [`after-cycles-speed.md`](after-cycles-speed.md): Where the CPU time of a run goes outside the product of the normal equations and the restraints (the tables of a cycle, the reading of the reflections, the difference map, the .fcf, the final su and tables), measured by section on six structures (three COD, three CCDC); ten changes that take 8 to 17 % off runs of 0.5 to 27 s and 30 % off what 2530724 spends outside the product, the restraints and LAPACK, with the same output (COD and CCDC compared with main at `-t1` and `-t6`, the HKLF reader of the kernel checked against iotbx on every short field); what was not done and what is left, largest first. (issue #10)
- [`blas3-design-matrix.md`](blas3-design-matrix.md): The first measurement of smtbx's design matrix, showing that block products can speed up the normal matrix. (D-44, I-28)
- [`blas3-product.md`](blas3-product.md): The BLAS-3 product path for the normal matrix: its implementation and its comparison with main. (step 11, D-54)
- [`ci-build.md`](ci-build.md): Building the Linux and Windows executables in GitHub Actions: the workflow, the inputs, and comparison with the Mac build; §13: leaving SQLite, ICU and (Windows) the unused parts of Intel MKL out of the folder, with the sizes and times before and after. (D-139, issue #9)
- [`ci-release.md`](ci-release.md): The 0.1.0 release by GitHub Actions: the Apple Silicon job, the draft release with the four archives, the LGPL source archives and checksums, what the three runs showed, the fixes after the review (drafts only, artifact mode builds three folders), and the review points left open. (D-139, D-140)
- [`rfree.md`](rfree.md): R_free (`L.S. n -m`, `-1`, and the positive nrf that delays ANIS): which reflections SHELXL leaves out, what it prints for them (R1(Free), Nfree, the `x` of the .fcf, the starred rows), what the free reflections count in (the su and the Flack x), the Sigma-A line (its formula, and shells that are SHELXL's only nearly), ABIN and the free reflections, two `L.S.` lines, too few reflections, and the forms that are still stopped. (issue #9)
- [`plan-0.4.0.md`](plan-0.4.0.md): What is left of 0.4.0, investigated and not implemented: ABIN with HKLF 5 (done, 2026-12-22: the results are in `hklf5-abin-twst.md`), R_free (done, 2026-12-22: `rfree.md`), a smaller Windows file (done for SQLite, ICU and the unused MKL parts, `ci-build.md` §13), ABIN with general twins (done, 2026-12-23: `twin.md`). (issue #9)
- [`olex2.md`](olex2.md): How Olex2 finds and starts its refinement programs (read in its source), the layout of the 1.5 distributions for Windows, macOS and Linux, and `takanawa --setup-olex2` / `--remove-olex2`, which add takanawa to an Olex2 on the three systems through `customScripts.py` and take it out again: what the script does, the strict reading of the marks, the writing that cannot lose the old file, UAC on Windows and `sudo` lines elsewhere, the unsigned `olex2.app`, the path of the one-file launcher, what is not verified and the steps for checking it on each system. (issue #9, D-148)
- [`one-file.md`](one-file.md): The executable as one file: a launcher that unpacks the PyInstaller folder once into the user's cache; why not PyInstaller's own one-file form, the start times, the tests. (D-144)
- [`fork-normal.md`](fork-normal.md): Splitting the normal-matrix blocks across forked processes: the rules, output checks and memory use. (D-128, step P-4a)
- [`native-kernel.md`](native-kernel.md): The prototype of one pass over the reflections in takanawa's own C++ kernel, in threads: at or below shelxl's waiting time on eight structures, sums that do not depend on `-t`, and the time that was not calculation (Boost.Python iteration, `system_profiler` at import). (D-142)
- [`fp32.md`](fp32.md): Which parts of the least squares (the rows of the C++ kernel, the product of the normal matrix, the Cholesky factor, the inverse; TF32, FP16 and BF16 too, simulated on the CPU) can be made in single precision on the CPU without leaving the criteria of §2: the differences from double and from shelxl on about 90 inputs, the condition number at which each part fails, the times; and the form that went into the product (rows and product in single precision, with the safeguards and the table of differences from double; issue #7).
- [`memory-use.md`](memory-use.md): Where the main memory of a run went (measured by stage and by array with a probe that reads the process's high-water mark), and how it was cut without changing what is calculated: the product of the normal equations in tiles that the threads share, a packed triangle for the sum, the factor and inverse of a cycle given back with the cycle. 6611 parameters with 6 threads: 3.8 to 1.6 GB, 24 threads 1.24 times that; at most about 1 GB + 20 p² bytes above 3072 parameters. The output is the same up to 3072 parameters and differs by the rounding of float above (as `-t1` differs from `-t6`). (issue #10, D-159)
- [`restraint-speed.md`](restraint-speed.md): The restraints' share of a cycle made faster without changing what is calculated: sparse rows, the rows of each kind made for all items at once, the products made by a C++ kernel and added in a fixed order, no derivatives in a build that is not made into the normal equations; 75 to 1.3 seconds on 2530724 (6611 parameters, many RIGU and SIMU), the matrix and right-hand side equal to 1e-12 of the largest value, the parameters and su the same but for the last printed digit (in single precision the Fc² of strong reflections by about 1e-7 of their value). (D-157, issue #10)
- [`profile-breakdown.md`](profile-breakdown.md): Where the time goes now (BLAS-3, smtbx objective passes, the per-reflection loop, evaluate, the final covariance) on four inputs at -t1/-t8, with Amdahl ceilings for a Rust loop and for the single-pass cycle. Also: the number of .py files does not matter (25 ms of the 0.5 s import). (issue #3; record only, the spike code is not in the repository)
<<<<<<< HEAD
- [`speed.md`](speed.md): The speed survey: where the time goes in large and small inputs, and three proposed fixes. (step P-0) The last section: how near the CPU's product of the normal equations is to the machine's peak, and the two changes outside it (the rows of the kernel, the number of blocks). (issue #10)
=======
- [`speed.md`](speed.md): The speed survey: where the time goes in large and small inputs, and three proposed fixes. (step P-0)  The last section, the start of a small structure (issue #10): where the 0.26 s of imports, the 0.13 s of the one file's start and the 50 ms of the process's end go, what was cut (the stack walk of libtbx, the collector, `os._exit`, setuptools and the compressed archive of the executable, an extension-module thread on macOS, four fixed times of a run), what was not (huge pages for malloc: 4 to 8 % on large --gpu runs, but the memory of one run grows by more than 5 %), and the threads at 344 and 515 parameters.
>>>>>>> main
- [`rust-kernel-v2.md`](rust-kernel-v2.md): A Rust F-and-derivatives kernel spike: the naive loop loses to smtbx linearise, op pairing and an f0 cache win about 10-20%, f32 mixing does not help, and rayon scales. (issue #3; record only, the spike code is not in the repository)
- [`gpu.md`](gpu.md): The product of the normal equations on an NVIDIA GPU (issue #10, D-156), first as a trial and then as `takanawa --gpu`: takanawa's own CUDA kernel (PTX in git, made by CUDA 12.0's nvcc for drivers of r525 and newer; the driver API through ctypes, no NVIDIA library), its speed and accuracy against cuBLAS and the CPU's `ssyrk`, the whole run of five structures with the GPU, the size from which the GPU pays and the rule that leaves a small structure to the CPU, when the card is opened (a small structure loses nothing), the lines of the .lst and the screen, how a GPU is chosen among several, waits with a limit, the failures tried on a real card, and the bits that do not depend on `-t`; then the rows of the normal equations made on the card too (issue #10, D-158; a second kernel, `rows.cu`): the way they are made, the trials of the arrangement and their times, the accuracy against the CPU's single-precision rows and the double ones, the times of the whole runs, the memory, the failures tried on a real card, and what is left for the next steps; then the review's fixes and the merge with the CPU's lower memory use (what goes to the card goes in the stream of the rows, with the Driver API's rule for copies out of pageable memory; the packed sum through 32 MiB of page-locked memory; the first line of the .lst after the card's first sum) with the times of the merged version; then the matrix of the final su made on the card too (issue #10, D-158): the forms of the product tried for it (chains of float additions of 4 to 256 rows, sums in a double or in a float pair by TwoSum, products as pairs; the card's double precision is 1/32 of its float), the error of the su against the largest A_ii (A^-1)_ii of the matrix and the line (1000) at which the CPU makes the matrix in double, why the same on the CPU alone gains nothing, D in bands of half the memory and the sizes of cards it allows, the choice of the card by the speed of the card and of the CPU, the times, the two fixes of the review (the .lst line after the first cycle that stayed in single precision; the stream that `Rows.close` waits for), and the fixes of the review of that (the guard of the matrix sees the diagonal before the scale factor was taken out, whose error the card's product keeps; an `L.S. 0` makes the matrix once, and only where an su is to be written from it; the elimination of the scale factor takes the card's own numbers and the object keeps double's). Then the solution of each cycle and F of the final structure on the card too (issue #10, D-158): the inverse of the normal matrix by a block Gauss-Jordan sweep in single precision (`solve.cu`; the first half of the memory of D, no more VRAM) with the shift corrected by the host's residual in double, the way the sweep was chosen and tuned (the float4 epilogue, the host's passes), its error against LAPACK's double and in the whole runs, the order from which it pays, why the final su's matrix stays on the CPU; F kept per index for the last three structures (the output of the CPU's run is the same byte for byte) and made on the card in double with the CPU's operations, so that it is the CPU's to the last bit; the times (2530724 48.5 -> 33.9 s, 2506278 7.7 -> 6.3 s) and the breakdown of what is left. Then using the time that the card leaves the CPU (issue #10, `-t6` used 1.1 cores of 6 in a `--gpu` run): where the 33 s of 2530724 went (the first touch of the pages of smtbx's two triangles of the normal matrix, 42 % of 3 million page faults; 11 s of the main thread sleeping for the card), the work that the thread that waits for the card does now (the tables and the listing of the cycle before, the C++ base of the next least-squares object, the rows of the restraints; what is written keeps the order of the cycles), the reference cycle of scitbx's iterations that kept the matrix of every cycle until the cyclic collector came by, the five wastes that went (a second `compile_sadi`, the copy of the inverse, a gigabyte dense Jacobian for the names of the parameters, ...), the sample rows of `check_rows` in threads, what was tried and not taken (glibc's malloc settings: 33.4 -> 30.0 s for 30 % more memory), and the times, the cores and the main memory before and after (2530724 33.1 -> 28.0 s, 2506278 6.15 -> 5.59 s, 2333601 2.96 -> 2.86 s; the output is the same as main's). Then the restraints, the elimination of the scale factor, the origin rows, the projection of D-50 and the damping done with the normal matrix kept on the card, the default of `--gpu` (`matrix.cu`): what is done where, the ways back to the host's matrix, the output (bit for bit main's `--gpu` on x86_64), the times and the VRAM.

## Comparisons and tests

- [`cod-comparison.md`](cod-comparison.md): The first comparison with SHELXL on published structures: su rules, polar origin fixing, N–H distances and other findings.
- [`compare-rounding.md`](compare-rounding.md): Rounding in the comparison: values are compared on printed digits, with a tolerance of half a unit.
- [`differential-stage2.md`](differential-stage2.md): A differential test of the stage 2 restraints against SHELXL on random synthetic inputs, with its results. (step 19-4)
- [`differential-stage34.md`](differential-stage34.md): A differential test of the stage 3 and 4 features on synthetic inputs, registered before the SHELXL runs. (step 29, D-113)
- [`differential-stage34-fixes.md`](differential-stage34-fixes.md): Three fixes found by the stage 3 and 4 differential test, which the owner decided to make. (step 29, D-114)
- [`differential-stage34b.md`](differential-stage34b.md): A second differential test with 14 more synthetic inputs for the stage 3 and 4 features. (step 29, D-115)
- [`regression-results.md`](regression-results.md): Results of the regression tests on the reference structures, before and after refinement.
- [`shelxl-memory.md`](shelxl-memory.md): Memory use of the virtual machine that runs SHELXL, and what the default size means for real runs.
- [`shelxl-x86.md`](shelxl-x86.md): The 59 tests that failed on a Linux x86_64 machine and passed on the Mac, sorted by cause (the exit code of a crash, made-up data that differed at the edge of the resolution, the ties at 2 sigma, and the places where the x86_64 and arm64 SHELXL differ on the same input), and the comparison tools that now raise where SHELXL stopped. (2026-12-23)
- [`silent-input-audit.md`](silent-input-audit.md): The first audit of inputs that takanawa accepts but that give different results from SHELXL. (D-13)
- [`silent-input-audit-2.md`](silent-input-audit-2.md): The second audit of restraint input paths that differ silently from SHELXL. (step 19-3a)
- [`silent-input-audit-3.md`](silent-input-audit-3.md): The third audit of stage 3 and 4 input paths that differ silently from SHELXL. (step 29)
- [`slow-tests-29s.md`](slow-tests-29s.md): Nine slow test failures on main, their causes, and the fixes to the tests. (step 29s)

## Other

- [`dispersion.md`](dispersion.md): The f' and f'' values: the order of sources (DISP, the caller, International Tables for Cu, Mo and Ag, the Sasaki table), the comparison with SHELXL before and after the table, and the wavelength warning.
- [`iotbx-shelx.md`](iotbx-shelx.md): Problems found in iotbx.shelx that bear on whether takanawa builds its own model layer.
- [`owner-reports.md`](owner-reports.md): Inputs of a crystalline-sponge refinement that takanawa stopped on (issue #6): SAME, FLAT and CHIV with a residue number, a class or `*`; residues together with PART; AFIX 66 and the other fitted rings; ranges `A > B` over PARTs, the sof and U on an AFIX line, AFIX 6 and 9 with EADP and HFIX, COD 2023025 as it is. What now runs, what was compared with shelxl, what is still refused.
