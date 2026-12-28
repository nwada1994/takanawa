# Test structures from the Crystallography Open Database

Eighteen SHELXL CIFs from the COD (https://www.crystallography.net/cod/,
data dedicated to the public domain under CC0), downloaded on 2026-10-12 as
`https://www.crystallography.net/cod/<id>.cif`.  Each embeds the final
`.res` and the `.hkl` (`_shelx_res_file`, `_shelx_hkl_file`).

Chosen from the 2021-2024 volumes of Acta Cryst. E and IUCrData: no
restraints, nothing takanawa refuses (spec §5), and between them a spread of
space groups (centrosymmetric, chiral, polar, special positions), elements
(light to Au), radiation (Mo, Cu, Ag) and riding hydrogens.  How they compare
with shelxl: `docs/findings/cod-comparison.md`; the regression test is
`tests/shelxl/test_cod.py`.

| COD | space group | formula | radiation | source | DOI | notes |
|---|---|---|---|---|---|---|
| 1569783 | Fm-3m | Ag F | Ag Kα 0.56087 | IUCrData 2023 | 10.1107/S2414314623000184 | all atoms on special positions |
| 1571068 | Pca2₁ | C14 H12 O4 | Mo Kα | IUCrData 2024 | 10.1107/S2414314624001639 | AFIX 23 33 43 137 163, OMIT -4, OMIT h k l |
| 1573263 | P2₁/c | C5 H2 Cl3 N O | Ag Kα 0.56086 | IUCrData 2024 | 10.1107/S241431462401126X | AFIX 43 |
| 2022811 | C2/m | C8 H19 Cl2 I N2 O2 | Mo Kα | Acta E 2023 | 10.1107/S2056989023005509 | atoms on the mirror, AFIX 137 |
| 2022948 | P4nc | C25 H16 Cl Fe N9 S | Cu Kα | Acta E 2023 | 10.1107/S205698902300988X | Fe, Cl on the 4-fold axis |
| 2023085 | Pbca | C6 H13 Au Cl3 N | Mo Kα | Acta E 2024 | 10.1107/S2056989024002822 | Au, AFIX 13 23 137 |
| 2023249 | P-1 | C23 H24 N2 O2 S | Mo Kα | Acta E 2024 | 10.1107/S2056989024008508 | PART with a free variable, no restraints |
| 2243787 | Cc | C26 H24 Br N3 S | Mo Kα | Acta E 2021 | 10.1107/S2056989021002863 | two polar directions, AFIX 3 |
| 2243923 | R-3 (hexagonal axes) | C18 H42 Cd2 Cl7 Fe N6 O6 | Cu Kα 1.54178 | Acta E 2021 | 10.1107/S2056989021009580 | Fe, Cl on the 3-fold axis |
| 2243994 | Pna2₁ | C20 H26 Cu N2 O6 | Mo Kα | Acta E 2021 | 10.1107/S205698902101166X | Cu, AFIX 13 on N bonded to Cu, free O-H |
| 2244034 | P1 | C24 H27 Cl F N3 O8 | Cu Kα | Acta E 2022 | 10.1107/S2056989022001177 | three polar directions, AFIX 23 on N |
| 2244157 | Pnnm | B12 H10 O26 Rb6 | Mo Kα | Acta E 2022 | 10.1107/S2056989022008611 | inorganic, atoms on mirrors |
| 2244206 | P2₁2₁2₁ | C12 H19 N3 O8 S | Mo Kα | Acta E 2022 | 10.1107/S2056989022008799 | chiral |
| 1566848 | P2₁/c | C15 H11 N O3 S | Mo Kα | IUCrData 2022 | 10.1107/S2414314622004011 | added for the WGHT suggestion (not used to work it out) |
| 1567881 | P2₁/c | C6 H8 Cl N O | Mo Kα | IUCrData 2022 | 10.1107/S2414314622010239 | added for the WGHT suggestion |
| 1570560 | Pm-3m | Al Fe0.95 | Mo Kα | IUCrData 2023 | 10.1107/S2414314623010659 | added for the WGHT suggestion: 17 reflections |
| 1570811 | Fd-3m (origin 2) | C Ni2 Ti4 | Mo Kα | IUCrData 2024 | 10.1107/S2414314624000439 | added for the WGHT suggestion: 105 reflections, b = 31 |
| 2023204 | Pbcn | C9 H9 F2 N O2 | Mo Kα | Acta E 2024 | 10.1107/S2056989024006819 | added for the WGHT suggestion: a = 0 |

The last five were added on 2026-10-12 from the review of the WGHT
suggestion (stage 1, 1-4): they were not used to work out shelxl's search,
so they check it.

## More structures: `extra/`

Sixteen more SHELXL CIFs from the COD (https://www.crystallography.net/cod/, data dedicated to the
public domain under CC0), downloaded on 2026-10-18 as `https://www.crystallography.net/cod/<id>.cif`.
Each embeds the final `.res` and the `.hkl` (`_shelx_res_file`, `_shelx_hkl_file`).

They are the second set for the difference map and the Q peak list (`docs/findings/qpeaks.md`,
`tests/shelxl/test_qpeaks_compare.py`): nothing in takanawa was fitted to them, so they check what
was fitted to the first eighteen in `../`.  Chosen from the 2023-2024 volumes of Acta Cryst. E and
IUCrData, from the structures of 2600 A^3 or less that take takanawa's checks (no restraints, nothing it
refuses, spec §5), two or three of each space group that the volumes have most of.  They are not part
of the other COD tests (`tests/shelxl/test_cod.py` and the like read `../*.cif` only).

| COD | space group | formula | radiation | source | DOI |
|---|---|---|---|---|---|
| 2023294 | P -1 | C20 H31 N3 Ni O6 | Cu Kα | Acta E 2024 | 10.1107/S2056989024008958 |
| 1569852 | P -1 | C23 H27 N3 Ni O7 | Mo Kα | IUCrData 2023 | 10.1107/S2414314623007587 |
| 1569379 | P 1 21/c 1 | C42 H42 N4 O2 | Cu Kα | IUCrData 2023 | 10.1107/S2414314623005138 |
| 1569231 | P 1 21/n 1 | C6 H11 Cl N2 O5 | Mo Kα | IUCrData 2023 | 10.1107/S2414314623004595 |
| 2022820 | C 1 2/c 1 | C4 K6 O12 Zn | Mo Kα | Acta E 2023 | 10.1107/S2056989023006072 |
| 2022833 | I 1 2/a 1 | C16 H35 Br N2 O4 | Cu Kα | Acta E 2023 | 10.1107/S2056989023006850 |
| 2022851 | P 21 21 21 | C14 H25 N5 O6 S2 | Mo Kα | Acta E 2023 | 10.1107/S2056989023007405 |
| 1569406 | P 21 21 21 | C14 H22 N2 O5 S | Cu Kα | IUCrData 2023 | 10.1107/S2414314623005515 |
| 2023082 | P 1 21 1 | C22 H23 Cu N5 O3 | Cu Kα | Acta E 2024 | 10.1107/S2056989024002986 |
| 2023087 | P b c a | C6 H13 Au Br3 N | Mo Kα | Acta E 2024 | 10.1107/S2056989024002822 |
| 1570100 | P b c a | C16 H14 | Cu Kα | IUCrData 2023 | 10.1107/S2414314623008568 |
| 2023081 | P c a 21 | C5 H12 N2 O2 | Mo Kα | Acta E 2024 | 10.1107/S2056989024002871 |
| 2022795 | P n m a | C7 H19 Co N O9 S | Mo Kα | Acta E 2023 | 10.1107/S2056989023005261 |
| 2023244 | P 4 b m | C7 H16 N2 O6 | Mo Kα | Acta E 2024 | 10.1107/S2056989024008235 |
| 2022831 | P 1 n 1 | C16 H12 Cl N3 | Cu Kα | Acta E 2023 | 10.1107/S2056989023006412 |
| 1569883 | P 1 21/m 1 | C7 H14 Br N3 | Mo Kα | IUCrData 2023 | 10.1107/S2414314623007848 |
| 1572657 | P 1 21/c 1 | C21 H27 B F2 N2 O4 | Mo Kα | IUCrData 2024 | 10.1107/S2414314624008848 |

1572657 is the seventeenth, added on 2026-10-25 outside the selection above, for the Fo > 4σ count
(`docs/findings/fo4sig-count.md`).  It is not held out from that work.

## For the verification of stage 3: `stage3/`

CC0 data from the COD.  Each CIF contains `_shelx_res_file` and `_shelx_hkl_file`.
Not used for fitting in stage 3, but used for the verification after the fitting.  The retrieval dates are all 2026-11-03.

| COD | space group | constraint | DOI |
|---|---|---|---|
| 2023004 | P 1 21/c 1 | EADP | 10.1107/S2056989023011040 |
| 2023025 | C 1 2/c 1 | AFIX 66 | 10.1107/S2056989024001233 |
| 2020000 | P 1 21/c 1 | EADP | 10.1107/S2053229615011961 |
| 2022953 | I 4/m m m | special positions (Ni, Cu Kα) | 10.1107/S2056989023010101 |
| 2022954 | P m n a | special positions (Ni, Cu Kα) | 10.1107/S2056989023010101 |

2022953 and 2022954 were added to git on 2026-11-24 with the files below; their retrieval date was not recorded.

## For stage 4: `stage4/`

CC0 data from the COD (https://www.crystallography.net/cod/).  Each CIF contains `_shelx_res_file` and `_shelx_hkl_file`.
Used by the stage 4 steps (EXTI, SWAT, inversion and general twins; spec D-100, D-103 to D-105, D-107) and by
`tests/shelxl/test_qpeaks_other_grid.py`.  Added to git on 2026-11-24; the retrieval dates were not recorded.

| COD | space group | formula | radiation | source | DOI |
|---|---|---|---|---|---|
| 2020001 | P -1 | C21 H16 Br F O3 | Mo Kα | Acta C 2015 | 10.1107/S2053229615011961 |
| 2020017 | C 1 c 1 | C56 H45 F18 Ir N13 P3 | Mo Kα | Acta E 2015 | 10.1107/S2056989015012463 |
| 2023013 | P -1 | C12 H26 Au2 Cl2 N2 | Mo Kα | Acta E 2024 | 10.1107/S2056989023010940 |
| 2023023 | P 1 21/n 1 | C10 H6 N2 O4 | Mo Kα | Acta E 2024 | 10.1107/S2056989024000926 |
| 2023100 | P -1 | C10 H23 Au Cl5 P Se | Mo Kα | Acta E 2024 | 10.1107/S2056989024002780 |
| 2023102 | P -1 | C9 H21 Au Br5 P S | Mo Kα | Acta E 2024 | 10.1107/S2056989024002780 |
| 2023137 | P n a 21 | C16 H18 N2 | Cu Kα | Acta E 2024 | 10.1107/S2056989024004468 |
| 2023184 | P 1 21 1 | C7 H6 Cl N3 O4 S2 | Cu Kα | Acta E 2024 | 10.1107/S2056989024006078 |
| 2023218 | P 1 21/c 1 | C7 H9 Au Br3 N | Mo Kα | Acta E 2024 | 10.1107/S2056989024007266 |
| 2023221 | C 1 2/c 1 | C7 H9 Au Cl3 N | Mo Kα | Acta E 2024 | 10.1107/S2056989024007266 |
| 2237875 | C 1 c 1 | C8 H9 N O2 | Mo Kα | Acta E 2013 | 10.1107/S1600536813009781 |
| 2241992 | P 1 21 1 | C18 H26 O4 | Cu Kα | Acta E 2017 | 10.1107/S2056989016019927 |
| 2242514 | P 21 21 21 | C35 H35 N3 O5 | Cu Kα | Acta E 2018 | 10.1107/S205698901800765X |
| 2244173 | P c a 21 | C14 H18 N2 O4 | Mo Kα | Acta E 2022 | 10.1107/S2056989022009057 |

(Formula, radiation and DOI are copied from each CIF.  2020001 gives the DOI of 2020000.)

## The hold-out of D-109: `holdout29/`

CC0 data from the COD.  Each CIF contains `_shelx_res_file` and `_shelx_hkl_file`.  Taken from `https://www.crystallography.net/cod/<id>.cif` on 2026-11-15.
As inputs not used for the fitting of the rule that removes the Q peaks near atoms (D-109, d² < 0.3 Å² when the largest angle of the cell is 110° or more), following the selection of `docs/findings/qpeaks-near-atoms.md` 2.16
(COD numbers in order from 2023295, the largest angle 111° or more, the volume 2600 Å³ or less, 30 atoms or more in the .res, up to 2 inputs per space group, up to 2 inputs for those with the largest angle exactly 120° (the hexagonal axis groups),
ones that takanawa accepts.  The results of the difference Fourier are not used), 6 inputs taken in the order of the numbers (taken after looking at the 306 numbers from 2023295 to 2023600).  The comparison is 2.18, the tests are `tests/shelxl/test_qpeaks_compare.py`
(or `test_qpeaks_other_grid.py`).

| COD | space group | largest angle | formula | radiation | journal | DOI |
|---|---|---|---|---|---|---|
| 2023450 | C 1 2 1 | 123.787° (β) | C14 H17 N3 O5 Zn | Mo Kα | Acta E 2025 | 10.1107/S2056989025002385 |
| 2023464 | P 1 21 1 | 116.797° (β) | C10 H24 Cl5 Fe N2 | Mo Kα | Acta E 2025 | 10.1107/S2056989025003019 |
| 2023475 | P 1 21/c 1 | 113.218° (β) | C26 H42 O3 | Mo Kα | Acta E 2025 | 10.1107/S2056989025003299 |
| 2023477 | P -1 | 114.406° (β) | C18 H14 N2 O2 | Cu Kα | Acta E 2025 | 10.1107/S2056989025003391 |
| 2023575 | P 1 21/c 1 | 112.436° (β) | C14 H8 Co N6 S2 | Mo Kα | Acta E 2026 | 10.1107/S2056989026009825 |
| 2023600 | P 1 n 1 | 115.731° (β) | C24 H23 N O6 | synchrotron 0.7517 Å | Acta E 2026 | 10.1107/S2056989026010674 |

## The HKLF 5 inputs: `hklf5/` (step T-1a, issue #10, spec D-130 and D-131)

CC0 data from the COD.  Each CIF contains `_shelx_res_file` and `_shelx_hkl_file` (the .hkl of HKLF 5).  Taken: 2023092, 2023413, 2022754, which step T-0 took on 2026-12-02 from the COD mirror `https://qiserver.ugr.es/cod/<id>.cif`
(because `www.crystallography.net` was not reachable that day), and the 6 that the earlier searching (the EXTI searching and the others) had taken
(the same COD CIFs).  Used for the comparison of the HKLF 5 reading, the .lst and the statistics at L.S. 0 and L.S. 15 (`tests/shelxl/test_hklf5.py`, `-m slow`).  The instruction column: the instructions in the .res that concern HKLF 5.

| COD | space group | formula | domains, BASF | measurement lines | instructions | use |
|---|---|---|---|---|---|---|
| 2023298 | P 1 21/c 1 | C2 H7 I2 N | 2 domains, 1 BASF | 2745 | OMIT h k l, AFIX | for fitting |
| 2023216 | P 1 21/n 1 | C6 H7 Au Br3 N | 2 domains, 1 BASF | 4116 | SHEL, OMIT h k l, AFIX | for fitting |
| 2023092 | C 1 2/m 1 | As2 H7 N Ni3 O10 | **3 domains, 2 BASF** | 3236 | MERG, OMIT h k l, DFIX (2 lines of the lower-case `dfix`) | for fitting |
| 2023413 | P 1 21/c 1 | C14 H18 Br2 Cu N2 | **4 domains, 3 BASF** | 3820 | OMIT h k l, AFIX | for fitting |
| 2023253 | P -1 | C36 H48 Cl4 In2 N2 O6 | 2 domains, 1 BASF, **component −1 and observation 2** (63949 lines) | 63949 | MERG 0, OMIT -3 55, AFIX | for fitting (also the speed) |
| 2023283 | P 1 21/n 1 | C8 H20 N6 Ni O6 | 2 domains, 1 BASF | 15440 | SHEL 15 0.8, OMIT h k l 3 lines, AFIX | for fitting (since there is a suspicion that it was used to work out the rule of the count of `Systematically absent reflections rejected`, D-131 moved it from the held-out) |
| 2023215 | P 1 21/c 1 | C6 H7 Au Cl3 N | 2 domains, 1 BASF | 4276 | SHEL, OMIT h k l 7 lines, AFIX | **held out** |
| 2023222 | P -1 | C13 H16 Au2 Br6 N2 | 2 domains, 1 BASF | 9114 | SHEL 999 0.75, OMIT h k l, AFIX | **held out** |
| 2022754 | P -1 | C17 H11 N O2 S | 2 domains, 1 BASF | 4411 | OMIT h k l 2 lines, AFIX 43, AFIX 137 (Cu Kα) | **held out** (the 3rd one of D-131.  The space group is P-1 so there are no systematic absences, and it does not serve as a check of the rule of the absences) |
| 2022786 | P 1 21/c 1 | C8 H6 Br2 Cd N2 O | 2 domains, 1 BASF | 6257 | DFIX 1 line, OMIT h k l 2 lines, AFIX 43, HTAB | **held out** (the worker of the fix confirmed that it agrees at L.S. 0 as an input with the groups of absences in the middle, and the second part added it at L.S. 15.  388 lines of the absent observations are `rejected`) |
| 2023091 | P -1 | C12 H15 N3 O2 S | 2 domains, 1 BASF | 9189 | DFIX 3 lines, ISOR, SIMU, PART 3 lines, OMIT h k l 23 lines, MERG, AFIX 23 43 137 | restraint and PART (compared at L.S. 15) |
| 2023094 | P -1 | C23 H21 Br N4 O | 2 domains, 1 BASF | 8664 | SADI, OMIT h k l 6 lines, AFIX 13 23 43 137, EQIV (the HTAB one) (Cu Kα) | restraint (compared at L.S. 15) |
| 2023391 | P b n m | Eu3 O Si | 2 domains, 1 BASF, **EXTI** | 3694 | EXTI, no AFIX (30 parameters) | EXTI, for fitting (T-1c) |
| 2023478 | P 1 21/c 1 | C14 H18 Co N4 O2 S2 | 2 domains, 1 BASF, **EXTI** | 2284 | EXTI, OMIT h k l 2 lines, AFIX 43 137, `fmap 2 53` | EXTI, for fitting (T-1c) |
| 2022623 | P 1 21/c 1 | C8 H7 N7 O7 | 2 domains, 1 BASF, **EXTI** | 4182 | EXTI, DFIX 3 lines, AFIX 43, `FREE O2 H7` (Cu Kα.  In the comparison the FREE line is left out) | EXTI, for fitting (T-1c) |
| 2022817 | C 1 2/c 1 | C27 H37 N O4 | 2 domains, 1 BASF, **EXTI** | 5665 | EXTI, MERG 0, AFIX 13 23 43, FMAP 2, PLAN 20 | EXTI, for fitting (T-1c) |
| 2022814 | P 1 21 1 | C14 H17 N O2 | 2 domains, 1 BASF, **EXTI**, non-centrosymmetric (11357 lines, 315 parameters) | 11357 | EXTI, OMIT h k l 2 lines, AFIX 13 43 137, `fmap 2 53` (each line of the .hkl has the direction cosines after the batch.  In the comparison it cuts at 32 digits up to the batch) | EXTI, **held out** (T-1c) |

The journals are all Acta Cryst. E (2022786 is 10.1107/S2056989023004802, 2023091 is 10.1107/S2056989024003177, 2023094 is 10.1107/S2056989024003086.  2023215, 2023216, 2023222 are the same paper, DOI 10.1107/S2056989024007266.  2023298 is 10.1107/S205698902401034X, 2023092 is 10.1107/S2056989024003487,
2023413 is 10.1107/S2056989025001343, 2023253 is 10.1107/S205698902400882X, 2023283 is 10.1107/S2056989024009496, 2022754 is 10.1107/S205698902300347X).  The radiation is Mo Kα (2022754 and 2023094 are Cu Kα).

The ones for fitting are 2023298, 2023216, 2023092, 2023413, 2023253 (the 5 that the first part used to work out the rule) and 2023283 (as above, moved in D-131).  The held-out are 2023215, 2023222, 2022754, 2022786
(spec D-131 (3).  2023215, 2023222 are named by D-131, 2022754 was added by the worker of the fix of step T-1a in place of 2023283, and 2022786: the second part added what the worker of the fix had confirmed at L.S. 0).
In the second part (L.S. 15), synthetic data was used to work out the column of the su of BASF and the range of the instructions that are accepted, and the held-out COD inputs (2023215, 2023222, 2022754, 2022786) were compared without being fitted to that rule.
For restraint and PART, 2023091 (DFIX, ISOR, SIMU, PART) and 2023094 (SADI) agreed at L.S. 15.  **2023362** (SADI, SIMU, PART 12 lines) is stopped by takanawa with `BAD AFIX 13 CONNECTIVITY OR PART NUMBERS`, and **2023490** (DFIX, PART, BIND, FREE) is
stopped with `CONN/BIND/FREE with riding or idealised AFIX/HFIX groups …` (both are existing stops that have nothing to do with HKLF 5.  The CIFs are not put in).  The 5 with EXTI, 2022623, 2022814, 2022817, 2023391, 2023478, are step T-1c (the 5 with EXTI.  2023391, 2023478, 2022623, 2022817 are the ones for fitting that were used to work out the rule, 2022814 is the held-out that was compared without changing the rule.  The retrieval is from the same mirror as above, 2026-12-02.  2022623 is Acta C, 2023391 is Acta B, and 2023478 is Acta E 2025).  The first part had intended to make the held-out 2023215, 2023489, 2023334, but
2023489 and 2023334 are stopped by takanawa for the riding H groups with `BIND`/`CONN` (an existing stop of `policy` that has nothing to do with HKLF 5), so they were replaced with 2023222 and 2023283 (the 2 CIFs are not put in).

## The ABIN inputs: `abin/` (step T-3, issue #14, spec D-130)

CC0 data from the COD.  Each CIF contains `_shelx_res_file`, `_shelx_hkl_file` (HKLF 4) and `_shelx_fab_file` (the name.fab that the SQUEEZE of PLATON wrote.  After the `0 0 0` line there are the lines of the SQUEEZE report).
Taken: what step T-0 took on 2026-12-02 from the COD mirror `https://qiserver.ugr.es/cod/<id>.cif` (`www.crystallography.net` was not reachable that day).
Used for the comparison of `ABIN` (with no number) (`tests/shelxl/test_abin.py`, `-m slow`).  The `L.S. n 0 m` of the .res (m, the number of the parameters added to the GooF)
is kept as it is since issue #16 (spec D-138); step T-3 had rewritten it to `L.S. n`.

| COD | space group | formula | measurement lines (the lines of the .fab) | instructions | use |
|---|---|---|---|---|---|
| 2023248 | P -1 | C18 H15 Br3 N4 | 17642 (6643) | SHEL 999 0.84, OMIT h k l 2 lines, AFIX 23 43, BOND, FMAP, PLAN | for fitting |
| 2023273 | P -1 | C48 H54 Cl2 Ir2 O6 P2 (Cu Kα) | 20510 | AFIX 3 23 43 137, BOND $H, MORE -1 | for fitting |
| 2023116 | R -3 :H | C32 H28 Br2 N6 O4 | 51761 (7804) | SIMU 2 lines, OMIT h k l 4 lines, AFIX 23 43 147, HTAB, BOND $H, MORE -1, LATT 3 | for fitting (the B of the .fab is not 0) |
| 2023029 | P 1 21/c 1 | C32 H28 Na O12 Sm | 41975 | OMIT h k l, AFIX 43 137, BOND $H, MORE -1 | **held out** (for checking) |
| 2023343 | I 1 2/a 1 | C66 H86 N8 Ni2 O16 S2 | 21998 (8085) | PART, SHEL 999 0.8, OMIT h k l 8 lines, AFIX 3 13 23 43 147, EQIV, many HTAB, LATT 2 | **held out** (for checking.  The B of the .fab is not 0) |

The journals are all Acta Cryst. E (2023248 is 10.1107/S2056989024008685, 2023273 is 10.1107/S2056989024008922, 2023116 is 10.1107/S2056989024003785, 2023029 is 10.1107/S2056989024001051,
2023343 is 10.1107/S2056989024012337).  The .res has ACTA, and 2023248, 2023273, 2023029 have `L.S. n 0 m` (m = 26, 111, 13).

## Twin laws that are not the inversion: `twin/` (0.4.0, issue #9, `docs/findings/twin.md`)

CC0 data from the COD.  Each CIF contains `_shelx_res_file` and `_shelx_hkl_file`.  Taken from `https://www.crystallography.net/cod/<id>.cif`
on 2026-12-22 (2108362, 2022987, 2020921 and 2312546; the other COD twins that were compared are not kept in git because of their
size: 2020639 5 MB, 2108645 11.6 MB; 2108365 and 2108367 stop in takanawa at an instruction that has nothing to do with the twin).
They were found by the text search of the COD for twinned structures of the IUCr journals (2017-2024) with a `TWIN` that is not the
inversion; none was used to find the rules of the general twins (they were compared after the rules were fixed), except 2108645
(B 1 21 1, `TWIN 0 0 1 0 1 0 -1 0 -1 3`, EXTI): its data have 22000 measurements whose own index the B centring extinguishes, and it was
used to find how shelxl keeps them (the first component of such a measurement has no structure factor and the measurement is written under the
index of the first component that is present) and the rules that follow (the Fourier classes, R1 after merging, the blocks of the `.fcf`).
`tests/shelxl/test_general_twin.py` reads it from the folder that `TAKANAWA_COD_DIR` names, and skips it without.

| COD | space group | TWIN | what it has |
|---|---|---|---|
| 2108362 | P 1 21/c 1 | `-1 0 0 0 1 0 0 0 1` | H atoms, BASF; Acta B 2019, 10.1107/S2052520618017341 |
| 2022987 | P 1 21/c 1 | `1 0 0 0 -1 0 0 0 -1` | H atoms, BASF, Cl; Acta E 2024, 10.1107/S2056989023010812 |
| 2020921 | P 1 21/c 1 | `1 0 1 0 -1 0 0 0 -1` | 50 restraints, a disordered chain with a free variable of occupancy; Acta C 2017, 10.1107/S2053229617013481 |
| 2312546 | P -1 | `-1 0 0 -1 1 0 0 0 -1 2` | H atoms, BASF, 76000 lines; Acta C 2024, 10.1107/S2053229624006211 |

## A matrix on HKLF: `hklf/` (issue #11, spec D-167, `docs/findings/hklf-matrix.md`)

CC0 data from the COD, downloaded on 2026-12-27.  The CIF contains `_shelx_res_file` and `_shelx_hkl_file`.

| COD | space group | HKLF matrix | what it has |
|---|---|---|---|
| 4034172 | P 1 21 1 | `0 0 0.5 0 -1 0 1 0 0` | half of the rows of the file are not integral after the matrix; TWIN with no matrix, BASF, restraints; J. Org. Chem. 2019, 10.1021/acs.joc.9b00774 |
