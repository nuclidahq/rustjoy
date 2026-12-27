# Validation results

The detailed results of the byte-for-byte comparison with NJOY2016, one
section for each module, and the list of the Fortran sources that were
ported. See the [README](../README.md#a-drop-in-replacement-for-njoy) for the
summary and [How equivalence is checked](../README.md#how-equivalence-is-checked)
for the method.

## Results: THERMR

| Check | Cases | Identical |
| --- | --- | --- |
| Every THERMR run in the NJOY2016 test suite, binary and ASCII forms | 30 | **30** |
| Variants: S(α,β) data from 5 thermal files (H in H2O, Al, D in LiD, H and Zr in ZrH), each in E-μ-E' and E-E'-μ form and with the full listing; free gas at several temperatures, bin counts and print levels; a temperature above 3000 K; built-in coherent elastic (graphite, Be, BeO) and incoherent elastic (icoh 11, 12, 13); 4 error exits | 33 | **33** |

Fortran line coverage of the 63 cases: `thermr.f90` 1,912 of 2,076
executable lines run (**92.1%**). What is not run: most error exits, the
continuation records of long thermal-file records, the second effective
temperature of mixed-moderator data (`gatef2`), and some limit branches of
`calcem` and `sig`.

THERMR also needed `acos` from libm, added to `src/rustjoy/fmath.rs`.

## Results: UNRESR

| Check | Cases | Identical |
| --- | --- | --- |
| Every UNRESR run in the NJOY2016 test suite, binary and ASCII forms | 10 | **10** |
| Variants: 15 materials (Pu-240, Fe-58, U-235, Zr-90, Mn-55, Ag-109, Sr-88, Am-242, Co-58, Ni-63, Kr-83, Ar-37, JENDL-3.3 U-238, and Al-27 and H-1 with no unresolved range), each with one temperature and two sigma-zero values, and with three temperatures, seven sigma-zero values and the full listing | 30 | **30** |

Fortran line coverage of the 40 cases: `unresr.f90` 985 of 1,044
executable lines run (**94.3%**). What is not run: error exits, the
continuation records of long lists, an energy-dependent scattering radius
inside the unresolved range (`nro=1`), and some branches of the `uw`
complex probability function.

## Results: GASPR

| Check | Cases | Identical |
| --- | --- | --- |
| Every GASPR run in the NJOY2016 test suite, binary and ASCII forms | 9 | **9** |
| Variants: every neutron ENDF file of the test resources and 6 more evaluations (JENDL-3.3, ENDF/B-IV and ENDF/B-V tapes), 28 of them with MF6/MT5 yields; for 6 materials also three temperatures, blocked-binary tapes, and a second GASPR on a tape that has gas data; 1 error exit | 60 | **60** |
| Variants on made ENDF tapes: every reaction that GASPR knows (MT5 to 200) and the levels with a flag LR, for light and heavy targets and incident neutrons, protons and alphas; ENDF-4 to ENDF-6 formats; File 6 yields for MT5 with each law | 40 | **40** |

Fortran line coverage of the 109 cases: `gaspr.f90` 938 of 955 executable
lines run (**98.2%**). What is not run can not run in NJOY2016: the gas
production listing (`iprint` is fixed at 0) and the residual nuclides of
MT152, 153, 160 and 161, which an earlier test already takes.

## Results: LEAPR

| Check | Cases | Identical |
| --- | --- | --- |
| Every LEAPR run in the NJOY2016 test suite (tests 09, 22, 23, 33 twice, 80), and the ASCII form of test 09 | 7 | **7** |
| Variants: H in H2O with free gas, diffusion and oscillators, the three print levels, several temperatures (with reuse of the parameters), `lat=1`, `isabt=1`, `ilog=1`, a pure solid (incoherent elastic), phonon order 260, free, diffusive and mixed secondary scatterers, 320 α values, large α values; coherent elastic for every lattice (`iel` 1 to 6), with one, two and three temperatures; ortho and para hydrogen and deuterium (`ncold` 1 to 4) with each `isabt`/`ilog` pair, for one and two temperatures; both s(κ) options (Vineyard, Skold); 2 error exits | 66 | **66** |

Fortran line coverage of the 73 cases: `leapr.f90` 1,990 of 2,038
executable lines run (**97.6%**). What is not run: error exits, code that
fixed values make unreachable (the moment check in `stable` has
`icheck=0`, the free-gas branch in `coldh` has `ifree=0`, and the extra
temperature points in `endout` need `ntf > ntempr`), a zero S(α,β) in
`terps`, large arguments in `sjbes`, and one branch of the hexagonal
Bragg-edge search.

Test 80 (200 α by 1,325 β values with diffusion) takes 154 s with the
Fortran and 58 s with the port.

## Results: MIXR

| Check | Cases | Identical |
| --- | --- | --- |
| No NJOY2016 test calls MIXR. Variants: two to ten materials and up to twenty MTs on PENDF tapes; an MT missing from one tape or from all tapes; 100,000-point sections (many pages); raw ENDF tapes (ENDF/B-IV, -V and -VI formats, incident protons, deuterons, helium-3 and alphas); the second and third temperature of BROADR tapes; blocked-binary tapes; a negative weight; 2 error exits | 28 | **28** |

Fortran line coverage of the 28 cases: `mixr.f90` 307 of 309 executable
lines run (**99.4%**). The two lines not run are error exits that the
code cannot reach (the array limit and an uninitialised `gety`).

## Results: RESXSR

| Check | Cases | Identical |
| --- | --- | --- |
| No NJOY2016 test calls RESXSR. Variants: U-235 with 6 energy ranges, thinning tolerances (0 to 0.1) and 0 to 10 text cards; Fe-56 (no fission); U-238; one to three temperatures of a BROADR tape (`maxt` 1, 2, 3 and 9); two materials on two tapes; a blocked-binary PENDF tape; 1e-5 eV to 20 MeV (many records); two RESXSR runs in one deck; 2 error exits | 18 | **18** |

Fortran line coverage of the 18 cases: `resxsr.f90` 211 of 212
executable lines run (**99.5%**). The line not run sets the ENDF-5 format
flag; no test file gives an ENDF-5 PENDF tape.

## Results: MATXSR

| Check | Cases | Identical |
| --- | --- | --- |
| The MATXSR runs of the NJOY2016 test suite (tests 03 and 30), with test 30 also in the other tape form | 3 | **3** |
| Variants on GROUPR and GAMINR tapes: binary and text input and output in each combination; two temperatures and three sigma zeros; self-shielded matrices (Pu-238); fission, delayed neutrons and photon production (U-235); two materials, also with a data type that has no data; thermal data (H in ZrH, Al); File 6 particles; incident protons, deuterons and alphas; photonuclear and photoatomic data (ENDF-6 and DLC-7E); two MATXSR runs in one deck | 32 | **32** |
| Real materials from Be-9 to Am-242m at two temperatures and two sigma zeros, with seven particles, photon and nuclide production; binary and text tapes in turns | 26 | **26** |
| 1,102 groups, binary and text | 2 | **2** |
| Input with which NJOY2016 can give wrong data: incident charged particles with and without MT1 and MT2, the constant sub-block at a second temperature, particles and group counts that are not those of the tape, photons as the first particle | 100 | **100** |
| Variants on GENDF tapes that `tools/make_variants_matxsr.py` writes: the name of each reaction, LR flags, repeated names, constant spectra, a matrix that needs two passes, 1 to 10 particles and data types, bounds without an exponent, 17 title words | 45 | **45** |
| GENDF tapes with one damaged line (cut, removed, exchanged, or with a wrong number); always the same ones | 120 | **120** |
| Error exits (missing tape or material, no input unit, too many submaterials, each of the array limits) | 16 | **16** |

Fortran line coverage of the 344 cases: `matxsr.f90` 1,234 of 1,330
executable lines run (**92.8%**). Of the 96 lines not run, 95 cannot be
reached: the output half of `lst1io` (76 lines; it is only called without
output units), the ENDF-5 level names of `hname` (17; it sets `iverf=6`
first), and a branch for File 2 (2; a GENDF tape has none). The other one is
the continuation of a format that does run.

The File 2 branch is probably an error in NJOY2016: line 1160 tests `mfh`
(the file) where `mth` (the reaction) seems to be meant. It would count the
three vectors that MT2 of an incident charged particle makes. Because it
never runs, only one is counted, and the last two vectors are lost. The port
does the same: with that line corrected in NJOY2016, 60 of the variants
differ. The results of NJOY2016 do not depend on memory that it did not set:
they are the same with `MALLOC_PERTURB_=165`. See [Known limits](../README.md#known-limits) for the other
NJOY2016 behaviour that is copied.

## Results: WIMSR

| Check | Cases | Identical |
| --- | --- | --- |
| The WIMSR run of the NJOY2016 test suite (test 11, Pu-238), with a binary and a text tape | 2 | **2** |
| Variants on the tape of test 11: WIMS-D and WIMS-E, each print option, P1 matrices, resonance tables for 0 to 3 temperatures, the reference sigma zero, fission spectrum, burnup data for 1 to 6 isotopes, fission products, a current spectrum from the input, card 2a with other group limits, thermal data as MTI or MTC, three WIMSR runs in one deck | 42 | **42** |
| U-235 with nubar, delayed neutrons and fission spectra from the matrix or from File 5; H in ZrH with inelastic and elastic thermal data; 172 groups | 19 | **19** |
| Real materials from Be-9 to Am-242m at two temperatures and three sigma zeros | 14 | **14** |
| GENDF tapes that `tools/make_variants_wimsr.py` writes, binary and text: each absorption, (n,2n) and fission reaction, constant spectra, delayed data, upscatter, 1 to 3 temperatures, 1 to 10 sigma zeros, bounds without an exponent, 17 title words | 57 | **57** |
| Input with which NJOY2016 can give wrong data (see [Known limits](../README.md#known-limits)) | 30 | **30** |
| Input at and past the limits: MT2 as the thermal reaction, 10 to 12 temperatures on the tape, 98 to 100 isotopes, a reference group of 0 or more than the number of groups, no fast or no resonance groups | 50 | **50** |
| GENDF tapes with one damaged line (cut, removed, exchanged, or with a wrong number); always the same ones | 279 | **279** |
| Error exits (missing tape, material or card, wrong group structure, no P1 or thermal data, storage limits) | 18 | **18** |

Fortran line coverage of the 511 cases: `wimsr.f90` 1,253 of 1,262
executable lines run (**99.3%**). Of the 9 lines not run, two are `go to`
lines that cannot be reached, two are the storage limits of `resint` and
`p1scat` (`xsecs` stops first), and five are the branch of `p1scat` for a
temperature without an elastic matrix, where NJOY2016 uses arrays that it did
not set.

The tests find small changes. With the group number of `p1scat` set to 0 at
the start in NJOY2016, 8 variants differ; with a real number for the
normalisation of the printed current spectrum, 47 differ. NJOY2016 does not
depend on heap memory that it did not set in 507 of the 509 variants: they
are the same with `MALLOC_PERTURB_=165`. The other two are for more than 300
groups. 21 damaged tapes are not in the set, because the results of NJOY2016
itself change there.

## Results: CCCCR

| Check | Cases | Identical |
| --- | --- | --- |
| The CCCCR run of test 02 of the NJOY2016 test suite (Pu-238), with a binary and a text tape | 2 | **2** |
| The CCCCR run of test 76 (U-235 of ENDF/B-VIII.0, DLAYXS) | 1 | **1** |
| Variants on the tape of test 02: each file and print option, Legendre orders 0 to 9, both block options, spectra from the tape and from an input flux, temperatures and sigma zeros that are given, near, or not there, two runs in one deck | 41 | **41** |
| U-235 with delayed neutrons and spectrum matrices | 21 | **21** |
| Two materials on one tape, in each order, two times, or not there | 19 | **19** |
| 69, 172 and 187 groups | 21 | **21** |
| Real materials from Be-9 to Pu-245 | 28 | **28** |
| GENDF tapes that `tools/make_variants_ccccr.py` writes, binary and text: each reaction, fission from partial reactions, delayed neutrons (also file 5 without them, before a material that has them), bands, up to 10 sigma zeros, 2 and 3 temperatures, 3 materials, text that is not ASCII (UTF-8, also cut in a character, and Latin-1) | 177 | **177** |
| Input with which NJOY2016 can give wrong data or stop (see [Known limits](../README.md#known-limits)); 66 of them are two runs in one deck, where the second uses data of the first | 132 | **132** |
| Error exits (missing tape, material or card, wrong groups, storage limits) | 32 | **32** |
| GENDF tapes with one damaged line; always the same ones | 300 | **300** |

Fortran line coverage: `ccccr.f90` 2,055 of 2,112 executable lines run
(**97.3%**). Of the 57 lines not run, most cannot be reached: the set fission
spectrum (17; `ichist` is always 0), a part of the BRKOXS print that comes
after a stop (17), and storage limits that another check finds first.

Random options also ran on the same tapes (input that the cases above do not
have, also with 2 and 3 runs in one deck). The last 3,067 runs had no
difference, but for the 383 runs where NJOY2016 itself crashes.

NJOY2016 uses two numbers of `prinxs` before it sets them (`ispec` and
`mchi`). The port uses the values that the Fortran has on its stack: 0 for
`mchi`; for `ispec`, 1 after a binary tape and four blanks after a text tape.

## Results: DTFR

| Check | Cases | Identical |
| --- | --- | --- |
| The DTFR run of the NJOY2016 test suite (test 03, on GAMINR output) | 1 | **1** |
| Variants on GROUPR output of tests 01, 02, 07, 08 and 30 and of U-235 with delayed neutrons (MT455, MF5): edits, thermal tables (MT229/230), upscatter, Legendre orders, photon production tables, CLAW format, plot commands (none, 1 and 4 plots per frame, plots in the listing with `nplot=0`), up to 11 MTs in one edit position, temperature and sigma-zero choice, a material that is not on the tape, binary tapes, two materials in one run; U photoatomic data (ENDF-6) through GAMINR; 5 error exits | 32 | **32** |

Fortran line coverage of the 33 cases: `dtfr.f90` 902 of 912 executable
lines run (**98.9%**). What is not run: the three storage-limit errors,
the MT19-after-MT18 and delayed-nubar errors, a GENDF header longer than
one page, and the zero padding of a CLAW photon table (the number of
neutron by photon groups is always a multiple of 6 here).

## Results: GAMINR

| Check | Cases | Identical |
| --- | --- | --- |
| Every GAMINR run in the NJOY2016 test suite (tests 03 and 30), binary and ASCII forms | 3 | **3** |
| Variants: all 10 group structures (one read-in structure with 320 groups, so that records are longer than one page, and one that ends below the pair threshold), the three weight options, Legendre orders 0 to 8, both print options, explicit reaction lists, no output tape, binary output, two GAMINR runs in one deck, an input GAMINR tape (material lower, equal and higher), H, Fe and U together (the incoherent matrix of the lowest Z is used again for higher Z), H and U photoatomic data (ENDF-6, MT522/525); 5 error exits and one end-of-file stop | 33 | **33** |

Fortran line coverage of the 36 cases: `gaminr.f90` 806 of 814 executable
lines run (**99.0%**). What is not run: the ENDF-5 format flag (no ENDF-5
photon file), the form-factor storage error, one exit of the incoherent
panel loop, and code that is not reachable (6-point quadrature in
`gpanel`, more than one page of total heating values for one group).

## Results: GROUPR

| Check | Cases | Identical |
| --- | --- | --- |
| Every GROUPR run that `build_corpus.py` finds in the NJOY2016 test suite (20 tests), binary and ASCII forms | 48 | **48** |
| Variants: all 35 built-in neutron group structures and all 10 gamma structures (two read in), all 12 weight functions, the flux calculator (iwt<0, with admixed and external moderators) and a flux read back from `ninwt` (iwt=0), Legendre orders 0 to 8, both print and smoothing options, two temperatures, sigma zeroes with and without unresolved data, the automatic lists (`3/`, `6/`, `10/`, `13/`, `16/`, `21/` to `26/`, `31/`, `35/`), extended nuclide production cards (`-1/`), MT251-253 and MT257-259, fission spectra, nubar and delayed neutrons (U-235 ENDF/B-V and the test 76 deck), File 6 laws 1, 2, 3, 6 and 7 and the discrete capture gamma of H-1, particle and nuclide production (Be, H-2, B-10, Al, Ca, Fe, Co, Ni, Pu-241), thermal MF6 data from THERMR (H in ZrH, Al), incident protons, deuterons and alphas, incident photons, gout tapes (replace a material, add MTs, a material below the first one on the tape, two materials); 12 error exits, and 8 runs that stop part way with the same error in both programs (data that GROUPR cannot handle, a wrong MT range, and the gout-tape options of Known limits) | 115 | **115** |
| The Madland-Nix fission spectrum (MF5 LF=12) on made tapes: one and two subsections, TM(E) with different interpolation laws, group bounds below, between, above, equal and almost equal to the fragment energies, many group structures and weight functions, several temperatures and sigma zeros, the flux calculator after it, delayed neutrons, Pu-241 and U-235 data; 6 with values that are not correct | 53 | **53** |
| Other made ENDF tapes: File 4 (LTT 0 to 3, both systems, a transformation matrix, long lists), File 5 (LF 1, 5, 7, 9, 11 with each interpolation law), File 6 (laws 1 to 7; LANG 1, 2 and 11 to 15; discrete lines; the first point above zero; both systems), Files 12 to 15 (discrete, primary and continuum photons, transition probabilities), unresolved sigma-zero warnings, the flux at a second temperature | 268 | **268** |

Fortran line coverage of the 484 cases: `groupr.f90` 5,988 of 6,236 executable
lines run (**96.0%**). What is not run: most error exits; the copy of an old
material when MTs are added to it (it cannot work, see Known limits); the
Coulomb amplitude expansion of charged-particle elastic data in `getco`; and
the recoil branch of `gam102`, which uses memory that is not set.

The made tapes found one error in the port: it stopped with a panic for
centre-of-mass File 6 data with 5 or more coefficients and a first energy
above zero. NJOY2016 reads the words before the record there. The port now
reads the same words.

The Madland-Nix spectrum is also checked on its own (`cargo test`): the groups
add up to 1, and the mean energy is (EFL + EFH)/2 + 4 TM/3.

## Results: POWR

| Check | Cases | Identical |
| --- | --- | --- |
| No NJOY2016 test uses POWR. Variants: lib=1 (carbon, U-235 with fission and delayed neutrons, Be-9, Pu-238 with unresolved self-shielding; one and two temperatures, up to three sigma zeroes, f-factors on and off, a reference temperature that is not the first, the reference sigma zero and sigma-zero limit, two materials, two POWR runs in one deck, 185-group collapse, ASCII GENDF, negative `nout`), lib=2 (carbon, U-235, H-1 free gas from THERMR; transport correction, two temperatures and two materials, 185-group collapse, two runs), lib=3 (burnup data, modes 1 and 2, 185-group collapse, two materials, a negative mat, a lib=3 run after a lib=1 run); 15 error exits | 44 | **44** |
| lib=3 against NJOY2016 with `tools/njoy-powr-cards.patch`, the port built with `--features powr-cards` (see below): subfiles 2 to 5 and the CLIB output, with materials from the tape (nina 0 and 1) and from the input (nina 2 and 3), modes 0, 1 and 2, burnup data, one and two temperatures, a reference sigma zero, no resonance fission; one of the 13 stops with the same runtime error in both programs | 13 | **13** |

Fortran line coverage: the 44 cases run 1,568 of 3,021 executable lines of
`powr.f90` (51.9%); the unpatched program cannot get past subfile 2 of
lib=3 (see below). Counting also the lines that the 13 patched cases run
(`tools/gcov_union.py` maps them back through the patch), 2,658 of the
3,021 lines (**88.0%**) are run by a compared case. What is not run:
`sfile6` and `sf6out` after their first records and subfile 6 of the CLIB
output (`sfile6` never finds a P1 matrix, see Known limits), the
absorption-only input of lib=1 (unreachable, see Known limits), and
storage and input errors.

### Why POWR lib=3 is also checked against a patched NJOY2016

In stock NJOY2016, lib=3 reads card 5 of each material into local
variables but then takes the values from the scratch array `scr` (zero in
the first POWR run), and it never stores the resonance lambdas. Every
material is then treated as `nina=0` with sigma zero 0, and `sfile2` stops
("reference sigma zero not found"), so subfiles 2 to 6 cannot be compared
with real input. `tools/njoy-powr-cards.patch` makes three changes for the
comparison only: it stores the card-5 values and the lambdas where the
code reads them back; it allocates `tempt` in `sfile4` also when there are
resonance materials (otherwise an unallocated array is written); and it
changes the continuation format of the P0 matrix print in `sf4out` from
`(9x,i4,2x,1p,5e12.4)` to `(14x,1p,5e12.4)` (the `i4` gets a real number,
which stops the program for every matrix row longer than 5 groups). The
Rust feature `powr-cards` makes the same three changes; the default build
has none of them and matches stock NJOY2016.

## Results: ERRORR

| Check | Cases | Identical |
| --- | --- | --- |
| Every ERRORR run that `build_corpus.py` finds in the NJOY2016 test suite (12 tests: MF31, MF33 with MF32 LRF=3 and LRF=7, MF34, MF35, the `999` option, `iread=2`), binary and ASCII forms | 35 | **35** |
| Variants: the built-in group structures, read-in structures (`ign=1` and `-1`), all weight functions, the print options, absolute covariances, `mfcov=-33` and 333, `iread=1` with and without derived cross sections, binary and ASCII tapes, two runs in one deck, a GENDF input tape, all defaults; MF32 MLBW LCOMP=2, Reich-Moore LCOMP=1, the area method, `dap`, SAMMY LRF=7 LCOMP=2 and (made with `tools/make_lcomp1.py`) LCOMP=1; MF31, MF34, MF35 (the `ifissp` and `efmean` options), MF40; 8 error exits, and 5 runs that stop part way with the same error in both programs (data that ERRORR cannot process, or no MF33 for the MT list) | 86 | **86** |
| Variants on made ENDF tapes: MF31, MF33, MF34, MF35 and MF40 with each LB and LTY, standards tapes, lumped reactions (MT851 to 870), MF32 (Breit-Wigner and Reich-Moore, LCOMP 0 to 2), unresolved ranges, the area method, GENDF input, ENDF-4 to ENDF-6 formats; error exits | 208 | **208** |

Fortran line coverage of the 329 cases: `errorr.f90` 6,173 of 6,709
executable lines run (**92.0%**); `samm.f90` 1,953 of 3,979 (49.1%, with
the RECONR runs that make the PENDF tapes). What is not run: about 210 lines of
the area method (`irespr=0`) that NJOY2016 cannot reach, because it reads the
number of energy ranges from the wrong word or stops for an unresolved range;
most error exits; and `derext` in `samm.f90` (no data has R-external
parameters). ERRORR uses no worker threads.

The made tapes found one difference: NJOY2016 writes the message for a missing
standards tape two times. The port now does the same.

## Results: COVR

| Check | Cases | Identical |
| --- | --- | --- |
| Every COVR run that `build_corpus.py` finds in the NJOY2016 test suite (9 tests: MF33 with all MTs or a list of pairs, MF31, MF34, MF35, `epmin`, `irelco`), binary and ASCII forms | 27 | **27** |
| Variants: `icolor` 0, 1 and 2 (card 2' with 3 to 9 levels, the `tlev` reset message), `epmin`, `irelco=0`, `noleg`, `nstart`, `ndiv`, negative `mt`/`mat1`/`mt1`, `mat1` not equal to `mat`, no plot unit, a binary input tape, two runs in one deck, 30 to 187 groups; MF31, MF34 and MF35 tapes; the library option (`matype` 3 and 4, a list of pairs, a first matrix that is null, all defaults, `nout` < 0); 6 error exits, and 3 runs that stop part way with the same error in both programs (`epmin` above all groups, a `mat1` not on the tape, and `nout` < 0, which reads the library cards as plot cards) | 46 | **46** |

Fortran line coverage of the 73 cases: `covr.f90` 1,208 of 1,284
executable lines run (**94.1%**). What is not run: most error exits; a
library matrix that needs more than one page (880 values or 900 counts:
the H-2 matrices with 187 groups still fit); the `-mt` option for MTs 62
to 90; records that go on over more than one `moreio` read; the
"matrix not symmetric" messages; more plots than fit (`nfigmx`); the
labels of some MF34 and MF35 reactions. COVR uses no worker threads.

## Results: VIEWR

| Check | Cases | Identical |
| --- | --- | --- |
| Every VIEWR run that `build_corpus.py` finds in the NJOY2016 test suite (45 tests: the plot files of ACER, PLOTR, COVR and DTFR, 2D and 3D) | 113 | **113** |
| Variants: plot files written by hand (`tools/make_variants_viewr.py`): the four axis types with each grid option, given and automatic scales (fractions, scale factors, equal values, a large ratio, very small steps, short and wide log axes), all 25 symbols, the dash patterns and colours, gray shading, hatching and colour shading, legend blocks and tags, x and y error bars, alternate y axes, four windows on a page, rotation, page and window colours, portrait pages, the roman font, the text instructions (shifts, Greek, `E`, `L`, `H`, `O`, `F`, `M`), titles only, 12 pages; 3D plots with linear and log axes, a flipped box, grids, view points, a truncated curve; one error exit | 83 | **83** |

Fortran line coverage of the 196 cases: `viewr.f90` 670 of 674 executable lines run (**99.4%**) and
`graph.f90` 1,660 of 1,714 (**96.8%**). What is not run: the "data truncated" message (more
than 500,000 values in one 3D plot), the 2D `ascalv` step of exactly 2,
and in `graph.f90` the paths that VIEWR does not call (the border of
`window`, `vect2`, `poly3`, some argument cases of `axis3` and `grid3`).
VIEWR uses no worker threads. A VIEWR run keeps some state of the VIEWR
run before it in the same deck (the dash pattern and line width), as in
NJOY2016.

## Results: PLOTR

| Check | Cases | Identical |
| --- | --- | --- |
| Every PLOTR run that `build_corpus.py` finds in the NJOY2016 test suite (tests 06 and 12: MF3 curves, input data with error bars, 3D MF4 and MF5 plots, MF5 spectra) | 2 | **2** |
| Variants (`tools/make_variants_plotr.py`, the tapes made by RECONR, BROADR, GROUPR and THERMR of the Fortran): MF3 curves on the four axis types with each grid option, given and automatic scales, factors, windows, rotation, page and window colours, portrait pages, the roman font, legends and tags, alternate axes (linear and log); PENDF tapes at two temperatures; input data with error bars; MF4 Legendre coefficients, MF5 and MF15 spectra, MF6 laws 1 and 7 and thermal MT221 data, MF7 S against alpha and beta (three `nkh` options, a LASYM tape); percent difference and ratio plots of two tapes; the automatic loop on ENDF/B-IV, V and VI tapes, on a PENDF tape and as ratios of two tapes; GENDF cross sections at each sigma zero, flux, self-shielding factors, percent difference and ratio, MF6 spectra; 3D plots of MF4 (LTT 1, 2 and 3), MF5, MF6 (laws 1, 2, 3 and 7, MT221) and GENDF matrices, the automatic 3D loop; 17 error exits | 44 | **44** |

Fortran line coverage of the 46 cases: `plotr.f90` 1,647 of 1,782
executable lines run (**92.4%**). What is not run: records that go on
over more than one `moreio` read in some paths, the "storage exceeded"
and "too many groups" exits, the "energy range truncated" messages, a
second GENDF tape with another material first, some cases of `ascale`,
and two paths that can not run (see `docs/PLOTR_PLAN.md`). The variants
keep away from inputs where NJOY2016 uses memory that is not set or
stops with a runtime error: a 3D plot of an isotropic MF4 section, input
data as the first curve or after an automatic curve, a percent or ratio
plot with both curves on one tape, a 3D GENDF plot of a matrix that is
not on the tape. PLOTR uses no worker threads.

## Results: ACER

| Check | Cases | Identical |
| --- | --- | --- |
| Every ACER run that `build_corpus.py` finds in the NJOY2016 test suite (fast neutron and charged-particle data, thermal, dosimetry, photoatomic and photonuclear data, check and plot runs; one run stops with the same error in both programs) | 182 | **182** |
| Variants (`tools/make_variants_acer.py`, the modules before ACER by the Fortran): dosimetry (also a binary fix); input options and 9 error exits; photoatomic data of other materials, an old format tape, fix runs of thermal files; thermal options; photonuclear options with fix runs; fast data with `newfor=0`, MCNPX format with a fix, binary ACE files with a binary fix (`iopt=8`), text fixes of the charged-particle files, triton and He-3 projectiles, thinning, `iopp=0`, a Madland-Nix fission spectrum (MF5 LF=12), nu-bar that is not linear, He-3 and H-1 data, proton and deuteron projectiles with recoils (MF6 law 4) | 198 | **198** |
| Variants on made ENDF tapes (those of HEATR): Files 4, 5, 6 and 12 to 15 in forms that no evaluation here has, with a check run and its plots; 18 of them stop with an error | 186 | **186** |

Fortran line coverage of the 566 cases: `acer.f90` 155 of 156
executable lines run (99.4%), `acecm.f90` 280 of 324 (86.4%),
`acedo.f90` 272 of 334 (81.4%), `acepa.f90` 559 of 590 (94.7%),
`aceth.f90` 1,522 of 1,631 (93.3%), `acepn.f90` 2,163 of 2,564 (84.4%)
and `acefc.f90` 11,877 of 13,654 (87.0%); in total 16,828 of 19,253
(**87.4%**). What is not run:

* code that NJOY2016 cannot reach: the type 2 branch of each fix
  routine (a binary fix stops with a runtime error before it) and the
  type 2 output of thermal data (ACER always writes type 1 there);
* data forms that no file we tried has: law 7 recoils of
  charged-particle projectiles, tabulated two-body angles, anisotropic
  photons in MF6, law 67 in `acepcp` and `change`, histogram and
  log-log angle tables in `pttab`, secondary energy tables that are not
  linear in `cptab`, Legendre angles that are not isotropic with
  `newfor=0` (`fndar1`), some photonuclear laws in `acephn`;
* some checks in `consis`, some plots in `aplots` and `aplopf`, error
  exits and "storage exceeded" messages.

The `newfor=0` variants found one difference that is now fixed:
gfortran `int()` gives -2147483648 for NaN (see `docs/ACER_PLAN.md`).
ACER uses no worker threads.

## Results: PURR

| Check | Cases | Identical |
| --- | --- | --- |
| Every PURR run in the NJOY2016 test suite, binary and ASCII forms | 27 | **27** |
| Variants: 15 materials (as for UNRESR), each with six option sets: one or three temperatures, two or seven sigma-zero values, 15 to 20 bins, both print options, partial or total heating from HEATR, an old MT152 from UNRESR, and blocked-binary tapes; 3 error exits (too few bins, a second material, text input with binary output) | 93 | **93** |

Fortran line coverage of the 120 cases: `purr.f90` 1,729 of 1,823
executable lines run (**94.8%**). What is not run: error exits, an
energy-dependent scattering radius (`nro=1`), the fluctuation integral
with three widths, and code that fixed values make unreachable (`nmode`
is 0 and `nsamp` is 10000 in the Fortran). The random-number sequence
(`rann`) and the quicksort are ported as they are, so the sampled ladders
are the same.

## Results: MODER

| Check | Cases | Identical |
| --- | --- | --- |
| Every MODER run in the NJOY2016 test suite, binary and ASCII forms | 286 | **286** |
| Variants: every ENDF file of the test resources text→binary and binary→text (neutron, photonuclear, charged-particle, thermal scattering, photo-atomic, atomic relaxation, decay and covariance data, ENDF/B-III to VIII), and material selection from several text or binary tapes, a blank tape id, and the wrong-order error | 142 | **142** |
| Variants on made ENDF tapes, text→binary→text and text→text: most with records longer than one page; File 1 (nubar, MT453, 458 and 460), Files 2 and 32 for each resonance formalism, Files 3 to 9, 12, 14, 15, 23 and 33, ENDF-4 to ENDF-6 formats; values that MODER refuses; material selection from GENDF and ERRORR tapes | 166 | **166** |

One more case of the test suite cannot be compared: in the all-ASCII form of
test 10 (`10_2_a`) a later Fortran module of the chain stops, so there is no
input tape for the MODER call (the binary form `10_2` is compared).

Fortran line coverage of the 594 cases: `moder.f90` 944 of 968 executable
lines run (**97.5%**). What is not run: error exits and a few rare formats.

MODER also needed `intgio` (INTG records of File 32), added to
`src/rustjoy/endf.rs`.

## Results: HEATR

| Check | Cases | Identical |
| --- | --- | --- |
| Every HEATR run in the NJOY2016 test suite, binary and ASCII forms | 27 | **27** |
| Variants: 46 materials from the test resources (H to Pu, light-ion incident data, ENDF/B-III to VIII, JEFF, JENDL, TENDL), each with 2 of 5 option sets: 14 partial kermas, the kinematic check with plot file, user and energy-dependent Q values, local photon deposition with a given damage energy, defaults | 92 | **92** |
| Variants on made ENDF tapes: File 4 (each LTT, both systems), File 5 (LF 1, 5, 7, 9, 11 and 12), File 6 (laws 1 to 7; LANG 1, 2 and 11 to 15; discrete lines; three systems), the energy release of fission (MT458) as a point, polynomials and tables, prompt and delayed ν̄, Files 12 to 15 | 285 | **285** |

Of the 92 variants, 10 stop with an NJOY error (for example data that HEATR
does not support); the error message, the tapes written up to that point and
the exit status are identical as well.

Fortran line coverage of the 404 cases: `heatr.f90` 3,762 of 3,994
executable lines run (**94.2%**); the test suite alone runs 81.9%. What is
not run: error exits, records longer than one page, and ENDF-5 charged
particle levels without angular data.

Found during the comparison:

* `nsyso` is unit 0 (`ERROR_UNIT`, connected to `output`), so the
  `tab1io(0,nsyso,...)` that should list the user's energy-dependent Q
  table writes nothing: only the line ` input q ----` appears.
* An `X` skip at the end of a record writes nothing in libgfortran (the
  `low`/`high` marker lines of the kinematic check).

## Results: text that is not ASCII

| Check | Cases | Identical |
| --- | --- | --- |
| Up to 18 cases of each corpus of the other sections, with changed text (`tools/make_variants_text.py`): UTF-8 and Latin-1 letters in the text of the deck, long texts that a field cuts in the middle of a UTF-8 letter, the bytes A0 and 85 (white space in Unicode, not in Fortran) and a carriage return at the ends of a text and in a module name, and letters of both kinds in the label and the descriptive text of the ENDF tapes | 417 | **417** |

NJOY2016 does not look at the encoding: a character is a byte. The port keeps
text as one `char` for each byte (`ffmt::text` and `ffmt::bytes`), and
removes only blanks at the end of a text (`ffmt::trim`).

## Results: BROADR

| Check | Cases | Identical |
| --- | --- | --- |
| Every BROADR run in the NJOY2016 test suite, binary and ASCII forms | 108 | **108** |
| Variants: 3 temperatures, bootstrap, thinning only, negative `thnmax`, > 9999 K, 293.6 K thermal quantities, restart, two materials in one call, skipping a material | 51 | **51** |
| Numeric kernels `erfc` and `hnabb` (n = 0..4) | 1,000,152 inputs, 6 values each | **all** |
| Port with 1 thread against 4 threads (all BROADR cases and variants) | 166 | **166** |

Fortran line coverage of the 159 cases: `broadr.f90` 1,073 of 1,135
executable lines run (**94.5%**); `erfc` 28 of its 30 lines. What is not run:
error exits, MT152 data with several σ₀ values or with resolved/unresolved
overlap (RECONR does not write either), MF1 sections longer than one page,
and the branches that need more than one page of points (about 10⁶ per
reaction set), among them the `bsigma` truncation warning.

Found during the comparison: the listing line with the broadened MT numbers
(`16i4,(/11x,16i4)`) has an empty line before each group of 16 after the
second, because format reversion ends a record and the `/` ends another.
The port now writes the same.

## Results: RECONR

| Check | Cases | Identical |
| --- | --- | --- |
| Every RECONR run in the NJOY2016 test suite, binary and ASCII forms | 144 | **144** |
| Variants with other options (tolerances, 293.6 K, user grid, cards) | 27 | **27** |
| Synthetic Adler-Adler / hybrid R-function data, against stock NJOY2016 | 6 | 1 (see below) |
| The same 6, against NJOY2016 with the one-line fix `tools/njoy-sigp5-init.patch` | 6 | **6** |
| Numeric kernels (`a11`, `a10`, `sigfig`, `x**n`, `e11.0` read, `E`/`F` output) | 2,009,128 values | **2,009,128** |
| Port with 1 thread against 4 threads (every RECONR case) | 177 | **177** |
| New allocation-free `I`/`F`/`E` editing and number reading against the previous code | 110,998,901 cases | **all** |

"Identical" means: every tape that the run writes, the listing file
`output`, standard output and the exit status are equal byte for byte
(masking only the bytes listed under "How equivalence is checked").

Fortran line coverage of all 177 cases (gcov):

* `reconr.f90`: 3,304 of 3,655 executable lines run (**90.4%**);
* `samm.f90`: 1,809 of 3,979 (45.5%). Of the routines that RECONR can
  reach and that are ported, 57.9% of lines run. The routines that are not
  ported (angular distributions and derivatives, see below) are most of the
  rest.

### Why 5 synthetic cases differ from stock NJOY2016

`csaa` (Adler-Adler) and `cshybr` (hybrid R-function) set only `sigp(1:4)`,
but `sigma` uses `sigp(1:nsig)` with `nsig=5`. In the Fortran, `sigp(5)` is an
uninitialised local array element, so it holds whatever an earlier call left
on the stack (in these runs: 0 for the first 757 calls, then 1.4e7). That
value goes into the convergence test in `resxs`, so the energy grid depends
on stack contents. This is undefined behaviour in NJOY2016 and cannot be
copied; the Rust port uses 0.

`tools/njoy-sigp5-init.patch` changes `do i=1,4` to `do i=1,nsig` in those
two routines. With it, all 6 synthetic cases are identical. No evaluation in
the NJOY2016 test suite uses these two formats (they are from old ENDF/B
versions), which is why synthetic data was needed to test them at all.

### Differences found and fixed during the comparison

* Fe-58 (`NLS=4`, unresolved case A): `unfac` sets nothing for l ≥ 3, so the
  Fortran reuses `vl`/`ps` from the previous (l, J) step, and `vl` is
  multiplied by √E again. That gives a non-physical MT152 table (14,222 b
  elastic at 350 keV), but it is what NJOY2016 writes, so the port now does
  the same. The same reuse is copied for `facts` (unset for l > 4).
* Earlier, before the first commit: CR-LF line ends in one ENDF file, the
  `nrtot` value that `resxs` returns by reference, and `x**n` with a constant
  `n` (gfortran -O0 calls `__powidf2`, it does not expand the product).

## What was ported

| Fortran source | Rust | Notes |
| --- | --- | --- |
| `reconr.f90` (5,747 lines) | `src/rustjoy/reconr.rs` | all routines |
| `samm.f90` (7,169 lines) | `src/rustjoy/samm.rs` | every routine RECONR and ERRORR can reach (LRF=7 R-matrix limited, incl. Coulomb functions and the complex symmetric solver, and the partial derivatives that ERRORR uses) |
| `endf.f90` | `src/rustjoy/endf.rs` | ENDF tape I/O, `a11`, interpolation |
| `util.f90`, `phys.f90` | `src/rustjoy/util.rs` | `sigfig`, `a10`, scratch buffers, constants |
| `broadr.f90` (1,947 lines) | `src/rustjoy/broadr.rs` | all routines |
| `moder.f90` (1,714 lines) | `src/rustjoy/moder.rs` | all routines |
| `heatr.f90` (6,322 lines) | `src/rustjoy/heatr.rs` | all routines |
| `thermr.f90` (3,387 lines) | `src/rustjoy/thermr.rs` | all routines |
| `unresr.f90` (1,665 lines) | `src/rustjoy/unresr.rs` | all routines |
| `gaspr.f90` (1,153 lines) | `src/rustjoy/gaspr.rs` | all routines |
| `purr.f90` (2,919 lines) | `src/rustjoy/purr.rs` | all routines |
| `leapr.f90` (3,625 lines) | `src/rustjoy/leapr.rs` | all routines |
| `mixr.f90` (533 lines) | `src/rustjoy/mixr.rs` | all routines |
| `resxsr.f90` (505 lines) | `src/rustjoy/resxsr.rs` | all routines |
| `matxsr.f90` (2,512 lines) | `src/rustjoy/matxsr.rs` | all routines; the parts that cannot be reached (see [Results: MATXSR](#results-matxsr)) are left out |
| `wimsr.f90` (2,150 lines) | `src/rustjoy/wimsr.rs` | all routines |
| `ccccr.f90` (3,526 lines) | `src/rustjoy/ccccr/` (`mod.rs`: main routine and input; `isotxs.rs`, `brkoxs.rs`, `dlayxs.rs`: one for each file); `src/rustjoy/container.rs`: the array of words that MATXSR also uses | all routines |
| `dtfr.f90` (1,510 lines) | `src/rustjoy/dtfr.rs` | all routines |
| `gaminr.f90` (1,517 lines) | `src/rustjoy/gaminr.rs` | all routines |
| `groupr.f90` (12,690 lines) | `src/rustjoy/groupr/` (`mod.rs`, `weight.rs`, `core.rs`, `mf6.rs`, `dist.rs`, `conver.rs`) and `src/rustjoy/groupr_tables.rs` (group structures and weight functions, made from the Fortran by a script) | all routines |
| `errorr.f90` (11,152 lines) | `src/rustjoy/errorr/` (`mod.rs`: main routine and input; `grid.rs`, `grpav.rs`, `gendf.rs`: groups, weights and cross sections; `covcal.rs`, `covout.rs`: MF31/MF33 and the output tape; `mf3435.rs`: MF34 and MF35; `mf32.rs`, `resfun.rs`, `rpxsamm.rs`: MF32) | all routines |
| `covr.f90` (2,250 lines) | `src/rustjoy/covr.rs` | all routines |
| `plotr.f90` (3,149 lines) | `src/rustjoy/plotr.rs` | all routines (`gg3d` writes only the frame of the plot, as in the Fortran) |
| `viewr.f90` (1,669 lines), `graph.f90` (2,899 lines) | `src/rustjoy/viewr.rs`, `src/rustjoy/graph.rs` (PostScript output, made from `graph.f90` with its font and colour tables) | all routines |
| `acer.f90` (546 lines), `acecm.f90` (797), `acedo.f90` (600), `acepa.f90` (1,034), `aceth.f90` (2,433), `acepn.f90` (3,786), `acefc.f90` (19,729) | `src/rustjoy/acer/` (`mod.rs`: main routine and input; `acecm.rs`, `acedo.rs`, `acepa.rs`, `aceth.rs`, `acepn.rs`; `acefc.rs`, `acefe.rs`, `acelo.rs`, `acefp.rs`: fast data) | all routines |
| `powr.f90` (4,902 lines) | `src/rustjoy/powr/` (`mod.rs`: main routine and the fast library; `therm.rs`; `cpm.rs` and `cpm4.rs`: the CPM library) | all routines |
| `mathm.f90` | `src/rustjoy/mathm.rs` | `erfc` with `csevl` and `initds` (SLATEC), `legndr` |
| `endf.f90` (`skip6`, `intgio`) | `src/rustjoy/endf.rs` | added for HEATR and MODER |
| `main.f90` | `src/rustjoy/main.rs`, `src/rustjoy/deck.rs` | banner and module loop (`moder`, `reconr`, `broadr`, `heatr`, `thermr`, `unresr`, `gaspr`, `purr`, `leapr`, `mixr`, `resxsr`, `matxsr`, `wimsr`, `ccccr`, `dtfr`, `gaminr`, `groupr`, `powr`, `errorr`, `covr`, `plotr`, `viewr`, `acer`) |
| — | `src/rustjoy/prefetch.rs` | worker threads for the parallel prefetch (no Fortran equivalent) |
| gfortran runtime | `src/rustjoy/fio.rs`, `src/common/ffmt.rs`, `src/rustjoy/fmath.rs` | sequential units, formatted I/O, `__powidf2`, libm calls |
| — | `src/rustjoy/tape.rs` | tapes in memory (`Tape`, `TapeStore`); `main.rs` reads and writes the `tapeNN` files |
| — | `src/rustjoy/deck.rs` | library API: `run_module` (one module on tapes in memory, new state for each call) and `DeckState` (the state of a deck, used by `main.rs`) |
| — | `src/rustjoy/api.rs`, `python/` | typed module functions (`reconr`, `broadr`, ...) in Rust and Python |

Not ported (unreachable from RECONR and ERRORR):

* code in `samm.f90` guarded by `Want_Angular_Dist` (false in both
  modules), and the angle-dependent part of `setqri` and `settri`;
* the SAMMY Reich-Moore (`rdsammy` mode 3) resonance loop: it needs
  `Want_SAMRML_RM`, which is false in RECONR and ERRORR. It stops with an
  error message if it is ever reached.

