# Plan: port ACER

Status: steps 1 to 10 done (ACER is finished).

## Goal

Port the ACER module of NJOY2016 to Rust. ACER makes ACE files for
Monte Carlo codes (MCNP) from ENDF, PENDF and GENDF tapes, and reads,
prints, checks and plots ACE files that exist. It is the largest NJOY
module: 30,875 lines in 7 files.

| File | Lines | What it does |
|---|---|---|
| `acer.f90` | 546 | input cards, listing, dispatch on `iopt` |
| `acecm.f90` | 797 | routines that all parts use: `mtname`, `ptleg2`, `pttab2`, `bachaa`, `eavl`, `newsuff`, `typen`, the `xss` array |
| `acedo.f90` | 600 | dosimetry data (`iopt=3`) |
| `acepa.f90` | 1,034 | photoatomic data (`iopt=4`) |
| `aceth.f90` | 2,433 | thermal data (`iopt=2`) |
| `acepn.f90` | 3,786 | photonuclear data (`iopt=5`) |
| `acefc.f90` | 19,729 | fast data (`iopt=1`) |

Each data type also has a "fix" path (`iopt=7` text or `iopt=8`
binary): it reads an ACE file, can change its zaid, comment and
(iz,aw) list, prints it, checks it (`consis`, fast data only) and
writes PLOTR input for the standard plots (unit `ngend`).

Rules (the same as for the other modules):

* **Byte for byte.** The ACE file (type 1 text or type 2 binary), the
  directory file (`ndir`), the plot file, the listing (`output`),
  standard output and the exit status are the same as NJOY2016
  (gfortran `-O0`).
* **No change to a floating-point operation or its order.**
* **Same state rules as the API plan.** Module variables and local
  variables that keep their value between calls (`save`, or a value
  in the declaration) are fields of a struct in `DeckState`, so
  `deck::run_module("acer", ..)` works and a second ACER run in a deck
  sees the values of the first, as in the Fortran.
* All other modules keep their output (all example tests pass).

## What we know before we start

* The branch `acer` starts from `plotr` (it has all modules ported up
  to now). The fix path writes PLOTR input, so the plot files can be
  checked with PLOTR and VIEWR in an example deck.
* `tools/build_corpus.py --module acer` makes 182 cases (98 from the
  NJOY2016 tests and 84 `_a` copies with text input tapes). By `iopt`:
  39 fast, 9 thermal, 2 photoatomic, 6 photonuclear and 42 fix
  (`iopt=7`); no dosimetry (`iopt=3`), no binary input ACE
  (`iopt=8`) and no MCNPX format (`iopt<0`). Binary output
  (`itype=2`) is only in the fix cases 13_2 and 14_2. The variants
  must cover the rest.
* A fix case reads the ACE file that the ACER run before it in
  `pre.input` made. `pre.input` runs with NJOY2016, so each fix path
  can be checked before the path that makes the file is ported.
* The fast path uses scratch units (10 to 14) that NJOY2016 deletes at
  the end. The routines before `acelod` (`first`, `convr`, `unionx`,
  `topfil`, `gamsum`, `gamout`) write only to these units. To check
  them before `acelod` is ported, use an NJOY2016 that keeps the
  scratch files (a patch to `openz`) and a Rust debug switch that does
  the same.
* `xss` has 50,000,000 reals (400 MB). Allocate it once per run, as the
  Fortran does, and only touch the part that is used.
* The ACE header has the date (`mm/dd/yy`) of the run. The compare
  tools must mask it, or the runs must be on the same day.
* Most routines have many `go to` jumps (`first`, `unionx`, `acelod`,
  `acelcp`, `change`, `aplots`): write them as label state machines,
  as in the other modules.

## Steps

Each step ends with: `cargo test --release` passes, and the corpus
cases that the step can reach are identical to NJOY2016. The plan
notes record what each step found.

1. **Corpus and frame.** Check that NJOY2016 run two times gives the
   same bytes on the corpus. `src/rustjoy/acer/` with the input cards,
   the listing, the `iopt` dispatch and the error exits; `acecm`
   (`mtname`, `newsuff`, `typen`, the write helpers); the dosimetry
   path (`acedos`, `dosfix`, `dosprt`, `dosout`) with type 1 and type 2
   output, checked on hand cases (IRDFF Fe in `examples/endf`).
2. **Photoatomic.** `acepho`, `iheat`, `alax` (fluorescence),
   `phoprt`, `phoout`, `phofix`. Cases 48_1 and 59_1.
3. **Thermal.** `acesix`, `thrlod`, `thrprt`, `throut`, `thrfix`,
   `tplots`. The 9 thermal cases and their fix cases.
4. **Photonuclear.** `acephn`, `phnprt`, `phnout`, `phnfix`, `phnplo`,
   `copynubar`. The 6 photonuclear cases and their fix cases.
5. **Fast data: print, output and fix.** `aceprt` (with `acepdd`,
   `aceppp`, `acepcp`), `aceout`, `change`, `acefix`, `consis` and the
   plots (`aplots` and the `aplo*` routines, `getl7`, `ascle`,
   `ascll`). All fast fix cases (the ACE file comes from NJOY2016).
6. **Fast data: the ENDF stage.** `first`, `convr`, `unionx`,
   `tabize`, `topfil`, `ptleg`, `pttab`, `cptab`, `fix6`, `gamsum`,
   `gamout`. The scratch tape before `acelod` is the same as NJOY2016
   on all fast cases.
7. **Fast data: neutrons.** `acelod` with `acensd`, `acecpe`, `acelf5`,
   `acelf6`, `ptlegc`, `coul`. The neutron fast cases are identical.
8. **Fast data: particle production and charged particles.** `acelpp`,
   `acelcp`, `fndar1`, `fndar2`, `fmn`. The charged-particle cases
   (14, 50 to 54, 62, 71) and the cases with particle production.
9. **Variants and coverage.** `tools/make_variants_acer.py` over the
   options of each card and each data type (dosimetry, type 2 files,
   MCNPX format, thinning, `newfor`, `iopp`, `ismooth`, `izaopt`, the
   thermal options, the fix options, error exits). gcov line coverage
   of the 7 files, an example deck in `examples/`,
   `tools/run_all.sh`, README results.
10. **API.** A typed `acer` function in `api.rs` and in Python, with
    tests.

## Notes

### Step 10 (API)

* `api.rs` has one function for each kind of run: `acer_fast`,
  `acer_thermal`, `acer_dosimetry`, `acer_photoatomic`,
  `acer_photonuclear` and `acer_edit`, with the shared `AcerOpts`
  (cards 2 to 4) and `AcerOutput` (ACE file, directory line, and the
  plot tape of an edit run). The Python package has the same six
  functions; they return a tuple of tapes.
* The ACE unit on card 1 is always positive: for a binary file
  (`itype=2`) ACER opens `-nace` itself.
* `acer_edit` takes only a text ACE file. A binary edit (`iopt=8`)
  reads the zaid from `fort.N` as binary, then opens `tapeN` as text,
  and stops with a runtime error (exit 2) in NJOY2016; every binary fix
  variant does this in both programs.
* NJOY2016 edits no MCNPX fast file: the zaid class `nc` matches no fix
  routine, and the run writes nothing.
* The ACE header line holds the date of the run. The test masks
  (`tests/common`, `tools/compare.py`, the Python tests) now mask it,
  so the `h2-acer` reference holds on other days.
* `examples/endf` has two more files from the NJOY2016 test resources
  for the tests: H photoatomic data and He-3 photonuclear data.

### Step 9 (variants and coverage)

* `tools/make_variants_acer.py` makes 198 cases: the hand cases of
  steps 1 to 8 (dosimetry, input options and errors, photoatomic,
  thermal, photonuclear, fast) and three sweeps over the 34 fast
  cases of the corpus: `newfor=0`, MCNPX format with its fix, and a
  type 2 file with its fix (`iopt=8`); a text fix of the
  charged-particle cases; triton and He-3 projectiles (the d + He-3
  tape with another AWI and NSUB).
* A binary fix case links `fort.N` to `tapeN` (gfortran opens
  `fort.N` for the zaid read). `compare.py` and `coverage.sh` keep
  such relative links.
* The `newfor=0` sweep found a difference in 14 cases: an MF6 LAW=7
  distribution that is all zero gives `renorm=1/0`, and
  `sigfig(Inf*0)` is NaN in the Fortran but was 0 in Rust. gfortran
  `int()` gives `i32::MIN` for NaN and for values out of the i32
  range (`cvttsd2si`); `fmath::int` now does the same, so
  `ten**(-ipwr)` is Inf and `0*Inf` is NaN, as in the Fortran.

* Full run: all 374 cases (182 corpus and 192 variants) identical.
* gcov line coverage of the 374 cases: `acer` 155/156, `acecm`
  280/324, `acedo` 272/334, `acepa` 559/590, `aceth` 1522/1631,
  `acepn` 2163/2564, `acefc` 11304/13654; total 16255/19253 (84.4%).
  The largest gaps: `acelcp` 375, `acephn` 223, `consis` 142, `acelod`
  129, `acelf6` 128, `aplodd` 116, `tabize` 113, `acefix` 97.
* `examples/h2-acer`: moder, reconr, broadr, heatr, gaspr, a fast
  ACER run, an ACER check run with plots, and viewr on H-2. (B-10
  ENDF/B-VIII.0 stops in `change` with "undefined law for dlwh block"
  in NJOY2016 too.)
* Final review: 6 more fast cases (`f_nulog`, `f_si32`, `f_he3`,
  `f_h1`, `f_pc13`, `f_dli6`, with a check run and viewr) for gaps that
  data could reach: nu-bar that is not linear (`tabize`, made from the
  Pu-241 tape), the recoil heating of proton and deuteron projectiles
  (MF6 law 4: p + C-13, d + Li-6), the MT102 deuteron recoil of H-1
  and two plot blocks. Four small ENDF/B-VIII.0 files are now in
  `examples/endf`. All 380 cases identical; coverage now 16584/19253
  (86.1%, `acefc` 11633/13654). No file in the ENDF/B-VIII.0 neutron,
  proton, deuteron and alpha sublibraries has law 7 recoils for
  charged-particle projectiles or tabulated two-body angles. The
  type 2 branch of the fix routines and of the thermal output cannot
  be reached in NJOY2016 (see the README).

### Step 8 (fast data: particle production)

* `acelo.rs`: all of `acelcp` (yields, angular distributions, energy
  distributions for laws 1, 2, 3, 4, 6 and 7, the mt102 recoil, MF4
  data, the heating division, the `yh` block and the charged-particle
  recoil heating). Helpers `cp_cdf`, `cp_head` and `cp_awp` hold
  blocks that the Fortran repeats.
* `acelf5` LF=12 (Madland-Nix) with `fmn` (adaptive integration, then
  law 4). `mathm.rs` has `e1` and `gami` with the SLATEC routines that
  they use (`dgamit`, `dgamma`, `dlngam`, `d9lgmc`, ...) and their
  Chebyshev tables in `mathm_tables.rs`.
* Fortran quirks kept: stale `amass`, `e`, `ne`, `awp`, `q` and `lld`
  from one branch to the next (the recoil law-4 branch reads stale
  `amass`, `e` and `ne`).
* Results: the 35 particle-production cases are identical, so all 67
  fast cases are identical. A hand case (Pu-241 with MF5 MT18 changed
  to LF=12) is identical too. Full run: all 182 corpus cases identical
  (10_1_a with the same error exit, 2).

### Step 7 (fast data: neutrons)

* `acelo.rs`: `acelod` (all of it: nu, probability tables, the energy
  grid, reactions, angular and energy distributions, URR tables,
  delayed neutrons, photon production and the MeV conversion) with
  `acensd`, `acecpe`, `acelf5`, `acelf6`, `skip6a`, `ptlegc`, `coul`,
  `fndar1`, `fndar2` and `acelpp`. `acetop` now calls `acelod`,
  `aceprt` and `aceout`.
* `acelcp` is ported up to the count of the produced particle types.
  When there are none it returns, as in the Fortran; else it stops
  with `not_yet` (exit 101). LF=12 (Madland-Nix) in `acelf5` also
  stops with `not_yet` (`fmn`, `e1`, `gami` are step 8).
* Fortran quirks kept: `ie` reused as a loop variable after the
  heating locator; `mf` not reset in the energy distribution loop;
  `fndar2` never steps `iq1`; the LF=11 index (`xss(j+n+next)`);
  LF=7 and LF=9 store `u/emev` without `sigfig`; the 2004 MT lists
  never match mt=36 (`.and.` before `.or.`); law-2 photons not
  changed when `nd==nd0`.
* Results: all 32 fast cases that have no particle production
  (including the `_a` copies, and 10_1_a with the same error exit) are
  identical to NJOY2016: listing, ACE file and directory file. The
  other 35 stop in `acelcp`.

### Step 1 (frame and dosimetry)

* Fortran self-check (NJOY2016 against itself) on all 182 cases: all
  identical, so there is no run-to-run noise. The ACE header has the
  date; both runs must be on the same day.
* Case 10_1_a ends with a Fortran runtime error (exit 2): the `_a`
  copy gives tape 21 as text, but the case reads it as ENDF-4. Rust
  must give the same error when the fast path is ported.
* `acedos` with `tempd=0`: the temperature loop does not run, so `za`
  and `awr` are not set. gfortran -O0 gives NaN for `awr`; Rust
  starts `awr` at NaN.
* `iopt=8` reads the input ACE file with no `openz`. gfortran opens
  `fort.N`, makes an empty file and stops at end of file (exit 2).
  `fio` now makes the empty `fort.N` file on an implicit open.
* `dosfix` type 2 reads only `jxsd(14)`, `end` and `jxsd2(10)` as
  single values and reads the `xss` records one value at a time. Rust
  does the same.
* `nxtra>0` in a fix run copies the old `izo`/`awo` pairs, not the new
  ones (a Fortran quirk, kept).
* `hk` and the `typen` line buffer are saved from one ACER run to the
  next, as in Fortran.
* 17 hand cases (dosimetry types 1 and 2, fix of both, error exits of
  cards 5 to 9 and of `iopt`) are identical to NJOY2016.

### Step 2 (photoatomic)

* `acepa.rs`: `acepho`, `iheat`, `alax`, `phoprt`, `phoout`, `phofix`.
  The corpus cases 48_1, 59_1 and 59_1_a are identical.
* 22 hand cases are identical to NJOY2016: the fix path (text, with
  and without a new suffix, comment and (iz,aw) list, no output),
  binary output, MCNPX format and its fix, no relaxation tape, old
  ENDF format (`gam23` and `gam27` merged, MT 602), hydrogen, error
  exits (material not on the tapes), and the four fluorescence
  branches of `alax` (Z 11, 15, 26, 33: the U data with a new MAT).
* `hz` is an unset module variable (zero bytes). A fix run with
  `suff<0` keeps `hz(11:13)` from it, and the listing shows the zero
  bytes. Rust starts `hz` at zero bytes (also in `acedo`).
* `iheat` uses the single precision limits `0.99999` and `-.9999`.
* NJOY2016 cannot read a binary ACE file (`iopt=8`): the zaid read uses
  `fort.N`, and the fix routines then open `tapeN` as a text file and
  stop ("Missing format", exit 2). Rust stops in the same way.
* An `iopt=4` run and an `iopt=7` run of the same tape in one deck
  stops at end of file (exit 2): `phoout` does not close the ACE
  unit. Rust does the same.

### Step 3 (thermal)

* `aceth.rs`: `acesix`, `thrlod`, `thrprt`, `throut`, `thrfix`,
  `tplots`. `ascle` and `ascll` are in `acecm.rs` (the `acefc` copy of
  `ascll` also makes `amin` and `amax` differ: the `differ` flag).
* The listing line `(... iza ...,i10/(40x,i10))` with one ZA value
  gives an empty line: the `/` before the repeat group still ends the
  record.
* `acesix` stops with "End of record" (exit 2) when a cosine is not in
  [-1,1]: the message is longer than `strng` (60 characters).
* `tplots` never ends when `ifeng=2` and `nie` is 20, 21 or 22
  (`iskip=0`). Rust stops with a message there.
* The MCNPX thermal fix (`iopt=-7`) cannot run in NJOY2016: the zaid
  read (`f10.0`) of `  lwtr.100nt` stops (exit 2). A numeric name gives
  the class `n`, which has no fix routine. Rust does the same.
* Results: 18 corpus cases (25_x, 49_1, 67_1 to 70_1, 74_1 and the `_a`
  copies) and 15 hand cases (`hand3`: binary, emax, MCNPX, iprint 0,
  nace 0, fixes with plots, suff and nxtra) are identical.

### Step 4 (photonuclear)

* `acepn.rs`: `acephn`, `law33`, `copynubar`, `phnfix`, `phnprt`,
  `phnout`, `phnplo`. `ptleg2`, `pttab2`, `bachaa` and `eavl` are in
  `acecm.rs`.
* An MCNPX photonuclear fix (`iopt=-7`) never reaches `phnfix`: the
  zaid line starts with a space, so `read(hz,'(f10.0,a3)')` gives the
  class `p`, and NJOY2016 runs `phofix` on the photonuclear data. With
  `jflo=0` it prints `xss(0)` (the malloc header: prints as zero) and
  `typen` stores `xss(0)` into `hl(0)`, outside the line buffer, so the
  value is not written. Rust does the same.
* That run prints `exp` of large values as `Infinity`. `ffmt` now
  writes Inf and NaN as gfortran does (`Infinity`, `-Inf`, `NaN`,
  stars when the field is too short).
* A type 2 fix (`iopt=8`) stops at end of file (exit 2), as in step 2.
* Results: all 34 corpus cases (56, 57, 58, 64, 66, 78; `_1` to `_3`
  and the `_a` copies) and 7 hand cases (`hand4`: type 2, MCNPX build
  and fix, `nxtra`, fix with no plot unit, fix with plots and
  iprint 1) are identical.

### Step 5 (fast data: print, output and fix)

* `acefc.rs`: `acefix`, `aceout`, `change`, `consis` and `aceprt` (with
  `acepdd`, `aceppp`, `acepcp`). `acefp.rs`: `aplots` and the `aplo*`
  routines (`aplotr`, `aplopf`, `aplof4`, `aplonu`, `aplodd`,
  `aplodn`, `aplopp`, `aploxp`) and `getl7`.
* `aceprt` moves the module pointers down by one for `acepdd` and
  `aceppp`, then back up for `acepcp`, as in the Fortran.
* Fortran bugs that are kept: the cumulative `test=test+test/1000` and
  `ppl=xss(1+n+loci)` (`n` is the reaction index) in the law 4 part of
  `aplodd`; `j.lt.nd` in the `aplopp` photon plots; the 14 MeV part of
  `aplopp` does not skip the interpolation table of the yield; `aplodn`
  changes the module variable `nr`; the s2/s1 mix-up in the UR total
  plot; the x label `<e>nergy (<m>e>v>)` of `aplopf`.
* Character widths: `name` is `character(10)` (trailing blanks are
  written); the `energy` header of the bin tables writes a
  `character(6)` blank with `a4`.
* Results: all 83 fast fix cases (`iopt=7`, with the `_a` copies) are
  identical, with the listing and the plot tape. The corpus runs every
  plot routine except `aplopf` (no fast fix case has MT 20, 21 or 38).

### Step 6 (fast data: the ENDF stage)

* `acefe.rs`: `acetop` up to `acelod` (`first`, `tabize`, `convr`,
  `aordr`, `unionx`, `awt`, `topfil`, `ordr`, `ptinit`, `ptleg`,
  `cptab`, `pttab`, `chekit`, `summer`, `fix6`, `gamsum`, `gamout`).
  The module variables of this part are the fields of `Fe`.
* `acetop` stops after the scratch tape `mscr` is complete (`not_yet`,
  exit 101). With `RUSTJOY_ACER_SCRATCH` set, it first writes
  `acer_scratch.txt` (text tape: the lines; binary tape: `(6i8)` of the
  record head and the count, then `(4z17)` of the values) and
  `acer_listing.txt` (the listing so far). The patched NJOY2016 for the
  check writes the same `acer_scratch.txt` after `atend(mscr)`.
  (The `not_yet` stop went with step 7, and the `RUSTJOY_ACER_SCRATCH`
  check hook was removed in the final review.)
* Fortran reads out of bounds that are given a value here: `acum(0)`
  in `ptleg` is 0; `p(0)` in `pttab` is 0; `chekit` called from
  `pttab` gets `nw=0` and stops with its error. `tbmu` starts at 0.
* `cptab` is only called for mf6, where `np` is not set in the Fortran
  (the linearization branch is not reached); here `np=0`.
* Results: the scratch tape and the listing up to that point are the
  same as NJOY2016 on all 67 fast cases (the `_a` copies checked in
  separate folders, as their `pre.input` also runs ACER; 10_1_a stops
  with the same error) and on 8 hand cases (`hand6`: `newfor=0` and
  `iopp=0` on modern and old evaluations, energy-skip and
  integral-fraction thinning).
