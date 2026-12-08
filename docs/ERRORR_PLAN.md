# Plan: port ERRORR

Status: step 1 done; step 2 is next.

## Goal

Port the ERRORR module of NJOY2016 (`errorr.f90`, 11,152 lines) to Rust.
ERRORR makes multigroup covariance matrices from the ENDF covariance files
(MF31 to MF35, MF40) and writes them on a covariance tape (for COVR).

Rules (the same as for the other modules):

* **Byte for byte.** The output tape, the listing (`output`), standard
  output and the exit status are the same as NJOY2016 (gfortran `-O0`).
* **No change to a floating-point operation or its order.**
* **Same state rules as the API plan.** ERRORR keeps its state in a
  struct in `DeckState`, so `deck::run_module("errorr", ..)` works.
* All other modules keep their output (all example tests pass).

## What we know before we start

* The branch `errorr` starts from `api-plan` (PR "Library API"), because
  the module loop is now in `src/rustjoy/deck.rs`. Merge that PR first.
* ERRORR uses `endf`, `util`, `mainio`, `physics` (all ported), `samm`
  (ported for RECONR, but not the partial derivatives that ERRORR needs)
  and `groupm` (only `gengpn`, the built-in group structures; the port has
  them in `groupr_tables.rs`).
* NJOY2016 tests that call ERRORR: 04, 05, 15, 16, 17, 18, 20, 27, 34,
  46, 47 and 65 (18 calls). `tools/build_corpus.py --module errorr`
  makes one case for each call, with an ASCII (`_a`) variant when the
  deck has binary units (35 cases). See the step 1 notes for the code
  paths of each case.

## Steps

Each step ends with: `cargo test --release` passes, and the corpus cases
that the step can reach are identical to NJOY2016. The plan notes record
what each step found.

1. **Corpus and frame.** Build NJOY2016 (`-O0`) and the ERRORR corpus.
   List for each case which code paths it uses (MF, `iread`, `ngout`,
   LRF, `999`). Add `src/rustjoy/errorr/mod.rs` with the module struct,
   the input cards (the `errorr` routine, lines 134 to 1090) and the
   listing header. A path that is not ported yet stops with a message.
2. **Groups and cross sections.** `egngpn`, `egnwtf`, `egtwtf`, `egtflx`,
   `egtsig`, `epanel`, `uniong`, `grpav`, `colaps`, `gridd`, `merge`,
   `grist`, `lumpmt`, `rdsig`, `rdgout` (about 2,300 lines).
3. **MF33 and MF31 covariances, and the output tape.** `covcal`,
   `sumchk`, `spcint`, `covbin`, `stand`, `covadd`, `lumpxs`, `covout`,
   `sigc` (about 2,500 lines). The first cases are identical here (MF33
   and MF31 without MF32).
4. **MF34 and MF35.** `grpav4`, `alsigc`, `egtlgc`, `musigc`, `rdlgnd`,
   `fssigc`, `rdchi` (about 800 lines).
5. **MF32 (resonance parameters), without SAMMY.** `resprx`, `rpxlc0`,
   `rpxlc12`, `rpxlc2`, `rpxunr`, `rpendf`, `rdumrd2`, `rpxgrp`,
   `rskiprp`, `ggrmat`, `ggmlbw`, `ssmlbw`, `ssslbw`, `ggunr1`, `resprp`,
   `rescon`, `efacphi` to `cleb`, `ngchk` (about 4,500 lines).
6. **MF32 LRF=7.** `rpxsamm`, and the SAMMY code that
   `Want_Partial_Derivs` turns on in `samm.rs` (the RECONR output must
   not change).
7. **Variants and coverage.** `tools/make_variants_errorr.py` (more MTs,
   group structures, weight functions, ASCII and binary, error exits),
   gcov line coverage of `errorr.f90`, 1 thread against 4 threads, an
   example deck in `examples/`, `tools/run_all.sh`, README results.
8. **API.** A typed `errorr` function in `api.rs` and in Python, with
   tests.

## Notes

### Step 1 (corpus and frame)

Done:

* `src/rustjoy/errorr/mod.rs`: the `errorr` routine (lines 134 to 1090):
  all input cards (also ENDF-IV cards 4 to 6, `iread=1` cards 8 and 9,
  card 10, card 11, and the input that is skipped when there is no
  covariance data), the listing header, the mfcov=35 set-up (copy of the
  material to unit 19), the dictionary scan, the SAMMY check
  (`s2sammy`), the print of the derived cross section coefficients
  (`akxy`) and the end of the run. `covadd` (the `999` option) is
  ported. The routines of steps 2 to 6 stop with
  `***error in errorr***<name> is not ported yet`.
* `deck.rs`: ERRORR runs from a deck. NJOY2016 has one `samm` module
  for the whole program, and `desammy` keeps its scalars, so `DeckState`
  now keeps one `Samm` and puts it into RECONR or ERRORR while that
  module runs. (Before, RECONR had its own copy. The RECONR output does
  not change.)
* `tools/prefix_check.py`: for a module that is only partly ported, it
  checks that the listing of the port, up to the "not ported yet" stop,
  is the same as the first lines of the Fortran listing.

Results:

* NJOY2016 (`-O0`) run two times gives the same bytes on all 35 cases
  (`compare.py` with the Fortran program as both programs), so the
  existing masks are sufficient. One listing line has a time in it
  (`rpxlc12`: `resonance parameter loop done 6.7s`); the time mask of
  `compare.py` covers it.
* 20_1 (the `999` option) is identical to NJOY2016 (tape, listing,
  terminal, exit status).
* All other 34 cases: the listing is the same as the Fortran listing up
  to the first routine that is not ported (`gridd` or `ngchk`). This
  includes the SAMMY range table of 20_2 (LRF=7).
* `cargo test --release` passes (2 new unit tests: the gfortran line
  layout of the `akxy` print).

Code paths of the cases (`_a` variants: the same, with ASCII units):

| case | ngout | ign | iwt | iread | mfcov | other |
|------|-------|-----|-----|-------|-------|-------|
| 04_1 | 0 | -1 | 3 | 0 | 33 | no MF32 |
| 04_2 | 24 | 1 | 2 | 0 | 31 | nin=23 (reads the covariance tape of 04_1) |
| 05_1 | 0 | -1 | 2 | 0 | 33 | no MF32; akxy print |
| 15_1 | 91 | 3 | 6 | 0 | 31 | akxy print |
| 15_2 | 91 | 3 | 6 | 0 | 33 | MF32 LRF=3 (`rpxlc12`); akxy print |
| 15_3 | 91 | 3 | 6 | 0 | 34 | |
| 16_1 | 0 | 3 | 6 | 0 | 33 | MF32 LRF=3; akxy print |
| 16_2 | 0 | 3 | 6 | 0 | 34 | |
| 17_1 | 99 | 3 | 6 | 2 | 33 | MF32 LRF=3; card 10 (cross-material MT18); ASCII only |
| 18_1 | 91 | 1 | 2 | 0 | 35 | MF5 spectrum; efmean given |
| 20_1 | - | - | - | - | - | the `999` option |
| 20_2 | 91 | 4 | 2 | 0 | 33 | MF32 LRF=7 (SAMMY); no `_a` |
| 27_1 | -25 | 3 | 2 | 0 | 35 | MF5 spectrum; ifissp=2 |
| 27_2 | -25 | 3 | 2 | 0 | 35 | MF5 spectrum; efmean given |
| 34_1 | -31 | 3 | 2 | 0 | 35 | MF5 spectrum |
| 46_1 | -22 | 1 | 2 | 0 | 34 | 238 groups |
| 47_1 | -25 | 3 | 2 | 0 | 35 | MF6 spectrum matrix |
| 47_2 | -35 | 3 | 2 | 0 | 35 | MF6 spectrum matrix |
| 65_1 | 31 | 3 | 2 | 0 | 34 | |

So: MF33 in 04_1, 05_1, 15_2, 16_1, 17_1 and 20_2; MF31 in 04_2 and
15_1; MF34 in 15_3, 16_2, 46_1 and 65_1; MF35 in 18_1, 27, 34_1 and 47.
`ngout=0` (`grpav`, step 2): 04_1, 05_1, 16_1, 16_2; all others use
`colaps` and `ngchk`. No test uses `nstan`, `iread=1`, ENDF-IV, `iwt=1`
or 4, mfcov=40, lumped MTs (851 to 870) or `dap`: step 7 adds variants
for them.

Not tested yet (no case reaches it): the mfcov=35 code after `ngchk`
(it reads the GENDF tape record by record), the ENDF-IV cards and the
`icov=0` path.

