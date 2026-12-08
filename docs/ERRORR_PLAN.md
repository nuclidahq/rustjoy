# Plan: port ERRORR

Status: plan written; step 1 not started.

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
  46, 47 and 65 (about 19 calls). `tools/build_corpus.py --module errorr`
  makes one case for each call, with an ASCII (`_a`) variant.
* What the tests use:
  * MF33 (cross sections): 04, 05, 15, 16, 17 (with `iread`/MAT-MT
    cards), 46, 65.
  * MF31 (nubar): 15. MF34 (angular): 15, 16, 46. MF35 (spectra): 18, 27,
    34, 47.
  * MF32 (resonance parameters): the cases with `ifissp`/`efmean` and the
    tests with resolved resonance covariances; LRF=7 (SAMMY): test 20.
  * Test 20 also uses the `999` option (insert dummy MF33 data).
  * GENDF input from GROUPR (`ngout` not 0): 04, 15, 17, 18, 27, 34, 46,
    47, 65.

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
