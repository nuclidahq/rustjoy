# Plan: port COVR

Status: plan written; step 1 not started.

## Goal

Port the COVR module of NJOY2016 (`covr.f90`, 2,250 lines) to Rust.
COVR reads the covariance tape that ERRORR writes and does one of two
things:

* **Plot option** (`nout` = 0): it computes the relative standard
  deviations and the correlation matrix of each reaction pair, and writes
  plot commands for VIEWR on unit `nplot` (a shaded contour plot of the
  correlations and two standard deviation curves).
* **Library option** (`nout` > 0): it writes a condensed text covariance
  library in the "boxer" format on unit `nout`.

Rules (the same as for the other modules):

* **Byte for byte.** The output tapes (`nplot` and `nout`), the listing
  (`output`), standard output and the exit status are the same as
  NJOY2016 (gfortran `-O0`).
* **No change to a floating-point operation or its order.**
* **Same state rules as the API plan.** COVR keeps its state in a struct
  in `DeckState`, so `deck::run_module("covr", ..)` works.
* All other modules keep their output (all example tests pass).

## What we know before we start

* The branch `covr` starts from `errorr`, because the COVR input tapes
  come from ERRORR. Merge the `errorr` branch first.
* COVR uses only `endf` (`tpidio`, `contio`, `listio`, `moreio`,
  `tomend`, `skiprz`, `atend`), `util` (`openz`, `repoz`, `closz`,
  `error`, `mess`, `timer`) and `mainio`. All are ported.
* NJOY2016 tests that call COVR: 05, 15 (3 calls), 16 (2 calls), 18,
  20, 27 (2 calls), 34, 47 (2 calls) and 65: 14 calls.
  `tools/build_corpus.py --module covr` makes 27 cases (20_1 has no
  binary unit, so it has no `_a` case). In every test the next module is
  VIEWR, which is not ported; the corpus compares the `nplot` tape (the
  VIEWR input), not the PostScript.
* All 14 calls use the **plot option**. No NJOY2016 test uses the
  library option (`press`, `setfor`), so step 4 needs its own decks.
* Test 16_1 has 9 cases (card 4) with `mt1` different from `mt`; the
  other calls use `mt` = 0 (all MTs, through `expndo`).
* `tlev` (the shade levels) has an initial value in its declaration, so
  gfortran keeps it from one COVR call to the next (implied `save`).
  A card 2' (`icolor` = 2) changes it for the later COVR calls of the
  same deck. The port must keep `tlev` in `DeckState`.
* The temporary units are 10 (`nscr`, binary when `nin` < 0), 11
  (`nscr1`, the list of omitted plots, or a library scratch tape) and 12
  (`nscr2`, library option only).

## Steps

Each step ends with: `cargo test --release` passes, and the corpus cases
that the step can reach are identical to NJOY2016. The plan notes record
what each step found.

1. **Corpus and frame.** Check that NJOY2016 run two times gives the
   same bytes on the corpus. List the code paths of each case (MF33,
   MF35 (`mfflg` -12), MF34/MF40, `mt` = 0 or a list, `irelco`,
   `epmin`, `icolor`). Add `src/rustjoy/covr.rs` with the module
   struct, the input cards and the listing (the `covr` routine, lines 49
   to 507), the tape check, the case loop, `finds`, `copyst` and
   `expndo`. A path that is not ported yet stops with a message.
2. **Covariances and correlations.** `corr`, `covard`, `truncg` (about
   500 lines): read the ERRORR records, compute the relative standard
   deviations and the correlations, and the "null", "small" and "empty"
   checks. The cases with only null or small matrices are identical
   here.
3. **Plot output.** `plotit`, `matshd`, `level`, `patlev`, `smilab`,
   `matmes`, `elem`, `mtno` (about 900 lines). All 27 corpus cases are
   identical here.
4. **Library option.** `press`, `setfor` (about 300 lines), with decks
   that use `nout` > 0 (`matype` 3 and 4, 1 and more cases, small and
   large group counts for `ncf`).
5. **Variants and coverage.** `tools/make_variants_covr.py` (`icolor`
   0, 1 and 2 with card 2', `epmin`, `irelco` 0, `noleg`, `nstart`,
   `ndiv`, negative `mt`/`mat1`/`mt1` lists, `mat1` different from
   `mat`, MF35 tapes, two COVR calls in one deck for `tlev`, error
   exits), gcov line coverage of `covr.f90`, an example deck in
   `examples/`, `tools/run_all.sh`, README results.
6. **API.** A typed `covr` function in `api.rs` and in Python, with
   tests.

## Notes
