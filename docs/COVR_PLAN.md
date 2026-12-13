# Plan: port COVR

Status: steps 1 to 6 done.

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

### Corpus (step 1)

The ERRORR run before each COVR call sets the code path:

| Cases | ERRORR `mfcov` | COVR path |
|---|---|---|
| 05_1, 20_1 | 33 | MF33, `mfflg` -11, all MTs (`expndo`) |
| 15_1 | 31 | MF31 (nubar) |
| 15_2, 16_1 | 33 | MF33; card 4 list of 14 pairs |
| 15_3, 16_2, 65_1 | 34 | MF34 (`mt` 251), `mfflg` -14 |
| 18_1, 27_1, 27_2, 34_1, 47_1, 47_2 | 35 | MF35, `mfflg` -12, `mf35` = 5 |

* `epmin` is given in 18_1 (1000 eV) and 20_1 (0.01 eV); 20_1 also has
  card 3a `irelco` = 1 and only text units.
* 65_1 has a card 4 with explicit zeros (`9228 0 0 0`).
* NJOY2016 run two times gives the same bytes: all 27 cases (listing,
  tapes, terminal output and exit status) are identical.

### Steps 1 and 2

* `src/rustjoy/covr.rs` has the input, the listing, the tape check, the
  case loop, `finds`, `copyst`, `expndo`, `corr`, `covard` and `truncg`.
  `plotit` and `press` stop with "not ported yet".
* Card 2' (`read(nsysi,*) nlev,(tlev(i),i=1,nlev)`) needs a READ whose
  list length is the value just read: `ListInput::read_dyn` in `fio.rs`
  does this (`read` now calls it).
* `covard` keeps `ixpo` and `igprnt` (saved; `igprnt` has an initial
  value), so the "group structure" table is not printed again in a later
  COVR call of the same deck with the same group count. They are fields
  of `Covr`.
* `covard` returns early when the MF33/34/35/40 section has no
  subsections (`n2h` = 0); `izero` then keeps its value from the last
  pair, as in the Fortran.
* Check: with `plotit` replaced by a stub that sets `ishade` = 1 (not
  committed), the listings of 05_1, 15_1..3, 16_1 and their `_a` cases are
  identical to NJOY2016.
* Not ported (Fortran run-time errors): a second `allocate` of an
  allocated array in `covard`/`corr` when the group structures of `mat`
  and `mat1` differ, and `nout` < 0 (the plot option then reads the
  formatted unit 11 as binary). Step 5 checks these with variants.


### Steps 3 and 4

* All 27 corpus cases are identical to NJOY2016 (listing, tapes,
  terminal output, exit status).
* `plotit`, `matshd`, `patlev`, `smilab`, `matmes`, `elem`, `mtno`,
  `press` and `setfor` are ported. The Fortran passes `x(ixmin:)` and
  others to `plotit`/`matshd`; the port uses the offset `ixmin` - 1.
* `patlev` computes `scale=10./(nlev-1)` in single precision (`10.`
  is a default real); the port does the same.
* `mtno`: MT 251 is not in the `ira1` table, so the label is "(mt251)".
* `hlibid` is a module variable with no initial value: gfortran gives
  12 NUL bytes. When the first library matrix is null, `press` writes
  these bytes to the output tape. The port starts `hlibid` as 12 NULs.
* `press`: the "matrix not symmetric" message writes the column `ii`,
  which has no value at that point in the Fortran. The port writes
  column `i`. No case reaches this message.
* Library decks (made by hand, step 5 adds them as variants): 05_1 tape
  with `matype` 3 and 4, 15_2 with a list of 5 pairs, 15_1 (MF31), 16_2
  (MF34), 18_1 (MF35), 20_1 (first matrix null, NUL `hlibid`), 65_1
  (explicit zeros), and `nout` < 0. All 9 are identical to NJOY2016
  (listing, tape, terminal output, exit status).

### Step 5

* `tools/make_variants_covr.py` makes 46 cases (MODER, RECONR, BROADR,
  sometimes GROUPR, and ERRORR by the Fortran, then COVR). All 46 are
  identical to NJOY2016. 9 stop with the same error in both programs:
  the 6 `err_*` cases, `plt_epmin_hi` (`truncg`: "bad data"),
  `plt_mat1` (`finds`: mat 9999 not on the tape) and `lib_noutneg`
  (gfortran run-time error: with `nout` < 0 the library cards are read
  as plot cards).
* No MF40 case: ERRORR stops on the Hf-177 MF40 data (`gridd`: lty=30
  is not coded; see docs/ERRORR_PLAN.md).
* `examples/h2-covr`: ERRORR, then COVR three times (color plots of a
  list of pairs, card 2' with `epmin`, and the library option with
  `matype` 4). Its `reference.txt` is from NJOY2016.
* `tools/run_all.sh` builds the COVR corpus and variants, compares
  them, runs the 1-thread check on the corpus, and measures coverage.
* gcov line coverage of the 27 corpus cases and the 46 variants:
  `covr.f90` 1,208 of 1,284 executable lines (94.1%). Not run: most
  error exits, a library page break in `press` (the 187-group H-2
  matrices still fit in one page), `-mt` for MTs 62 to 90, multi-record
  `moreio` reads, the `press` symmetry messages, the `nfigmx` limit, and
  some MF34/MF35 labels in `smilab`.

### Step 6

* `api::covr` (`CovrOpts`, `CovrLibrary`, `CovrOutput`): the input tape is
  on unit 20, the library on unit 21, the plot tape on unit 22. With
  `library` the plot fields are not used. `CovrOpts::check` gives the
  messages for bad options.
* Python: `rustjoy.covr(covariances, cases=..., library=..., ...)`
  returns the library or the plot tape (None with `plot=False`). A case
  has 1 to 4 values; the values left out are 0.
* Tests: `tests/api_typed.rs` (the `h2-covr` example as function calls
  gives the NJOY2016 tapes; plot and library options give the same tapes
  as their decks), `api::tests::covr_check_messages`, and
  `python/tests/test_rustjoy.py::test_h2_covr`.
