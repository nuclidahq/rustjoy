# Plan: port PLOTR

Status: step 1 done.

## Goal

Port the PLOTR module of NJOY2016 (`plotr.f90`, 3,149 lines) to Rust.
PLOTR reads ENDF, PENDF or GENDF tapes (or data on the input cards) and
writes a text plot file on unit `nplt` for VIEWR.

Rules (the same as for the other modules):

* **Byte for byte.** The plot file (`nplt`), the listing (`output`),
  standard output and the exit status are the same as NJOY2016
  (gfortran `-O0`).
* **No change to a floating-point operation or its order.**
* **Same state rules as the API plan.** The saved variables of the
  PLOTR routines (`getz`, `gety4`, `gety6`) are fields of a struct in
  `DeckState`, so `deck::run_module("plotr", ..)` works and a second
  PLOTR run in a deck sees the values of the first, as in the Fortran.
* All other modules keep their output (all example tests pass).

## What we know before we start

* The branch `plotr` starts from `viewr`, because PLOTR makes plot
  files for VIEWR. Merge `errorr`, `covr` and `viewr` first.
* PLOTR uses `mainio`, `util` (`timer`, `openz`, `repoz`, `closz`,
  `mess`, `error`) and `endf` (`contio`, `listio`, `tab1io`, `tab2io`,
  `moreio`, `tpidio`, `findf`, `tosend`, `tomend`, `terpa`, `gety1`).
  All of them are ported. PLOTR does not use `graph`.
* Only 2 NJOY2016 tests call PLOTR (06 and 12).
  `tools/build_corpus.py --module plotr` makes 2 cases (no `_a` cases:
  the tapes are already text). So the corpus covers little, and the
  variants (step 5) must do most of the work.
* The routines: `plotr` (the main routine, 1,790 lines with many
  `go to`), `ad3d` (3D angular distributions, MF4 and MF6), `ed3d` (3D
  energy distributions, MF5 and MF6), `gg3d` (3D GENDF matrices),
  `ascale` (automatic linear scale), `getz` (a TAB1 reader for up to 10
  units, for percent difference and ratio plots), `gety4` (MF4 Legendre
  coefficients), `gety6` (MF5, MF6 and MF15 spectra), `fixl7` (MF6
  law 7) and `rname` (reaction names for the automatic titles).
* The data paths of the main routine: input data (`iverf=0`), ENDF and
  PENDF MF3 (`gety1`, with thinning and thickening), MF4 (`gety4`), MF5,
  MF6 and MF15 (`gety6`), MF7 S(α,β) (one β, or all β at one α), percent
  difference and ratio plots of two tapes (`getz`), the automatic loop
  over all reactions (`mtd=0`, with `rname` titles and up to 3 pages per
  reaction), GENDF MF3 (flux, cross sections, self-shielding factors,
  percent difference and ratio) and GENDF MF6 spectra.

## Steps

Each step ends with: `cargo test --release` passes, and the corpus cases
that the step can reach are identical to NJOY2016. The plan notes record
what each step found.

1. **Corpus and frame.** Check that NJOY2016 run two times gives the
   same bytes on the corpus. List the code paths of each case. Add
   `src/rustjoy/plotr.rs` with the module struct, the input cards, the
   listing, the input data (`iverf=0`) and the plot file output (label
   610). The listing is the same as NJOY2016 except for messages of
   routines that come later.
2. **ENDF and PENDF 2D plots.** The MF3 path with `gety1`, thinning and
   thickening, the vertical rescale, `ascale`; MF4 (`gety4`); MF5, MF6
   and MF15 (`gety6`, `fixl7`); MF7; percent difference and ratio plots
   (`getz`); the automatic reaction loop and `rname`. Corpus case 12_1
   is identical here.
3. **GENDF 2D plots.** Labels 400 to 495: MF3 (flux per unit lethargy,
   cross sections, self-shielding factors, percent difference and
   ratio of two tapes) and MF6 spectra.
4. **3D plots.** `ad3d`, `ed3d` and `gg3d`. Both corpus cases are
   identical here.
5. **Variants and coverage.** `tools/make_variants_plotr.py`: decks that
   make the input tapes in `pre.input` (RECONR, BROADR, GROUPR, THERMR,
   LEAPR as needed) and PLOTR runs over the options of each card
   (page and window options, axis types, grids, legends and tags,
   alternate axes, every data path above, error exits). gcov line
   coverage of `plotr.f90`, an example deck in `examples/` (PLOTR and
   VIEWR), `tools/run_all.sh`, README results.
6. **API.** A typed `plotr` function in `api.rs` and in Python, with
   tests.

## Notes

### Corpus and frame (step 1)

* NJOY2016 run two times gives the same bytes on both corpus cases.
* The code paths of the corpus:
  * 06_1 (C-12 and Li-6, ENDF/B-V, `iverf=5`): MF3 2D, input data with
    x and y error bars on the alternate axis (`iplot` 2 and 3), a 3D
    MF4 plot (`ad3d`, with the "incident energy grid thinned" message),
    a 3D MF5 plot (`ed3d`) and MF5 spectra at 3 incident energies
    (`gety6`, `nth` 12, 16, 20) on log axes with a legend.
  * 12_1 (Ni-61, ENDF/B-VI, PENDF from RECONR and GASPR, `iverf=6`):
    two MF3 curves with a legend, a second page with the gas production
    cross sections (MT203 and MT207).
  * Not in the corpus: GENDF data, MF4, MF6, MF7 and MF15 2D curves,
    percent difference and ratio plots, the automatic reaction loop
    (`mtd=0`), `gg3d`, MF6 3D plots.
* `plotr.rs` has the main routine without the data paths of ENDF, PENDF
  and GENDF tapes: such a 2D curve has no points, and a 3D plot is not
  written. On both cases the listing is the same as NJOY2016 except the
  `ad3d` message in 06_1 (step 4). The input-data curves of 06_1 are the
  same in the plot file.
* `iauto` is set only when a curve reads a tape (`iverf>0`). When the
  first curve of a PLOTR run is input data (`iverf=0`), `iauto` has a
  stack value in the Fortran, and NJOY2016 goes into an endless loop
  (`go to 321` reads unit 0). So a variant must not start with input
  data. The port uses 0.
* The `x`, `y`, `b`, `dxm`, `dxp`, `dym` and `dyp` arrays are
  equivalenced into `aa` in the Fortran; the port uses one array with
  the same offsets.
