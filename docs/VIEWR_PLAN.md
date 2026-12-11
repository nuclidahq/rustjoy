# Plan: port VIEWR

Status: steps 1 to 6 done.

## Goal

Port the VIEWR module of NJOY2016 (`viewr.f90`, 1,669 lines) and the
`graph` module that it calls (`graph.f90`, 2,899 lines) to Rust. VIEWR
reads a text plot file (made by PLOTR, COVR or DTFR) and writes a
PostScript file on unit `nps`.

Rules (the same as for the other modules):

* **Byte for byte.** The PostScript tape (`nps`), the listing
  (`output`), standard output and the exit status are the same as
  NJOY2016 (gfortran `-O0`).
* **No change to a floating-point operation or its order.**
* **Same state rules as the API plan.** VIEWR keeps its state in a struct
  in `DeckState`, so `deck::run_module("viewr", ..)` works. The `graph`
  module state (page number, fonts, scales, the 3D view) is a struct
  that the VIEWR struct owns.
* All other modules keep their output (all example tests pass).

## What we know before we start

* The branch `viewr` starts from `covr`, because COVR makes plot files
  for VIEWR. Merge `errorr` and `covr` first.
* VIEWR uses `mainio`, `util` (`timer`, `openz`, `repoz`, `closz`,
  `mess`, `error`), `endf` (`terp1`) and `graph`. `graph` uses only
  `util` and `physics` (`pi`). All but `graph` are ported.
* The plot file is read with list-directed reads (`read(infile,*)`),
  with quoted strings, `/` and null values. `fio::ListInput` does this
  for the deck input; VIEWR uses it on the text of the plot tape.
* 46 NJOY2016 tests call VIEWR. `tools/build_corpus.py --module viewr`
  makes 113 cases (with `_a` cases that make the whole chain text). The
  plot files come from PLOTR (most tests), COVR (14 calls) and DTFR. The
  Fortran makes the plot file in `pre.input`, so PLOTR does not have to
  be ported for the corpus.
* `graph.f90` has the font width tables (`cw`, Times-Roman, Helvetica
  and Symbol), the text routines with the shift characters (`<`, `>`,
  `[`, `]`, `#` instructions), the 2D and 3D transforms, axes, grids,
  curves, symbols and the PostScript output (`gplot`, `moveh`, `drawh`,
  `fillh`, ...).

## Steps

Each step ends with: `cargo test --release` passes, and the corpus cases
that the step can reach are identical to NJOY2016. The plan notes record
what each step found.

1. **Corpus and frame.** Check that NJOY2016 run two times gives the
   same bytes on the corpus. List the code paths of each case (2D or 3D,
   `nform` 0 or 1, error bars, legend `ileg` 1 or 2, alternate axis
   `jtype`, `itype` 0). Add `src/rustjoy/viewr.rs` with the module
   struct, the input cards and the listing (the `viewr` routine, lines
   42 to 756) and the data read. The listing is identical for all cases
   here; the PostScript tape is not yet.
2. **PostScript core and text.** `graph.rs`: the page and output
   routines (`gplot`, `gdone`, `gset`, `gend`, `newp`, `endp`, `moveh`,
   `drawh`, `fillh`, `cclip`, `nclip`, `ncurve`), `initp`, `window`,
   `endw`, `transw`, the font tables, `text2`, `text3`, `txtlen`,
   `ssum`, `iget`, `rget`, `dchr`, `charw`, `stripv`. Cases with
   `itype` 0 (titles only) are identical here.
3. **2D plots.** `init2`, `frame2`, `endfr`, `vect2`, `axis2`, `axis3`
   (2D use), `xscale`, `yscale`, `xinvrs`, `yinvrs`, `grid2`, `curv2`,
   `poly2`, `hatch`, `dsym`, `circle`; and in VIEWR `set2d`, `erbar`,
   `legndb`, `tagit`, `ascalv`. All 2D cases are identical here.
4. **3D plots.** `init3`, `trans3`, `vect3`, `curv3`, `poly3`, `grid3`,
   `zscale` and VIEWR `set3d`. All 113 corpus cases are identical here.
5. **Variants and coverage.** `tools/make_variants_viewr.py` (page
   options `lori`, `istyle`, `csize` < 0, `ipcol`, window colours,
   `factx`/`facty`, `itype` 1 to 4, `igrid` 0 to 3, `ileg` 1 and 2,
   `nform` 1, error bars in x and y, symbols, dashes, shading, `iplot`
   -1 and -n, text with the shift characters and `#` instructions, error
   exits), gcov line coverage of `viewr.f90` and `graph.f90`, an example
   deck in `examples/`, `tools/run_all.sh`, README results.
6. **API.** A typed `viewr` function in `api.rs` and in Python, with
   tests.

## Notes

### Corpus (step 1)

* The listing of the Rust frame is the same as NJOY2016 on the 10
  cases that the NJOY2016 self-check finished (03_1 to 15_1_a). The
  first five PostScript lines (`gplot`) are the same; the page lines
  come in step 2.
* The self-check of all 113 cases stopped when the disk was full. It
  is slow, because each case first runs the full chain before VIEWR
  (for example ERRORR on U-238). It is to be run again.
* `nform` and `n` are locals of `viewr` without an initial value. A
  plot with `itype` 0 does not read `nform`, so the first plot of a run
  with `itype` 0 uses a stack value in the Fortran. The port uses 0.

### PostScript core and 2D plots (steps 2 and 3)

* `graph.rs` has the PostScript core of `graph.f90` (page, window,
  vectors, polygons, text, fonts, colours, clipping) and the 2D routines
  (`init2`, `axis2`/`axis3`, `grid2`/`grid3`, `curv2`, `dsym`,
  `circle`). `viewr.rs` has `set2d`, `erbar`, `legndb`, `tagit` and
  `ascalv`.
* On the 14 cases that the NJOY2016 self-check has finished so far, the
  listing is the same in all 14, and the PostScript tape is the same in
  10. In the other 4 (03_1, 06_1, 13_1, 14_1) all 2D pages are the
  same; the tape stops at the first 3D page (step 4).
* `stripv` in `axis3` works on the 20-character number buffer in place
  and does not blank the tail, because `text3` reads one character past
  the end of the string.

### 3D plots (step 4)

* `graph.rs` has `init3` and `curv3`; `viewr.rs` has `set3d`. On the 16
  cases that the NJOY2016 self-check has finished so far, the listing
  and all tapes are the same as NJOY2016.
* In `init3`, `u` and `v` have no initial value when `bx` is 0. The
  port uses 0 (the corpus has no such case).

### Variants, example and coverage (step 5)

* The corpus self-check of NJOY2016 against itself was stopped after 16
  cases (all identical), because each case runs its full chain first
  (about 2 minutes). The other 97 cases were compared with NJOY2016 and
  rustjoy directly, in 4 parallel jobs.
* Corpus: 113 of 113 cases are identical to NJOY2016.
* `tools/make_variants_viewr.py` writes 83 plot files by hand
  (`pre.input` does nothing); all 83 are identical to NJOY2016. A text
  instruction ends at the next shift character, so `#M1<abc#M0<` and
  not `#M1abc#M0`.
* `examples/h2-viewr`: the two COVR plot files of `h2-covr`, drawn by
  VIEWR. The second VIEWR run keeps the dash pattern of the first, so it
  has no first `[] 0 setdash` line.
* gcov line coverage of the corpus and the variants: `viewr.f90`
  670 of 674 lines (99.4%), `graph.f90` 1660 of 1714 lines (96.8%). Not run: the `data truncated` message
  (more than 500,000 values), the `ascalv` step of exactly 2 for a 2D
  axis, the border of `window` (`ibord` is always 0), `vect2`, `poly3`,
  and some argument cases of `axis3` and `grid3` that VIEWR does not use.

### API and Python (step 6)

* `api::viewr(plot, opts)` and `rustjoy.viewr(plot)`: the plot tape
  (text) on unit 20, the PostScript tape on unit 21. A binary tape is
  refused.
* Each call starts as a new program; in a deck, a VIEWR run keeps the
  dash pattern and line width of the run before it (`drawh` saves them).
