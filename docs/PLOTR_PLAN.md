# Plan: port PLOTR

Status: steps 1 to 6 done.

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

### ENDF and PENDF 2D plots (step 2)

* The main routine is a loop over the Fortran labels (`110`, `320`,
  `321`, `335`, `360` to `390`, `610`, `700`, ...), so the `go to`
  order is the same. The saved variables of `getz`, `gety4` and `gety6`
  are fields of `Plotr`.
* `getz` is the same as `gety` of MIXR (one set of pointers per tape,
  up to 10 tapes). As in the Fortran, the return at the end of the last
  page does not save the pointers.
* `gety6` uses `ylast` from the call before, but the Fortran does not
  save it. With gfortran -O0 it keeps its stack value, so the port
  saves it.
* `fixl7` (MF6 law 7) is not reachable: when `lf=7`, the main routine
  sets `mmf=1` and reads the curve with `gety1`. The port keeps it.
* `rname`: the table has 415 names. In the Fortran, a name in double
  quotes keeps both apostrophes (`(n,n''f)`). For `iverf<6`, MT443 is
  "damage" and MT444 is "kerma" (swapped, as in the Fortran).
* The `ascale` of the vertical rescale is `ascalv` of VIEWR (the same
  code).
* Single precision constants: `1.e3` (the `jnoth` test) and `.01` (the
  MF7 temperature test at label 1440).
* Results: corpus 12_1 is identical. In 06_1 only the 3D plots differ
  (step 4). Hand cases, all identical to NJOY2016:
  * Be-9 ENDF/B-VIII.0, automatic reaction loop over all MF3 sections
    (18 plots, with the low-energy passes of `jnoth`).
  * U-235 MF5 (fission spectrum at the second incident energy), Ni-61
    MF15 with a tag, Be-9 MF4 P1 and P2 coefficients (`gety4`).
  * Ni-61 MF6 law 1 (`gety6`, two secondary energies), Be-9 MF6 law 7
    (`mmf=1`).
  * H in H2O MF7: S against alpha (`nkh` 1 and 2) and S against beta
    (label 1440, `nkh=3`).
  * Fe-56 JEFF-3.3 and TENDL-2019: percent difference (MT102) and ratio
    (MT16) of two tapes (`getz`).
  * Ag-109 ENDF/B-VII.1 and VIII.0: automatic ratio loop over all MF3
    sections (75 plots), with the alignment of the two tapes and a
    fixed vertical scale (`iyauto`).

### GENDF 2D plots (step 3)

* Labels 400 to 495 are one block of the label loop. The second tape
  (percent difference and ratio, `|ntp|>20`) is read after the first
  one in the same array, as in the Fortran.
* As in the Fortran, `n` is not reset for a GENDF curve: a group with a
  zero value does not change it, so it can keep the value of the curve
  before. `sigig` (the group cross section of an MF6 spectrum) keeps
  its value from the curve before when no MF3 record sets it.
* The "3desired mat and temp not found" message gives `matd`, not
  `matd2`, as in the Fortran.
* Hand case (Ni-61, RECONR and two GROUPR runs with weight functions 3
  and 5, two sigma-zero values), identical to NJOY2016: MF3 total at
  both sigma-zero values, flux per unit lethargy (`nth=0`), a
  self-shielding factor (`ntp=-2`), percent difference and ratio of the
  two tapes (`ntp` 21, 42, -22 and -42) and an MF6 elastic spectrum
  (`nth=20`). Corpus and the hand cases of step 2 are still the same.

### 3D plots (step 4)

* `ad3d`, `ed3d` and `gg3d` take the plot frame (axes, titles, labels,
  viewpoint and window) from the main routine in one struct and give
  back the values they change (`t2` of an automatic plot, the labels,
  and in `gg3d` the axes and `jtype`).
* The viewpoint line of `ed3d` has no `/` at the end, and it gives `x3`
  with its sign; `ad3d` and `gg3d` write `-x3`. As in the Fortran.
* `gg3d` writes only the frame of the plot, not the matrix (the data
  part of the Fortran is not finished).
* `ed3d` of MF6 law 7 converts each incident energy with `fixl7` into
  the start of `aa`; the plot data starts at word 6001.
* `intmu` of `ad3d` is not set for MF6 tabulated angular data; the port
  keeps the value of the call before (0 at the start).
* An MF4 section with isotropic data (`LTT=0`) has no TAB2. `ad3d` then
  reads the SEND record as a TAB2, finds no energies, and `tosend`
  skips the next section. The Fortran writes the plot with `nmax` and
  `ey3` of the call before (unset stack values, for example
  `1.0610-314`). The port writes no energies. So a variant must not
  plot an isotropic MF4 section in 3D (B-10 and U-235 of ENDF/B-VIII.0
  have them; Kr-83 has none).
* Results: both corpus cases are identical. Hand cases, all identical
  to NJOY2016:
  * Al-27 MF4 `LTT=2` (tabulated) with an energy range, Fe-56 MF4
    `LTT=3` with a new viewpoint, B-10 MF6 law 2 (MT700).
  * Ni-61 MF6 law 1 (log axes), Ni-61 MF6 law 3 ("no distribution"
    message), Be-9 MF6 law 7 (`fixl7`), U-235 MF5.
  * Kr-83 automatic loop over all MF4 sections (21 plots, with the
    "grid thinned" messages).
  * Ni-61 GENDF MF6 elastic matrix on two tapes (`gg3d`, log and linear
    axes).

### Variants and coverage (step 5)

* `tools/make_variants_plotr.py` writes 44 cases (the hand cases of
  steps 2 to 4 and new ones). All are identical to NJOY2016, and so are
  the 2 corpus cases.
* The Fortran limits that the variants keep away from (each gives
  bytes that come from memory that is not set, an endless loop or a
  runtime error in NJOY2016):
  * input data as the first curve of a run, or after an automatic
    curve (`iauto` is not set);
  * a 3D plot of an isotropic MF4 section (see step 4);
  * a percent or ratio plot with both curves on one tape: the Fortran
    reads both from one unit and stops with "illegal TAB1";
  * a 3D GENDF plot of a matrix that is not on the tape: the Fortran
    reads past the end of the tape (gfortran "End of file").
* The second "error in axis input" test for card 7 (`nz>2` with
  `rstep=0`) can not be true.
* The resonance-range pages of the automatic loop (labels after 335
  that use `ee1` and `ee2`) do not run: the first pass jumps back to
  label 320, which sets `ee1` and `ee2` to zero again.
* gcov line coverage of `plotr.f90` on the 46 cases: 1,647 of 1,782
  executable lines (92.4%). What is not run, apart from the two items
  above: records that go on over more than one `moreio` read in some
  paths, the "storage exceeded" exits, the "energy range truncated"
  messages, the "too many groups" exits of `gg3d`, a second GENDF tape
  with another material before the one asked for, the "desired gendf
  matrix not found" exit (see above), and some cases of `ascale`.
* Example deck `examples/b10-plotr` (MODER, RECONR, BROADR, PLOTR and
  VIEWR): ENDF and 600 K PENDF curves of B-10 with a legend, a ratio
  plot and a 3D MF4 plot. Its results are the same as NJOY2016.

### API and Python (step 6)

* `api::plotr(tapes, &PlotrOpts, opts)` and `rustjoy.plotr(tapes,
  curves=[...])`: the input tapes go on units 20, 21, ... (text or
  binary), and a curve names its tape by index. The plot tape (text)
  is on the unit after the last input tape. The function writes cards
  0 to 11 and the input data, and ends the run with `99/`.
* `PlotrOpts::check` refuses, before the run, the Fortran limits of
  step 5 (input data first or after an automatic curve, a percent or
  ratio plot with both curves on one tape), a missing or extra second
  curve, a legend or tag that the axes do not ask for, a 3D view on 2D
  axes, more than one curve on 3D axes, text longer than 60
  characters, and values out of range. Python raises `ValueError`.
* Tests: the b10-plotr example as function calls gives the reference
  tapes (Rust and Python); a deck of input data and a binary PENDF
  tape is the same as the deck run by NJOY2016; the argument checks.
