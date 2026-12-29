# Performance

The full speed history of rustjoy against NJOY2016 and against earlier
versions of the port. See the [README](../README.md#speed) for the summary.

## All modules against optimised NJOY2016 (fifth round)

This is the current state. The benchmark is rustjoy on **one thread** against
NJOY2016 built with `-O3`. The times with 4 threads are there for information.

`tools/speed.py` runs all the cases of the byte-for-byte comparison, one at a
time. Wall-clock seconds, the sum of the best runs, on one Linux machine with 4
virtual CPUs (Intel Xeon, 2.8 GHz):

| Module | Cases | NJOY2016 `-O3` | rustjoy, 1 thread | Speed-up, 1 thread | (4 threads) | (speed-up, 4 threads) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MODER | 594 | 184 | 24.9 | **7.4x** | 24.7 | 7.5x |
| RECONR | 176 | 616 | 141 | **4.4x** | 82.0 | 7.5x |
| BROADR | 166 | 374 | 199 | **1.9x** | 101 | 3.7x |
| HEATR | 404 | 219 | 79.8 | **2.7x** | 83.4 | 2.6x |
| THERMR | 63 | 488 | 136 | **3.6x** | 59.6 | 8.2x |
| UNRESR | 40 | 13.7 | 5.14 | **2.7x** | 5.10 | 2.7x |
| GASPR | 109 | 91.2 | 25.3 | **3.6x** | 22.0 | 4.2x |
| PURR | 119 | 113 | 80.0 | **1.4x** | 45.4 | 2.5x |
| LEAPR | 72 | 275 | 141 | **1.9x** | 75.4 | 3.6x |
| MIXR | 28 | 66.9 | 8.78 | **7.6x** | 9.84 | 6.8x |
| RESXSR | 16 | 30.8 | 8.22 | **3.8x** | 8.12 | 3.8x |
| MATXSR | 302 | 25.9 | 6.27 | **4.1x** | 6.16 | 4.2x |
| WIMSR | 411 | 4.44 | 2.35 | **1.9x** | 2.33 | 1.9x |
| CCCCR | 641 | 11.1 | 4.61 | **2.4x** | 4.60 | 2.4x |
| DTFR | 33 | 2.59 | 1.04 | **2.5x** | 1.03 | 2.5x |
| GAMINR | 35 | 17.6 | 9.83 | **1.8x** | 9.62 | 1.8x |
| GROUPR | 483 | 125 | 57.0 | **2.2x** | 56.6 | 2.2x |
| POWR | 39 | 0.25 | 0.14 | **1.9x** | 0.14 | 1.9x |
| ERRORR | 327 | 864 | 456 | **1.9x** | 267 | 3.2x |
| COVR | 72 | 16.0 | 4.00 | **4.0x** | 4.02 | 4.0x |
| PLOTR | 46 | 6.71 | 2.18 | **3.1x** | 2.10 | 3.2x |
| VIEWR | 195 | 19.5 | 9.44 | **2.1x** | 9.54 | 2.0x |
| ACER | 519 | 472 | 96.2 | **4.9x** | 95.0 | 5.0x |
| **All** | 4,890 | 4,035 | 1,497 | **2.7x** | 975 | 4.1x |

All the times are from one version of rustjoy and one machine. The older table
was from another processor, on which both programs were about 1.7x faster, so
compare only the speed-ups.

Almost a third of the time of MATXSR is one case (`s_big_a`, 8.6 s with
NJOY2016, 1.5 s with rustjoy): NJOY2016 searches the whole matrix again for
each block, and rustjoy keeps the band positions.

These cases are not in the table:

* 334 cases where the `-O3` build of NJOY2016 crashes (318 Fortran run-time
  errors and 16 segmentation faults; 129 of them are CCCCR cases, 100 WIMSR,
  47 ACER, 42 MATXSR). NJOY2016 then uses about 0.12 s to print the traceback, and rustjoy
  does not print one. Earlier versions of this table had these cases, which
  made the speed-ups of the modules with short cases much too large: WIMSR was
  7.6x, POWR 6.1x and MATXSR 5.2x. In 25 of the 334 cases, only the `-O3`
  build crashes.
* MODER `10_2_a`, whose input NJOY2016 cannot make.

The cases with the smallest gain ran again, in turns with NJOY2016 in random
order. In RECONR `81_1` (Sr-88 of ENDF/B-VIII.1, R-matrix limited resonances,
0.5 s), rustjoy takes the same time as NJOY2016 or up to 2% more on this
processor, although it does 20% fewer instructions. All the others are faster:
the LEAPR cases `coh_4` and `coh_5` and ERRORR `syn_c0_high` by 4% to 10%,
GROUPR `f6_fis` by 3%, and the runs that only start and stop by 5% to 12%.
PURR `19_1`, the smallest gain of the cases of 1 s or more (1.04x), was 1.35x
faster in the second measurement.

The CCCCR cases came last, on the same type of machine: all are faster, by 8%
for the shortest and by 1.9x or more for those of 10 ms or more.

Each run had a new, empty directory. If a run writes over an `output` file that
exists, rustjoy needs about 0.5 ms more on the ext4 file system.

1,206 of the cases came later. The first run of them showed that 23 cases of
ERRORR (unresolved resonance covariances, MF=34) and the Madland-Nix cases of
GROUPR were up to 2x slower than NJOY2016 `-O3`. The gamma functions now
calculate their constants once, the three fluctuation integrals share their
divisors, and small arrays are not cleared for each call.

Before this round, more cases were slower than NJOY2016. The first four rounds
looked at the large cases. A run of all the cases showed that these were slower than NJOY2016 `-O3`:

* short BROADR runs (up to 8x), because work arrays were cleared for each run;
* the resonance covariances of ERRORR (up to 2.6x);
* UNRESR and PURR on one thread;
* GAMINR, the Bragg edges of LEAPR, the MF=6 data of GROUPR, and the
  multilevel Breit-Wigner and R-matrix limited resonances of RECONR;
* very short runs, and runs that read small binary tapes.

What changed (no floating-point operation of a result or its order changes):

* **Values that are the same are kept.** Logarithms, Coulomb functions,
  interpolation weights and Kalbach-Mann factors are often needed again for
  arguments that have the same bits. The result then has the same bits too.
* **Two or four values at a time.** Resonances, quadrature points and spin
  groups that do not depend on each other go through the same operations side
  by side (SSE2, or AVX2 when the processor has it). Each sum still gets its
  terms in the same order. Fused multiply-add is not used, because it changes
  bits.
* **Zeros are skipped.** In GROUPR, most groups of a feed function are zero.
  Their number is found by a search, and they are not added.
* **Searches.** A search in sorted bounds replaces a loop over all the groups.
* **Tapes.** A tape is read in parts, when a run needs them. A module that needs
  only the first lines of a tape does not read the rest.
* **Start.** The Linux programs are linked at a fixed address (`build.rs`). The
  loader does not correct 14,000 addresses at each start (0.15 ms).

The shortest runs only start and stop (about 2 ms). A single measurement of
them scatters by more than the gain. So the two programs ran in turns, 300 to
1,200 times each, on one thread, for the 43 short cases with the smallest gain:
the median of rustjoy is lower in all of them (by 1% to 25%).

Against the `-O0` build, on one thread, one run or the best of two (seconds):

| Case | NJOY2016 `-O0` | rustjoy, 1 thread | Speed-up |
| --- | ---: | ---: | ---: |
| RECONR U-235, JENDL-3.3 (test 17) | 115 | 10.4 | 11.1x |
| RECONR U-235, ENDF/B-VIII.0 (test 65) | 101 | 9.91 | 10.2x |
| RECONR Pu-239 (test 27) | 19.3 | 2.32 | 8.3x |
| BROADR U-235, ENDF/B-VIII.0 (test 65) | 34.7 | 7.84 | 4.4x |
| LEAPR, test 80 | 199 | 60.8 | 3.3x |

To run this again: `tools/speed.py <njoy -O3> <rustjoy> <out.jsonl> <corpus>...`
on a machine where nothing else runs.

## Against three builds of NJOY2016 (first measurement)

This table and the rounds below are older than the table above. Many of their
speed-ups are for 4 threads.

NJOY2016's CMake file sets no compiler flags of its own. With no build
type, gfortran compiles with no optimisation (`-O0`); with
`-DCMAKE_BUILD_TYPE=Release` it uses CMake's `-O3`. The `-O0` build is the
reference for the byte-for-byte checks, because the port copies its
arithmetic exactly (for example, `-O0` calls `__powidf2` for integer
powers). But for speed, the fair baseline is the optimised build, which is
the one that users run.

NJOY2016 commit `ab27c64` built with gfortran 13.3 in three ways: CMake
default (`-O0`), `-DCMAKE_Fortran_FLAGS=-O2`, and
`-DCMAKE_BUILD_TYPE=Release` (`-O3`). One Linux machine with 4 virtual CPUs
(Intel Xeon, 2.1 GHz). Wall-clock seconds, from `tools/compare.py`, one run
of each Fortran build; rustjoy is the best of its 3 runs (one next to each
Fortran build), with 4 threads. The 1-thread column is the best of 2 runs
with `NJOY_THREADS=1`.

| Case | `-O0` | `-O2` | `-O3` | Port, 1 thread | Port, 4 threads | Speed-up vs `-O0` | vs `-O2` | vs `-O3` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RECONR U-235 JENDL-3.3 (test 17, `17_2`) | 92.4 | 40.0 | 43.6 | 15.3 | **5.5** | 16.9x | 7.3x | 8.0x |
| RECONR U-235 ENDF/B-VIII.0 (test 65), binary | 77.1 | 30.1 | 34.0 | 15.3 | **5.4** | 14.2x | 5.5x | 6.3x |
| RECONR same, ASCII | 117.3 | 63.9 | 68.3 | | **12.4** | 9.4x | 5.1x | 5.5x |
| RECONR Pu-239 (test 27), ASCII | 18.0 | 8.7 | 8.1 | 4.2 | **1.8** | 10.2x | 4.9x | 4.6x |
| BROADR U-235 (test 65), binary | 29.3 | 11.4 | 10.0 | 14.1 | **6.0** | 4.9x | 1.9x | 1.7x |
| BROADR same, ASCII | 53.3 | 37.0 | 36.4 | | **12.9** | 4.1x | 2.9x | 2.8x |
| LEAPR test 80 | 165.7 | 118.9 | 109.7 | 43.8 | **21.5** | 7.7x | 5.5x | 5.1x |
| RECONR, all 177 cases | 653 | 313 | 327 | | **73** | 9.0x | 4.3x | 4.5x |
| BROADR, all 108 cases | 378 | 199 | 195 | | **70** | 5.4x | 2.8x | 2.8x |
| LEAPR, all 7 cases | 212 | 148 | 140 | | **32** | 6.7x | 4.6x | 4.4x |

What this shows:

* Optimisation makes NJOY2016 about 2x faster for RECONR and BROADR, and
  about 1.5x faster for LEAPR. `-O2` and `-O3` are within about 15% of each
  other.
* On one thread, the port is 1.9x to 2.8x faster than `-O3` for RECONR and
  LEAPR. BROADR on one thread was about 1.4x **slower** than `-O3`; its
  speed-up came only from the worker threads. The fourth round (below)
  fixes this.
* The `-O2` and `-O3` builds also give the same bytes as `-O0` on all of
  these cases (the 5 RECONR cases that differ are the synthetic
  Adler-Adler and hybrid cases, which need `tools/njoy-sigp5-init.patch`
  with every build). This is not true in general, so the checks still use
  `-O0`.

To run this again: build NJOY2016 three times as above, make the corpora
with `tools/build_corpus.py` (and, for RECONR, `make_variants.py` and
`make_synthetic.py`, as in `tools/run_all.sh`), then for each build run
`COMPARE_SETUP=<-O0 njoy> tools/compare.py <njoy> <rustjoy> <corpus> <work>`.
The times are in `<work>/results.json`.

The rounds below were measured earlier, on a different 4-CPU machine.
They compare each version of the port with the one before it, and the
first round also with NJOY2016 `-O0` only.

## First round: RECONR and BROADR

The port gives the same bytes as before, and is faster:

Wall-clock seconds, best of 2 runs (Fortran: 1 run), on one 4-CPU Linux
machine. "Before" is the previous commit of this port.

| Case | Fortran (gfortran -O0, not optimised) | Port before | Port now, 1 thread | Port now, 4 threads |
| --- | ---: | ---: | ---: | ---: |
| RECONR U-235 ENDF/B-VIII.0 (test 65), binary tapes | 68.0 | 40.0 | 14.5 | **5.8** |
| RECONR same, ASCII tapes | 101.2 | 53.3 | 22.4 | **15.1** |
| RECONR U-235 JENDL-3.3 (test 17) | 81.7 | 45.7 | 14.3 | **6.1** |
| RECONR Pu-239 (test 27), ASCII | 16.3 | 8.9 | 4.4 | **2.2** |
| BROADR U-235 (test 65), binary tapes | 26.4 | 13.5 | 13.4 | **5.6** |
| BROADR same, ASCII tapes | 50.0 | 28.4 | 21.7 | **13.3** |
| BROADR U-235 JENDL-3.3 (test 17) | 19.1 | 7.8 | 7.1 | **3.2** |
| BROADR test 15, ASCII | 15.4 | 6.9 | 6.1 | **2.6** |

Whole corpus (sum over all cases, from `run_all.sh`; 4 threads):

| Corpus | Fortran | Port before | Port now |
| --- | ---: | ---: | ---: |
| RECONR, 177 cases | 576 s | 363 s | **86 s** |
| BROADR, 108 cases | 355 s | 186 s | **75 s** |
| BROADR variants, 58 cases | 34 s | 17 s | **11 s** |

The ASCII cases gain less: reading and writing the text tapes runs on the
main thread.

What changed (none of it changes a floating-point operation or its order):

* **Reich-Moore resonances (`csrmat`).** For each energy, the Fortran scans
  the full resonance list once per J value and channel sign and skips the
  resonances that do not match. The port now builds, once per section, the
  list of resonances that each scan keeps (in the same order) and loops over
  only those. The sums are the same additions in the same order.
* **Fewer allocations:** `sigma` reuses its work arrays (zeroed each call,
  as a new allocation would be); Fortran `I`, `F`, `E` editing and the
  ENDF number reading build their text on the stack. The old routines are
  kept, and `tools/checks/ffmt_check.rs` checks the new ones against them on
  130,997,261 random and edge-case inputs (all identical); `numcheck`
  (against gfortran) is unchanged.
* **Parallel prefetch** (`src/rustjoy/prefetch.rs`). RECONR `resxs` and BROADR
  `broadn` refine an energy grid panel by panel. Worker threads now refine
  the panels ahead of the main program, each with its own copy of the
  data, and keep every cross section they compute. The main program then
  runs the original sequential code unchanged; when it needs a cross
  section, it takes the worker's value if one exists for exactly that
  energy, else it computes it itself. A worker's value is used only if the
  call had no side effect: it wrote nothing, did not stop, and did not use
  state from an earlier call (for example the `csrmat` singular-matrix
  case). State that a call leaves behind is rebuilt before the next real
  call. BROADR's "broadening truncated" message is repeated from the stored
  value. So the output cannot depend on the thread count or timing; the
  check in `run_all.sh` compares 1 thread with 4 threads, byte for byte,
  for every case. The prefetch is used for SLBW, MLBW (0 K), Reich-Moore and
  materials without resolved resonances; the other formats (MLBW with
  temperature, which keeps state between calls; Adler-Adler; hybrid;
  R-matrix limited through SAMMY) run as before.

## Second round: PURR, THERMR, LEAPR and ENDF output

Wall-clock seconds, best of 2 runs, on the same 4-CPU machine. "Before" is
commit `68b70b1` (POWR port); "now" is this version, with 4 threads. The
tapes are identical, byte for byte; only the times in the listing change.

| Case | Before | Now | Speed-up |
| --- | ---: | ---: | ---: |
| `examples/pu241-unresr` (UNRESR, HEATR, PURR) | 15.9 | **4.3** | 3.7x |
| `examples/zrh-thermr` (THERMR, ZrH) | 6.9 | **1.9** | 3.6x |
| THERMR test 25 (3 temperatures) | 73.8 | **7.1** | 10.4x |
| LEAPR test 80 | 43.0 | **16.7** | 2.6x |
| `examples/sn119-purr` | 0.6 | **0.4** | 1.5x |

What changed (again, no floating-point operation or its order changes):

* **PURR.** The ladders of resonances are still drawn one after the other,
  so the random numbers come in the same order. Then the energy points are
  divided into blocks, one block per thread. Each energy point gets the same
  additions in the same order as before (ladder, then temperature, then
  resonance). The cross-section table is now calculated when it is needed,
  and the search in it is the same as in the Fortran.
* **THERMR.** The search in the alpha and beta grids is a binary search when
  the grid increases (else the original loop). In `calcem`, worker threads
  calculate the energies ahead of the main program, for both the
  incoherent (`iform` 0) and the equi-probable angle (`iform` 1) forms. The
  only value that goes from one energy to the next (`jnz`) is returned by
  each worker and checked by the main program. The main program uses a
  worker's result only if the worker wrote nothing and did not stop; else
  it calculates the energy itself.
* **LEAPR (`trans`).** The Fortran can read values that an earlier beta or
  alpha left in the `sb` work array, when `sbfill` fills fewer points than
  the convolution reads. The port now finds first, for each beta, the step
  and the number of points that `sbfill` uses. Then worker threads
  calculate the betas, and each one rebuilds exactly the values that the
  Fortran reads, old values included. At the end of each alpha, the main
  `sb` array is rebuilt to its Fortran state. Small cases (fewer than
  200,000 points) use the original serial code.
* **ENDF output.** The 11-column numbers are now made from exact integer
  arithmetic, with no text on the heap, and each 80-column line is built in
  one buffer. `ffmt_check` compares the new code with the old one on 20
  million extra cases.

## Third round: THERMR, LEAPR and number routines

Best of 2 runs, same machine, 4 threads. "Before" is commit `5c2457b` (the
second round). The tapes are identical, byte for byte.

| Case | Before | Now | Speed-up |
| --- | ---: | ---: | ---: |
| `examples/pu241-unresr` | 4.4 | **4.1** | 1.1x |
| `examples/zrh-thermr` | 2.1 | **1.5** | 1.4x |
| THERMR test 25 (3 temperatures) | 7.2 | **3.4** | 2.1x |
| LEAPR test 80 | 16.9 | **15.3** | 1.1x |
| `examples/sn119-purr` | 0.4 | **0.4** | 1.0x |

What changed (no floating-point operation or its order changes):

* **THERMR `sigl`.** The second pass visits the same midpoints, in the
  same order, as the first pass. The port records the first pass's points
  and uses them again; each one is checked bit for bit, else it is
  calculated again. The alpha interpolation coefficients (`terpq`) are
  calculated once for each S(α,β) cell, and the beta grid index is kept
  while beta does not change.
* **LEAPR `contin`.** The interpolated value for each beta is calculated
  once and used again, not calculated again for each use.
* **`exp` on Linux.** glibc's `exp` only calls `__exp_finite` and returns
  its value unchanged (it only sets `errno`). The port calls
  `__exp_finite` directly, and checks at start-up on 20,000 values that it
  gives the same bits; else it uses `exp`. Other systems use `exp`.
* **Number routines.** `sigfig` finds the power of ten from a table of
  correctly rounded values (it uses the old `log10` method near a power of
  ten), and `nint` rounds with exact integer steps. `ffmt_check` now
  compares the new and old routines on 238,076,439 cases, including
  ±3000 ulps around each power of ten (all identical).

The check in `run_all.sh` compares 1 thread with 4 threads, byte for byte,
for every THERMR, PURR and LEAPR case, and for their variants.

The `rustjoy` command uses one thread (no prefetch); set `NJOY_THREADS=n` for
more. The functions of the library use the number of CPUs. The machine used for the
times above has 4 virtual CPUs that give about 2.7 CPUs of real throughput,
so a machine with more cores gains more.

## Fourth round: BROADR against optimised Fortran

On one thread, BROADR was about 1.3x slower than NJOY2016 `-O3`. A profile
of BROADR test 65 on one thread showed why:

| Part | Port | NJOY2016 `-O3` |
| --- | ---: | ---: |
| `erfc` (with its Chebyshev series) | 3.4 s | 3.3 s |
| `hunky` and `funky` | 1.2 s | 1.1 s |
| `bsigma` main loop | **3.9 s** | **1.3 s** |

What changed (no floating-point operation or its order changes):

* **The loop over reactions in `bsigma`.** For each panel, `bsigma` adds a
  term to each reaction's sum. gfortran `-O3` vectorises this loop (2
  reactions for each instruction). In the port, each 1-based array access
  had its own bounds check, so the compiler could not vectorise it. The
  loop now runs over column slices (`panel_terms`), and it is vectorised.
  Each reaction gets the same operations in the same order, and SIMD add
  and multiply give the same bits as scalar ones (Rust does not use FMA
  unless asked).
* **`erfc` two at a time.** The Chebyshev series in `erfc` is a chain of
  operations that each wait for the one before, so one series cannot use
  the processor fully. `funky` depends only on `aa`, and in the three loops
  of `bsigma` the `aa` of the next interval is known. `funky` now computes
  the series for this interval and the next side by side (`erfc_e2`,
  `csevl2`), and keeps the second value for the next call, matched by the
  bits of `aa`. A value that is not used is simply not taken. `erfc_e` and
  `erfc_e2` share the same code for the branch and the end of the
  calculation. `numcheck_broadr` checks `erfc` against gfortran on
  1,000,152 inputs and now also checks `erfc_e2` against `erfc_e` (about
  4 million pairs, with and without exp(-x*x) given): all identical.

BROADR test 65 (binary tapes), best of 3 runs. Before: the port on one
thread 10.6 s, NJOY2016 `-O3` 8.1 s (1.3x slower). Now, in a later session
when the machine was slower: NJOY2016 `-O0` 34.8 s, `-O3` 12.1 s, the port
on one thread **9.5 s** (1.3x faster than `-O3`) and on 4 threads
**4.5 s** (2.7x faster; it was 1.7x).

All 108 BROADR cases, one session: NJOY2016 `-O3` 262 s, the port 82 s
(3.2x; it was 2.8x). Against `-O0` (492 s) the port is 6.2x faster.

The BROADR corpus (108 cases) and the BROADR variants (58) give the same
bytes as NJOY2016 `-O0` with 1 thread and with 4; so do the ACER corpus
(182) and its variants (198), which also use `erfc`.

Two other places were tried and gave nothing, because the time there goes
to operations that must stay as they are:

* RECONR Reich-Moore (`sigma`, 84% of RECONR test 17): keeping the 12 sums
  in registers did not change the time. Each resonance needs 3 divisions
  and a square root, and these set the speed.
* LEAPR `trans` (test 80): 40% of the time is libm `exp`, and most of the
  rest is one division for each point. A faster `exp` would change bits.


## Peak memory against NJOY2016

Three evaluations of ENDF/B-VIII.1 on one thread: RECONR, BROADR (six
temperatures), HEATR, GASPR, PURR (20 bins, 4 ladders) and six ACER runs. One
run each; the peak RSS is from `/usr/bin/time`.

| | NJOY2016 | rustjoy before | after #51 | now |
| --- | ---: | ---: | ---: | ---: |
| O-16 | 387 MB | | 226 MB | 14 MB |
| Ta-181 | 390 MB | 1427 MB | 615 MB | 23 MB |
| U-235 | 392 MB | 3785 MB | 1736 MB | 91 MB |

The tapes are byte for byte the same. The 87 test decks of NJOY2016 (one
thread) also need less memory than NJOY2016, each by 0.2 MB or more.

* The `rustjoy` command reads and writes a tape in its file, with a buffer of
  64 kB for each unit, and a short list of where the records are. The
  listing also goes to its file a part at a time.
* An array with room that a run does not use takes no memory for that room.
* Between two modules, and in a long one (after 20 ms, then each 50 ms or
  more), the command gives back the memory that is free, and the pages of the
  program. This costs about 1% of the time of a long run. These pages stay
  in the file cache of the system: the RSS is lower, but the memory of the
  computer that is in use is not. The work arrays and the tapes are a real gain.
* Linux loads 64 kB of a program for each small function that a run uses. The
  command divides its code into areas of 16 kB, which limits this. It takes
  0.3 to 0.5 ms at the start.
* Only the `rustjoy` program does the last two steps, because they change the
  whole process. The library, the Python package and its command do not.

All test cases on one thread (5,229 cases of single modules and the 87 test
decks; 5,280 can be compared, because the `-O3` NJOY2016 crashes in 35 and one
has no valid input):

* Memory: the middle run of rustjoy needs less than the one of NJOY2016 in all
  cases (median 76%, highest 98%).
* Time: rustjoy is 2.4 times faster (median). In 348 cases it is slower, by up
  to 0.42 ms. In 332 of these, NJOY2016 needs less than 3 ms: the start of the
  program is most of the time. No case above 12 ms is slower.

`tools/limits.py` compares each module call of the example decks with NJOY2016:
rustjoy must be faster, with 0.5 ms accepted for its start, and use less memory.
The CI runs it on each pull request.

The command uses one thread if `NJOY_THREADS` is not set. Each further thread
needs 0.4 to 2.5 MB more: with 4 threads, 18 of the 87 decks need more memory
than NJOY2016, by up to 6.6 MB.

The functions of the library (`deck::run_deck`, `rustjoy::api` and the Python
package) keep the tapes in memory, up to 512 MB for the process; tapes that go
over this limit move to hidden temporary files (see `docs/guide/memory.md`). `deck::run_deck_keep` frees a tape when its
unit number is on no later card and the caller did not ask for it.

## Recipes against the NIS pipeline of 0.6.0

The NIS processing of one evaluation, as one recipe
([recipes guide](guide/recipes.md)), against the same processing with the functions of 0.6.0: the PREPRO
functions one by one on the main thread, with the NJOY pipeline in a
parallel Python thread (`threads=1`), then the MERGER calls, the MT5 operation
and the PREPRO group operations. The outputs are byte for byte the same.

One Linux machine with 4 virtual CPUs. Wall-clock seconds, the best of 5
runs (3 for U-238 and 1 for U-235) in one process. Peak RSS is the peak of
the process over these runs.

| Evaluation | 0.6.0 | Recipe, `threads=2` | Recipe, `threads=4` | Recipe, `threads=1` |
| --- | ---: | ---: | ---: | ---: |
| Ar-37 TENDL-2023 | 1.08 s, 171 MB | 1.08 s, 145 MB | 1.15 s, 202 MB | 1.55 s, 104 MB |
| Ni-63 ENDF/B-VIII.0 | 0.39 s, 128 MB | 0.37 s, 121 MB | 0.42 s, 190 MB | 0.50 s, 90 MB |
| Fe-56 TENDL-2019 | 3.12 s, 271 MB | 3.14 s, 236 MB | 2.79 s, 244 MB | 4.26 s, 166 MB |
| U-238 JENDL-3.3 | 18.56 s, 558 MB | 17.48 s, 478 MB | 18.14 s, 605 MB | 24.10 s, 328 MB |
| U-235 ENDF/B-VIII.0 (37 MB) | 36.1 s, 1133 MB | 34.5 s, 993 MB | | 57.1 s, 819 MB |

* `threads=2` is the same work as the 0.6.0 pipeline: two branches, one
  thread for each. It is as fast, and its peak memory is lower, because the
  recipe reads the evaluation one time for the two branches and frees each
  tape when no later operation needs it.
* With `threads=4`, each branch gets two threads for its modules. The
  modules then use more memory. The 0.6.0 pipeline with two NJOY threads
  gives 17.9 s and 593 MB on U-238.
* `threads=1` runs the branches one after the other: slower, with the
  lowest peak memory.

**One CPU for each evaluation.** When many evaluations run in parallel,
one process for each CPU, the NJOY thread of the 0.6.0 pipeline gets no free
CPU. The table below shows each process fixed to one CPU (`taskset -c 1`).
"0.6.0, sequential" is the 0.6.0 pipeline with the NJOY operation on the main thread.
Best of 5 runs (3 for U-238, 1 for U-235); the outputs are byte for byte the
same.

| Evaluation | 0.6.0, sequential | 0.6.0, NJOY thread | Recipe, `threads=1` |
| --- | ---: | ---: | ---: |
| Ar-37 TENDL-2023 | 1.66 s, 135 MB | 1.67 s, 154 MB | 1.61 s, 102 MB |
| Ni-63 ENDF/B-VIII.0 | 0.55 s, 97 MB | 0.56 s, 126 MB | 0.53 s, 85 MB |
| Fe-56 TENDL-2019 | 4.30 s, 219 MB | 4.35 s, 264 MB | 4.13 s, 172 MB |
| U-238 JENDL-3.3 | 23.37 s, 492 MB | 23.56 s, 550 MB | 23.65 s, 320 MB |
| U-235 ENDF/B-VIII.0 (37 MB) | 70.45 s, 1063 MB | | 69.10 s, 809 MB |

On one CPU, the recipe is as fast as the 0.6.0 pipeline (from 4% faster to
1% slower) and its peak memory is 12–35% lower.

**Many evaluations in one process.** 25 small evaluations of the NJOY2016
test resources, 4 times, in one process. RSS after each round, in MB:

| | Round 1 | 2 | 3 | 4 | Peak | Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.6.0 | 184 | 229 | 251 | 251 | 422 MB | 169 s |
| Recipe, `threads=2` | 152 | 158 | 161 | 155 | 265 MB | 172 s |
| Recipe, `threads=1` | 95 | 95 | 95 | 95 | 196 MB | 248 s |

The memory does not increase from one run to the next. A first version of
the recipes started a new thread for each branch of each run; with the
glibc allocator, each new thread can get its own memory arena, which keeps
freed memory. The RSS then increased over the runs (133 MB to 274 MB in 6
rounds of 3 evaluations). Now the last branch runs on the thread that calls
`run`, and the RSS is flat.

Two changes made the recipes as fast as the functions:

* An operation reads the header of its output tape (the MAT, the temperatures).
  It read the six numbers of each record, but it needs them only for
  MF1/MT451. Now it reads them only there: a `Select` of a 77 000-record
  tape takes 0.032 s, not 0.057 s (the MERGER itself takes 0.027 s).
* See above: the last branch of a fork runs on the calling thread.
