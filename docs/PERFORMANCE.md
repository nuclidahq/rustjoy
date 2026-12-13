# Performance

The full speed history of rustjoy against NJOY2016 and against earlier
versions of the port. See the [README](../README.md#speed) for the summary.

## First round: RECONR and BROADR

The port gives the same bytes as before, and is faster:

Wall-clock seconds, best of 2 runs (Fortran: 1 run), on one 4-CPU Linux
machine. "Before" is the previous commit of this port.

| Case | Fortran (gfortran -O0) | Port before | Port now, 1 thread | Port now, 4 threads |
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
  check in `run_all.sh` compares 1 thread with the default, byte for byte,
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

The number of threads is the number of CPUs; set `NJOY_THREADS=1` to turn
the prefetch off, or another number to choose it. The machine used for the
times above has 4 virtual CPUs that give about 2.7 CPUs of real throughput,
so a machine with more cores gains more.

