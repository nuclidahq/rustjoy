# Plan: port ERRORR

Status: steps 1 to 6 done; step 7 is next.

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
   `rescon`, `efacphi` to `eabcmat`, `ngchk` (about 4,500 lines).
   (`ngchk` moved to step 2, and `matrixin`, `matrixej` and `cleb` to
   step 4.)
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


### Step 2 (groups and cross sections)

New files: `errorr/grid.rs` (`merge`, `gridd`, `grist`, `lumpmt`,
`uniong`, `egngpn`), `errorr/gendf.rs` (`ngchk`, `colaps`, `rdsig`,
`rdgout`) and `errorr/grpav.rs` (`egnwtf`, `egtwtf`, `egtflx`, `egtsig`,
`epanel`, `grpav`). `ngchk` moved here from step 5, because all cases
with `ngout` not 0 call it before `colaps`. `egngpn` uses
`groupr::gengpn`. The ERRORR weight table `w9` is new; `w1`, `w2` and
`w8` are the GROUPR tables (they are identical).

Result: `tools/prefix_check.py` passes on all 35 cases. Each listing is
identical to NJOY2016 up to the next routine that is not ported:
`covcal` (MF33, MF31 and MF35 cases) or `grpav4` (15_3, 16_2, 46_1,
65_1). `cargo test --release` passes.

Not checked yet: the numbers that `grpav` and `colaps` write to tape 10
and that `ngchk` writes to tape 18. NJOY opens units 10 to 19 as
`status='scratch'`, so these files are not kept. Step 3 checks them
through the output tape, which `covcal` and `covout` make from them.

Fortran behavior that the port keeps:

- Some Fortran buffers are too small for what is read into them. A binary
  `tomend` reads a full record into `c1(6)` or `t(17)` in `ngchk`, a
  binary `contio` of a LIST record goes into `scr(17)` in `colaps`, and
  `egtsig` can read more than `asig(350)`. The Rust buffers have 4,096
  extra words (`SLACK`).
- `colaps` keeps `er` and `ea3` from the previous section; the chi part
  reads these old values.
- `colaps` sets `tempin` from the GENDF tape.
- The `rdgout` local `mtsig0` has no `save` in the Fortran. The port
  keeps its value between calls (as gfortran `-O0` does in practice). The
  two "mt 37 not found" messages in 15_2, 16_1 and 17_1 agree with this.
  Step 3 confirms it on the output tape.

### Step 3 (MF33 and MF31 covariances, and the output tape)

New files: `errorr/covcal.rs` (`covcal`, `sumchk`, `spcint`, `covbin`,
`stand`, `lumpxs`) and `errorr/covout.rs` (`covout`, `sigc`). `covadd`
was done in step 1. `resprp` and `resprx` are ported only for materials
without MF32 (they return at once); with MF32 they stop with "not
ported" (step 5). `rescon`, `musigc`, `fssigc`, `alsigc`, `rdlgnd` and
`rdchi` are stubs for steps 4 and 5.

Result: `tools/compare.py` gives byte-identical results (listing,
terminal output and output tape) for 04_1, 04_2, 05_1 and 15_1 (ASCII
and binary) and 20_1. These cases also check the step 2 numbers on
tapes 10 and 18 (`grpav` in 04_1 and 05_1, `colaps` and `ngchk` in 04_2
and 15_1). The other cases are identical up to the next routine that is
not ported: `resprx` (15_2, 16_1, 17_1, 20_2: MF32, `irespr=1`), `rdchi`
(MF35 cases) or `grpav4` (MF34 cases).

Notes:

- The `mtsig0` decision of step 2 is not tested yet: the "mt 37 not
  found" cases (15_2, 16_1, 17_1) stop in `resprx`. Step 5 checks it
  (done: these cases are now identical).
- `sigc` applies `sigfig` to `un` and `egn` in place, and frees `lump`
  and `lmt`.
- gfortran writes no blanks for an `nx` at the end of a record; the
  `sigc` table headers depend on this.
- Not tested yet (no case reaches it): `stand` (`nstan`), `lumpxs`
  (lumped MTs), mfcov=40, `iread=1`, and the `lb` values that the corpus
  does not use. Step 7 adds variants for them.

### Step 4 (MF34 and MF35)

New file: `errorr/mf3435.rs` (`grpav4`, `egtlgc`, `alsigc`, `musigc`,
`rdlgnd`, `fssigc`, `rdchi`, and `matrixin`, `matrixej` and `cleb`,
which `egtlgc` calls for MF4 with LVT=0). `covout` now has the MF34 parts
(`alp`, `alsig`, `clflx`, the absolute covariances divided by `clflx`).

Result: `tools/compare.py` gives byte-identical results for 29 of the 35
cases: all MF31, MF33 (without MF32), MF34 and MF35 cases (ASCII and
binary) and 20_1. The MF34 cases use both `grpav4` paths: the ENDF tape
with `egtlgc` and `matrixin` (16_2) and the collapse of the GENDF MT251
(15_3, 46_1, 65_1). The other 6 cases (15_2, 16_1, 17_1, 20_2: MF32) are
identical up to `resprx` (step 5). `cargo test --release` passes.

Fortran behavior that the port keeps:

- **Argument aliasing.** `covcal` and `musigc` call
  `rdsig(math,mth,...)`. The dummy argument `mat` is then the endf
  module variable `math`, and `matlst=mat` stores the value of `math`
  after the first `rdgout` call (-1, from its `atend`). So the next
  `rdsig` call reads MF1 again and copies the GENDF material to `nscr2`
  again. Without this, `alsigc` reads the wrong scratch tape ("mf 3 mt 2
  not found") and gets zero cross sections. `rdsig_math` does this.
  `rdlgnd(nscr4,math,mth,...)` and `rdchi(math,...)` also get module
  variables, but they use them only before they read a record, so the
  port passes the values.
- `covout` and `grpav4` set the module variable `mtd` (it is not a
  covout local).
- `alsigc` keeps `mfinit` (initial value 0, so saved): it applies
  `sigfig` to `un` and `egn` only in the first call of the program.
  `egtlgc` keeps its saved locals and the module arrays `nbt` and `jnt`.
  `u1lele` and `plele` are module variables (`covout` frees `plele`).
- `matrixej` computes the whole matrix as the Fortran does, but only
  `t(2,1:10)` leaves the routine. `cleb` uses the gfortran integer power
  `10**nept` (`ipow`, which wraps).

Not tested yet: `egtlgc` with LVT=1 (ENDF-5 style MF4) and the `grpav4`
message for a threshold above the union grid.

### Step 5 (MF32 without SAMMY)

New files: `errorr/mf32.rs` (`resprx`, `rdumrd2`, `rskiprp`, `rpxlc0`,
`rpxlc12`, `rpxlc2`, `rpxunr`, `rpendf`, `rpxgrp`, `resprp`, `rescon`,
and `res_diag`, the covout listing "contribution from resonance
parameters (mf=32)") and `errorr/resfun.rs` (`ggrmat`, `ggmlbw`,
`ssmlbw`, `ssslbw`, `ggunr1`, `efacphi`, `efacts`, `eunfac`, `egnrl`,
`efrobns`, `ethrinv`, `eabcmat`). The 14 arrays `cff` to `utt` are
module fields that `covout` allocates when the material has MF32.
`egtwtf` is now `pub(super)`.

Result: 15_2, 15_2_a, 16_1, 16_1_a and 17_1 (U-238: 10 Reich-Moore
ranges with LCOMP=1 and one unresolved LRF=2 range) are identical, and
the full corpus gives 34 of 35 identical cases. 20_2 (LRF=7) is identical up to
`rpxsamm` (step 6). `cargo test --release` passes.

Fortran behavior that the port keeps:

- `rpxgrp`: the 1000 block uses `y1` and `y2` of the last `j`
  iteration, and the line `gsig(j,ig)=yl*zl+yr*zr/sumde` (the division
  applies to the second term only).
- `rpxlc12` keeps `il`, `il2`, `ipos`, `ilnum`, `eres` and `ajres` from
  one parameter to the next. If no MF2 resonance matches, the error
  message has the text "E:" (the Fortran format has no data item).
  The restore after the scattering-radius perturbation divides `apl` by
  `1+dap3` (it does not subtract `dap3`).
- `rescon` and the covout listing test `uee` with `irpc` (not `iupc`).
- `iest` and `ieed` are `resprx` locals without an initial value: the
  port declares them outside the range loop.
- The work arrays keep the Fortran sizes (`sens(4,7000,2501)`,
  `cov(7000,7000)`). The zero pages that are not used cost no memory.
- The "resonance parameter loop done" and "sensitivity calculation"
  messages contain the time; `tools/compare.py` masks it.

Not tested yet (no case reaches it): `rpxlc0` (LCOMP=0), `rpxlc2`
(LCOMP=2), the Breit-Wigner routines (`ggmlbw`, `ssmlbw`, `ssslbw`),
`resprp` (`irespr=0`), `isr=1` and `isru` (scattering-radius
uncertainty) and `nlrs>0`.
Step 7 adds variants for them.

### Step 6 (MF32 LRF=7, SAMMY)

New file: `errorr/rpxsamm.rs` (`rpxsamm`, with the four covariance
formats LRF=3/7 and LCOMP=1/2). `crr(ngn,ngn,nmt,nmt)` is a flat module
field that `covout` frees. `resprx` gets `csig` from `covout`, and the
`rescon` SAMMY branch adds `crr`. In `samm.rs`, `Want_Partial_Derivs`
code is ported: `babb`, `setqri`, `settri` (angle-integrated part only),
`derres`, `derext`, and the guarded parts of `betset`, `abpart`,
`crosss`, `cssammy` and `ppsammy`. The arrays `br`, `bi`, `pr`, `pii`,
`deriv`, `dsigma`, `upr`, `upi`, `tr`, `ti` and `tx` are allocated only
when the flag is set.

Result: the full corpus gives 35 of 35 identical cases (20_2 is now
identical). An extra case (Mo-95 ENDF/B-VIII beta, MF32 LRF=7 LCOMP=2,
reconr/broadr/groupr then errorr) is identical. RECONR on the four test
files with LRF=7 (cl35rml, Ca-40, Sr-88, Mo-95) is identical, so the
RECONR output does not change. `cargo test --release` passes.

Fortran behavior that the port keeps:

- `rpxsamm` sets the module variable `ier` to 1, and `ier` is the DO
  variable of the `resprx` range loop. `resprx` counts the trips and
  increments `self.ier` after each trip.
- `betset`: `dp` and `drho` are locals that keep their values from one
  resonance to the next. The R-external block loops to `ngroupm(ires)`,
  with `ires` left from the last DO loop.
- `crosss` adds only the resonance part (`npr` columns) of `deriv` to
  `dsigma`; the R-external columns from `derext` are not added.
- `sigs` columns above `nmtres+2` are not zeroed in the Fortran; the
  port zeros them. If no `ek` interval holds the energy (`k=0`), the
  Fortran reads `akxy` outside the array; the port uses zero. `rescon`
  reads `crr` without a bounds check; the port uses zero outside it.

Not tested yet: LRF=3 with SAMMY (`rpxsamm` LCOMP=1 and 2), LRF=7
LCOMP=1, and `derext` (R-external parameters). Step 7 adds variants.
