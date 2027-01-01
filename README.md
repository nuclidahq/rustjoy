<p align="center">
  <img src="https://raw.githubusercontent.com/nuclidahq/rustjoy/main/docs/assets/logo.svg" alt="rustjoy" width="460">
</p>

<p align="center">
  <b>The NJOY2016 nuclear data processing code, rewritten in Rust.</b><br>
  Same input decks. Same output, byte for byte. 2.7× faster on one thread.
</p>

<p align="center">
  <a href="https://pypi.org/project/rustjoy/"><img src="https://img.shields.io/pypi/v/rustjoy?color=e05d1f&label=pypi" alt="PyPI"></a>
  <a href="https://crates.io/crates/rustjoy"><img src="https://img.shields.io/crates/v/rustjoy?label=crates.io" alt="crates.io"></a>
  <a href="https://docs.rs/rustjoy"><img src="https://img.shields.io/docsrs/rustjoy?label=docs.rs" alt="docs.rs"></a>
  <a href="https://github.com/nuclidahq/rustjoy/actions/workflows/ci.yml"><img src="https://github.com/nuclidahq/rustjoy/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://github.com/nuclidahq/rustjoy/releases"><img src="https://img.shields.io/github/v/release/nuclidahq/rustjoy?label=binaries" alt="Release"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT%20%2B%20NJOY2016-blue" alt="License"></a>
</p>

---

## What is rustjoy?

**rustjoy** is a Rust port of [NJOY2016](https://github.com/njoy/NJOY2016)
(version 2016.80, commit `ab27c64`), the standard code that turns evaluated
nuclear data (ENDF files) into data for reactor physics, shielding and Monte
Carlo transport codes: pointwise and Doppler-broadened cross sections,
heating and damage, thermal scattering, unresolved-resonance probability
tables, multigroup libraries, covariances, plots and **ACE files for MCNP**.

It is a **drop-in replacement for NJOY**: give it your existing NJOY input
deck and tapes, and it writes the same tapes and the same listing, byte for
byte.

**All 23 modules are ported**, each in full:

`MODER` · `RECONR` · `BROADR` · `HEATR` · `THERMR` · `UNRESR` · `GASPR` ·
`PURR` · `LEAPR` · `MIXR` · `RESXSR` · `MATXSR` · `WIMSR` · `CCCCR` · `DTFR` ·
`GAMINR` · `GROUPR` · `POWR` · `ERRORR` · `COVR` · `PLOTR` · `VIEWR` · `ACER`

### Why rewrite NJOY in Rust?

NJOY2016 is trusted and well tested, and we wanted to keep exactly that. But
it is a large Fortran program that is hard to build, embed and speed up.
rustjoy keeps the results and changes the rest:

* ⚡ **Faster.** On one thread, 2.7× faster than an optimised NJOY2016 build
  in total over [4,890 cases](#speed). One of them takes the same time, and all
  the others are faster. More threads make it faster still, and never change a
  single output byte.
* 📦 **Easy to install.** `pip install rustjoy` gives ready-made wheels for
  Linux, macOS and Windows. You do not need a Fortran compiler.
* 🐍 **A library, not only a program.** Join operations with `|` in Python or
  Rust: data in, data out, no files, no input decks, no MAT numbers. The
  order of the operations is checked before a module runs. Modules run without
  the Python GIL, so you can run many at the same time.
* 🛡️ **Safer.** The comparison with NJOY2016 found places where the
  Fortran reads memory that is not set or writes past an array. In rustjoy,
  every array access is checked, and these places are listed under
  [Known limits](#known-limits).
* ✅ **Proven equal.** More than 2,700 cases give the same bytes as
  NJOY2016 (see [below](#a-drop-in-replacement-for-njoy)).

---

## Quick start

### Python

```bash
pip install rustjoy
```

```python
from rustjoy import Evaluation
from rustjoy.operations import Reconstruct, Broaden, Heating, GroupAverage

sn119 = Evaluation.from_file("n-050_Sn_119-ENDF8.0.endf")
pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6]) | Heating(kerma=["elastic", "capture"])
pendf.to_file("sn119.pendf")

# A pipeline is a value: check it first, then run it.
pipeline = Reconstruct(tolerance=0.001) | Broaden(temperatures=[293.6]) | GroupAverage(groups="vitamin-j-175")
print(pipeline.check(sn119))   # the warnings; no module runs
gendf = pipeline(sn119)
```

Each operation is one NJOY module, with names that tell what it does:

| Operation | NJOY | Input | Output |
| --- | --- | --- | --- |
| `Reconstruct` | RECONR | Evaluation | Pointwise |
| `Broaden` | BROADR | Pointwise | Pointwise |
| `Unresolved` | UNRESR | Pointwise | Pointwise |
| `ProbabilityTables` | PURR | Pointwise | Pointwise |
| `Heating` | HEATR | Pointwise | Pointwise |
| `GasProduction` | GASPR | Pointwise | Pointwise |
| `Thermal` | THERMR | Pointwise | Pointwise |
| `GroupAverage` | GROUPR | Pointwise | Groupwise |
| `PhotonGroupAverage` | GAMINR | Pointwise (photon) | Groupwise |
| `DtfTables` | DTFR | Groupwise | Product |
| `PowrLibrary` | POWR | Groupwise | Product |

`mix` (MIXR), `resxs` (RESXSR) and `scattering_law` (LEAPR) are functions,
because they take more than one input, or none. A bad setting is a
`SettingError` when you make the operation; an operation in the wrong order is a
`PipelineError` before the first module runs; an error in a module raises
`NjoyError`, with the operation, the listing and the terminal output. Hooks
(`hooks.progress`, `hooks.log`, `hooks.write_each`) and `Tap` let you see
the data between operations.

#### Recipes: NJOY and PREPRO together

`&` makes a fork (the branches run at the same time, in Rust threads) and
`Merger` joins the branches. A full processing chain is one expression,
and the data stays in Rust from the first operation to the last:

```python
from rustjoy import Evaluation, hooks
from rustjoy.operations import *

pointwise = (Linear(tolerance=1e-4)
             | Recent(tolerance_table=TOLERANCES, ranges=ALL)
             | Sigma1(temperature=293.6, tolerance_table=TOLERANCES))
activated = (Keep() & Sixpak()) | Merger(MERGE_PREPRO) | Activate()
heating = (Reconstruct(tolerance=0.001) | Broaden(temperatures=[293.6]) | Unresolved()
           | Heating(kerma=["elastic", "nonelastic", "fission", "disappearance"], local_photons=True)
           | Heating(kerma=["photon", "kinematic", "damage"], local_photons=True)
           | GasProduction() | Select(MERGE_NJOY))
recipe = (((pointwise | activated) & heating)
          | Merger(MERGE_BOTH) | Select(MERGE_SELECT) | Operation(add_mt5) | Select(MERGE_FINAL)
          | Fixup(reconstruct_mode=1) | Dictin() | Groupie(group_bounds=bounds))

print(recipe.describe())        # the tree, with the branches
product = Evaluation.from_file("n-028_Ni_063.endf") | recipe
product = recipe.run(evaluation, hooks=[hooks.progress()], threads=4)
```

`Keep()` gives its input on (a reference, not a copy), `Select` is a
`Merger` of one tape, `Sixpak` gives `None` when there is no MF=6 data (a
`Merger` skips it), and `Operation(function)` puts a Python function in the
recipe. Mistakes, such as a tuple into an operation that takes one tape, are
errors when you make the recipe. See the
[recipes guide](docs/guide/recipes.md).

The NJOY functions of rustjoy 0.3 (`reconr`, `broadr`, ...: tapes in, tapes
out, NJOY card values) are still in `rustjoy.njoy`. To keep 0.3 code, change
`import rustjoy` to `from rustjoy import njoy as rustjoy`.

### Command line: use it like `njoy`

The Python package has the `rustjoy` command, so you do not need a compiler:

```bash
pip install rustjoy
```

Or download a binary for Linux, macOS or Windows from the
[releases page](https://github.com/nuclidahq/rustjoy/releases), or build it
with Cargo (these two also have `prustpro`):

```bash
cargo install rustjoy
```

With [cargo-binstall](https://github.com/cargo-bins/cargo-binstall), Cargo
installs the release binaries and does not compile:

```bash
cargo binstall rustjoy
```

Then run your NJOY input deck as before. The deck comes from standard input,
the listing goes to `output`, and the tapes are `tapeNN` files:

```bash
rustjoy < input
```

`NJOY_THREADS=n` sets the number of threads (default: 1). More threads can
be faster, but each needs more memory. The output is the same for any value. A
deck can use all the 23 modules of NJOY2016.

Programs that run NJOY by its deck can run `rustjoy` in its place, for example
OpenMC:

```python
import openmc.data

openmc.data.njoy.make_ace("n-026_Fe_056.endf", njoy_exec="rustjoy")
```

[`examples/`](examples) has 20 ready-to-run input decks with their ENDF files.

### Rust library

```bash
cargo add rustjoy
```

```rust
use rustjoy::flow::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let sn119 = Evaluation::from_file("n-050_Sn_119-ENDF8.0.endf")?;

    let pipeline = Reconstruct::default() | Broaden::new([293.6]) | Heating::new([Kerma::Elastic, Kerma::Capture]);
    let pendf = pipeline.run(&sn119)?;

    pendf.to_file("sn119.pendf")?;
    Ok(())
}
```

The operations are the same as in Python. An operation that cannot take the data of
the operation before it (for example a `DtfTables` operation just after
`Reconstruct`) does not compile. The NJOY functions of 0.3 are in `rustjoy::api`.

### Build from source

```bash
git clone https://github.com/nuclidahq/rustjoy && cd rustjoy
cargo build --release              # the program: target/release/rustjoy
cd python && pip install maturin && maturin develop --release   # the Python package
```

For the same bytes on every platform, build with `--features pure-libm`
(see [Same results on every platform](#same-results-on-every-platform)).

---

## A drop-in replacement for NJOY

rustjoy is not "close to" NJOY2016. It gives **the same bytes**. For each
case, both programs run the same input deck, and we compare every tape, the
listing file, standard output and the exit status. Only the bytes that also
change between two runs of NJOY2016 itself (dates, CPU times) are masked.

The cases are every call of each module in the NJOY2016 test suite (in
binary and ASCII tape form), plus extra variants that we wrote to reach the
options, data formats and error exits that the test suite does not use.

| Module | NJOY2016 test suite | Extra variants | Identical | Fortran lines run |
| --- | ---: | ---: | :---: | ---: |
| MODER  | 286 | 308 | ✅ 594 / 594 | 97.5% |
| RECONR | 144 | 27  | ✅ 171 / 171 | 90.4% |
| BROADR | 108 | 51  | ✅ 159 / 159 | 94.5% |
| HEATR  | 27  | 377 | ✅ 404 / 404 | 94.2% |
| THERMR | 30  | 33  | ✅ 63 / 63   | 92.1% |
| UNRESR | 10  | 30  | ✅ 40 / 40   | 94.3% |
| GASPR  | 9   | 100 | ✅ 109 / 109 | 98.2% |
| PURR   | 27  | 93  | ✅ 120 / 120 | 94.8% |
| LEAPR  | 7   | 66  | ✅ 73 / 73   | 97.6% |
| MIXR   | –   | 28  | ✅ 28 / 28   | 99.4% |
| RESXSR | –   | 18  | ✅ 18 / 18   | 99.5% |
| MATXSR | 3   | 341 | ✅ 344 / 344 | 92.8% |
| WIMSR  | 2   | 509 | ✅ 511 / 511 | 99.3% |
| CCCCR  | 2   | 772 | ✅ 774 / 774 | 97.3% |
| DTFR   | 1   | 32  | ✅ 33 / 33   | 98.9% |
| GAMINR | 3   | 33  | ✅ 36 / 36   | 99.0% |
| GROUPR | 48  | 436 | ✅ 484 / 484 | 96.0% |
| POWR   | –   | 44  | ✅ 44 / 44   | 88.0% |
| ERRORR | 35  | 294 | ✅ 329 / 329 | 92.0% |
| COVR   | 27  | 46  | ✅ 73 / 73   | 94.1% |
| PLOTR  | 2   | 44  | ✅ 46 / 46   | 92.4% |
| VIEWR  | 113 | 83  | ✅ 196 / 196 | 99.4% |
| ACER   | 182 | 384 | ✅ 566 / 566 | 87.4% |
| Text that is not ASCII, all modules | – | 417 | ✅ 417 / 417 | |
| **Total** | **1,066** | **4,566** | **✅ 5,632 / 5,632** | |

"–": no NJOY2016 test calls this module. Not in the totals: 6 RECONR cases
with made-up Adler-Adler and hybrid data, where NJOY2016 reads an unset
value (identical once that one line is fixed), and 13 POWR lib=3 cases
checked against a patched NJOY2016, because stock NJOY2016 cannot run them.
Both are explained in [docs/VALIDATION.md](docs/VALIDATION.md).

"Fortran lines run" is the gcov line coverage of the Fortran module over all its cases: it shows how much
of NJOY2016 the comparison really tests.

The numeric kernels (number formatting, `erfc`, ENDF number reading, and
more) are also checked against gfortran and the earlier code on more than 240 million inputs, and
every multithreaded module is checked to give the same bytes with 1 thread
and with 4.

The full results for each module, with what is not covered and the
NJOY2016 behaviour that was found and copied, are in
[docs/VALIDATION.md](docs/VALIDATION.md). [How equivalence is
checked](#how-equivalence-is-checked) describes the method.

---

## Speed

<p align="center">
  <img src="https://raw.githubusercontent.com/nuclidahq/rustjoy/main/docs/assets/speedup.svg" alt="On one thread, each rustjoy module is 1.4 to 7.6 times faster than an optimised NJOY2016 build" width="720">
</p>

The benchmark is rustjoy on **one thread** against NJOY2016 built with `-O3`:

| Case | NJOY2016 `-O3` | rustjoy, 1 thread | Speed-up | (rustjoy, 4 threads) |
| --- | ---: | ---: | ---: | ---: |
| RECONR U-235, JENDL-3.3 (test 17) | 79.7 s | **17.3 s** | **4.6×** | 7.1 s |
| RECONR U-235, ENDF/B-VIII.0 (test 65) | 71.3 s | **13.9 s** | **5.1×** | 5.6 s |
| RECONR Pu-239 (test 27) | 10.5 s | **3.6 s** | **3.0×** | 1.5 s |
| LEAPR, test 80 | 209 s | **107 s** | **1.9×** | 48.0 s |
| BROADR U-235, ENDF/B-VIII.0 (test 65) | 18.7 s | **12.4 s** | **1.5×** | 6.5 s |
| **All 23 modules, 4,890 cases** | 4,035 s | **1,497 s** | **2.7×** | 975 s |

Wall-clock time on one Linux machine (the best run of each program). NJOY2016
is the Release build (`cmake -DCMAKE_BUILD_TYPE=Release`, gfortran 13 `-O3`).
The cases are those of the byte-for-byte comparison, the small ones too, but
without the 334 cases where NJOY2016 stops with a Fortran run-time error: it
then uses most of its time to print the traceback. With 4 threads on 4 virtual
CPUs, the total is 4.1× faster than NJOY2016.

On one thread:

* 435 cases of 1 s or more: all are faster. The smallest gain is 1.04×, and
  half of them are more than 3.4× faster.
* 2,957 cases of 10 ms or more: all are faster but one. RECONR for Sr-88 of
  ENDF/B-VIII.1 (0.5 s) takes the same time, within 2%.
* 1,933 shorter cases, of which many only start and stop with an error message
  (about 2 ms): faster, by a few per cent for the shortest.

NJOY2016's own CMake default build has no optimisation (`-O0`). That build
is the reference for the byte-for-byte checks, because rustjoy copies its
arithmetic exactly. Against it, rustjoy on one thread is 3× to 11× faster on
the five single cases of the table. See
[docs/PERFORMANCE.md](docs/PERFORMANCE.md) for each module.

The speed comes from work that does not change a floating-point operation of
a result or its order: better data structures, fewer memory allocations,
values that are kept instead of calculated again, independent sums side by
side, and worker threads that calculate ahead of the main program. The output
cannot depend on the number of threads.

---

## Tests

`tests/examples.rs` runs each deck in `examples/` with rustjoy and
compares the results with NJOY2016 byte for byte: the exit status,
standard output, the listing `output` and every tape that the deck writes.

```bash
cargo test --release
```

This needs no Fortran: it compares with the NJOY2016 results stored in
`examples/*/reference.txt` (a SHA-256 checksum of each output file). The
references were made with NJOY2016 commit `ab27c64`, built with its CMake
defaults (gfortran -O0) on Linux x86-64. On another platform, a different
libm can change the last bit of some results (but see
[Same results on every platform](#same-results-on-every-platform)).

To run NJOY2016 on the same decks and compare the files directly (a
difference is then shown with the first line that differs), give the path
to an `njoy` program:

```bash
NJOY=/path/to/njoy cargo test --release --test examples
```

On macOS (or another platform), build NJOY2016 there and compare with it
only: `RUSTJOY_LIVE_ONLY=1` skips the stored Linux checksums.

```bash
NJOY=/path/to/njoy RUSTJOY_LIVE_ONLY=1 cargo test --release --test examples
```

### Same results on every platform

The default build calls the system libm for `exp`, `log`, `pow`, `sin`,
`atan` and the other math functions, as gfortran does. That keeps Linux
x86-64 byte for byte the same as NJOY2016, but on macOS or Windows a
different libm can change the last bit of some results.

With the `pure-libm` feature, the math functions come from the pure-Rust
[`libm`](https://crates.io/crates/libm) crate (a port of musl's libm). The
results are then the same on every platform:

```bash
cargo build --release --features pure-libm
cargo test --release --features pure-libm
cd python && maturin develop --release --features pure-libm   # rustjoy.PURE_LIBM is True
```

The `libm` crate does not always give the same last bit as glibc, so
`pure-libm` results are not always byte for byte the same as NJOY2016's.
Of the 16 example decks, 14 give the NJOY2016 results. Two
(`pu241-unresr` and `zrh-thermr`) give different bytes in some tapes. Their
`pure-libm` checksums are stored in `examples/NAME/reference-pure-libm.txt`.
With `--features pure-libm`, the tests use that file when it exists, and
`reference.txt` when it does not. CI checks that Linux, macOS and Windows
(x86-64 and ARM) all give these checksums. To write the files again after a
change that is meant to change the results:

```bash
RUSTJOY_UPDATE_PURE_LIBM_REFERENCES=1 cargo test --release --features pure-libm --test examples
```

The release binaries and the Python wheels use the default build.

### Library tests

The library has its own tests, in three groups:

* **Unit tests** check one part of the API at a time (`|`, the pipeline,
  the checks, hooks, formats), with small made-up tapes in memory. They
  need no ENDF file and run no NJOY module, so they take less than a
  second:

  ```bash
  cargo test --release --lib flow::
  python -m pytest python/tests/unit
  ```

* **Integration tests** run the operations on real ENDF files
  (`tests/flow.rs` and `python/tests/integration/`).
* **Example tests**: `python/tests/examples/` has one Python file for
  each of the 20 decks (`test_NAME.py` for `examples/NAME/input`). Each
  file does the work of its deck with the Python operations and compares the
  files with the same NJOY2016 checksums. The docs page "Validation of the
  examples" tells where an operation is not byte for byte the same as an NJOY
  deck, and why.

  ```bash
  python -m pytest python/tests/examples
  ```

### Continuous integration

* `.github/workflows/ci.yml` runs on each push and pull request. On Linux
  x86-64, it builds the port, runs the examples against the stored results
  (with one thread and with 4 threads) and runs `ffmt_check`. It also checks
  that rustjoy is faster than optimised NJOY2016 and uses less memory
  (`tools/limits.py`), and runs the tests with a program that checks itself
  (`--profile checked`). On
  macOS (Apple silicon), it builds NJOY2016 with gfortran and compares the
  examples with it directly. With `--features pure-libm`, it runs all the
  tests on Linux, macOS and Windows (x86-64 and ARM) against the same stored
  checksums.
* `.github/workflows/equivalence.yml` runs the full comparison with
  NJOY2016, one job per module, with `tools/ci_module.sh`. It takes hours,
  so it runs once a week, or by hand from the Actions tab (you can give a
  list of modules). The script also runs locally:
  `tools/ci_module.sh thermr /path/to/njoy2016 /new/work/dir`.
* `.github/workflows/python.yml` builds the Python wheels for Linux
  (x86-64, arm64), macOS (arm64, x86-64) and Windows (x86-64) and a source
  distribution, runs the Python tests with each and keeps them as workflow
  artifacts. On a version tag it uploads them to PyPI (Trusted Publishing;
  the tag must match the version in `python/Cargo.toml`).

The debug build (`cargo test`) gives the same results, but it is about
six times slower. After a test passes, its work directory in `target/tmp` is
removed; after a failure, it is kept for inspection.

## How equivalence is checked

The example tests above are a small, quick check. The full check below
runs thousands of cases made from the NJOY2016 test suite.

1. **Reference corpus** (`tools/build_corpus.py`): every RECONR call in the
   NJOY2016 test suite (72 calls) becomes a case, in two forms: the original
   binary-tape form (input made by Fortran `moder`) and an ASCII form that
   reads the ENDF file directly. 144 cases.
2. **Variants** (`tools/make_variants.py`): 3 extra decks for each of 9
   materials chosen to cover SLBW, MLBW, Reich-Moore, R-matrix limited,
   unresolved case A and no-resonance data: looser tolerance; 293.6 K
   (Doppler code, or the "not coded for temperature" error exits); tight
   tolerance with `errmax`/`errint`, 2 descriptive cards and 5 user grid
   points.
3. **Synthetic data** (`tools/make_synthetic.py`): the MF2 of Pu-241 is
   replaced by made-up Adler-Adler (LI = 5, 6, 7; 0 K and Doppler) and
   hybrid R-function data (0 K, and the temperature error exit).
4. **BROADR corpus** (`tools/build_corpus.py --module broadr`): every BROADR
   call in the test suite becomes a case. `pre.input` holds all the modules
   before the call (the Fortran runs them to make the PENDF input), and the
   `_a` form makes the whole chain ASCII. 108 cases.
   `tools/make_variants_broadr.py` adds the 51 option variants.
   **HEATR corpus**: the same for every HEATR call (27 cases), and
   `tools/make_variants_heatr.py` adds 377 variants (RECONR by the Fortran,
   then HEATR with one of five option sets).
   **MODER corpus**: the same for every MODER call (286 cases), and
   `tools/make_variants_moder.py` adds 308 variants (every resource file in
   both directions, material selection, and records of each ENDF format).
   **THERMR corpus**: the same for every THERMR call (30 cases), and
   `tools/make_variants_thermr.py` adds 33 variants (RECONR and BROADR by
   the Fortran, then THERMR with S(α,β), free-gas or built-in data).
   **UNRESR corpus**: the same for every UNRESR call (10 cases), and
   `tools/make_variants_unresr.py` adds 30 variants (RECONR and BROADR by
   the Fortran, then UNRESR on 15 materials).
   **GASPR corpus**: the same for every GASPR call (9 cases), and
   `tools/make_variants_gaspr.py` adds 100 variants (RECONR and other
   modules by the Fortran, then GASPR).
   **PURR corpus**: the same for every PURR call (27 cases), and
   `tools/make_variants_purr.py` adds 93 variants (RECONR, BROADR and
   sometimes HEATR, UNRESR or MODER by the Fortran, then PURR).
   **LEAPR corpus**: the same for every LEAPR call (7 cases), and
   `tools/make_variants_leapr.py` adds 66 decks (LEAPR alone, no input
   tapes).
   **MIXR corpus**: no test calls MIXR, so
   `tools/make_variants_mixr.py` makes all 28 cases (RECONR and
   sometimes BROADR or MODER by the Fortran, then MIXR).
   **RESXSR corpus**: no test calls RESXSR either, so
   `tools/make_variants_resxsr.py` makes all 18 cases (RECONR and
   sometimes BROADR or MODER by the Fortran, then RESXSR).
   **MATXSR corpus**: the MATXSR calls of tests 03 and 30 (3 cases), and
   `tools/make_variants_matxsr.py` adds 341 variants (GENDF tapes from
   GROUPR and GAMINR by the Fortran, or written by the script for reactions
   and limits that no evaluation here has, then MATXSR). 100 of them
   are for input with which NJOY2016 can give wrong data (the port must give
   the same wrong data), and 120 have a damaged tape.
   **WIMSR corpus**: the one WIMSR call of the test suite (test 11), with a
   binary and a text tape, and `tools/make_variants_wimsr.py` adds 509
   variants (GENDF tapes from GROUPR by the Fortran, or written by the
   script, then WIMSR). 30 of them are for input with which NJOY2016 can
   give wrong data, 50 are at or past the limits of its arrays, and 279 have
   a damaged tape.
   **CCCCR corpus**: the CCCCR call of test 02, with a binary and a text tape
   (2 cases), and `tools/make_variants_ccccr.py` adds 772 variants (GENDF tapes
   from GROUPR by the Fortran, or written by the script, then CCCCR; one is
   the CCCCR call of test 76). 132 of them are for input with which NJOY2016
   can give wrong data or stop, and 300 have a damaged tape.
   **DTFR corpus**: the same for the one DTFR call (test 03), and
   `tools/make_variants_dtfr.py` adds 32 variants (the module chain of a
   test up to its GROUPR run, or RECONR, BROADR, GROUPR or GAMINR, by the
   Fortran, then DTFR).
   **GAMINR corpus**: the GAMINR calls of tests 03 and 30, and
   `tools/make_variants_gaminr.py` adds 33 variants (RECONR, and for the
   input-tape cases a first GAMINR run, by the Fortran, then GAMINR).
   **GROUPR corpus**: the GROUPR calls of the test suite (the module
   chain up to each call is run by the Fortran), and
   `tools/make_variants_groupr.py` adds 436 variants (MODER, RECONR,
   BROADR and sometimes UNRESR, THERMR or a first GROUPR run by the
   Fortran, then GROUPR).
   **POWR corpus**: no test calls POWR, so `tools/make_variants_powr.py`
   makes all 44 cases (MODER, RECONR, BROADR and sometimes UNRESR or
   THERMR, then GROUPR for the 68-, 35-, 69- and 185-group structures, by
   the Fortran, then POWR). With `--cards` it makes the 13 lib=3 cases
   for the patched Fortran and the `powr-cards` build.
   **ERRORR corpus**: the same for every ERRORR call (35 cases), and
   `tools/make_variants_errorr.py` adds 294 variants (MODER, RECONR,
   BROADR and sometimes GROUPR by the Fortran, then ERRORR).
   `tools/make_lcomp1.py` makes one of them: it converts the MF32
   LRF=7 LCOMP=2 data of Mo-95 to LCOMP=1, because no evaluation in
   the test files has LRF=7 LCOMP=1.
   **COVR corpus**: the same for every COVR call (27 cases), and
   `tools/make_variants_covr.py` adds 46 variants (MODER, RECONR,
   BROADR, sometimes GROUPR, and ERRORR by the Fortran, then COVR).
   **PLOTR corpus**: the same for every PLOTR call (2 cases), and
   `tools/make_variants_plotr.py` adds 44 variants (RECONR, BROADR,
   GROUPR and THERMR by the Fortran when a case needs them, then
   PLOTR).
   **ACER corpus**: the same for every ACER call (182 cases; the
   modules before ACER by the Fortran), and
   `tools/make_variants_acer.py` adds 384 variants (input options,
   error exits, binary ACE files, print, check and fix runs of each
   ACE type, other projectiles, recoils, Madland-Nix spectra and
   nu-bar that is not linear).
   **VIEWR corpus**: the same for every VIEWR call (113 cases; the
   modules before VIEWR, often ACER, by the Fortran), and
   `tools/make_variants_viewr.py` adds 83 plot files written by hand
   (VIEWR alone).
   **Made ENDF tapes**: many variants of MODER, HEATR, GASPR, GROUPR,
   ERRORR and ACER use small ENDF tapes that `tools/endftext.py`,
   `tools/groupr_tapes.py` and `tools/errorr_tapes.py` write. They have
   data forms that no evaluation here has. A case is left out if the
   result of NJOY2016 itself changes with the contents of unset memory
   (`MALLOC_PERTURB_` 0, 90, 165 and 255).
   **Text corpus**: `tools/make_variants_text.py` copies up to 18 cases of
   each corpus above and puts letters that are not ASCII in the text of the
   deck or of the ENDF tapes: UTF-8, UTF-8 that a field cuts in the middle of
   a letter, Latin-1, and bytes that Unicode has as white space (417 cases).
5. **Comparison** (`tools/compare.py`): each case is run with the Fortran
   `njoy` and with `rustjoy` in separate directories. Every tape written,
   the listing `output`, standard output and the exit status are compared
   **byte for byte**. Only these bytes are masked, because they differ between
   two runs of the Fortran program itself:
   * CPU-time fields (`f8.1`) and the date/time in the banner;
   * the `nw` word of the binary tape-label record when it is not 17:
     ERRORR writes it from an unset local (part of a stack address) when
     it has no input tape;
   * bytes 68–135 of the binary tape-label record and of each 136-byte
     Hollerith card in binary MF1/MT451 records. The Fortran fills them from
     uninitialised memory (`equivalence` of `character(4)` and `real(kr)`
     arrays). They never appear in ASCII tapes.
6. **Numeric kernels** (`tools/numcheck_gen.py`, `tools/numcheck.f90`,
   `tools/checks/numcheck.rs`): 2,009,128 edge-case and seeded random values go
   through both languages and the outputs are compared byte for byte. For
   BROADR, `tools/numcheck_broadr.f90` and `tools/checks/numcheck_broadr.rs` do
   the same for `erfc` and `hnabb` (`numcheck_gen.py broadr`).
7. **Threads**: `compare.py` also compares the port with `NJOY_THREADS=1`
   against the port with `NJOY_THREADS=4`, for every case.
8. **Coverage** (`tools/coverage.sh`): a gcov build of NJOY runs the corpus,
   to show which Fortran lines the comparison exercises.

To rerun everything (builds three Fortran copies, the port, the corpus, and
runs every check; needs gfortran, cmake, cargo and python3):

```bash
tools/run_all.sh /path/to/NJOY2016 /path/to/new-work-dir
```

The scripts never delete anything: they stop if an output directory already
exists.

### Checks that need no large files

* **Unit tests against the Fortran** (`src/rustjoy/kernels.rs`): 39 small
  numeric routines of 14 modules get 2,000 sets of inputs each, and all bits
  of the results must be those of the NJOY2016 routine. The Fortran results
  are in `src/rustjoy/kernels.txt`; `tools/kernels.sh` makes them. This takes
  less than 0.1 s, and it names the routine that is wrong.
* **A program that checks itself**: `cargo test --profile checked`. Where
  rustjoy leaves out work that the Fortran does, this program does the check:
  a work array that is not cleared is filled with NaN, so that a read of an
  old value changes the results, and a faster search is compared with the
  search of the Fortran.
* **The limits**: `tools/limits.py NJOY RUSTJOY WORK_DIR` cuts the example
  decks into their 107 module calls, and measures each call with both
  programs in turns. rustjoy must be faster (0.5 ms is accepted for its start)
  and use less memory in each one.
  It takes about 2 minutes and needs an optimised build of NJOY2016.

## Matching gfortran exactly

The Fortran reference is built with NJOY's own CMake defaults (no flags, so
gfortran `-O0`, no FMA, no reordering). Points that the port copies on
purpose:

* `x**n` with an integer `n` (constant or not) calls libgcc `__powidf2`;
  `fmath::powi` is that algorithm. Rust's `powi` is not used.
* `exp`, `log`, `sin`, `atan`, `pow`, `cexp`, `cabs` … are called from the
  system libm, as gfortran does (from the `libm` crate with
  `--features pure-libm`).
* complex multiply/divide use gfortran's Fortran rules (plain product, Smith's
  division);
* a few single-precision literals (`1./(k+1)` in `bigeta`, `float()`) are
  computed in `f32`;
* `SAVE`d locals (e.g. `elim` in `lunion`, `enow` in `csmlbw2`) keep their
  values between materials;
* outputs that a callee leaves unset (`vl`/`ps` from `unfac` for l ≥ 3,
  `se`/`pe` from `facts` for l > 4) keep the caller's previous values;
* by-reference arguments that the Fortran changes (`nrtot`, `e` in `csunr1`,
  `nchan` in `setr`) are changed here too;
* SAMMY arrays are flat column-major memory with the declared shapes, so
  routines that receive only the first slice (`scale3`, `yfour`) or read
  along the wrong index (`backgrdata` in `tab1io`) behave the same;
* CR-LF line ends are record ends, as in libgfortran;
* `initds` adds `abs(real(os(i)))`: each coefficient is rounded to single
  precision first, as the Fortran `real()` does;
* format reversion and trailing `/` produce the same empty records as
  libgfortran (checked against gfortran for the formats used).

## Known limits

* Behaviour that is undefined in the Fortran (reads of uninitialised
  variables or past array ends) cannot be copied. Where the Rust port must
  pick a value, it uses 0. Known places: `sigp(5)` after `csaa`/`cshybr`
  ([details](docs/VALIDATION.md#why-5-synthetic-cases-differ-from-stock-njoy2016)), `egridu(79)` in `rdf2u0`, `jj` in `s2sammy` for long LRF=7
  channel lists, `dss` in `genpsf` (l > 4), `igroup` in the `rdsammy` BW
  branch, `eeff` in `cshybr` when there are no competing channels but a
  background R-function or phase table is given, and the first (l, J) step
  when it already has l ≥ 3 (`unfac`) or l > 4 (`facts`).
* BROADR: `thinb` reads its local `tt` before setting it on every page
  after the first, `getunx` can read `loc1` unset, and `mt4i` and `ftev`
  can be read unset. The port keeps `tt` from the previous page and uses 0
  for the others. None of these paths is reached by the test cases (they
  need more than one page of points, or unusual MT152/MT51 data).
* HEATR: with a plot file (`nplot`) but without `iprint=2`, `hout` plots the
  minimum and maximum kinematic columns, which exist only with `iprint=2`:
  it reads elements of its local `c(30)` that are never set (the Fortran
  writes NaN or other leftover values). The port has 0 there, so these plot
  files differ; the variants use the plot file only with `iprint=2`. The
  test suite never asks for this.
* HEATR: `conbar` sets `t1`/`t2` (discrete-energy File 5 law, LF=3) only
  when it initializes a reaction, but they are not `save`d; the port keeps
  the values from that call. No test data uses LF=3.
* LEAPR, coherent elastic output: when the number of Bragg edges kept
  (`jmax`) is a multiple of `npage/2` (153 for the default page), the
  first temperature fills the TAB1 record exactly, and the next edges are
  written to `scr(-1)` and `scr(0)`, before the start of the array. The
  Fortran then aborts (`munmap_chunk(): invalid pointer`) at the
  `deallocate` statements after `endout`, and loses the end of its listing
  and of the tape (the MEND and TEND records). The port keeps those two
  words (the Fortran reads one back as the running sum) and finishes
  normally: its tape is the same as the Fortran tape for every line the
  Fortran wrote. One variant hit this with BeO; it now uses graphite.
* LEAPR, `isym=3` with `ilog=1`: the Fortran tests `ssp(-nbeta+1,j,nt)`
  (a value nbeta words before `ssp(1,j,nt)`). The port reads the same
  word; for j=1 at the first temperature that word is before the array,
  and the port takes it as positive.
* MIXR reads each input tape forward only, as the Fortran does. An MT
  that comes after a larger MT in the input list is reported as "not
  present". When an MT is missing from a tape, the Fortran goes back to
  the start of MF3 and then skips one section, so the first MF3 section
  (normally MT1) of that tape is not found for the next MT. The port does
  the same.
* RESXSR reads the descriptive text cards but does not write them: the
  Fortran fills the set-hollerith record with blanks. The port does the
  same.
* RESXSR with an ENDF/B-IV tape sets the number of words per scratch
  record to `n2h` of the second MF1 card. For the test file t404 that is
  0, and the Fortran stops with a floating-point exception (division by
  zero in `loada`). The port stops with a panic at the same point. A
  RECONR PENDF tape of t404 makes the Fortran stop earlier, with a bad
  integer read; the port gives the same output there.
* RESXSR thinning keeps up to 50 points in `stack(50,31)` with no check.
  If more than 50 points in a row are inside the tolerance, the Fortran
  writes past the array. The port uses a larger array, so it can differ
  from the Fortran in that case. No case here keeps more than 50.
* MATXSR never sets the file name of a binary MATXS file. The word holds
  what was in the array before: the name of the last material. The port
  writes the same. A text MATXS file has the correct name, `matxs`.
* MATXSR with incident charged particles gives wrong vectors in NJOY2016,
  and the port gives the same ones. If GROUPR wrote MT1, the partial cross
  sections are added to it again in the total (`ptot0`). If it wrote neither
  MT1 nor MT2, they are added to the second vector. If it wrote MT2, the
  last two vectors are missing.
* MATXSR writes the constant sub-block of a matrix (for example the
  photons from capture) with its full value at each temperature. The other
  data after the first temperature and sigma zero are differences.
* MATXSR does not compare the particles and group counts of the input with
  the tape. A wrong count gives a wrong file, with no message. The first
  particle always gets the first group structure of the tape (neutrons, for
  a GROUPR tape), so `n` must come before `g`.
* MATXSR gives the heating of old photon data (MT621, for example DLC-7E)
  the name `p21`, and MT602 the name `p02`, not `gheat` and `gabs`.
* MATXSR has no name for MT 850 to 874 (lumped covariance reactions) and
  uses a variable that is not set. The port uses blanks. GROUPR does not
  write these MTs, so no case here has them.
* MATXSR does not check some of its arrays (for example 3,000 vector and
  3,000 matrix names). The port has some space after the main array and
  then stops with a panic, where the Fortran writes over other data.
* WIMSR with P1 matrices (`ip1opt=0`) uses its group number before it sets
  it. GENDF tapes with two or more sigma zeros can then lose the P1 data of
  the first section of File 6. GROUPR normally writes MT2 first, and that
  loss does no harm, because WIMSR takes MT2 later. The number is what is on
  the stack: with resonance tables `ires*nsigz+1`, else a part of a number
  of the fission spectrum, or 0. The port uses the same number.
* WIMSR writes a scattering band of only one group with its length (1) but
  without its value, so a program that reads the file gets out of step. The
  P1 blocks have the value.
* WIMSR reads only the first 306 words of the group structure. With more than
  about 300 groups, the highest group bounds are 0 (unset memory in
  NJOY2016), and the slowing-down powers of those groups are wrong.
* WIMSR makes wrong resonance tables from a record of more than 306 words (for
  example 10 sigma zeros with 20 Legendre orders), because it takes the
  numbers from the last page of the record.
* WIMSR keeps the capture cross section of the temperature before if a
  temperature has no MT102, and puts the correction of the resonance tables
  for that one sigma zero too far.
* WIMSR rounds the normalisation of the current spectrum in the listing down
  to a whole number, because the variable is an integer. It is 0 if the flux
  of the reference group is more than 1, and then the printed spectrum is 0.
  The output tape does not have this spectrum.
* WIMSR does not check the number of temperatures on the GENDF tape. It has
  space for 10. 11 and 12 also give good results, and the port gives the same
  ones. With 13 or more, NJOY2016 crashes and the port stops with a panic.
* WIMSR accepts 100 time-dependent isotopes but has space for 98. With 99 or
  100, one identifier in the output is the fission flag. With 100, an
  identifier of 1 or 2 at the end also makes the material a fission product.
  The port does the same.
* WIMSR does not check the reference group (`igref`). If it is 0 (also if
  there are no fast groups) or more than the number of groups, the current
  spectrum and the flux in the listing are not real (for example
  `-Infinity`). The output tape does not change. The port gives the same
  listing for 0 and for one group too many. Farther away, NJOY2016 reads other
  data in its memory, and the listing can be different.
* WIMSR can write outside its arrays for other input that is not correct; the
  port then stops with a panic. With damaged GENDF tapes, NJOY2016 can use
  memory that it did not set; the port uses zeros there.
* CCCCR crashes in NJOY2016 (segmentation fault) for some fission spectra,
  because it uses a spectrum number (`ispec`) before it sets it. This occurs
  with `ichix=0`, with more than one spectrum (`ichix` of 2 or more) or with
  `ichix` of less than -1, if the GENDF tape has a constant fission spectrum
  (GROUPR normally writes one). The port stops with the message `NJOY2016
  crashes here`. If the number that is there by chance does not make NJOY2016
  crash, the port uses the same number. In rare cases NJOY2016 writes outside
  its array but does no damage; the port stops there too.
* CCCCR reads only the first material of a binary GENDF tape correctly for
  ISOTXS. With two or more isotopes, NJOY2016 stops at the second one. A text
  tape works. The port does the same.
* CCCCR writes wrong data to ISOTXS if an isotope of the input is not on the
  tape. BRKOXS then stops at the end of the tape. If `nsblok` is more than 1,
  NJOY2016 usually stops when it reads its scratch file.
* CCCCR writes the BRKOXS file data record with `2*nisosh` words too many. The
  version number in DLAYXS is wrong if the file does not start at the first
  word of the memory (when it comes after another file).
* CCCCR cannot always print its own files (`lprint=1`). It stops for ISOTXS
  with a Legendre order of 9 or more, and for BRKOXS with more than 8 sigma
  zeros or temperatures, with a record for each reaction, or if an isotope
  has no shielded factors.
* CCCCR does not check the number of temperatures and sigma zeros (space for
  20) and of isotopes (200). `nsblok=0` is a division by zero. The port stops
  with a panic where NJOY2016 crashes. With damaged GENDF tapes, NJOY2016 can
  use memory that it did not set; the port uses zeros there.
* VIEWR has the widths of ASCII characters only. For another byte in a
  title, NJOY2016 uses the width of a character of the next font, so the
  title can be off centre. The port does the same. In the symbol font, the
  bytes from E0 (Latin-1 letters such as `é`) get their width from other
  variables of NJOY2016; the port uses 0 there.
* DTFR with `nplot=0` writes its plot commands to unit 0, which is the
  listing (`nsyso` is `ERROR_UNIT`, connected to `output`). The port
  writes them to the listing too.
* GAMINR skips every record of material 1 on an input GAMINR tape
  (`ngam1`), because it takes `math=1` as the tape header. It then reads
  to the end of the file and stops with a runtime error. The port does the
  same (case `in_mat1`).
* GROUPR's options to add MTs to a material on an input gout tape do not
  work in NJOY2016: `matb<0` on card 2 is not made positive (findf fails);
  `matb<0` on card 10 skips the old material on the input tape and then
  reads past the end of it (runtime error); `matb<0` with no input gout
  tape takes the tape label as the first material. The port does the same
  (cases `out_add1`, `out_add`, `out_all`).
* GROUPR with an incident charged particle and a request for MF3 MT2
  (for example the automatic `3/` list) makes the Fortran `getmf6` clear
  one column of the feed-function array for each group, but that array
  has only 2 words for MF3. This writes past the array, corrupts the heap,
  and the Fortran stops with `free(): invalid pointer`. The port does not
  copy this; no case here uses it.
* GROUPR with incident photons (photonuclear data) above the top neutron
  group: the `jgmax` search in `getmf6` reads past the end of the group
  bounds. The port stops the search at the end of the array. The value is
  used only for an upscatter correction that does not apply to these
  cases.
* GROUPR reads two locals that are not set on every path: `ehigh` in
  `panel` (a jump to label 115 from the lower boundary) and `lcd` in the
  normal entry of `getgfl`. The port uses the value of the last call and 1.
  No case here shows a difference.
* GROUPR's Madland-Nix fission spectrum (MF5 LF=12) writes over `beta`, a
  parameter of the flux calculator (`iwt<0`), so the flux of the next
  temperature or material is wrong. If a group bound is equal to the energy
  of a fission fragment (EFL or EFH), NJOY2016 stops (`x is 0` in `e1`). If
  the bound is almost equal, the value of the first fragment is used for the
  second one too. The port does the same.
* GROUPR with File 6 law 1 in the centre-of-mass system uses the words before
  the record below the first point of the continuum (LANG 11 to 15), and
  gives NaN there for LANG=2, NA=2 data that also have discrete lines. The
  port gives the same results.
* ERRORR writes the message for a missing standards tape (`nstan=0`) two
  times, the second time with `mt=***`. The port does the same.
* ERRORR's area method for resonance covariances (`irespr=0`) does not work
  for ENDF-6 data (the number of energy ranges is read from the wrong word).
  For older data it steps wrongly after the first resonance of each l, and it
  stops for unresolved ranges. The port does the same.
* ERRORR, MF32 with LRF=1 and LCOMP=1 or 2, and LCOMP=0 with a correlation
  between 1.0001 and 2; GROUPR, File 15 with two subsections, and File 6 with
  one discrete line and no continuum; HEATR, File 6 in the centre-of-mass
  system with only discrete lines, or LANG 11 to 15 below the first point:
  NJOY2016 uses memory that is not set here. The result changes from run to
  run, so it cannot be copied.
* POWR lib=1: a negative `matd` (absorption read from the input) ends the
  material loop, because the loop test `matd.gt.0` comes before the sign
  is used. The absorption-only code is ported but never runs, in both
  programs.
* POWR lib=3 takes the card-5 values from `scr` (see [Results: POWR](docs/VALIDATION.md#results-powr)). In a
  later POWR run of the same deck they are what the earlier run left
  there; the port keeps `scr` between runs, so case `c_after_fast` is
  identical. After a lib=2 run those values send `pinit` past its
  material search and the Fortran prints its group-bound array without
  setting it; that is not copied (no case uses it).
* POWR lib=3, undefined behaviour that is not copied: mode 0 with
  position 0 (from `scr`) uses `iflgs(0)` and `idnto(0)`, outside the
  arrays (the port keeps one word for `iflgs(0)` and uses 0 for
  `idnto(0)`); `indf` is printed but set only when a material has
  `ires=1`; the group bounds are unset when the first material is not on
  the GENDF tape; `sfile3` reads `flxr` and `flux` before their start when
  the first temperature has a zero flux (the port uses 0); `sfile4` writes
  the unallocated `tempt` when there are resonance materials (the Fortran
  crashes, the port panics). No compared case reaches these.
* POWR runtime errors that are copied (same message, exit status 2, and,
  as in libgfortran, the record being written is lost): the P0 matrix
  print in `sf4out` for rows longer than 5 groups, the `i6` edit of a real
  in the burnup input (`if5=2`), a second lib=3 run in one deck (its
  arrays are still allocated), and lib=3 with no `nina` 0 or 3 material and
  no `ires=1` (deallocation of `glamt`, which was not allocated).
* POWR `sfile6` jumps to `tosend` after the first record of every MF6
  section, so it never finds a P1 matrix and stops with "no required p1
  matrices found" for a material with `nina=0` and `ip1opt=0`; `sfile3`
  writes resonance integrals only for `nina>0`, so CLIB output with a
  `nina=0`, `ires=1` material fails with a runtime error. The port does
  the same.
* BROADR's `ctev` is reset to 0 for every energy point, so the "thermal
  capture g-factor" line almost never appears. That is NJOY2016's
  behaviour, and the port copies it.
* In `cshybr` the `facts` outputs are not yet kept between calls for l > 4
  (as they are in the other routines); hybrid data with l > 4 is not tested.
* Byte-for-byte equality with NJOY2016 is tested only on Linux x86-64 with
  glibc (and on macOS against NJOY2016 built there). Another libm can change
  the last bit of transcendental functions in both programs differently.
  `--features pure-libm` gives the same results on every platform, but not
  always NJOY2016's.

## License

rustjoy is released under the [MIT license](LICENSE). It is a modified
version of NJOY2016 and is not endorsed by LANL; the parts derived from
NJOY2016 also keep the [NJOY2016 license](LICENSE-NJOY2016).
