# Changelog

## Unreleased

### Fixed

* Text that is not ASCII (titles, names, and the descriptive text of ENDF
  tapes) is now byte for byte the same as in NJOY2016, in all the modules.
  Before, Latin-1 letters, and UTF-8 letters that the end of a field cuts, had
  wrong bytes in the tapes and the listing. Such letters in a plot title
  stopped VIEWR with a panic. 417 new cases check this.
* A carriage return in quoted text of the input is dropped, as gfortran does.

### Breaking changes (Rust)

* `fio::Io::so`, `se` and `write_line` write one byte for each `char`.
  `ffmt::text` makes such a text from bytes. `fio::Io::so_latin1` and
  `fio::Kind::Bytes` are gone: `so` and `Kind::Char` do this now.

## 0.8.0

The output of all the modules is the same as before, but for the two cases under
"Fixed".

### Added

* A limit for the memory of the tapes in the Python package and the Rust
  library: 512 MB for the process. A tape that goes over it moves to a hidden
  temporary file. `set_max_memory("50 MB")` changes the limit (Rust:
  `rustjoy::tape::set_max_memory`), and `set_max_memory(None)` removes it: then
  the library writes no temporary files. See the new page "Memory" of the docs.
* `pip install rustjoy` also installs the `rustjoy` command, which runs an
  NJOY deck as the Cargo program does. `python -m rustjoy` is the same
  command. Rust: `rustjoy::cli::run`.
* MATXSR: the MATXS multigroup library for TRANSX. In decks, in Rust
  (`rustjoy::api::matxsr`) and in Python (`rustjoy.njoy.matxsr`), with the
  example `h2-matxsr`. 344 cases are byte for byte the same as NJOY2016, also where
  NJOY2016 gives wrong data (see "Known limits" in the README).
* WIMSR: data for the WIMS-D and WIMS-E reactor codes. In decks, in Rust
  (`rustjoy::api::wimsr`) and in Python (`rustjoy.njoy.wimsr`), with the
  example `pu241-wimsr`. 511 cases are byte for byte the same as NJOY2016, also
  where NJOY2016 gives wrong data.
* CCCCR: the CCCC-IV standard interface files ISOTXS, BRKOXS and DLAYXS. In
  decks, in Rust (`rustjoy::api::ccccr`) and in Python
  (`rustjoy.njoy.ccccr`), with the example `pu241-ccccr`. 774 cases are byte for
  byte the same as NJOY2016, also where NJOY2016 gives wrong data. rustjoy now
  has all the 23 modules of NJOY2016.
* GROUPR: the Madland-Nix fission spectrum (MF5 LF=12). Before, the module
  stopped with a message. The result is byte for byte the same as NJOY2016.
* `CancelToken` (`run(..., cancel=token)`; Rust: `rustjoy::cancel`, and
  `cancel` of `Runner` and `RecipeRunner`) stops a run from another thread,
  also in the middle of a module. The run raises `Cancelled`.
* `has_section(mf, mt)` and `sections` of `Evaluation`, `Pointwise` and
  `Groupwise`: they do not convert the tape to text.
* An exception of a Python hook, `Tap` or `Operation(function)` has the
  attributes `position` and `operation`, as the errors of rustjoy have.
* The note with the operation on such an exception is now also there in a plain
  pipeline, and in `__notes__` on Python 3.10.
* Rust: `log()` of `OperationEvent` and `RecipeEvent`.
* Rust: `deck::run_deck_keep` runs a deck and gives back only the tapes that
  the caller names. It frees each other tape when no later card names its unit.

### Breaking changes (Rust)

* `ffmt::i`, `f`, `fp`, `e`, `ep`, `e1p` and `util::a10` give an `ffmt::Text`,
  a short text without a heap allocation, and not a `String`. It is a `str`
  for a reader (`Deref`); `to_string()` gives the `String`.
* `fio::Io::read_line` gives a `fio::Line` and not a `Vec<u8>`.
* `ffmt::Fixed` is an enum that can borrow the record.
* `util::threads_from_env` gives a `usize`: 1 if `NJOY_THREADS` is not set.
* The field `recs` of `fio::Unit` is gone, because the records can be in a file:
  `fio::Io::record` gives one. `fio::Io::units` is a `BTreeMap`.
* The functions `coulfg`, `coulx`, `pghcou` and `pspcou` of `samm` are private.

### Changed

* The `rustjoy` command uses less memory: it reads and writes the tapes in
  their files with a small buffer, as NJOY2016 does, and does not hold them in
  memory. Its peak memory is lower than that of NJOY2016 in all
  its 87 test decks. See `docs/PERFORMANCE.md`.
* Faster: runs that stop with an error, HEATR with File 6 data, and the R-matrix
  limited resonances of RECONR with a background.
* The `rustjoy` command uses one thread if `NJOY_THREADS` is not set. Before, it
  used all the CPUs. Each thread needs memory: with `NJOY_THREADS=4`, some small
  decks need more than NJOY2016.
* BROADR with more than one thread uses less memory: the threads read the same
  points, not a copy.
* Faster: SIGMA1, RECENT, RECONR and BROADR, and the PREPRO operations that
  get binary NJOY data (for example `Select`). See `docs/PERFORMANCE.md`.
* Faster, for the cases where an optimised NJOY2016 was faster than rustjoy:
  small runs and binary tapes in all the modules, UNRESR and PURR on one
  thread, GAMINR, the Bragg edges of LEAPR, the MF=6 data of GROUPR, the
  resonance covariances of ERRORR, and the multilevel Breit-Wigner and
  R-matrix limited resonances of RECONR.
* Faster: the unresolved resonance covariances of ERRORR (File 32) and its
  Legendre covariances (File 34), and small File 6 data and photon matrices in
  GROUPR.
* The Linux programs `rustjoy` and `prustpro` are linked at a fixed address
  (`build.rs`), so that they start faster. The library and the Python package
  are linked as before.
* `tools/speed.py` measures all the cases against an NJOY2016 build.
* 1,206 more cases for the comparison with NJOY2016 (4,441 now), most from small
  ENDF tapes with data forms that no evaluation here has. The Fortran lines
  that the cases run: MODER 77.8% to 97.5%, HEATR 90.5% to 94.2%, GASPR 82.7%
  to 98.2%, GROUPR 89.3% to 96.0%, ERRORR 77.2% to 92.0%, ACER 86.1% to 87.4%.
* When a branch of a recipe fails, the other branches stop at once, also in
  the middle of a module. Before, they stopped at the end of the module.
* `describe()` of `Linear`, `Recent`, `Sigma1` and `Spectra` shows the
  `tolerance_table` when there is one, not the tolerance that is not used.

### Fixed

* GROUPR stopped with a panic for some File 6 data (law 1 in the
  centre-of-mass system, 5 or more coefficients, first energy above zero).
* ERRORR: the listing for a missing standards tape is now the same as that of
  NJOY2016.
* When a branch of a recipe fails, the error is always that of this branch.
  Sometimes it was "the run was cancelled", if the stop came while another
  branch changed a tape between text and binary. A run that is cancelled at
  that point now also raises `Cancelled` in Python.
* `threads` less than 1 gives a `ValueError` with a clear message. A negative
  number gave an `OverflowError`.
* The `log` of a hook event is empty for an operation that gives its input on
  (`Keep`, `Tap`). It was the listing of the operation before it.
* Docs: `Recent` uses `tolerance_table` also without `ranges` (since 0.7.0).

## 0.7.0

### Added

* **Recipes**: the NJOY operations and the PREPRO operations in one pipeline, with
  branches and joins. See `docs/guide/recipes.md`.
  * `from rustjoy.operations import *` gives all the operations: NJOY, PREPRO and the
    recipe operations.
  * `a & b` makes a fork; its output is a tuple (`a & b & c` is a 3-tuple).
  * `Keep()` gives its input on (a reference, not a copy).
  * `Merger(requests, label, tape_number, by_za)` joins a tuple of tapes
    (PREPRO MERGER); it skips `None` items.
  * `Select(requests)` (the PREPRO operation `rustjoy.prustpro.Select`) also
    works in a recipe, where it also takes an `Evaluation` or a `Tape` of
    many materials. `Select` came after 0.6.0; this release changes it:
    its default label and tape number are now those of MERGER
    (`MERGED ENDF TAPE`, 1), and `label=""` goes to MERGER as it is.
    `requests` can be given without its name: `Select(requests)`.
  * `Sixpak(ranges, ...)` is SIXPAK, then LINEAR of its MF=9 data
    (tolerance 0.01). It gives `None` when there is no MF=6 data.
  * `Operation(function, name=...)` makes a Python function an operation.
  * `Pipeline.describe()`, `Pipeline.paths` and
    `Pipeline.replace(target, new)`; a fork has `paths` and
    `replace(target, new)` too.
  * `Tap(function)` also works after a fork: the function gets the tuple.
  * The hooks get the operations in the branches. `OperationEvent.path` tells where an
    operation is, for example `branch 2 / Heating #2` (with `fork k / ` first when a
    chain has more than one fork). The errors give the path
    too.
  * The branches run at the same time in Rust threads, with the GIL
    released (`threads` of 2 or more). `threads=1` runs them one after the
    other, with a lower peak memory.
  * Rust: the module `rustjoy::flow::recipe` (`Recipe`, `RecipeRunner`,
    `Node`, `Value`).
* `ranges` and `by_za` for the `Linear`, `Recent` and `Sigma1` operations, with
  the same meaning as in the functions. `ranges=ALL` selects all the
  materials.
* Docs: `docs/guide/decks.md` shows five NJOY decks of `examples/` next to
  the same work in Python. A test (`python/tests/examples/test_docs_decks.py`)
  runs the code on the page and compares the files with the NJOY2016
  checksums.
* The `pure-libm` Cargo feature (off by default): the math functions come
  from the pure-Rust `libm` crate, for the same bytes on every platform.
  14 of the 16 example decks give the NJOY2016 results with it; the
  checksums of the other two are in `examples/NAME/reference-pure-libm.txt`.
  CI tests it on Linux (x86-64 and arm64), macOS (arm64 and x86-64) and
  Windows.
* The README and `docs/install.md` install from crates.io (`cargo add rustjoy`,
  `cargo install rustjoy`), not from git. CI packages the crate and builds
  it from the packaged files.
* `cargo binstall rustjoy` installs the release binaries, with no compile.

### Fixed

* `rustjoy` reads its deck one record at a time, when a card needs it, as
  NJOY2016 does. A program that writes the deck to a pipe and keeps the pipe
  open (OpenMC's `openmc.data.njoy`) no longer waits for ever.
* MODER: a loop for ever (`Library.merge` did not return) when the tape
  label has the MAT of the material, for example MAT 1 of the DLC-7E photon
  library taken out with MODER. NJOY2016 has the same bug.
* PREPRO RECENT with no `ranges` ignored `tolerance` and `tolerance_table`
  and used the default tolerance (0.1%). It now gives all the MAT (or ZA)
  ranges.

### Changed

* "Steps" are now "operations", in Python and in Rust. Import the
  operations from `rustjoy.operations`. The error messages now start with
  `operation N (...)` (was `step N (...)`). A Python function operation now
  describes itself as `Operation(name)` (was `Step(name)`), in
  `describe()`, `paths`, the hooks and `record.operation`.
* Rust: `FlowError`, `Record` and `OperationEvent` have the new field
  `operation`. A pattern that gives all the fields of a variant (with no
  `..`) or a `Record { ... }` literal must change: use `..`,
  `Record::new` and the new constructors `FlowError::setting`,
  `FlowError::pipeline`, `FlowError::njoy`, `FlowError::prepro` and
  `FlowError::hook`.
* Rust: `flow::Linear`, `flow::Recent` and `flow::Sigma1` have the new
  public fields `ranges` and `by_za`. Code that gives all the fields of
  these structs (with no `..Default::default()`) must add them.
* Operations read the header of a tape faster: the numbers of a record are read
  only for MF1/MT451. This makes each operation after a PREPRO module about
  0.02 s faster on a 4 MB tape.

### Deprecated

* The old names with "step" still work, but they are deprecated. In Python
  they give a `DeprecationWarning`.

  | 0.6.0 name | New name |
  | --- | --- |
  | `rustjoy.steps` | `rustjoy.operations` |
  | `Step` | `Operation` |
  | `StepEvent` | `OperationEvent` |
  | `event.step`, `record.step`, `error.step` | `.operation` |
  | `Pipeline.steps`, `Pipeline(steps=...)` | `Pipeline.operations`, `Pipeline(operations=...)` |
  | Rust: `flow::step`, `flow::steps` | `flow::operation`, `flow::operations` |
  | Rust: `Step`, `DynStep`, `StepEvent` | `Operation`, `DynOperation`, `OperationEvent` |
  | Rust: `Operation::steps`, `Pipeline::steps`, `Runner::run_steps` | `operations`, `operations`, `run_operations` |
  | Rust: the `step` fields of `FlowError`, `Record` and `OperationEvent` | `operation` |

  Rust gives a warning for the old fields, methods and `StepEvent`. It
  cannot give one for an old trait or module name (`Step`, `DynStep`,
  `flow::step`, `flow::steps`): these are deprecated in the docs only.

### Not changed

* The functions of `rustjoy.prustpro` and `rustjoy.njoy` of 0.6.0, and the
  plain pipelines made of 0.6.0 operations, give the same bytes as in 0.6.0.
