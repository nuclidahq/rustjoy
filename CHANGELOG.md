# Changelog

## Unreleased

### Changed

* An exception from Python in `Operation(function)`, `Tap` or a hook gets the
  attributes `position` and `operation`. The note with the operation is now
  also there in a plain pipeline, and in `__notes__` on Python 3.10.
* `OperationEvent.log` is empty for an operation that makes no listing (`Keep`,
  `Tap`, or a function that gives its input on). Before, it was the listing of
  an earlier operation. `hooks.log` thus writes each listing one time.
* `describe()` of `Linear`, `Recent`, `Sigma1` and `Spectra` tells when a
  tolerance table is used, for example `Recent(tolerance table of 4 points)`.
  This is also the text in the `history` of the data.
* Rust: `OperationEvent::log` and `RecipeEvent::log`.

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
  materials (PREPRO RECENT uses `tolerance_table` only with ranges).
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
