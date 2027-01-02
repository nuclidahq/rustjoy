# Migration

## From rustjoy 0.6

The next release adds recipes ({doc}`guide/recipes`): the NJOY operations and the
PREPRO operations in one pipeline, with forks (`&`) and joins (`Merger`). The
0.6.0 code works with no change: the functions of `rustjoy.prustpro` and the
plain pipelines made of 0.6.0 operations give the same bytes as in 0.6.0.

### Steps are now operations

The names with "step" now say "operation", in Python and in Rust. The old
names still work, but they are deprecated: in Python each one gives a
`DeprecationWarning`. Change them to the new names:

| 0.6.0 name | New name |
| --- | --- |
| `rustjoy.steps` | `rustjoy.operations` |
| `Step` (and `Step(function)`) | `Operation` (and `Operation(function)`) |
| `StepEvent` | `OperationEvent` |
| `event.step`, `record.step`, `error.step` | `event.operation`, `record.operation`, `error.operation` |
| `Pipeline.steps`, `Pipeline(steps=...)` | `Pipeline.operations`, `Pipeline(operations=...)` |

To find the old names in your code, run it with the warnings as errors:

```bash
python -W error::DeprecationWarning my_script.py
```

The error messages now start with `operation N (...)`, not `step N (...)`.
A Python function operation now describes itself as `Operation(name)`, not
`Step(name)` (in `describe()`, `paths`, the hooks and `record.operation`).
Code that reads the message text must change; code that reads
`error.position` and `error.operation` needs no change.

In Rust:

| 0.6.0 name | New name |
| --- | --- |
| `flow::step`, `flow::steps` | `flow::operation`, `flow::operations` |
| `Step`, `DynStep`, `StepEvent` | `Operation`, `DynOperation`, `OperationEvent` |
| `Step::steps` (the method to implement) | `Operation::operations` |
| `Pipeline::steps`, `Runner::run_steps` | `Pipeline::operations`, `Runner::run_operations` |
| the `step` field of `FlowError`, `Record` and `StepEvent` | `operation` |

The compiler gives a warning for the old fields, methods and `StepEvent`.
It cannot give one for the old trait and module names. The new field
`operation` breaks two kinds of code: a pattern that gives all the fields
of a `FlowError` variant (add `..`), and a `Record { ... }` literal (use
`Record::new`).

### Recipes

| 0.6.0 | With recipes |
| --- | --- |
| `from rustjoy import Reconstruct, ...` and `from rustjoy.prustpro import Linear, ...` | `from rustjoy.operations import *` (both; `from rustjoy import ...` still works) |
| `prustpro.recent(tape, ..., ranges=[(1, 9999)])` | `Recent(..., ranges=ALL)` (the operations now have `ranges` and `by_za`) |
| NJOY in a thread, PREPRO in another, then join | `(prepro & njoy) \| Merger(requests)` with `threads=2` or more |
| `merger([a, b], requests=r)` | `(a & b) \| Merger(r)` |
| `merger([t], requests=r)` | `Select(r)` |
| `linearize_mf9(t)`, then a test for `None` | `(Keep() & Sixpak()) \| Merger(r)` (a `Merger` skips `None`) |
| A Python function between two runs | `Operation(function)` in the recipe |
| `pipeline.run_all(data)` (all the outputs stay in memory) | `hooks.write_each(folder)`: each output is written, then freed (`run_all` takes no recipe) |

In Rust, `Linear`, `Recent` and `Sigma1` of `rustjoy::flow` have the new
public fields `ranges` and `by_za`. Code that makes these operations with
`..Default::default()` needs no change; code that gives all the fields must
add them. The recipes are in `rustjoy::flow::recipe`.

### The NIS pipeline

The NIS pipeline adds MF10/MT5 (the residual production) after its
last MERGER, from the SIGMA1 tape. In a recipe, the operation comes before the
last `Select`, and it reads the MT5 data of its own input: that input still
has the MT5 data of SIGMA1 (MF3 and MF6), and the last `Select` then takes
out MF6. The output is byte for byte the same as the NIS pipeline of functions. The
test `python/tests/integration/test_recipe_nis.py` checks this on Ar-37 and
Ni-63 when `NIS_DIR` is a NIS checkout (for the MT5 function and the group
bounds), and the NJOY2016 test resources are there. Without them, it
checks the recipe with no MT5 operation, or it skips.

The same test file also runs the UKAEA input decks of NIS with the Fortran
programs (NJOY2016 and PREPRO), and compares their output with the recipe:
set `NIS_DECKS_DIR`, `NJOY2016_EXE`, `PREPRO_BIN` and `NIS_DIR`. The output
is byte for byte the same on Ni-63, Ar-37, Fe-56, U-238 (JENDL-3.3) and
U-235 (ENDF/B-VIII.0), with one fix to the SIXPAK deck of NIS. SIXPAK reads
its range line with the format `(I6,2X,I3,I6,2X,I3)`, so the deck line
`1    1  9999  999` (no leading spaces) asks for MT 999 to 999, and SIXPAK
makes no MF9 data. The deck means MAT 1–9999 and MT 1–999:
`     1    1  9999  999`. The test uses that line until the NIS deck has it.

## From rustjoy 0.3

rustjoy 0.4 changes the Python API. The functions of 0.3 (one for each
NJOY module, with the NJOY card values) are still there, in
{mod}`rustjoy.njoy`.

### The fast way

Change the import:

```python
# 0.3
import rustjoy
# 0.4
from rustjoy import njoy as rustjoy
```

`rustjoy.NjoyError` is now `rustjoy.njoy.NjoyError` (the same class as
{class}`rustjoy.NjoyError`).

### The new way

| 0.3 | 0.4 |
| --- | --- |
| `Tape.from_file(f)`, then `to_binary` | `Evaluation.from_file(f)` |
| `reconr(endf, mat=5046, err=0.001)` | `Reconstruct(tolerance=0.001)` |
| `broadr(endf, pendf, mat=5046, temperatures=[293.6], errthn=0.001)` | `Broaden(temperatures=[293.6])` |
| `unresr(endf, pendf, mat=..., temperatures=..., sigma_zeros=[1e10])` | `Unresolved()` |
| `heatr(endf, pendf, mat=..., partial_kermas=[302, 444])` | `Heating(kerma=["elastic", "damage"])` |
| `gaspr(endf, pendf)` | `GasProduction()` |
| `thermr(None, pendf, mat=..., iinc=1, mtref=221, ...)` | `Thermal()` |
| `thermr(law, pendf, mat_thermal=58, iinc=2, mtref=227, ...)` | `Thermal(law=law, reaction=227, atoms=1)` |
| `purr(endf, pendf, mat=..., nbin=20, nladr=64, ...)` | `ProbabilityTables()` |
| `groupr(endf, pendf, mat=..., ign=3, iwt=3, lord=3, ...)` | `GroupAverage(groups="lanl-30")` |
| `gaminr(endf, pendf, materials=..., igg=3, ...)` | `PhotonGroupAverage(groups="lanl-12")` |
| `dtfr(gendf, pendf, ...)` | `DtfTables(layout=...)` |
| `powr(gendf, lib=1, ...)` | `PowrLibrary.fast()` |
| `mixr(tapes, materials=[(128, 0.99), ...], ...)` | `mix([(pendf, 0.99), ...])` |
| `resxsr(tapes, materials=..., efirst=1, elast=1000, ...)` | `resxs([("sn119", pendf)], Resxs(min_energy=1, max_energy=1000))` |
| `leapr(mat=..., spr=..., npr=..., ...)` | `scattering_law(ScatteringLaw(...))` |
| `to_text(pendf).to_file("tape35")` | `pendf.to_file("tape35")` |
| `pendf.listing` | `pendf.log`, `pendf.history[-1].listing` |

The operations give the same tapes as the functions (the tests check this).
`data.tape` gives the NJOY tape for the functions of {mod}`rustjoy.njoy`.

ERRORR, COVR, PLOTR, VIEWR, ACER, MATXSR, WIMSR and CCCCR do not have operations yet. Use
their functions in {mod}`rustjoy.njoy` (`errorr`, `covr`, `plotr`, `viewr`,
`matxsr`, `wimsr`, `ccccr` and the `acer_*` functions) on `data.tape`.
