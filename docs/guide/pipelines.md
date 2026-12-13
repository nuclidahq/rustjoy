# Pipelines and checks

## Two ways to run

`data | step` runs at once. `step | step` makes a
{class}`~rustjoy.Pipeline`, which runs when you give it data:

```python
pendf = h2 | Reconstruct() | Broaden(temperatures=[296.0])   # runs now

steps = Reconstruct() | Broaden(temperatures=[296.0])        # runs later
pendf = steps(h2)
pendf = steps.run(h2, hooks=[...], threads=4)
pendf = h2 | steps
```

Python reads `h2 | a | b` as `(h2 | a) | b`: each step is a separate run.
To check and run the steps as one pipeline (one check, one set of events
for the hooks), put them in parentheses: `h2 | (a | b)`.

A pipeline is immutable. You can keep it, run it on other data, and use it
from more than one thread at the same time.

| Member | What it does |
| --- | --- |
| `run(data, hooks=(), threads=None)` | Run, and give the output of the last step |
| `run_all(data, ...)` | Run, and give the output of each step |
| `check(data)` | Check only (no module runs), and give the warnings |
| `steps`, `len(p)`, `iter(p)` | The steps |
| `input_kind`, `output_kind` | The data kinds, for example `"Evaluation"` |

`threads` is the number of threads that a module can use (default: the
number of CPUs). The output is the same for each number.

## The checks

rustjoy checks a pipeline in three stages.

1. **The data kinds.** Each step takes one kind of data and gives one
   kind. `Reconstruct() | DtfTables(...)` is a type error in mypy and
   raises {class}`~rustjoy.PipelineError` when you join the steps. In Rust,
   it does not compile.
2. **The settings.** A step checks its settings when you make it (for
   example: temperatures that increase, a known group structure). The
   error is a {class}`~rustjoy.SettingError`.
3. **The order, against the data.** Before the first module runs, rustjoy
   follows the steps on a description of the data (no module runs). An
   error is a {class}`~rustjoy.PipelineError` with the position of the
   step. Nothing runs, so you do not lose time.

The order rules:

| Rule | Example of an error |
| --- | --- |
| Broaden comes before Unresolved, ProbabilityTables, Heating and the other steps that use the final temperatures | `Heating() \| Broaden(...)` |
| Broaden starts from data at one temperature, and cannot go to a lower temperature | `Broaden(temperatures=[100.0])` on data at 296 K |
| Unresolved, ProbabilityTables, GasProduction and Heating (with no new kermas) are done once | `Unresolved() \| Unresolved()` |
| Heating does not add a partial kerma that the data has | `Heating(kerma=["damage"]) \| Heating(kerma=["damage"])` |
| Thermal does not use a reaction number (MT) that the data has | `Thermal() \| Thermal()` |
| The temperatures of a step are on the data | `Unresolved(temperatures=[600.0])` on data at 296 K |
| Neutron steps need neutron data; PhotonGroupAverage needs photon data | `Broaden(...)` on photon data |
| Reconstruct needs an evaluation with cross sections (a thermal scattering law goes to `Thermal(law=...)`) | `law \| Reconstruct()` |
| Steps that read the evaluation need it on the pointwise data | `Heating()` on `Pointwise.from_file(...)` without `with_evaluation` |
| A `Tap` does not change the data | |

The warnings do not stop a run. A hook gets them, and `check` gives them:

```python
GroupAverage(groups="lanl-30").check(pendf_at_0k)
# [(1, 'the data is at 0 K and was not broadened; use Broaden first ...')]
```

## Types

The steps are generic in their input and output types
(`Step[Pointwise, Groupwise]`), and the data types have type stubs. mypy
(or another type checker) finds a step in the wrong place before the code
runs:

```python
p = Reconstruct() | GroupAverage(groups="lanl-30")    # Pipeline[Evaluation, Groupwise]
g: Groupwise = p(h2)
p(pendf)                     # error: Argument 1 has incompatible type "Pointwise"
p | Broaden(temperatures=[300.0])    # error: Unsupported operand types for |
```
