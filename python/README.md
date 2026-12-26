# rustjoy

Nuclear data processing with the NJOY2016 modules (a Rust port). The
output is byte for byte the same as NJOY2016.

```bash
pip install rustjoy
```

```python
from rustjoy import Evaluation, Reconstruct, Broaden, Heating, GroupAverage, hooks

sn119 = Evaluation.from_file("n-050_Sn_119-ENDF8.0.endf")
pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6]) | Heating(kerma=["damage"])
pendf.to_file("sn119.pendf")

pipeline = Reconstruct() | Broaden(temperatures=[293.6]) | GroupAverage(groups="vitamin-j-175")
gendf = pipeline.run(sn119, hooks=[hooks.progress()])   # one line for each operation
```

* **Data:** `Evaluation` (one material of an ENDF file), `Library` (many),
  `Pointwise` (PENDF), `Groupwise` (GENDF) and `Product` (DTF tables, a
  POWR library, a RESXS file). `from_file`, `to_file`, `from_bytes` and
  `to_bytes` take a format: `"endf"` (default) or `"njoy-binary"`.
* **Operations:** `Reconstruct`, `Broaden`, `Unresolved`, `ProbabilityTables`,
  `Heating`, `GasProduction`, `Thermal`, `GroupAverage`,
  `PhotonGroupAverage`, `DtfTables` and `PowrLibrary`. All settings are
  keyword arguments with defaults. The functions `mix`, `resxs` and
  `scattering_law` take more than one input, or none.
* **Checks:** a bad setting is a `SettingError` when you make the operation. A
  operation in the wrong place (for example `Broaden` after `Heating`) is a
  `PipelineError` before a module runs; mypy finds a wrong data kind
  before the code runs.
* **Hooks and taps:** `hooks.progress()`, `hooks.log()`,
  `hooks.write_each(folder)` or any function get an event for each operation.
  `Tap(function=print)` looks at the data between two operations.

A run is in memory and without the GIL: no files between operations, and
Python threads can run pipelines at the same time.

The NJOY functions of rustjoy 0.3 (`reconr`, `broadr`, ...) are in
`rustjoy.njoy`.

The package also installs the `rustjoy` command, which runs an NJOY deck as
`njoy` does: `rustjoy < input`.

Source, documentation and the `prustpro` command:
<https://github.com/nuclidahq/rustjoy>

License: MIT AND BSD-3-Clause (NJOY2016).
