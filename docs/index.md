# rustjoy

rustjoy processes nuclear data with the NJOY2016 modules, ported to Rust.
The output is byte for byte the same as NJOY2016.

You can use rustjoy in three ways:

* **Python** (`pip install rustjoy`): data types and steps joined with `|`.
* **Rust** (the `rustjoy` crate, `rustjoy::flow`): the same API.
* **The `rustjoy` command**: a drop-in replacement for the `njoy`
  program. It reads the same input decks and writes the same files.

```python
from rustjoy import Evaluation, Reconstruct, Broaden, Heating

sn119 = Evaluation.from_file("n-050_Sn_119-ENDF8.0.endf")
pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6]) | Heating(kerma=["damage"])
pendf.to_file("sn119.pendf")
```

Each step is one NJOY module, with descriptive settings and default
values. You do not give MAT numbers or NJOY card values. rustjoy checks the
settings and the order of the steps before a module runs. All data stays
in memory, and no data is copied between steps.

Where to start:

* {doc}`install`, then {doc}`quickstart`: the first pipeline in five minutes.
* {doc}`guide/steps`: the steps and their settings.
* {doc}`guide/pipelines`: how rustjoy checks a pipeline before it runs.
* {doc}`guide/recipes`: NJOY and PREPRO steps together, with branches and joins.
* {doc}`guide/decks`: five NJOY decks next to the same work in Python.
* {doc}`migration`: from rustjoy 0.6 (recipes), and from the NJOY functions of rustjoy 0.3.
* {doc}`reference/python`: all the classes and functions.

```{toctree}
:hidden:
:maxdepth: 2
:caption: Start

install
quickstart
```

```{toctree}
:hidden:
:maxdepth: 2
:caption: User guide

guide/data
guide/steps
guide/pipelines
guide/recipes
guide/decks
guide/hooks
guide/functions
guide/errors
```

```{toctree}
:hidden:
:maxdepth: 2
:caption: Other ways to use rustjoy

rust
cli
migration
examples-validation
```

```{toctree}
:hidden:
:maxdepth: 2
:caption: Reference

reference/python
reference/names
```
