# Quick start

The ENDF files in these examples are in
[`examples/endf`](https://github.com/nuclidahq/rustjoy/tree/main/examples/endf).

## Read an evaluation

```python
from rustjoy import Evaluation

h2 = Evaluation.from_file("n-001_H_002-ENDF8.0.endf")
print(h2)          # <Evaluation H2 (neutron)>
print(h2.name, h2.za, h2.awr)
```

An {class}`~rustjoy.Evaluation` is one material. A file with many
materials is a {class}`~rustjoy.Library`.

## Run operations

`data | operation` runs the operation at once and gives its output:

```python
from rustjoy.operations import Reconstruct, Broaden

pendf = h2 | Reconstruct() | Broaden(temperatures=[296.0, 600.0])
print(pendf)                   # <Pointwise H2 at 296 K, 600 K>
print(pendf.temperatures)      # [296.0, 600.0]
pendf.to_file("h2.pendf")      # ENDF text
```

## Make a pipeline

`operation | operation` makes a {class}`~rustjoy.operations.Pipeline`. A pipeline does not run
until you give it data. You can keep it and use it again:

```python
from rustjoy.operations import GroupAverage

to_groups = Reconstruct() | Broaden(temperatures=[296.0]) | GroupAverage(groups="lanl-30")
print(to_groups)

gendf = to_groups(h2)          # or to_groups.run(h2), or h2 | to_groups
gendf.to_file("h2.gendf")
```

## See each operation

A hook is a function that gets an event before and after each operation:

```python
from rustjoy import hooks

gendf = to_groups.run(h2, hooks=[hooks.progress()])
# [1/3] Reconstruct(tolerance 0.001) ... 0.01 s
# [2/3] Broaden(296 K) ... 0.02 s
# [3/3] GroupAverage(lanl-30) ... 0.05 s
```

## Find mistakes before a run

```python
from rustjoy.operations import Heating

Broaden(temperatures=[600.0, 300.0])
# SettingError: Broaden: the temperatures must increase, not 600, 300 K

h2 | Reconstruct() | (Broaden(temperatures=[296.0]) | Heating() | Broaden(temperatures=[600.0]))
# PipelineError: operation 3 (Broaden(600 K)): Broaden must come before Heating: the data already has the result of Heating
```

## Next

* {doc}`guide/data`: the data types and the file formats.
* {doc}`guide/operations`: all the operations and their settings.
* {doc}`guide/pipelines`: pipelines and the checks.
