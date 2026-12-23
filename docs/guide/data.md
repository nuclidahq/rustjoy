# Data and files

## The data types

| Type | What it is | NJOY name | Made by |
| --- | --- | --- | --- |
| {class}`~rustjoy.Evaluation` | One material of an evaluated file | ENDF tape | `from_file`, `scattering_law` |
| {class}`~rustjoy.Library` | Many evaluations | ENDF tape | `from_file`, `Library.merge` |
| {class}`~rustjoy.Pointwise` | Pointwise cross sections of one material | PENDF tape | `Reconstruct` and the other pointwise operations, `mix` |
| {class}`~rustjoy.Groupwise` | Group-averaged cross sections of one material | GENDF tape | `GroupAverage`, `PhotonGroupAverage` |
| {class}`~rustjoy.Product` | An end product for another code | DTF tables, POWR or RESXS file | `DtfTables`, `PowrLibrary`, `resxs` |

The data is immutable: an operation never changes its input, it gives new data.
An operation does not copy the data of its input; only new results take new
memory.

Each type with a material has `name` (for example `"U235"`), `za`, `awr`
(the mass ratio to the neutron), `isomer`, `kind` (`"neutron"`, `"photon"`
or `"thermal-scattering"`) and `mat` (the ENDF MAT number; the operations find
it themselves, so you do not need it).

`Evaluation`, `Pointwise` and `Groupwise` can tell which sections they have.
This is fast, because rustjoy reads the section numbers one time, when it makes
the data:

```python
pendf.has_section(mf=10, mt=5)   # False
pendf.sections                   # [(1, 451), (2, 151), (3, 1), ...]
```

## Processed data

`Pointwise`, `Groupwise` and `Product` keep a record of how they were made:

```python
pendf = h2 | Reconstruct() | Broaden(temperatures=[296.0])
pendf.temperatures         # [296.0]
[r.operation for r in pendf.history]
# ['Reconstruct(tolerance 0.001)', 'Broaden(296 K)']
print(pendf.log)           # the NJOY listings of all the operations
print(pendf.history[1].listing)
```

Some operations also make plot tapes (for PLOTR). They are in `plots`, a list
of (name, tape), and `plot(name)` gives the last one with that name:

```python
pendf = pendf | Heating(plot=True)
pendf.plot("heating").to_file("heating.plot")
```

`Pointwise.evaluation` is the evaluation that the data came from, and
`Groupwise.pointwise` is the pointwise data. Operations such as `Heating` need
the evaluation. Data that you read from a file has no evaluation: join it
with `with_evaluation`:

```python
pendf = Pointwise.from_file("h2.pendf").with_evaluation(h2)
```

## Libraries

```python
from rustjoy import Library

lib = Library.from_file("tape30")
lib.names          # ['H', 'He', ...]
lib["H"]           # by name (case is ignored)
lib[1]             # by MAT number
"U" in lib
for e in lib: ...
lib.at(0)          # by position
Library.merge([h2, sn119]).to_file("two.endf")
```

An operation takes one material, so give it `lib["U235"]`, not `lib`.

## Files and formats

| Method | What it does |
| --- | --- |
| `Type.from_file(path, format=None)` | Read a file |
| `Type.from_bytes(data, format=None)` | Read bytes |
| `data.to_file(path, format=None)` | Write a file |
| `data.to_bytes(format=None)` | Give the bytes |

The formats are:

| Name | What it is |
| --- | --- |
| `"endf"` | ENDF text (the default) |
| `"njoy-binary"` | NJOY blocked binary (the form that NJOY uses between modules) |

When you read without a format, rustjoy finds it from the bytes. When you
write without a format, rustjoy uses the file extension (`.bin` is
`"njoy-binary"`), else `"endf"`. {func}`rustjoy.formats` gives the names.

A `Product` has its own format (DTF text, the POWR text or the RESXS
binary file): `to_file` writes it, and `what` tells which it is.

The formats are in a registry, so a new format (for example GNDS) can be
added later. The operations do not change when a format is added.

## The NJOY tape

`data.tape` is the NJOY tape of the data (a {class}`rustjoy.njoy.Tape`),
for the functions of {mod}`rustjoy.njoy`.
