# Operations

An operation is one NJOY module with its settings. All settings are keyword
arguments with default values. The units are eV, K and barns.

| Operation | NJOY | Input | Output | What it does |
| --- | --- | --- | --- | --- |
| {class}`~rustjoy.operations.Reconstruct` | RECONR | Evaluation | Pointwise | Pointwise cross sections from the resonance parameters, at 0 K |
| {class}`~rustjoy.operations.Broaden` | BROADR | Pointwise | Pointwise | Doppler broadening to one or more temperatures |
| {class}`~rustjoy.operations.Unresolved` | UNRESR | Pointwise | Pointwise | Self-shielded cross sections in the unresolved range (Bondarenko) |
| {class}`~rustjoy.operations.ProbabilityTables` | PURR | Pointwise | Pointwise | Probability tables in the unresolved range (Monte Carlo) |
| {class}`~rustjoy.operations.Heating` | HEATR | Pointwise | Pointwise | Heating (kerma) and damage energy |
| {class}`~rustjoy.operations.GasProduction` | GASPR | Pointwise | Pointwise | Gas production (MT203 to MT207) |
| {class}`~rustjoy.operations.Thermal` | THERMR | Pointwise | Pointwise | Thermal scattering: free gas or a scattering law |
| {class}`~rustjoy.operations.GroupAverage` | GROUPR | Pointwise | Groupwise | Group-averaged neutron cross sections and matrices |
| {class}`~rustjoy.operations.PhotonGroupAverage` | GAMINR | Pointwise (photon) | Groupwise | Group-averaged photon cross sections |
| {class}`~rustjoy.operations.DtfTables` | DTFR | Groupwise | Product | DTF transport tables |
| {class}`~rustjoy.operations.PowrLibrary` | POWR | Groupwise | Product | EPRI-CELL and EPRI-CPM libraries |

The physics of each module, its equations and its limits are in {doc}`../modules/index`.

## Make and change an operation

```python
from rustjoy.operations import Broaden

b = Broaden(temperatures=[293.6, 600.0], tolerance=0.002)
b.describe()                       # 'Broaden(293.6, 600 K)'
b2 = b.replace(temperatures=[900.0])
```

An operation is frozen: you cannot change it, but `replace` gives a changed
copy. A bad value raises {class}`~rustjoy.errors.SettingError` when you make the
operation.

## Names in place of numbers

The settings take names where NJOY takes numbers:

* **Group structures**: `GroupAverage(groups="vitamin-j-175")`, or the
  group bounds in eV. See {doc}`../reference/names`.
* **Weight functions**: `weight="1/e"`, a list of TAB1 numbers, or
  {class}`~rustjoy.operations.ThermalFissionWeight`.
* **Partial kermas**: `Heating(kerma=["damage", "elastic"])`. `"mt-450"`
  or `450` gives another MT number.
* **Listing levels**: `Heating(listing="checks")`; `detailed_listing=True`
  for the other operations.

## Examples

The NIS deck (Sn-119 at 293.6 K):

```python
from rustjoy import Evaluation
from rustjoy.operations import (Reconstruct, Broaden, Unresolved, Heating,
                                GasProduction)

sn119 = Evaluation.from_file("n-050_Sn_119-ENDF8.0.endf")
heating = Heating(
    kerma=["elastic", "nonelastic", "inelastic", "fission", "disappearance", "proton", "alpha"],
    local_photons=True,
)
pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6]) | Unresolved() | heating | GasProduction()
```

Thermal scattering of hydrogen in ZrH:

```python
law = Evaluation.from_file("tape30")             # the S(alpha, beta) law
pendf = zr | Reconstruct() | Broaden(temperatures=[296.0]) | Thermal(law=law, reaction=227, atoms=1)
```

With a law, always give `atoms`, the number of scattering atoms in the molecule (see
{doc}`../modules/thermr`).

A 30-group library and DTF tables:

```python
from rustjoy.operations import GroupAverage, DtfTables

tables = pendf | GroupAverage(groups="lanl-30") | DtfTables.claw(tables=5, groups=30)
tables.to_file("h2.dtf")
```

A POWR fast library:

```python
from rustjoy.operations import PowrLibrary

lib = pendf | GroupAverage(groups="gam-i-68", legendre_order=1) | PowrLibrary.fast()
```

Photon data needs the form factors (MF27). Older libraries keep them on
another tape:

```python
from rustjoy import Library
from rustjoy.operations import PhotonGroupAverage

photons = Library.from_file("tape30")
form_factors = Library.from_file("tape32")
g = photons["H"] | Reconstruct() | PhotonGroupAverage(groups="lanl-12", form_factors=form_factors["H"])
```

The settings of each operation are in {doc}`../reference/python`.
