# Migration from rustjoy 0.x

rustjoy 1.0 changes the Python API. The functions of 0.x (one for each
NJOY module, with the NJOY card values) are still there, in
{mod}`rustjoy.njoy`.

## The fast way

Change the import:

```python
# 0.x
import rustjoy
# 1.0
from rustjoy import njoy as rustjoy
```

`rustjoy.NjoyError` is now `rustjoy.njoy.NjoyError` (the same class as
{class}`rustjoy.NjoyError`).

## The new way

| 0.x | 1.0 |
| --- | --- |
| `Tape.from_file(f)`, then `to_binary` | `Evaluation.from_file(f)` |
| `reconr(endf, mat=5046, err=0.001)` | `Reconstruct(tolerance=0.001)` |
| `broadr(endf, pendf, mat=5046, temperatures=[293.6], errthn=0.001)` | `Broaden(temperatures=[293.6])` |
| `unresr(endf, pendf, mat=..., temperatures=..., sigma_zeros=[1e10])` | `Unresolved()` |
| `heatr(endf, pendf, mat=..., partial_kermas=[302, 444])` | `Heating(kerma=["elastic", "damage"])` |
| `gaspr(endf, pendf)` | `GasProduction()` |
| `thermr(None, pendf, mat=..., iinc=1, mtref=221, ...)` | `Thermal()` |
| `thermr(law, pendf, mat_thermal=58, iinc=2, mtref=227, ...)` | `Thermal(law=law, reaction=227)` |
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

The steps give the same tapes as the functions (the tests check this).
`data.tape` gives the NJOY tape for the functions of {mod}`rustjoy.njoy`.

ERRORR, COVR, PLOTR, VIEWR and ACER do not have steps yet. Use their
functions in {mod}`rustjoy.njoy` (`errorr`, `covr`, `plotr`, `viewr` and
the `acer_*` functions) on `data.tape`.
