# Functions with more than one input

Three NJOY modules do not take one material: they are functions. Their physics is in
{doc}`../modules/mixr`, {doc}`../modules/resxsr` and {doc}`../modules/leapr`.

## mix (MIXR)

Mix the cross sections of materials, for example to make an element:

```python
from rustjoy import mix, Mix

b = b10 | Reconstruct()
m = mix([(h2_pendf, 0.99), (b, 0.01)], Mix(description="99% H-2 and 1% B-10"))
```

The parts are (pointwise data, weight). The parts must be at the same
temperature. See {class}`~rustjoy.Mix` for the settings.

## resxs (RESXSR)

The resonance cross sections of materials, on one energy grid, for
hyper-fine flux calculations:

```python
from rustjoy import resxs, Resxs

p = sn119 | Reconstruct() | Broaden(temperatures=[293.6, 600.0])
r = resxs([("sn119", p)], Resxs(min_energy=1.0, max_energy=1000.0))
r.to_file("resxs.bin")
```

The names in the file have 8 characters or less.

## scattering_law (LEAPR)

A thermal scattering law S(alpha, beta) from a phonon frequency spectrum.
The result is an `Evaluation` for `Thermal(law=...)`:

```python
from rustjoy import scattering_law, ScatteringLaw, ScatteringTemperature
from rustjoy.operations import Thermal

law = scattering_law(ScatteringLaw(
    mat=101, za=1001.0, mass_ratio=0.99917, free_cross_section=20.478, atoms=2,
    alpha=[0.01, 0.1, 1.0, 10.0],
    beta=[0.0, 0.5, 1.0, 2.0, 4.0],
    temperatures=[ScatteringTemperature(
        temperature=296.0,
        spectrum_interval=0.005,
        spectrum=[0.0, 1.0, 2.0, 1.0, 0.5, 0.0],
        translational_weight=0.05,
        continuous_weight=0.95,
    )],
))
law.to_file("h-in-something.endf")
```

A secondary scatterer is a {class}`~rustjoy.SecondaryScatterer`, with the
model `"tabulated"`, `"free-gas"` or `"diffusion"`.
