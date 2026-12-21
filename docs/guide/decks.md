# From NJOY decks to Python

This page shows five NJOY input decks next to the same work in Python. The
decks are in the `examples` folder of the repository. Each Python version
writes the same files as its deck, byte for byte. A test runs the code on
this page and compares the files with the NJOY2016 checksums
(`python/tests/examples/test_docs_decks.py`).

## The general rules

| In an NJOY deck | In Python |
| --- | --- |
| A tape unit (`20`, `-21`) | A variable (`sn119`, `pendf`) |
| `moder 20 -21`, to read an ENDF tape | `Evaluation.from_file("tape20")` |
| `moder -24 30`, to write a text tape | `pendf.to_file("tape30")` |
| Negative units (binary tapes) | Not necessary: the data stays in memory |
| The MAT number on each card | Not necessary: each operation uses the material of its input |
| A module and its cards | An operation and its keyword settings |
| The output tape of one module is the input tape of the next | `\|` between the operations |
| The same input tape in two modules | The same variable, used two times |
| Numbers for options (`iwt=2`) | Names (`weight="constant"`) |
| A card value that is the default | Not necessary: the settings have the same defaults as NJOY |

The Python code reads `tape20` and writes `tape30` so that you can compare
it with the deck. In your own code, use the names of your files.

## 1. Gas production (B-10)

RECONR, BROADR and GASPR, then a text tape (`examples/b10-gaspr`).

<!-- example: b10-gaspr -->
:::{container} deck-and-python

```text
moder
20 -21
reconr
-21 -22
'  '/
525 0 /
1.e-3 /
0 /
broadr
-21 -22 -23
525 1 0 0 0. /
1.e-3 /
293.6 /
0 /
gaspr
-21 -23 -22 /
moder
-22 40
stop
```

```python
from rustjoy import Evaluation
from rustjoy.operations import (Broaden,
                                GasProduction,
                                Reconstruct)

b10 = Evaluation.from_file("tape20")

pendf = (
    b10
    | Reconstruct(label="  ")
    | Broaden(temperatures=[293.6])
    | GasProduction()
)

pendf.to_file("tape40")
```

:::

* The tolerance `1.e-3` of RECONR and BROADR is the default, so the code
  does not give it.
* The deck writes the GASPR tape on unit 22, over the RECONR tape. In
  Python, each operation gives new data, and no data is overwritten.

## 2. Heating and damage (Sn-119)

RECONR, BROADR and HEATR with four partial kermas (`examples/sn119-heatr`,
NJOY2016 test 79).

<!-- example: sn119-heatr -->
:::{container} deck-and-python

```text
moder
    20 -21
reconr
    -21 -22
    'pendf tape for ENDF/B-VIII Sn122'/
    5046 0 0/
    .001/
    0/
broadr
    -21 -22 -23
    5046 1/
    .001/
    296 /
    0/
heatr
    -21 -23 -24/
    5046 4 0 0 0 1/
    302 402 443 444 /
moder
    -24 30
stop
```

```python
from rustjoy import Evaluation
from rustjoy.operations import (Broaden, Heating,
                                Reconstruct)

sn119 = Evaluation.from_file("tape20")

heating = Heating(
    kerma=["elastic", "capture",
           "kinematic", "damage"],
    listing="long",
)
pendf = (
    sn119
    | Reconstruct(
        label="pendf tape for ENDF/B-VIII Sn122")
    | Broaden(temperatures=[296.0])
    | heating
)

pendf.to_file("tape30")
```

:::

* The partial kermas have names in place of MT numbers: 302 is
  `"elastic"`, 402 is `"capture"`, 443 is `"kinematic"` and 444 is
  `"damage"`. The MT numbers also work: `kerma=[302, 402, 443, 444]`.
* `iprint=1` on the HEATR card is `listing="long"`.

## 3. Three temperatures and the unresolved range (Pu-241)

BROADR at three temperatures, then UNRESR, HEATR and PURR
(`examples/pu241-unresr`, NJOY2016 test 19 without ACER).

<!-- example: pu241-unresr -->
:::{container} deck-and-python

```text
 moder
 20 -21/
 reconr
 -21 -22/
 'pendf tape for pu-241 from endf/b-vi.3'/
 9443 3/
 .02/
 '94-pu-241 from endf/b-vi.3'/
 'processed by the njoy nuclear data processing system'/
 'see original endf/b-iv tape for details of evaluation'/
 0/
 broadr
 -21 -22 -23/
 9443 3 0 1 0/
 .02/
 293.6 900. 2100./
 0/
 unresr
 -21 -23 -24/
 9443 3 7 1/
 293.6 900 2100/
 1.e10 1.e5 1.e4 1000. 100. 10. 1/
 0/
 heatr
 -21 -24 -25/
 9443 3/
 302 318 402/
 purr
 -21 -25 -26/
 9443 3 7 20 4/
 293.6 900 2100/
 1.e10 1.e5 1.e4 1000. 100. 10. 1/
 0/
 moder
 -26 29/
 stop
```

```python
from rustjoy import Evaluation
from rustjoy.operations import (Broaden, Heating,
                                ProbabilityTables,
                                Reconstruct,
                                Unresolved)

pu241 = Evaluation.from_file("tape20")

sigma_zeros = [1e10, 1e5, 1e4, 1000.0,
               100.0, 10.0, 1.0]

reconstruct = Reconstruct(
    tolerance=0.02,
    label="pendf tape for pu-241 from endf/b-vi.3",
    description=[
        "94-pu-241 from endf/b-vi.3",
        "processed by the njoy nuclear data "
        "processing system",
        "see original endf/b-iv tape for details "
        "of evaluation",
    ],
)
broaden = Broaden(
    temperatures=[293.6, 900.0, 2100.0],
    tolerance=0.02,
    bootstrap=True,
)
pendf = (
    pu241
    | reconstruct
    | broaden
    | Unresolved(sigma_zeros=sigma_zeros,
                 detailed_listing=True)
    | Heating(kerma=["elastic", "fission",
                     "capture"])
    | ProbabilityTables(sigma_zeros=sigma_zeros,
                        ladders=4)
)

pendf.to_file("tape29")
```

:::

* UNRESR and PURR use the temperatures of their input, so you give the
  temperatures one time only, in `Broaden`.
* `istrap=1` on the BROADR card is `bootstrap=True`.
* `iprint=1` on the UNRESR card is `detailed_listing=True`.

## 4. Group averages with your own group bounds (Fe)

BROADR, then GROUPR two times on the same tape, with 140 groups and a
constant weight (`examples/fe-groupr`, NJOY2016 test 60).

<!-- example: fe-groupr -->
:::{container} deck-and-python

```text
--
-- Sample input file provided by Larry Greenwood (PNNL) for
-- processing IRDFF-II files through GROUPR and ERRORR.
--
-- - modified to stop after GROUPR ... rename as inp1
--
 moder
  20 -21 /
 reconr
  -21 -22 /
  'PENDF for data from IRDF2' /
  2600 /
  .10 /
  0 /
 broadr / Doppler broaden XS
  -21 -22 -23 /
 2600 1 0 0 293.6 /
  0.001 6.0e+7 0.003 /
  300. /
  0 /
 groupr / Prepare multigroup XS
  -21 -23 0 31 /
 2600 1 0 2 0 1 1 1 /
  'Fe Reactions' /
  300. /
  1.e+10 /
  140 /
 1.0000E-04 1.0000E-03 1.0000E-02 2.3000E-02 5.0000E-02 7.6000E-02 1.1500E-01
 1.7000E-01 2.5500E-01 3.8000E-01 5.5000E-01 8.4000E-01 1.2750E+00 1.9000E+00
 2.8000E+00 4.2500E+00 6.3000E+00 9.2000E+00 1.3500E+01 2.1000E+01 3.0000E+01
 4.5000E+01 6.9000E+01 1.0000E+02 1.3500E+02 1.7000E+02 2.2000E+02 2.8000E+02
 3.6000E+02 4.5000E+02 5.7500E+02 7.6000E+02 9.6000E+02 1.2750E+03 1.6000E+03
 2.0000E+03 2.7000E+03 3.4000E+03 4.5000E+03 5.5000E+03 7.2000E+03 9.2000E+03
 1.2000E+04 1.5000E+04 1.9000E+04 2.5500E+04 3.2000E+04 4.0000E+04 5.2500E+04
 6.6000E+04 8.8000E+04 1.1000E+05 1.3500E+05 1.6000E+05 1.9000E+05 2.2000E+05
 2.5500E+05 2.9000E+05 3.2000E+05 3.6000E+05 4.0000E+05 4.5000E+05 5.0000E+05
 5.5000E+05 6.0000E+05 6.6000E+05 7.2000E+05 7.8000E+05 8.4000E+05 9.2000E+05
 1.0000E+06 1.2000E+06 1.4000E+06 1.6000E+06 1.8000E+06 2.0000E+06 2.3000E+06
 2.6000E+06 2.9000E+06 3.3000E+06 3.7000E+06 4.1000E+06 4.5000E+06 5.0000E+06
 5.5000E+06 6.0000E+06 6.7000E+06 7.4000E+06 8.2000E+06 9.0000E+06 1.0000E+07
 1.1000E+07 1.2000E+07 1.3000E+07 1.4000E+07 1.5000E+07 1.6000E+07 1.7000E+07
 1.8000E+07 1.9000E+07 2.0000E+07 2.1000E+07 2.2000E+07 2.3000E+07 2.4000E+07
 2.5000E+07 2.6000E+07 2.7000E+07 2.8000E+07 2.9000E+07 3.0000E+07 3.1000E+07
 3.2000E+07 3.3000E+07 3.4000E+07 3.5000E+07 3.6000E+07 3.7000E+07 3.8000E+07
 3.9000E+07 4.0000E+07 4.1000E+07 4.2000E+07 4.3000E+07 4.4000E+07 4.5000E+07
 4.6000E+07 4.7000E+07 4.8000E+07 4.9000E+07 5.0000E+07 5.1000E+07 5.2000E+07
 5.3000E+07 5.4000E+07 5.5000E+07 5.6000E+07 5.7000E+07 5.8000E+07 5.9000E+07
 6.0000E+07 /
 10 /
  0 /
  0 /
 groupr / Prepare multigroup XS
  -21 -23 0 32 /
 2600 1 0 2 0 1 1 1 /
  'Fe Reactions' /
  300.0 /
  1.e+10 /
  140 /
 1.0000E-04 1.0000E-03 1.0000E-02 2.3000E-02 5.0000E-02 7.6000E-02 1.1500E-01
 1.7000E-01 2.5500E-01 3.8000E-01 5.5000E-01 8.4000E-01 1.2750E+00 1.9000E+00
 2.8000E+00 4.2500E+00 6.3000E+00 9.2000E+00 1.3500E+01 2.1000E+01 3.0000E+01
 4.5000E+01 6.9000E+01 1.0000E+02 1.3500E+02 1.7000E+02 2.2000E+02 2.8000E+02
 3.6000E+02 4.5000E+02 5.7500E+02 7.6000E+02 9.6000E+02 1.2750E+03 1.6000E+03
 2.0000E+03 2.7000E+03 3.4000E+03 4.5000E+03 5.5000E+03 7.2000E+03 9.2000E+03
 1.2000E+04 1.5000E+04 1.9000E+04 2.5500E+04 3.2000E+04 4.0000E+04 5.2500E+04
 6.6000E+04 8.8000E+04 1.1000E+05 1.3500E+05 1.6000E+05 1.9000E+05 2.2000E+05
 2.5500E+05 2.9000E+05 3.2000E+05 3.6000E+05 4.0000E+05 4.5000E+05 5.0000E+05
 5.5000E+05 6.0000E+05 6.6000E+05 7.2000E+05 7.8000E+05 8.4000E+05 9.2000E+05
 1.0000E+06 1.2000E+06 1.4000E+06 1.6000E+06 1.8000E+06 2.0000E+06 2.3000E+06
 2.6000E+06 2.9000E+06 3.3000E+06 3.7000E+06 4.1000E+06 4.5000E+06 5.0000E+06
 5.5000E+06 6.0000E+06 6.7000E+06 7.4000E+06 8.2000E+06 9.0000E+06 1.0000E+07
 1.1000E+07 1.2000E+07 1.3000E+07 1.4000E+07 1.5000E+07 1.6000E+07 1.7000E+07
 1.8000E+07 1.9000E+07 2.0000E+07 2.1000E+07 2.2000E+07 2.3000E+07 2.4000E+07
 2.5000E+07 2.6000E+07 2.7000E+07 2.8000E+07 2.9000E+07 3.0000E+07 3.1000E+07
 3.2000E+07 3.3000E+07 3.4000E+07 3.5000E+07 3.6000E+07 3.7000E+07 3.8000E+07
 3.9000E+07 4.0000E+07 4.1000E+07 4.2000E+07 4.3000E+07 4.4000E+07 4.5000E+07
 4.6000E+07 4.7000E+07 4.8000E+07 4.9000E+07 5.0000E+07 5.1000E+07 5.2000E+07
 5.3000E+07 5.4000E+07 5.5000E+07 5.6000E+07 5.7000E+07 5.8000E+07 5.9000E+07
 6.0000E+07 /
 40240510 5 '(n,x) 24051 production'/
 40250540 5 '(n,x) 25054 production'/
 40250560 5 '(n,x) 25056 production'/
 40260530 5 '(n,x) 26053 production'/
  0 /
  0 /
--
--
 stop
```

```python
from rustjoy import Evaluation
from rustjoy.operations import (Broaden,
                                GroupAverage,
                                Reconstruct)

fe = Evaluation.from_file("tape20")

# The 141 group bounds (eV) of the deck
groups = [
    1.0e-4, 1.0e-3, 1.0e-2, 2.3e-2, 5.0e-2,
    7.6e-2, 1.15e-1, 1.7e-1, 2.55e-1, 3.8e-1,
    5.5e-1, 8.4e-1, 1.275, 1.9, 2.8, 4.25,
    6.3, 9.2, 13.5, 21.0, 30.0, 45.0, 69.0,
    100.0, 135.0, 170.0, 220.0, 280.0, 360.0,
    450.0, 575.0, 760.0, 960.0, 1275.0,
    1600.0, 2000.0, 2700.0, 3400.0, 4500.0,
    5500.0, 7200.0, 9200.0, 1.2e4, 1.5e4,
    1.9e4, 2.55e4, 3.2e4, 4.0e4, 5.25e4,
    6.6e4, 8.8e4, 1.1e5, 1.35e5, 1.6e5,
    1.9e5, 2.2e5, 2.55e5, 2.9e5, 3.2e5,
    3.6e5, 4.0e5, 4.5e5, 5.0e5, 5.5e5,
    6.0e5, 6.6e5, 7.2e5, 7.8e5, 8.4e5,
    9.2e5, 1.0e6, 1.2e6, 1.4e6, 1.6e6,
    1.8e6, 2.0e6, 2.3e6, 2.6e6, 2.9e6,
    3.3e6, 3.7e6, 4.1e6, 4.5e6, 5.0e6,
    5.5e6, 6.0e6, 6.7e6, 7.4e6, 8.2e6,
    9.0e6,
    *(1.0e6 * mev for mev in range(10, 61)),
]

pendf = (
    fe
    | Reconstruct(
        tolerance=0.1,
        label="PENDF for data from IRDF2")
    | Broaden(
        temperatures=[300.0],
        start_temperature=293.6,
        tolerance=0.001,
        max_energy=6e7,
        max_tolerance=0.003)
)

group = GroupAverage(
    groups=groups,
    weight="constant",
    legendre_order=0,
    temperatures=[300.0],
    title="Fe Reactions",
    detailed_listing=True,
    reactions=[(10, None)],
)
(pendf | group).to_file("tape31")

# The same settings, other reactions
production = group.replace(reactions=[
    (40240510, 5), (40250540, 5),
    (40250560, 5), (40260530, 5),
])
(pendf | production).to_file("tape32")
```

:::

* The deck gives the group bounds two times. In Python, the bounds are one
  list, and `replace` gives a copy of the operation with other reactions.
* The same `pendf` goes into the two `GroupAverage` operations. RECONR and
  BROADR run one time only.
* The card `2600 1 0 2 0 1 1 1` is `groups=...` (`ign=1`),
  `weight="constant"` (`iwt=2`), `legendre_order=0`, one temperature, one
  sigma zero (the default, infinite dilution) and `detailed_listing=True`.
* The name of each reaction comes from the data. The text on the cards
  (`'(n,x) 24051 production'`) is not necessary.
* For a standard group structure, give its name, for example
  `groups="vitamin-j-175"`. See {doc}`../reference/names`.

## 5. Thermal scattering with a scattering law (ZrH)

THERMR with the S(alpha, beta) law of Zr in ZrH, in two layouts of the
data (`examples/zrh-thermr`, NJOY2016 test 32).

<!-- example: zrh-thermr -->
:::{container} deck-and-python

```text
moder
 20 -21
moder
 30 -31
reconr
 -21 -22/
 'reconr/pendf tape for 4025'/
 4025 0/
 .001/
 0 /
broadr
 -21 -22 -23/
 4025 1 0 0/
 .001/
 296/
 0/
thermr
 -31 -23 -24
 58 4025 20 1 2 0 0 1 227 2 /
 296 /
 .001 1.00022/
thermr
 -31 -23 -25
 58 4025 20 1 2 0 1 1 227 2 /
 296 /
 .001 1.00022/
moder
 -24 34
moder
 -24 35
stop
```

```python
from rustjoy import Evaluation
from rustjoy.operations import (Broaden,
                                Reconstruct,
                                Thermal)

zr90 = Evaluation.from_file("tape20")
law = Evaluation.from_file("tape30")

pendf = (
    zr90
    | Reconstruct(
        label="reconr/pendf tape for 4025")
    | Broaden(temperatures=[296.0])
)

thermal = Thermal(
    law=law,
    reaction=227,
    angle_bins=20,
    elastic=False,
    layout="energy-angle-energy",
    atoms=1,
    max_energy=1.00022,
    detailed_listing=True,
)
pendf_24 = pendf | thermal
pendf_25 = pendf | thermal.replace(
    layout="energy-energy-angle")

pendf_24.to_file("tape34")
pendf_24.to_file("tape35")
pendf_25.to_file("tape25", format="njoy-binary")
```

:::

* The scattering law is a second evaluation, `law`. THERMR uses the
  material and the temperatures of `law` and `pendf`, so the code does not
  give the MAT numbers 58 and 4025 or the temperature 296 K.
* `iin=2` is a scattering law (`law=...`), and `icoh=0` is
  `elastic=False`.
* `iform=0` is `layout="energy-angle-energy"`, and `iform=1` is
  `layout="energy-energy-angle"`.
* The deck writes tape 24 as text two times (tapes 34 and 35), and keeps
  tape 25 as a binary tape only. The code does the same. In your own code,
  `to_file` with no format writes text.

## Next steps

* {doc}`operations`: all the operations and their settings.
* {doc}`recipes`: NJOY and PREPRO operations together, with branches and joins.
* {doc}`../cli`: the `rustjoy` command reads NJOY decks as they are.
