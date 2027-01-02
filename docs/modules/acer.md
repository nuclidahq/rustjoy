# ACER: ACE files for Monte Carlo codes

ACER writes ACE files ("A Compact ENDF"). Monte Carlo codes such as MCNP, Serpent and
OpenMC use them. In Python, use the functions `acer_fast`, `acer_thermal`,
`acer_dosimetry`, `acer_photoatomic`, `acer_photonuclear` and `acer_edit` of
{mod}`rustjoy.njoy`.

## Types of data

| `iopt` | Type | Content |
| --- | --- | --- |
| 1 | Fast | Continuous-energy neutron or charged-particle data |
| 2 | Thermal | $S(\alpha,\beta)$ data from THERMR |
| 3 | Dosimetry | Cross sections only |
| 4 | Photoatomic | Photon interactions with atoms |
| 5 | Photonuclear | Photon reactions with nuclei |
| 7, 8 | Edit | Read, examine, print, plot or change the format of an ACE file |

## Physics of the fast data

A Monte Carlo code follows one particle at a time. At each collision it must select a
reaction, an angle and an energy with random numbers. An ACE file has the data in a form
that makes this fast.

### One energy grid

All the cross sections are on the grid of the total. So the code searches the energy only
one time for each collision. ACER makes the total, the elastic, the absorption and the
heating blocks, and then one block for each reaction from its threshold.

If the file is too large, you can remove points ("thinning"):

* give a skip factor for an energy range; or
* give a number of points. ACER then removes points so that the integrals
  $\int\sigma\,W/(1+\sigma_t/\sigma_0)\,dE$ of the total and the capture do not change much.

Do not use thinning if you do not need it: computers have sufficient memory today.

### Angular distributions

| `newfor` | Form |
| --- | --- |
| 1 | Cumulative tables: the probability and its integral for each cosine |
| 0 | 32 cosine bins with equal probability (old form) |

The cumulative form is more accurate for distributions with a high forward peak. To
sample it, the code finds the cosine where the integral is equal to a random number.

### Energy distributions

The spectra are also cumulative tables. ACER uses these "laws" of the ACE format:

| Law | Content |
| --- | --- |
| 3 | Level scattering (the energy comes from the angle) |
| 4 | Table of $E'$ |
| 7, 9, 11 | Maxwell, evaporation, Watt |
| 44 | Table with the Kalbach-Mann angle systematics |
| 61 | Table with an angular table for each $E'$ |
| 66 | Phase space |
| 67 | Angle first, then energy |

The Kalbach-Mann angular distribution has two parameters, the slope $a$ and the
pre-equilibrium fraction $r$:

$$
f(\mu) = \frac{a}{2\sinh a}\left[\cosh(a\mu)+r\sinh(a\mu)\right]
$$

### Photon production

`iopp`=1 gives the photons of each reaction, with their lines and continuous spectra.
`iopp`=0 does not. In an old form, a GENDF tape (`ngend`) gives 20 photon energies with equal
probability for each neutron energy group.

### Probability tables and heating

ACER copies the table of {doc}`purr` (MF2/MT153) to the UNR block. It calculates the heating
numbers from MT301 of {doc}`heatr`: the average energy for each collision, in MeV. If the
PENDF tape does not have MT301, the heating is not in the file. The damage (MT444) and the
gas production (MT203 to MT207) are normal reactions in the file, so a tally can use them.

### Charged particles

For incident charged particles the elastic scattering is a sum of the Coulomb part, the
nuclear part and the interference. The Coulomb part is infinite at 0 degrees, so the data
have a maximum cosine. Reactions that make charged particles get their own production
blocks.

## Physics of the thermal data

The thermal file has the distributions of THERMR for each incident energy:

| `iwt` | Form of the secondary energies |
| --- | --- |
| 0 | Discrete energies. The bins at the two ends have a lower probability (1, 4, 10, …, 10, 4, 1) |
| 1 | Discrete energies with equal probability |
| 2 | Continuous tables (recommended) |

Each secondary energy has a set of discrete cosines. With the discrete energies, a thin
sample can show peaks that are not real. The continuous form does not have this problem for
the energy.

The elastic part (`ielas`) is coherent (0: the Bragg edges), incoherent (1: cosines with
equal probability) or mixed (2).

## Physics of the photoatomic data

The file has the incoherent, coherent, photoelectric and pair production cross sections in
logarithmic interpolation, and:

* the incoherent scattering function at 21 values of the momentum transfer $v$;
* the integral of the coherent form factor, $\int_0^{v^2}F^2\,dv^2/Z^2$, and $F$ itself, at
  55 values;
* the average heating for each collision;
* the fluorescence lines after photoelectric absorption, if you give the atomic relaxation
  tape. Elements below $Z$=12 have none.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nendf npend ngend nace ndir` | ENDF, PENDF, GENDF (photons), ACE file, directory line |
| 2 | `iopt iprint(1) itype(1) suff(.00) nxtra(0) izaopt(0)` | Type; 1 text or 2 binary file; suffix of the ZAID |
| 3 | `'hk'` | Description (70 characters) |
| 4 | `iz aw` pairs | If `nxtra` is more than 0 |

Fast data:

| Card | Values | Meaning |
| --- | --- | --- |
| 5 | `matd tempd(300)` | Material and temperature |
| 6 | `newfor(1) iopp(1) ismooth(1)` | Forms, photons, smoothing of the spectra |
| 7 | `thin(1) thin(2) thin(3)` | Thinning; `/` for none |

Thermal data:

| Card | Values | Meaning |
| --- | --- | --- |
| 8 | `matd tempd(300) tname nza(3)` | Material, temperature, name, number of ZA values |
| 8a | `iza` values | ZA of the nuclides that use this law |
| 9 | `mti nbint(16) mte ielas(0) nmix(1) emax(1000) iwt(0)` | MT of the inelastic data, number of bins, MT of the elastic data, options |

Dosimetry data: `matd tempd`. Photoatomic and photonuclear data: `matd`.

```{literalinclude} ../../examples/h2-acer/input
:language: text
:lines: 21-34
```

The second run reads the file again (`iopt`=7), examines it and makes plots.

## Output

* The ACE file. Type 1 is text with 4 numbers in a line. Type 2 is binary.
* One line for the `xsdir` directory file of MCNP. Correct the path in this line.

An ACE file has a header, 16 sizes (NXS), 32 positions (JXS) and one long array (XSS).
Energies and temperatures ($k_BT$) are in MeV.

## Checks

The edit run examines the file: energies in ascending order, correct reference frames,
angles between −1 and 1, and cumulative probabilities from 0 to 1. Read the messages in the
listing. Look at the plots of the cross sections, the heating and the spectra.

## Limits

* One file has one material at one temperature.
* The thermal run uses the THERMR tape as the PENDF tape. The maximum energy must be the same
  as in THERMR or lower.
* Run BROADR, HEATR, GASPR and PURR before ACER. ACER cannot calculate their data.
