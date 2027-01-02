# Modules and physics

These pages explain what each module calculates: the physics, the numerical
method, the input, the output and the limits. rustjoy is a port of NJOY2016, so
the equations and the numbers on these pages are those of the code, not only
those of the theory.

Read the page of a module when you must select a tolerance or a model, or when
you must explain a result. To learn how to write a pipeline, start with
{doc}`../guide/operations`.

## How the data moves

```text
ENDF ─► RECONR ─► BROADR ─► UNRESR / PURR ─► HEATR ─► THERMR ─► GASPR ─► PENDF
        0 K grid  T > 0 K   unresolved       heating  thermal   gas       │
                            range                       ▲                 │
                                   LEAPR ── S(α,β) ─────┘                 │
     ┌───────────────────┬───────────────────┬────────────────────────────┤
     ▼                   ▼                   ▼                            ▼
   ACER           GROUPR / GAMINR         ERRORR                     MIXR, RESXSR
(Monte Carlo)      (GENDF tape)        (covariances)              (mixtures, RESXS)
                         │                   │
     ┌──────┬──────┬─────┴┬──────┐           ▼
     ▼      ▼      ▼      ▼      ▼         COVR
   DTFR  MATXSR  WIMSR  CCCCR  POWR          │
                                             ▼
                       PLOTR ─────────────► VIEWR (PostScript)
```

MODER changes the format of a tape. You can use it between any two modules.

## The modules

| Module | Page | Result |
| --- | --- | --- |
| MODER | {doc}`moder` | The same data in text or binary form, or a part of a tape |
| RECONR | {doc}`reconr` | Pointwise cross sections from resonance parameters |
| BROADR | {doc}`broadr` | Doppler-broadened cross sections, thermal quantities |
| UNRESR | {doc}`unresr` | Self-shielded cross sections, unresolved range |
| PURR | {doc}`purr` | Probability tables, unresolved range |
| HEATR | {doc}`heatr` | Heating (kerma) and damage energy |
| THERMR | {doc}`thermr` | Thermal scattering cross sections and distributions |
| GASPR | {doc}`gaspr` | Gas production cross sections |
| LEAPR | {doc}`leapr` | Thermal scattering law S(α,β) |
| GROUPR | {doc}`groupr` | Neutron group constants and matrices |
| GAMINR | {doc}`gaminr` | Photon group constants and matrices |
| ERRORR | {doc}`errorr` | Multigroup covariances |
| COVR | {doc}`covr` | Correlations: plots and a small library |
| ACER | {doc}`acer` | ACE files for Monte Carlo codes |
| DTFR | {doc}`dtfr` | DTF transport tables |
| MATXSR | {doc}`matxsr` | MATXS library for TRANSX |
| WIMSR | {doc}`wimsr` | WIMS-D and WIMS-E data |
| CCCCR | {doc}`ccccr` | ISOTXS, BRKOXS and DLAYXS files |
| POWR | {doc}`powr` | EPRI-CELL and EPRI-CPM data |
| MIXR | {doc}`mixr` | Mixtures of pointwise cross sections |
| RESXSR | {doc}`resxsr` | Resonance cross sections for flux calculations |
| PLOTR | {doc}`plotr` | Plot commands |
| VIEWR | {doc}`viewr` | PostScript plots |

The PREPRO codes have one page: {doc}`prepro`.

## ENDF numbers

An ENDF tape has materials (MAT). Each material has files (MF), and each file
has sections (MT). MF gives the type of the data. MT gives the reaction.

| MF | Data |
| --- | --- |
| 1 | General information, fission neutron yields (ν̄), fission energy release |
| 2 | Resonance parameters |
| 3 | Cross sections |
| 4, 5, 6 | Angular distributions, energy spectra, energy-angle distributions |
| 7 | Thermal scattering law |
| 9, 10 | Production of radioactive nuclides |
| 12 to 15 | Photon production |
| 23, 27 | Photon interaction cross sections and form factors |
| 31 to 40 | Covariances |

| MT | Reaction |
| --- | --- |
| 1 | Total |
| 2 | Elastic scattering |
| 4, 51 to 91 | Inelastic scattering: sum, levels, continuum |
| 16, 17 | (n,2n), (n,3n) |
| 18 | Fission |
| 102 | Radiative capture |
| 103 to 107 | (n,p), (n,d), (n,t), (n,³He), (n,α) |
| 152, 153 | Unresolved data that UNRESR and PURR write in MF2 |
| 203 to 207 | Gas production from GASPR: H-1, H-2, H-3, He-3, He-4 |
| 221 to 250 | Thermal scattering from THERMR |
| 301 to 450 | Heating and damage from HEATR |

NJOY has two more tape types. A **PENDF** tape is an ENDF tape with pointwise,
linear cross sections. A **GENDF** tape has group-averaged data.

## Units and symbols

Energies are in eV, temperatures in K and cross sections in barns. Damage energy
production and heating are in eV·barn. ACE files use MeV.

| Symbol | Meaning |
| --- | --- |
| $E$, $E'$ | Energy before and after the collision |
| $\mu$ | Cosine of the scattering angle |
| $A$ | Mass of the target divided by the neutron mass (AWR) |
| $k$ | Wave number; $k_B$ is the Boltzmann constant |
| $\sigma_0$ | Background cross section ("sigma zero") |
| $Q$ | Energy release of a reaction |
| $P_l$ | Legendre polynomial of order $l$ |

## About the input tables

Each page has the input cards of the module. A value in parentheses is the
default. `/` ends a card, and values that you do not give keep their defaults. A
negative unit number means a binary tape. In Python, the operations set these
values for you; the column "Python" gives the name of the setting.

## Defects of NJOY2016

rustjoy gives the same results as NJOY2016, and this includes its defects. Each
page gives the important ones in its section "Limits". The full list is in
"Known limits" in the
[README](https://github.com/nuclidahq/rustjoy#known-limits).

## More information

* R. E. MacFarlane and others, *The NJOY Nuclear Data Processing System, Version
  2016*, LA-UR-17-20093, Los Alamos National Laboratory.
* *ENDF-6 Formats Manual*, Brookhaven National Laboratory.

```{toctree}
:hidden:
:maxdepth: 1

moder
reconr
broadr
unresr
purr
heatr
thermr
gaspr
leapr
groupr
gaminr
errorr
covr
acer
dtfr
matxsr
wimsr
ccccr
powr
mixr
resxsr
plotr
viewr
prepro
```
