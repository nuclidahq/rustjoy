# PREPRO codes

rustjoy also has a port of PREPRO 2026, the ENDF/B pre-processing codes of D. E. Cullen (IAEA Nuclear
Data Section). Their physics is similar to that of NJOY, but the methods are different. So you can use
them as an independent check, or together with NJOY in one recipe: see {doc}`../guide/recipes`.

## NJOY and PREPRO

| Work | PREPRO | NJOY |
| --- | --- | --- |
| Linear interpolation tables | LINEAR | RECONR |
| Resonance reconstruction | RECENT | RECONR |
| Doppler broadening | SIGMA1 | BROADR |
| Corrections and sums | FIXUP | RECONR |
| Group averages and self-shielding | GROUPIE | GROUPR |
| Mixtures | MIXER | MIXR |
| Merge and select sections | MERGER | MODER |

## The codes

### LINEAR

LINEAR changes tables with any ENDF interpolation law to linear tables, to a tolerance that you give.
It treats ν̄ (MF1), cross sections (MF3), and MF9, MF10, MF23 and MF27. It divides an interval where
linear interpolation is not sufficient, and it removes points that are not necessary.

### RECENT

RECENT calculates the cross sections from the resonance parameters at 0 K and adds them to the
background. The equations are those of {doc}`reconr`. The input must be linear: run LINEAR first.

### SIGMA1

SIGMA1 does the Doppler broadening with the exact kernel of {doc}`broadr`. BROADR uses the same method.

### FIXUP

FIXUP examines the data and corrects them: energies that are not in order, and negative cross
sections. It can calculate the total and other sums again from their parts. It does not correct
thresholds.

### GROUPIE

GROUPIE calculates group averages with a weight spectrum, and self-shielded averages with the Bondarenko
model of {doc}`groupr`. It also gives **multi-band parameters**. In each group, the total cross section
has a small number of bands $b$ with the weights $p_b$ and the values $\sigma_{x,b}$:

$$
\bar\sigma_x(\sigma_0) \approx
\frac{\sum_b p_b\,\sigma_{x,b}/(\sigma_{t,b}+\sigma_0)}{\sum_b p_b/(\sigma_{t,b}+\sigma_0)}
$$

This is the same idea as the probability table of {doc}`purr`, but for a group with resolved
resonances.

### ACTIVATE

ACTIVATE multiplies the cross sections (MF3) by the multiplicities (MF9). The result is the production
cross section (MF10) of each ground or isomeric state:

$$
\sigma_{m}(E) = Y_m(E)\,\sigma(E)
$$

### SIXPAK

SIXPAK changes the energy-angle distributions of File 6 to simpler forms: MF3, MF4, MF5, MF9, MF12, MF14
and MF15. The correlation between the energy and the angle is lost.

### LEGEND and SPECTRA

LEGEND makes linear tables of the angular distributions (MF4) from Legendre coefficients, and corrects
negative values. SPECTRA does the same for the energy spectra (MF5 and MF15): the analytical laws
(evaporation, Maxwell, Watt, Madland-Nix) become tables.

### MIXER

MIXER makes the cross sections of a mixture of up to 10 materials (see {doc}`mixr`).

### VIRGIN

VIRGIN calculates the flux that goes through a layer with no collision, and its reaction rates:

$$
\phi(E,x) = \phi_0(E)\,e^{-N\sigma_t(E)\,x}
$$

This is the result of a transmission measurement. It shows clearly the effect of the minima of the
total cross section.

### MERGER, DICTIN, ENDF2C, CONVERT and RELABEL

* MERGER puts sections from some files in one file, in the order MAT, MF, MT.
* DICTIN makes a new dictionary (MF1/MT451).
* ENDF2C writes all the numbers in a form that FORTRAN, C and C++ can read.
* CONVERT and RELABEL are for the source text of FORTRAN programs.

## In Python

{class}`~rustjoy.operations.Linear`, {class}`~rustjoy.operations.Recent`,
{class}`~rustjoy.operations.Sigma1`, {class}`~rustjoy.operations.Activate`,
{class}`~rustjoy.operations.Fixup`, {class}`~rustjoy.operations.Dictin`,
{class}`~rustjoy.operations.Groupie`, {class}`~rustjoy.operations.Merger` and
{class}`~rustjoy.operations.Sixpak` are operations. The `prustpro` command has all the codes. Each code is
a subcommand, with the same input files as the FORTRAN program:

```bash
prustpro linear
```
