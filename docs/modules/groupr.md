# GROUPR: neutron group constants

Deterministic transport codes divide the energy into groups and use one cross section
for each group. GROUPR calculates these averages, and the group-to-group matrices for
scattering, fission and photon production. The result is a GENDF tape, which the format
modules ({doc}`matxsr`, {doc}`wimsr`, {doc}`ccccr`, {doc}`dtfr`, {doc}`powr`) read.

The operation is {class}`~rustjoy.operations.GroupAverage`.

## Physics

### Group averages

A group constant must give the correct reaction rate in its group $g$:

$$
\sigma_{x,g} = \frac{\int_g \sigma_x(E)\,\phi(E)\,dE}{\int_g\phi(E)\,dE}
$$

So each group constant depends on a flux $\phi(E)$ that is not known before the
transport calculation. With narrow groups its effect is small. With wide groups it is
important, and you must select the weight for your problem.

All the quantities of GROUPR have the same form, with a **feed function** $\mathcal F$:

$$
\frac{\int_g \mathcal F(E)\,\sigma(E)\,\phi(E)\,dE}{\int_g\phi(E)\,dE}
$$

| Quantity | $\mathcal F(E)$ |
| --- | --- |
| Cross section | 1 |
| ν̄σ and similar products | The yield |
| Matrix, $g\to g'$, order $l$ | $\mathcal F_{lg'}(E) = \int_{g'}dE'\int_{-1}^{1}d\mu\,f(E\to E',\mu)\,P_l(\mu)$ |

### The weight function

$\phi(E)$ is the product of a smooth weight $W(E)$ and a self-shielding factor. The
smooth weight is one of these:

| `iwt` | `weight` name | Shape |
| --- | --- | --- |
| 1 | a list of TAB1 numbers | Your table |
| 2 | `constant` | 1 |
| 3 | `1/e` | $1/E$ |
| 4 | {class}`~rustjoy.operations.ThermalFissionWeight` | Thermal + $1/E$ + fission, with your parameters |
| 5 | `epri-cell` | Light water reactor spectrum |
| 6 | `fission-fusion` | Thermal (0.054 eV), $1/E$, fission (1.4 MeV) and fusion (14.07 MeV) |
| 7 | `fission-fusion-thermal` | The same, with a thermal part that follows the temperature |
| 8 | `fast-reactor` | Thermal, $1/E$, fast reactor, fission and fusion |
| 9, 10 | `claw`, `claw-pwr` | CLAW weight; 10 follows the temperature |
| 11, 12 | `vitamin-e`, `vitamin-e-thermal` | VITAMIN-E weight; 12 follows the temperature |

For `iwt`=4, with the two break energies $E_b$ and $E_c$:

$$
W(E) = \begin{cases}
a\,E\,e^{-E/T_b} & E \le E_b\\
1/E & E_b < E \le E_c\\
c\,\sqrt E\,e^{-E/T_c} & E > E_c
\end{cases}
$$

with $a$ and $c$ such that the function is continuous. $T_b$ and $T_c$ are in eV.

### Self-shielding: the Bondarenko flux

Near a resonance, the flux has a dip. In the narrow resonance model for a material in a
mixture with the background cross section $\sigma_0$:

$$
\phi_l(E) = \frac{W(E)}{\left[\sigma_0+\sigma_t(E)\right]^{l+1}}
$$

GROUPR calculates the group constants for each value of $\sigma_0$ that you give. The
user of the library then calculates $\sigma_0$ for the mixture and interpolates. For the
material $i$:

$$
\sigma_0^i = \frac{1}{N_i}\left[\sum_{j\ne i}N_j\sigma_t^j + \frac{1}{\bar\ell}\right]
$$

$N$ is the atom density, and $1/\bar\ell$ is the escape cross section of a lump with the
mean chord $\bar\ell$.

Values of $\sigma_0$: 10¹⁰ is infinite dilution. U-238 in a light water reactor fuel rod
has approximately 50 b.

In the **unresolved range**, the pointwise cross section is only an average. GROUPR takes
the self-shielded values from MF2/MT152 (see {doc}`unresr` and {doc}`purr`).

### Self-shielding: the flux calculator

The narrow resonance model is not good for wide resonances at low energies, for example
those of U-238 at 6.7, 20.9 and 36.7 eV. With `iwt` negative, GROUPR solves the
slowing-down equation. For a heavy absorber in a light moderator:

$$
\left[\sigma_0+\sigma_t(E)\right]\phi(E) = C(E)\,\sigma_0 +
\int_E^{E/\alpha}\frac{\sigma_s(E')}{(1-\alpha)E'}\,\phi(E')\,dE',
\qquad \alpha = \left(\frac{A-1}{A+1}\right)^2
$$

The term $C(E)\sigma_0$ is the source from the moderator. GROUPR starts at the energy
`fehi` and goes down point by point. Above `fehi` it uses the Bondarenko flux. More
parameters describe a moderator that is mixed with the absorber (`alpha2`, `sam`), a
heterogeneous cell (`beta`), and the slowing-down in an external moderator (`alpha3`,
`gamma`).

### Scattering matrices

**Two-body scattering** (elastic and inelastic levels). The energy $E'$ and the
angle are related. In the centre of mass, with $\omega$ the cosine:

$$
E' = \frac{E}{(A+1)^2}\left(1+R^2+2R\omega\right),
\qquad
\mu = \frac{1+R\omega}{\sqrt{1+R^2+2R\omega}}
$$

So each group $g'$ is an interval of $\omega$. GROUPR integrates the angular
distribution of MF4 (or MF6) over this interval, with a Gauss quadrature that is exact for
the order of the polynomial.

**Continuum scattering and fission.** The spectrum comes from MF5 (table, evaporation,
Maxwell, Watt, Madland-Nix) or from MF6 (Legendre, Kalbach-Mann, tables, phase space). If
MF6 data are in the centre of mass, GROUPR changes them to the laboratory system.

**Thermal scattering.** The matrices for MT221 to MT250 come from the THERMR data. They
have up-scatter. GROUPR includes them only if you ask for the MT.

**Fission.** If the fission spectrum does not change with $E$ at low energy, GROUPR writes
one spectrum and a production cross section. This makes the tape much smaller.

**Photon production.** The matrices (MF16, MF17 and MF18 requests) come from MF12, MF13,
MF14, MF15 and MF6.

## Method

GROUPR goes up in energy through each group. Each step ends at the next point of the cross
section, the flux, the feed function or the group bound. In the step:

* the flux and the reaction rate are linear;
* the feed function is integrated with a Gauss-Lobatto quadrature of 2, 6 or 10 points.

With `smoothing` on, the spectra of the continuum follow $\sqrt{E'}$ at the lowest energies
and do not have large steps there.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf npend ngout1 ngout2` | | ENDF, PENDF, input GENDF (0), output GENDF |
| 2 | `matb` | | Material |
| | `ign` | `groups` | Neutron group structure |
| | `igg` | `photon_groups` | Photon group structure (0: none) |
| | `iwt` | `weight` | Weight function; negative: flux calculator |
| | `lord` | `legendre_order` (3) | Highest Legendre order |
| | `ntemp nsigz` | `temperatures`, `sigma_zeros` | Numbers of values |
| | `iprint` | `detailed_listing` | Print option |
| | `ismooth` (1) | `smoothing` | Smoothing of the spectra |
| 3 | `'title'` | `title` | |
| 4, 5 | temperatures, sigma zeros | | The first sigma zero is always 1e10 |
| 6 | `ngn`, bounds | `groups` | If `ign`=1, in ascending order |
| 7 | `ngg`, bounds | `photon_groups` | If `igg`=1 |
| 8 | weight data | `flux`, `weight` | See below |
| 9 | `mfd mtd 'name'` | `reactions` | One card for each reaction; `0/` ends a temperature |
| 10 | `matd` | | Next material; `0/` ends the input |

Cards 9 are necessary for each temperature. `mfd` with no `mtd` processes all the
reactions of that type.

| `mfd` | Result |
| --- | --- |
| 3 | Cross sections |
| 5 | Delayed neutron spectra (`mtd`=455) |
| 6, 8 | Neutron matrices |
| 12, 13 | Photon production cross sections |
| 16, 17, 18 | Photon production matrices |
| 21 to 26 | Matrices of charged particles (p, d, t, He-3, α, recoil) |
| 10000000 and up | Production of a nuclide, for example a metastable state |

Some special MT numbers for `mfd`=3:

| `mtd` | Result |
| --- | --- |
| 251, 252, 253 | $\bar\mu$, $\xi$ and $\gamma$ of elastic scattering |
| 259 | Average inverse velocity |
| 452, 455, 456 | Total, delayed and prompt ν̄ |
| 221 to 250 | Thermal scattering |

The flux calculator card (8a) is `fehi sigpot nflmax ninwt jsigz alpha2 sam beta alpha3
gamma`. In Python, it is {class}`~rustjoy.operations.FluxCalculator`.

```python
from rustjoy.operations import GroupAverage

groups = pendf | GroupAverage(
    groups="vitamin-j-175",
    weight="vitamin-e",
    legendre_order=3,
    sigma_zeros=[1e10, 1e4, 1000, 100, 10],
)
```

### Group structures

There are 34 numbers that NJOY documents. {doc}`../reference/names` has the names. Some of
them:

| `ign` | Structure | `ign` | Structure |
| --- | --- | --- | --- |
| 2 | CSEWG 240 | 18, 22 | XMAS 172 |
| 3 | LANL 30 | 20 | ECCO 1968 |
| 9 | WIMS 69 | 24 | SHEM 281 |
| 10 | LANL 187 | 26 | SHEM 361 |
| 12, 15 | SAND-II 620, 640 | 29 | CCFE 660 |
| 16 | VITAMIN-E 174 | 31 | UKAEA 1067 |
| 17, 23 | VITAMIN-J 175 | 34 | LANL 618 |

## Output

A GENDF tape. Group 1 has the **lowest** energy. Most transport formats use the opposite
order, and the format modules change it. Each record has the flux, the cross sections, and
for a matrix the values for each sink group, for all the Legendre orders and sigma zeros.

The total has the orders $l$=0 and $l$=1 if there is more than one sigma zero. The
$l$=1 value is the current-weighted total.

Only these reactions depend on $\sigma_0$: MT1, 2, 18, 19, 51, 102, 301, 302, 318,
402, 443 and 444 for cross sections, and MT2 and 18 for matrices.

## Limits

* The Bondarenko model does not include the effect of the resonances of one nuclide on
  another.
* The temperature must be on the PENDF tape.
* A scattering matrix in few wide groups needs a good weight also in the group.
* The option to add reactions to an old GENDF tape (`matb` negative) does not work in
  NJOY2016.
* A Madland-Nix fission spectrum changes a parameter of the flux calculator. So the flux
  of the next temperature or material in the same run is wrong. This is a defect of
  NJOY2016.
