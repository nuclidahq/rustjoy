# GAMINR: photon group constants

GAMINR calculates group cross sections, scattering matrices and heating for photons that
interact with atoms. It is the photon equivalent of {doc}`groupr`. The operation is
{class}`~rustjoy.operations.PhotonGroupAverage`.

## Physics

Photons between 1 keV and 100 MeV interact with an atom in four ways:

| MT | Process | Important for |
| --- | --- | --- |
| 502 | Coherent (Rayleigh) scattering | Low energy; small angles |
| 504 | Incoherent (Compton) scattering | Medium energy |
| 522 (602) | Photoelectric absorption | Low energy, high $Z$ |
| 516 | Pair production | More than 1.022 MeV |

MT501 is the total. MT602 is the number in the older formats.

### Coherent scattering

The photon scatters from the full electron cloud and keeps its energy. The Thomson
cross section is multiplied by the square of the form factor $F$ (MF27/MT502):

$$
\frac{d\sigma}{d\mu} = \pi r_e^2\,(1+\mu^2)\,\left[F(x,Z)\right]^2,
\qquad
x = \frac{E}{12398.4}\sqrt{\frac{1-\mu}{2}}
$$

$x$ is the momentum transfer in Å⁻¹ for $E$ in eV, and $\pi r_e^2$ is 0.2495 b. $F$ is $Z$ at
$x=0$ and decreases fast, so the scattering is strongly forward.

### Incoherent scattering

The photon scatters from one electron and loses energy. With $p = E/m_ec^2$:

$$
p' = \frac{p}{1+p(1-\mu)}
$$

The Klein-Nishina cross section is multiplied by the incoherent scattering function $S$
(MF27/MT504), which contains the effect of the binding of the electrons:

$$
\frac{d\sigma}{d\mu} = \pi r_e^2\,S(x,Z)\left(\frac{p'}{p}\right)^2
\left[\frac{p}{p'}+\frac{p'}{p}-(1-\mu^2)\right]
$$

At high energy $S$ becomes $Z$. Above an energy that increases with $Z$, GAMINR uses the
free electron result, multiplied by $Z$.

### Pair production

The photon becomes an electron and a positron. The positron stops and makes two
photons of 511 keV. GAMINR puts two photons, with an isotropic distribution, in the group
of 511 keV.

### Heating

The heating is the energy that goes to the electrons:

| Process | Energy for each reaction |
| --- | --- |
| Incoherent | $E-\bar E'$ |
| Photoelectric | $E$ |
| Pair production | $E - 2m_ec^2$ |
| Coherent | 0 |

GAMINR adds them as MT525 (MT621 in the older formats). The unit is eV·barn. The
X-rays after photoelectric absorption stay at the reaction.

## Method

The group average is the same as in GROUPR, with no self-shielding. The matrices use the
direct integration over $\mu$, in intervals between the points of the form factors and the
bounds of the sink groups, with Gauss-Lobatto quadratures.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf npend ngam1 ngam2` | `form_factors` | Form factors (MF27), PENDF (MF23), input and output GENDF |
| 2 | `matb` | | Material |
| | `igg` | `groups` | Photon group structure |
| | `iwt` | `weight` | 1 your table, 2 constant, 3 $1/E$ with lower values at the two ends |
| | `lord iprint` | `legendre_order`, `detailed_listing` | |
| 3 | `'title'` | `title` | |
| 4, 5 | group bounds, weight | | For `igg`=1 and `iwt`=1 |
| 6 | `mfd mtd 'name'` | `reactions` | `-1/` does all the standard reactions |
| 7 | `matd` | | Next material; `0/` ends the input |

| `igg` | Structure | `igg` | Structure |
| --- | --- | --- | --- |
| 1 | Your bounds | 6 | LANL 48 |
| 2 | CSEWG 94 | 7 | LANL 24 |
| 3 | LANL 12 | 8 | VITAMIN-C 36 |
| 4 | Steiner 21 | 9 | VITAMIN-E 38 |
| 5 | Straker 22 | 10 | VITAMIN-J 42 |

```{literalinclude} ../../examples/photon-gaminr/input
:language: text
:lines: 11-18
```

```python
from rustjoy.operations import PhotonGroupAverage, Reconstruct

photon = photon_evaluation | Reconstruct() | PhotonGroupAverage(groups="lanl-12")
```

## Output

A GENDF tape with MF23 (cross sections and heating) and MF26 (matrices).

## Limits

* The electrons stop where they start. At high energy, or near a surface, this is not
  correct (no charged-particle equilibrium). There is no bremsstrahlung.
* NJOY2016 keeps some incoherent values from one material to the next. So the result of a
  heavy element can change by some tenths of a percent if a light element is before it in
  the same run.
* NJOY2016 writes a binary GENDF tape with no title word. The Python operation corrects
  this. The deck does not.
* NJOY2016 cannot read material 1 from an input GENDF tape.
