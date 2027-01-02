# LEAPR: thermal scattering law

LEAPR calculates the scattering law $S(\alpha,\beta)$ of a material from its
vibrations. The result is an ENDF tape with MF7 that {doc}`thermr` reads. In Python, use
the function {func}`rustjoy.scattering_law`.

## Physics

### What you must know about the material

The basic input is the **phonon frequency spectrum** $\rho(\beta)$: the distribution of
the vibration energies of the scattering atom. It comes from experiments or from
molecular calculations. LEAPR divides the motion into three parts, with the weights
$w_s + w_t + \sum w_i = 1$:

| Part | Weight | Examples |
| --- | --- | --- |
| Continuous spectrum (solid type) | `tbeta` | Lattice vibrations, rotations |
| Translation (diffusion or free gas) | `twt` | Molecules in a liquid |
| Discrete oscillators | `weights` | Vibrations in a molecule, such as 0.205 and 0.48 eV in water |

LEAPR uses the incoherent and Gaussian approximations. The laws of the three parts are
then combined by convolution.

### Continuous spectrum: the phonon expansion

Let

$$
P(\beta) = \frac{\rho(\beta)}{2\beta\sinh(\beta/2)},\qquad
\lambda = \int_{-\infty}^{\infty}P(\beta)\,e^{-\beta/2}\,d\beta
$$

$\lambda$ is the Debye-Waller coefficient. The law is a sum over the number of phonons $n$
that the neutron gives or takes:

$$
S(\alpha,-\beta) = e^{-\alpha\lambda}\sum_{n=0}^{\infty}
\frac{(\alpha\lambda)^n}{n!}\,\mathcal{T}_n(\beta)
$$

$\mathcal{T}_0$ is $\delta(\beta)$, which is the elastic scattering.
$\mathcal{T}_1 = P(\beta)e^{-\beta/2}/\lambda$ (for the side of β where the neutron loses
energy this exponential has the opposite sign). Each next term is the convolution of
$\mathcal{T}_1$ with the term before it.

LEAPR adds `nphon` terms (default 100). For a large α this is not sufficient. If the last
term is more than 0.1% of the sum, LEAPR uses the short-collision-time law:

$$
S(\alpha,-\beta) = \frac{1}{\sqrt{4\pi w_s\alpha\,\bar T}}
\exp\left[-\frac{(w_s\alpha-\beta)^2}{4w_s\alpha\,\bar T}\right],
\qquad \bar T = \frac{T_s}{T}
$$

$T_s$ is the effective temperature of the vibrations:

$$
\frac{T_s}{T} = \frac{1}{2w_s}\int_{-\infty}^{\infty}\beta^2P(\beta)\,e^{-\beta/2}\,d\beta
$$

### Translation

If the diffusion constant $c$ is zero, the molecule is a free gas with the weight $w_t$.
If not, LEAPR uses the effective width model of diffusion:

$$
S_t(\alpha,-\beta) = \frac{2cw_t\alpha}{\pi}\,
e^{2c^2w_t\alpha+\beta/2}\,
\frac{\sqrt{c^2+\frac14}}{\sqrt{\beta^2+4c^2w_t^2\alpha^2}}\;
K_1\!\left(\sqrt{c^2+\tfrac14}\,\sqrt{\beta^2+4c^2w_t^2\alpha^2}\right)
$$

$K_1$ is a modified Bessel function. The convolution with the solid part is

$$
S(\alpha,\beta) = S_t(\alpha,\beta)\,e^{-\alpha\lambda}
+ \int S_t(\alpha,\beta')\,S_s(\alpha,\beta-\beta')\,d\beta'
$$

and the new effective temperature is $(w_tT + w_sT_s)/(w_t+w_s)$.

### Discrete oscillators

An oscillator with the energy $E_i$ ($\beta_i = E_i/k_BT$) and the weight $w_i$ gives lines
at $\beta = n\beta_i$. Their strengths use the modified Bessel functions $I_n$:

$$
S_i(\alpha,\beta) = e^{-\alpha\lambda_i}\sum_{n=-\infty}^{\infty}
\delta(\beta-n\beta_i)\,
I_n\!\left[\frac{\alpha w_i}{\beta_i\sinh(\beta_i/2)}\right]e^{-n\beta_i/2},
\quad
\lambda_i = \frac{w_i\coth(\beta_i/2)}{\beta_i}
$$

LEAPR puts the lines of all the oscillators together, removes the very small ones, and
moves the continuous law by each line. The effective temperature increases by
$w_i\,\dfrac{E_i}{2k_B}\coth\dfrac{E_i}{2k_BT}$ for each oscillator.

If there is no translation, a line of zero width stays. LEAPR adds it to the nearest β
value.

### Cold hydrogen and deuterium

At 20 K, the spins of the two atoms of H₂ or D₂ are important. `ncold` selects ortho-H₂
(1), para-H₂ (2), ortho-D₂ (3) or para-D₂ (4). LEAPR uses the theory of Young and
Koppel: a sum over the rotation levels $J\to J'$ of the molecule, with spherical Bessel
functions, Clebsch-Gordan coefficients, and the coherent and incoherent scattering lengths.
For such molecules $S$ is not symmetric in β, so LEAPR writes the two sides.

### Interference between molecules

In a liquid, the positions of adjacent molecules are not independent. The static
structure factor $S(\kappa)$ describes this. There are two options (`nsk`):

* 1: the Vineyard approximation, for cold hydrogen;
* 2: the Sköld approximation, for example for heavy water:

$$
S_{coh}(\alpha,\beta) = S(\kappa)\;S\!\left(\frac{\alpha}{S(\kappa)},\beta\right)
$$

  `cfrac` is the coherent fraction of the cross section.

### Elastic scattering

* `iel` from 1 to 6: coherent elastic scattering. LEAPR calculates the Bragg edges up
  to 5 eV from the lattice: 1 graphite, 2 beryllium, 3 beryllium oxide, 4 aluminium,
  5 lead, 6 iron.
* `iel`=0 and a material without translation: incoherent elastic scattering, with the
  Debye-Waller integral from λ.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nout` | Output tape |
| 2 | `'title'` | |
| 3 | `ntempr iprint(1) nphon(100)` | Temperatures, print option, phonon terms |
| 4 | `mat za isabt(0) ilog(0) smin(1e-75)` | `isabt`=1 writes $S(\alpha,\beta)$ in place of the symmetric form; `ilog`=1 writes log₁₀ S; smaller values than `smin` are zero |
| 5 | `awr spr npr iel(0) ncold(0) nsk(0)` | Mass ratio, free cross section and number of the principal atoms, options |
| 6 | `nss b7 aws sps mss` | Secondary scatterer: 0 none, 1 present; type; mass, free cross section, number |
| 7 | `nalpha nbeta lat` | Sizes; `lat`=1: values for 0.0253 eV |
| 8, 9 | α values, β values | In ascending order |
| 10 | `temp` | Negative: use the parameters of the temperature before |
| 11, 12 | `delta ni`, `rho` | Energy interval (eV) and spectrum |
| 13 | `twt c tbeta` | Translation weight, diffusion constant, continuous weight |
| 14 to 16 | `nd`, energies, weights | Discrete oscillators |
| 17, 18 | `nka dka`, `ska` | $S(\kappa)$, if `ncold` or `nsk` is not 0 |
| 19 | `cfrac` | Coherent fraction, if `nsk` is not 0 |
| 20 | comments | For MF1/MT451 |

The secondary type `b7` is 0 for a law that LEAPR calculates also for the second atom, and
positive for a model (1 free gas, 2 diffusion) that the next code calculates. LEAPR adds the
two laws with the ratio of their bound cross sections.

The example is para-hydrogen at 20 K (first lines):

```{literalinclude} ../../examples/parah-leapr/input
:language: text
:lines: 1-7
```

A full Python example is in {doc}`../guide/functions`.

## Output

An ENDF tape with MF1/MT451, MF7/MT2 (if there is elastic scattering) and MF7/MT4.

## How to examine the result

The listing gives two checks for each α:

* **Normalisation**: $\int S\,e^{-\beta/2}\,d\beta$ must be 1.
* **Sum rule**: $\int \beta\,S\,e^{-\beta/2}\,d\beta$ must be $-\alpha$; the listing gives
  the ratio, which must be 1.

If they are not near 1, the β grid is too coarse or does not go far enough.

## Limits

* The Gaussian and incoherent approximations are not exact for crystals with strong
  coherent scattering.
* THERMR cannot read a tape with `isabt`=1.
* If the number of Bragg edges is a multiple of 153, NJOY2016 stops at the end of its run.
  rustjoy continues; the data are the same.
