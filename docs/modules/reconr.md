# RECONR: pointwise cross sections

An evaluation gives the cross sections in two parts: resonance parameters (MF2)
and background tables with interpolation laws (MF3). RECONR calculates the
resonance cross sections, adds the background, and writes tables that you can
interpolate linearly. The result is a PENDF tape, normally at 0 K.

The operation is {class}`~rustjoy.operations.Reconstruct`.

## Physics

### Wave number, radii and penetrabilities

The wave number of the neutron, in units of 10¹² cm⁻¹, is

$$
k = 2.1968 \times 10^{-3}\, \frac{A}{A+1}\, \sqrt{E}
$$

The channel radius $a$, in units of 10⁻¹² cm, is the scattering radius AP if
NAPS=1. If NAPS=0 it is

$$
a = 0.123\,(m_n A)^{1/3} + 0.08
$$

with $m_n$ the neutron mass in atomic mass units. RECONR uses $\rho = ka$ for the
penetrability $P_l$ and the shift factor $S_l$. It uses $\hat\rho = k\,\mathrm{AP}$
for the hard-sphere phase shift $\phi_l$. For example:

| $l$ | $P_l$ | $S_l$ | $\phi_l$ |
| --- | --- | --- | --- |
| 0 | $\rho$ | 0 | $\hat\rho$ |
| 1 | $\rho^3/(1+\rho^2)$ | $-1/(1+\rho^2)$ | $\hat\rho - \tan^{-1}\hat\rho$ |

The neutron width and the resonance energy change with the energy:

$$
\Gamma_n(E) = \Gamma_n\,\frac{P_l(E)}{P_l(|E_r|)}, \qquad
E'_r = E_r + \Gamma_n\,\frac{S_l(|E_r|) - S_l(E)}{2\,P_l(|E_r|)}
$$

### Resolved range

RECONR selects the formalism from the evaluation (flag LRF):

| LRF | Formalism | Notes |
| --- | --- | --- |
| 0 | None | Only the scattering radius; no resonances |
| 1 | Single-level Breit-Wigner (SLBW) | Can be calculated at a temperature above 0 K |
| 2 | Multilevel Breit-Wigner (MLBW) | Can be calculated at a temperature above 0 K |
| 3 | Reich-Moore | 0 K only |
| 4 | Adler-Adler | |
| 6 | Hybrid R-function | |
| 7 | R-matrix limited | Uses the SAMMY method; also charged-particle channels |

LRF=5 (general R-matrix) is not installed.

**SLBW.** The reaction cross section ($x$ is capture or fission) is a sum over
the resonances:

$$
\sigma_x = \frac{\pi}{k^2} \sum_r g_J\,
\frac{\Gamma_n\,\Gamma_x}{(E-E'_r)^2 + \Gamma^2/4}
$$

The elastic cross section has the potential scattering, the resonance part and
the interference between them:

$$
\begin{aligned}
\sigma_n ={}& \frac{4\pi}{k^2}\sum_l (2l+1)\sin^2\phi_l \\
&+ \frac{\pi}{k^2}\sum_r g_J \Gamma_n\,
\frac{\Gamma_n\cos 2\phi_l - 2(\Gamma_\gamma+\Gamma_f)\sin^2\phi_l + 2(E-E'_r)\sin 2\phi_l}
{(E-E'_r)^2+\Gamma^2/4}
\end{aligned}
$$

The statistical factor is $g_J = (2J+1)/(2(2I+1))$, with $I$ the spin of the
target. This sum can give a negative elastic cross section, because it does not
have the interference between resonances.

**MLBW** has the same reaction cross sections. The elastic cross section uses
the square of the sum of the amplitudes, so the interference between resonances
is correct and the result is not negative.

**Reich-Moore** keeps the interference for the neutron and fission channels. It
removes the capture channels from the matrix and keeps only their total width:

$$
K_{cc'} = \frac{i}{2}\sum_r
\frac{\Gamma_{rc}^{1/2}\,\Gamma_{rc'}^{1/2}}{E_r - E - i\,\Gamma_{r\gamma}/2},
\qquad
U_{cc'} = e^{-i(\phi_c+\phi_{c'})}\left[2(I-K)^{-1} - I\right]_{cc'}
$$

The cross sections come from $U$. The total is
$\sigma_t = (2\pi/k^2)\sum_J g_J\,\mathrm{Re}(1-U_{nn})$, and the capture is the
total minus the other reactions.

**R-matrix limited** is the general form of this method. Each particle pair has
its own channels, so reactions such as (n,α) and (n,p) come from the same
resonances.

**Line shapes at a temperature.** For SLBW and MLBW, `tempr` above 0 K replaces
the line shapes with the functions ψ and χ:

$$
\psi(\theta, x) = \frac{\theta}{2\sqrt\pi}\int_{-\infty}^{\infty}
\frac{e^{-\theta^2(x-y)^2/4}}{1+y^2}\,dy,
\qquad \theta = \frac{\Gamma}{\Delta},\quad \Delta = \sqrt{\frac{4k_BTE}{A}}
$$

Here $x = 2(E-E'_r)/\Gamma$. The function χ has $2y$ in place of 1 in the
numerator. This is an approximation. The standard procedure is 0 K in RECONR and
then {doc}`broadr`.

### Unresolved range

Here the evaluation gives only average widths $\bar\Gamma$ and the average level
spacing $D$. RECONR calculates the average cross sections at infinite dilution:

$$
\langle\sigma_x\rangle = \frac{2\pi^2}{k^2}\sum_{l,J}\frac{g_J}{D_{lJ}}
\left\langle \frac{\Gamma_n\Gamma_x}{\Gamma} \right\rangle
$$

The average is over the chi-square distributions of the widths, with a fixed
quadrature. The elastic cross section also has the potential scattering and an
interference term. If the flag LSSF is 1, MF3 already has the average cross
sections, and RECONR does not add them again.

## Method

1. **Start grid.** The start grid has the resonance energies and the points at
   half height, the points of all the MF3, MF10, MF12, MF13 and MF23 tables, the
   decade points (1, 2 and 5), 0.0253 eV, and your extra energies.
2. **Linear tables.** RECONR divides each interval of an MF3 table until linear
   interpolation agrees with the interpolation law of the evaluation.
3. **Thresholds.** If a threshold is lower than $-Q(A+1)/A$, RECONR moves it up
   to that value.
4. **Resonances.** RECONR divides each interval in two until the value at the
   middle agrees with linear interpolation (see the next section).
5. **Sums.** RECONR calculates the total and the other redundant reactions (for
   example MT4, and MT103 to MT107 if they have levels) again from their parts.
   So the sums are always correct on the tape.

### When an interval is good

Let $\Delta\sigma$ be the difference between the calculated value and the linear
value at the middle of the interval. RECONR accepts the interval if

$$
|\Delta\sigma| \le \mathrm{err}\cdot\sigma
$$

Below 0.5 eV the limit is err/5, because the thermal range is important. If the
test fails, RECONR accepts the interval only if the two conditions that follow
are true:

$$
|\Delta\sigma| \le \mathrm{errmax}\cdot\sigma
\qquad\text{and}\qquad
|\Delta\sigma| \le 2\,\mathrm{errint}\,\frac{E}{\Delta E}
$$

The second condition is the **resonance integral criterion**. The error of a
narrow interval in $\int\sigma\,dE/E$ is approximately
$|\Delta\sigma|\,\Delta E/(2E)$. If this error is less than errint (in barns),
more points do not help an integral quantity. This removes many points from high,
narrow resonances.

RECONR also divides an interval that is more than 4.1 times wider than the
interval before it, and it stops when two energies are equal to 9 figures. The
listing gives an estimate of the resonance integral error in energy bands.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf npend` | | ENDF input, PENDF output |
| 2 | `'text'` | `label` | Label of the tape |
| 3 | `mat ncards ngrid` | `description`, `extra_energies` | Material, number of text cards, number of extra energies |
| 4 | `err` | `tolerance` | Relative tolerance (0.001 in Python) |
| | `tempr` (0) | `temperature` | Temperature (K) for ψ and χ |
| | `errmax` (10·err) | `max_tolerance` | Largest tolerance with the integral criterion |
| | `errint` (err/20000) | `integral_tolerance` | Largest integral error for each point (barns) |
| 5 | text cards | | For MF1/MT451 |
| 6 | energies | | Extra grid points |

Repeat cards 3 to 6 for each material. `0/` ends the input.

```{literalinclude} ../../examples/h2-reconr/input
:language: text
```

```python
from rustjoy import Evaluation
from rustjoy.operations import Reconstruct

pendf = Evaluation.from_file("tape20") | Reconstruct(tolerance=0.001)
```

## Output

A PENDF tape with MF1 (new dictionary), MF2 (MT151 with the scattering radius,
and MT152 with the unresolved cross sections at infinite dilution if there is an
unresolved range), linear MF3, and linear MF10, MF12, MF13 and MF23 if the
evaluation has them.

## How to select the tolerance

* 0.001 (0.1%) is normal for Monte Carlo libraries.
* 0.005 to 0.01 is frequently sufficient for broad groups.
* To turn off the integral criterion, set `errmax` equal to `err`.
* Use the same tolerances in BROADR.

## Limits

* Only SLBW and MLBW accept `tempr` above 0 K.
* LRF=5 stops the module.
* The tolerance is for the interpolation. It is not the uncertainty of the data.
  For the uncertainty, see {doc}`errorr`.
