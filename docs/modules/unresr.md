# UNRESR: self-shielding in the unresolved range

In the unresolved range the resonances are too close to measure one by one, but
they are still there. In a thick or concentrated material, the flux has a dip at
each resonance, so the effective cross section is smaller than the average. This is
**self-shielding**. UNRESR calculates these effective cross sections with the ETOX
method.

The operation is {class}`~rustjoy.operations.Unresolved`. For Monte Carlo codes, use
{doc}`purr`.

## Physics

### The Bondarenko model

Let the other nuclides of the mixture have a constant cross section $\sigma_0$
for each atom of this nuclide. In the narrow resonance approximation the flux is
proportional to $1/(\sigma_0+\sigma_t(E))$. The effective cross section is

$$
\bar\sigma_x(\sigma_0) =
\frac{\displaystyle\left\langle\frac{\sigma_x}{\sigma_0+\sigma_t}\right\rangle}
{\displaystyle\left\langle\frac{1}{\sigma_0+\sigma_t}\right\rangle}
$$

If $\sigma_0$ is very large (10¹⁰ b) there is no self-shielding: this is infinite
dilution. If it is small, the nuclide is almost pure. The average $\langle\ \rangle$
is over an energy interval with many resonances, and over the distributions of the
widths and of the spacings.

The transport needs also the current-weighted total. Its flux is
$1/(\sigma_0+\sigma_t)^2$.

### Average over one sequence

A sequence is all the resonances with the same $l$ and $J$. For each sequence,
UNRESR uses the SLBW shape with the Doppler function ψ. The background cross
section is the sum of

$$
\sigma_m = \sigma_0 + \sigma_{bkg} + \sigma_{pot} + \sigma_{int}
$$

Here $\sigma_{bkg}$ is the smooth cross section of MF3, and $\sigma_{int}$ is the
average of the interference between the potential and the resonance scattering.
The average over one resonance gives the integral

$$
J(\beta,\zeta) = \int_0^\infty\frac{\psi(x,\zeta)}{\beta+\psi(x,\zeta)}\,dx,
\qquad
\beta = \frac{\sigma_m}{s_0},\quad
s_0 = \frac{4\pi}{k^2}\,g_J\frac{\Gamma_n}{\Gamma},\quad
\zeta = \frac{\Gamma}{\Delta}
$$

with the Doppler width $\Delta = 2\sqrt{E\,k_BT/A}$. UNRESR calculates $J$ with a
quadrature, and averages it over the chi-square distributions of the neutron, fission
and competitive widths (10 points each). The capture width is constant.

### Overlap of the sequences

The resonances of two sequences can overlap. UNRESR reduces the part of each
sequence by the factor $1-\sum J$ of the other sequences. This is the overlap
correction of the ETOX method. The effective cross section is then, with $t_x$ the
corrected sum of $J\,\Gamma_x/D$,

$$
\bar\sigma_x = \sigma_m\,\frac{\sum t_x}{1-\sum t}
$$

plus the smooth part of the reaction.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf nin nout` | | ENDF tape, input PENDF, output PENDF |
| 2 | `mat ntemp nsigz iprint` | `detailed_listing` | Material, numbers of temperatures and sigma zeros, print option |
| 3 | temperatures | `temperatures` | They must be on the PENDF tape |
| 4 | sigma zeros | `sigma_zeros` (1e10) | In barns; start with 1e10 and go down |

`0/` ends the input.

```{literalinclude} ../../examples/pu241-unresr/input
:language: text
:lines: 18-23
```

```python
from rustjoy.operations import Unresolved

pendf = pendf | Unresolved(sigma_zeros=[1e10, 1e5, 1e4, 1000, 100, 10, 1])
```

## Output

Section MF2/MT152. For each energy and sigma zero it has five cross sections:
total, elastic, fission, capture and current-weighted total. {doc}`groupr` uses them
for self-shielded group constants.

If the flag LSSF is 1, the average cross section is in MF3, and the unresolved
parameters give only the self-shielding.

## Limits

* The method is not accurate for a small $\sigma_0$ (strong self-shielding). PURR
  is better there.
* The energies are those of the evaluation. UNRESR adds standard energies between two
  points if the second is 1.26 times the first or more. PURR uses the same energies.
* A temperature below 1 K is used as 1 K.
* If you run UNRESR and then PURR, the MT152 of PURR replaces that of UNRESR.
