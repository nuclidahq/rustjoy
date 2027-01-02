# ERRORR: covariances

An evaluation also gives the uncertainties of the data and their correlations. ERRORR
changes them to multigroup covariance matrices, which sensitivity and uncertainty codes
use. {doc}`covr` plots the results. In Python, use {func}`rustjoy.njoy.errorr`.

## Physics

### Covariance, standard deviation, correlation

For two quantities $x$ and $y$ (for example the capture cross section in two groups):

$$
\mathrm{cov}(x,y) = \langle(x-\bar x)(y-\bar y)\rangle,\quad
\mathrm{rcov}(x,y) = \frac{\mathrm{cov}(x,y)}{\bar x\,\bar y},\quad
\mathrm{corr}(x,y) = \frac{\mathrm{cov}(x,y)}{s_x s_y}
$$

The square root of $\mathrm{rcov}(x,x)$ is the relative standard deviation. If a result
$R$ has the relative sensitivities $S_x$, its relative variance is

$$
\left(\frac{s_R}{R}\right)^2 = \sum_{x,y}S_x\,\mathrm{rcov}(x,y)\,S_y
$$

### The data types

| `mfcov` | Covariances of | Needs |
| --- | --- | --- |
| 31 | ν̄ | GENDF tape |
| 33 | Cross sections, also from resonance parameters (MF32) | PENDF or GENDF tape |
| 34 | Angular distributions ($\bar\mu$) of elastic scattering | PENDF or GENDF tape |
| 35 | Fission spectrum | GENDF tape |
| 40 | Production of radioactive nuclides | GENDF tape |

### Covariances of cross sections (MF33)

The evaluator gives the covariance in energy intervals $k$, as components with different
laws (LB):

| LB | Covariance of $\sigma_x(E)$ and $\sigma_y(E')$ |
| --- | --- |
| 0 | Absolute: $F_k$ if $E$ and $E'$ are in the same interval |
| 1 | Relative: $F_k\,\sigma_x\sigma_y$ if they are in the same interval |
| 2 | Relative, full correlation: $F_kF_{k'}\,\sigma_x\sigma_y$ |
| 3 | As 2, with different tables for $E$ and $E'$ |
| 4 | Product of 1 and 2 |
| 5 | Relative matrix: $F_{kk'}\,\sigma_x\sigma_y$ |
| 6 | As 5, not square, for two different reactions |
| 8 | Variance for short-range effects: only on the diagonal, and smaller for a wider group |

### Derived reactions

Some reactions are sums of others, for example the total. The evaluation then gives
coefficients in energy ranges: $\sigma_x = \sum_i A_{xi}\,\sigma_i$. The covariance is

$$
\mathrm{cov}(x,y) = \sum_{i,j}A_{xi}\,A_{yj}\,\mathrm{cov}(i,j)
$$

If the cross section was measured as a ratio to a standard, its covariance also
contains that of the standard. ERRORR reads the standard from the tape `nstan`.

### Resonance parameters (MF32)

In the resonance range, the uncertainties are those of the resonance parameters $p$
(energies and widths). The covariance of the group cross sections is

$$
\mathrm{cov}(\sigma_{x,g},\sigma_{y,g'}) =
\sum_{m,n}\frac{\partial\sigma_{x,g}}{\partial p_m}\,
\mathrm{cov}(p_m,p_n)\,
\frac{\partial\sigma_{y,g'}}{\partial p_n}
$$

With `irespr`=1, ERRORR calculates the sensitivities numerically: it changes each parameter
by a small quantity (1%) and calculates the group cross sections again. For R-matrix
limited data it uses the SAMMY derivatives. `dap` adds an uncertainty of the scattering
radius.

### Fission spectrum (MF35)

A spectrum always has the integral 1. So if one part increases, another must decrease,
and the sum of each row of the covariance matrix must be zero. ERRORR tests this. If the
test fails, it corrects the matrix, as the ENDF manual says:

$$
F'_{ij} = F_{ij} - \chi_i\,S_j - \chi_j\,S_i + \chi_i\chi_j\sum_m S_m,
\qquad S_i = \sum_j F_{ij}
$$

The matrix is for one incident energy range. `efmean` selects it (2 MeV is the default).

## Method

1. ERRORR makes a **union grid** with your group bounds and the energies of the
   covariance data.
2. It gets the group cross sections and the flux on this grid, from the PENDF tape (with the
   weight function) or from a GENDF tape. From a GENDF tape, the flux and the cross section
   are constant in each group.
3. It calculates the covariances on the union grid.
4. It adds the intervals to get your groups, with the flux as the weight:

$$
\mathrm{cov}(\sigma_{x,G},\sigma_{y,G'}) =
\frac{\sum_{g\in G}\sum_{g'\in G'}\phi_g\phi_{g'}\,\mathrm{cov}(\sigma_{x,g},\sigma_{y,g'})}
{\phi_G\,\phi_{G'}}
$$

5. It adds the part of the resonance parameters.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nendf npend ngout nout nin nstan` | ENDF, PENDF, GENDF, output, earlier output, standards |
| 2 | `matd ign(1) iwt(6) iprint(1) irelco(1)` | Material, groups, weight, print option, 1 relative or 0 absolute |
| 3 | `mprint tempin(300)` | Print option of the group averages, temperature |
| 7 | `iread mfcov(33) irespr(1) legord(1) ifissp efmean(2e6) dap(0)` | Selection of reactions, type, method for MF32 |
| 8 to 11 | reactions, energy ranges, coefficients, other materials | If `iread` is 1 or 2 |
| 12, 13 | group bounds, weight | As {doc}`groupr` |

`iread`=0 uses all the reactions with covariances in the evaluation. The card numbers are
those of NJOY2016.

```{literalinclude} ../../examples/h2-errorr/input
:language: text
:lines: 15-19
```

## Output

A tape with the group bounds (MF1/MT451), the group cross sections (MF3) and the covariance
matrices (MF33, or the number that you selected).

## Limits

* The covariances are for infinite dilution. They do not include self-shielding.
* LB=7 is only for MF35. LB=9 and other laws are not in the code.
* MF34 has only elastic scattering (MT2).
* If the evaluation has no covariances, ERRORR writes a message and stops its work.
* The old area method (`irespr`=0) does not work for ENDF-6 data.
* A maximum of 150 reactions.
