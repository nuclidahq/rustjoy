# COVR: correlations

COVR reads the covariances of {doc}`errorr` and makes one of these:

* **plots** of the correlations and the standard deviations, for {doc}`viewr`;
* a **small text library** of the covariances or correlations.

In Python, use {func}`rustjoy.njoy.covr`.

## Physics

COVR changes a relative covariance matrix to standard deviations and correlation
coefficients:

$$
s_i = \sqrt{\mathrm{rcov}_{ii}},\qquad
c_{ij} = \frac{\mathrm{rcov}_{ij}}{s_i\,s_j}
$$

A correlation coefficient is between −1 and 1:

* near 1: the two values have the same error (for example, from the same normalisation);
* 0: the errors are independent;
* negative: if one is too high, the other is usually too low.

A coefficient out of the range −1 to 1 shows an error in the evaluation or in the rounding
of its data.

## The plot

A plot has three parts: the correlation matrix as a shaded map, and a curve along each of
its two axes. The curves are the relative standard deviations (in percent) of the two
reactions. If the two reactions are the same, one curve is the cross section (or ν̄, or the
spectrum). The energy axes are logarithmic. COVR does not plot the energies below the
threshold of the reactions, or below `epmin`.

## The library

The library has a compact format ("boxer"). Many values of a covariance matrix are equal to
the value before them, or to the value above them in the matrix. The format keeps one value
and the number of times that it repeats.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nin nout nplot` | ERRORR tape, library (0 for plots), plot tape |

For plots (`nout`=0):

| Card | Values | Meaning |
| --- | --- | --- |
| 2 | `icolor(0)` | 0 black and white, 1 color, 2 color with your levels |
| 2' | `nlev`, levels | If `icolor`=2 |
| 2a | `epmin(0)` | Lowest energy to plot (eV) |
| 3a | `irelco(1) ncase(1) noleg(0) nstart(1) ndiv(1)` | Type of the covariances, number of cases, legend, first figure number, divisions |
| 4 | `mat mt mat1 mt1` | One card for each case. Only `mat`: all the reactions |

For a library (`nout` not 0):

| Card | Values | Meaning |
| --- | --- | --- |
| 2b | `matype(3) ncase(1)` | 3 covariances, 4 correlations |
| 3b | `'hlibid'` | Name of the library (6 characters) |
| 3c | `'hdescr'` | Description (21 characters) |
| 4 | `mat mt mat1 mt1` | As above |

```{literalinclude} ../../examples/h2-covr/input
:language: text
:lines: 20-41
```

## Limits

* `irelco` must agree with the ERRORR tape. For plots, COVR changes absolute covariances to
  relative ones. For a library it does not change them.
* If you ask for "all the reactions", the number of plots is $n(n+1)/2$ for $n$ reactions.
