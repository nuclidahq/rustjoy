# PURR: probability tables

PURR treats the same problem as {doc}`unresr`, but with a Monte Carlo method. It
makes random sets of resonances ("ladders") with the correct statistics, calculates
their cross sections, and counts how frequently each total cross section occurs. The
result is a **probability table** that a Monte Carlo transport code can sample.

The operation is {class}`~rustjoy.operations.ProbabilityTables`.

## Physics

### Why a table

An average cross section cannot give the correct flux dips in the unresolved range.
A probability table gives, at each energy, the probability $p_i$ that the total cross
section is in bin $i$, and the average cross sections $\sigma_{x,i}$ in that bin. The
code selects a bin at random for each collision. Then the self-shielding is correct
without a background cross section, in all geometries and mixtures.

### The statistics of the resonances

* **Level spacing.** The spacing of the resonances with the same $l$ and $J$ has the
  Wigner distribution:

$$
p(s)\,ds = \frac{\pi s}{2D^2}\exp\left(-\frac{\pi s^2}{4D^2}\right)ds
\quad\Rightarrow\quad
s = D\sqrt{\frac{4}{\pi}}\sqrt{-\ln r}
$$

  with $r$ a random number between 0 and 1.

* **Widths.** The neutron, fission and competitive widths have chi-square
  distributions. The evaluation gives the number of degrees of freedom. PURR
  samples them from tables with 20 equally probable values. The capture width is
  constant, because it is a sum of many channels.

* **Line shape.** Each resonance has the SLBW shape with the Doppler functions ψ and
  χ at each temperature.

## Method

For each energy of the unresolved range:

1. PURR makes a ladder for each sequence ($l$, $J$). It is long, and PURR does not
   use 300 resonance spacings at each end, so the ends have no effect.
2. It selects 10 000 random energies in the ladder and calculates the total, elastic,
   fission and capture cross sections at all the temperatures. A negative elastic cross
   section becomes 1 microbarn.
3. The first ladder gives the limits of the bins. The bins at the two ends are narrow,
   because the low tail of the total cross section controls the transmission through
   thick materials.
4. PURR puts all the samples into the bins, and starts again with the next ladder.
5. It calculates the Bondarenko cross sections in two ways: directly from the samples,
   and from the table.
6. It multiplies the results by a factor, so that the averages agree with the
   calculated infinite-dilution values.

The random numbers always start from the same seed. So two runs with the same input
give the same table.

### Bondarenko values from the table

$$
\bar\sigma_x(\sigma_0) =
\frac{\sum_i p_i\,\sigma_{x,i}/(\sigma_0+\sigma_{t,i})}
{\sum_i p_i/(\sigma_0+\sigma_{t,i})}
$$

The listing gives the two sets, so you can examine the quality of the table.

### Heating

If the PENDF tape has the partial heating of HEATR (MT302 elastic, MT318 fission, MT402
capture), the table also has the heating in each bin. If it has only MT301, the heating
is the same in all bins. Without HEATR data the heating is zero. So run HEATR **before**
PURR, with `kerma=["elastic", "fission", "capture"]`.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf nin nout` | | ENDF tape, input PENDF, output PENDF |
| 2 | `mat ntemp nsigz` | `temperatures`, `sigma_zeros` | Material and numbers |
| | `nbin` | `bins` (20) | Bins of the table, 15 or more |
| | `nladr` | `ladders` (64) | Number of ladders |
| | `iprint` (1) | `detailed_listing` | Print option |
| | `nunx` (0) | `energy_points` | Number of energies to use (0: all) |
| 3 | temperatures | | In K |
| 4 | sigma zeros | | In barns, start with 1e10 |

```{literalinclude} ../../examples/sn119-purr/input
:language: text
:lines: 16-21
```

```python
from rustjoy.operations import ProbabilityTables

pendf = pendf | ProbabilityTables(bins=20, ladders=64)
```

## Output

* **MF2/MT152**: self-shielded cross sections, as UNRESR writes them.
* **MF2/MT153**: the probability table: for each energy the probabilities, and the total,
  elastic, fission, capture and heating values of each bin. If LSSF is 1, these are
  factors that multiply the MF3 cross sections. {doc}`acer` copies them to the ACE file.

If the material has no unresolved range, PURR copies the tape.

### The listing

For each energy the listing has the smooth background (`bkgd`), the calculated
infinite-dilution values (`infd`), the averages of the samples (`aver`), their standard
deviation in percent (`pcsd%`) and the number of resonances (`nres`). If `aver` and `infd`
do not agree, use more ladders.

## Limits

* The time is proportional to the number of ladders. 4 ladders are good for a test only;
  use 32 to 100 for a library.
* PURR uses the SLBW formalism. The interference between resonances is not in the
  samples.
* The cross sections at two energies are independent in the table. This is correct
  only if a collision changes the energy by many resonance spacings.
