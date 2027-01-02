# POWR: EPRI-CELL and EPRI-CPM libraries

POWR makes the input of the library codes of the Electric Power Research Institute (EPRI). The
operation is {class}`~rustjoy.operations.PowrLibrary`.

| `lib` | For | Groups of the GENDF tape |
| --- | --- | --- |
| 1 | GAMTAP: fast library of EPRI-CELL (GAM) | 68 (GAM-I), or the 185-group structure |
| 2 | LIBRAR: thermal library of EPRI-CELL (THERMOS) | 35, or the 185-group structure |
| 3 | CLIB: library of EPRI-CPM | 69, or the 185-group structure |

If the GENDF tape has the 185-group structure, POWR can collapse it to the groups of the library
(`iclaps`).

## Physics

### Fast library

For each material: absorption, fission, ν̄ and the fission spectrum, the $P_0$ and $P_1$ elastic
matrices, and the inelastic and (n,2n) matrices. The self-shielding is given as f-factors of the
absorption and the fission against the temperature and the background cross section:

$$
f_x(T,\sigma_0) = \frac{\sigma_x(T,\sigma_0)}{\sigma_x(T_{ref},\infty)}
$$

### Thermal library

The thermal cross sections and the $P_0$ matrix at each temperature. You give the constants for
the slowing-down and the fission energy on the cards (ξ, α, $\bar\mu$, ν, κ, λ and
$\sigma_s$), or POWR uses the values of the GENDF tape.

### CPM library

This library is similar to that of {doc}`wimsr`. It has the cross sections, the resonance
integrals, the $P_1$ matrices and the burnup data in some "subfiles". POWR changes the shielded
cross sections to resonance integrals with the intermediate resonance parameter λ:

$$
I(\sigma_b) = \frac{\sigma_b\,\sigma(\sigma_0)}{\sigma_b+\sigma(\sigma_0)},
\qquad \sigma_0 = \sigma_b-\lambda\sigma_p
$$

Here $\sigma_b$ is one of the sigma zeros of the GENDF tape. POWR interpolates to get
$\sigma(\sigma_0)$.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `ngendf nout` | GENDF tape, output |
| 2 | `lib iprint iclaps` | Library, print option, 0 to collapse the groups |

Fast library, for each material:

| Card | Values | Meaning |
| --- | --- | --- |
| 3 | `matd rtemp(300) iff(1) nsgz izref(1)` | MAT, reference temperature, 1 for f-factors, number of sigma zeros, reference sigma zero |
| 4 | `'name'` | Name of the nuclide |
| 5 | `'name'` | Name of the fission spectrum |

Thermal library, for each material:

| Card | Values | Meaning |
| --- | --- | --- |
| 3 | `matd idtemp 'name'` | MAT, temperature identifier, name |
| 4 | `itrc mti mtc` | Transport correction option, thermal MT numbers |
| 5 | `xi alpha mubar nu kappaf kappac lambda sigmas` | Constants |

The CPM library has more cards: see {class}`~rustjoy.operations.CpmLibrary` and the NJOY2016 manual.

```{literalinclude} ../../examples/h2-powr/input
:language: text
:lines: 15-32
```

```python
from rustjoy.operations import GroupAverage, PowrLibrary

library = pendf | GroupAverage(groups="gam-i-68") | PowrLibrary.fast()
library.to_file("h2.gamtap")
```

## Limits

* `lib`=1 with a negative MAT (absorption from the input only) ends the input. It does not work in
  NJOY2016.
* `lib`=3 does not find the $P_1$ matrices on the GENDF tape. Use `ip1opt`=1.
* `lib`=3 takes some values from its work memory and not from card 5. rustjoy does the same.
* These libraries are old. Use this module only if your code needs it.
