# DTFR: DTF tables

DTFR writes the cross sections of a GENDF tape as tables for discrete-ordinates codes
in the DTF-IV format (also DOT, ANISN and ONEDANT). The operation is
{class}`~rustjoy.operations.DtfTables`.

## Physics

### The transport table

A transport code with isotropic sources in groups solves, for the order $l$ of the
Legendre expansion:

$$
\mu\frac{d\psi_g}{dx}+\sigma_{t,g}\psi_g =
\sum_{l}\frac{2l+1}{2}P_l(\mu)\sum_{g'}\sigma_{l,g'\to g}\,\phi_{l,g'} + S_g
$$

The table for each order $l$ has one column for each group $g$. The positions in the column
are:

| Position | Content |
| --- | --- |
| 1 to `iptotl`−3 | Edits: reaction cross sections that you select |
| `iptotl`−2 | Absorption |
| `iptotl`−1 | $\bar\nu\sigma_f$ |
| `iptotl` | Total |
| `iptotl`+1 to `ipingp`−1 | Up-scatter, $\sigma_{g+1\to g}$, … |
| `ipingp` | In-group scattering, $\sigma_{g\to g}$ |
| `ipingp`+1 to `itabl` | Down-scatter, $\sigma_{g-1\to g}$, $\sigma_{g-2\to g}$, … |

Group 1 has the **highest** energy. This is the opposite of a GENDF tape.

### Absorption

DTFR calculates the absorption as the total minus the sum of the $P_0$ scattering
out of the group:

$$
\sigma_{a,g} = \sigma_{t,g} - \sum_{g'}\sigma_{0,g\to g'}
$$

So the table has an exact neutron balance. An (n,2n) reaction gives two neutrons, so it makes
the absorption smaller. The value can be less than zero at high energy.

### Thermal groups

For the groups below the thermal limit (`ntherm` groups), DTFR uses the thermal matrices
(`mti` inelastic, `mtc` elastic) in place of the elastic matrix.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nin nout npend nplot` | | GENDF, output, PENDF (for the plots), plot tape |
| 2 | `iprint ifilm iedit` | | Print, plots (0, 1 or 2), 0 tables with the edits or 1 separate edits |

If `iedit`=0, you define the layout ({class}`~rustjoy.operations.TableLayout`):

| Card | Values | Meaning |
| --- | --- | --- |
| 3 | `nlmax ng iptotl ipingp itabl ned ntherm` | Number of tables (orders), groups, positions, edits, thermal groups |
| 3a | `mti mtc nlc` | If `ntherm` is not 0 |
| 4 | edit names | `iptotl`−3 names |
| 5 | `pos mt mult` | One edit: position, reaction and multiplicity. Repeat |

If `iedit`=1, the layout is that of the CLAW library, with 43 edit positions, and card 3 has
only `nlmax ng`. In Python this is `DtfTables.claw(tables=5, groups=30)`.

| Card | Values | Meaning |
| --- | --- | --- |
| 7 | `nptabl ngp` | Photon tables and groups |
| 8 | `'hisnam' mat jsigz dtemp` | One material: name, MAT, index of sigma zero, temperature. Repeat |

```{literalinclude} ../../examples/photon-gaminr/input
:language: text
:lines: 19-29
```

## Output

The tables as text, and a plot tape for {doc}`viewr` with the group cross sections over the
pointwise ones, and 3-D plots of the scattering tables.

## Limits

* One sigma zero for each material: no f-factors.
* You must know the positions that your code needs.
* The last position of a table collects all the scattering that is farther away. Check that
  `itabl` is large enough.
* With `nplot`=0 and plots on, NJOY2016 writes the plot commands to the listing.
