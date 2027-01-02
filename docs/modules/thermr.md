# THERMR: thermal scattering

Below approximately 4 eV, the energy of the neutron is similar to the thermal
energy of the atoms and to the energy of the chemical bonds. Then

* the neutron can gain energy (up-scatter);
* the bonds change the cross section and the spectrum;
* in a crystal, the neutron wave is diffracted.

THERMR calculates these cross sections and distributions and adds them to the PENDF
tape. The operation is {class}`~rustjoy.operations.Thermal`. {doc}`leapr` makes the scattering law
that THERMR reads.

## Physics

There are three types of thermal scattering:

| Type | Energy changes? | Materials |
| --- | --- | --- |
| Incoherent inelastic | Yes | All |
| Coherent elastic (Bragg) | No | Crystals: graphite, Be, BeO, metals |
| Incoherent elastic | No | Solids with hydrogen: ZrH, polyethylene, ice |

### Incoherent inelastic scattering

The double-differential cross section uses the scattering law $S(\alpha,\beta)$:

$$
\sigma(E\to E',\mu) = \frac{\sigma_b}{2k_BT}\sqrt{\frac{E'}{E}}\;
e^{-\beta/2}\,S(\alpha,\beta)
$$

$$
\alpha = \frac{E+E'-2\mu\sqrt{EE'}}{A\,k_BT},\qquad
\beta = \frac{E'-E}{k_BT},\qquad
\sigma_b = \sigma_f\left(\frac{A+1}{A}\right)^2
$$

α is the momentum transfer and β is the energy transfer. $\sigma_f$ is the free
cross section and $\sigma_b$ is the bound cross section of the scattering atom. In this
form $S$ is symmetric in β, and the factor $e^{-\beta/2}$ gives detailed balance:
$E\,e^{-E/k_BT}\sigma(E\to E') = E'\,e^{-E'/k_BT}\sigma(E'\to E)$.

**Free gas** (`iin`=1). The atoms have no bonds:

$$
S(\alpha,\beta) = \frac{1}{\sqrt{4\pi\alpha}}
\exp\left(-\frac{\alpha^2+\beta^2}{4\alpha}\right)
$$

For a free gas, THERMR uses the broadened elastic cross section of the PENDF tape for
the integral, and this equation for the shape.

**Tabulated law** (`iin`=2). $S$ comes from MF7/MT4 of the thermal evaluation. THERMR
interpolates $\ln S$ with second-order polynomials. If the flag LAT is 1, the α and β
values are for 0.0253 eV, and THERMR changes them to the real temperature.

**Short collision time (SCT).** Outside the table, $S$ is that of a gas with the effective
temperature $T_{eff}$:

$$
S_{SCT}(\alpha,\beta) = \frac{1}{\sqrt{4\pi\alpha\,T_{eff}/T}}
\exp\left[-\frac{(\alpha-|\beta|)^2}{4\alpha}\frac{T}{T_{eff}} - \frac{|\beta|}{2}\right]
$$

$T_{eff}$ includes the vibration energy of the bonds, so it is larger than $T$.

A molecule can have a second scattering atom, for example O in H₂O. If the evaluation gives
an SCT law for this atom, THERMR adds it to the result. If the evaluation says that the
atom is a free gas, THERMR does not add it: run THERMR for that atom also.

### Coherent elastic scattering

In a powder crystal, the neutron can scatter from a set of planes only if its energy is
higher than the Bragg edge $E_i$ of that set:

$$
\sigma_{coh}(E) = \frac{1}{E}\sum_{E_i<E} f_i,\qquad
\mu_i = 1-\frac{2E_i}{E}
$$

The cross section is zero below the first edge. At each edge it jumps, and then goes down
as $1/E$. The structure factor $f_i$ has the Debye-Waller factor $e^{-4WE_i}$, which makes
the edges smaller when the temperature increases. The $E_i$ and $f_i$ come from
MF7/MT2 of the evaluation, or from the built-in lattices: graphite, beryllium and beryllium
oxide.

### Incoherent elastic scattering

Hydrogen has almost no coherent scattering. In a solid, it scatters with no energy change
as

$$
\sigma(E,\mu) = \frac{\sigma_b}{2}\,e^{-2WE(1-\mu)},
\qquad
\sigma(E) = \frac{\sigma_b}{2}\,\frac{1-e^{-4WE}}{2WE}
$$

$W$ is the Debye-Waller integral. At low energy the cross section becomes $\sigma_b$.

The newest evaluations can have the two elastic types together ("mixed"). THERMR then
writes the coherent part in MT `mtref`+1 and the incoherent part in `mtref`+2.

## Method

* THERMR has a fixed grid of incident energies up to `emax`. It also uses the energies of
  the PENDF tape for the elastic parts, and adds the Bragg edges.
* For each $E$ it selects the $E'$ values by division in two, until linear interpolation
  agrees with the law to `tol`. The start values are those of the β table.
* For each $E\to E'$ it divides the angular distribution into `nbin` parts with equal
  probability, and gives the average cosine of each part.
* Above 3000 K, `emax` increases in proportion to the temperature.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf nin nout` | `law` | Thermal law (0 for free gas), input PENDF, output PENDF |
| 2 | `matde matdp` | | Material on the law tape, material on the PENDF tape |
| | `nbin` | `angle_bins` (8) | Number of equally probable cosines |
| | `ntemp` | `temperatures` | Number of temperatures |
| | `iin` | `inelastic` | 0 none, 1 free gas, 2 tabulated law |
| | `icoh` | `elastic` | Elastic option (see below) |
| | `iform` | `layout` | 0: $E'$ then angles; 1: angles then $E'$ |
| | `natom` | `atoms` | Atoms of the scatterer in a molecule (2 for H₂O) |
| | `mtref` | `reaction` | MT of the result, 221 to 250 |
| | `iprint` | `detailed_listing` | Print option |
| 3 | temperatures | | In K |
| 4 | `tol emax` | `tolerance`, `max_energy` | Tolerance and upper energy (eV) |

The elastic option `icoh`:

| `icoh` | With an ENDF-6 law | Without |
| --- | --- | --- |
| 0 | No elastic scattering | No elastic scattering |
| 1 | From MF7/MT2 | Graphite |
| 2, 3 | | Beryllium, beryllium oxide |
| 11, 12, 13 | | Polyethylene, H in ZrH, Zr in ZrH |

```{literalinclude} ../../examples/zrh-thermr/input
:language: text
:lines: 17-31
```

```python
from rustjoy.operations import Thermal

gas = pendf | Thermal(reaction=221)                            # free gas
zrh = pendf | Thermal(law=law, reaction=227, atoms=1)          # S(α,β) from `law`
```

:::{warning}
With a law, always give `atoms` (`natom`). If you do not give it, THERMR uses 0 and divides the cross
section by it. The result is `NaN`, or the run does not stop.
:::

## Output

* MF3: the inelastic cross section in `mtref`, and the elastic one in `mtref`+1.
* MF6: the distributions, in a form for {doc}`groupr` and {doc}`acer`.

THERMR does not change MT1 or MT2. The modules after it must use the thermal cross section
**in place of** the elastic one below `emax`. GROUPR, ACER and WIMSR do this when you give
them the thermal MT.

## Limits

* The temperature must be on the PENDF tape and, for a tabulated law, in the
  evaluation. THERMR does not interpolate between temperatures.
* Laws with $S$ for negative and positive β (LASYM=1, for cold hydrogen) use the full
  table. A law that LEAPR wrote with `isabt`=1 is rejected.
* A maximum of 64 angle bins.
* The thermal and epithermal cross sections can have a small step at `emax`. A higher
  `emax` makes it smaller.
