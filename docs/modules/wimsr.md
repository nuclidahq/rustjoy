# WIMSR: WIMS libraries

WIMSR makes the data of one material for the thermal reactor codes WIMS-D and WIMS-E. In
Python, use {func}`rustjoy.njoy.wimsr`.

## Physics

### Groups

The standard WIMS structure has 69 groups:

| Groups | Range | Treatment |
| --- | --- | --- |
| 1 to 14 | Fast | Infinite dilution |
| 15 to 27 | Resonance | Resonance integral tables |
| 28 to 69 | Thermal, below 4 eV | Temperature-dependent matrices |

You can give other numbers.

### Resonance integrals

In the resonance groups, WIMS uses tables of **resonance integrals** against the temperature and
the background cross section. WIMSR calculates them from the self-shielded group constants of
{doc}`groupr`:

$$
I_x(\sigma_b) = \frac{\sigma_b\,\sigma_x(\sigma_0)}{\sigma_b+\sigma_a(\sigma_0)},
\qquad \sigma_b = \sigma_0+\lambda\,\sigma_p
$$

$x$ is absorption or $\bar\nu$-fission, $\sigma_a$ is the absorption and $\sigma_p$ is the
potential scattering. λ is the Goldstein-Cohen intermediate resonance parameter of the
group. It is 1 if the resonances are narrow (the neutron always leaves the resonance in one
collision), and 0 if they are very wide. You give λ for each resonance group.

### Transport correction

WIMS uses $P_0$ scattering with a transport-corrected total:

$$
\sigma_{tr,g} = \sigma_{s,g}+\sigma_{a,g}-\sigma_{1,g}
$$

$\sigma_{1,g}$ is the $P_1$ scattering, weighted with a current spectrum. The spectrum comes from
the card `p1flx`, or from the $P_1$ flux of the GENDF tape. WIMSR also takes $\sigma_{1,g}$ out of
the in-group scattering if there are no $P_1$ matrices in the file (`ip1opt`=1).

### Other data

* **Absorption**: capture + fission − (n,2n). So the two neutrons of (n,2n) are correct in the
  balance.
* **Slowing-down power**: $\xi\sigma_s/\Delta u$, for each unit of lethargy.
* **Thermal groups**: the scattering matrix comes from the THERMR data (`mti`, `mtc`). WIMSR moves
  the scattering from the thermal groups to the resonance groups into the first thermal group,
  because WIMS has no up-scatter into the resonance range.
* **Fission spectrum**: the sum is 1.
* **Burnup data**: energy for each fission, decay constants and fission product yields, which you
  give in the input.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `ngendf nout` | GENDF tape, output |
| 2 | `iprint iverw igroup` | Print option; 4 WIMS-D or 5 WIMS-E; 0 is 69 groups or 9 is your structure |
| 2a | `ngnd nfg nrg igref` | If `igroup`=9: groups, fast groups, resonance groups, reference group |
| 3 | `mat nfid rdfid iburn` | MAT, identifiers, burnup data option |
| 4 | `ntemp nsigz sgref ires sigp mti mtc ip1opt inorf isof ifprod jp1` | See below |
| 5, 6 | burnup data | If `iburn` is more than 0 |
| 7 | λ values | One for each resonance group |
| 8 | `p1flx` | `jp1` values of the current spectrum |

Card 4: numbers of temperatures and sigma zeros (0 is all), reference sigma zero, number of
temperatures of the resonance tables (0 is no tables), potential cross section, thermal MT
numbers, $P_1$ option (1 is no $P_1$ matrices), `inorf`=1 for no fission resonance table,
`isof`=1 to write a fission spectrum, fission product flag, number of current values.

```{literalinclude} ../../examples/pu241-wimsr/input
:language: text
:lines: 45-60
```

The GROUPR run must have `ign`=9 (69 groups), the thermal MT and ν̄ (MT452). See the full deck in
`examples/pu241-wimsr`.

## Limits

* A maximum of 10 temperatures.
* A scattering band of one group gets its length but not its value. A program that reads the file
  then uses wrong positions. This is a defect of NJOY2016.
* More than about 300 groups, or a record with more than 306 words (for example 10 sigma
  zeros with 20 orders), gives wrong results with no message.
* More limits are in the [README](https://github.com/nuclidahq/rustjoy#known-limits).
