# CCCCR: CCCC interface files

CCCCR makes the standard files of the Committee on Computer Code Coordination (CCCC-IV). Fast
reactor codes use them. In Python, use {func}`rustjoy.njoy.ccccr`.

| File | Content |
| --- | --- |
| ISOTXS | Group cross sections and scattering matrices |
| BRKOXS | Self-shielding factors (Bondarenko f-factors) |
| DLAYXS | Delayed neutron yields and spectra |

These are binary files with 4-byte words. Group 1 has the highest energy.

## Physics

### ISOTXS

The principal cross sections are the total, transport, capture, fission, (n,α), (n,p), (n,2n),
(n,d) and (n,t). CCCCR writes only those that are not zero. The transport cross section is the
weighted total minus the $P_1$ scattering out of the group:

$$
\sigma_{tr,g} = \sigma_{t1,g}-\sum_{g'}\sigma_{1,g\to g'}
$$

ν̄ is the sum of the prompt and the delayed part, divided by the fission cross section:

$$
\bar\nu_g = \frac{\sum_{g'}\sigma_{f,g\to g'}+\bar\nu_{d,g}\,\sigma_{f,g}}{\sigma_{f,g}}
$$

**Fission spectrum** (`ichix`):

| Value | Result |
| --- | --- |
| −1 | One vector, averaged with the flux of the GENDF tape |
| 1 | One vector, averaged with a flux that you give |
| 0 | No spectrum for the isotope |
| 2 or more | Some spectra, with your table that says which one each group uses |

The scattering matrices (total, elastic, inelastic, (n,2n)) are in bands. `nsblok` divides them
into blocks.

### BRKOXS

The self-shielding factor is the shielded cross section divided by that at infinite dilution
and at the first temperature on the tape:

$$
f_x(T,\sigma_0) = \frac{\sigma_x(T,\sigma_0)}{\sigma_x(T_1,\infty)}
$$

It is given for the total, capture, fission, transport and elastic cross sections. The file also
has the potential scattering, $\bar\mu$ and $\xi$ for each group. The background cross
sections are in the file as $\log_{10}\sigma_0$.

### DLAYXS

For each of the delayed neutron families: the decay constant, the spectrum and the yield in
each group.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nin nisot nbrks ndlay` | GENDF tape and the three output files (0 is none) |
| 2 | `lprint ivers 'huse'` | Print option, version, user name |
| 3 | `'hsetid'` | Title |
| 4 | `ngroup nggrup niso maxord ifopt` | Groups, photon groups, isotopes, Legendre order, 1 or 2 for the order of the blocks |
| 5 | `'hisnm' 'habsid' 'hident' 'hmat' imat xspo` | Names, MAT and potential cross section. One card for each isotope |

For ISOTXS: `nsblok maxup maxdn ichix`, the spectrum data, and for each isotope
`kbr amass efiss ecapt temp sigpot adens` (class, mass, energies for each fission and capture,
temperature, potential cross section, density).

For BRKOXS: `nti nzi`, the temperatures and the sigma zeros.

```{literalinclude} ../../examples/pu241-ccccr/input
:language: text
:lines: 46-65
```

The GENDF tape must have MT251, MT252, MT259, MT452 and MT455, and the delayed spectra
(`5 455`).

## Limits

* With more than one isotope, use a **text** GENDF tape. NJOY2016 reads only the first
  isotope of a binary one.
* `ichix` of 0, or of 2 or more, makes NJOY2016 crash for many fissile materials, because it uses
  a number that it did not set. rustjoy stops with a message.
* An isotope that is not on the tape gives a wrong file.
* Space for 20 temperatures, 20 sigma zeros and 200 isotopes, with no check.
