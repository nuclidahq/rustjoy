# MATXSR: MATXS libraries

MATXSR changes GENDF tapes to one MATXS file. The TRANSX code reads this file and makes
cross sections for transport codes. In Python, use {func}`rustjoy.njoy.matxsr`.

## Content

The MATXS format can keep data for many particles and many types of reaction in one file.
It describes each **data type** with an incident particle and an outgoing particle:

| Type | Incident | Outgoing |
| --- | --- | --- |
| `nscat` | n | n |
| `ng` | n | g (photon) |
| `gscat` | g | g |
| `ntherm` | n | n, thermal |

Each material has a submaterial for each data type, temperature and sigma zero. A submaterial
has:

* **vectors**: one value for each group, for example `nwt0` (flux), `ntot0` (total), `nelas`,
  `ng` (capture), `nftot` (fission), `nheat`;
* **matrices**: group to group, for each Legendre order.

MATXSR does not calculate new physics. Its work is to keep the numbers in a small space:

* a vector keeps only the groups between the first and the last value that is not zero;
* a matrix keeps, for each final group, only the band of initial groups that is not zero;
* the submaterials after the first one (the first temperature at infinite dilution) keep only
  the **difference** from it. The differences that are less than 0.1% are zero.

TRANSX then uses these differences to calculate the self-shielded values for a mixture:
$\sigma(T,\sigma_0) = \sigma(T_1,\infty) + \Delta\sigma(T,\sigma_0)$.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `ngen1 ngen2 nmatx ngen3 … ngen8` | GENDF tapes: neutron, photon; output; then p, d, t, He-3, α, photonuclear |
| 2 | `ivers 'huse'` | Version and user name |
| 3 | `npart ntype nholl nmat` | Numbers of particles, data types, text cards, materials |
| 4 | text | Description |
| 5 | particle names | For example `'n' 'g'` |
| 6 | group counts | One for each particle |
| 7 | data type names | For example `'nscat' 'ng'` |
| 8, 9 | `jinp`, `joutp` | Incident and outgoing particle of each type (numbers in the list of card 5) |
| 10 | `'hmat' matno matgg` | Name, MAT, photon MAT (default 100·(MAT/100)). One card for each material |

```{literalinclude} ../../examples/h2-matxsr/input
:language: text
:lines: 30-51
```

## Limits

* 10 particles, 10 data types and 250 materials.
* The particle `n` must come before `g`.
* MATXSR does not compare your group counts with the tape. A wrong count gives a wrong file with no
  message.
* For incident charged particles, NJOY2016 makes wrong total vectors. rustjoy gives the same.
* The constant sub-block of a matrix (for example, capture photons) has its full value at each
  temperature, and not a difference.
