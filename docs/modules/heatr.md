# HEATR: heating and radiation damage

HEATR calculates how much energy a neutron reaction gives to the material:

* **Heating**: the kinetic energy of the charged products and of the recoil nucleus
  (kerma, "kinetic energy released in materials").
* **Damage energy**: the part of the recoil energy that displaces atoms from their
  positions in the crystal. This gives the DPA of a material.

The operation is {class}`~rustjoy.operations.Heating`.

## Physics of the heating

### Energy balance

The kerma coefficient of reaction $j$ is the energy that stays near the reaction,
multiplied by the cross section:

$$
K_j(E) = \left(E + Q_j - \bar E_{n,j} - \bar E_{\gamma,j}\right)\sigma_j(E)
$$

$\bar E_n$ is the total energy of the secondary neutrons (yield × average energy), and
$\bar E_\gamma$ is the total energy of the photons. The heating rate of a material is
$\sum_i N_i K_i \Phi$.

This is the **energy balance method**. It needs only the neutron and photon data, not
the charged particles. Its weak point is that it is a small difference between large
numbers: if the photon data of the evaluation do not agree with the Q values, the kerma is
wrong, and can be negative. But the error is then compensated by the photons: the
total energy (neutron heating + photon heating) of a large system stays correct.

### Photons: local or transported

| Setting | Meaning | Use |
| --- | --- | --- |
| `local`=0 | The photon energy leaves. Heating does not include it | Coupled neutron-photon calculations |
| `local`=1 | All the photon energy stays at the reaction | Calculations without photon transport |

If the evaluation has no photon data, all the energy stays at the reaction.

### Each type of reaction

**Discrete scattering** (elastic, and inelastic levels). The average energy of the
scattered neutron is

$$
\bar E_n = \frac{E}{(A+1)^2}\left(1 + 2R\bar\mu + R^2\right),
\qquad
R = A\sqrt{1-\frac{A+1}{A}\frac{(-Q)}{E}}
$$

with $\bar\mu$ the average cosine in the centre of mass (from MF4). For elastic
scattering $R=A$, and the heating is $\sigma E\,\dfrac{2A(1-\bar\mu)}{(A+1)^2}$.

**Continuum reactions**, such as (n,2n): the average energy comes from the spectra of
MF5 and the yield. If the evaluation has File 6, HEATR adds the average energies of the
charged particles and the recoil nucleus directly, and then makes a correction to keep the
energy balance.

**Capture.** The photon takes most of the energy. The nucleus gets

$$
E_R = \frac{E}{A+1} + \frac{E_\gamma^2}{2(A+1)m_nc^2}
$$

The second term is the recoil from the photon. At low energy, this term is the full damage
energy from capture.

**Fission.** $Q$ changes with the incident energy. HEATR uses the energy release
data (MF1/MT458) and removes the delayed neutrons, the delayed photons and the
neutrinos.

You can give your own $Q$ value for a reaction (`q_values`), for example to add the
energy of a decay that comes soon after the reaction.

### Kinematic limits

The kerma must be between two limits that come from the conservation of momentum and
energy only. HEATR calculates them as MT443 (the upper limit, also named "kinematic
kerma"). With `listing="checks"` (`iprint`=2), the listing compares each partial kerma with
its limits and marks the values that are out of them by more than 10%. Use this to find
errors in an evaluation.

If the photon data are bad, MT443 is frequently better than MT301 for a small
sample, where the photons escape.

## Physics of the damage

A recoil nucleus with the energy $E_R$ loses its energy in two ways: to electrons, which
makes heat, and to other nuclei, which displaces atoms. The Robinson formula for the
theory of Lindhard gives the second part:

$$
P(E_R) = \frac{E_R}{1 + F_L\left(3.4008\,\epsilon^{1/6} + 0.40244\,\epsilon^{3/4} + \epsilon\right)},
\qquad \epsilon = \frac{E_R}{E_L}
$$

$$
E_L = 30.724\,Z_RZ_L\left(Z_R^{2/3}+Z_L^{2/3}\right)^{1/2}\frac{A_R+A_L}{A_L}
$$

$$
F_L = \frac{0.0793\,Z_R^{2/3}Z_L^{1/2}(A_R+A_L)^{3/2}}
{\left(Z_R^{2/3}+Z_L^{2/3}\right)^{3/4}A_R^{3/2}A_L^{1/2}}
$$

$R$ is the recoil nucleus and $L$ is an atom of the lattice (the same material). $P$ is
zero if $E_R$ is less than the displacement energy $E_d$. The damage energy production is

$$
D(E) = \sum_j \sigma_j(E)\int f_j(E,\mu)\,P\left(E_R(E,\mu)\right)d\mu
$$

with the unit eV·barn. HEATR uses a 64-point Gauss-Legendre quadrature for the angle.

To get the displacements for each atom, use the NRT formula with the damage energy
$T_{dam}$: $N_d = 0.8\,T_{dam}/(2E_d)$.

The default displacement energies (eV) are:

| Element | $E_d$ | Element | $E_d$ | Element | $E_d$ |
| --- | --- | --- | --- | --- | --- |
| Be, C | 31 | Ca | 40 | Ag | 60 |
| Mg, Si | 25 | Ti to Cu (Z = 22 to 29) | 40 | Ta, W | 90 |
| Al | 27 | Zr, Nb | 40 | Au | 30 |
| | | Mo | 60 | Pb, others | 25 |

`displacement_energy` changes the value.

## MT numbers

HEATR always calculates the total (MT301). You select the others:

| MT | `kerma` name | Content |
| --- | --- | --- |
| 302 | `elastic` | Elastic scattering |
| 303 | `nonelastic` | All but elastic |
| 304 | `inelastic` | Inelastic scattering |
| 318 | `fission` | Fission |
| 401 | `disappearance` | MT102 to MT120 |
| 402 | `capture` | Radiative capture |
| 403 to 407 | `proton`, `deuteron`, `triton`, `helium3`, `alpha` | (n,p) to (n,α) |
| 442 | `photon` | Photon energy production |
| 443 | `kinematic` | Kinematic kerma |
| 444 | `damage` | Total damage energy |
| 445 to 447 | `elastic-damage`, `inelastic-damage`, `disappearance-damage` | Parts of the damage energy |

For a reaction MT, its partial kerma is normally MT+300.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf nin nout nplot` | `plot` | ENDF tape, input PENDF, output PENDF, plot file |
| 2 | `matd npk` | `kerma` | Material, number of partial kermas |
| | `nqa` (0) | `q_values` | Number of Q values to replace |
| | `ntemp` (0) | | Number of temperatures (0: all) |
| | `local` (0) | `local_photons` | 1: photon energy stays at the reaction |
| | `iprint` (0) | `listing` | 0 short, 1 long, 2 checks |
| | `ed` | `displacement_energy` | Displacement energy (eV) |
| 3 | MT numbers | `kerma` | The partial kermas |
| 4, 5 | `mta`, `qa` | `q_values` | Reactions and their Q values |

If a Q value is 99e6 or more, HEATR reads a table of Q against energy.

```{literalinclude} ../../examples/sn119-heatr/input
:language: text
:lines: 15-18
```

```python
from rustjoy.operations import Heating

pendf = pendf | Heating(kerma=["elastic", "capture", "kinematic", "damage"])
```

## Output

New MF3 sections on the PENDF tape. Their unit is eV·barn, and not barn.

## Limits

* A maximum of 25 partial kermas in one run (7 with `iprint`=2).
* The charged particles stop where they start. This is not correct for very thin
  samples or for a gas.
* A File 6 recoil spectrum, if the evaluation has one, gives a better damage energy
  than the estimates for MF4 and MF5 data.
* A plot file without `iprint`=2 has empty kinematic limits: NJOY2016 plots
  memory that it did not set.
* For protons and other charged products, HEATR uses the Coulomb barrier
  $1.029\times10^6\,zZ/(a^{1/3}+A^{1/3})$ eV in its estimate of the emission energy.
