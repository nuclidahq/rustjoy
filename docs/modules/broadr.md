# BROADR: Doppler broadening

The atoms of a hot material move. So a neutron with one speed sees a distribution
of relative speeds. The result is that resonances become wider and lower when the
temperature increases, while their area stays almost constant. BROADR calculates
this effect exactly for a free gas, with the SIGMA1 method.

The operation is {class}`~rustjoy.operations.Broaden`.

## Physics

The broadened cross section keeps the reaction rate: the neutrons at speed $v$ and
the moving atoms have the same number of reactions as neutrons at speed $v$ on
atoms at rest with the cross section $\bar\sigma$. For a Maxwell-Boltzmann
distribution of the atoms this gives

$$
\bar\sigma(y) = \frac{1}{\sqrt\pi\,y^2}\int_0^\infty x^2\,\sigma(x)
\left[e^{-(x-y)^2} - e^{-(x+y)^2}\right]dx
$$

with the dimensionless speeds

$$
y = \sqrt{\alpha E},\qquad x = \sqrt{\alpha E_{rel}},\qquad
\alpha = \frac{A}{k_B\,\Delta T}
$$

$\Delta T$ is the difference between the new temperature and the temperature of
the input. So you can broaden a tape that is already at 300 K to 600 K.

Some results of this equation:

* A $1/v$ cross section does not change.
* A constant elastic cross section increases at low energy, and becomes
  proportional to $1/v$ when $E$ is much less than $k_BT/A$.
* The width of the effect at the energy $E$ is $\Delta = \sqrt{4k_BTE/A}$.

## Method

The cross section is linear in the energy between the points of the PENDF tape, so
$\sigma(x) = \sigma_i + s_i(x^2 - x_i^2)$ in each interval. The integral of each
interval is then exact, with the functions

$$
F_n(a) = \frac{1}{\sqrt\pi}\int_a^\infty z^n e^{-z^2}dz, \qquad
H_n(a,b) = F_n(a) - F_n(b)
$$

for $n$ from 0 to 4. If $a$ and $b$ are almost equal, the difference $H_n$ loses
its figures. BROADR then uses a Taylor series.

* BROADR adds the intervals that are not more than 4 thermal widths from $y$.
  The parts farther away are less than about $10^{-7}$.
* Below the first point, the cross section continues as $1/v$. Above the last
  point, it is constant.
* BROADR makes one energy grid for all the reactions that it broadens. It uses the
  same tests as RECONR (`errthn`, `errmax` and `errint`; see {doc}`reconr`), adds
  points where necessary, and removes points that are not necessary. A hot tape
  normally has fewer points than a cold one.
* BROADR calculates the total again from its parts.

### Energy limit

BROADR broadens up to `thnmax` and copies the data above this energy. The default
is 6.5 MeV, but not more than

* the upper limit of the resolved resonance range, if the material has one;
* the first threshold, if the material does not have resonances.

A negative `thnmax` applies its absolute value without these tests. Use it if you
must broaden above these limits.

In the unresolved range the cross sections are averages, and Doppler broadening
has no meaning for them. BROADR takes the unresolved part (MT152) out before the
calculation and adds it after.

### Bootstrap

With `istrap`=1, each temperature starts from the result of the temperature before
it. This is faster, because the hot tape has fewer points, but the errors add. The
default starts each temperature from the input.

## Thermal quantities

If the temperature is 293.6 K (within 0.1%), the listing gives quantities for
thermal reactors:

| Quantity | Definition |
| --- | --- |
| Thermal value | $\sigma$ at 0.0253 eV |
| Maxwellian integral | $\frac{1}{(k_BT)^2}\int\sigma E e^{-E/k_BT}dE$ |
| g-factor | $\frac{2}{\sqrt\pi}$ × Maxwellian integral / $\sigma(k_BT)$ |
| Resonance integral | $\int\sigma\,dE/E$ from 0.5 eV |
| α, η, K1 | Maxwellian averages of $\sigma_c/\sigma_f$, $\bar\nu\sigma_f/\sigma_a$ and $(\bar\nu-1)\sigma_f-\sigma_c$ |

A g-factor of 1 means a $1/v$ reaction.

## Input

| Card | Values | Python | Meaning |
| --- | --- | --- | --- |
| 1 | `nendf nin nout` | | ENDF tape, input PENDF, output PENDF |
| 2 | `mat ntemp2` | `temperatures` | Material, number of temperatures |
| | `istart` (0) | | 1: continue an earlier run |
| | `istrap` (0) | `bootstrap` | 1: bootstrap |
| | `temp1` (0) | `start_temperature` | Temperature of the input tape to start from |
| 3 | `errthn` | `tolerance` | Relative tolerance |
| | `thnmax` (6.5e6) | `max_energy` | Highest energy to broaden (eV) |
| | `errmax` (10·errthn) | `max_tolerance` | See RECONR |
| | `errint` (errthn/20000) | `integral_tolerance` | See RECONR |
| 4 | temperatures | | In K |

```{literalinclude} ../../examples/sn119-purr/input
:language: text
:lines: 10-15
```

```python
from rustjoy.operations import Broaden

hot = pendf | Broaden(temperatures=[293.6, 600.0, 900.0])
```

## Output

A PENDF tape with one material block for each temperature. BROADR does not broaden
threshold reactions with a high threshold, ν̄ data or distributions: it copies them.

## Limits

* The atoms are a free gas. In a crystal at low temperature, the real effect is a
  little larger; some users give an effective temperature to correct this.
* BROADR broadens the cross section only. It does not change the energy and angle
  of the scattered neutron. For this, see {doc}`thermr`. The resonance up-scatter of
  heavy nuclides is not in the data; the Monte Carlo code must calculate it.
* The listing almost never has the line "thermal capture g-factor", because
  NJOY2016 sets the value back to 0 at each energy.
