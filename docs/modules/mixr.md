# MIXR: mixtures

MIXR adds the cross sections of some materials with weights. The result is a PENDF tape with one
new material. In Python, use the function {func}`rustjoy.mix`.

## Physics

$$
\sigma(E) = \sum_i w_i\,\sigma_i(E)
$$

* To make an **element** from isotopes, the weights are the atom fractions. The sum is 1. The
  result is in barns for each atom.
* To make a **molecule**, the weights are the numbers of atoms. The result is in barns for each
  molecule.
* If the weights are atom densities in atoms/(b·cm), the result is the macroscopic cross section
  in cm⁻¹.

Negative weights are possible, for example to calculate a difference between two evaluations.

## Method

MIXR makes one grid from the energies of all the inputs. Between two points of an input it
interpolates linearly. So the result has no new error if the inputs are linear PENDF tapes.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nout nin1 nin2 …` | Output and input tapes (up to 10) |
| 2 | `mt1 mt2 …` | Reactions to mix (up to 20), in ascending order |
| 3 | `mat1 wt1 mat2 wt2 …` | MAT and weight for each input tape |
| 4 | `temp` | Temperature (K) |
| 5 | `matd za awr` | MAT, ZA and mass ratio of the result |
| 6 | `'text'` | Description |

```{literalinclude} ../../examples/mixr-h2-b10/input
:language: text
:lines: 16-22
```

```python
from rustjoy import Mix, mix

element = mix([(isotope_a, 0.6), (isotope_b, 0.4)], Mix(description="natural element"))
```

## Limits

* MIXR mixes MF3 only. There are no distributions, resonance parameters or photon data on the
  output. You cannot process the result with HEATR or GROUPR matrices.
* All the inputs must be at the same temperature (within 1 K).
* Give the reactions in ascending order: MIXR reads each tape only forward.
* If a reaction is not on a tape, NJOY2016 then loses the first section of MF3 (normally the
  total) of that tape for the next reaction. So put in the list only reactions that all tapes
  have, or make sure that the total is the first one.
* NJOY2016 writes no tape label. The function `rustjoy.mix` corrects this.
