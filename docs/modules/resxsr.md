# RESXSR: RESXS files

RESXSR writes a compact binary file with the pointwise elastic, fission and capture cross sections
of the resonance range. Codes that calculate the flux on a very fine energy grid (for example, for
a fuel cell) use it. In Python, use the function {func}`rustjoy.resxs`.

## Physics

In the resonance range of a fuel pellet, the flux changes with the energy and the position. A code
can solve this problem on the pointwise grid. For this it needs the three cross sections for each
nuclide and temperature. Their sum is the total: in this range other reactions are usually
negligible.

## Method

1. For one material, RESXSR makes one grid of all reactions and temperatures between `efirst` and
   `elast`.
2. It removes each point where linear interpolation between its neighbours gives all the values to
   the tolerance `eps`.
3. It writes the energies and the values as 4-byte numbers.

So the file has the same energies for all the temperatures of a material. An application can
interpolate in the temperature at each energy.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nout` | Output tape |
| 2 | `nmat maxt nholl efirst elast eps` | Materials, maximum number of temperatures, text cards, energy range, tolerance |
| 3 | `'huse' ivers` | User name, version |
| 4 | text | Description |
| 5 | `'hmat' mat unit` | Name, MAT and PENDF tape. One card for each material |

```{literalinclude} ../../examples/sn119-resxsr/input
:language: text
:lines: 17-22
```

## Limits

* The 4-byte numbers have approximately 7 figures. Two energies that are very near each other can
  become equal.
* NJOY2016 reads the text cards but writes blanks.
* There are no unresolved data, and no scattering other than elastic.
