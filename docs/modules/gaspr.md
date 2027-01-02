# GASPR: gas production

Neutron reactions make hydrogen and helium in materials. These gases make bubbles and
make steel brittle. GASPR adds all the reactions that produce each gas. The operation is
{class}`~rustjoy.operations.GasProduction`; it has no settings.

## Physics

The production cross section of a gas $g$ is a sum with the yields $y$:

$$
\sigma_g(E) = \sum_j y_{g,j}\,\sigma_j(E)
$$

| MT | Gas | Examples of reactions |
| --- | --- | --- |
| 203 | H-1 | (n,p), (n,np), (n,2p) counts two times |
| 204 | H-2 | (n,d), (n,nd) |
| 205 | H-3 | (n,t), (n,nt) |
| 206 | He-3 | (n,³He), (n,n³He) |
| 207 | He-4 | (n,α), (n,nα), (n,3α) counts three times |

The yield has three parts:

1. **The reaction.** MT107 makes one alpha, MT108 makes two, and so on.
2. **The residual nucleus**, if it is light. The nucleus that stays after B-10(n,α) is
   Li-7, which is not a gas. But after H-2(n,2n) the residual nucleus is H-1, so GASPR
   counts it.
3. **Break-up.** The flag LR of an inelastic level says that the level breaks up, for
   example C-12(n,n')3α.

For the sum reaction MT5, and for other reactions with File 6, the yield comes from
File 6. It can change with the energy.

## Method

GASPR makes one energy grid for all the reactions that contribute and adds them. It does
this for each temperature of the PENDF tape. It does not use the partial levels MT600 to
MT849, because MT103 to MT107 already have their sum.

## Input

| Card | Values | Meaning |
| --- | --- | --- |
| 1 | `nendf npend noutp` | ENDF tape, input PENDF, output PENDF |

```{literalinclude} ../../examples/b10-gaspr/input
:language: text
:lines: 15-16
```

```python
from rustjoy.operations import GasProduction

pendf = pendf | GasProduction()
```

## Output

MF3/MT203 to MT207. If the input tape has these sections, GASPR replaces them.

## Limits

* Gas from the decay of the products is not included (for example, tritium that becomes
  He-3). An inventory code must calculate it.
* Two-step production, such as Ni-58(n,γ)Ni-59(n,α), needs the data of the two nuclides
  and an inventory code.
