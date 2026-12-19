# Recipes: branches and joins

A recipe is a pipeline with branches. With a recipe, the NJOY steps and the
PREPRO steps work together, and a full processing chain is one Python
expression. The data stays in Rust from the first step to the last, and
the branches run at the same time.

All the steps are in one namespace:

```python
from rustjoy.steps import *
```

This gives the NJOY steps (`Reconstruct`, `Broaden`, ...), the PREPRO steps
(`Linear`, `Recent`, `Sigma1`, `Activate`, `Fixup`, `Dictin`, `Groupie`, ...),
`ALL`, and the recipe steps of this page: `Keep`, `Merger`, `Select`,
`Sixpak`, `Fork` and `Step`.

## The operators

| Expression | What it does |
| --- | --- |
| `a \| b` | Run `a`, then run `b` on the output of `a` |
| `a & b` | A fork: run `a` and `b` on the same input. The output is the tuple `(a_out, b_out)` |
| `a & b & c` | A fork with three branches: a 3-tuple (not a nested 2-tuple) |
| `data \| recipe` | Run the recipe on `data` |

Python applies `&` before `|`. Thus `a | b & c` is `a | (b & c)`. Put each
branch that has more than one step in brackets:

```python
fork = (Linear() | Recent()) & (Reconstruct() | Broaden(temperatures=[293.6]))
```

A step after a fork gets the tuple. Only a `Merger` or a `Step(function)`
can take a tuple. A step that takes one tape and gets a tuple is an error
when you make the recipe, not when it runs:

```text
PipelineError: Activate takes one tape, but it gets a tuple of 2 tapes
(from a & b); join them with Merger(...) first
```

## The recipe steps

| Step | Input | Output |
| --- | --- | --- |
| `Keep()` | any | the input, as it is: a reference to the same data, not a copy |
| `Merger(requests, label=..., tape_number=1, by_za=False)` | a tuple of tapes | one tape (PREPRO MERGER). A `None` item is skipped |
| `Select(requests, ...)` | one tape | the sections in `requests` (a `Merger` of one tape; the PREPRO step `rustjoy.prustpro.Select`) |
| `Sixpak(ranges=(), tolerance=0.01, ...)` | Pointwise | PREPRO SIXPAK, then LINEAR of its MF=9 data; **None** if there is no MF=6 data |
| `Step(function, name=None)` | any | the output of `function(input)` |

`requests` are `(mat1, mf1, mt1, mat2, mf2, mt2)` ranges, as in
`rustjoy.prustpro.merger`. The output of a `Merger` is `Pointwise` data if
it has one material, else a `Tape`.

`Sixpak` gives `None` for an evaluation with no MF=6 data. Only a `Merger`
takes `None`, so use `Sixpak` in a fork that goes into a `Merger`:

```python
isomers = (Keep() & Sixpak()) | Merger(requests)   # the tape, and its MF=9 data if there is some
```

`Step(function)` makes a Python function a step. The function gets the
data (a tuple after a fork) and gives the data for the next step. It runs
with the GIL, so it does not run at the same time as other Python code.

## Ranges of materials

`Linear`, `Recent` and `Sigma1` have `ranges` and `by_za`, with the same
meaning as in the functions of `rustjoy.prustpro`. `ranges=ALL` selects all
the materials:

```python
Recent(tolerance_table=table, ranges=ALL)   # PREPRO RECENT uses tolerance_table only with ranges
```

`ALL` is `[(1, 9999)]` for `Recent` and `Sigma1` and
`[(1, 1, 1, 9999, 99, 999)]` for `Linear` (MAT 1 to 999999 with
`by_za=True`).

## A full recipe

The NIS processing of one evaluation: PREPRO for the pointwise data and the
activation data, NJOY for the heating data, then the groups.

```python
from rustjoy import Evaluation
from rustjoy.steps import *

pointwise = (Linear(tolerance=1e-4, minimum_cross_section=1e-10)
             | Recent(tolerance_table=TOLERANCES, minimum_cross_section=1e-10, ranges=ALL)
             | Sigma1(temperature=293.6, tolerance_table=TOLERANCES, minimum_cross_section=1e-10))
activated = (Keep() & Sixpak(minimum_cross_section=1e-10)) | Merger(MERGE_PREPRO) | Activate()
heating = (Reconstruct(tolerance=0.001)
           | Broaden(temperatures=[293.6], tolerance=0.001)
           | Unresolved(temperatures=[293.6], sigma_zeros=[1e10])
           | Heating(kerma=["elastic", "nonelastic", "inelastic", "fission", "disappearance", "proton", "alpha"],
                     local_photons=True)
           | Heating(kerma=["photon", "kinematic", "damage"], local_photons=True)
           | GasProduction()
           | Select(MERGE_NJOY))
recipe = (((pointwise | activated) & heating)
          | Merger(MERGE_BOTH)
          | Select(MERGE_SELECT)
          | Step(add_mt5)
          | Select(MERGE_FINAL)
          | Fixup(reconstruct_mode=1)
          | Dictin()
          | Groupie(group_bounds=bounds, ranges=[(1, 1, 1, 9999, 99, 999)]))

product = Evaluation.from_file("n-028_Ni_063.endf") | recipe
product = recipe.run(evaluation, hooks=[hooks.progress()], threads=4)
```

The recipe is a value: make it once and run it on each evaluation, from
more than one thread or process at the same time.

## Threads and memory

`recipe.run(data, threads=n)`:

* `threads=1` runs the branches one after the other, on the thread that
  calls `run`.
* `threads=n` (n of 2 or more) runs the branches of a fork at the same time,
  with the GIL released. Each branch gets `n / branches` threads (at least
  one) for its modules. The default is the number of CPUs.

The output is the same for each number of threads.

The peak memory is different. With `threads=1`, only one branch holds its
data at a time. With more threads, all the branches hold their data at the
same time, thus the peak memory is higher. For the NIS recipe on JENDL-3.3
U-238, the peak is 0.49 GB with 2 threads and 0.33 GB with 1 thread. Use
`threads=1` when you process many evaluations in parallel processes, and
memory is the limit.

rustjoy frees the data of a step when no later step needs it. A recipe
keeps no step outputs: only the output of the last step is given back. A
fork gives each branch a reference to its input, not a copy. Nothing is
kept from one run to the next.

## Hooks, paths and errors

The hooks get an event for each step, also for the steps in the branches.
`event.path` tells where the step is in the recipe, for example
`branch 2 / Heating #2`: the second `Heating` step of the second branch.
When a chain has more than one fork, the path also tells the fork, for
example `fork 2 / branch 1 / Recent`.
`event.output` is a read-only view of the output; the data is freed when
the hook no longer holds it.

```python
recipe.paths       # ['branch 1 / Linear', ..., 'branch 2 / Heating #1', 'branch 2 / Heating #2', ...]
print(recipe.describe())
```

`hooks.progress` and `hooks.log` show the paths. `hooks.write_each(folder)`
writes the output of each step to a file, and then the data can be freed:
it skips the tuples of the forks and the `None` of `Sixpak`.

An error tells the step and its path. `error.step` is the path and
`error.position` is the number of the step (depth first, 1 is the first):

```text
PipelineError: step 2 (branch 2 / Reconstruct): the evaluation has no cross sections (MF3, MF10, MF13 or MF23)
```

When a module fails in a branch, the other branches stop at their next
step.

The errors of a `Step(function)` keep their Python type, with the note
`in step N (path) of the recipe`.

## Change a recipe

`recipe.replace(target, new)` gives a copy with one step changed. The
target is a path or a step:

```python
hot = recipe.replace("branch 2 / Broaden", Broaden(temperatures=[600.0]))
hot = hot.replace("branch 1 / Sigma1", Sigma1(temperature=600.0))
```

A path is the full path of `recipe.paths`: a step in a branch is
`branch 1 / Sigma1`, not `Sigma1`.

A target that is not in the recipe, or is there more than one time, is a
`KeyError`.

## The function API

The functions (`rustjoy.prustpro.linear`, `merger`, ...) and the plain
pipelines of rustjoy 0.6.0 are not changed. A pipeline with no recipe step
runs as in 0.6.0.
