# Recipes: branches and joins

A recipe is a pipeline with branches. With a recipe, the NJOY operations and the
PREPRO operations work together, and a full processing chain is one Python
expression. The data stays in Rust from the first operation to the last, and
the branches run at the same time.

All the operations are in one namespace:

```python
from rustjoy.operations import *
```

This gives the NJOY operations (`Reconstruct`, `Broaden`, ...), the PREPRO operations
(`Linear`, `Recent`, `Sigma1`, `Activate`, `Fixup`, `Dictin`, `Groupie`, ...),
`ALL`, and the recipe operations of this page: `Keep`, `Merger`, `Select`,
`Sixpak`, `Fork` and `Operation`.

## The operators

| Expression | What it does |
| --- | --- |
| `a \| b` | Run `a`, then run `b` on the output of `a` |
| `a & b` | A fork: run `a` and `b` on the same input. The output is the tuple `(a_out, b_out)` |
| `a & b & c` | A fork with three branches: a 3-tuple (not a nested 2-tuple) |
| `data \| recipe` | Run the recipe on `data` |

Python applies `&` before `|`. Thus `a | b & c` is `a | (b & c)`. Put each
branch that has more than one operation in brackets:

```python
fork = (Linear() | Recent()) & (Reconstruct() | Broaden(temperatures=[293.6]))
```

An operation after a fork gets the tuple. Only `Merger`, `Operation(function)`,
`Tap` and `Keep` can take a tuple (`Tap` and `Keep` give it on as it is).
An operation that takes one tape and gets a tuple is an error
when you make the recipe, not when it runs:

```text
PipelineError: operation 3 (Activate): Activate takes one tape, but it gets a
tuple of 2 tapes (from a & b); join them with Merger(...) first
```

## The recipe operations

| Operation | Input | Output |
| --- | --- | --- |
| `Keep()` | any | the input, as it is: a reference to the same data, not a copy |
| `Merger(requests, label=..., tape_number=1, by_za=False)` | a tuple of tapes | one tape (PREPRO MERGER). A `None` item is skipped |
| `Select(requests, ...)` | one tape | the sections in `requests` (a `Merger` of one tape; the PREPRO operation `rustjoy.prustpro.Select`) |
| `Sixpak(ranges=(), tolerance=0.01, ...)` | Pointwise | PREPRO SIXPAK, then LINEAR of its MF=9 data; **None** if there is no MF=6 data |
| `Operation(function, name=None)` | any | the output of `function(input)` |

`requests` are `(mat1, mf1, mt1, mat2, mf2, mt2)` ranges, as in
`rustjoy.prustpro.merger`. The output of a `Merger` is `Pointwise` data if
it has one material, else a `Tape`.

`Sixpak` gives `None` for an evaluation with no MF=6 data. Only a `Merger`
takes `None`, so use `Sixpak` in a fork that goes into a `Merger`:

```python
isomers = (Keep() & Sixpak()) | Merger(requests)   # the tape, and its MF=9 data if there is some
```

`Operation(function)` makes a Python function an operation. The function gets the
data (a tuple after a fork) and gives the data for the next operation. It runs
with the GIL, so it does not run at the same time as other Python code.

## Ranges of materials

`Linear`, `Recent` and `Sigma1` have `ranges` and `by_za`, with the same
meaning as in the functions of `rustjoy.prustpro`. `ranges=ALL` selects all
the materials, the same as no ranges. A `tolerance_table` works with and
without ranges:

```python
Recent(tolerance_table=table)               # all the materials
Recent(tolerance_table=table, ranges=ALL)   # the same
```

`ALL` is `[(1, 9999)]` for `Recent` and `Sigma1` and
`[(1, 1, 1, 9999, 99, 999)]` for `Linear` (MAT 1 to 999999 with
`by_za=True`).

## A full recipe

The NIS processing of one evaluation: PREPRO for the pointwise data and the
activation data, NJOY for the heating data, then the groups. The settings
are those of NIS. `add_mt5` is a place for your own Python operation (NIS adds
the residual production data there). The test
`python/tests/integration/test_recipe_nis.py` runs this example.

<!-- example: full-recipe -->
```python
from rustjoy import Evaluation, hooks
from rustjoy.operations import *

T = 293.6     # the temperature (K)
XS = 1e-10    # the minimum cross section (barns)
TOLERANCES = [(0.0, 1e-4), (1.0, 1e-4), (2.0, 1e-3), (2e8, 1e-3)]
MERGE_PREPRO = [(0, 1, 1, 0, 99, 999), (0, 1, 1, 0, 99, 999)]
MERGE_NJOY = [(1, 1, 1, 9999, 99, 220), (1, 1, 222, 9999, 99, 999)]
MERGE_BOTH = [(0, 1, 1, 0, 99, 999), (0, 3, 203, 0, 3, 447)]
MERGE_SELECT = [(1, 1, 1, 9999, 2, 999), (1, 3, 1, 9999, 3, 2),
                (1, 3, 4, 9999, 3, 999), (1, 4, 1, 9999, 99, 999)]
MERGE_FINAL = [(0, 1, 1, 0, 3, 999), (0, 8, 1, 0, 8, 999),
               (0, 10, 1, 0, 10, 999), (0, 33, 1, 0, 33, 999),
               (0, 40, 1, 0, 40, 999)]


def add_mt5(tape):
    """Your own operation: it gets the tape and gives the changed tape."""
    return tape


pointwise = (Linear(tolerance=1e-4, minimum_cross_section=XS)
             | Recent(tolerance_table=TOLERANCES, minimum_cross_section=XS,
                      ranges=ALL)
             | Sigma1(temperature=T, tolerance_table=TOLERANCES,
                      minimum_cross_section=XS))
activated = ((Keep() & Sixpak(minimum_cross_section=XS))
             | Merger(MERGE_PREPRO)
             | Activate())
heating = (Reconstruct(tolerance=0.001)
           | Broaden(temperatures=[T], tolerance=0.001)
           | Unresolved(temperatures=[T], sigma_zeros=[1e10])
           | Heating(kerma=["elastic", "nonelastic", "inelastic", "fission",
                            "disappearance", "proton", "alpha"],
                     local_photons=True)
           | Heating(kerma=["photon", "kinematic", "damage"],
                     local_photons=True)
           | GasProduction()
           | Select(MERGE_NJOY))
recipe = (((pointwise | activated) & heating)
          | Merger(MERGE_BOTH)
          | Select(MERGE_SELECT)
          | Operation(add_mt5)
          | Select(MERGE_FINAL)
          | Fixup(reconstruct_mode=1)
          | Dictin()
          | Groupie(ranges=[(1, 1, 1, 9999, 99, 999)]))

ni63 = Evaluation.from_file("n-028_Ni_063.endf")
groups = recipe.run(ni63, hooks=[hooks.progress()], threads=4)
groups.to_file("ni63-groups.endf")
```

`data | recipe` is the same as `recipe.run(data)` with the default
settings.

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

With `threads=n` (n of 2 or more), the hooks and the `Operation` functions of a
branch run on a worker thread, not on the thread that calls `run`. Code
that must run on the main thread (for example a matplotlib window) can
fail there. Use `threads=1`, or keep that code out of the hooks.

The peak memory is different. With `threads=1`, only one branch holds its
data at a time. With more threads, all the branches hold their data at the
same time, thus the peak memory is higher. For the NIS recipe on JENDL-3.3
U-238, the peak is 0.49 GB with 2 threads and 0.33 GB with 1 thread. Use
`threads=1` when you process many evaluations in parallel processes, and
memory is the limit.

rustjoy frees the data of an operation when no later operation needs it. A recipe
keeps no operation outputs: only the output of the last operation is given back. A
fork gives each branch a reference to its input, not a copy. Nothing is
kept from one run to the next.

## Hooks, paths and errors

The hooks get an event for each operation, also for the operations in the branches.
`event.path` tells where the operation is in the recipe, for example
`branch 2 / Heating #2`: the second `Heating` operation of the second branch.
When a chain has more than one fork, the path also tells the fork, for
example `fork 2 / branch 1 / Recent`. A fork in a branch adds a part for
each level, for example `branch 2 / branch 1 / Sixpak`. Use these paths
with `recipe.replace(path, new_operation)`; a fork also has `fork.paths` and
`fork.replace(path, new_operation)`.
`event.output` is a read-only view of the output; the data is freed when
the hook no longer holds it.

```python
recipe.paths       # ['branch 1 / Linear', ..., 'branch 2 / Heating #1', 'branch 2 / Heating #2', ...]
print(recipe.describe())
```

`hooks.progress` and `hooks.log` show the paths. `hooks.write_each(folder)`
writes the output of each operation to a file, and then the data can be freed:
it skips the tuples of the forks and the `None` of `Sixpak`.

An error tells the operation and its path. `error.operation` is the path and
`error.position` is the number of the operation (depth first, 1 is the first):

```text
PipelineError: operation 2 (branch 2 / Reconstruct): the evaluation has no cross sections (MF3, MF10, MF13 or MF23)
```

When a module fails in a branch, the other branches stop at once, also in the
middle of a module. A `CancelToken` stops a run in the same way
([errors guide](errors.md)).

The errors of an `Operation(function)` keep their Python type, with the note
`in operation N (path) of the recipe` and the attributes `position` and
`operation`. A plain pipeline does the same (`... of the pipeline`). The
traceback of Python 3.10 does not show notes, but they are in
`error.__notes__`.

## Change a recipe

`recipe.replace(target, new)` gives a copy with one operation changed. The
target is a path or an operation:

```python
hot = recipe.replace("branch 2 / Broaden", Broaden(temperatures=[600.0]))
hot = hot.replace("branch 1 / Sigma1", Sigma1(temperature=600.0))
```

A path is the full path of `recipe.paths`: an operation in a branch is
`branch 1 / Sigma1`, not `Sigma1`.

A target that is not in the recipe, or is there more than one time, is a
`KeyError`.

## The function API

The functions (`rustjoy.prustpro.linear`, `merger`, ...) and the plain
pipelines of rustjoy 0.6.0 are not changed. A pipeline with only 0.6.0 operations
runs as in 0.6.0. (`Select` is new in 0.7.0.)
