# Hooks and taps

## Hooks

A hook is a function that gets a {class}`~rustjoy.OperationEvent`. A run calls
each hook:

* before each operation (`phase == "start"`),
* after each operation (`phase == "end"`, with `output`, `seconds` and `log`),
* for each warning of the checks (`phase == "warning"`, with `warning`).

```python
def show(e):
    if e.phase == "end":
        print(f"{e.position}/{e.total} {e.operation}: {e.output} in {e.seconds:.2f} s")

gendf = pipeline.run(h2, hooks=[show])
```

The hooks run in the thread that called `run`. A hook gets the data, not
a copy, so a hook is fast.

If a hook raises an exception, the run stops and the exception comes back
from `run` with its own type. It gets a note and the attributes `position` and
`operation`, which tell where the run stopped ([errors guide](errors.md)).

## Hooks that are ready to use

| Hook | What it does |
| --- | --- |
| {func}`hooks.progress(stream=sys.stdout) <rustjoy.hooks.progress>` | One line for each operation, with the time, and the warnings |
| {func}`hooks.log(stream=sys.stdout) <rustjoy.hooks.log>` | The NJOY listing of each operation, with a title line |
| {func}`hooks.write_each(folder, format=None) <rustjoy.hooks.write_each>` | Writes the output of each operation to `folder` (`01-reconstruct.endf`, ...) |

```python
from rustjoy import hooks

files = hooks.write_each("out")
pipeline.run(h2, hooks=[hooks.progress(), files])
files.written        # the paths, in order
```

`write_each` writes files only because you ask for them: a run without it
writes no file.

## Taps

A {class}`~rustjoy.operations.Tap` is an operation that calls a function with the data and
gives the same data to the next operation. It does not copy or change the data.

```python
from rustjoy.operations import Tap

pipeline = Reconstruct() | Tap(function=print) | Broaden(temperatures=[296.0])
h2 | pipeline
# <Pointwise H2 at 0 K>
```

A tap can stop the run: an exception in the function stops the run, and
comes back from `run`.

```python
def no_negative(p):
    if min(p.temperatures) < 0:
        raise ValueError("negative temperature")

pipeline = Reconstruct() | Broaden(temperatures=[296.0]) | Tap(function=no_negative, name="check")
```

For mypy, give the data type of the tap: `Tap[Pointwise](function=print)`.
