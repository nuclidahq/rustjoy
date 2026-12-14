# Hooks and taps

## Hooks

A hook is a function that gets a {class}`~rustjoy.StepEvent`. A run calls
each hook:

* before each step (`phase == "start"`),
* after each step (`phase == "end"`, with `output`, `seconds` and `log`),
* for each warning of the checks (`phase == "warning"`, with `warning`).

```python
def show(e):
    if e.phase == "end":
        print(f"{e.position}/{e.total} {e.step}: {e.output} in {e.seconds:.2f} s")

gendf = steps.run(h2, hooks=[show])
```

The hooks run in the thread that called `run`. A hook gets the data, not
a copy, so a hook is fast.

If a hook raises an exception, the run stops and the exception comes back
from `run` as it was.

## Hooks that are ready to use

| Hook | What it does |
| --- | --- |
| {func}`hooks.progress(stream=sys.stdout) <rustjoy.hooks.progress>` | One line for each step, with the time, and the warnings |
| {func}`hooks.log(stream=sys.stdout) <rustjoy.hooks.log>` | The NJOY listing of each step, with a title line |
| {func}`hooks.write_each(folder, format=None) <rustjoy.hooks.write_each>` | Writes the output of each step to `folder` (`01-reconstruct.endf`, ...) |

```python
from rustjoy import hooks

files = hooks.write_each("out")
steps.run(h2, hooks=[hooks.progress(), files])
files.written        # the paths, in order
```

`write_each` writes files only because you ask for them: a run without it
writes no file.

## Taps

A {class}`~rustjoy.Tap` is a step that calls a function with the data and
gives the same data to the next step. It does not copy or change the data.

```python
from rustjoy import Tap

steps = Reconstruct() | Tap(function=print) | Broaden(temperatures=[296.0])
h2 | steps
# <Pointwise H2 at 0 K>
```

A tap can stop the run: an exception in the function stops the run, and
comes back from `run`.

```python
def no_negative(p):
    if min(p.temperatures) < 0:
        raise ValueError("negative temperature")

steps = Reconstruct() | Broaden(temperatures=[296.0]) | Tap(function=no_negative, name="check")
```

For mypy, give the data type of the tap: `Tap[Pointwise](function=print)`.
