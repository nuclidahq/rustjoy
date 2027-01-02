# Errors

All the errors of rustjoy are subclasses of {class}`~rustjoy.errors.FlowError`.

| Error | When | Also a |
| --- | --- | --- |
| {class}`~rustjoy.errors.SettingError` | A bad setting (when you make an operation, or call a function) | `ValueError` |
| {class}`~rustjoy.errors.PipelineError` | An operation in the wrong place | |
| {class}`~rustjoy.errors.FormatError` | An unknown format, or a format that cannot hold the data | `ValueError` |
| {class}`~rustjoy.errors.DataError` | The data is not correct for the operation (for example no form factors) | `ValueError` |
| {class}`~rustjoy.errors.NjoyError` | An NJOY module stopped with an error | |
| {class}`~rustjoy.errors.Cancelled` | The run was stopped with its `CancelToken` | |
| {class}`~rustjoy.errors.HookError` | A hook failed (an exception from a Python hook keeps its type and gets `position`, `operation` and a note) | |

A wrong type of setting (for example a string for a number) raises
`TypeError`, and a missing file raises `OSError`.

The errors have:

* `position`: the position of the operation (1 is the first), or None;
* `operation`: the operation, for example `"Heating(total)"`, or None;
* `detail`: the message without the operation.

An exception of your own Python code (a hook, a `Tap` or an `Operation(function)`)
keeps its type and its message. It gets `position` and `operation`, and a note such
as `in operation 2 (Tap(check)) of the pipeline`. An attribute that the exception
already has does not change.

{class}`~rustjoy.errors.NjoyError` also has `module`, `message`, `exit_code`,
`listing` and `terminal`: the same as NJOY gives.

```python
from rustjoy import PipelineError

try:
    pendf | (Heating() | Heating())
except PipelineError as e:
    print(e.position, e.operation, e.detail)
# 2 Heating(total) Heating was already done on this data (give the partial kermas to add)
```

## Stop a run

A {class}`~rustjoy.CancelToken` stops a run from another thread, also in the
middle of a long module:

```python
from rustjoy import CancelToken, Cancelled

token = CancelToken()
try:
    pendf = pipeline.run(u235, cancel=token)   # another thread calls token.cancel()
except Cancelled:
    ...
```

More than one run can use the same token. In a recipe, you do not need a token
for a branch that fails: the other branches stop at once.
