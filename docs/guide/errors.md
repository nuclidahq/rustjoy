# Errors

All the errors of rustjoy are subclasses of {class}`~rustjoy.FlowError`.

| Error | When | Also a |
| --- | --- | --- |
| {class}`~rustjoy.SettingError` | A bad setting (when you make an operation, or call a function) | `ValueError` |
| {class}`~rustjoy.PipelineError` | An operation in the wrong place | |
| {class}`~rustjoy.FormatError` | An unknown format, or a format that cannot hold the data | `ValueError` |
| {class}`~rustjoy.DataError` | The data is not correct for the operation (for example no form factors) | `ValueError` |
| {class}`~rustjoy.NjoyError` | An NJOY module stopped with an error | |
| {class}`~rustjoy.HookError` | A hook failed (an exception from a Python hook keeps its type and gets `position`, `operation` and a note) | |

A wrong type of setting (for example a string for a number) raises
`TypeError`, and a missing file raises `OSError`.

The errors have:

* `position`: the position of the operation (1 is the first), or None;
* `operation`: the operation, for example `"Heating(total)"`, or None;
* `detail`: the message without the operation.

{class}`~rustjoy.NjoyError` also has `module`, `message`, `exit_code`,
`listing` and `terminal`: the same as NJOY gives.

```python
from rustjoy import PipelineError

try:
    pendf | (Heating() | Heating())
except PipelineError as e:
    print(e.position, e.operation, e.detail)
# 2 Heating(total) Heating was already done on this data (give the partial kermas to add)
```
