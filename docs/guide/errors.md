# Errors

All the errors of rustjoy are subclasses of {class}`~rustjoy.FlowError`.

| Error | When | Also a |
| --- | --- | --- |
| {class}`~rustjoy.SettingError` | A bad setting (when you make a step, or call a function) | `ValueError` |
| {class}`~rustjoy.PipelineError` | A step in the wrong place | |
| {class}`~rustjoy.FormatError` | An unknown format, or a format that cannot hold the data | `ValueError` |
| {class}`~rustjoy.DataError` | The data is not correct for the step (for example no form factors) | `ValueError` |
| {class}`~rustjoy.NjoyError` | An NJOY module stopped with an error | |
| {class}`~rustjoy.HookError` | A hook failed (an exception from a Python hook comes back as it was) | |

A wrong type of setting (for example a string for a number) raises
`TypeError`, and a missing file raises `OSError`.

The errors have:

* `position`: the position of the step (1 is the first), or None;
* `step`: the step, for example `"Heating(total)"`, or None;
* `detail`: the message without the step.

{class}`~rustjoy.NjoyError` also has `module`, `message`, `exit_code`,
`listing` and `terminal`: the same as NJOY gives.

```python
from rustjoy import PipelineError

try:
    pendf | (Heating() | Heating())
except PipelineError as e:
    print(e.position, e.step, e.detail)
# 2 Heating(total) Heating was already done on this data (give the partial kermas to add)
```
