"""Steps, pipelines and ``Tap``.

A step is one NJOY module with its settings. ``a | b`` joins two steps
into a ``Pipeline``; ``data | step`` and ``data | pipeline`` run at once.
A type checker (mypy) finds a step that cannot take the data of the step
before it; at run time the same error is a ``PipelineError``.
"""

from __future__ import annotations

import dataclasses
from typing import TYPE_CHECKING, Any, Callable, ClassVar, Generic, Iterator, Optional, Sequence, TypeVar, Union

from . import _core
from .errors import PipelineError

if TYPE_CHECKING:
    from ._core import StepEvent

__all__ = ["Step", "Pipeline", "Tap", "Hook"]

I = TypeVar("I")
O = TypeVar("O")
T = TypeVar("T")

Hook = Callable[["StepEvent"], object]
"""A function that a run calls for each event (see ``StepEvent``)."""

_Spec = tuple[str, dict[str, Any]]


def _plain(v: Any) -> Any:
    """A setting value as plain Python values (dicts, lists, ...)."""
    if dataclasses.is_dataclass(v) and not isinstance(v, type):
        d = {f.name: _plain(getattr(v, f.name)) for f in dataclasses.fields(v) if not f.name.startswith("_")}
        kind = getattr(v, "_type", None)
        if kind is not None:
            d["type"] = kind
        return d
    if isinstance(v, tuple):
        return tuple(_plain(x) for x in v)
    if isinstance(v, list):
        return [_plain(x) for x in v]
    if isinstance(v, dict):
        return [(k, _plain(x)) for k, x in v.items()]
    return v


class Step(Generic[I, O]):
    """One step: an NJOY module with its settings.

    ``step(data)`` or ``data | step`` runs it; ``step | other`` makes a
    ``Pipeline``.
    """

    _input: ClassVar[Optional[str]] = None
    _output: ClassVar[Optional[str]] = None

    def _spec(self) -> _Spec:
        settings = {f.name: _plain(getattr(self, f.name)) for f in dataclasses.fields(self)}  # type: ignore[arg-type]
        return (type(self).__name__, settings)

    def __post_init__(self) -> None:
        _core.check_settings(*self._spec())

    def replace(self: T, **changes: Any) -> T:
        """A copy with other settings."""
        return dataclasses.replace(self, **changes)  # type: ignore[type-var]

    def describe(self) -> str:
        """A short description, for example ``Broaden(293.6 K)``."""
        return _core.check_settings(*self._spec())

    def pipeline(self) -> Pipeline[I, O]:
        """A pipeline of this one step."""
        return Pipeline((self,))

    def __or__(self, other: Union[Step[O, T], Pipeline[O, T]]) -> Pipeline[I, T]:
        return self.pipeline() | other

    def __ror__(self, data: I) -> O:
        return self.run(data)

    def run(self, data: I, *, hooks: Sequence[Hook] = (), threads: Optional[int] = None) -> O:
        """Run the step on ``data``."""
        return self.pipeline().run(data, hooks=hooks, threads=threads)

    __call__ = run

    def check(self, data: I) -> list[tuple[int, str]]:
        """Check the step for ``data`` (no module runs). Returns the
        warnings as (position, text)."""
        return self.pipeline().check(data)


class Pipeline(Generic[I, O]):
    """Steps that run one after the other. A pipeline does not change: ``|``
    gives a new one. It can run many times, also in many threads."""

    def __init__(self, steps: Sequence[Step[Any, Any]] = ()) -> None:
        self._steps: tuple[Step[Any, Any], ...] = ()
        for s in steps:
            self._add(s)

    def _add(self, step: Step[Any, Any]) -> None:
        if not isinstance(step, Step):
            raise TypeError(f"a pipeline takes steps, not {type(step).__name__}")
        have, need = self.output_kind, step._input
        if have is not None and need is not None and have != need:
            position = len(self._steps) + 1
            e = PipelineError(
                f"step {position} ({step.describe()}): {type(step).__name__} needs {need} data, "
                f"but the step before it gives {have} data"
            )
            e.position, e.step = position, step.describe()
            e.detail = str(e).split(": ", 1)[1]
            raise e
        self._steps += (step,)

    @property
    def steps(self) -> tuple[Step[Any, Any], ...]:
        """The steps, in order."""
        return self._steps

    @property
    def input_kind(self) -> Optional[str]:
        """The kind of data that the pipeline takes (None: any)."""
        for s in self._steps:
            if s._input is not None:
                return s._input
            if s._output is not None:
                return None
        return None

    @property
    def output_kind(self) -> Optional[str]:
        """The kind of data that the pipeline gives (None: the input kind)."""
        kind = None
        for s in self._steps:
            if s._output is not None:
                kind = s._output
        return kind

    def __or__(self, other: Union[Step[O, T], Pipeline[O, T]]) -> Pipeline[I, T]:
        p: Pipeline[I, T] = Pipeline(self._steps)
        for s in other._steps if isinstance(other, Pipeline) else (other,):
            p._add(s)
        return p

    def __ror__(self, data: I) -> O:
        return self.run(data)

    def __len__(self) -> int:
        return len(self._steps)

    def __iter__(self) -> Iterator[Step[Any, Any]]:
        return iter(self._steps)

    def __repr__(self) -> str:
        return "Pipeline(" + " | ".join(s.describe() for s in self._steps) + ")"

    def _specs(self) -> list[_Spec]:
        return [s._spec() for s in self._steps]

    def check(self, data: I) -> list[tuple[int, str]]:
        """Check the pipeline for ``data`` (no module runs). Returns the
        warnings as (position, text); raises ``SettingError`` or
        ``PipelineError``."""
        return _core.check_steps(self._specs(), data)

    def run(self, data: I, *, hooks: Sequence[Hook] = (), threads: Optional[int] = None) -> O:
        """Run the pipeline on ``data``. The hooks get an event before and
        after each step, and the warnings of the checks. Only the output
        is kept: the data between the steps is freed."""
        out, _ = _core.run_steps(self._specs(), data, hooks=list(hooks), threads=threads, keep=False)
        return out  # type: ignore[no-any-return]

    __call__ = run

    def run_all(self, data: I, *, hooks: Sequence[Hook] = (), threads: Optional[int] = None) -> list[Any]:
        """Run the pipeline on ``data`` and give the output of each step,
        in order."""
        _, kept = _core.run_steps(self._specs(), data, hooks=list(hooks), threads=threads, keep=True)
        return kept


@dataclasses.dataclass(frozen=True)
class Tap(Step[T, T]):
    """A step that calls ``function(data)`` and gives the same data on (for
    example to print or to save the data between two steps). It takes any
    kind of data. An exception in the function stops the run."""

    function: Callable[[T], object]
    name: Optional[str] = None

    def __post_init__(self) -> None:
        if not callable(self.function):
            raise TypeError("Tap needs a function")

    def _spec(self) -> _Spec:
        name = self.name or getattr(self.function, "__name__", "function")
        return ("Tap", {"function": self.function, "name": name})

    def describe(self) -> str:
        return f"Tap({self._spec()[1]['name']})"
