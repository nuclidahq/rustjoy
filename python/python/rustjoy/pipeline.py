"""Operations, pipelines (recipes), branches and ``Tap``.

An operation is one NJOY or PREPRO module with its settings. ``a | b`` joins two
operations into a ``Pipeline``; ``data | operation`` and ``data | pipeline`` run at
once. A type checker (mypy) finds an operation that cannot take the data of the
operation before it; at run time the same error is a ``PipelineError``.

``a & b`` makes branches (a ``Fork``): each branch gets the same input,
and the output is a tuple. ``Merger`` joins a tuple into one tape,
``Select`` (of ``rustjoy.prustpro``) chooses sections of one tape, ``Keep`` gives its input on,
``Sixpak`` gives the linear MF=9 data of the MF=6 data (or None), and
``Operation(function)`` makes a Python function an operation. A pipeline with these
operations is a *recipe*: it runs in Rust, with the branches in parallel
threads (see ``Pipeline.run``).
"""

from __future__ import annotations

import dataclasses
from typing import TYPE_CHECKING, Any, Callable, ClassVar, Generic, Iterator, Optional, Sequence, TypeVar, Union

from . import _core, _deprecated
from ._core import Pointwise
from .errors import PipelineError

if TYPE_CHECKING:
    from ._core import CancelToken, OperationEvent

__all__ = ["Operation", "Pipeline", "Tap", "Hook", "Fork", "Keep", "Merger", "Sixpak", "FuncOperation"]

I = TypeVar("I")
O = TypeVar("O")
T = TypeVar("T")

Hook = Callable[["OperationEvent"], object]
"""A function that a run calls for each event (see ``OperationEvent``)."""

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


class Operation(Generic[I, O]):
    """One operation: an NJOY module with its settings.

    ``operation(data)`` or ``data | operation`` runs it; ``operation | other`` makes a
    ``Pipeline``.
    """

    _input: ClassVar[Optional[str]] = None
    _output: ClassVar[Optional[str]] = None
    _graph: ClassVar[bool] = False
    """True for the recipe operations (Fork, Keep, Merger, Sixpak,
    Operation(function)): a pipeline with one of them runs as a recipe."""

    if TYPE_CHECKING:

        def __init__(self: Operation[Any, Any], function: Callable[[Any], Any] = ..., *, name: Optional[str] = None) -> None: ...

    else:

        def __new__(cls, *args: Any, **kwargs: Any) -> Any:
            # ``Operation(function, name=...)`` makes a Python function an operation.
            if cls is Operation:
                if not args and "function" not in kwargs:
                    raise TypeError("Operation needs a function: Operation(function, name=...)")
                return FuncOperation(*args, **kwargs)
            return super().__new__(cls)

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
        """A pipeline of this one operation."""
        return Pipeline((self,))

    def __or__(self, other: Union[Operation[O, T], Pipeline[O, T]]) -> Pipeline[I, T]:
        return self.pipeline() | other

    def __and__(self, other: Union[Operation[Any, Any], Pipeline[Any, Any]]) -> Fork:
        if not isinstance(other, (Operation, Pipeline)):
            return NotImplemented
        return Fork(self, other)

    def __ror__(self, data: I) -> O:
        return self.run(data)

    def run(
        self,
        data: I,
        *,
        hooks: Sequence[Hook] = (),
        threads: Optional[int] = None,
        cancel: Optional[CancelToken] = None,
    ) -> O:
        """Run the operation on ``data``."""
        return self.pipeline().run(data, hooks=hooks, threads=threads, cancel=cancel)

    __call__ = run

    def check(self, data: I) -> list[tuple[int, str]]:
        """Check the operation for ``data`` (no module runs). Returns the
        warnings as (position, text)."""
        return self.pipeline().check(data)


class Pipeline(Generic[I, O]):
    """Operations that run one after the other. A pipeline does not change: ``|``
    gives a new one. It can run many times, also in many threads."""

    def __init__(
        self,
        operations: Sequence[Operation[Any, Any]] = (),
        *,
        steps: Optional[Sequence[Operation[Any, Any]]] = None,
    ) -> None:
        # ``steps`` is the old name of ``operations`` (rustjoy 0.6.0).
        if steps is not None:
            _deprecated.warn("Pipeline(steps=...)", "Pipeline(operations=...)")
            if operations:
                raise TypeError("give operations or steps (the old name), not both")
            operations = steps
        self._operations: tuple[Operation[Any, Any], ...] = ()
        for s in operations:
            self._add(s)

    def _add(self, operation: Operation[Any, Any]) -> None:
        if not isinstance(operation, Operation):
            raise TypeError(f"a pipeline takes operations, not {type(operation).__name__}")
        if operation._graph or self._is_recipe():
            # The checks of Rust: the shapes (one tape, a tuple, None) and
            # the kinds of data, with the path of the operation in the error.
            _core.recipe_check(("Chain", [s._spec() for s in self._operations + (operation,)]))
            self._operations += (operation,)
            return
        have, need = self.output_kind, operation._input
        if have is not None and need is not None and have != need:
            position = len(self._operations) + 1
            e = PipelineError(
                f"operation {position} ({operation.describe()}): {type(operation).__name__} needs {need} data, "
                f"but the operation before it gives {have} data"
            )
            e.position, e.operation = position, operation.describe()
            e.detail = str(e).split(": ", 1)[1]
            raise e
        self._operations += (operation,)

    @property
    def operations(self) -> tuple[Operation[Any, Any], ...]:
        """The operations, in order."""
        return self._operations

    @property
    def steps(self) -> tuple[Operation[Any, Any], ...]:
        """Deprecated: the old name of ``operations`` (rustjoy 0.6.0)."""
        _deprecated.warn("Pipeline.steps", "Pipeline.operations")
        return self._operations

    def _is_recipe(self) -> bool:
        return any(s._graph for s in self._operations)

    def _tree(self) -> _Spec:
        return ("Chain", [s._spec() for s in self._operations])  # type: ignore[return-value]

    @property
    def input_kind(self) -> Optional[str]:
        """The kind of data that the pipeline takes (None: any)."""
        for s in self._leaves():
            if s._input is not None:
                return s._input
            if not isinstance(s, (Tap, Keep)):
                # A Python function, a Merger, ...: any input.
                return None
        return None

    @property
    def output_kind(self) -> Optional[str]:
        """The kind of data that the pipeline gives (None: the input kind).
        A recipe can also give ``"tuple[n]"`` (a fork at the end), ``"tape"``
        or ``"any"`` (a Python function at the end)."""
        if self._is_recipe():
            kind: Optional[str] = _core.recipe_check(self._tree())[0]
            return kind
        kind = None
        for s in self._operations:
            if s._output is not None:
                kind = s._output
        return kind

    def __or__(self, other: Union[Operation[O, T], Pipeline[O, T]]) -> Pipeline[I, T]:
        if not isinstance(other, (Operation, Pipeline)):
            return NotImplemented
        # ``self`` is already checked: copy its operations, do not check them again.
        p: Pipeline[I, T] = Pipeline()
        p._operations = self._operations
        others = other._operations if isinstance(other, Pipeline) else (other,)
        if p._is_recipe() or any(s._graph for s in others):
            # Check the whole recipe once (not one operation at a time).
            p._operations += others
            _core.recipe_check(p._tree())
            return p
        for s in others:
            p._add(s)
        return p

    def __and__(self, other: Union[Operation[Any, Any], Pipeline[Any, Any]]) -> Fork:
        if not isinstance(other, (Operation, Pipeline)):
            return NotImplemented
        return Fork(self, other)

    def __ror__(self, data: I) -> O:
        return self.run(data)

    def __len__(self) -> int:
        return len(self._operations)

    def __iter__(self) -> Iterator[Operation[Any, Any]]:
        return iter(self._operations)

    def __repr__(self) -> str:
        return "Pipeline(" + " | ".join(s.describe() for s in self._operations) + ")"

    def describe(self) -> str:
        """A readable description: one operation a line, with the branches of
        a fork indented."""
        text: str = _core.recipe_describe(self._tree())
        return text

    @property
    def paths(self) -> list[str]:
        """The path of each operation, in order, for example
        ``"branch 2 / Heating #2"``. The errors and the hooks use them."""
        paths: list[str] = _core.recipe_paths(self._tree())
        return paths

    def replace(self, target: Union[str, Operation[Any, Any]], new: Union[Operation[Any, Any], Pipeline[Any, Any]]) -> Pipeline[I, O]:
        """A copy with one operation changed. ``target`` is the path of the operation
        (see ``paths``, for example ``"branch 2 / Heating #2"``) or an operation
        that is in the pipeline once. ``new`` is an operation or a pipeline (its
        operations take the place of the one operation)."""
        paths = self.paths
        if isinstance(target, str):
            if target not in paths:
                raise KeyError(f"no operation {target!r} in the recipe; the operations are: {', '.join(paths)}")
            index = paths.index(target)
        else:
            found = [i for i, s in enumerate(self._leaves()) if s == target]
            if len(found) != 1:
                raise KeyError(
                    f"{target.describe()} is in the recipe {len(found)} times; give its path, one of: {', '.join(paths)}"
                )
            index = found[0]
        counter = [0]

        def walk(p: Pipeline[Any, Any]) -> Pipeline[Any, Any]:
            out: list[Operation[Any, Any]] = []
            for s in p._operations:
                if isinstance(s, Fork):
                    out.append(Fork(*(walk(b) for b in s.branches)))
                    continue
                if counter[0] == index:
                    out.extend(new._operations if isinstance(new, Pipeline) else (new,))
                else:
                    out.append(s)
                counter[0] += 1
            return Pipeline(out)

        return walk(self)

    def _leaves(self) -> list[Operation[Any, Any]]:
        """The operations that are not forks, in the order of ``paths``."""
        out: list[Operation[Any, Any]] = []
        for s in self._operations:
            if isinstance(s, Fork):
                for b in s.branches:
                    out.extend(b._leaves())
            else:
                out.append(s)
        return out

    def _specs(self) -> list[_Spec]:
        return [s._spec() for s in self._operations]

    def check(self, data: I) -> list[tuple[int, str]]:
        """Check the pipeline for ``data`` (no module runs). Returns the
        warnings as (position, text); raises ``SettingError`` or
        ``PipelineError``. In a recipe, the text starts with the path of
        the operation."""
        if self._is_recipe():
            _, warnings = _core.recipe_check(self._tree(), data)
            return [(pos, f"{path}: {text}") for pos, path, text in warnings]
        return _core.check_operations(self._specs(), data)

    def run(
        self,
        data: I,
        *,
        hooks: Sequence[Hook] = (),
        threads: Optional[int] = None,
        cancel: Optional[CancelToken] = None,
    ) -> O:
        """Run the pipeline on ``data``. The hooks get an event before and
        after each operation, and the warnings of the checks. Only the output
        is kept: the data between the operations is freed.

        ``threads`` is the number of threads (default: as many as CPUs).
        In a recipe, the branches of a fork run at the same time when
        ``threads`` is 2 or more, and each branch gets an equal part of the
        threads. With ``threads=1`` the branches run one after the other:
        the run takes longer, but the peak memory is lower (only the data
        of one branch at a time).

        When a branch fails, the other branches stop at once, also in the
        middle of a module. ``cancel`` is a ``CancelToken`` that stops the run
        in the same way: the run then raises ``Cancelled``."""
        if self._is_recipe():
            return _core.run_recipe(self._tree(), data, hooks=list(hooks), threads=threads, cancel=cancel)  # type: ignore[no-any-return]
        out, _ = _core.run_operations(self._specs(), data, hooks=list(hooks), threads=threads, keep=False, cancel=cancel)
        return out  # type: ignore[no-any-return]

    __call__ = run

    def run_all(
        self,
        data: I,
        *,
        hooks: Sequence[Hook] = (),
        threads: Optional[int] = None,
        cancel: Optional[CancelToken] = None,
    ) -> list[Any]:
        """Run the pipeline on ``data`` and give the output of each operation,
        in order. Not for a recipe (use a hook, for example
        ``hooks.write_each``)."""
        if self._is_recipe():
            raise TypeError("run_all is not for a recipe with branches; use a hook to see the output of each operation")
        _, kept = _core.run_operations(self._specs(), data, hooks=list(hooks), threads=threads, keep=True, cancel=cancel)
        return kept


@dataclasses.dataclass(frozen=True)
class Tap(Operation[T, T]):
    """An operation that calls ``function(data)`` and gives the same data on (for
    example to print or to save the data between two operations). It takes any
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


# ---------------------------------------------------------------------------
# Recipe operations


def _pipeline(x: Union[Operation[Any, Any], Pipeline[Any, Any]]) -> Pipeline[Any, Any]:
    if isinstance(x, Pipeline):
        return x
    if isinstance(x, Operation):
        return Pipeline((x,))
    raise TypeError(f"a branch is an operation or a pipeline, not {type(x).__name__}")


class Fork(Operation[Any, Any]):
    """Branches: ``a & b & c``. Each branch gets the same input (a
    reference, not a copy); the output is the tuple of the branch outputs.

    ``a & b & c`` gives a tuple of 3. For a tuple in a tuple, put the
    inner fork on the right or in brackets of its own pipeline:
    ``a & (b & c)`` gives ``(a, (b, c))``.

    Note that ``&`` binds closer than ``|`` in Python: write
    ``(a & b) | Merger(...)``, and ``(x | y) & z`` for a chain in a
    branch.
    """

    _graph: ClassVar[bool] = True

    def __init__(self, *branches: Union[Operation[Any, Any], Pipeline[Any, Any]]) -> None:
        if len(branches) < 2:
            raise TypeError("a fork needs 2 or more branches")
        self.branches: tuple[Pipeline[Any, Any], ...] = tuple(_pipeline(b) for b in branches)
        _core.recipe_check(self._spec())

    def __and__(self, other: Union[Operation[Any, Any], Pipeline[Any, Any]]) -> Fork:
        if not isinstance(other, (Operation, Pipeline)):
            return NotImplemented
        return Fork(*self.branches, other)

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Fork) and [b._operations for b in self.branches] == [b._operations for b in other.branches]

    def __hash__(self) -> int:
        return hash(tuple(b._operations for b in self.branches))

    def _spec(self) -> _Spec:
        return ("Fork", [b._tree() for b in self.branches])  # type: ignore[return-value]

    def describe(self) -> str:
        parts = []
        for b in self.branches:
            text = " | ".join(s.describe() for s in b._operations)
            parts.append(f"({text})" if len(b._operations) > 1 else text)
        return "(" + " & ".join(parts) + ")"

    def __repr__(self) -> str:
        return f"Fork{self.describe()}"

    @property
    def paths(self) -> list[str]:
        """The path of each operation in the branches, as ``Pipeline.paths``
        gives it, for example ``"branch 2 / Heating"``."""
        return self.pipeline().paths

    def replace(
        self,
        target: Union[str, Operation[Any, Any], None] = None,
        new: Union[Operation[Any, Any], Pipeline[Any, Any], None] = None,
        **changes: Any,
    ) -> Any:
        """A copy with one operation of a branch changed, as
        ``Pipeline.replace(target, new)``. A fork has no settings of its
        own."""
        if changes or target is None or new is None:
            raise TypeError("a fork has no settings; use fork.replace(target, new), with a path from fork.paths")
        (fork,) = self.pipeline().replace(target, new)._operations
        return fork


@dataclasses.dataclass(frozen=True)
class Keep(Operation[Any, Any]):
    """Gives its input on as it is: a reference to the same data, not a
    copy. Use it to keep the input of a fork: ``(Keep() & Sixpak())``."""

    _graph: ClassVar[bool] = True

    def __post_init__(self) -> None:
        pass

    def _spec(self) -> _Spec:
        return ("Keep", {})

    def describe(self) -> str:
        return "Keep"


Request = tuple[int, int, int, int, int, int]


@dataclasses.dataclass(frozen=True)
class Merger(Operation[Any, Pointwise]):
    """Merge a tuple of tapes into one (PREPRO MERGER), as
    ``rustjoy.prustpro.merger``. It takes the tuple that a fork gives; a
    None item (for example of ``Sixpak``) is skipped. ``requests`` are
    ``(mat1, mf1, mt1, mat2, mf2, mt2)`` ranges to keep (empty: all). The
    output is ``Pointwise`` data if it has one material, else a ``Tape``.

    For type checkers the output is ``Pointwise`` (the usual case), so that
    ``Merger(...) | Activate()`` checks. With more than one material, the
    output is a ``Tape`` at run time: check ``isinstance(out, Tape)`` before
    you use methods of ``Pointwise``."""

    requests: Sequence[Request] = ()
    label: str = "MERGED ENDF TAPE"
    tape_number: int = 1
    by_za: bool = False

    _graph: ClassVar[bool] = True

    def __post_init__(self) -> None:
        _core.recipe_check(self._spec())

    def _spec(self) -> _Spec:
        settings = {f.name: _plain(getattr(self, f.name)) for f in dataclasses.fields(self)}
        settings["requests"] = [tuple(r) for r in self.requests]
        return (type(self).__name__, settings)

    def describe(self) -> str:
        n = len(self.requests)
        return f"{type(self).__name__}({'all' if n == 0 else '1 range' if n == 1 else f'{n} ranges'})"

@dataclasses.dataclass(frozen=True, kw_only=True)
class Sixpak(Operation[Any, Any]):
    """PREPRO SIXPAK, then LINEAR of the MF=9 data that it makes (as
    ``rustjoy.prustpro.linearize_mf9``, default tolerance 0.01).

    It gives None when SIXPAK makes no MF=9 data (no MF=6 data). Only a
    ``Merger`` takes None (it skips it): use Sixpak in a branch of a fork
    that goes into a Merger, for example ``(Keep() & Sixpak()) | Merger(...)``.
    """

    ranges: Sequence[tuple[int, int, int, int]] = ()
    tolerance: float = 1.0e-2
    minimum_cross_section: float = 1.0e-30
    keep_evaluated: bool = True
    add_comments: bool = True

    _graph: ClassVar[bool] = True

    def __post_init__(self) -> None:
        _core.recipe_check(self._spec())

    def describe(self) -> str:
        return f"Sixpak(MF9 tolerance {self.tolerance})"


@dataclasses.dataclass(frozen=True)
class FuncOperation(Operation[Any, Any]):
    """A Python function as an operation: ``Operation(function, name=...)``. The
    function gets the input (a data object, a ``Tape``, None, or a tuple)
    and returns the output. The data is converted to Python objects only
    for this operation: a reference, not a copy."""

    function: Callable[[Any], Any]
    name: Optional[str] = None

    _graph: ClassVar[bool] = True

    def __post_init__(self) -> None:
        if not callable(self.function):
            raise TypeError("Operation needs a function")

    def _spec(self) -> _Spec:
        name = self.name or getattr(self.function, "__name__", "function")
        return ("Func", {"function": self.function, "name": name})

    def describe(self) -> str:
        return f"Operation({self._spec()[1]['name']})"


# The old names of rustjoy 0.6.0 (deprecated): ``Step`` is ``Operation``.
# ``Step(function)`` and ``isinstance(x, Step)`` work as before.
_OLD_NAMES = {"Step": ("Operation", Operation), "FuncStep": ("FuncOperation", FuncOperation)}

if TYPE_CHECKING:
    Step = Operation
    FuncStep = FuncOperation
else:

    def __getattr__(name: str) -> Any:
        if name in _OLD_NAMES:
            new, value = _OLD_NAMES[name]
            _deprecated.warn(f"rustjoy.pipeline.{name}", f"rustjoy.pipeline.{new}")
            return value
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
