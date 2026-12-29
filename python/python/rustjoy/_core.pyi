"""The compiled part of rustjoy (Rust). Use the names of ``rustjoy``."""

from __future__ import annotations

import os
from typing import Any, Iterator, Literal, Optional, Sequence, Union, final

from .njoy import Tape as Tape

__version__: str
PURE_LIBM: bool

def _cli(args: Sequence[str]) -> int: ...
def _set_max_memory(size: Optional[int]) -> None: ...
def max_memory() -> Optional[int]:
    """The limit of ``set_max_memory`` in bytes, or None."""

_Path = Union[str, os.PathLike[str]]

class _Material:
    @property
    def name(self) -> str:
        """The material, for example "U235" or "H2"."""
    @property
    def za(self) -> float: ...
    @property
    def awr(self) -> float:
        """The mass ratio to the neutron."""
    @property
    def isomer(self) -> int: ...
    @property
    def kind(self) -> str:
        """"neutron", "photon", "thermal-scattering" or "nsub-N" (another
        ENDF sublibrary)."""
    @property
    def mat(self) -> int:
        """The ENDF MAT number."""
    @property
    def tape(self) -> Tape:
        """The NJOY tape of the data."""

class _Processed(_Material):
    @property
    def temperatures(self) -> list[float]:
        """In K."""
    @property
    def sections(self) -> list[tuple[int, int]]:
        """The (MF, MT) numbers of the sections, in order. A section that is there
        at more than one temperature is given once."""
    def has_section(self, mf: int, mt: int) -> bool:
        """True if the data has the section (mf, mt), at one or more temperatures.
        This is fast: it does not read the tape again."""
    @property
    def log(self) -> str:
        """The listings of the operations that made the data."""
    @property
    def terminal(self) -> str: ...
    @property
    def history(self) -> list[Record]:
        """The operations that made the data, the first first."""
    @property
    def plots(self) -> list[tuple[str, Tape]]:
        """The plot tapes of the operations, in order: (name, tape), for example
        ("heating", tape)."""
    def plot(self, name: str) -> Optional[Tape]:
        """The last plot tape with this name (None if there is none)."""

@final
class Evaluation(_Material):
    """One material of an evaluated (ENDF) file."""

    @staticmethod
    def from_file(path: _Path, format: Optional[str] = None) -> Evaluation: ...
    @staticmethod
    def from_bytes(data: bytes, format: Optional[str] = None) -> Evaluation: ...
    @staticmethod
    def from_tape(tape: Tape) -> Evaluation: ...
    def to_file(self, path: _Path, format: Optional[str] = None) -> None: ...
    def to_bytes(self, format: Optional[str] = None) -> bytes: ...
    @property
    def sections(self) -> list[tuple[int, int]]:
        """The (MF, MT) numbers of the sections."""
    def has_section(self, mf: int, mt: int) -> bool:
        """True if the evaluation has the section (mf, mt)."""

@final
class Library:
    """Many evaluations, for example a file with many materials."""

    @staticmethod
    def from_file(path: _Path, format: Optional[str] = None) -> Library: ...
    @staticmethod
    def from_bytes(data: bytes, format: Optional[str] = None) -> Library: ...
    @staticmethod
    def from_tape(tape: Tape) -> Library: ...
    def to_file(self, path: _Path, format: Optional[str] = None) -> None: ...
    def to_bytes(self, format: Optional[str] = None) -> bytes: ...
    @staticmethod
    def merge(evaluations: Sequence[Evaluation]) -> Library: ...
    def to_pointwise(self) -> Pointwise:
        """Convert a single-material library into Pointwise (raises DataError if not 1 material)."""
    @property
    def names(self) -> list[str]: ...
    @property
    def tape(self) -> Tape: ...
    def at(self, index: int) -> Evaluation:
        """The evaluation at the index (IndexError if there is none)."""
    def __len__(self) -> int: ...
    def __getitem__(self, key: Union[str, int]) -> Evaluation:
        """By name (case is ignored) or by MAT number (KeyError if not there)."""
    def __contains__(self, key: object) -> bool: ...
    def __iter__(self) -> Iterator[Evaluation]: ...

@final
class Pointwise(_Processed):
    """Pointwise cross sections (PENDF)."""

    @staticmethod
    def from_file(path: _Path, format: Optional[str] = None) -> Pointwise: ...
    @staticmethod
    def from_bytes(data: bytes, format: Optional[str] = None) -> Pointwise: ...
    @staticmethod
    def from_tape(tape: Tape) -> Pointwise: ...
    def to_file(self, path: _Path, format: Optional[str] = None) -> None: ...
    def to_bytes(self, format: Optional[str] = None) -> bytes: ...
    @property
    def evaluation(self) -> Optional[Evaluation]:
        """The evaluation that the data came from (None after from_file)."""
    def with_evaluation(self, evaluation: Evaluation) -> Pointwise:
        """The same data, joined to its evaluation (for data from a file)."""

@final
class Groupwise(_Processed):
    """Group-averaged cross sections (GENDF)."""

    @staticmethod
    def from_file(path: _Path, format: Optional[str] = None) -> Groupwise: ...
    @staticmethod
    def from_bytes(data: bytes, format: Optional[str] = None) -> Groupwise: ...
    @staticmethod
    def from_tape(tape: Tape) -> Groupwise: ...
    def to_file(self, path: _Path, format: Optional[str] = None) -> None: ...
    def to_bytes(self, format: Optional[str] = None) -> bytes: ...
    @property
    def pointwise(self) -> Optional[Pointwise]: ...

@final
class Product:
    """The end of a pipeline: DTF tables, a POWR library or a RESXS file."""

    @property
    def what(self) -> str:
        """"dtf", "powr" or "resxs"."""
    @property
    def tape(self) -> Tape: ...
    @property
    def log(self) -> str: ...
    @property
    def terminal(self) -> str: ...
    @property
    def history(self) -> list[Record]: ...
    @property
    def plots(self) -> list[tuple[str, Tape]]: ...
    def plot(self, name: str) -> Optional[Tape]: ...
    def to_file(self, path: _Path, format: Optional[str] = None) -> None: ...
    def to_bytes(self, format: Optional[str] = None) -> bytes: ...

@final
class Record:
    """One operation that made the data."""

    @property
    def operation(self) -> str:
        """The operation, for example "Broaden(293.6 K)"."""
    @property
    def step(self) -> str:
        """Deprecated: the old name of ``operation`` (gives a ``DeprecationWarning``)."""
    @property
    def listing(self) -> str: ...
    @property
    def terminal(self) -> str: ...

Data = Union[Evaluation, Library, Pointwise, Groupwise, Product]

EventData = Union[Data, Tape, tuple[Any, ...]]
"""What a hook can get as the input or the output: a data object, or in a
recipe also a ``Tape`` (the output of a ``Merger`` of many materials) or a
tuple (the output of a fork)."""

@final
class OperationEvent:
    """What a hook gets: an operation starts or ends, or a check gives a warning."""

    @property
    def position(self) -> int:
        """The position of the operation (1 is the first)."""
    @property
    def total(self) -> int: ...
    @property
    def operation(self) -> str:
        """The operation, for example "Broaden(293.6 K)"."""
    @property
    def step(self) -> str:
        """Deprecated: the old name of ``operation`` (gives a ``DeprecationWarning``)."""
    @property
    def name(self) -> str:
        """The operation class, for example "Broaden"."""
    @property
    def path(self) -> str:
        """Where the operation is in a recipe, for example "branch 2 / Heating #2"
        (the operation name in a plain pipeline)."""
    @property
    def phase(self) -> Literal["start", "end", "warning"]: ...
    @property
    def warning(self) -> Optional[str]: ...
    @property
    def input(self) -> Optional[EventData]: ...
    @property
    def output(self) -> Optional[EventData]:
        """The output of the operation (only at "end")."""
    @property
    def seconds(self) -> Optional[float]: ...
    @property
    def log(self) -> Optional[str]:
        """The listing of this operation. Empty for an operation that gives its
        input on, for example ``Keep``."""

def default_settings(name: str) -> dict[str, Any]: ...
def check_settings(name: str, settings: dict[str, Any]) -> str: ...
def check_operations(operations: Sequence[tuple[str, dict[str, Any]]], data: Any) -> list[tuple[int, str]]: ...
@final
class CancelToken:
    """Stops the runs that use it, also in the middle of a module: give it to
    ``run(..., cancel=token)`` and call ``token.cancel()`` from another thread.
    The run then raises ``Cancelled``."""

    def __init__(self) -> None: ...
    def cancel(self) -> None:
        """Stop the runs that use this token. It stays set."""
    @property
    def cancelled(self) -> bool:
        """True after ``cancel()``."""

def run_operations(
    operations: Sequence[tuple[str, dict[str, Any]]],
    data: Any,
    *,
    hooks: Sequence[Any] = ...,
    threads: Optional[int] = None,
    keep: bool = False,
    cancel: Optional[CancelToken] = None,
) -> tuple[Any, list[Any]]: ...
def recipe_check(spec: Any, data: Any = None) -> tuple[str, list[tuple[int, str, str]]]:
    """Check a recipe: (the output shape, the warnings as (position, path, text))."""
def recipe_paths(spec: Any) -> list[str]: ...
def recipe_describe(spec: Any) -> str: ...
def run_recipe(
    spec: Any,
    data: Any,
    *,
    hooks: Sequence[Any] = ...,
    threads: Optional[int] = None,
    cancel: Optional[CancelToken] = None,
) -> Any: ...
def mix(parts: Sequence[tuple[Pointwise, float]], settings: dict[str, Any], *, threads: Optional[int] = None) -> Pointwise: ...
def resxs(parts: Sequence[tuple[str, Pointwise]], settings: dict[str, Any], *, threads: Optional[int] = None) -> Product: ...
def scattering_law(settings: dict[str, Any], *, threads: Optional[int] = None) -> Evaluation: ...
def prepro_merge(
    inputs: Sequence[Union[Evaluation, Pointwise, Tape]],
    *,
    label: str = "",
    tape_number: int = 1,
    by_za: bool = False,
    requests: Sequence[tuple[int, int, int, int, int, int]] = (),
) -> Library: ...
def prepro_merge_pointwise(
    inputs: Sequence[Union[Pointwise, Evaluation, Tape]],
    *,
    label: str = "",
    tape_number: int = 1,
    by_za: bool = False,
    requests: Sequence[tuple[int, int, int, int, int, int]] = (),
) -> Pointwise: ...
def prepro_mix(parts: Sequence[tuple[Pointwise, int, float]], settings: dict[str, Any]) -> Pointwise: ...
def sixpak(data: Pointwise, *, ranges: Sequence[tuple[int, int, int, int]] = ()) -> dict[str, Any]: ...
def formats() -> list[str]:
    """The names of the file formats."""
def names() -> dict[str, list[str]]: ...
