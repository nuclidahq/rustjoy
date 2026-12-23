"""The errors of rustjoy.

All of them are a ``FlowError``. ``SettingError``, ``FormatError`` and
``DataError`` are also a ``ValueError``.
"""

from __future__ import annotations

from typing import Any, Optional

__all__ = [
    "FlowError",
    "SettingError",
    "PipelineError",
    "FormatError",
    "DataError",
    "HookError",
    "NjoyError",
    "PreproError",
    "Cancelled",
]


class FlowError(Exception):
    """An error of rustjoy.

    ``position`` (1 is the first operation) and ``operation`` tell where a
    run stopped (None if the error is not in a run); ``detail`` is the
    message without the operation. ``step`` is the old name of
    ``operation`` (deprecated).
    """

    position: Optional[int] = None
    operation: Optional[str] = None
    detail: Optional[str] = None

    @property
    def step(self) -> Optional[str]:
        """Deprecated: the old name of ``operation`` (rustjoy 0.6.0)."""
        from . import _deprecated

        _deprecated.warn("FlowError.step", "FlowError.operation")
        return self.operation


class SettingError(FlowError, ValueError):
    """A setting of an operation has a bad value."""


class PipelineError(FlowError):
    """The operations are in an order that does not work, or an operation does not fit
    the data that it gets. Found before any module runs."""


class FormatError(FlowError, ValueError):
    """A file format is not known, or it cannot hold the data."""


class DataError(FlowError, ValueError):
    """The data does not have what the operation needs."""


class HookError(FlowError):
    """A hook failed (an error that is not a Python exception)."""


class NjoyError(FlowError):
    """An NJOY module stopped with an error.

    ``exit_code`` is 77 for an NJOY error and 2 for a Fortran run-time
    error. ``tapes`` has the tapes that the module wrote before the error,
    by file name.
    """

    module: str = ""
    message: str = ""
    exit_code: int = 0
    listing: str = ""
    terminal: str = ""
    tapes: dict[str, Any] = {}


class PreproError(FlowError):
    """A PREPRO module stopped with an error.

    ``exit_code`` is 1 for a PREPRO error and 2 for a Fortran run-time
    error. ``files`` has the files that the program wrote before the error,
    by file name.
    """

    program: str = ""
    message: str = ""
    exit_code: int = 0
    listing: str = ""
    terminal: str = ""
    files: dict[str, bytes] = {}


class Cancelled(FlowError):
    """The run was stopped with its ``CancelToken``."""
