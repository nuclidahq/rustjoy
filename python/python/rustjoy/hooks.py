"""Hooks: functions that a run calls for each event (``OperationEvent``).

>>> pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6])          # doctest: +SKIP
>>> p = Reconstruct() | Broaden(temperatures=[293.6])                      # doctest: +SKIP
>>> pendf = p.run(sn119, hooks=[rustjoy.hooks.progress()])                 # doctest: +SKIP
[1/2] Reconstruct(tolerance 0.001) ... 0.41 s
[2/2] Broaden(293.6 K) ... 0.20 s

Any function that takes one ``OperationEvent`` is a hook. An exception in a
hook stops the run, and the run raises it.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Optional, TextIO, Union

from ._core import Tape

if TYPE_CHECKING:
    from ._core import OperationEvent

__all__ = ["progress", "log", "write_each"]


def progress(stream: Optional[TextIO] = None) -> "_Progress":
    """A hook that writes one line for each operation that ends, and one for each
    warning, to ``stream`` (default: ``sys.stdout``)."""
    return _Progress(stream)


class _Progress:
    def __init__(self, stream: Optional[TextIO]) -> None:
        self.stream = stream

    def __call__(self, event: OperationEvent) -> None:
        out = self.stream if self.stream is not None else sys.stdout
        where = _where(event)
        if event.phase == "end":
            out.write(f"[{event.position}/{event.total}] {where} ... {event.seconds:.2f} s\n")
        elif event.phase == "warning":
            out.write(f"[{event.position}/{event.total}] warning: {where}: {event.warning}\n")


def _where(event: OperationEvent) -> str:
    """The operation, with its path in a recipe ("branch 2 / Heating #2: Heating(...)")."""
    if event.path != event.name:
        return f"{event.path}: {event.operation}"
    return event.operation


def log(stream: Optional[TextIO] = None) -> "_Log":
    """A hook that writes the NJOY listing of each operation that ends to
    ``stream`` (default: ``sys.stdout``)."""
    return _Log(stream)


class _Log:
    def __init__(self, stream: Optional[TextIO]) -> None:
        self.stream = stream

    def __call__(self, event: OperationEvent) -> None:
        if event.phase == "end":
            out = self.stream if self.stream is not None else sys.stdout
            out.write(f"==== [{event.position}/{event.total}] {_where(event)} ====\n{event.log}")


def write_each(folder: Union[str, os.PathLike[str]], format: Optional[str] = None) -> "_WriteEach":
    """A hook that writes the output of each operation to ``folder``, as
    ``01-reconstruct.endf``, ``02-broaden.endf``, ... ``format`` is the file
    format (default ``"endf"``); a ``Product`` is written in its own
    format. The ``written`` attribute lists the files.

    In a recipe, the hook writes each tape at the end of its operation and keeps
    no reference to it, so the memory is freed as in a run without the
    hook. The file name has the position and the name of the operation; a tuple
    (the output of a fork) and None are not written. A ``Tape`` (the output
    of a ``Merger`` of many materials) is written as it is, as an ``.endf``
    file: ``format`` does not apply to it."""
    return _WriteEach(Path(folder), format)


class _WriteEach:
    def __init__(self, folder: Path, format: Optional[str]) -> None:
        self.folder = folder
        self.format = format
        self.written: list[Path] = []

    def __call__(self, event: OperationEvent) -> None:
        if event.phase != "end" or event.output is None or isinstance(event.output, tuple):
            return
        out = event.output
        if isinstance(out, Tape):
            self.folder.mkdir(parents=True, exist_ok=True)
            path = self.folder / f"{event.position:02}-{_file_name(event.name)}.endf"
            out.to_file(path)
            self.written.append(path)
            return
        what = getattr(out, "what", None)
        if isinstance(what, str):
            ext = what
        elif self.format is None or self.format == "endf":
            ext = "endf"
        else:
            ext = self.format
        self.folder.mkdir(parents=True, exist_ok=True)
        path = self.folder / f"{event.position:02}-{_file_name(event.name)}.{ext}"
        if isinstance(what, str):
            out.to_file(path)
        else:
            out.to_file(path, format=self.format or "endf")
        self.written.append(path)


def _file_name(name: str) -> str:
    """An operation name as a part of a file name."""
    return "".join(c if c.isalnum() or c in "-_" else "-" for c in name.lower())
