"""Hooks: functions that a run calls for each event (``StepEvent``).

>>> pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6])          # doctest: +SKIP
>>> p = Reconstruct() | Broaden(temperatures=[293.6])                      # doctest: +SKIP
>>> pendf = p.run(sn119, hooks=[rustjoy.hooks.progress()])                 # doctest: +SKIP
[1/2] Reconstruct(tolerance 0.001) ... 0.41 s
[2/2] Broaden(293.6 K) ... 0.20 s

Any function that takes one ``StepEvent`` is a hook. An exception in a
hook stops the run, and the run raises it.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Optional, TextIO, Union

if TYPE_CHECKING:
    from ._core import StepEvent

__all__ = ["progress", "log", "write_each"]


def progress(stream: Optional[TextIO] = None) -> "_Progress":
    """A hook that writes one line for each step that ends, and one for each
    warning, to ``stream`` (default: ``sys.stdout``)."""
    return _Progress(stream)


class _Progress:
    def __init__(self, stream: Optional[TextIO]) -> None:
        self.stream = stream

    def __call__(self, event: StepEvent) -> None:
        out = self.stream if self.stream is not None else sys.stdout
        if event.phase == "end":
            out.write(f"[{event.position}/{event.total}] {event.step} ... {event.seconds:.2f} s\n")
        elif event.phase == "warning":
            out.write(f"[{event.position}/{event.total}] warning: {event.step}: {event.warning}\n")


def log(stream: Optional[TextIO] = None) -> "_Log":
    """A hook that writes the NJOY listing of each step that ends to
    ``stream`` (default: ``sys.stdout``)."""
    return _Log(stream)


class _Log:
    def __init__(self, stream: Optional[TextIO]) -> None:
        self.stream = stream

    def __call__(self, event: StepEvent) -> None:
        if event.phase == "end":
            out = self.stream if self.stream is not None else sys.stdout
            out.write(f"==== [{event.position}/{event.total}] {event.step} ====\n{event.log}")


def write_each(folder: Union[str, os.PathLike[str]], format: Optional[str] = None) -> "_WriteEach":
    """A hook that writes the output of each step to ``folder``, as
    ``01-reconstruct.endf``, ``02-broaden.endf``, ... ``format`` is the file
    format (default ``"endf"``); a ``Product`` is written in its own
    format. The ``written`` attribute lists the files."""
    return _WriteEach(Path(folder), format)


class _WriteEach:
    def __init__(self, folder: Path, format: Optional[str]) -> None:
        self.folder = folder
        self.format = format
        self.written: list[Path] = []

    def __call__(self, event: StepEvent) -> None:
        if event.phase != "end" or event.output is None:
            return
        out = event.output
        what = getattr(out, "what", None)
        if isinstance(what, str):
            ext = what
        elif self.format is None or self.format == "endf":
            ext = "endf"
        else:
            ext = self.format
        self.folder.mkdir(parents=True, exist_ok=True)
        path = self.folder / f"{event.position:02}-{event.name.lower()}.{ext}"
        if isinstance(what, str):
            out.to_file(path)
        else:
            out.to_file(path, format=self.format or "endf")
        self.written.append(path)
