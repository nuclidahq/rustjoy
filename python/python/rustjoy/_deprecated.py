"""The warnings for the old names of rustjoy 0.6.0 ("step" is now
"operation")."""

from __future__ import annotations

import sys
import warnings


def warn(old: str, new: str) -> None:
    """Give a ``DeprecationWarning``: ``old`` is deprecated, use ``new``.

    The warning points at the first frame outside rustjoy and outside the
    import machinery, so that Python shows it for the code of the user.
    """
    frame = sys._getframe(1)
    while frame.f_back is not None and (
        frame.f_globals.get("__name__", "").startswith("rustjoy")
        or frame.f_code.co_filename.startswith("<frozen importlib")
    ):
        frame = frame.f_back
    globals_ = frame.f_globals
    warnings.warn_explicit(
        f"{old} is deprecated; use {new}",
        DeprecationWarning,
        frame.f_code.co_filename,
        frame.f_lineno,
        module=globals_.get("__name__", "<unknown>"),
        registry=globals_.setdefault("__warningregistry__", {}),
        module_globals=globals_,
    )
