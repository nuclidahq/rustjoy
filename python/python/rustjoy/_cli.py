"""The ``rustjoy`` command, installed with the package.

``rustjoy < input`` runs an NJOY deck as ``njoy`` runs it: the deck from
standard input, the listing to ``output`` and the tapes to ``tapeNN`` files in
the current directory. ``python -m rustjoy < input`` does the same, and
``rustjoy --version`` prints the versions. It is the same code as the
``rustjoy`` program that Cargo builds.
"""

from __future__ import annotations

import signal
import sys

from . import _core


def main() -> None:
    """Run the command with this process's arguments and exit with its status."""
    # Ctrl-C stops the run at once, as it stops the program: Python itself
    # would only see it when the run is over.
    signal.signal(signal.SIGINT, signal.SIG_DFL)
    sys.exit(_core._cli(sys.argv[1:]))
