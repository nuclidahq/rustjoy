"""The ``rustjoy`` command of the package.

``rustjoy < input`` (or ``python -m rustjoy < input``) runs an NJOY deck. It
is the same code as the ``rustjoy`` program that Cargo installs.
"""

from __future__ import annotations

import signal
import sys

from ._core import _cli


def main() -> None:
    """Run the command with the arguments of this process, then exit with its
    status."""
    # Python sees Ctrl-C only after the run. The default action stops the
    # process at once, as it stops the program. A process that starts with
    # Ctrl-C ignored (``rustjoy < input &`` in a script) continues to ignore it.
    if signal.getsignal(signal.SIGINT) is not signal.SIG_IGN:
        signal.signal(signal.SIGINT, signal.SIG_DFL)
    sys.exit(_cli(sys.argv[1:]))
