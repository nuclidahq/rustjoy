"""The NJOY2016 modules as functions, with the NJOY names: tapes in, tapes
out (the API of rustjoy 0.x).

Each function returns new tapes and never changes its input tapes. A module
runs without the GIL, so threads can run modules at the same time. The
output is byte for byte the same as the rustjoy command (and NJOY2016).
For new code, use the steps of ``rustjoy`` (``Reconstruct``, ``Broaden``,
...) in place of these functions.
"""

from ._core import (
    Tape,
    broadr,
    dtfr,
    gaminr,
    gaspr,
    groupr,
    heatr,
    leapr,
    mixr,
    powr,
    purr,
    reconr,
    resxsr,
    select_materials,
    thermr,
    to_binary,
    to_text,
    unresr,
)
from .errors import NjoyError

__all__ = [
    "Tape",
    "NjoyError",
    "to_binary",
    "to_text",
    "select_materials",
    "reconr",
    "broadr",
    "unresr",
    "heatr",
    "gaspr",
    "thermr",
    "purr",
    "leapr",
    "mixr",
    "resxsr",
    "gaminr",
    "groupr",
    "dtfr",
    "powr",
]
