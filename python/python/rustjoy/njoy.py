"""The NJOY2016 modules as functions, with the NJOY names: tapes in, tapes
out (the API of rustjoy 0.3).

Each function returns new tapes and never changes its input tapes. A module
runs without the GIL, so threads can run modules at the same time. The
output is byte for byte the same as the rustjoy command (and NJOY2016).
For new code, use the operations of ``rustjoy`` (``Reconstruct``, ``Broaden``,
...) in place of these functions.
"""

from ._core import (
    Tape,
    acer_dosimetry,
    acer_edit,
    acer_fast,
    acer_photoatomic,
    acer_photonuclear,
    acer_thermal,
    broadr,
    ccccr,
    covr,
    dtfr,
    errorr,
    gaminr,
    gaspr,
    groupr,
    heatr,
    leapr,
    matxsr,
    mixr,
    plotr,
    powr,
    purr,
    reconr,
    resxsr,
    select_materials,
    thermr,
    to_binary,
    to_text,
    unresr,
    viewr,
    wimsr,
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
    "matxsr",
    "wimsr",
    "ccccr",
    "powr",
    "errorr",
    "covr",
    "plotr",
    "viewr",
    "acer_fast",
    "acer_thermal",
    "acer_dosimetry",
    "acer_photoatomic",
    "acer_photonuclear",
    "acer_edit",
]
