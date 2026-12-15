"""The PREPRO 2026-1 codes as functions (tapes in, tapes out), mirroring
``rustjoy.njoy``.

Each function runs completely in memory without the GIL, never modifies its
input tapes, and automatically converts binary tapes to ENDF text when needed.
For composable pipelines with NJOY modules, use the steps in ``rustjoy``
(``Endf2c``, ``Linear``, ``Recent``, ``Sigma1``, ``Fixup``, ``Dictin``, ...).
"""

from ._core import (
    Tape,
    prepro_activate as activate,
    prepro_dictin as dictin,
    prepro_endf2c as endf2c,
    prepro_fixup as fixup,
    prepro_groupie as groupie,
    prepro_legend as legend,
    prepro_linear as linear,
    prepro_merger as merger,
    prepro_mixer as mixer,
    prepro_recent as recent,
    prepro_run as run_program,
    prepro_sigma1 as sigma1,
    prepro_sixpak as sixpak,
    prepro_spectra as spectra,
    prepro_virgin as virgin,
)
from .errors import PreproError

__all__ = [
    "Tape",
    "PreproError",
    "run_program",
    "endf2c",
    "linear",
    "recent",
    "sigma1",
    "activate",
    "dictin",
    "legend",
    "fixup",
    "spectra",
    "sixpak",
    "groupie",
    "virgin",
    "merger",
    "mixer",
]
