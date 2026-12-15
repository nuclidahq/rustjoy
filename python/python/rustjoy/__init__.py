"""rustjoy: nuclear data processing with the NJOY2016 modules (a Rust port).

>>> import rustjoy as rj
>>> from rustjoy import Reconstruct, Broaden, Heating
>>> sn119 = rj.Evaluation.from_file("n-050_Sn_119.endf")        # doctest: +SKIP
>>> pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6]) | Heating(kerma=["damage"])  # doctest: +SKIP
>>> pendf.to_file("sn119.pendf")                               # doctest: +SKIP

The data types are ``Evaluation`` (one material of an ENDF file),
``Library`` (many), ``Pointwise`` (PENDF), ``Groupwise`` (GENDF) and
``Product`` (DTF tables, a POWR library, a RESXS file). The steps are in
``rustjoy.steps``; the hooks in ``rustjoy.hooks``. The NJOY functions of
rustjoy 0.3 are in ``rustjoy.njoy``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

from . import hooks, njoy, prepro
from ._core import Evaluation, Groupwise, Library, Pointwise, Product, Record, StepEvent
from ._core import __version__ as __version__
from ._core import formats as formats
from .errors import (
    DataError,
    FlowError,
    FormatError,
    HookError,
    NjoyError,
    PipelineError,
    PreproError,
    SettingError,
)
from .pipeline import Hook, Pipeline, Step, Tap, _plain
from .steps import *  # noqa: F403
from .steps import __all__ as _steps_all
from . import _core

__all__ = [
    "Evaluation",
    "Library",
    "Pointwise",
    "Groupwise",
    "Product",
    "Record",
    "StepEvent",
    "Step",
    "Pipeline",
    "Tap",
    "Hook",
    "FlowError",
    "SettingError",
    "PipelineError",
    "FormatError",
    "DataError",
    "HookError",
    "NjoyError",
    "PreproError",
    "Mix",
    "mix",
    "Resxs",
    "resxs",
    "ScatteringLaw",
    "ScatteringTemperature",
    "SecondaryScatterer",
    "scattering_law",
    "PreproMix",
    "prepro_merge",
    "prepro_mix",
    "sixpak",
    "formats",
    "names",
    "hooks",
    "njoy",
    "prepro",
    *_steps_all,
]


def names() -> dict[str, list[str]]:
    """The names that steps take: "neutron_groups", "photon_groups",
    "kerma" and "weights"."""
    return _core.names()


@dataclass(frozen=True, kw_only=True)
class Mix:
    """The settings of ``mix`` (MIXR)."""

    reactions: Sequence[int] = (1, 2, 102)
    """The MT numbers to mix."""
    temperature: Optional[float] = None
    """The temperature in K (None: the one of the parts)."""
    mat: int = 9999
    """The MAT number of the mixture."""
    za: float = 0.0
    awr: float = 1.0
    description: str = ""


def mix(parts: Sequence[tuple[Pointwise, float]], settings: Mix = Mix(), *, threads: Optional[int] = None) -> Pointwise:
    """Mix the cross sections of materials (MIXR): ``parts`` is each
    material with its weight (for example its atom fraction)."""
    return _core.mix(list(parts), _plain(settings), threads=threads)


@dataclass(frozen=True, kw_only=True)
class Resxs:
    """The settings of ``resxs`` (RESXSR)."""

    min_energy: float
    """In eV."""
    max_energy: float
    """In eV."""
    tolerance: float = 0.001
    max_temperatures: Optional[int] = None
    user: str = ""
    version: int = 1
    text: Sequence[str] = ()


def resxs(parts: Sequence[tuple[str, Pointwise]], settings: Resxs, *, threads: Optional[int] = None) -> Product:
    """The resonance cross sections of materials for plots (RESXSR):
    ``parts`` is each material with its name in the file."""
    return _core.resxs(list(parts), _plain(settings), threads=threads)


@dataclass(frozen=True, kw_only=True)
class ScatteringTemperature:
    """One temperature of a ``ScatteringLaw`` (LEAPR cards 11 to 19)."""

    temperature: float
    """In K. A negative value (not for the first temperature) uses the data
    of the temperature before it."""
    spectrum_interval: float = 0.0
    """The energy interval of ``spectrum``, in eV."""
    spectrum: Sequence[float] = ()
    """The phonon frequency spectrum."""
    translational_weight: float = 0.0
    diffusion_constant: float = 0.0
    """0 for a free gas."""
    continuous_weight: float = 0.0
    oscillators: Sequence[tuple[float, float]] = ()
    """The discrete oscillators: (energy in eV, weight)."""
    kappa_interval: float = 0.0
    """The interval of ``structure_factor``, in 1/angstrom."""
    structure_factor: Sequence[float] = ()
    """The static structure factor S(kappa)."""
    coherent_fraction: float = 0.0


@dataclass(frozen=True, kw_only=True)
class SecondaryScatterer:
    """The secondary scatterer of a ``ScatteringLaw``."""

    model: str = "tabulated"
    """"tabulated" (from ``temperatures``), "free-gas" or "diffusion"."""
    mass_ratio: float
    free_cross_section: float
    """In barns."""
    atoms: int = 1
    temperatures: Sequence[ScatteringTemperature] = ()


@dataclass(frozen=True, kw_only=True)
class ScatteringLaw:
    """The input of ``scattering_law`` (LEAPR)."""

    mat: int
    """The ENDF MAT number of the law (written on the tape)."""
    za: float
    mass_ratio: float
    """Of the principal scatterer to the neutron."""
    free_cross_section: float
    """Of the principal scatterer, in barns."""
    alpha: Sequence[float]
    beta: Sequence[float]
    temperatures: Sequence[ScatteringTemperature]
    title: str = ""
    atoms: int = 1
    """The number of principal atoms in the molecule."""
    room_temperature_grid: bool = False
    """The alpha and beta values are for room temperature."""
    secondary: Optional[SecondaryScatterer] = None
    phonon_order: int = 100
    coherent_elastic: int = 0
    """0 none, 1 graphite, 2 beryllium, 3 beryllium oxide, ..."""
    cold_hydrogen: int = 0
    """0 to 4."""
    structure_factor: int = 0
    """0 none, 1 Vineyard, 2 Skold."""
    asymmetric: bool = False
    log_values: bool = False
    min_value: float = 1e-75
    listing_level: int = 1
    """0 short, 1 more, 2 most."""
    comments: Sequence[str] = ()


def scattering_law(law: ScatteringLaw, *, threads: Optional[int] = None) -> Evaluation:
    """A thermal scattering law (LEAPR), as an ``Evaluation`` for
    ``Thermal``."""
    return _core.scattering_law(_plain(law), threads=threads)


def prepro_merge(evaluations: Sequence[Evaluation], *, label: str = "") -> Library:
    """Merge two or more evaluations into a ``Library`` in MAT/MF/MT order (MERGER)."""
    return _core.prepro_merge(list(evaluations), label=label)


@dataclass(frozen=True, kw_only=True)
class PreproMix:
    """The settings of ``prepro_mix`` (MIXER)."""

    title: tuple[str, str] = ("MIXER composite material", "")
    za: int = 1
    mat: int = 9999
    mf: int = 3
    mt: int = 1
    by_atoms: bool = True


def prepro_mix(
    parts: Sequence[tuple[Pointwise, int, float]],
    settings: PreproMix = PreproMix(),
) -> Pointwise:
    """Mix cross sections from one or more ``Pointwise`` materials (MIXER):
    ``parts`` is a sequence of ``(data, mt, density)`` tuples."""
    return _core.prepro_mix(list(parts), _plain(settings))


def sixpak(data: Pointwise) -> dict[str, object]:
    """Translate MF=6 double-differential data into MF=3, 4, 5, 9, 12, 14, 15 (SIXPAK)."""
    return _core.sixpak(data)
