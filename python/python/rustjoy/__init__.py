"""rustjoy: nuclear data processing with the NJOY2016 modules (a Rust port).

>>> import rustjoy as rj
>>> from rustjoy.operations import Reconstruct, Broaden, Heating
>>> sn119 = rj.Evaluation.from_file("n-050_Sn_119.endf")        # doctest: +SKIP
>>> pendf = sn119 | Reconstruct() | Broaden(temperatures=[293.6]) | Heating(kerma=["damage"])  # doctest: +SKIP
>>> pendf.to_file("sn119.pendf")                               # doctest: +SKIP

The data types are ``Evaluation`` (one material of an ENDF file),
``Library`` (many), ``Pointwise`` (PENDF), ``Groupwise`` (GENDF) and
``Product`` (DTF tables, a POWR library, a RESXS file). The operations are in
``rustjoy.operations``; the hooks in ``rustjoy.hooks``. The NJOY functions of
rustjoy 0.3 are in ``rustjoy.njoy``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Optional, Sequence, Union

from . import _deprecated, hooks, njoy, prustpro
from ._core import CancelToken, Evaluation, Groupwise, Library, OperationEvent, Pointwise, Product, Record
from ._core import __version__ as __version__
from ._core import PURE_LIBM as PURE_LIBM
from ._core import formats as formats
from ._core import max_memory as max_memory
from .errors import (
    DataError,
    Cancelled,
    FlowError,
    FormatError,
    HookError,
    NjoyError,
    PipelineError,
    PreproError,
    SettingError,
)
from .pipeline import Hook, Operation, Pipeline, Tap, _plain
from .operations import (
    Broaden as Broaden,
    ClawLayout as ClawLayout,
    CpmLibrary as CpmLibrary,
    DtfEdit as DtfEdit,
    DtfTables as DtfTables,
    DtfThermal as DtfThermal,
    FastLibrary as FastLibrary,
    FluxCalculator as FluxCalculator,
    GasProduction as GasProduction,
    GroupAverage as GroupAverage,
    Heating as Heating,
    Kerma as Kerma,
    PhotonGroupAverage as PhotonGroupAverage,
    PowrLibrary as PowrLibrary,
    ProbabilityTables as ProbabilityTables,
    Reconstruct as Reconstruct,
    TableLayout as TableLayout,
    Thermal as Thermal,
    ThermalFissionWeight as ThermalFissionWeight,
    ThermalLibrary as ThermalLibrary,
    Unresolved as Unresolved,
    WeightName as WeightName,
)
from .operations import _NJOY_ALL as _operations_all
from . import _core

# The old names of rustjoy 0.6.0 (deprecated).
_OLD_NAMES: dict[str, tuple[str, Any]] = {"Step": ("Operation", Operation), "StepEvent": ("OperationEvent", OperationEvent)}

if TYPE_CHECKING:
    Step = Operation
    StepEvent = OperationEvent
else:

    def __getattr__(name: str) -> Any:
        if name in _OLD_NAMES:
            new, value = _OLD_NAMES[name]
            _deprecated.warn(f"rustjoy.{name}", f"rustjoy.{new}")
            return value
        if name == "steps":
            # ``import rustjoy.steps`` or ``rustjoy.steps`` (the module warns).
            import importlib

            return importlib.import_module(".steps", __name__)
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

__all__ = [
    "Evaluation",
    "Library",
    "Pointwise",
    "Groupwise",
    "Product",
    "Record",
    "OperationEvent",
    "CancelToken",
    "Operation",
    "Pipeline",
    "Tap",
    "Hook",
    "FlowError",
    "Cancelled",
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
    "formats",
    "PURE_LIBM",
    "names",
    "set_max_memory",
    "max_memory",
    "hooks",
    "njoy",
    "prustpro",
    *_operations_all,
]


_SIZES = {"b": 1, "kb": 1000, "mb": 1000**2, "gb": 1000**3, "kib": 1 << 10, "mib": 1 << 20, "gib": 1 << 30}


def set_max_memory(size: Union[int, str, None]) -> None:
    """Set the most memory for the tapes of this process: a number of bytes,
    a text such as ``"50 MB"`` or ``"2 GiB"``, or None for no limit. At
    the start it is 512 MB.

    A tape that goes over the limit moves to a hidden temporary file, which
    the system frees when nothing uses the tape any more. The results are the
    same. With no limit, rustjoy writes no temporary files. The limit is for the
    tapes only: the arrays of the modules need memory in addition."""
    if isinstance(size, bool):
        raise TypeError("set_max_memory: the size must be a number of bytes, a text or None, not a bool")
    if isinstance(size, str):
        text = size.strip().lower()
        number = text.rstrip("abcdefghijklmnopqrstuvwxyz")
        unit = text[len(number):] or "b"
        try:
            value = float(number) * _SIZES[unit]
        except (KeyError, ValueError):
            raise ValueError(f"set_max_memory: not a size: {size!r} (for example '50 MB')") from None
        if not 0 <= value < 2**63:
            raise ValueError(f"set_max_memory: not a size: {size!r}")
        size = int(value)
    if size is not None and size < 0:
        raise ValueError(f"set_max_memory: the size must be 0 or more, not {size}")
    _core._set_max_memory(size)


def names() -> dict[str, list[str]]:
    """The names that operations take: "neutron_groups", "photon_groups",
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
