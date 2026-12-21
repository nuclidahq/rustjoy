"""Deprecated: the old name of ``rustjoy.operations`` (rustjoy 0.6.0).

``from rustjoy.steps import *`` still works and gives the same classes as
``from rustjoy.operations import *``, and also ``Step`` (the old name of
``Operation``). The import gives a ``DeprecationWarning``. Use
``rustjoy.operations``.
"""

from __future__ import annotations

from . import _deprecated

_deprecated.warn("rustjoy.steps", "rustjoy.operations")

from .operations import (
    ALL as ALL,
    Activate as Activate,
    Broaden as Broaden,
    ClawLayout as ClawLayout,
    CpmLibrary as CpmLibrary,
    Dictin as Dictin,
    DtfEdit as DtfEdit,
    DtfTables as DtfTables,
    DtfThermal as DtfThermal,
    Endf2c as Endf2c,
    FastLibrary as FastLibrary,
    Fixup as Fixup,
    FluxCalculator as FluxCalculator,
    Fork as Fork,
    GasProduction as GasProduction,
    GroupAverage as GroupAverage,
    Groupie as Groupie,
    Heating as Heating,
    Keep as Keep,
    Kerma as Kerma,
    Legend as Legend,
    Linear as Linear,
    Merger as Merger,
    Operation as Operation,
    PhotonGroupAverage as PhotonGroupAverage,
    Pipeline as Pipeline,
    PowrLibrary as PowrLibrary,
    ProbabilityTables as ProbabilityTables,
    Recent as Recent,
    Reconstruct as Reconstruct,
    Select as Select,
    Sigma1 as Sigma1,
    Sixpak as Sixpak,
    Spectra as Spectra,
    TableLayout as TableLayout,
    Tap as Tap,
    Thermal as Thermal,
    ThermalFissionWeight as ThermalFissionWeight,
    ThermalLibrary as ThermalLibrary,
    Unresolved as Unresolved,
    Virgin as Virgin,
    WeightName as WeightName,
)
from .operations import Groups as Groups
from .operations import _NJOY_ALL as _NJOY_ALL
from .operations import _RECIPE_ALL as _RECIPE_ALL
from .pipeline import Operation as Step

__all__ = [
    "ALL",
    "Activate",
    "Broaden",
    "ClawLayout",
    "CpmLibrary",
    "Dictin",
    "DtfEdit",
    "DtfTables",
    "DtfThermal",
    "Endf2c",
    "FastLibrary",
    "Fixup",
    "FluxCalculator",
    "Fork",
    "GasProduction",
    "GroupAverage",
    "Groupie",
    "Heating",
    "Keep",
    "Kerma",
    "Legend",
    "Linear",
    "Merger",
    "Operation",
    "PhotonGroupAverage",
    "Pipeline",
    "PowrLibrary",
    "ProbabilityTables",
    "Recent",
    "Reconstruct",
    "Select",
    "Sigma1",
    "Sixpak",
    "Spectra",
    "TableLayout",
    "Tap",
    "Thermal",
    "ThermalFissionWeight",
    "ThermalLibrary",
    "Unresolved",
    "Virgin",
    "WeightName",
    "Step",
]
