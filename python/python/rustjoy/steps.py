"""The steps: one NJOY module each, with clear names and defaults.

All settings are keyword arguments. A bad value raises ``SettingError`` (a
``ValueError``) when you make the step. ``step.replace(...)`` gives a copy
with other settings.

======================  ======  ======================  ==========
Step                    NJOY    Input                   Output
======================  ======  ======================  ==========
``Reconstruct``         RECONR  Evaluation              Pointwise
``Broaden``             BROADR  Pointwise               Pointwise
``Unresolved``          UNRESR  Pointwise               Pointwise
``ProbabilityTables``   PURR    Pointwise               Pointwise
``Heating``             HEATR   Pointwise               Pointwise
``GasProduction``       GASPR   Pointwise               Pointwise
``Thermal``             THERMR  Pointwise               Pointwise
``GroupAverage``        GROUPR  Pointwise               Groupwise
``PhotonGroupAverage``  GAMINR  Pointwise (photon)      Groupwise
``DtfTables``           DTFR    Groupwise               Product
``PowrLibrary``         POWR    Groupwise               Product
======================  ======  ======================  ==========
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar, Literal, Optional, Sequence, Union

from ._core import Evaluation, Groupwise, Pointwise, Product
from .pipeline import Step

__all__ = [
    "Reconstruct",
    "Broaden",
    "Unresolved",
    "ProbabilityTables",
    "Heating",
    "GasProduction",
    "Thermal",
    "GroupAverage",
    "ThermalFissionWeight",
    "FluxCalculator",
    "PhotonGroupAverage",
    "DtfTables",
    "ClawLayout",
    "TableLayout",
    "DtfThermal",
    "DtfEdit",
    "PowrLibrary",
    "FastLibrary",
    "ThermalLibrary",
    "CpmLibrary",
    "Kerma",
    "WeightName",
    "Endf2c",
    "Linear",
    "Recent",
    "Sigma1",
    "Activate",
    "Dictin",
    "Legend",
    "Fixup",
    "Spectra",
    "Groupie",
    "Virgin",
]

Kerma = Literal[
    "elastic",
    "nonelastic",
    "inelastic",
    "fission",
    "disappearance",
    "capture",
    "proton",
    "deuteron",
    "triton",
    "helium3",
    "alpha",
    "photon",
    "kinematic",
    "damage",
    "elastic-damage",
    "inelastic-damage",
    "disappearance-damage",
]
"""The names of the partial kermas and damage values of ``Heating``
(``"mt-N"`` or an int gives another MT)."""

WeightName = Literal[
    "constant",
    "1/e",
    "epri-cell",
    "fission-fusion",
    "fission-fusion-thermal",
    "fast-reactor",
    "claw",
    "claw-pwr",
    "vitamin-e",
    "vitamin-e-thermal",
]
"""The names of the weight functions of ``GroupAverage``."""

Groups = Union[str, Sequence[float]]
"""A group structure: a name (``"lanl-30"``, see ``rustjoy.names()``) or the
group bounds in eV, in increasing order."""


# ---------------------------------------------------------------------------
# Pointwise steps


@dataclass(frozen=True, kw_only=True)
class Reconstruct(Step[Evaluation, Pointwise]):
    """Pointwise cross sections from the resonance parameters (RECONR).

    ``tolerance`` is the fractional reconstruction tolerance (NJOY ``err``).
    """

    _input: ClassVar[Optional[str]] = "Evaluation"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    max_tolerance: Optional[float] = None
    """The largest tolerance for small cross sections (NJOY ``errmax``)."""
    integral_tolerance: Optional[float] = None
    """The tolerance of the integral (NJOY ``errint``)."""
    temperature: Optional[float] = None
    """The reconstruction temperature in K (NJOY ``tempr``; default 0 K).
    RECONR broadens some resonance formalisms to it, but not the background
    cross sections; for data at a temperature, use ``Broaden``."""
    extra_energies: Sequence[float] = ()
    """Energies (eV) to add to the grid, in increasing order."""
    description: Sequence[str] = ()
    """Lines of text for the description of the PENDF tape."""
    label: str = ""
    """The label of the PENDF tape."""


@dataclass(frozen=True, kw_only=True)
class Broaden(Step[Pointwise, Pointwise]):
    """Doppler broadening to the temperatures in K (BROADR)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    temperatures: Sequence[float]
    tolerance: float = 0.001
    max_energy: Optional[float] = None
    """The highest energy to broaden, in eV (default: the end of the
    resolved range)."""
    max_tolerance: Optional[float] = None
    integral_tolerance: Optional[float] = None
    bootstrap: bool = False
    """Broaden each temperature from the one before it."""
    start_temperature: Optional[float] = None
    """The temperature of the input data in K (NJOY ``temp1``; None: the
    temperature on the data). Give it only when the data is at another
    temperature than the one written on it."""


@dataclass(frozen=True, kw_only=True)
class Unresolved(Step[Pointwise, Pointwise]):
    """Self-shielded cross sections in the unresolved range (UNRESR)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    temperatures: Optional[Sequence[float]] = None
    """The temperatures in K (None: all the temperatures of the data)."""
    sigma_zeros: Sequence[float] = (1e10,)
    """The background cross sections, in barns."""
    detailed_listing: bool = False


@dataclass(frozen=True, kw_only=True)
class ProbabilityTables(Step[Pointwise, Pointwise]):
    """Probability tables in the unresolved range (PURR)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    temperatures: Optional[Sequence[float]] = None
    """The temperatures in K (None: all the temperatures of the data)."""
    sigma_zeros: Sequence[float] = (1e10,)
    """The background cross sections, in barns."""
    bins: int = 20
    """The number of probability bins."""
    ladders: int = 64
    """The number of resonance ladders."""
    detailed_listing: bool = True
    energy_points: int = 0
    """The number of energy points (0: from the data)."""


@dataclass(frozen=True, kw_only=True)
class Heating(Step[Pointwise, Pointwise]):
    """Heating (kerma) and damage values (HEATR). The total kerma is always
    given; ``kerma`` adds partial kermas, for example ``("elastic",
    "damage")``."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    kerma: Sequence[Union[Kerma, str, int]] = ()
    q_values: Sequence[tuple[int, float]] = ()
    """Q values (MT, Q in eV) to use in place of the ones of the
    evaluation."""
    local_photons: bool = False
    """Deposit the photon energy locally."""
    displacement_energy: Optional[float] = None
    """The displacement energy for damage, in eV (None: the NJOY value)."""
    listing: Literal["short", "long", "checks"] = "short"
    plot: bool = False
    """Make the check plots (the plot named "heating")."""


@dataclass(frozen=True, kw_only=True)
class GasProduction(Step[Pointwise, Pointwise]):
    """Gas production cross sections, MT203 to MT207 (GASPR)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"


@dataclass(frozen=True, kw_only=True)
class Thermal(Step[Pointwise, Pointwise]):
    """Thermal scattering cross sections (THERMR). With no ``law``: the free
    gas model; with a ``law`` (an ``Evaluation`` of thermal scattering
    data): the tabulated law."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    law: Optional[Evaluation] = None
    inelastic: Optional[Literal["none", "free-gas", "tabulated"]] = None
    """None: "tabulated" with a law, else "free-gas"."""
    elastic: Optional[bool] = None
    """None: True if the law has coherent elastic data."""
    reaction: Optional[int] = None
    """The MT of the thermal reaction (None: 221)."""
    angle_bins: int = 8
    temperatures: Optional[Sequence[float]] = None
    tolerance: float = 0.001
    max_energy: float = 4.0
    """The highest energy of the thermal treatment, in eV."""
    atoms: Optional[int] = None
    """The number of principal atoms (None: from the law)."""
    layout: Optional[Literal["energy-angle-energy", "energy-energy-angle"]] = None
    detailed_listing: bool = False


# ---------------------------------------------------------------------------
# Multigroup steps


@dataclass(frozen=True, kw_only=True)
class ThermalFissionWeight:
    """The weight of ``GroupAverage``: a thermal Maxwellian, 1/E and a
    fission spectrum."""

    _type: ClassVar[str] = "thermal-fission"

    thermal_break: float
    """The thermal break energy, in eV."""
    thermal_temperature: float
    """The thermal temperature, in eV."""
    fission_break: float
    """The fission break energy, in eV."""
    fission_temperature: float
    """The fission temperature, in eV."""


@dataclass(frozen=True, kw_only=True)
class FluxCalculator:
    """The flux calculator of ``GroupAverage`` (NJOY iwt < 0)."""

    upper_energy: float = 0.0
    potential_cross_section: float = 0.0
    max_points: int = 0
    sigma_zero_index: int = 1
    admixed_alpha: float = 0.0
    admixed_cross_section: float = 0.0
    heterogeneity: float = 0.0
    external_alpha: float = 0.0
    external_fraction: float = 0.0


@dataclass(frozen=True, kw_only=True)
class GroupAverage(Step[Pointwise, Groupwise]):
    """Multigroup cross sections and matrices (GROUPR)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Groupwise"

    groups: Groups
    photon_groups: Optional[Groups] = None
    """The photon groups, for photon production matrices."""
    weight: Union[WeightName, Sequence[float], ThermalFissionWeight] = "1/e"
    """A weight name, a ``ThermalFissionWeight``, or a tabulated weight
    (ENDF TAB1 numbers)."""
    flux: Optional[FluxCalculator] = None
    legendre_order: int = 3
    temperatures: Optional[Sequence[float]] = None
    """The temperatures in K (None: all the temperatures of the data)."""
    sigma_zeros: Sequence[float] = (1e10,)
    reactions: Sequence[tuple[int, Optional[int]]] = ((3, None), (6, None))
    """The (MF, MT) to process; MT None is all the MTs of the MF."""
    title: str = ""
    smoothing: bool = True
    detailed_listing: bool = False


@dataclass(frozen=True, kw_only=True)
class PhotonGroupAverage(Step[Pointwise, Groupwise]):
    """Multigroup photon interaction cross sections (GAMINR)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Groupwise"

    groups: Groups
    weight: Union[Literal["constant", "1/e"], Sequence[float]] = "1/e"
    legendre_order: int = 3
    reactions: Sequence[tuple[int, int]] = ()
    """(MF, MT) to do first."""
    all_reactions: bool = True
    """Then do all the standard reactions."""
    title: str = ""
    detailed_listing: bool = True
    form_factors: Optional[Evaluation] = None
    """The evaluation with the form factors (MF27), if they are not in the
    evaluation of the data (older libraries keep them on a separate
    tape)."""


# ---------------------------------------------------------------------------
# Products


@dataclass(frozen=True, kw_only=True)
class ClawLayout:
    """The CLAW table layout of ``DtfTables``."""

    _type: ClassVar[str] = "claw"

    tables: int
    """The number of tables (Legendre orders)."""
    groups: int


@dataclass(frozen=True, kw_only=True)
class DtfThermal:
    """The thermal part of a ``TableLayout``."""

    groups: int
    incoherent_mt: int
    coherent_mt: int = 0
    coherent_orders: int = 0


@dataclass(frozen=True, kw_only=True)
class DtfEdit:
    """One edit of a ``TableLayout``: the cross section ``mt`` times
    ``multiplicity`` at ``position``."""

    position: int
    mt: int
    multiplicity: int = 1


@dataclass(frozen=True, kw_only=True)
class TableLayout:
    """A table layout of ``DtfTables``."""

    _type: ClassVar[str] = "table"

    tables: int
    groups: int
    total_position: int
    in_group_position: int
    length: int
    thermal: Optional[DtfThermal] = None
    edit_names: Sequence[str] = ()
    edits: Sequence[DtfEdit] = ()


@dataclass(frozen=True, kw_only=True)
class DtfTables(Step[Groupwise, Product]):
    """DTF transport tables (DTFR)."""

    _input: ClassVar[Optional[str]] = "Groupwise"
    _output: ClassVar[Optional[str]] = "Product"

    layout: Optional[Union[ClawLayout, TableLayout]]
    """The neutron table layout (None: photon tables only)."""
    photon_tables: int = 0
    photon_groups: int = 0
    name: Optional[str] = None
    """The name in the tables (None: the material name)."""
    sigma_zero_index: int = 1
    temperature: Optional[float] = None
    """The temperature in K (None: the first one of the data)."""
    detailed_listing: bool = False
    plot: Literal["none", "one-per-page", "four-per-page"] = "none"

    @staticmethod
    def claw(*, tables: int, groups: int) -> DtfTables:
        """The CLAW layout."""
        return DtfTables(layout=ClawLayout(tables=tables, groups=groups))


@dataclass(frozen=True, kw_only=True)
class FastLibrary:
    """The EPRI-CELL fast library (GAMTAP) of ``PowrLibrary``."""

    _type: ClassVar[str] = "fast"

    reference_temperature: Optional[float] = None
    """In K (None: the lowest temperature of the data)."""
    self_shielding: bool = True
    max_sigma_zeros: int = 0
    """0: all."""
    reference_sigma_zero: int = 1
    """The index of the reference sigma zero (1 is the first)."""
    name: Optional[str] = None
    """12 characters (None: the material name)."""
    fission_spectrum: str = ""


@dataclass(frozen=True, kw_only=True)
class ThermalLibrary:
    """The EPRI-CELL thermal library (LIBRAR) of ``PowrLibrary``."""

    _type: ClassVar[str] = "thermal"

    temperature_id: int = 300
    name: Optional[str] = None
    transport_correction: bool = False
    inelastic_mt: int = 0
    elastic_mt: int = 0
    values: Sequence[float] = ()
    """Up to 8 values: xi, alpha, mubar, nu, kappa fission, kappa capture,
    lambda, sigma s."""


@dataclass(frozen=True, kw_only=True)
class CpmLibrary:
    """The EPRI-CPM library (CLIB) of ``PowrLibrary``: the NJOY input cards
    after card 2, as in a deck."""

    _type: ClassVar[str] = "cpm"

    cards: str


@dataclass(frozen=True, kw_only=True)
class PowrLibrary(Step[Groupwise, Product]):
    """Libraries for the EPRI-CELL and EPRI-CPM codes (POWR)."""

    _input: ClassVar[Optional[str]] = "Groupwise"
    _output: ClassVar[Optional[str]] = "Product"

    library: Union[FastLibrary, ThermalLibrary, CpmLibrary]
    collapse: bool = True
    detailed_listing: bool = False

    @staticmethod
    def fast() -> PowrLibrary:
        """A fast library with the default settings."""
        return PowrLibrary(library=FastLibrary())

    @staticmethod
    def thermal() -> PowrLibrary:
        """A thermal library with the default settings."""
        return PowrLibrary(library=ThermalLibrary())


# ---------------------------------------------------------------------------
# PREPRO steps (composable with NJOY steps via |)


@dataclass(frozen=True, kw_only=True)
class Endf2c(Step[Evaluation, Evaluation]):
    """Convert ENDF data to standard FORTRAN/C/C++ number format (ENDF2C)."""

    _input: ClassVar[Optional[str]] = "Evaluation"
    _output: ClassVar[Optional[str]] = "Evaluation"


@dataclass(frozen=True, kw_only=True)
class Linear(Step[Evaluation, Pointwise]):
    """Linearize ENDF/B cross sections to within an allowable tolerance (LINEAR)."""

    _input: ClassVar[Optional[str]] = "Evaluation"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    keep_evaluated: bool = True
    add_comments: bool = True


@dataclass(frozen=True, kw_only=True)
class Recent(Step[Pointwise, Pointwise]):
    """Reconstruct resonance cross sections from MF=2 and add to MF=3 (RECENT)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    output_no_background: bool = True
    make_non_negative: bool = True


@dataclass(frozen=True, kw_only=True)
class Sigma1(Step[Pointwise, Pointwise]):
    """Doppler broaden tabulated MF=3 cross sections (SIGMA1)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    temperature: float = 293.6
    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    make_non_negative: bool = True
    broaden_unresolved: bool = False


@dataclass(frozen=True, kw_only=True)
class Activate(Step[Pointwise, Pointwise]):
    """Create MF=10 activation cross sections from MF=3 and MF=9 (ACTIVATE)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"


@dataclass(frozen=True, kw_only=True)
class Dictin(Step[Pointwise, Pointwise]):
    """Rebuild the MF=1/MT=451 section dictionary (DICTIN)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"


@dataclass(frozen=True, kw_only=True)
class Legend(Step[Pointwise, Pointwise]):
    """Linearize MF=4 angular distributions (LEGEND)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    max_cosines: int = 0
    tabulated_mode: int = 1
    legendre_mode: int = 1
    negative_fix: int = 0
    coef_tests: bool = False


@dataclass(frozen=True, kw_only=True)
class Fixup(Step[Pointwise, Pointwise]):
    """Test and correct ENDF/B data (FIXUP)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    delete_reactions: bool = False
    make_non_negative: bool = True
    delete_out_of_order: bool = True
    delete_duplicates: bool = True
    check_order: bool = True
    check_legal_mf_mt: bool = True
    create_missing: bool = True
    insert_points: bool = False
    uniform_grid: bool = False
    delete_zero_sections: bool = True


@dataclass(frozen=True, kw_only=True)
class Spectra(Step[Pointwise, Pointwise]):
    """Linearize MF=5 and MF=15 energy spectra to tabulated LF=1 (SPECTRA)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    min_spectrum: float = 0.0
    keep_evaluated: bool = True


@dataclass(frozen=True, kw_only=True)
class Groupie(Step[Pointwise, Product]):
    """Multi-group averages, self-shielded cross sections and multi-band parameters (GROUPIE)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Product"

    group_structure: int = -11
    band_method: int = 2
    weight_spectrum: int = 0
    tolerance: float = 0.001
    extend_low: bool = False


@dataclass(frozen=True, kw_only=True)
class Virgin(Step[Pointwise, Product]):
    """Uncollided (virgin) flux and reaction rates through layers of material (VIRGIN)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Product"

    title: tuple[str, str] = ("VIRGIN calculation", "")
    mt_total: int = 1
    density_total: float = 1.0
    mt_reaction: int = 0
    density_reaction: float = 1.0
    thicknesses: Sequence[float] = (1.0,)
    group_structure: int = -10
    weight_spectrum: int = -1
    temperature: float = 293.6
