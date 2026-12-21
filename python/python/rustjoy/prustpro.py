"""PREPRO 2026-1 (prustpro) pipeline operations and tape functions.

Import separately from NJOY so it is always explicit which operations come from
PREPRO and which come from NJOY::

    import rustjoy as rj
    import rustjoy.prustpro as pp

    h2 = rj.Evaluation.from_file("n-001_H_002.endf")
    gendf = (
        h2
        | pp.Endf2c()
        | pp.Linear()
        | pp.Recent()
        | pp.Sigma1(temperature=296.0)
        | rj.Heating()
        | rj.GroupAverage(groups="lanl-30")
    )

All operations run completely in memory (no files are written to disk unless
you explicitly call ``.to_file(...)``), release the GIL, and automatically
convert binary NJOY tapes to ENDF text when needed.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, ClassVar, Optional, Sequence, Union

from . import _core
from ._core import (
    Evaluation,
    Library,
    Pointwise,
    Product,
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
    prepro_spectra as spectra,
    prepro_virgin as virgin,
)
from .errors import PreproError
from .pipeline import Operation, _Spec, _plain

__all__ = [
    "ALL",
    # Pipeable flow operations (composable with rustjoy NJOY operations via |)
    "Endf2c",
    "Linear",
    "Recent",
    "Sigma1",
    "Activate",
    "Dictin",
    "Legend",
    "Fixup",
    "Spectra",
    "Select",
    "Groupie",
    "Virgin",
    # Flow functions (multi-material / multi-output)
    "Mix",
    "merge",
    "merge_pointwise",
    "mix",
    "sixpak",
    "linearize_mf9",
    # Low-level Tape functions (mirroring rustjoy.njoy)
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
    "groupie",
    "virgin",
    "merger",
    "mixer",
]


# ---------------------------------------------------------------------------
# Pipeable PREPRO operations (composable with NJOY operations via |)


@dataclass(frozen=True, kw_only=True)
class Endf2c(Operation[Evaluation, Evaluation]):
    """Convert ENDF data to standard FORTRAN/C/C++ number format (ENDF2C)."""

    _input: ClassVar[Optional[str]] = "Evaluation"
    _output: ClassVar[Optional[str]] = "Evaluation"


class _All:
    """``ranges=ALL``: all the materials. ``Linear`` gets
    ``[(1, 1, 1, 9999, 99, 999)]``, ``Recent`` and ``Sigma1`` get
    ``[(1, 9999)]`` (with ``by_za=True``: ZA 1 to 999999)."""

    def __repr__(self) -> str:
        return "ALL"

    def __reduce__(self) -> str:
        return "ALL"


ALL: Any = _All()
"""``ranges=ALL`` selects all the materials. PREPRO RECENT reads
``tolerance_table`` only when it has ranges: use ``Recent(...,
ranges=ALL)`` with a tolerance table."""


class _Ranges:
    """Gives ``ranges=ALL`` its value for the operation."""

    _all_mat: ClassVar[list[tuple[int, ...]]] = [(1, 9999)]
    _all_za: ClassVar[list[tuple[int, ...]]] = [(1, 999999)]

    def _spec(self) -> _Spec:
        name, settings = Operation._spec(self)  # type: ignore[arg-type]
        if isinstance(getattr(self, "ranges"), _All):
            settings["ranges"] = list(self._all_za if getattr(self, "by_za") else self._all_mat)
        else:
            settings["ranges"] = [tuple(r) for r in getattr(self, "ranges")]
        return name, settings


@dataclass(frozen=True, kw_only=True)
class Linear(_Ranges, Operation[Evaluation, Pointwise]):
    """Linearize ENDF/B cross sections to within an allowable tolerance (LINEAR)."""

    _input: ClassVar[Optional[str]] = "Evaluation"
    _output: ClassVar[Optional[str]] = "Pointwise"
    _all_mat: ClassVar[list[tuple[int, ...]]] = [(1, 1, 1, 9999, 99, 999)]
    _all_za: ClassVar[list[tuple[int, ...]]] = [(1, 1, 1, 999999, 99, 999)]

    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    minimum_cross_section: float = 1.0e-30
    keep_evaluated: bool = True
    add_comments: bool = True
    ranges: Union[Sequence[tuple[int, int, int, int, int, int]], _All] = ()
    """``(mat1, mf1, mt1, mat2, mf2, mt2)`` ranges to linearize (empty: all)."""
    by_za: bool = False
    """Read the ranges as ZA, not MAT."""


@dataclass(frozen=True, kw_only=True)
class Recent(_Ranges, Operation[Pointwise, Pointwise]):
    """Reconstruct resonance cross sections from MF=2 and add to MF=3 (RECENT)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    minimum_cross_section: float = 1.0e-30
    output_no_background: bool = True
    make_non_negative: bool = True
    edit_mode: int = 0
    ranges: Union[Sequence[tuple[int, int]], _All] = ()
    """``(mat_min, mat_max)`` ranges (empty: all). PREPRO RECENT reads
    ``tolerance_table`` only when there are ranges: use ``ranges=ALL``."""
    by_za: bool = False
    """Read the ranges as ZA, not MAT."""


@dataclass(frozen=True, kw_only=True)
class Sigma1(_Ranges, Operation[Pointwise, Pointwise]):
    """Doppler broaden tabulated MF=3 cross sections (SIGMA1)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    temperature: float = 293.6
    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    minimum_cross_section: float = 1.0e-30
    make_non_negative: bool = True
    broaden_unresolved: bool = False
    ranges: Union[Sequence[tuple[int, int]], _All] = ()
    """``(mat_min, mat_max)`` ranges (empty: all)."""
    by_za: bool = False
    """Read the ranges as ZA, not MAT."""


@dataclass(frozen=True, kw_only=True)
class Activate(Operation[Pointwise, Pointwise]):
    """Create MF=10 activation cross sections from MF=3 and MF=9 (ACTIVATE)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"


@dataclass(frozen=True, kw_only=True)
class Dictin(Operation[Pointwise, Pointwise]):
    """Rebuild the MF=1/MT=451 section dictionary (DICTIN)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"


@dataclass(frozen=True, kw_only=True)
class Legend(Operation[Pointwise, Pointwise]):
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
class Fixup(Operation[Pointwise, Pointwise]):
    """Test and correct ENDF/B data (FIXUP).

    Maps all 14 FIXUP flags (``imops[1..=14]``): flag 1 (ZA/AWR) is always ``1``
    and flags 2–3 (thresholds / 20 MeV extension) are always ``0`` in PREPRO 2026-1;
    flags 4–14 map 1-to-1 to the fields below.
    """

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    delete_mode: int = 0
    reconstruct_mode: int = 2
    make_non_negative: bool = True
    delete_out_of_order: bool = True
    delete_duplicates: bool = True
    check_order: bool = True
    check_legal_mf_mt: bool = True
    create_missing: bool = True
    insert_points: bool = False
    uniform_grid: bool = False
    delete_zero_sections: bool = True
    rules: Sequence[str] = ()


@dataclass(frozen=True, kw_only=True)
class Spectra(Operation[Pointwise, Pointwise]):
    """Linearize MF=5 and MF=15 energy spectra to tabulated LF=1 (SPECTRA)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    tolerance: float = 0.001
    tolerance_table: Sequence[tuple[float, float]] = ()
    min_spectrum: float = 0.0
    keep_evaluated: bool = True


@dataclass(frozen=True)
class Select(Operation[Pointwise, Pointwise]):
    """Select MAT/MF/MT (or ZA/MF/MT) section ranges from a ``Pointwise`` tape (MERGER).

    ``requests`` are 1 to 100 ``(mat1, mf1, mt1, mat2, mf2, mt2)`` ranges
    to keep. ``Select(requests)`` is ``merger([tape], requests=requests)``:
    the label and tape number have the same defaults, and MERGER gets
    ``label=""`` as it is. In a recipe, ``Select`` also takes an
    ``Evaluation`` or a ``Tape`` of many materials (for example the output
    of a ``Merger``); it gives ``Pointwise`` data if the output has one
    material, else a ``Tape``. For type checkers the output is always
    ``Pointwise``, the usual case.
    """

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Pointwise"

    requests: Sequence[tuple[int, int, int, int, int, int]]
    label: str = "MERGED ENDF TAPE"
    tape_number: int = 1
    by_za: bool = False


@dataclass(frozen=True, kw_only=True)
class Groupie(Operation[Pointwise, Product]):
    """Multi-group averages, self-shielded cross sections and multi-band parameters (GROUPIE)."""

    _input: ClassVar[Optional[str]] = "Pointwise"
    _output: ClassVar[Optional[str]] = "Product"

    group_structure: int = -11
    group_bounds: Sequence[float] = ()
    band_method: int = 2
    weight_spectrum: int = 0
    tolerance: float = 0.001
    sigma0_option: int = 0
    extend_low: bool = False
    output_options: tuple[int, int, int, int, int] = (1, 1, 1, 1, 1)
    maxwellian_temp: float = 0.0
    library_id: str = ""
    ranges: Sequence[tuple[int, int, int, int, int, int]] = ()


@dataclass(frozen=True, kw_only=True)
class Virgin(Operation[Pointwise, Product]):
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


# ---------------------------------------------------------------------------
# Multi-material / multi-output flow functions


def merge(
    inputs: Sequence[Union[Evaluation, Pointwise, Tape]],
    *,
    label: str = "",
    tape_number: int = 1,
    by_za: bool = False,
    requests: Sequence[tuple[int, int, int, int, int, int]] = (),
) -> Library:
    """Merge one or more ``Evaluation``, ``Pointwise``, or ``Tape`` objects into a ``Library`` in MAT/MF/MT order (MERGER).

    ``requests`` is an optional sequence of ``(mat1, mf1, mt1, mat2, mf2, mt2)``
    selection ranges (up to 100).
    """
    return _core.prepro_merge(
        list(inputs),
        label=label,
        tape_number=tape_number,
        by_za=by_za,
        requests=list(requests),
    )


def merge_pointwise(
    inputs: Sequence[Union[Pointwise, Evaluation, Tape]],
    *,
    label: str = "",
    tape_number: int = 1,
    by_za: bool = False,
    requests: Sequence[tuple[int, int, int, int, int, int]] = (),
) -> Pointwise:
    """Merge one or more ``Pointwise``, ``Evaluation``, or ``Tape`` objects into a single-material ``Pointwise`` (MERGER).

    Preserves the combined ``history`` and ``plots`` of all ``Pointwise`` inputs
    and appends the ``Merger`` record. Carries over the first ``Evaluation`` whose
    MAT matches the merged material (checking ``Pointwise.evaluation`` first, then
    direct ``Evaluation`` inputs), or ``None`` if no matching evaluation is present.

    Raises ``DataError`` if the merged tape does not contain exactly one material.
    """
    return _core.prepro_merge_pointwise(
        list(inputs),
        label=label,
        tape_number=tape_number,
        by_za=by_za,
        requests=list(requests),
    )


@dataclass(frozen=True, kw_only=True)
class Mix:
    """The settings of ``rustjoy.prustpro.mix`` (MIXER)."""

    title: tuple[str, str] = ("MIXER composite material", "")
    za: int = 1
    mat: int = 9999
    mf: int = 3
    mt: int = 1
    by_atoms: bool = True


def mix(
    parts: Sequence[tuple[Pointwise, int, float]],
    settings: Mix = Mix(),
) -> Pointwise:
    """Mix cross sections from one or more ``Pointwise`` materials (MIXER):
    ``parts`` is a sequence of ``(data, mt, density)`` tuples."""
    return _core.prepro_mix(list(parts), _plain(settings))


def sixpak(
    data: Union[Pointwise, Tape],
    *,
    ranges: Sequence[tuple[int, int, int, int]] = (),
) -> dict[str, Any]:
    """Translate MF=6 double-differential data into MF=3, 4, 5, 9, 12, 14, 15 (SIXPAK).

    Accepts either a ``Pointwise`` object or a raw ``Tape``.
    """
    if isinstance(data, Tape):
        return _core.prepro_sixpak(data, ranges=list(ranges))
    return _core.sixpak(data, ranges=list(ranges))


def linearize_mf9(
    data: Union[Pointwise, Tape],
    *,
    tolerance: float = 1.0e-2,
    minimum_cross_section: float = 1.0e-30,
    keep_evaluated: bool = True,
    add_comments: bool = True,
) -> Optional[Tape]:
    """Extract MF=9 via ``SIXPAK`` and linearize it via ``LINEAR`` (returns ``None`` if no MF=9 was produced)."""
    mf9 = sixpak(data)["mf9"]
    if mf9 is None or not mf9.materials():
        return None
    return linear(
        mf9,
        tolerance=tolerance,
        minimum_cross_section=minimum_cross_section,
        keep_evaluated=keep_evaluated,
        add_comments=add_comments,
    )
