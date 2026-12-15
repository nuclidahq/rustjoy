from typing import Any, Optional, Sequence
from .errors import PreproError as PreproError
from .njoy import Tape as Tape

def run_program(program: str, files: dict[str, bytes]) -> dict[str, Any]: ...
def endf2c(endf: Tape) -> Tape: ...
def activate(endf: Tape) -> Tape: ...
def dictin(endf: Tape) -> Tape: ...
def linear(
    endf: Tape,
    *,
    tolerance: float = 0.001,
    tolerance_table: Sequence[tuple[float, float]] = (),
    keep_evaluated: bool = True,
    add_comments: bool = True,
    monitor: bool = False,
    ranges: Sequence[tuple[int, int, int, int, int, int]] = (),
    by_za: bool = False,
) -> Tape: ...
def recent(
    endf: Tape,
    *,
    tolerance: float = 0.001,
    tolerance_table: Sequence[tuple[float, float]] = (),
    output_no_background: bool = True,
    make_non_negative: bool = True,
    edit_mode: int = 0,
    monitor: bool = False,
    ranges: Sequence[tuple[int, int]] = (),
    by_za: bool = False,
) -> Tape: ...
def sigma1(
    endf: Tape,
    *,
    temperature: float = 293.6,
    tolerance: float = 0.001,
    tolerance_table: Sequence[tuple[float, float]] = (),
    make_non_negative: bool = True,
    broaden_unresolved: bool = False,
    monitor: bool = False,
    ranges: Sequence[tuple[int, int]] = (),
    by_za: bool = False,
) -> Tape: ...
def legend(
    endf: Tape,
    *,
    tolerance: float = 0.001,
    max_cosines: int = 0,
    tabulated_mode: int = 1,
    legendre_mode: int = 1,
    negative_fix: int = 0,
    coef_tests: bool = False,
) -> Tape: ...
def fixup(
    endf: Tape,
    *,
    delete_reactions: bool = False,
    make_non_negative: bool = True,
    delete_out_of_order: bool = True,
    delete_duplicates: bool = True,
    check_order: bool = True,
    check_legal_mf_mt: bool = True,
    create_missing: bool = True,
    insert_points: bool = False,
    uniform_grid: bool = False,
    delete_zero_sections: bool = True,
    raw_input: Optional[str] = None,
) -> Tape: ...
def spectra(
    endf: Tape,
    *,
    tolerance: float = 0.001,
    tolerance_table: Sequence[tuple[float, float]] = (),
    min_spectrum: float = 0.0,
    keep_evaluated: bool = True,
    monitor: bool = False,
    ranges: Sequence[tuple[int, int, int, int, int, int]] = (),
    by_za: bool = False,
) -> Tape: ...
def sixpak(
    endf: Tape,
    *,
    ranges: Sequence[tuple[int, int, int, int]] = (),
) -> dict[str, Any]: ...
def groupie(
    endf: Tape,
    *,
    group_structure: int = -11,
    band_method: int = 2,
    weight_spectrum: int = 0,
    tolerance: float = 0.001,
    sigma0_option: int = 0,
    extend_low: bool = False,
    by_za: bool = False,
    raw_input: Optional[str] = None,
) -> dict[str, Any]: ...
def virgin(
    endf: Tape,
    *,
    za_total: int = 0,
    mt_total: int = 1,
    density_total: float = 1.0,
    za_reaction: int = 0,
    mt_reaction: int = 0,
    density_reaction: float = 1.0,
    thicknesses: Sequence[float] = (1.0,),
    group_structure: int = -10,
    weight_spectrum: int = -1,
    temperature: float = 293.6,
    flux_norm: float = 1.0,
    spectrum_norm: float = 1.0,
    title: tuple[str, str] = ("VIRGIN calculation", ""),
    raw_input: Optional[str] = None,
) -> dict[str, Any]: ...
def merger(
    tapes: Sequence[Tape],
    *,
    label: str = "MERGED ENDF TAPE",
    tape_number: int = 1,
    by_za: bool = False,
) -> Tape: ...
def mixer(
    endf: Tape,
    *,
    components: Sequence[tuple[int, int, float]],
    za: int = 1,
    mat: int = 1,
    mf: int = 3,
    mt: int = 1,
    by_atoms: bool = True,
    title: tuple[str, str] = ("MIXER composite material", ""),
) -> Tape: ...
