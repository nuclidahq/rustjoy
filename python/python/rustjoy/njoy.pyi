"""NJOY2016 modules (a Rust port) as functions with the NJOY names: tapes
in, tapes out (the API of rustjoy 0.3).

Each function returns new tapes and never changes its input tapes. A module
runs without the GIL, so threads can run modules at the same time. The
output is byte for byte the same as the rustjoy command (and NJOY2016).
An option that is None takes the NJOY default.
"""

from os import PathLike
from typing import Literal, Optional, Sequence, Tuple, TypedDict, Union, overload

Mode = Literal["text", "binary"]
_Path = Union[str, "PathLike[str]"]

from .errors import NjoyError as NjoyError

class Tape:
    @staticmethod
    def from_file(path: _Path, mode: Optional[Mode] = None) -> Tape: ...
    @staticmethod
    def from_bytes(data: bytes, mode: Optional[Mode] = None) -> Tape: ...
    def to_bytes(self) -> bytes: ...
    def to_file(self, path: _Path) -> None: ...
    @property
    def mode(self) -> Mode: ...
    @property
    def listing(self) -> Optional[str]:
        """The listing of the module run that made this tape."""
    @property
    def terminal(self) -> Optional[str]:
        """The terminal output of the module run that made this tape."""
    def materials(self) -> list[int]: ...
    def __len__(self) -> int: ...

def to_binary(tape: Tape, *, threads: Optional[int] = None) -> Tape: ...
def to_text(tape: Tape, *, threads: Optional[int] = None) -> Tape: ...
def select_materials(
    tapes: Sequence[Tape],
    materials: Sequence[Tuple[int, int]],
    *,
    kind: Literal["endf", "gendf", "covariance"] = "endf",
    label: str = "",
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape: ...
def reconr(
    endf: Tape,
    *,
    mat: int,
    err: float,
    label: str = "",
    tempr: Optional[float] = None,
    errmax: Optional[float] = None,
    errint: Optional[float] = None,
    cards: Sequence[str] = (),
    grid: Sequence[float] = (),
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape: ...
def broadr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    errthn: float,
    restart: bool = False,
    bootstrap: bool = False,
    temp1: Optional[float] = None,
    thnmax: Optional[float] = None,
    errmax: Optional[float] = None,
    errint: Optional[float] = None,
    threads: Optional[int] = None,
) -> Tape: ...
def unresr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    sigma_zeros: Sequence[float],
    print: bool = False,
    threads: Optional[int] = None,
) -> Tape: ...
@overload
def heatr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    partial_kermas: Sequence[int] = (),
    q_values: Sequence[Tuple[int, float]] = (),
    ntemp: int = 0,
    local: bool = False,
    iprint: int = 0,
    ed: Optional[float] = None,
    plot: Literal[False] = False,
    threads: Optional[int] = None,
) -> Tape: ...
@overload
def heatr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    partial_kermas: Sequence[int] = (),
    q_values: Sequence[Tuple[int, float]] = (),
    ntemp: int = 0,
    local: bool = False,
    iprint: int = 0,
    ed: Optional[float] = None,
    plot: Literal[True],
    threads: Optional[int] = None,
) -> Tuple[Tape, Tape]: ...
def gaspr(endf: Tape, pendf: Tape, *, threads: Optional[int] = None) -> Tape: ...
def thermr(
    thermal: Optional[Tape],
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    nbin: int,
    iinc: int,
    mtref: int,
    tol: float,
    emax: float,
    mat_thermal: int = 0,
    icoh: int = 0,
    iform: Optional[int] = None,
    natom: Optional[int] = None,
    iprint: int = 0,
    threads: Optional[int] = None,
) -> Tape:
    """thermal: the thermal scattering tape (MF7), or None for a free gas."""

def purr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    sigma_zeros: Sequence[float],
    nbin: int,
    nladr: int,
    iprint: int = 1,
    nunx: int = 0,
    threads: Optional[int] = None,
) -> Tape: ...

class _LeaprTempRequired(TypedDict):
    temperature: float
    """A negative value (not for the first temperature) uses the data of the
    temperature before it."""

class LeaprTemp(_LeaprTempRequired, total=False):
    """The data for one leapr temperature (0 or empty if not given)."""
    delta: float
    rho: Sequence[float]
    twt: float
    c: float
    tbeta: float
    oscillators: Sequence[Tuple[float, float]]
    """(energy in eV, weight)"""
    dka: float
    ska: Sequence[float]
    cfrac: float

class LeaprSecondary(TypedDict, total=False):
    b7: float
    aws: float
    sps: float
    mss: int
    temperatures: Sequence[LeaprTemp]
    """When b7 is 0: one for each temperature of the principal scatterer."""

def leapr(
    *,
    mat: int,
    za: float,
    awr: float,
    spr: float,
    npr: int,
    alpha: Sequence[float],
    beta: Sequence[float],
    temperatures: Sequence[LeaprTemp],
    title: str = "",
    iprint: int = 1,
    nphon: int = 100,
    isabt: int = 0,
    ilog: int = 0,
    smin: float = 1e-75,
    iel: int = 0,
    ncold: int = 0,
    nsk: int = 0,
    secondary: Optional[LeaprSecondary] = None,
    lat: int = 0,
    comments: Sequence[str] = (),
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """Returns the ENDF File 7 tape. LEAPR reads no tape."""

def mixr(
    tapes: Sequence[Tape],
    *,
    materials: Sequence[Tuple[int, float]],
    mts: Sequence[int],
    temperature: float,
    mat: int,
    za: float,
    awr: float,
    description: str = "",
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """materials: one (MAT, weight) for each tape, in order."""

def resxsr(
    tapes: Sequence[Tape],
    *,
    materials: Sequence[Tuple[str, int, int]],
    maxt: int,
    efirst: float,
    elast: float,
    eps: float,
    user: str = "",
    version: int = 0,
    text: Sequence[str] = (),
    threads: Optional[int] = None,
) -> Tape:
    """materials: (name, MAT, index in tapes). Returns a binary RESXS file."""

def gaminr(
    endf: Tape,
    pendf: Tape,
    *,
    materials: Sequence[int],
    igg: int,
    iwt: int,
    lord: int,
    title: str = "",
    iprint: int = 1,
    groups: Sequence[float] = (),
    weight: Sequence[float] = (),
    reactions: Sequence[Tuple[int, int, str]] = (),
    auto: bool = True,
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """Each material uses reactions (MF, MT, name); with auto=True all the
    standard reactions follow. Returns the GENDF tape."""

class GrouprFlux(TypedDict, total=False):
    fehi: float
    sigpot: float
    nflmax: int
    jsigz: int
    alpha2: float
    sam: float
    beta: float
    alpha3: float
    gamma: float

def groupr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    ign: int,
    igg: int,
    iwt: int,
    lord: int,
    temperatures: Sequence[float],
    sigma_zeros: Sequence[float],
    reactions: Sequence[Tuple[int, Optional[int], str]],
    title: str = "",
    iprint: int = 1,
    ismooth: int = 1,
    neutron_groups: Sequence[float] = (),
    gamma_groups: Sequence[float] = (),
    weight: Sequence[float] = (),
    flux: Optional[GrouprFlux] = None,
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """reactions: (MF, MT or None for all the reactions of MF, name), for
    each temperature. flux is needed when (and only when) iwt < 0; iwt 0 is
    not supported. Returns the GENDF tape."""

@overload
def dtfr(
    gendf: Tape,
    pendf: Optional[Tape],
    *,
    materials: Sequence[Tuple[str, int, int, float]],
    iprint: int = 0,
    ifilm: int = 0,
    iedit: int = 0,
    nlmax: int = 0,
    ng: int = 0,
    iptotl: int = 0,
    ipingp: int = 0,
    itabl: int = 0,
    nthrm: int = 0,
    mti: int = 0,
    mtc: int = 0,
    nlc: int = 0,
    edit_names: Sequence[str] = (),
    edits: Sequence[Tuple[int, int, int]] = (),
    nptabl: int = 0,
    ngp: int = 0,
    plot: Literal[False] = False,
    threads: Optional[int] = None,
) -> Tape:
    """materials: (name, MAT, sigma zero index, temperature); edits:
    (position, MT, multiplicity). Returns the output tape (text)."""
@overload
def dtfr(
    gendf: Tape,
    pendf: Optional[Tape],
    *,
    materials: Sequence[Tuple[str, int, int, float]],
    iprint: int = 0,
    ifilm: int = 0,
    iedit: int = 0,
    nlmax: int = 0,
    ng: int = 0,
    iptotl: int = 0,
    ipingp: int = 0,
    itabl: int = 0,
    nthrm: int = 0,
    mti: int = 0,
    mtc: int = 0,
    nlc: int = 0,
    edit_names: Sequence[str] = (),
    edits: Sequence[Tuple[int, int, int]] = (),
    nptabl: int = 0,
    ngp: int = 0,
    plot: Literal[True],
    threads: Optional[int] = None,
) -> Tuple[Tape, Tape]:
    """Returns (output tape, plot tape)."""

def matxsr(
    neutron: Optional[Tape] = None,
    *,
    particles: Sequence[Tuple[str, int]],
    data_types: Sequence[Tuple[str, str, str]],
    materials: Sequence[Union[Tuple[str, int], Tuple[str, int, Optional[int]]]],
    photoatomic: Optional[Tape] = None,
    proton: Optional[Tape] = None,
    deuteron: Optional[Tape] = None,
    triton: Optional[Tape] = None,
    he3: Optional[Tape] = None,
    alpha: Optional[Tape] = None,
    photonuclear: Optional[Tape] = None,
    version: int = 0,
    user: str = "",
    text: Sequence[str] = (),
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """neutron, proton, ..., photonuclear: GROUPR tapes; photoatomic: a GAMINR
    tape. particles: (name, number of groups). data_types: (name, input
    particle, output particle), with names from particles. materials: (name,
    MAT) or (name, MAT, MAT of the photoatomic data). As in NJOY, the numbers
    of groups are not compared with the tape, and the first particle gets the
    first group structure of the tape: put "n" before "g". Returns the MATXS
    file."""

def wimsr(
    gendf: Tape,
    *,
    mat: int,
    rdfid: float,
    glam: Sequence[float],
    iverw: int = 4,
    groups: Optional[Sequence[int]] = None,
    burnup: Union[None, Literal["suppress"], Tuple[float, Sequence[Tuple[int, float]]]] = None,
    ntemp: int = 0,
    nsigz: int = 0,
    sgref: float = 1e10,
    ires: int = 0,
    sigp: float = 0.0,
    mti: int = 0,
    mtc: int = 0,
    ip1opt: int = 1,
    inorf: int = 0,
    isof: int = 0,
    ifprod: int = 0,
    p1flx: Sequence[float] = (),
    iprint: int = 0,
    threads: Optional[int] = None,
) -> Tape:
    """glam: the Goldstein lambda of each resonance group. groups: (groups,
    fast groups, resonance groups) and, if wanted, the reference group; None
    is the 69 groups. burnup: None, "suppress", or (energy per fission,
    [(WIMS identifier, number), ...]) with the capture product, the decay
    product and the fission products. Returns the WIMS library file (text)."""

def ccccr(
    gendf: Tape,
    *,
    ngroup: int,
    isotopes: Sequence[Tuple[str, str, str, str, int, float]],
    isotxs: Optional[Sequence[Tuple[int, float, float, float, float, float, float]]] = None,
    brkoxs: Optional[Tuple[Union[int, Sequence[float]], Union[int, Sequence[float]]]] = None,
    dlayxs: bool = False,
    maxord: int = 0,
    ifopt: int = 1,
    chi: Union[
        None,
        Literal["flux", "none"],
        Tuple[Literal["input"], Sequence[float]],
        Tuple[Literal["matrix"], Sequence[int]],
    ] = None,
    nsblok: int = 1,
    maxup: int = 0,
    maxdn: Optional[int] = None,
    version: int = 0,
    user: str = "",
    title: str = "",
    print: bool = False,
    threads: Optional[int] = None,
) -> Tuple[Optional[Tape], Optional[Tape], Optional[Tape]]:
    """isotopes: (name, absolute name, source, identification, MAT, potential
    scattering cross section); the names have 6 characters. isotxs: for each
    isotope (class, atomic weight, energy per fission, energy per capture,
    temperature, potential scattering cross section, density). brkoxs:
    (temperatures, sigma zeros), each a list, or n for the first n on the
    tape. chi, nsblok, maxup and maxdn are for ISOTXS. chi: "flux" (or None)
    for a vector with the flux of the tape, "none", ("input", flux of each
    group) for a vector, or ("matrix", spectrum number of each group). maxdn:
    None is all the groups. Returns the binary files (ISOTXS, BRKOXS, DLAYXS);
    a file that was not asked for is None."""

class _PowrMat(TypedDict):
    mat: int

class PowrFast(_PowrMat, total=False):
    rtemp: float
    iff: int
    nsgz: int
    izref: int
    name: str
    fission_spectrum: str

class PowrThermal(_PowrMat, total=False):
    idtemp: int
    name: str
    itrc: int
    mti: int
    mtc: int
    values: Sequence[float]
    """Up to 8: xi, alpha, mubar, nu, kappa fission, kappa capture, lambda,
    sigma s."""

@overload
def powr(
    gendf: Tape,
    *,
    lib: Literal[1],
    materials: Sequence[PowrFast],
    iprint: int = 0,
    iclaps: int = 0,
    threads: Optional[int] = None,
) -> Tape: ...
@overload
def powr(
    gendf: Tape,
    *,
    lib: Literal[2],
    materials: Sequence[PowrThermal],
    iprint: int = 0,
    iclaps: int = 0,
    threads: Optional[int] = None,
) -> Tape: ...
@overload
def powr(
    gendf: Tape,
    *,
    lib: Literal[3],
    cards: str,
    iprint: int = 0,
    iclaps: int = 0,
    threads: Optional[int] = None,
) -> Tape:
    """cards: the deck cards after card 2 (they depend on the data on the
    tape). Returns the output tape (text)."""
def errorr(
    endf: Tape,
    pendf: Optional[Tape] = None,
    gendf: Optional[Tape] = None,
    covariances: Optional[Tape] = None,
    *,
    mat: int,
    ign: int = 1,
    iwt: int = 6,
    iprint: int = 1,
    irelco: int = 1,
    mprint: int = 0,
    tempin: float = 300.0,
    iread: int = 0,
    mfcov: int = 33,
    irespr: int = 1,
    legord: int = 1,
    ifissp: Optional[int] = None,
    efmean: Optional[float] = None,
    dap: Optional[float] = None,
    mts: Sequence[int] = (),
    ek: Sequence[float] = (),
    akxy: Sequence[Sequence[float]] = (),
    cross_material: Sequence[Tuple[int, int]] = (),
    neutron_groups: Sequence[float] = (),
    weight: Sequence[float] = (),
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """pendf (group cross sections computed) or gendf (read) must be given;
    gendf is needed for mfcov 31, 35 and 40 and for iread 2. covariances:
    an earlier errorr output tape, with the mode of output. iread 1 takes
    mts, ek (nek+1 bounds, or empty) and akxy (nmt rows of nmt values for
    each energy range); iread 2 takes cross_material, (material, MT) pairs.
    Returns the covariance tape."""
def covr(
    covariances: Tape,
    *,
    cases: Sequence[Sequence[int]],
    library: bool = False,
    matype: int = 3,
    hlibid: str = "",
    hdescr: str = "",
    plot: bool = True,
    icolor: int = 0,
    levels: Sequence[float] = (),
    epmin: float = 0.0,
    irelco: int = 1,
    noleg: int = 0,
    nstart: int = 1,
    ndiv: int = 1,
    threads: Optional[int] = None,
) -> Optional[Tape]:
    """covariances: an errorr output tape. cases: (mat, mt, mat1, mt1),
    values left out are 0 (all MTs of mat). library=True (matype 3
    covariances or 4 correlations, hlibid up to 6 and hdescr up to 21
    characters) returns the covariance library (text). Else returns the
    plot tape for viewr (text), or None with plot=False; levels are the
    correlation bounds for icolor=2 (1 to 9 values that increase)."""
class _PlotrDataRequired(TypedDict):
    iverf: int
    """0 GENDF, 1 to 6 ENDF version (ENDF and PENDF)."""
    tape: int
    """Index in tapes (0 is the first tape)."""
    mat: int
    mf: int
    mt: int
    """mt 0: all MTs of the file (auto mode)."""

class PlotrData(_PlotrDataRequired, total=False):
    temperature: float
    nth: int
    ntp: int
    nkh: int

class PlotrAxes(TypedDict, total=False):
    """Cards 3 to 7a, for a new set of axes (iplot 1 or -1)."""
    title1: str
    title2: str
    itype: int
    jtype: int
    igrid: int
    ileg: int
    xtag: float
    ytag: float
    x: Tuple[float, float, float]
    """(min, max, step)"""
    xlabel: str
    y: Tuple[float, float, float]
    ylabel: str
    r: Tuple[float, float, float]
    rlabel: str

class _PlotrCurveRequired(TypedDict):
    iplot: int

class PlotrCurve(_PlotrCurveRequired, total=False):
    """One curve: data from a tape, or points (each 2 to 6 values:
    x, y, dy-, dy+, dx-, dx+)."""
    iwcol: int
    factx: float
    facty: float
    window: Tuple[float, float, float, float, float]
    axes: PlotrAxes
    data: PlotrData
    second: PlotrData
    """The second curve of a percent or ratio plot (ntp 2 or 3)."""
    points: Sequence[Sequence[float]]
    icon: int
    isym: int
    idash: int
    iccol: int
    ithick: int
    ishade: int
    legend: str
    tag: Tuple[float, float, float]
    view: Tuple[float, float, float, float, float, float]
    """3D view (xv, yv, zv, x3, y3, z3)."""

def plotr(
    tapes: Sequence[Tape],
    *,
    curves: Sequence[PlotrCurve],
    lori: Optional[int] = None,
    istyle: Optional[int] = None,
    size: Optional[float] = None,
    ipcol: Optional[int] = None,
    threads: Optional[int] = None,
) -> Tape:
    """tapes: ENDF, PENDF or GENDF tapes (text or binary); a curve names
    its tape by index. The first curve has axes; points can not come first
    or after an auto (mt 0) curve. Returns the plot tape for viewr (text).
    Raises ValueError for a bad option."""
def viewr(plot: Tape, *, threads: Optional[int] = None) -> Tape:
    """plot: a plot tape (text) from covr or dtfr, or written by hand in
    the viewr plot-file format. Returns the PostScript tape (text)."""
def acer_fast(
    endf: Tape,
    pendf: Tape,
    gendf: Optional[Tape] = None,
    *,
    mat: int,
    temp: Optional[float] = None,
    newfor: Optional[int] = None,
    iopp: Optional[int] = None,
    ismooth: Optional[int] = None,
    thin: Optional[Sequence[Optional[float]]] = None,
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    izaopt: Optional[int] = None,
    iz_aw: Sequence[tuple[int, float]] = (),
    output: Mode = "text",
    threads: Optional[int] = None,
) -> tuple[Tape, Tape]:
    """Fast neutron or charged-particle ACE data. gendf: a GENDF tape with
    the photon production, or None. thin: up to 3 thinning values. An
    option that is None takes the NJOY default. Returns (ACE file in the
    mode of output, directory line)."""
def acer_thermal(
    pendf: Tape,
    *,
    mat: int,
    iza: Sequence[int],
    mti: int,
    temp: Optional[float] = None,
    tname: Optional[str] = None,
    nbint: int = 0,
    mte: int = 0,
    ielas: int = 0,
    nmix: Optional[int] = None,
    emax: Optional[float] = None,
    iwt: Optional[int] = None,
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    iz_aw: Sequence[tuple[int, float]] = (),
    output: Mode = "text",
    threads: Optional[int] = None,
) -> tuple[Tape, Tape]:
    """Thermal scattering ACE data from a PENDF tape made by thermr. iza:
    1 to 16 za values of the moderator components; tname: up to 6
    characters. Returns (ACE file, directory line)."""
def acer_dosimetry(
    endf: Tape,
    *,
    mat: int,
    temp: Optional[float] = None,
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    iz_aw: Sequence[tuple[int, float]] = (),
    output: Mode = "text",
    threads: Optional[int] = None,
) -> tuple[Tape, Tape]:
    """Dosimetry ACE data. Returns (ACE file, directory line)."""
def acer_photoatomic(
    photoatomic: Tape,
    relaxation: Optional[Tape] = None,
    *,
    mat: int,
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    iz_aw: Sequence[tuple[int, float]] = (),
    output: Mode = "text",
    threads: Optional[int] = None,
) -> tuple[Tape, Tape]:
    """Photoatomic ACE data. relaxation: the atomic relaxation tape (for
    fluorescence data), or None. Returns (ACE file, directory line)."""
def acer_photonuclear(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    izaopt: Optional[int] = None,
    iz_aw: Sequence[tuple[int, float]] = (),
    output: Mode = "text",
    threads: Optional[int] = None,
) -> tuple[Tape, Tape]:
    """Photonuclear ACE data from the ENDF tape and its PENDF tape.
    Returns (ACE file, directory line)."""
@overload
def acer_edit(
    ace: Tape,
    *,
    plot: Literal[False] = False,
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    iz_aw: Sequence[tuple[int, float]] = (),
    threads: Optional[int] = None,
) -> tuple[Tape, Tape]: ...
@overload
def acer_edit(
    ace: Tape,
    *,
    plot: Literal[True],
    hk: str = "",
    suff: Optional[float] = None,
    iprint: Optional[int] = None,
    mcnpx: bool = False,
    iz_aw: Sequence[tuple[int, float]] = (),
    threads: Optional[int] = None,
) -> tuple[Tape, Tape, Tape]:
    """Check, print and edit a text ACE file (a binary ACE file stops with
    a runtime error in NJOY2016, so it is refused). suff < 0, hk="" and no
    iz_aw keep the old values. Returns (ACE file, directory line), and the
    plot tape for viewr with plot=True."""
