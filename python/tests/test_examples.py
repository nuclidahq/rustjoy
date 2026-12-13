"""The examples of examples/ written with the steps, compared with NJOY2016.

Each test does the work of one NJOY input deck in examples/ with the steps
of ``rustjoy`` (``Evaluation | Reconstruct() | ...``). The modules that do
not have a step yet (ERRORR, COVR, PLOTR, VIEWR, ACER) run with the
functions of ``rustjoy.njoy`` on ``data.tape``. Then each file that the deck
writes is compared with the checksum of the NJOY2016 file in
examples/NAME/reference.txt: the text ENDF tapes byte for byte, and the
binary tapes with the bytes that NJOY2016 fills from uninitialised memory
masked (as tests/examples.rs does).

The reference files are from Linux x86-64, so the comparison runs there
only. On other platforms the steps still run.
"""

from __future__ import annotations

import hashlib
import platform
import re
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Literal, Union

import pytest

from rustjoy import (
    Broaden,
    DtfEdit,
    DtfTables,
    Evaluation,
    GasProduction,
    GroupAverage,
    Groupwise,
    Heating,
    Library,
    Mix,
    PhotonGroupAverage,
    Pointwise,
    ProbabilityTables,
    Product,
    Reconstruct,
    Resxs,
    ScatteringLaw,
    ScatteringTemperature,
    TableLayout,
    Thermal,
    Unresolved,
    mix,
    njoy,
    resxs,
    scattering_law,
)

if TYPE_CHECKING:
    from rustjoy.njoy import PlotrCurve, PlotrData

Mode = Literal["text", "binary"]

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parent.parent / "examples"
LINUX_X86_64 = platform.system() == "Linux" and platform.machine() in ("x86_64", "AMD64")

Output = Union[bytes, njoy.Tape, Evaluation, Pointwise, Groupwise, Product]


# ---------------------------------------------------------------------------
# The comparison


def reference(name: str) -> dict[str, str]:
    """The SHA-256 of each file in examples/NAME/reference.txt."""
    sums = {}
    for line in (EXAMPLES / name / "reference.txt").read_text().splitlines():
        parts = line.split()
        if len(parts) == 3 and not line.startswith("#"):
            sums[parts[2]] = parts[0]
    return sums


ACE_DATE = re.compile(rb"(?m)^(.{10}(?:...)?.{12} .{7}E.{3}   )\d\d/\d\d/\d\d$")


def text(x: Output) -> bytes:
    """A text tape: ENDF text for data, the bytes of a tape."""
    if isinstance(x, bytes):
        return x
    if isinstance(x, njoy.Tape):
        assert x.mode == "text"
        return x.to_bytes()
    return x.to_bytes()


def binary(x: Union[Evaluation, Pointwise, Groupwise, njoy.Tape]) -> bytes:
    """A binary (NJOY blocked binary) tape."""
    if isinstance(x, njoy.Tape):
        assert x.mode == "binary"
        return x.to_bytes()
    return x.to_bytes("njoy-binary")


def int_at(b: Union[bytes, bytearray], i: int) -> int:
    return int.from_bytes(b[i:i + 4], "little", signed=True)


def mask_binary(b: bytes) -> bytes:
    """Zero bytes 68..135 of the tape label and of each Hollerith card of
    MF1/MT451, as tests/common/mod.rs (mask_tape) does: NJOY2016 fills them
    from uninitialised memory."""
    out = bytearray(b)
    off, first, in_hol = 0, True, False
    while off + 4 <= len(out):
        n = int_at(out, off)
        d0 = off + 4
        if n < 0:
            break
        if n < 20 or d0 + 20 > len(out):
            first, in_hol = False, False
            off += 8 + n
            continue
        mf, mt, nb, nw = int_at(out, d0 + 4), int_at(out, d0 + 8), int_at(out, d0 + 12), int_at(out, d0 + 16)
        data = d0 + 20

        def zero(start: int) -> None:
            end = min(start + 136, len(out))
            for i in range(min(start + 68, end), end):
                out[i] = 0

        if first:
            if mf == 0 and mt == 0 and n == 20 + 136:
                zero(data)
                if nw != 17:
                    out[d0 + 16:d0 + 20] = bytes(4)
            first = False
        elif mf == 1 and mt == 451:
            # the cards follow the 6 words of the first record; each card is
            # 17 words (136 bytes)
            blocks = None
            if not in_hol and nw > 6 and (nw - 6) % 17 == 0 and n == 20 + 8 * nw:
                blocks = (data + 48, (nw - 6) // 17)
                in_hol = nb > 0
            elif in_hol and nw % 17 == 0:
                blocks = (data, nw // 17)
                in_hol = nb > 0
            if blocks is not None:
                for k in range(blocks[1]):
                    zero(blocks[0] + 136 * k)
        else:
            in_hol = False
        off += 8 + n
    return bytes(out)


def check(name: str, files: dict[str, bytes]) -> None:
    """The files have the NJOY2016 checksums of examples/NAME/reference.txt."""
    if not LINUX_X86_64:
        return
    sums = reference(name)
    bad = []
    for file, b in files.items():
        if b[:4] != b"" and len(b) >= 8 and int_at(b, 0) > 0 and int_at(b, 0) + 8 <= len(b) \
                and b[4 + int_at(b, 0):8 + int_at(b, 0)] == b[:4]:
            b = mask_binary(b)
        else:
            b = ACE_DATE.sub(rb"\1##/##/##", b)
        if hashlib.sha256(b).hexdigest() != sums[file]:
            bad.append(file)
    assert not bad, f"{name}: these files are not the NJOY2016 files: {', '.join(bad)}"


def example(name: str, file: str = "tape20") -> Evaluation:
    return Evaluation.from_file(EXAMPLES / name / file)


def tape(b: bytes) -> njoy.Tape:
    return njoy.Tape.from_bytes(b, "text")


def direct_text(data: Union[Pointwise, Groupwise], run: Callable[[Mode], njoy.Tape]) -> bytes:
    """The text tape of a module that writes text itself.

    When RECONR or MIXR write text, NJOY numbers the lines on from section
    to section; the steps (and MODER) start the numbers again in each
    section. The data is the same. So: the steps give the same binary tape
    as the NJOY function (``run("binary")``), and the text that the
    function writes is compared with NJOY2016.
    """
    assert data.tape.to_bytes() == run("binary").to_bytes()
    return run("text").to_bytes()


# ---------------------------------------------------------------------------
# One test for each deck


def test_every_example_has_a_test() -> None:
    decks = sorted(p.parent.name for p in EXAMPLES.glob("*/input"))
    tests = sorted(n[5:].replace("_", "-") for n in globals() if n.startswith("test_") and n[5:] in EXAMPLE_TESTS)
    assert decks == tests


def test_h2_reconr() -> None:
    e = example("h2-reconr")
    p = e | Reconstruct(label="reconstructed data")
    t100 = direct_text(p, lambda mode: njoy.reconr(e.tape, mat=128, err=0.001, label="reconstructed data",
                                                   output=mode))
    check("h2-reconr", {"tape100": t100})


def test_b10_gaspr() -> None:
    e = example("b10-gaspr")
    r = e | Reconstruct(label="  ")
    b = r | Broaden(temperatures=[293.6])
    g = b | GasProduction()
    # gaspr writes its result on tape22, over the reconr tape
    check("b10-gaspr", {"tape21": binary(e), "tape22": binary(g), "tape23": binary(b), "tape40": text(g)})


def test_b10_plotr() -> None:
    e = example("b10-plotr")
    r = e | Reconstruct(tolerance=0.01, label="pendf for b-10 plotr example")
    b = r | Broaden(temperatures=[600.0], tolerance=0.01)

    def data(tape: int, mf: int, mt: int, temperature: float = 0.0, nth: int = 0, ntp: int = 0) -> PlotrData:
        return {"iverf": 6, "tape": tape, "mat": 525, "mf": mf, "mt": mt, "temperature": temperature, "nth": nth,
                "ntp": ntp}

    curves: list[PlotrCurve] = [
        dict(iplot=1, axes=dict(title1="<b>-10 (n,alpha) and capture", title2="endf, 0 k and 600 k",
                                itype=4, jtype=0, igrid=2, ileg=1, x=(1e-5, 2e7, 1)),
             data=data(0, 3, 107), legend="endf"),
        dict(iplot=2, data=data(1, 3, 107, temperature=600), icon=0, isym=0, idash=1, iccol=3, legend="600 k"),
        dict(iplot=3, data=data(0, 3, 102), icon=0, isym=0, idash=2, iccol=1, legend="capture"),
        dict(iplot=1, axes=dict(title1="<b>-10 elastic", title2="600 k vs endf", itype=1, x=(1e5, 2e7, 5e6)),
             data=data(1, 3, 2, temperature=600, nth=1, ntp=3), second=data(0, 3, 2, temperature=0, nth=1, ntp=1)),
        dict(iplot=1, axes=dict(title1="<b>-10 elastic angular distribution", title2=" ", itype=-1, jtype=2,
                                y=(1e6, 2e7, 5e6)),
             data=data(0, 4, 2)),
    ]
    plot = njoy.plotr([tape(e.to_bytes()), tape(b.to_bytes())], curves=curves)
    ps = njoy.viewr(plot)
    check("b10-plotr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(b),
                        "tape31": text(plot), "tape32": text(ps)})


def fe_groups() -> list[float]:
    """The 141 group bounds of examples/fe-groupr/input."""
    lines = (EXAMPLES / "fe-groupr" / "input").read_text().splitlines()
    i = [line.strip() for line in lines].index("140 /")
    v: list[float] = []
    for line in lines[i + 1:]:
        v += [float(x) for x in line.replace("/", " ").split()]
        if line.rstrip().endswith("/"):
            break
    assert len(v) == 141
    return v


def test_fe_groupr() -> None:
    e = example("fe-groupr")
    r = e | Reconstruct(tolerance=0.1, label="PENDF for data from IRDF2")
    b = r | Broaden(temperatures=[300.0], tolerance=0.001, max_energy=6e7, max_tolerance=0.003,
                    start_temperature=293.6)
    group = GroupAverage(groups=fe_groups(), weight="constant", legendre_order=0, temperatures=[300.0],
                         title="Fe Reactions", detailed_listing=True, reactions=[(10, None)])
    g31 = b | group
    g32 = b | group.replace(reactions=[(40240510, 5), (40250540, 5), (40250560, 5), (40260530, 5)])
    check("fe-groupr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape31": text(g31),
                        "tape32": text(g32)})


def h2_pendf(name: str, label: str, tolerance: float, temperature: float) -> tuple[Evaluation, Pointwise,
                                                                                      Pointwise]:
    e = example(name)
    r = e | Reconstruct(tolerance=tolerance, label=label)
    return e, r, r | Broaden(temperatures=[temperature], tolerance=tolerance)


def test_h2_errorr() -> None:
    e, r, b = h2_pendf("h2-errorr", "pendf for h-2 errorr example", 0.01, 300.0)
    t24 = njoy.errorr(e.tape, b.tape, mat=128, ign=3, output="text")
    g = b | GroupAverage(groups="lanl-30", weight="fission-fusion", legendre_order=1,
                         title="h-2 30-group cross sections", detailed_listing=True, reactions=[(3, None)])
    t26 = njoy.errorr(e.tape, gendf=tape(g.to_bytes()), mat=128, ign=3, mprint=1, output="text")
    check("h2-errorr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(t24),
                        "tape25": text(g), "tape26": text(t26)})


def h2_covr_plots(t24: njoy.Tape) -> tuple[njoy.Tape, njoy.Tape]:
    t35 = njoy.covr(t24, cases=[(128, 1, 128, 1), (128, 2, 128, 2), (128, 2, 128, 102)], icolor=1)
    t36 = njoy.covr(t24, cases=[(128,)], icolor=2, levels=[0.05, 0.3, 0.7, 1.0], epmin=1e3)
    assert t35 is not None and t36 is not None
    return t35, t36


def test_h2_covr() -> None:
    e, r, b = h2_pendf("h2-covr", "pendf for h-2 covr example", 0.01, 300.0)
    t24 = njoy.errorr(e.tape, b.tape, mat=128, ign=3, output="text")
    t35, t36 = h2_covr_plots(t24)
    t26 = njoy.covr(t24, cases=[[128]], library=True, matype=4, hlibid="h2", hdescr="h-2 correlations")
    assert t26 is not None
    check("h2-covr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(t24),
                      "tape26": text(t26), "tape35": text(t35), "tape36": text(t36)})


def test_h2_viewr() -> None:
    e, r, b = h2_pendf("h2-viewr", "pendf for h-2 viewr example", 0.01, 300.0)
    t24 = njoy.errorr(e.tape, b.tape, mat=128, ign=3, output="text")
    t35, t36 = h2_covr_plots(t24)
    check("h2-viewr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(t24),
                       "tape35": text(t35), "tape36": text(t36), "tape37": text(njoy.viewr(t35))})
    # tape38 is not compared: NJOY VIEWR keeps the PostScript dash state
    # from its first run in the deck (tape37) and starts the second run
    # with it. Each viewr call here starts clean, so the plot is the same
    # but some dash commands are not.


def test_h2_acer() -> None:
    e, r, b = h2_pendf("h2-acer", "pendf tape for h-2 acer example", 0.001, 293.6)
    h = b | Heating(kerma=[302, 402, 444])
    g = h | GasProduction()
    ace, xsdir = njoy.acer_fast(njoy.to_binary(e.tape), g.tape, mat=128, temp=293.6, newfor=1, iopp=1, ismooth=1, iprint=1,
                                suff=0.10, hk="h-2 fast ace data at 293.6 k")
    ace2, xsdir2, plot = njoy.acer_edit(ace, plot=True, iprint=1, suff=-1, hk="h-2 acer check and plot tape")
    check("h2-acer", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(h),
                      "tape25": binary(g), "tape31": text(ace), "tape32": text(xsdir), "tape33": text(plot),
                      "tape34": text(ace2), "tape35": text(xsdir2), "tape36": text(njoy.viewr(plot))})


def test_sn119_heatr() -> None:
    e = example("sn119-heatr")
    r = e | Reconstruct(label="pendf tape for ENDF/B-VIII Sn122")
    b = r | Broaden(temperatures=[296.0])
    h = b | Heating(kerma=[302, 402, 443, 444], listing="long")
    check("sn119-heatr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(h),
                          "tape30": text(h)})


def test_sn119_purr() -> None:
    e = example("sn119-purr")
    r = e | Reconstruct(label="reconr/pendf tape for 5046")
    b = r | Broaden(temperatures=[293.6])
    p = b | ProbabilityTables(ladders=4)
    check("sn119-purr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(p),
                         "tape34": text(p)})


def test_pu241_unresr() -> None:
    e = example("pu241-unresr")
    r = e | Reconstruct(tolerance=0.02, label="pendf tape for pu-241 from endf/b-vi.3",
                        description=["94-pu-241 from endf/b-vi.3",
                                     "processed by the njoy nuclear data processing system",
                                     "see original endf/b-iv tape for details of evaluation"])
    b = r | Broaden(temperatures=[293.6, 900.0, 2100.0], tolerance=0.02, bootstrap=True)
    sigma_zeros = [1e10, 1e5, 1e4, 1000.0, 100.0, 10.0, 1.0]
    u = b | Unresolved(sigma_zeros=sigma_zeros, detailed_listing=True)
    h = u | Heating(kerma=[302, 318, 402])
    p = h | ProbabilityTables(sigma_zeros=sigma_zeros, ladders=4)
    check("pu241-unresr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(u),
                           "tape25": binary(h), "tape26": binary(p), "tape29": text(p)})


def test_sn119_resxsr() -> None:
    e = example("sn119-resxsr")
    r = e | Reconstruct(label="pendf tape for sn-119")
    t21 = direct_text(r, lambda mode: njoy.reconr(e.tape, mat=5046, err=0.001, label="pendf tape for sn-119",
                                                  output=mode))
    b = r | Broaden(temperatures=[293.6, 600.0])
    # The deck broadens the text tape21 (7 digits); the steps broaden the
    # binary data (all digits), so tape22 is not the same. The RESXS file
    # is made from the binary data in both cases ("resxsr 30 / ... 22", and
    # tape22 is binary in a deck that writes binary): compare the NJOY
    # function on the same data.
    t22 = njoy.broadr(e.tape, r.tape, mat=5046, temperatures=[293.6, 600.0], errthn=0.001)
    assert b.tape.to_bytes() == t22.to_bytes()
    # NJOY keeps the first 12 characters of the user name; the step refuses
    # a longer one
    x = resxs([("sn119", b)], Resxs(min_energy=1.0, max_energy=1000.0, user="rustjoy exam", version=1,
                                    text=["sn-119 from endf/b-viii.0"]))
    check("sn119-resxsr", {"tape21": t21})
    assert x.to_bytes() == njoy.resxsr([t22], materials=[("sn119", 5046, 0)], maxt=2, efirst=1, elast=1000,
                                       eps=0.001, user="rustjoy example", version=1,
                                       text=["sn-119 from endf/b-viii.0"]).to_bytes()


def test_zrh_thermr() -> None:
    zr = example("zrh-thermr")
    law = example("zrh-thermr", "tape30")
    r = zr | Reconstruct(label="reconr/pendf tape for 4025")
    b = r | Broaden(temperatures=[296.0])
    step = Thermal(law=law, reaction=227, angle_bins=20, elastic=False, layout="energy-angle-energy", atoms=1,
                   max_energy=1.00022, detailed_listing=True)
    t24 = b | step
    t25 = b | step.replace(layout="energy-energy-angle")
    check("zrh-thermr", {"tape21": binary(zr), "tape22": binary(r), "tape23": binary(b), "tape24": binary(t24),
                         "tape25": binary(t25), "tape31": binary(law), "tape34": text(t24), "tape35": text(t24)})


def test_mixr_h2_b10() -> None:
    e20, e30 = example("mixr-h2-b10"), example("mixr-h2-b10", "tape30")
    h2 = e20 | Reconstruct(label="pendf tape for h-2")
    b10 = e30 | Reconstruct(label="pendf tape for b-10")
    t21 = direct_text(h2, lambda mode: njoy.reconr(e20.tape, mat=128, err=0.001, label="pendf tape for h-2",
                                                   output=mode))
    t31 = direct_text(b10, lambda mode: njoy.reconr(e30.tape, mat=525, err=0.001, label="pendf tape for b-10",
                                                    output=mode))
    # The deck mixes the text tapes 21 and 31: read them back as the deck does
    parts = [(Pointwise.from_bytes(t21), 0.99), (Pointwise.from_bytes(t31), 0.01)]
    m = mix(parts, Mix(temperature=0.0, description="99% h-2 and 1% b-10 (atom fractions)"))
    check("mixr-h2-b10", {"tape21": t21, "tape31": t31, "tape40": text(m)})


def parah_law() -> ScatteringLaw:
    """The LEAPR input of examples/parah-leapr (the numbers are read from
    the deck)."""
    lines = (EXAMPLES / "parah-leapr" / "input").read_text().splitlines()
    start = [line.strip() for line in lines].index("59 105/") + 1
    first = next(i for i, line in enumerate(lines) if line.lstrip().startswith("' para-h"))
    tokens = iter(" ".join(lines[start:first]).replace("/", " / ").split())

    def values(n: int) -> list[float]:
        v = [float(next(tokens)) for _ in range(n)]
        assert next(tokens) == "/"
        return v

    alpha, beta = values(59), values(105)
    assert values(1) == [20] and values(2) == [0.00025, 48]
    rho = values(48)
    assert values(3) == [0.025, 40, 0.475] and values(1) == [0] and values(2) == [301, 0.05]
    ska = values(301)
    comments = []
    for line in lines[first:]:
        if line.strip() == "/":
            break
        comments.append(line.strip()[1:-2])
    t = ScatteringTemperature(temperature=20.0, spectrum_interval=0.00025, spectrum=rho, translational_weight=0.025,
                              diffusion_constant=40.0, continuous_weight=0.475, kappa_interval=0.05,
                              structure_factor=ska)
    return ScatteringLaw(mat=2, za=1001.0, mass_ratio=0.99917, free_cross_section=20.478, atoms=2, alpha=alpha,
                         beta=beta, temperatures=[t], title="para hydrogen at 20k", min_value=2e-38,
                         cold_hydrogen=2, listing_level=2, comments=comments)


def test_parah_leapr() -> None:
    law = scattering_law(parah_law())
    check("parah-leapr", {"tape20": text(law)})


def join(tapes: list[bytes]) -> bytes:
    """One text tape of the materials of text tapes: the tape label of the
    first, the materials of each, the tape end of the last (as a deck that
    does more than one material in one module run writes them)."""
    lines = [t.splitlines(keepends=True) for t in tapes]
    out = lines[0][:-1]
    for x in lines[1:-1]:
        out += x[1:-1]
    return b"".join(out + lines[-1][1:])


def test_photon_gaminr() -> None:
    """The deck does two materials in each module run. A step does one
    material, so the test joins the tapes of the two materials.

    GAMINR is the exception. NJOY keeps some local values (``gtflx``,
    ``gpanel``, ``gtff``) from one material to the next in a run, so the
    U-92 incoherent (MT504) values of the deck depend on the H-1 run before
    them (by about 0.4%). The port does the same. So the test has two links:
    the ``njoy.gaminr`` function with the two materials gives the NJOY2016
    tape33 (and DTFR on it gives tape34 and tape36), and each step gives the
    same tape as ``njoy.gaminr`` with that material alone. The one word that
    is not the same is the title word of MF1/MT451: NJOY writes leftover
    memory bytes there; the step writes zero.
    """
    lib = Library.from_file(EXAMPLES / "photon-gaminr" / "tape30")
    form_factors = Library.from_file(EXAMPLES / "photon-gaminr" / "tape32")
    label = "pendf tape for photon interaction cross sections from dlc7e"
    title = "12 group photon interaction library"
    pendf = []
    for mat, card in ((1, "1-hydrogen"), (92, "92-uranium")):
        p = lib[mat] | Reconstruct(label=label, description=[card])
        g = p | PhotonGroupAverage(groups="lanl-12", legendre_order=4, form_factors=form_factors[mat], title=title)
        alone = njoy.gaminr(form_factors[mat].tape, p.tape, materials=[mat], igg=3, iwt=3, lord=4, title=title,
                            output="text").to_bytes().splitlines(keepends=True)
        alone[3] = b" 0.000000+0" + alone[3][11:]
        assert text(g) == b"".join(alone)
        def reconr(mode: Mode, mat: int = mat, card: str = card) -> njoy.Tape:
            return njoy.reconr(lib[mat].tape, mat=mat, err=0.001, label=label, cards=[card], output=mode)

        pendf.append(direct_text(p, reconr))
    t31 = njoy.Tape.from_bytes(join(pendf))
    t33 = njoy.gaminr(form_factors.tape, t31, materials=[1, 92], igg=3, iwt=3, lord=4, title=title, output="text")
    t34, t36 = njoy.dtfr(t33, t31, materials=[("h", 1, 1, 0.0), ("u", 92, 1, 0.0)], iprint=1, ifilm=1, nlmax=5, ng=12,
                         iptotl=4, ipingp=5, itabl=16, edit_names=["pheat"], edits=[(1, 621, 1)], plot=True)
    check("photon-gaminr", {"tape31": t31.to_bytes(), "tape33": text(t33), "tape34": text(t34),
                            "tape36": text(t36)})


EXAMPLE_TESTS = {
    "h2_reconr", "b10_gaspr", "b10_plotr", "fe_groupr", "h2_errorr", "h2_covr", "h2_viewr", "h2_acer",
    "sn119_heatr", "sn119_purr", "pu241_unresr", "sn119_resxsr", "zrh_thermr", "mixr_h2_b10", "parah_leapr",
    "photon_gaminr",
}
