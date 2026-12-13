"""Tests of the flow API of rustjoy: data types, steps joined with |,
checks, hooks and taps.

The steps must give the same tapes as the NJOY functions of
``rustjoy.njoy`` (and so the same tapes as the NJOY decks); the checks must
stop a pipeline that makes no sense before a module runs.
"""

from __future__ import annotations

import dataclasses
import hashlib
import io
import platform
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

import rustjoy as rj
from rustjoy import (
    Broaden,
    DataError,
    DtfEdit,
    DtfTables,
    Evaluation,
    FlowError,
    FormatError,
    GasProduction,
    GroupAverage,
    Groupwise,
    Heating,
    HookError,
    Library,
    PhotonGroupAverage,
    Pipeline,
    PipelineError,
    Pointwise,
    PowrLibrary,
    ProbabilityTables,
    Product,
    Reconstruct,
    SettingError,
    Tap,
    TableLayout,
    Thermal,
    ThermalFissionWeight,
    Unresolved,
    _core,
    hooks,
    njoy,
    steps,
)

HERE = Path(__file__).parent
EXAMPLES = HERE.parent.parent / "examples"
ENDF = EXAMPLES / "endf"

LINUX_X86_64 = platform.system() == "Linux" and platform.machine() in ("x86_64", "AMD64")


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def same(a: njoy.Tape, b: njoy.Tape) -> bool:
    return a.to_bytes() == b.to_bytes()


@pytest.fixture(scope="module")
def h2() -> Evaluation:
    return Evaluation.from_file(ENDF / "n-001_H_002-ENDF8.0.endf")


@pytest.fixture(scope="module")
def sn119() -> Evaluation:
    return Evaluation.from_file(ENDF / "n-050_Sn_119-ENDF8.0.endf")


@pytest.fixture(scope="module")
def zrh_law() -> Evaluation:
    return Evaluation.from_file(EXAMPLES / "zrh-thermr" / "tape30")


@pytest.fixture(scope="module")
def h2_0k(h2: Evaluation) -> Pointwise:
    return h2 | Reconstruct()


@pytest.fixture(scope="module")
def h2_296(h2_0k: Pointwise) -> Pointwise:
    return h2_0k | Broaden(temperatures=[296.0])


@pytest.fixture(scope="module")
def h2_gw(h2_296: Pointwise) -> Groupwise:
    return h2_296 | GroupAverage(groups="lanl-30")


# ---------------------------------------------------------------------------
# Data and formats


def test_evaluation_from_file_and_bytes(h2: Evaluation, tmp_path: Path) -> None:
    assert h2.name == "H2"
    assert h2.mat == 128
    assert h2.za == 1002.0
    assert h2.kind == "neutron"
    assert h2.isomer == 0
    assert (1, 451) in h2.sections
    assert repr(h2) == "<Evaluation H2 (neutron)>"
    assert Evaluation.from_bytes(h2.to_bytes()).to_bytes() == h2.to_bytes()
    h2.to_file(tmp_path / "h2.endf")
    assert Evaluation.from_file(str(tmp_path / "h2.endf")).to_bytes() == h2.to_bytes()


def test_an_evaluation_needs_one_material(h2: Evaluation, sn119: Evaluation) -> None:
    two = Library.merge([h2, sn119]).to_bytes()
    with pytest.raises(DataError, match="2 materials"):
        Evaluation.from_bytes(two)
    with pytest.raises(OSError):
        Evaluation.from_file(EXAMPLES / "no-such-file")


def test_library(h2: Evaluation, sn119: Evaluation) -> None:
    lib = Library.merge([h2, sn119])
    assert len(lib) == 2
    assert lib.names == ["H2", "Sn119"]
    assert lib["sn119"].name == "Sn119"
    assert lib[128].name == "H2"
    assert "H2" in lib and 5046 in lib and "U235" not in lib
    assert lib.at(1).name == "Sn119"
    assert [e.name for e in lib] == ["H2", "Sn119"]
    with pytest.raises(KeyError):
        lib["U235"]
    with pytest.raises(KeyError):
        lib[9228]
    with pytest.raises(IndexError):
        lib.at(2)
    assert Library.from_bytes(lib.to_bytes()).names == ["H2", "Sn119"]
    # One MAT at two temperatures is not a library of evaluations.
    two = h2 | Reconstruct() | Broaden(temperatures=[296.0, 600.0])
    with pytest.raises(DataError, match="MAT 128 has 2 blocks"):
        Library.from_bytes(two.tape.to_bytes())
    # Reconstruct takes one evaluation: a library is not the input.
    with pytest.raises(TypeError, match="one material"):
        lib | Reconstruct()  # type: ignore[operator]


def test_formats(h2: Evaluation, h2_296: Pointwise, tmp_path: Path) -> None:
    assert rj.formats() == ["njoy-binary", "endf"]
    binary = h2_296.to_bytes("njoy-binary")
    assert binary == h2_296.tape.to_bytes()
    assert binary != h2_296.to_bytes()
    assert Pointwise.from_bytes(binary, "njoy-binary").to_bytes() == h2_296.to_bytes()
    # Found from the bytes when no format is given.
    assert Pointwise.from_bytes(binary).to_bytes() == h2_296.to_bytes()
    h2_296.to_file(tmp_path / "h2.bin", "njoy-binary")
    assert Pointwise.from_file(tmp_path / "h2.bin").temperatures == [296.0]
    # A binary tape in a file with a text extension is read as binary.
    (tmp_path / "h2-binary.pendf").write_bytes(binary)
    p = Pointwise.from_file(tmp_path / "h2-binary.pendf")
    assert p.tape.mode == "binary" and p.to_bytes() == h2_296.to_bytes()
    with pytest.raises(FormatError, match="gnds"):
        h2.to_bytes("gnds")
    with pytest.raises(DataError, match="no material"):
        Evaluation.from_bytes(b"not an endf file")


def test_processed_data(h2_296: Pointwise, h2: Evaluation) -> None:
    assert h2_296.temperatures == [296.0]
    assert [r.step for r in h2_296.history] == ["Reconstruct(tolerance 0.001)", "Broaden(296 K)"]
    assert "broadr" in h2_296.terminal
    assert "reconr" in h2_296.log and "broadr" in h2_296.log
    assert h2_296.plots == []
    assert h2_296.evaluation is not None and h2_296.evaluation.to_bytes() == h2.to_bytes()
    assert repr(h2_296) == "<Pointwise H2 at 296 K>"
    assert "Broaden" in repr(h2_296.history[1])


def test_groupwise_and_product(h2_gw: Groupwise) -> None:
    assert h2_gw.pointwise is not None and h2_gw.pointwise.temperatures == [296.0]
    prod = h2_gw | DtfTables.claw(tables=5, groups=30)
    assert isinstance(prod, Product)
    assert prod.what == "dtf"
    assert prod.to_bytes() == prod.tape.to_bytes()
    assert len(prod.history) == 4


# ---------------------------------------------------------------------------
# The same tapes as the NJOY functions


def test_nis_pipeline_gives_the_nis_checksums(sn119: Evaluation) -> None:
    sums = {}
    for line in (HERE / "nis_sn119.sha256").read_text().splitlines():
        if line and not line.startswith("#"):
            digest, name = line.split()
            sums[name] = digest
    first = Heating(
        kerma=["elastic", "nonelastic", "inelastic", "fission", "disappearance", "proton", "alpha"],
        local_photons=True,
        plot=True,
        listing="checks",
    )
    second = Heating(
        kerma=["photon", "kinematic", "damage", "elastic-damage", "inelastic-damage", "disappearance-damage"],
        local_photons=True,
        plot=True,
        listing="checks",
    )
    a = sn119 | Reconstruct(label="pendf for material 5046") | Broaden(temperatures=[293.6]) | Unresolved() | first
    b = a | second | GasProduction()
    if LINUX_X86_64:
        assert sha256(b.tape.to_bytes()) == sums["tape29"]
        assert sha256(b.to_bytes()) == sums["tape35"]
        assert sha256(a.plot("heating").to_bytes()) == sums["tape30"]  # type: ignore[union-attr]
        assert sha256(b.plot("heating").to_bytes()) == sums["tape33"]  # type: ignore[union-attr]
    assert [name for name, _ in b.plots] == ["heating", "heating"]
    assert b.plot("no-such-plot") is None
    names = [r.step.split("(")[0] for r in b.history]
    assert names == ["Reconstruct", "Broaden", "Unresolved", "Heating", "Heating", "GasProduction"]


def test_steps_give_the_same_tapes_as_the_njoy_functions(
    h2: Evaluation, h2_0k: Pointwise, h2_296: Pointwise, h2_gw: Groupwise
) -> None:
    e = h2.tape
    r = njoy.reconr(e, mat=128, err=0.001)
    assert same(h2_0k.tape, r)
    b = njoy.broadr(e, r, mat=128, temperatures=[296.0], errthn=0.001)
    assert same(h2_296.tape, b)
    u = njoy.unresr(e, b, mat=128, temperatures=[296.0], sigma_zeros=[1e10])
    assert same((h2_296 | Unresolved()).tape, u)
    t = njoy.thermr(None, b, mat=128, temperatures=[296.0], nbin=8, iinc=1, mtref=221, tol=0.001, emax=4.0)
    assert same((h2_296 | Thermal()).tape, t)
    h = njoy.heatr(e, b, mat=128)
    assert same((h2_296 | Heating()).tape, h)
    g = njoy.gaspr(e, b)
    assert same((h2_296 | GasProduction()).tape, g)
    gr = njoy.groupr(
        e, b, mat=128, ign=3, igg=0, iwt=3, lord=3, temperatures=[296.0], sigma_zeros=[1e10],
        reactions=[(3, None, ""), (6, None, "")],
    )
    assert same(h2_gw.tape, gr)


def test_thermal_with_a_law(zrh_law: Evaluation) -> None:
    zr = Evaluation.from_file(EXAMPLES / "zrh-thermr" / "tape20")
    pendf = zr | Reconstruct(label="reconr/pendf tape for 4025") | Broaden(temperatures=[296.0])
    step = Thermal(law=zrh_law, reaction=227, angle_bins=20, elastic=False, layout="energy-angle-energy", atoms=1,
                   max_energy=1.00022)
    assert step.describe().endswith(", MT227)")
    p = pendf | step
    t = njoy.thermr(zrh_law.tape, pendf.tape, mat_thermal=58, mat=4025, nbin=20, temperatures=[296.0], iinc=2,
                    icoh=0, iform=0, natom=1, mtref=227, tol=0.001, emax=1.00022)
    assert same(p.tape, t)


def test_mix_and_resxs(h2_0k: Pointwise, h2_296: Pointwise, sn119: Evaluation) -> None:
    b10 = Evaluation.from_file(ENDF / "n-005_B_010-ENDF8.0.endf")
    b = b10 | Reconstruct()
    m = rj.mix([(h2_0k, 0.99), (b, 0.01)], rj.Mix(description="99% h-2 and 1% b-10"))
    assert m.mat == 9999
    assert m.evaluation is None
    t = njoy.mixr([h2_0k.tape, b.tape], materials=[(128, 0.99), (525, 0.01)], mts=[1, 2, 102], temperature=0.0,
                  mat=9999, za=0.0, awr=1.0, description="99% h-2 and 1% b-10")
    # NJOY MIXR writes a tape end record (6 words) in place of the tape
    # label, which MODER cannot read; mix writes a tape label (17 words).
    # The records after the label are the same. (A record has a 4-byte
    # length before and after it.)
    a, c = m.tape.to_bytes(), t.to_bytes()
    assert a[:4] == (156).to_bytes(4, "little") and c[:4] == (68).to_bytes(4, "little")
    assert a[4 + 156 + 4:] == c[4 + 68 + 4:]
    assert m.to_bytes().startswith(b" " * 66 + b"   1 0  0    0")
    with pytest.raises(DataError):
        rj.mix([(h2_296, 1.0), (b, 1.0)])
    with pytest.raises(SettingError):
        rj.mix([])
    p = sn119 | Reconstruct() | Broaden(temperatures=[293.6, 600.0])
    r = rj.resxs([("sn119", p)], rj.Resxs(min_energy=1.0, max_energy=1000.0, user="rustjoy"))
    assert r.what == "resxs"
    with pytest.raises(SettingError):
        rj.resxs([("too-long-name", p)], rj.Resxs(min_energy=1.0, max_energy=1000.0))
    with pytest.raises(SettingError):
        rj.resxs([("sn", p)], rj.Resxs(min_energy=1000.0, max_energy=1.0))
    with pytest.raises(SettingError, match="max_temperatures"):
        rj.resxs([("sn", p)], rj.Resxs(min_energy=1.0, max_energy=1000.0, max_temperatures=0))


def small_law(**kw: object) -> rj.ScatteringLaw:
    t = rj.ScatteringTemperature(
        temperature=296.0,
        spectrum_interval=0.005,
        spectrum=[0.0, 1.0, 2.0, 1.0, 0.5, 0.0],
        translational_weight=0.05,
        continuous_weight=0.95,
    )
    args: dict[str, object] = dict(
        mat=101, za=1001.0, mass_ratio=0.99917, free_cross_section=20.478, atoms=2,
        alpha=[0.01, 0.1, 1.0, 10.0], beta=[0.0, 0.5, 1.0, 2.0, 4.0], temperatures=[t], title="a small law",
        listing_level=0,
    )
    args.update(kw)
    return rj.ScatteringLaw(**args)  # type: ignore[arg-type]


def test_a_scattering_law(h2_296: Pointwise) -> None:
    law = rj.scattering_law(small_law())
    assert law.kind == "thermal-scattering"
    assert law.mat == 101
    assert Thermal(law=law, reaction=222).check(h2_296) == []
    with pytest.raises(SettingError, match="no alpha"):
        rj.scattering_law(small_law(alpha=[]))
    with pytest.raises(SettingError, match="more than 0"):
        rj.scattering_law(small_law(atoms=0))
    with pytest.raises(SettingError, match="no temperature"):
        rj.scattering_law(small_law(temperatures=[]))
    with pytest.raises(SettingError, match="1 to 9999"):
        rj.scattering_law(small_law(mat=0))
    with pytest.raises(SettingError, match="one entry for each temperature"):
        rj.scattering_law(small_law(secondary=rj.SecondaryScatterer(mass_ratio=15.85, free_cross_section=3.8)))
    with pytest.raises(SettingError, match="model"):
        rj.scattering_law(
            small_law(secondary=rj.SecondaryScatterer(model="solid", mass_ratio=15.85, free_cross_section=3.8))
        )
    free = rj.scattering_law(
        small_law(secondary=rj.SecondaryScatterer(model="free-gas", mass_ratio=15.85, free_cross_section=3.8))
    )
    assert free.to_bytes() != law.to_bytes()


def test_threads_do_not_change_the_result(h2: Evaluation) -> None:
    p = Reconstruct() | Broaden(temperatures=[296.0])
    a = p.run(h2, threads=1)
    b = p.run(h2, threads=4)
    assert same(a.tape, b.tape)


def test_a_pipeline_is_shared_between_python_threads(h2: Evaluation, h2_296: Pointwise) -> None:
    p = Reconstruct() | Broaden(temperatures=[296.0])
    with ThreadPoolExecutor(4) as pool:
        outs = list(pool.map(lambda _: p(h2, threads=1), range(4)))
    for o in outs:
        assert same(o.tape, h2_296.tape)


# ---------------------------------------------------------------------------
# Steps and settings


STEP_CLASSES = [
    steps.Reconstruct,
    steps.Unresolved,
    steps.ProbabilityTables,
    steps.Heating,
    steps.GasProduction,
    steps.Thermal,
    steps.FluxCalculator,
    steps.FastLibrary,
    steps.ThermalLibrary,
]


def lists(v: object) -> object:
    """``v`` with each tuple as a list."""
    if isinstance(v, (list, tuple)):
        return [lists(x) for x in v]
    if isinstance(v, dict):
        return {k: lists(x) for k, x in v.items()}
    return v


@pytest.mark.parametrize("cls", STEP_CLASSES + [steps.Broaden, steps.GroupAverage, steps.PhotonGroupAverage,
                                                steps.DtfTables, steps.PowrLibrary, rj.Mix, rj.Resxs,
                                                rj.ScatteringLaw, rj.ScatteringTemperature])
def test_python_defaults_are_the_rust_defaults(cls: type) -> None:
    rust = _core.default_settings(cls.__name__)
    py = {
        f.name: (rj.pipeline._plain(f.default) if f.default is not dataclasses.MISSING else None)
        for f in dataclasses.fields(cls)
        if f.default is not dataclasses.MISSING
    }
    assert lists(py) == lists(rust), cls.__name__


def test_steps_are_frozen_and_keyword_only() -> None:
    s = Broaden(temperatures=[296.0])
    with pytest.raises(dataclasses.FrozenInstanceError):
        s.tolerance = 0.1  # type: ignore[misc]
    with pytest.raises(TypeError):
        Broaden([296.0])  # type: ignore[call-arg]
    assert s.replace(tolerance=0.002).tolerance == 0.002
    assert s.tolerance == 0.001
    with pytest.raises(SettingError, match="increase"):
        s.replace(temperatures=[600.0, 300.0])


def test_names_and_descriptions(h2_296: Pointwise) -> None:
    assert Broaden(temperatures=[293.6, 600.0]).describe() == "Broaden(293.6, 600 K)"
    assert Heating(kerma=["damage"]).describe() == "Heating(damage)"
    # One name alone is a list of one, not a list of letters.
    assert Heating(kerma="damage").describe() == "Heating(damage)"
    assert GroupAverage(groups="VITAMIN_J_175").describe() == "GroupAverage(VITAMIN_J_175)"
    assert GroupAverage(groups=[1.0, 2.0, 3.0]).describe() == "GroupAverage(2 groups)"
    n = rj.names()
    assert "vitamin-j-175" in n["neutron_groups"]
    assert len(n["photon_groups"]) == 9
    assert "damage" in n["kerma"]
    assert "1/e" in n["weights"]
    assert h2_296.history[1].step == "Broaden(296 K)"


def test_other_setting_forms(h2_296: Pointwise) -> None:
    # Kerma as a name, "mt-N" or an int; weights as a name, numbers or a dataclass.
    assert Heating(kerma=["DAMAGE", "mt-450", 302]).describe() == "Heating(damage, mt-450, elastic)"
    w = ThermalFissionWeight(thermal_break=0.1, thermal_temperature=0.0253, fission_break=820e3,
                             fission_temperature=1.4e6)
    g = h2_296 | GroupAverage(groups="lanl-30", weight=w)
    assert g.temperatures == [296.0]
    tab = [0.0, 0.0, 0.0, 0.0, 1, 2, 2, 2, 1e-5, 1.0, 2e7, 1.0]
    assert (h2_296 | GroupAverage(groups="lanl-30", weight=tab)).temperatures == [296.0]
    assert (h2_296 | GroupAverage(groups="lanl-30", flux=steps.FluxCalculator(upper_energy=0.5))).name == "H2"


SETTING_CASES = [
    (lambda: Broaden(temperatures=[600.0, 300.0]), "increase"),
    (lambda: Broaden(temperatures=[]), "no temperature"),
    (lambda: Broaden(temperatures=[-1.0]), "0 K or more"),
    (lambda: Broaden(temperatures=[300.0], tolerance=0.0), "tolerance"),
    (lambda: Unresolved(sigma_zeros=[]), "no sigma zeros"),
    (lambda: Unresolved(sigma_zeros=[-1.0]), "positive"),
    (lambda: ProbabilityTables(bins=0), "bins"),
    (lambda: Heating(kerma=["damage", 444]), "twice"),
    (lambda: Heating(kerma=["heat"]), "heat"),
    (lambda: Heating(q_values=[(102, 1e8)]), "variable Q"),
    (lambda: Heating(listing="all"), "listing"),  # type: ignore[arg-type]
    (lambda: Thermal(reaction=300), "221 to 250"),
    (lambda: Thermal(inelastic="tabulated"), "needs a law"),
    (lambda: Thermal(inelastic="none"), "nothing to do"),
    (lambda: Thermal(layout="energy"), "layout"),  # type: ignore[arg-type]
    (lambda: GroupAverage(groups="no-such-groups"), "no-such-groups"),
    (lambda: GroupAverage(groups=[1.0, 1.0]), "increase"),
    (lambda: GroupAverage(groups="lanl-30", weight=[1.0]), "TAB1"),
    (lambda: GroupAverage(groups="lanl-30", weight="flat"), "flat"),  # type: ignore[arg-type]
    (lambda: GroupAverage(groups="lanl-30", reactions=[(16, None)]), "photon groups"),
    (lambda: PhotonGroupAverage(groups="csewg-240"), "csewg-240"),
    (lambda: DtfTables.claw(tables=0, groups=30), "1 or more"),
    (lambda: DtfTables(layout=None), "no neutron tables"),
    (lambda: DtfTables(layout=TableLayout(tables=5, groups=12, total_position=4, in_group_position=5, length=16,
                                          edit_names=["a", "b"])), "give 1 edit names"),
    (lambda: DtfTables(layout=TableLayout(tables=5, groups=12, total_position=4, in_group_position=5, length=16),
                       plot="all"), "plot"),  # type: ignore[arg-type]
]


@pytest.mark.parametrize("make,want", SETTING_CASES)
def test_settings_are_checked_when_the_step_is_made(make, want: str) -> None:  # type: ignore[no-untyped-def]
    with pytest.raises(SettingError, match=want) as info:
        make()
    assert isinstance(info.value, ValueError)
    assert isinstance(info.value, FlowError)


def test_settings_that_need_the_law(h2: Evaluation, zrh_law: Evaluation, h2_296: Pointwise) -> None:
    with pytest.raises(SettingError, match="thermal scattering"):
        h2_296 | Thermal(law=h2, reaction=222)
    with pytest.raises(SettingError, match="give the reaction"):
        h2_296 | Thermal(law=zrh_law)
    # The elastic data goes in the next MT: 251 is the mubar MT.
    with pytest.raises(SettingError, match="221 to 249"):
        Thermal(law=zrh_law, reaction=250, elastic=True)


def test_unknown_and_wrong_settings() -> None:
    # True is an int in Python; it is not MT1.
    with pytest.raises(TypeError, match="not a bool"):
        Heating(kerma=[True])
    with pytest.raises(TypeError):
        Broaden(temperatures=[296.0], temperature=1)  # type: ignore[call-arg]
    with pytest.raises(TypeError, match="unknown setting"):
        _core.check_settings("Broaden", {"temperatures": [296.0], "temp": 1})
    with pytest.raises(SettingError):
        _core.check_settings("NoSuchStep", {})
    with pytest.raises(TypeError):
        Broaden(temperatures="hot")  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# Order rules


def test_kinds_are_checked_when_steps_are_joined() -> None:
    p = Reconstruct() | GroupAverage(groups="lanl-30")
    assert isinstance(p, Pipeline)
    assert len(p) == 2
    assert p.input_kind == "Evaluation"
    assert p.output_kind == "Groupwise"
    with pytest.raises(PipelineError, match="DtfTables needs Groupwise data") as info:
        Reconstruct() | DtfTables.claw(tables=1, groups=30)  # type: ignore[operator]
    assert info.value.position == 2
    with pytest.raises(PipelineError, match="Broaden needs Pointwise data"):
        Reconstruct() | GroupAverage(groups="lanl-30") | Broaden(temperatures=[1.0])  # type: ignore[operator]
    # Pipelines join pipelines.
    q = Broaden(temperatures=[296.0]) | Unresolved()
    pq = Reconstruct() | q
    assert [s.describe().split("(")[0] for s in pq] == ["Reconstruct", "Broaden", "Unresolved"]
    with pytest.raises(PipelineError):
        p | q  # type: ignore[operator]


def test_the_input_must_be_the_kind_of_the_first_step(h2_0k: Pointwise) -> None:
    p = Reconstruct() | GroupAverage(groups="lanl-30")
    with pytest.raises(PipelineError, match="Reconstruct needs Evaluation data, but the input is Pointwise data"):
        p(h2_0k)  # type: ignore[arg-type]
    with pytest.raises(PipelineError):
        Reconstruct().run(h2_0k)  # type: ignore[arg-type]


def pipeline_error(p: object, data: object) -> tuple[int, str]:
    with pytest.raises(PipelineError) as info:
        data | p  # type: ignore[operator]
    assert info.value.position is not None
    return info.value.position, str(info.value)


def test_order_rules(h2: Evaluation, h2_0k: Pointwise, h2_296: Pointwise, sn119: Evaluation,
                     zrh_law: Evaluation) -> None:
    # Broaden must come before the steps that need the final temperatures.
    pos, m = pipeline_error(Broaden(temperatures=[296.0]) | Heating() | Broaden(temperatures=[600.0]), h2_0k)
    assert pos == 3 and "before Heating" in m
    pos, m = pipeline_error(Unresolved() | Broaden(temperatures=[600.0]), h2_296)
    assert pos == 2 and "before Unresolved" in m
    # Broaden needs one temperature, and cannot go down.
    two = h2_0k | Broaden(temperatures=[300.0, 600.0])
    assert "one temperature" in pipeline_error(Broaden(temperatures=[900.0]), two)[1]
    assert "cannot go down" in pipeline_error(Broaden(temperatures=[100.0]), h2_296)[1]
    assert (Broaden(temperatures=[296.0]) | Broaden(temperatures=[600.0])).check(h2_0k) == []
    # No step twice.
    for s, name in [
        (Unresolved() | Unresolved(), "Unresolved"),
        (ProbabilityTables() | ProbabilityTables(), "ProbabilityTables"),
        (Heating(kerma=["damage"]) | Heating(), "Heating"),
        (GasProduction() | GasProduction(), "GasProduction"),
    ]:
        pos, m = pipeline_error(s, h2_296)
        assert pos == 2 and f"{name} was already done" in m
    # The same reaction number twice.
    pos, m = pipeline_error(Thermal() | Thermal(), h2_296)
    assert pos == 2 and "MT221" in m
    # Temperatures that the data does not have.
    assert "no temperature 600" in pipeline_error(Unresolved(temperatures=[600.0]), h2_296)[1]
    assert "no temperature 0" in pipeline_error(GroupAverage(groups="lanl-30", temperatures=[0.0]), h2_296)[1]
    # Pointwise data without its evaluation.
    bare = Pointwise.from_bytes(h2_296.to_bytes())
    assert bare.evaluation is None
    assert "with_evaluation" in pipeline_error(Heating(), bare)[1]
    assert Thermal().check(bare) == []
    back = bare.with_evaluation(h2)
    assert Heating().check(back) == []
    with pytest.raises(FlowError):
        bare.with_evaluation(sn119)
    # A law is not an evaluation to reconstruct; photon steps need photon data.
    assert "Thermal(law" in pipeline_error(Reconstruct(), zrh_law)[1]
    assert "photon data" in pipeline_error(PhotonGroupAverage(groups="lanl-12"), h2_296)[1]
    # A tap does not change the state.
    pos, _ = pipeline_error(Heating() | Tap(function=print) | Heating(), h2_296)
    assert pos == 3


def test_check_runs_no_module(h2_0k: Pointwise, h2: Evaluation) -> None:
    w = GroupAverage(groups="lanl-30").check(h2_0k)
    assert len(w) == 1 and w[0][0] == 1 and "not broadened" in w[0][1]
    assert (Broaden(temperatures=[0.0]) | GroupAverage(groups="lanl-30")).check(h2_0k) == []
    assert len(Reconstruct(tolerance=0.05).check(h2)) == 1
    # Broaden after Reconstruct(temperature): a warning, unless the start
    # temperature is given.
    w = (Reconstruct(temperature=300.0) | Broaden(temperatures=[600.0])).check(h2)
    assert len(w) == 1 and w[0][0] == 2 and "start_temperature" in w[0][1]
    given = Broaden(temperatures=[600.0], start_temperature=300.0)
    assert (Reconstruct(temperature=300.0) | given).check(h2) == []
    with pytest.raises(PipelineError):
        (Heating() | Heating()).check(h2_0k)


def test_photon_data() -> None:
    t30 = Library.from_file(EXAMPLES / "photon-gaminr" / "tape30")
    h = t30[1]
    assert h.kind == "photon"
    for s in [
        Reconstruct() | Broaden(temperatures=[300.0]),
        Reconstruct() | Heating(),
        Reconstruct() | GroupAverage(groups="lanl-30"),
    ]:
        pos, m = pipeline_error(s, h)
        assert pos == 2 and "incident neutron" in m
    with pytest.raises(DataError, match=r"step 2 \(PhotonGroupAverage\(lanl-12\)\): the evaluation of H has no form"):
        h | (Reconstruct() | PhotonGroupAverage(groups="lanl-12"))
    t32 = Library.from_file(EXAMPLES / "photon-gaminr" / "tape32")
    # Found by the check, before RECONR runs.
    pos, m = pipeline_error(Reconstruct() | PhotonGroupAverage(groups="lanl-12", form_factors=t32[92]), h)
    assert pos == 2 and "the form factors are for U (MAT 92), not for MAT 1" in m
    g = h | Reconstruct() | PhotonGroupAverage(groups="lanl-12", form_factors=t32[1])
    assert g.kind == "photon" and g.name == "H"
    layout = TableLayout(tables=5, groups=12, total_position=4, in_group_position=5, length=16,
                         edit_names=["pheat"], edits=[DtfEdit(position=1, mt=621)])
    assert (g | DtfTables(layout=layout)).what == "dtf"
    assert "incident neutron" in pipeline_error(PowrLibrary.fast(), g)[1]


def test_powr(h2: Evaluation) -> None:
    pendf = h2 | (Reconstruct(tolerance=0.005) | Broaden(temperatures=[300.0], tolerance=0.005))
    fast = pendf | GroupAverage(groups="gam-i-68", legendre_order=1) | PowrLibrary.fast()
    assert fast.what == "powr"
    assert len(fast.history) == 4
    gw = pendf | GroupAverage(groups="laser-thermos-35", legendre_order=1)
    thermal = gw | PowrLibrary(library=rj.ThermalLibrary(transport_correction=True, inelastic_mt=2,
                                                          values=[.1, .2, .3, .4, .5, .6, .7, 0]))
    assert thermal.what == "powr" and len(thermal.to_bytes()) > 1000
    with pytest.raises(SettingError):
        PowrLibrary(library=rj.ThermalLibrary(values=[0.0] * 9))


# ---------------------------------------------------------------------------
# Hooks and taps


def test_hooks_see_each_step(h2: Evaluation) -> None:
    seen: list[tuple[str, int, int, str, object]] = []

    def hook(e: rj.StepEvent) -> None:
        if e.phase == "start":
            seen.append(("start", e.position, e.total, e.name, None))
        elif e.phase == "end":
            assert e.seconds is not None and e.seconds >= 0
            assert e.log
            seen.append(("end", e.position, e.total, e.name, type(e.output).__name__))

    p = Reconstruct() | Broaden(temperatures=[296.0]) | GroupAverage(groups="lanl-30")
    kept = p.run_all(h2, hooks=[hook])
    assert seen == [
        ("start", 1, 3, "Reconstruct", None),
        ("end", 1, 3, "Reconstruct", "Pointwise"),
        ("start", 2, 3, "Broaden", None),
        ("end", 2, 3, "Broaden", "Pointwise"),
        ("start", 3, 3, "GroupAverage", None),
        ("end", 3, 3, "GroupAverage", "Groupwise"),
    ]
    assert [type(k).__name__ for k in kept] == ["Pointwise", "Pointwise", "Groupwise"]


def test_progress_and_log_hooks(h2: Evaluation) -> None:
    out = io.StringIO()
    Reconstruct(tolerance=0.05).run(h2, hooks=[hooks.progress(out)])
    s = out.getvalue()
    assert s.startswith("[1/1] warning: Reconstruct(tolerance 0.05): the tolerance 0.05 is large"), s
    assert "[1/1] Reconstruct(tolerance 0.05) ... " in s
    log = io.StringIO()
    p = Reconstruct() | Broaden(temperatures=[296.0])
    p.run(h2, hooks=[hooks.log(log)])
    assert "==== [1/2] Reconstruct(tolerance 0.001) ====\n" in log.getvalue()
    assert "broadr" in log.getvalue()


def test_progress_to_stdout(h2: Evaluation, capsys: pytest.CaptureFixture[str]) -> None:
    Reconstruct().run(h2, hooks=[hooks.progress()])
    assert capsys.readouterr().out.startswith("[1/1] Reconstruct(tolerance 0.001) ... ")


def test_write_each(h2: Evaluation, h2_296: Pointwise, h2_0k: Pointwise, tmp_path: Path) -> None:
    files = hooks.write_each(tmp_path / "out")
    p = Reconstruct() | Broaden(temperatures=[296.0]) | GroupAverage(groups="gam-i-68", legendre_order=1) \
        | PowrLibrary.fast()
    p.run(h2, hooks=[files])
    assert [f.name for f in files.written] == [
        "01-reconstruct.endf", "02-broaden.endf", "03-groupaverage.endf", "04-powrlibrary.powr",
    ]
    assert Pointwise.from_file(tmp_path / "out" / "02-broaden.endf").to_bytes() == h2_296.to_bytes()
    binary = hooks.write_each(tmp_path / "bin", format="njoy-binary")
    Reconstruct().run(h2, hooks=[binary])
    assert binary.written[0].name == "01-reconstruct.njoy-binary"
    assert binary.written[0].read_bytes() == h2_0k.tape.to_bytes()


def test_a_hook_error_stops_the_run(h2_0k: Pointwise) -> None:
    ended = []

    def record(e: rj.StepEvent) -> None:
        if e.phase == "end":
            ended.append(e.position)

    def fail(e: rj.StepEvent) -> None:
        if e.phase == "start" and e.position == 2:
            raise KeyboardInterrupt if False else RuntimeError("stop here")

    with pytest.raises(RuntimeError, match="stop here"):
        (Broaden(temperatures=[296.0]) | Heating()).run(h2_0k, hooks=[record, fail])
    assert ended == [1]


def test_taps(h2_0k: Pointwise, h2: Evaluation) -> None:
    seen = []
    tap: Tap[Pointwise] = Tap(function=lambda p: seen.append(p.temperatures), name="temperatures")
    p = Broaden(temperatures=[296.0]) | tap | Broaden(temperatures=[600.0])
    out = h2_0k | p
    assert seen == [[296.0]]
    assert out.temperatures == [600.0]
    kept = p.run_all(h2_0k)
    assert len(kept) == 3 and kept[0] is not None
    assert same(kept[0].tape, kept[1].tape)

    def bad(_: Pointwise) -> None:
        raise ValueError("bad data")

    with pytest.raises(ValueError, match="bad data"):
        h2_0k | Broaden(temperatures=[296.0]) | Tap(function=bad, name="check") | Heating()
    # A tap first, and a tap alone.
    first: Tap[Evaluation] = Tap(function=lambda e: None)
    assert (h2 | (first | Reconstruct())).temperatures == [0.0]
    assert (h2 | first) is not None


def test_a_tap_to_stdout(h2: Evaluation, capsys: pytest.CaptureFixture[str]) -> None:
    h2 | Reconstruct() | Tap[Pointwise](function=print) | Broaden(temperatures=[296.0])
    assert capsys.readouterr().out == "<Pointwise H2 at 0 K>\n"


def test_hooks_run_in_the_calling_thread(h2: Evaluation) -> None:
    threads = set()
    Reconstruct().run(h2, hooks=[lambda e: threads.add(threading.get_ident())], threads=4)
    assert threads == {threading.get_ident()}


def test_errors_carry_the_step(h2_296: Pointwise) -> None:
    try:
        h2_296 | (Heating() | Heating())
    except PipelineError as e:
        assert e.position == 2
        assert e.step == "Heating(total)"
        assert e.detail is not None
    else:
        raise AssertionError("no error")
    assert issubclass(HookError, FlowError)
    assert issubclass(rj.NjoyError, FlowError)


# ---------------------------------------------------------------------------
# Types: a type checker finds a wrong order before the code runs.

TYPED = """
from rustjoy import Evaluation, Pointwise, Groupwise, Product, Reconstruct, Broaden, GroupAverage, DtfTables, Tap
e = Evaluation.from_file("x.endf")
p: Pointwise = e | Reconstruct() | Broaden(temperatures=[296.0])
g: Groupwise = e | (Reconstruct() | GroupAverage(groups="lanl-30"))
d: Product = g | DtfTables.claw(tables=5, groups=30)
pipe = Reconstruct() | Broaden(temperatures=[296.0]) | Tap[Pointwise](function=print)
p2: Pointwise = pipe(e)
"""

WRONG = [
    "Reconstruct() | DtfTables.claw(tables=1, groups=30)",
    "Broaden(temperatures=[1.0]) | Reconstruct()",
    "e | Broaden(temperatures=[1.0])",
    "g | Broaden(temperatures=[1.0])",
    "x: Groupwise = e | Reconstruct()",
    "(Reconstruct() | Broaden(temperatures=[1.0]))(g)",
]


def test_a_type_checker_finds_wrong_orders(tmp_path: Path) -> None:
    api = pytest.importorskip("mypy.api")
    good = tmp_path / "good.py"
    good.write_text(TYPED)
    out, _, status = api.run(["--strict", "--no-incremental", str(good)])
    assert status == 0, out
    for i, line in enumerate(WRONG):
        bad = tmp_path / f"bad{i}.py"
        bad.write_text(TYPED + line + "\n")
        out, _, status = api.run(["--strict", "--no-incremental", str(bad)])
        assert status == 1 and f"bad{i}.py:{TYPED.count(chr(10)) + 1}:" in out, (line, out)
