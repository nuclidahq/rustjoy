"""Unit tests of the settings of the operations: they are checked when an operation
is made, the Python defaults are the Rust defaults, and operations do not
change. No data and no NJOY module."""

from __future__ import annotations

import dataclasses

import pytest

import rustjoy as rj
from rustjoy import (
    Broaden,
    DtfTables,
    FlowError,
    GroupAverage,
    Heating,
    PhotonGroupAverage,
    ProbabilityTables,
    SettingError,
    TableLayout,
    Thermal,
    Unresolved,
    _core,
    operations,
)


OPERATION_CLASSES = [
    operations.Reconstruct,
    operations.Unresolved,
    operations.ProbabilityTables,
    operations.Heating,
    operations.GasProduction,
    operations.Thermal,
    operations.FluxCalculator,
    operations.FastLibrary,
    operations.ThermalLibrary,
]


def lists(v: object) -> object:
    """``v`` with each tuple as a list."""
    if isinstance(v, (list, tuple)):
        return [lists(x) for x in v]
    if isinstance(v, dict):
        return {k: lists(x) for k, x in v.items()}
    return v


@pytest.mark.parametrize("cls", OPERATION_CLASSES + [operations.Broaden, operations.GroupAverage, operations.PhotonGroupAverage,
                                                operations.DtfTables, operations.PowrLibrary, rj.Mix, rj.Resxs,
                                                rj.ScatteringLaw, rj.ScatteringTemperature])
def test_python_defaults_are_the_rust_defaults(cls: type) -> None:
    rust = _core.default_settings(cls.__name__)
    py = {
        f.name: (rj.pipeline._plain(f.default) if f.default is not dataclasses.MISSING else None)
        for f in dataclasses.fields(cls)
        if f.default is not dataclasses.MISSING
    }
    assert lists(py) == lists(rust), cls.__name__


def test_operations_are_frozen_and_keyword_only() -> None:
    s = Broaden(temperatures=[296.0])
    with pytest.raises(dataclasses.FrozenInstanceError):
        s.tolerance = 0.1  # type: ignore[misc]
    with pytest.raises(TypeError):
        Broaden([296.0])  # type: ignore[call-arg]
    assert s.replace(tolerance=0.002).tolerance == 0.002
    assert s.tolerance == 0.001
    with pytest.raises(SettingError, match="increase"):
        s.replace(temperatures=[600.0, 300.0])


def test_names_and_descriptions() -> None:
    assert Broaden(temperatures=[293.6, 600.0]).describe() == "Broaden(293.6, 600 K)"
    assert Heating(kerma=["damage"]).describe() == "Heating(damage)"
    # One name alone is a list of one, not a list of letters.
    assert Heating(kerma="damage").describe() == "Heating(damage)"
    assert Heating(kerma=["DAMAGE", "mt-450", 302]).describe() == "Heating(damage, mt-450, elastic)"
    assert GroupAverage(groups="VITAMIN_J_175").describe() == "GroupAverage(VITAMIN_J_175)"
    assert GroupAverage(groups=[1.0, 2.0, 3.0]).describe() == "GroupAverage(2 groups)"
    n = rj.names()
    assert "vitamin-j-175" in n["neutron_groups"]
    assert len(n["photon_groups"]) == 9
    assert "damage" in n["kerma"]
    assert "1/e" in n["weights"]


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
def test_settings_are_checked_when_the_operation_is_made(make, want: str) -> None:  # type: ignore[no-untyped-def]
    with pytest.raises(SettingError, match=want) as info:
        make()
    assert isinstance(info.value, ValueError)
    assert isinstance(info.value, FlowError)


def test_unknown_and_wrong_settings() -> None:
    # True is an int in Python; it is not MT1.
    with pytest.raises(TypeError, match="not a bool"):
        Heating(kerma=[True])
    with pytest.raises(TypeError):
        Broaden(temperatures=[296.0], temperature=1)  # type: ignore[call-arg]
    with pytest.raises(TypeError, match="unknown setting"):
        _core.check_settings("Broaden", {"temperatures": [296.0], "temp": 1})
    with pytest.raises(SettingError):
        _core.check_settings("NoSuchOperation", {})
    with pytest.raises(TypeError):
        Broaden(temperatures="hot")  # type: ignore[arg-type]
