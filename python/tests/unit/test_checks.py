"""Unit tests of the order checks: a pipeline is checked against the data
before the first module runs. The data is a small fake tape, so no module
could run on it; ``check()`` runs none."""

from __future__ import annotations

import pytest
from fake_tapes import H2, PHOTON, THERMAL_SCATTERING

from rustjoy import (
    Broaden,
    GasProduction,
    GroupAverage,
    Heating,
    PhotonGroupAverage,
    PipelineError,
    Pointwise,
    ProbabilityTables,
    Reconstruct,
    Thermal,
    Unresolved,
)


def pointwise(*temperatures: float, sections: tuple[tuple[int, int], ...] = ((3, 1), (3, 2))) -> Pointwise:
    """Fake pointwise data of H-2, with its evaluation."""
    p = H2.but(temperatures=temperatures, sections=sections).pointwise()
    return p.with_evaluation(H2.evaluation())


def refused(pipeline: object, data: object) -> tuple[int, str]:
    with pytest.raises(PipelineError) as info:
        pipeline.check(data)  # type: ignore[attr-defined]
    assert info.value.position is not None
    return info.value.position, str(info.value)


def test_a_good_order_gives_no_warning() -> None:
    p = Reconstruct() | Broaden(temperatures=[300.0]) | Unresolved() | Heating() | GasProduction()
    assert p.check(H2.evaluation()) == []


def test_reconstruct_needs_cross_sections() -> None:
    e = H2.but(sections=((2, 151),)).evaluation()
    assert "no cross sections" in refused(Reconstruct(), e)[1]


def test_reconstruct_refuses_a_scattering_law() -> None:
    law = H2.but(nsub=THERMAL_SCATTERING, sections=((7, 4),)).evaluation()
    assert "Thermal(law=...)" in refused(Reconstruct(), law)[1]


def test_warnings_have_the_position() -> None:
    p = Reconstruct(tolerance=0.05) | Broaden(temperatures=[300.0])
    [(position, text)] = p.check(H2.evaluation())
    assert position == 1 and "large" in text


def test_the_input_must_be_the_kind_of_the_first_operation() -> None:
    position, text = refused(Reconstruct().pipeline(), pointwise(0.0))
    assert position == 1 and "needs Evaluation data, but the input is Pointwise data" in text


def test_broaden_comes_before_the_operations_that_need_the_temperature() -> None:
    position, text = refused(Heating() | Broaden(temperatures=[600.0]), pointwise(300.0))
    assert position == 2 and "Broaden must come before Heating" in text


def test_broaden_needs_one_temperature_and_cannot_go_down() -> None:
    assert "one temperature" in refused(Broaden(temperatures=[900.0]).pipeline(), pointwise(300.0, 600.0))[1]
    assert "go down" in refused(Broaden(temperatures=[300.0]).pipeline(), pointwise(600.0))[1]


def test_some_operations_are_done_once() -> None:
    for op in (Unresolved(), ProbabilityTables(), GasProduction()):
        position, text = refused(op | op, pointwise(300.0))
        assert position == 2 and "already done" in text


def test_heating_again_only_for_new_partial_kermas() -> None:
    assert "already done" in refused(Heating() | Heating(), pointwise(300.0))[1]
    assert (Heating() | Heating(kerma=["damage"])).check(pointwise(300.0)) == []
    assert "MT444" in refused(Heating(kerma=["damage"]) | Heating(kerma=["damage"]), pointwise(300.0))[1]


def test_operations_need_the_evaluation() -> None:
    bare = H2.but(temperatures=(300.0,)).pointwise()
    assert "with_evaluation" in refused(Heating().pipeline(), bare)[1]
    # Thermal (free gas) does not need it.
    assert Thermal().check(bare) == []


def test_a_temperature_must_be_on_the_data() -> None:
    assert "no temperature 600" in refused(Unresolved(temperatures=[600.0]).pipeline(), pointwise(300.0))[1]


def test_thermal_reaction_must_be_free() -> None:
    assert "MT221" in refused(Thermal() | Thermal(), pointwise(300.0))[1]
    assert (Thermal() | Thermal(reaction=230)).check(pointwise(300.0)) == []


def test_group_average_warns_on_data_at_0_k() -> None:
    [(position, text)] = GroupAverage(groups="lanl-30").check(pointwise(0.0))
    assert position == 1 and "0 K" in text
    assert GroupAverage(groups="lanl-30").check(pointwise(300.0)) == []


def test_photon_operations_need_photon_data() -> None:
    assert "photon data" in refused(PhotonGroupAverage(groups="csewg-94").pipeline(), pointwise(0.0))[1]
    assert "neutron" in refused(Heating().pipeline(), H2.but(nsub=PHOTON).pointwise())[1]
