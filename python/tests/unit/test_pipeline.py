"""Unit tests of ``|`` and ``Pipeline``: how operations join, the kinds of
data, and what a pipeline gives. No data and no NJOY module."""

from __future__ import annotations

import pytest

from rustjoy import (
    Broaden,
    DtfTables,
    GroupAverage,
    Heating,
    Pipeline,
    PipelineError,
    Pointwise,
    Reconstruct,
    Operation,
    Tap,
    Unresolved,
)


def test_kinds_are_checked_when_operations_are_joined() -> None:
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


def test_a_join_gives_a_new_pipeline() -> None:
    p = Reconstruct() | Broaden(temperatures=[300.0])
    q = p | Heating()
    assert len(p) == 2 and len(q) == 3
    assert q.operations[:2] == p.operations


def test_the_operations_keep_their_order() -> None:
    a, b, c = Reconstruct(), Broaden(temperatures=[300.0]), Heating()
    assert (a | b | c).operations == (a, b, c)
    assert (a | (b | c)).operations == (a, b, c)
    assert list(a | b | c) == [a, b, c]


def test_one_operation_is_a_pipeline_of_one() -> None:
    p = Heating().pipeline()
    assert isinstance(p, Pipeline) and len(p) == 1
    assert p.input_kind == "Pointwise" and p.output_kind == "Pointwise"


def test_an_empty_pipeline_takes_any_kind() -> None:
    p: Pipeline[object, object] = Pipeline()
    assert len(p) == 0
    assert p.input_kind is None and p.output_kind is None


def test_repr_gives_each_operation() -> None:
    p = Reconstruct() | Broaden(temperatures=[293.6])
    assert repr(p) == "Pipeline(Reconstruct(tolerance 0.001) | Broaden(293.6 K))"


def test_only_operations_join() -> None:
    with pytest.raises(TypeError, match="takes operations"):
        Pipeline([Heating(), "Broaden"])  # type: ignore[list-item]


def test_a_tap_takes_any_kind() -> None:
    tap: Tap[Pointwise] = Tap(function=print, name="show")
    p = Reconstruct() | tap | Heating()
    assert p.output_kind == "Pointwise"
    assert tap.describe() == "Tap(show)"
    assert Tap(function=print).describe() == "Tap(print)"
    # A pipeline that starts with a tap takes the kind of its first real operation.
    first: Tap[Pointwise] = Tap(function=print)
    assert (first | Heating()).input_kind == "Pointwise"
    with pytest.raises(TypeError, match="needs a function"):
        Tap(function=42)  # type: ignore[arg-type]


def test_a_join_error_tells_the_position() -> None:
    with pytest.raises(PipelineError) as info:
        Reconstruct() | GroupAverage(groups="lanl-30") | Heating()  # type: ignore[operator]
    assert info.value.position == 3
    assert info.value.operation == "Heating(total)"
    assert info.value.detail is not None and "Heating needs Pointwise data" in info.value.detail


def test_operations_are_operations() -> None:
    assert isinstance(Heating(), Operation)
    assert isinstance(DtfTables.claw(tables=1, groups=30), Operation)
    assert isinstance(Unresolved(), Operation)
