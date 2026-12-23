"""Unit tests of hooks and taps. The pipelines here have taps only, so no
NJOY module runs; the data is a small fake tape."""

from __future__ import annotations

import io
from pathlib import Path
from typing import Any

import pytest
from fake_tapes import H2

import rustjoy as rj
from rustjoy import HookError, Pointwise, Tap, hooks


def data() -> Pointwise:
    return H2.but(temperatures=(300.0,)).pointwise()


def tap(name: str, seen: list[str]) -> Tap[Pointwise]:
    return Tap(function=lambda p: seen.append(f"{name}: {p.name} at {p.temperatures}"), name=name)


def test_a_tap_sees_the_data_and_gives_it_on() -> None:
    seen: list[str] = []
    out = data() | (tap("a", seen) | tap("b", seen))
    assert seen == ["a: H2 at [300.0]", "b: H2 at [300.0]"]
    assert out.to_bytes() == data().to_bytes()


def test_a_tap_alone_runs_with_call_and_with_or() -> None:
    seen: list[str] = []
    t = tap("a", seen)
    t(data())
    data() | t
    t.run(data())
    assert len(seen) == 3


def test_hooks_get_start_and_end_of_each_operation() -> None:
    events: list[tuple[str, int, int, str]] = []

    def hook(e: rj.OperationEvent) -> None:
        events.append((e.phase, e.position, e.total, e.name))
        if e.phase == "end":
            assert e.output is not None and e.seconds is not None and e.seconds >= 0
        else:
            assert e.output is None

    (tap("a", []) | tap("b", [])).run(data(), hooks=[hook])
    assert events == [("start", 1, 2, "Tap"), ("end", 1, 2, "Tap"), ("start", 2, 2, "Tap"), ("end", 2, 2, "Tap")]


def test_run_all_keeps_the_output_of_each_operation() -> None:
    kept = (tap("a", []) | tap("b", [])).run_all(data())
    assert [type(k).__name__ for k in kept] == ["Pointwise", "Pointwise"]


def test_an_error_in_a_tap_stops_the_run() -> None:
    seen: list[str] = []

    def bad(_: Pointwise) -> None:
        raise ValueError("bad data")

    with pytest.raises(ValueError, match="bad data"):
        data() | (Tap(function=bad, name="check") | tap("after", seen))
    assert seen == []


def test_an_error_in_a_hook_stops_the_run() -> None:
    seen: list[str] = []

    def fail(e: rj.OperationEvent) -> None:
        if e.phase == "start" and e.position == 2:
            raise RuntimeError("stop here")

    with pytest.raises(RuntimeError, match="stop here") as info:
        (tap("a", seen) | tap("b", seen)).run(data(), hooks=[fail])
    assert getattr(info.value, "__notes__", None) == ["in operation 2 (Tap(b)) of the pipeline"]
    assert seen == ["a: H2 at [300.0]"]


def test_an_exception_without_add_note_gets_the_note() -> None:
    class Old(Exception):
        @property
        def add_note(self) -> Any:
            raise AttributeError("add_note")  # as Python 3.10

    def bad(_: Pointwise) -> None:
        raise Old("no")

    with pytest.raises(Old) as info:
        data() | (tap("a", []) | Tap(function=bad, name="check"))
    assert getattr(info.value, "__notes__", None) == ["in operation 2 (Tap(check)) of the pipeline"]


def test_hook_errors_are_flow_errors() -> None:
    assert issubclass(HookError, rj.FlowError)


def test_the_progress_hook() -> None:
    out = io.StringIO()
    (tap("a", []) | tap("b", [])).run(data(), hooks=[hooks.progress(out)])
    lines = out.getvalue().splitlines()
    assert [line.split(" ... ")[0] for line in lines] == ["[1/2] Tap(a)", "[2/2] Tap(b)"]


def test_the_progress_hook_writes_to_stdout(capsys: pytest.CaptureFixture[str]) -> None:
    tap("a", []).run(data(), hooks=[hooks.progress()])
    assert capsys.readouterr().out.startswith("[1/1] Tap(a) ... ")


def test_the_log_hook() -> None:
    out = io.StringIO()
    tap("a", []).run(data(), hooks=[hooks.log(out)])
    assert out.getvalue().startswith("==== [1/1] Tap(a) ====\n")


def test_write_each(tmp_path: Path) -> None:
    files = hooks.write_each(tmp_path)
    (tap("a", []) | tap("b", [])).run(data(), hooks=[files])
    assert [f.name for f in files.written] == ["01-tap.endf", "02-tap.endf"]
    assert Pointwise.from_file(files.written[1]).temperatures == [300.0]


def test_any_function_is_a_hook() -> None:
    phases: list[str] = []
    tap("a", []).run(data(), hooks=[lambda e: phases.append(e.phase)])
    assert phases == ["start", "end"]
