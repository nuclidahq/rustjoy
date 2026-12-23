"""Unit tests of recipes: ``&`` (forks), ``Keep``, ``Merger``, ``Select``,
``Sixpak``, ``Operation(function)``, hooks in branches, errors with paths, the
checks when a recipe is built, ``describe`` and ``replace``."""

from __future__ import annotations

import gc
import threading
from pathlib import Path
from typing import Any, Optional

import pytest

import rustjoy as rj
import rustjoy.prustpro as pp
from rustjoy.operations import (
    ALL,
    Activate,
    Broaden,
    Dictin,
    Fixup,
    Fork,
    GroupAverage,
    Heating,
    Keep,
    Linear,
    Merger,
    Pipeline,
    Recent,
    Reconstruct,
    Select,
    Sigma1,
    Sixpak,
    Operation,
)

EXAMPLES = Path(__file__).resolve().parents[3] / "examples"
H2 = EXAMPLES / "endf" / "n-001_H_002-ENDF8.0.endf"
SN119 = EXAMPLES / "endf" / "n-050_Sn_119-ENDF8.0.endf"
EVERYTHING = [(1, 1, 1, 9999, 99, 999)]


@pytest.fixture(scope="module")
def h2() -> rj.Evaluation:
    return rj.Evaluation.from_file(H2)


@pytest.fixture(scope="module")
def sn119() -> rj.Evaluation:
    return rj.Evaluation.from_file(SN119)


def recent_bytes(e: rj.Evaluation) -> bytes:
    return pp.recent(pp.linear(pp.Tape.from_bytes(e.to_bytes()))).to_bytes()


# --- One namespace


def test_one_namespace_has_the_njoy_prepro_and_recipe_operations() -> None:
    import rustjoy.operations as operations

    for name in ("Reconstruct", "Broaden", "Heating", "GasProduction", "Linear", "Recent", "Sigma1", "Activate",
                 "Fixup", "Dictin", "Groupie", "Keep", "Merger", "Select", "Sixpak", "Operation", "ALL"):
        assert name in operations.__all__, name
        assert hasattr(operations, name), name
    # The same classes as in rustjoy.prustpro (0.6.0 code keeps working).
    assert operations.Linear is pp.Linear
    assert operations.Operation is rj.Operation


# --- Building: operators and shapes


def test_and_makes_a_fork_and_nests_on_the_right() -> None:
    a, b, c = Linear(), Reconstruct(), Linear(tolerance=0.01)
    f = a & b & c
    assert isinstance(f, Fork) and len(f.branches) == 3
    g = a & (b & c)
    assert len(g.branches) == 2
    assert isinstance(g.branches[1].operations[0], Fork)
    # A chain in a branch.
    h = (Linear() | Recent()) & Reconstruct()
    assert [len(x) for x in h.branches] == [2, 1]
    assert h.describe() == "((Linear(tolerance 0.001) | Recent(tolerance 0.001)) & Reconstruct(tolerance 0.001))"


def test_the_paths_name_the_branches_and_the_repeated_operations() -> None:
    r = ((Linear() | Recent()) & (Reconstruct() | Heating() | Heating())) | Merger() | Select(EVERYTHING) | Select(EVERYTHING)
    assert r.paths == [
        "branch 1 / Linear",
        "branch 1 / Recent",
        "branch 2 / Reconstruct",
        "branch 2 / Heating #1",
        "branch 2 / Heating #2",
        "Merger",
        "Select #1",
        "Select #2",
    ]


def test_a_tuple_into_a_operation_of_one_tape_is_an_error_when_built() -> None:
    with pytest.raises(rj.PipelineError, match="tuple of 2 tapes") as info:
        (Linear() & Reconstruct()) | Activate()
    assert info.value.operation == "Activate"
    assert info.value.position == 3


def test_one_tape_into_merger_is_an_error_when_built() -> None:
    with pytest.raises(rj.PipelineError, match=r"Select\(requests\)") as info:
        Linear() | Merger()
    assert info.value.operation == "Merger"


def test_a_tuple_into_select_is_an_error_when_built() -> None:
    with pytest.raises(rj.PipelineError, match=r"Merger\(requests\)"):
        (Linear() & Reconstruct()) | Select(EVERYTHING)


def test_sixpak_must_go_into_a_merger() -> None:
    with pytest.raises(rj.PipelineError, match="Sixpak gives None"):
        Linear() | Sixpak() | Activate()
    (Keep() & Sixpak()) | Merger()  # this is right


def test_a_wrong_kind_in_a_branch_names_the_branch() -> None:
    with pytest.raises(rj.PipelineError, match="Linear needs Evaluation data, but it gets Groupwise") as info:
        Reconstruct() | GroupAverage(groups="lanl-30") | (Keep() & Linear())
    assert info.value.operation == "branch 2 / Linear"
    assert info.value.position == 4


def test_a_nested_tuple_into_merger_is_an_error() -> None:
    with pytest.raises(rj.PipelineError, match="item 2 is a tuple"):
        (Linear() & (Reconstruct() & Linear())) | Merger()


def test_settings_of_recipe_operations_are_checked() -> None:
    with pytest.raises(rj.SettingError, match="Select needs at least one request range"):
        Select([])
    with pytest.raises(rj.SettingError):
        Sixpak(tolerance=2.0)
    with pytest.raises(TypeError):
        Operation(42)  # type: ignore[arg-type]


def test_old_pipelines_keep_the_strict_checks() -> None:
    # Without recipe operations, the 0.6.0 checks and errors are the same.
    with pytest.raises(rj.PipelineError, match="Linear needs Evaluation data"):
        Recent() | Linear()  # type: ignore[operator]
    p = Linear() | Recent()
    assert type(p) is Pipeline and p.output_kind == "Pointwise"


def test_ranges_all() -> None:
    assert Recent(ranges=ALL)._spec()[1]["ranges"] == [(1, 9999)]
    assert Sigma1(ranges=ALL, by_za=True)._spec()[1]["ranges"] == [(1, 999999)]
    assert Linear(ranges=ALL)._spec()[1]["ranges"] == [(1, 1, 1, 9999, 99, 999)]
    assert Recent(ranges=[(2, 3)])._spec()[1]["ranges"] == [(2, 3)]
    assert repr(ALL) == "ALL"


def test_describe_and_replace() -> None:
    r = (Linear() & (Reconstruct() | Heating() | Heating())) | Merger()
    text = r.describe()
    assert "fork (2 branches" in text and "  branch 2:\n    Reconstruct" in text
    q = r.replace("branch 2 / Heating #2", Heating(kerma=["damage"]))
    assert q.paths == r.paths
    assert q._leaves()[3] == Heating(kerma=["damage"])
    assert r._leaves()[3] == Heating()  # r does not change
    q2 = r.replace(Linear(), Linear(tolerance=0.01) | Recent())
    assert q2.paths[:2] == ["branch 1 / Linear", "branch 1 / Recent"]
    with pytest.raises(KeyError, match="2 times"):
        r.replace(Heating(), Heating(kerma=["damage"]))
    with pytest.raises(KeyError, match="no operation"):
        r.replace("branch 3 / Heating", Heating())


# --- Runs


def test_a_fork_gives_a_tuple_and_keep_passes_a_reference(h2: rj.Evaluation) -> None:
    for threads in (1, 4):
        out = (Keep() & Linear() & Keep()).run(h2, threads=threads)
        assert isinstance(out, tuple) and len(out) == 3
        assert out[0] is not None and out[0].to_bytes() == h2.to_bytes()
        assert type(out[1]).__name__ == "Pointwise"


def test_a_recipe_gives_the_bytes_of_the_functions(h2: rj.Evaluation) -> None:
    expected = recent_bytes(h2)
    r = ((Linear() | Recent()) & (Linear() | Recent())) | Merger(EVERYTHING)
    one = pp.merger([pp.Tape.from_bytes(expected)] * 2, requests=EVERYTHING).to_bytes()
    for threads in (1, 2, 4):
        assert r.run(h2, threads=threads).to_bytes() == one
    assert (Linear() | Recent() | Select(EVERYTHING)).run(h2).to_bytes() == pp.merger(
        [pp.Tape.from_bytes(expected)], requests=EVERYTHING
    ).to_bytes()
    assert (h2 | (Linear() | Recent() | Keep())).to_bytes() == expected


def test_one_select_inside_and_outside_recipes(h2: rj.Evaluation, sn119: rj.Evaluation) -> None:
    # One Select: rustjoy.operations.Select is rustjoy.prustpro.Select.
    assert Select is pp.Select
    pw = h2 | (Linear() | Recent())
    mf3 = [(1, 1, 451, 9999, 1, 451), (1, 3, 1, 9999, 3, 999)]
    plain = pw | Select(mf3)
    assert not (Linear() | Select(mf3))._is_recipe()
    # In a recipe, the same operation gives the same bytes and history.
    in_recipe = (Keep() | Select(mf3) | Operation(lambda x: x, name="same")).run(pw)
    assert in_recipe.to_bytes() == plain.to_bytes()
    assert [r.operation for r in in_recipe.history] == [r.operation for r in plain.history]
    assert plain.history[-1].operation == "Select(2 ranges)"
    # The label and tape number are those of merger(), also label="".
    tape = pp.Tape.from_bytes(pw.to_bytes())
    cases: list[tuple[bytes, Select]] = [
        (pp.merger([tape], requests=mf3).to_bytes(), Select(mf3)),
        (pp.merger([tape], requests=mf3, label="", tape_number=0).to_bytes(), Select(mf3, label="", tape_number=0)),
        (pp.merger([tape], requests=mf3, label="MY TAPE", tape_number=7).to_bytes(), Select(mf3, "MY TAPE", 7)),
    ]
    for expected, sel in cases:
        assert (pw | sel).to_bytes() == expected
        assert (Keep() | sel).run(pw).to_bytes() == expected
    # In a recipe, Select also takes a tape of many materials.
    lib = (Keep() | Merger(EVERYTHING)).run((pw, sn119))
    assert type(lib).__name__ == "Tape"
    one = (Keep() | Merger(EVERYTHING) | Select([(h2.mat, 1, 1, h2.mat, 99, 999)])).run((pw, sn119))
    assert type(one).__name__ == "Pointwise" and one.mat == h2.mat
    # The checks of the module operation also run in a recipe.
    with pytest.raises(rj.PipelineError, match="Select removes all sections"):
        (Keep() | Select([(9999, 3, 1, 9999, 3, 1)])).check(pw)


def test_merger_skips_none(h2: rj.Evaluation) -> None:
    # H2 has no MF=6 isomer data: Sixpak gives None, and Merger skips it.
    assert (Linear() | Recent() | Sixpak()).run(h2) is None
    out = (Linear() | Recent() | (Keep() & Sixpak()) | Merger(EVERYTHING)).run(h2)
    assert out.to_bytes() == pp.merger([pp.Tape.from_bytes(recent_bytes(h2))], requests=EVERYTHING).to_bytes()


def test_merger_of_many_materials_gives_a_tape(h2: rj.Evaluation, sn119: rj.Evaluation) -> None:
    out = (Operation(lambda _: (h2, sn119), name="two") | Merger()).run(h2)
    assert isinstance(out, pp.Tape)
    assert out.materials() == [128, 5046]


def test_operation_function_gets_and_gives_python_objects(h2: rj.Evaluation) -> None:
    seen: list[Any] = []

    def look(x: Any) -> Any:
        seen.append(type(x).__name__)
        return x

    r = (Keep() & Linear()) | Operation(look) | Operation(lambda t: t[1], name="second") | Recent()
    out = r.run(h2)
    assert seen == ["tuple"]
    assert out.to_bytes() == recent_bytes(h2)
    # A function can give a Tape, bytes are not data.
    t = Operation(lambda e: pp.Tape.from_bytes(e.to_bytes()), name="tape").run(h2)
    assert type(t).__name__ == "Pointwise"
    with pytest.raises(TypeError, match="a recipe takes or gives"):
        Operation(lambda e: b"bytes", name="bad").run(h2)


def test_hooks_see_each_operation_also_in_branches(h2: rj.Evaluation) -> None:
    for threads in (1, 4):
        events: list[tuple[str, str, str]] = []
        lock = threading.Lock()

        def hook(e: rj.OperationEvent) -> None:
            with lock:
                events.append((e.phase, e.path, type(e.output).__name__))
            if e.phase == "end":
                assert e.seconds is not None and e.seconds >= 0.0 and e.total == 4
                assert isinstance(e.log, str)

        ((Linear() | Recent()) & Keep()).pipeline().__or__(Merger(EVERYTHING)).run(h2, hooks=[hook], threads=threads)
        ends = [(p, o) for ph, p, o in events if ph == "end"]
        assert sorted(ends) == sorted([
            ("branch 1 / Linear", "Pointwise"),
            ("branch 1 / Recent", "Pointwise"),
            ("branch 2 / Keep", "Evaluation"),
            ("Merger", "Pointwise"),
        ])
        assert ends[-1][0] == "Merger"
        assert len([e for e in events if e[0] == "start"]) == 4


def test_progress_hook_shows_the_path(h2: rj.Evaluation, capsys: pytest.CaptureFixture[str]) -> None:
    (Linear() & Keep()).run(h2, hooks=[rj.hooks.progress()], threads=1)
    out = capsys.readouterr().out
    assert "[1/2] branch 1 / Linear: Linear(tolerance 0.001)" in out


def test_write_each_writes_the_tapes_of_a_recipe(h2: rj.Evaluation, tmp_path: Path) -> None:
    w = rj.hooks.write_each(tmp_path)
    ((Linear() | Recent()) & Keep() | Merger(EVERYTHING)).run(h2, hooks=[w], threads=1)
    assert [p.name for p in w.written] == ["01-linear.endf", "02-recent.endf", "03-keep.endf", "04-merger.endf"]


def test_an_error_names_the_operation_and_its_path(h2: rj.Evaluation) -> None:
    def fail(_: Any) -> Any:
        raise ValueError("no")

    with pytest.raises(ValueError, match="no") as info:
        (Linear() & (Keep() | Operation(fail, name="fail"))).run(h2, threads=1)
    assert "in operation 3 (branch 2 / fail) of the recipe" in "".join(getattr(info.value, "__notes__", []))
    for threads in (1, 4):
        with pytest.raises(rj.DataError, match=r"operation 2 \(branch 1 / Activate\)"):
            # Activate cannot take a tuple: a run-time error of the data.
            (Operation(lambda e: (e, e), name="pair") | (Activate() & Keep()) | Merger()).run(h2, threads=threads)


def test_a_hook_error_stops_the_run(h2: rj.Evaluation) -> None:
    def hook(e: rj.OperationEvent) -> None:
        if e.phase == "end" and e.path == "branch 2 / Keep":
            raise RuntimeError("stop")

    with pytest.raises(RuntimeError, match="stop"):
        (Linear() & Keep() | Merger()).run(h2, hooks=[hook], threads=1)


def test_check_gives_the_warnings_with_the_path(h2: rj.Evaluation) -> None:
    assert (Keep() & (Linear() | Recent())).pipeline().check(h2) == []
    r = Linear() & (Keep() | Reconstruct(tolerance=0.05))
    assert r.check(h2) == [(3, "branch 2 / Reconstruct: the tolerance 0.05 is large; 0.001 is usual")]
    warned: list[tuple[str, Optional[str]]] = []
    r.run(h2, hooks=[lambda e: warned.append((e.path, e.warning)) if e.phase == "warning" else None], threads=1)
    assert warned == [("branch 2 / Reconstruct", "the tolerance 0.05 is large; 0.001 is usual")]


def test_two_forks_in_a_chain_have_different_paths() -> None:
    r = (Linear() & Keep()) | Merger(EVERYTHING) | (Recent() & Keep()) | Merger(EVERYTHING)
    assert r.paths == ["fork 1 / branch 1 / Linear", "fork 1 / branch 2 / Keep", "Merger #1",
                       "fork 2 / branch 1 / Recent", "fork 2 / branch 2 / Keep", "Merger #2"]


def test_select_after_sixpak_is_an_error_when_built() -> None:
    with pytest.raises(rj.PipelineError, match="Select takes one tape, but it can get None"):
        Linear() | Sixpak() | Select(EVERYTHING)


def test_the_kinds_and_the_descriptions_of_a_recipe() -> None:
    assert (Linear() & Keep()).pipeline().input_kind == "Evaluation"
    assert (Keep() & Activate()).pipeline().input_kind == "Pointwise"
    assert Merger([]).describe() == "Merger(all)"
    assert Select(EVERYTHING[:1]).describe() == "Select(1 range)"
    with pytest.raises(TypeError, match="Operation needs a function"):
        Operation()


def test_run_all_is_not_for_a_recipe(h2: rj.Evaluation) -> None:
    with pytest.raises(TypeError, match="run_all"):
        (Linear() & Keep()).pipeline().run_all(h2)


def test_a_recipe_runs_in_many_python_threads(h2: rj.Evaluation) -> None:
    r = ((Linear() | Recent()) & Keep()) | Merger(EVERYTHING)
    expected = r.run(h2).to_bytes()
    results: list[bytes] = []

    def work() -> None:
        results.append(r.run(h2, threads=2).to_bytes())

    ts = [threading.Thread(target=work) for _ in range(4)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert results == [expected] * 4


def test_old_operations_still_work_in_recipes(h2: rj.Evaluation) -> None:
    taps: list[str] = []
    r = (Linear() | rj.Tap(lambda d: taps.append(d.name)) | Recent()) & Keep()
    r.run(h2)
    assert taps == ["H2"]


def test_no_reference_is_kept_after_a_run(h2: rj.Evaluation) -> None:
    import sys

    r = (Linear() | Recent()) & Keep() | Merger(EVERYTHING)
    out = r.run(h2, threads=1)
    gc.collect()
    assert sys.getrefcount(out) == 2  # out, and the argument of getrefcount


def test_fixup_dictin_after_a_merger(h2: rj.Evaluation) -> None:
    out = (Linear() | Recent() | (Keep() & Sixpak()) | Merger(EVERYTHING) | Activate() | Fixup() | Dictin()).run(h2)
    t = pp.merger([pp.Tape.from_bytes(recent_bytes(h2))], requests=EVERYTHING)
    assert out.to_bytes() == pp.dictin(pp.fixup(pp.activate(t))).to_bytes()


def test_tap_after_a_fork_gets_the_tuple(h2: rj.Evaluation) -> None:
    seen: list[str] = []
    r = (Linear() & (Linear() | Recent())) | rj.Tap(lambda d: seen.append(type(d).__name__)) | Merger(EVERYTHING)
    out = r.run(h2)
    assert seen == ["tuple"]
    assert isinstance(out, rj.Pointwise)


def test_tap_after_a_operation_function_keeps_its_shape(h2: rj.Evaluation) -> None:
    r = Linear() | Operation(lambda x: (x, x)) | rj.Tap(lambda d: None) | Merger(EVERYTHING)
    r.check(h2)


def test_a_fork_has_paths_and_replace() -> None:
    f = Linear() & Recent()
    assert f.paths == ["branch 1 / Linear", "branch 2 / Recent"]
    g = f.replace("branch 2 / Recent", Sigma1())
    assert isinstance(g, Fork)
    assert g.paths == ["branch 1 / Linear", "branch 2 / Sigma1"]
    with pytest.raises(TypeError, match="no settings"):
        f.replace(tolerance=0.01)


def test_the_old_names_of_0_6_0_still_work_with_a_warning(h2: rj.Evaluation) -> None:
    import importlib
    import sys

    old = pytest.deprecated_call
    sys.modules.pop("rustjoy.steps", None)
    with old(match="rustjoy.steps is deprecated; use rustjoy.operations"):
        steps = importlib.import_module("rustjoy.steps")
    with old(match="rustjoy.Step is deprecated"):
        assert rj.Step is rj.Operation
    with old(match="rustjoy.StepEvent is deprecated"):
        assert rj.StepEvent is rj.OperationEvent
    with old(match="rustjoy.pipeline.FuncStep is deprecated"):
        from rustjoy.pipeline import FuncStep
    assert FuncStep is rj.pipeline.FuncOperation
    assert steps.Step is rj.Operation
    assert steps.Linear is Linear and set(operations_all()) <= set(steps.__all__)
    with old():
        assert isinstance(Linear(), rj.Step)
    with old():
        f = rj.Step(lambda x: x, name="same")
    assert f.describe() == "Operation(same)"
    p = Linear() | Recent()
    with old(match="Pipeline.steps is deprecated"):
        assert p.steps == p.operations
    with old(match="Pipeline\\(steps=...\\) is deprecated"):
        assert rj.Pipeline(steps=[Linear(), Recent()]).operations == p.operations
    assert rj.Pipeline(operations=[Linear(), Recent()]).operations == p.operations
    with pytest.raises(TypeError, match="not both"), old():
        rj.Pipeline([Linear()], steps=[Recent()])
    events: list[tuple[str, str]] = []
    with old(match="OperationEvent.step is deprecated"):
        out = p.run(h2, hooks=[lambda e: events.append((e.step, e.operation))])
    assert events and all(a == b for a, b in events)
    with old(match="Record.step is deprecated"):
        assert out.history[-1].step == out.history[-1].operation
    with pytest.raises(rj.PipelineError) as info:
        (Linear() & Recent()) | Activate()
    with old(match="FlowError.step is deprecated"):
        assert info.value.step == info.value.operation == "Activate"
    assert str(info.value).startswith("operation 3 (Activate): ")


def test_the_new_names_give_no_warning(h2: rj.Evaluation) -> None:
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        import rustjoy.operations as operations

        p: rj.Pipeline[Any, Any] = rj.Pipeline(operations=[operations.Linear(), operations.Recent()])
        out = p.run(h2, hooks=[lambda e: e.operation])
        assert p.operations and out.history[-1].operation
        assert rj.Operation is operations.Operation


def operations_all() -> list[str]:
    import rustjoy.operations as operations

    return list(operations.__all__)


def test_a_recipe_does_not_take_an_evaluation_for_pointwise_data(h2: rj.Evaluation) -> None:
    # As in a plain pipeline: Broaden needs Reconstruct (or Linear) first.
    r = Keep() & Broaden(temperatures=[300.0])
    with pytest.raises(rj.PipelineError, match="Broaden needs Pointwise data, but it gets Evaluation data"):
        r.run(h2)
    with pytest.raises(rj.PipelineError, match="Broaden needs Pointwise data"):
        r.check(h2)


def test_the_input_kind_after_a_python_function_is_any() -> None:
    assert (Operation(lambda x: x) | Reconstruct()).input_kind is None
    assert (Keep() | rj.Tap(print) | Reconstruct()).input_kind == "Evaluation"


def test_and_gives_the_other_side_a_chance() -> None:
    class Other:
        def __rand__(self, left: object) -> str:
            return "other"

    assert (Linear() & Other()) == "other"
    assert ((Linear() | Recent()) & Other()) == "other"
    assert ((Linear() & Recent()) & Other()) == "other"
    with pytest.raises(TypeError):
        Linear() & 42  # type: ignore[operator]


# --- Stop a run, threads, and the errors of Python code


def test_a_token_stops_a_run_in_the_middle_of_a_module(sn119: rj.Evaluation) -> None:
    slow = Reconstruct(tolerance=1e-7)
    for r in (slow, slow & Keep()):
        token = rj.CancelToken()
        assert not token.cancelled
        ended: list[str] = []
        timer = threading.Timer(0.1, token.cancel)
        timer.start()
        with pytest.raises(rj.Cancelled, match="cancelled"):
            r.run(sn119, cancel=token, hooks=[lambda e: ended.append(e.path) if e.phase == "end" else None])
        assert token.cancelled and not [p for p in ended if "Reconstruct" in p]
    with pytest.raises(rj.Cancelled):
        Reconstruct().pipeline().run_all(sn119, cancel=token)


def test_a_token_that_is_not_set_changes_nothing(h2: rj.Evaluation) -> None:
    r = Linear() | Recent()
    assert r.run(h2, cancel=rj.CancelToken()).to_bytes() == r.run(h2).to_bytes()


@pytest.mark.parametrize("threads", [0, -1])
def test_threads_less_than_one_is_a_value_error(h2: rj.Evaluation, threads: int) -> None:
    for r in (Linear(), Linear() & Keep()):
        with pytest.raises(ValueError, match="threads must be 1 or more"):
            r.run(h2, threads=threads)


def test_keep_has_an_empty_log(h2: rj.Evaluation) -> None:
    logs: list[tuple[str, bool]] = []

    def hook(e: rj.OperationEvent) -> None:
        if e.phase == "end":
            logs.append((e.name, bool(e.log)))

    ((Linear() | Keep()) & Keep() | Merger(EVERYTHING)).run(h2, hooks=[hook], threads=1)
    assert logs == [("Linear", True), ("Keep", False), ("Keep", False), ("Merger", True)]


def test_a_python_error_has_the_position(h2: rj.Evaluation) -> None:
    class Own(Exception):
        position = "mine"

    def fail(error: Exception) -> Any:
        def f(_: Any) -> Any:
            raise error

        return Operation(f, name="fail")

    fork = Linear() & (Keep() | fail(ValueError("no")))
    for r, where in ((Linear() | fail(ValueError("no")), (2, "fail")), (fork, (3, "branch 2 / fail"))):
        with pytest.raises(ValueError) as info:
            r.run(h2, threads=1)
        assert (info.value.position, info.value.operation) == where  # type: ignore[attr-defined]
    with pytest.raises(Own) as own:
        (Linear() | fail(Own())).run(h2)
    assert own.value.position == "mine"


def test_describe_shows_the_tolerance_table() -> None:
    assert Recent(tolerance_table=[(0.0, 1e-2), (1e3, 1e-4)]).describe() == "Recent(tolerance table: 0.0001 to 0.01, 2 points)"
