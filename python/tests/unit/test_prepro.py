"""Unit tests for rustjoy.prustpro steps, tape functions, and mixed PREPRO + NJOY pipelines."""

from __future__ import annotations

from pathlib import Path
import pytest

import rustjoy as rj
import rustjoy.prustpro as pp

EXAMPLES = Path(__file__).resolve().parents[3] / "examples"


def test_prustpro_namespace_is_separate_from_njoy() -> None:
    # Top-level rustjoy stays purely NJOY
    for name in ("Endf2c", "Linear", "Recent", "Sigma1", "Fixup", "Dictin", "Groupie"):
        assert not hasattr(rj, name), f"{name} should live in rustjoy.prustpro, not top-level rustjoy"
        assert hasattr(pp, name), f"{name} missing from rustjoy.prustpro"


def test_prepro_and_njoy_steps_join_with_pipe() -> None:
    p1 = pp.Endf2c() | pp.Linear() | pp.Recent() | pp.Sigma1(temperature=293.6) | pp.Fixup() | pp.Dictin()
    assert p1.input_kind == "Evaluation"
    assert p1.output_kind == "Pointwise"
    assert len(p1) == 6

    p2 = pp.Linear() | pp.Recent() | rj.Broaden(temperatures=[296.0]) | rj.Heating() | rj.GroupAverage(groups="lanl-30")
    assert p2.input_kind == "Evaluation"
    assert p2.output_kind == "Groupwise"

    p3 = rj.Reconstruct() | pp.Sigma1(temperature=296.0) | pp.Groupie()
    assert p3.input_kind == "Evaluation"
    assert p3.output_kind == "Product"

    with pytest.raises(rj.PipelineError):
        pp.Groupie() | rj.Broaden(temperatures=[296.0])  # type: ignore[operator]

    with pytest.raises(rj.SettingError):
        pp.Linear(tolerance=-0.1)


def test_mixed_prepro_and_njoy_run_in_memory_without_writing_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    h2 = rj.Evaluation.from_file(EXAMPLES / "h2-reconr" / "tape20")
    gendf = (
        h2
        | pp.Endf2c()
        | pp.Linear()
        | pp.Recent()
        | pp.Sigma1(temperature=296.0)
        | rj.Heating()
        | rj.GroupAverage(groups="lanl-30")
    )
    assert gendf.name == "H2"
    assert len(gendf.history) == 5

    # Low-level Tape API in rustjoy.prustpro
    tape = pp.Tape.from_file(EXAMPLES / "h2-reconr" / "tape20")
    lin = pp.linear(tape)
    rec = pp.recent(lin)
    sig = pp.sigma1(rec, temperature=296.0)
    assert len(sig) > 0
    assert sig.listing

    with pytest.raises(pp.PreproError):
        pp.run_program("not_a_prepro_program", {})

    # Confirm zero files were written to disk in the working directory
    assert list(tmp_path.iterdir()) == []
