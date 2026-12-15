"""Unit tests for PREPRO steps and mixed PREPRO + NJOY pipelines."""

from __future__ import annotations

from pathlib import Path
import pytest

import rustjoy as rj
from rustjoy import (
    Broaden,
    Dictin,
    Endf2c,
    Evaluation,
    Fixup,
    GroupAverage,
    Groupie,
    Heating,
    Linear,
    PipelineError,
    PreproError,
    Recent,
    Reconstruct,
    SettingError,
    Sigma1,
)

EXAMPLES = Path(__file__).resolve().parents[3] / "examples"


def test_prepro_and_njoy_steps_join_with_pipe() -> None:
    p1 = Endf2c() | Linear() | Recent() | Sigma1(temperature=293.6) | Fixup() | Dictin()
    assert p1.input_kind == "Evaluation"
    assert p1.output_kind == "Pointwise"
    assert len(p1) == 6

    p2 = Linear() | Recent() | Broaden(temperatures=[296.0]) | Heating() | GroupAverage(groups="lanl-30")
    assert p2.input_kind == "Evaluation"
    assert p2.output_kind == "Groupwise"

    p3 = Reconstruct() | Sigma1(temperature=296.0) | Groupie()
    assert p3.input_kind == "Evaluation"
    assert p3.output_kind == "Product"

    with pytest.raises(PipelineError):
        Groupie() | Broaden(temperatures=[296.0])  # type: ignore[operator]

    with pytest.raises(SettingError):
        Linear(tolerance=-0.1)


def test_mixed_prepro_and_njoy_run_on_h2() -> None:
    h2 = Evaluation.from_file(EXAMPLES / "h2-reconr" / "tape20")
    gendf = h2 | Endf2c() | Linear() | Recent() | Sigma1(temperature=296.0) | Heating() | GroupAverage(groups="lanl-30")
    assert gendf.name == "H2"
    assert len(gendf.history) == 5

    # Low-level rustjoy.prepro module
    tape = rj.prepro.Tape.from_file(EXAMPLES / "h2-reconr" / "tape20")
    lin = rj.prepro.linear(tape)
    rec = rj.prepro.recent(lin)
    sig = rj.prepro.sigma1(rec, temperature=296.0)
    assert len(sig) > 0
    assert sig.listing

    with pytest.raises(PreproError):
        rj.prepro.run_program("not_a_prepro_program", {})
