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


def test_nis_prepro_options_in_python(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    h2 = rj.Evaluation.from_file(EXAMPLES / "h2-reconr" / "tape20")
    tol_table = [(0.0, 1e-3), (1e2, 1e-3), (1e4, 1e-3), (2e7, 1e-3)]
    bounds = [1e-5, 1e-2, 1.0, 1e2, 1e4, 1e6, 2e7]

    # Pipeline with minimum_cross_section=1e-10, nis FIXUP flags (10001100110001),
    # and GROUPIE custom group_bounds
    prod = (
        h2
        | pp.Linear(tolerance=1e-4, minimum_cross_section=1e-10)
        | pp.Recent(tolerance_table=tol_table, minimum_cross_section=1e-10, edit_mode=1)
        | pp.Sigma1(temperature=293.6, tolerance_table=tol_table, minimum_cross_section=1e-10)
        | pp.Fixup(
            delete_mode=0,
            reconstruct_mode=1,
            make_non_negative=True,
            delete_out_of_order=False,
            delete_duplicates=False,
            check_order=True,
            check_legal_mf_mt=True,
            create_missing=False,
            insert_points=False,
            uniform_grid=False,
            delete_zero_sections=True,
        )
        | pp.Dictin()
        | pp.Groupie(group_bounds=bounds, band_method=0, weight_spectrum=-1, tolerance=1e-3, extend_low=True)
    )
    assert prod.what == "groupie"
    assert len(prod.to_bytes()) > 0

    # Selective MERGER with request ranges (single-tape extraction)
    tape = pp.Tape.from_file(EXAMPLES / "h2-reconr" / "tape20")
    selected = pp.merger(
        [tape],
        requests=[(1, 1, 1, 9999, 2, 999), (1, 3, 1, 9999, 3, 2)],
    )
    assert len(selected) > 0

    # SIXPAK + linearize_mf9 helper (H2 has no MF6, so returns None cleanly)
    assert pp.linearize_mf9(tape, tolerance=1e-2, minimum_cross_section=1e-10) is None

    # Still zero files written to disk
    assert list(tmp_path.iterdir()) == []
