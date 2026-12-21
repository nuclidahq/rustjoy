"""Unit tests for rustjoy.prustpro operations, tape functions, and mixed PREPRO + NJOY pipelines."""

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


def test_prepro_and_njoy_operations_join_with_pipe() -> None:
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


def test_recent_honors_tolerance_and_tolerance_table() -> None:
    sn119 = rj.Evaluation.from_file(EXAMPLES / "sn119-heatr" / "tape20")
    lin = sn119 | pp.Linear()

    fine = lin | pp.Recent(tolerance=1e-4)
    coarse = lin | pp.Recent(tolerance=1e-2)
    assert fine.to_bytes() != coarse.to_bytes()

    fine_ref = pp.recent(lin.tape, tolerance=1e-4, ranges=[(1, 9999)])
    coarse_ref = pp.recent(lin.tape, tolerance=1e-2, ranges=[(1, 9999)])
    assert fine.to_bytes() == fine_ref.to_bytes()
    assert coarse.to_bytes() == coarse_ref.to_bytes()

    table = [(0.0, 1e-2), (1e3, 1e-4)]
    tabled = lin | pp.Recent(tolerance_table=table)
    tabled_ref = pp.recent(lin.tape, tolerance_table=table, ranges=[(1, 9999)])
    assert tabled.to_bytes() == tabled_ref.to_bytes()
    assert tabled.to_bytes() != coarse.to_bytes()


def test_select_operation_and_pointwise_merge() -> None:
    h2 = rj.Evaluation.from_file(EXAMPLES / "h2-reconr" / "tape20")
    b10 = rj.Evaluation.from_file(EXAMPLES / "b10-gaspr" / "tape20")

    # Select validates non-empty requests at construction
    with pytest.raises(rj.SettingError):
        pp.Select(requests=[])

    # Pipeable Select chaining on Pointwise (including binary NJOY PENDF)
    pendf = h2 | rj.Reconstruct() | rj.Broaden(temperatures=[296.0])
    req_njoy = [(1, 1, 1, 9999, 1, 999), (1, 3, 1, 9999, 3, 2)]
    njoy_filtered = pendf | pp.Select(requests=req_njoy)
    assert isinstance(njoy_filtered, rj.Pointwise)
    assert njoy_filtered.evaluation is not None

    ref = pp.merger([pendf.tape], requests=req_njoy)
    assert njoy_filtered.to_bytes() == ref.to_bytes()
    assert njoy_filtered.to_bytes().startswith(b"MERGED ENDF TAPE" + b" " * 50 + b"   1")

    # Select::check_state catches stripping MF=3 before Sigma1 and empty selections
    with pytest.raises(rj.PipelineError, match="MF=3"):
        (pp.Select(requests=[(1, 1, 1, 9999, 1, 999)]) | pp.Sigma1(temperature=296.0)).check(pendf)
    with pytest.raises(rj.PipelineError, match="removes all sections"):
        pp.Select(requests=[(9999, 3, 1, 9999, 3, 1)]).check(pendf)

    # Pointwise.from_tape and Library.to_pointwise (single vs multi-material)
    pw_from_tape = rj.Pointwise.from_tape(ref)
    assert pw_from_tape.name == "H2"
    assert pw_from_tape.to_bytes() == ref.to_bytes()

    lib_single = pp.merge([h2], requests=req_njoy)
    assert isinstance(lib_single, rj.Library)
    assert lib_single.to_pointwise().name == "H2"

    # Default label and tape number match MERGER's own defaults
    lib_default = pp.merge([h2, b10])
    assert lib_default.to_bytes() == pp.merger([h2.tape, b10.tape]).to_bytes()
    assert lib_default.to_bytes().startswith(b"MERGED ENDF TAPE" + b" " * 50 + b"   1")

    lib_multi = pp.merge([h2, b10], label="H2 + B10")
    assert isinstance(lib_multi, rj.Library)
    assert len(lib_multi) == 2
    with pytest.raises(rj.DataError, match="2 materials"):
        lib_multi.to_pointwise()

    # merge_pointwise always returns Pointwise, preserves history/evaluation,
    # defaults to MERGER's label and tape number, and pipes directly into Activate() and Select()
    sigma1 = h2 | pp.Linear() | pp.Recent() | pp.Sigma1(temperature=296.0)
    merged_pw_tape = pp.merge_pointwise([sigma1, ref])
    assert isinstance(merged_pw_tape, rj.Pointwise)
    assert merged_pw_tape.evaluation is not None
    operation_names = [r.operation for r in merged_pw_tape.history]
    assert any(s.startswith("Linear") for s in operation_names)
    assert any(s.startswith("Recent") for s in operation_names)
    assert any(s.startswith("Sigma1") for s in operation_names)
    assert operation_names[-1] == "Merger"

    activated = merged_pw_tape | pp.Activate()
    assert isinstance(activated, rj.Pointwise)

    merged_both = pp.merge_pointwise([activated, njoy_filtered])
    assert isinstance(merged_both, rj.Pointwise)
    both_operations = [r.operation for r in merged_both.history]
    assert any(s.startswith("Activate") for s in both_operations)
    assert any(s.startswith("Select") for s in both_operations)
    assert both_operations[-1] == "Merger"

    final = (
        merged_both
        | pp.Select(requests=req_njoy)
        | pp.Select(requests=[(1, 1, 451, 9999, 1, 451), (1, 3, 1, 9999, 3, 1)])
    )
    assert isinstance(final, rj.Pointwise)
    assert final.name == "H2"

    # merge_pointwise carries evaluation from direct Evaluation inputs too,
    # and raises DataError when the merged tape has multiple materials
    merged_with_eval = pp.merge_pointwise([pw_from_tape, h2])
    assert merged_with_eval.evaluation is not None
    assert merged_with_eval.evaluation.mat == h2.mat

    with pytest.raises(rj.DataError, match="2 materials"):
        pp.merge_pointwise([h2, b10])

