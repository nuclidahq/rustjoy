"""rustjoy.set_max_memory: the same results with the tapes in hidden files."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterator

import pytest
import rustjoy
from rustjoy import Broaden, Evaluation, GroupAverage, Heating, Reconstruct, njoy

SN119 = Path(__file__).parents[3] / "examples" / "sn119-heatr" / "tape20"


@pytest.fixture(autouse=True)
def default_limit_after() -> Iterator[None]:
    yield
    rustjoy.set_max_memory("512 MB")


def results(folder: Path) -> list[bytes]:
    e = Evaluation.from_file(SN119)
    p = e | Reconstruct(tolerance=0.01) | Broaden(temperatures=[293.6], tolerance=0.01) | Heating(kerma=["elastic"])
    g = p | GroupAverage(groups="lanl-30")
    folder.mkdir()
    p.to_file(folder / "p.pendf")
    p.to_file(folder / "p.bin")
    t = njoy.Tape.from_file(folder / "p.bin")
    assert t.materials() == [5046]
    assert t == njoy.Tape.from_bytes((folder / "p.bin").read_bytes())
    return [e.to_bytes(), p.to_bytes(), g.to_bytes(), (folder / "p.pendf").read_bytes(), (folder / "p.bin").read_bytes()]


@pytest.mark.parametrize("limit", [0, "1 MB"])
def test_same_results(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, limit: Any) -> None:
    rustjoy.set_max_memory(None)
    want = results(tmp_path / "a")
    temporary = tmp_path / "tmp"
    temporary.mkdir()
    monkeypatch.setenv("TMPDIR", str(temporary))
    rustjoy.set_max_memory(limit)
    assert results(tmp_path / "b") == want
    assert list(temporary.iterdir()) == []


def test_no_place_for_temporary_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rustjoy.set_max_memory(None)
    want = results(tmp_path / "a")
    for name in ("TMPDIR", "TMP", "TEMP"):
        monkeypatch.setenv(name, str(tmp_path / "missing"))
    rustjoy.set_max_memory(0)
    assert results(tmp_path / "b") == want


def test_sizes() -> None:
    assert rustjoy.max_memory() == 512_000_000
    for size, n in ((0, 0), (7, 7), ("50 MB", 50_000_000), ("1.5gib", 3 << 29), ("12", 12), (None, None)):
        rustjoy.set_max_memory(size)
        assert rustjoy.max_memory() == n
    for bad in ("many", "5 parsecs", "-1 MB", -1, "nan"):
        with pytest.raises(ValueError):
            rustjoy.set_max_memory(bad)
    for flag in (True, False):
        with pytest.raises(TypeError):
            rustjoy.set_max_memory(flag)
    assert rustjoy.max_memory() is None
