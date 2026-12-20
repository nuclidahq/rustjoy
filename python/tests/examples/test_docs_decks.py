"""The deck and Python pairs of docs/guide/decks.md.

For each pair, the deck on the page must be examples/NAME/input, and the
Python code, run in a folder with the tapes of the example, must write files
with the NJOY2016 checksums of examples/NAME/reference.txt.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import pytest

from example_tools import EXAMPLES, check

PAGE = EXAMPLES.parent / "docs" / "guide" / "decks.md"
PAIR = re.compile(r"<!-- example: (\S+) -->\n:::\{container\} deck-and-python\n\n"
                  r"```text\n(.*?)```\n\n```python\n(.*?)```\n\n:::", re.S)


def pairs() -> dict[str, tuple[str, str]]:
    return {m[1]: (m[2], m[3]) for m in PAIR.finditer(PAGE.read_text())}


def lines(s: str) -> list[str]:
    return [line.rstrip() for line in s.strip().splitlines()]


def test_the_page_has_five_pairs() -> None:
    assert sorted(pairs()) == ["b10-gaspr", "fe-groupr", "pu241-unresr", "sn119-heatr", "zrh-thermr"]


@pytest.mark.parametrize("name", sorted(pairs()))
def test_the_python_code_writes_the_files_of_the_deck(name: str, tmp_path: Path,
                                                       monkeypatch: pytest.MonkeyPatch) -> None:
    deck, code = pairs()[name]
    folder = EXAMPLES / name
    # The deck on the page is the example deck (blank characters at the end
    # of a line aside)
    assert lines(deck) == lines((folder / "input").read_text())

    tapes = sorted(p.name for p in folder.glob("tape*"))
    for t in tapes:
        shutil.copy(folder / t, tmp_path / t)
    monkeypatch.chdir(tmp_path)
    exec(compile(code, f"decks.md ({name})", "exec"), {})

    written = {p.name: p.read_bytes() for p in tmp_path.iterdir() if p.name not in tapes}
    assert written, "the code writes no file"
    check(name, written)
