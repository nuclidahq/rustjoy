"""Each NJOY input deck in examples/ has its Python file in this folder."""

from __future__ import annotations

from pathlib import Path

from example_tools import EXAMPLES


def test_every_example_has_a_file() -> None:
    decks = sorted(p.parent.name for p in EXAMPLES.glob("*/input"))
    files = sorted(p.stem[5:].replace("_", "-") for p in Path(__file__).parent.glob("test_*.py")
                   if p.name not in (Path(__file__).name, "test_docs_decks.py"))
    assert decks == files
