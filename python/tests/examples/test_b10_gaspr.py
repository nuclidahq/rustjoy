"""examples/b10-gaspr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, GasProduction, Reconstruct

from example_tools import binary, check, example, tape, text


def test_b10_gaspr() -> None:
    e = example("b10-gaspr")
    r = e | Reconstruct(label="  ")
    b = r | Broaden(temperatures=[293.6])
    g = b | GasProduction()
    # gaspr writes its result on tape22, over the reconr tape
    check("b10-gaspr", {"tape21": binary(e), "tape22": binary(g), "tape23": binary(b), "tape40": text(g)})
