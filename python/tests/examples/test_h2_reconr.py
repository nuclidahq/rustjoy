"""examples/h2-reconr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Reconstruct, njoy

from example_tools import check, direct_text, example, tape


def test_h2_reconr() -> None:
    e = example("h2-reconr")
    p = e | Reconstruct(label="reconstructed data")
    t100 = direct_text(p, lambda mode: njoy.reconr(e.tape, mat=128, err=0.001, label="reconstructed data",
                                                   output=mode))
    check("h2-reconr", {"tape100": t100})
