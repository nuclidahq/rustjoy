"""examples/h2-errorr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import GroupAverage, njoy

from example_tools import binary, check, example, tape, text, h2_pendf


def test_h2_errorr() -> None:
    e, r, b = h2_pendf("h2-errorr", "pendf for h-2 errorr example", 0.01, 300.0)
    t24 = njoy.errorr(e.tape, b.tape, mat=128, ign=3, output="text")
    g = b | GroupAverage(groups="lanl-30", weight="fission-fusion", legendre_order=1,
                         title="h-2 30-group cross sections", detailed_listing=True, reactions=[(3, None)])
    t26 = njoy.errorr(e.tape, gendf=tape(g.to_bytes()), mat=128, ign=3, mprint=1, output="text")
    check("h2-errorr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(t24),
                        "tape25": text(g), "tape26": text(t26)})
