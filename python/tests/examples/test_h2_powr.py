"""examples/h2-powr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import GroupAverage, njoy

from example_tools import binary, check, h2_pendf, text


def test_h2_powr() -> None:
    e, r, b = h2_pendf("h2-powr", "pendf for h-2 powr example", 0.01, 300.0)
    g = b | GroupAverage(groups="gam-i-68", weight="1/e", legendre_order=1, title="epri-cell fast groups",
                         detailed_listing=True, reactions=[(3, None), (6, None)])
    g24 = njoy.Tape.from_bytes(binary(g), "binary")
    t30 = njoy.powr(g24, lib=1, iprint=1,
                    materials=[{"mat": 128, "rtemp": 300.0, "name": "h2", "fission_spectrum": "none"}])
    check("h2-powr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(g24),
                      "tape30": text(t30)})
