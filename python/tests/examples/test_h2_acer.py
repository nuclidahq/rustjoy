"""examples/h2-acer/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import GasProduction, Heating, njoy

from example_tools import binary, check, example, tape, text, h2_pendf


def test_h2_acer() -> None:
    e, r, b = h2_pendf("h2-acer", "pendf tape for h-2 acer example", 0.001, 293.6)
    h = b | Heating(kerma=[302, 402, 444])
    g = h | GasProduction()
    ace, xsdir = njoy.acer_fast(njoy.to_binary(e.tape), g.tape, mat=128, temp=293.6, newfor=1, iopp=1, ismooth=1, iprint=1,
                                suff=0.10, hk="h-2 fast ace data at 293.6 k")
    ace2, xsdir2, plot = njoy.acer_edit(ace, plot=True, iprint=1, suff=-1, hk="h-2 acer check and plot tape")
    check("h2-acer", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(h),
                      "tape25": binary(g), "tape31": text(ace), "tape32": text(xsdir), "tape33": text(plot),
                      "tape34": text(ace2), "tape35": text(xsdir2), "tape36": text(njoy.viewr(plot))})
