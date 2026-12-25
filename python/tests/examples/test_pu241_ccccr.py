"""examples/pu241-ccccr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, GroupAverage, Reconstruct, Unresolved, njoy

from example_tools import binary, check, example


def test_pu241_ccccr() -> None:
    e = example("pu241-ccccr")
    r = e | Reconstruct(tolerance=0.02, label="pendf for pu-241 ccccr example")
    b = r | Broaden(temperatures=[300, 900], tolerance=0.02)
    u = b | Unresolved(sigma_zeros=[1e10, 1000, 100])
    g = u | GroupAverage(groups="lanl-30", weight="epri-cell", legendre_order=1, sigma_zeros=[1e10, 1000, 100],
                         title="pu-241 30 groups for ccccr",
                         reactions=[(3, None), (3, 251), (3, 252), (3, 259), (3, 452), (3, 455), (5, 455), (6, None)])
    gendf = njoy.Tape.from_bytes(binary(g))
    isotopes = [("pu241", "pu241", "endfb6", "9443", 9443, 11.5)]
    data = [(0, 239.053, 3.24e-11, 1.01e-12, 300.0, 1e10, 0.0)]
    isotxs, brkoxs, dlayxs = njoy.ccccr(gendf, ngroup=30, maxord=1, isotopes=isotopes, isotxs=data,
                                        brkoxs=([300, 900], [1000, 100]), dlayxs=True, version=1, user="rustjoy",
                                        title="pu-241 from endf/b-vi", print=True)
    by_order, _, _ = njoy.ccccr(gendf, ngroup=30, maxord=1, ifopt=2, isotopes=isotopes, isotxs=data,
                                chi=("input", [1.0] * 10 + [0.5] * 20), title="chi from an input flux")
    assert isotxs is not None and brkoxs is not None and dlayxs is not None and by_order is not None

    check("pu241-ccccr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(u),
                          "tape25": binary(g), "tape26": binary(isotxs), "tape27": binary(brkoxs),
                          "tape28": binary(dlayxs), "tape29": binary(by_order)})
