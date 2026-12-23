"""examples/h2-matxsr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, GroupAverage, Reconstruct, njoy

from example_tools import Mode, binary, check, example, text


def test_h2_matxsr() -> None:
    e = example("h2-matxsr")
    r = e | Reconstruct(tolerance=0.01, label="pendf for h-2 matxsr example")
    b = r | Broaden(temperatures=[300, 600], tolerance=0.01)
    g = b | GroupAverage(groups="lanl-30", photon_groups="lanl-12", weight="fission-fusion", legendre_order=3,
                         title="h-2 30 neutron and 12 photon groups", detailed_listing=True,
                         reactions=[(3, None), (6, None), (16, None)])
    gendf = njoy.Tape.from_bytes(binary(g))

    def matxsr(output: Mode) -> njoy.Tape:
        return njoy.matxsr(gendf, version=1, user="rustjoy example", text=["h-2 from endf/b-viii.0"],
                           particles=[("n", 30), ("g", 12)], data_types=[("nscat", "n", "n"), ("ng", "n", "g")],
                           materials=[("h2", 128)], output=output)

    check("h2-matxsr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(g),
                        "tape25": text(matxsr("text")), "tape26": binary(matxsr("binary"))})
