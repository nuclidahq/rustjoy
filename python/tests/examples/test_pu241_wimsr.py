"""examples/pu241-wimsr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, GroupAverage, Reconstruct, Thermal, Unresolved, njoy

from example_tools import binary, check, example, text


def test_pu241_wimsr() -> None:
    e = example("pu241-wimsr")
    r = e | Reconstruct(tolerance=0.02, label="pendf for pu-241 wimsr example")
    b = r | Broaden(temperatures=[300, 900], tolerance=0.02)
    u = b | Unresolved(sigma_zeros=[1e10, 1000, 100])
    t = u | Thermal(tolerance=0.05, max_energy=4.2)
    g = t | GroupAverage(groups="epri-cpm-69", weight="epri-cell", legendre_order=1, sigma_zeros=[1e10, 1000, 100],
                         title="pu-241 69 groups for wims",
                         reactions=[(3, None), (3, 221), (3, 452), (6, None), (6, 221)])
    gendf = njoy.Tape.from_bytes(binary(g))
    wims_d = njoy.wimsr(gendf, mat=9443, rdfid=9443.1, ires=2, sigp=11.5, mti=221, isof=1, glam=[1.0] * 13, iprint=1,
                        burnup=(3.24e-11, [(9444, 1.0), (9543, 1.53e-9), (4149, 0.05)]))
    wims_e = njoy.wimsr(gendf, mat=9443, rdfid=9443.2, iverw=5, ntemp=1, sigp=11.5, mti=221, ip1opt=0, glam=[1.0] * 13)

    check("pu241-wimsr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(u),
                          "tape25": binary(t), "tape26": binary(g), "tape27": text(wims_d), "tape28": text(wims_e)})
