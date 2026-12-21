"""examples/pu241-unresr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, Heating, ProbabilityTables, Reconstruct, Unresolved, njoy

from example_tools import binary, check, example, tape, text


def test_pu241_unresr() -> None:
    e = example("pu241-unresr")
    r = e | Reconstruct(tolerance=0.02, label="pendf tape for pu-241 from endf/b-vi.3",
                        description=["94-pu-241 from endf/b-vi.3",
                                     "processed by the njoy nuclear data processing system",
                                     "see original endf/b-iv tape for details of evaluation"])
    b = r | Broaden(temperatures=[293.6, 900.0, 2100.0], tolerance=0.02, bootstrap=True)
    sigma_zeros = [1e10, 1e5, 1e4, 1000.0, 100.0, 10.0, 1.0]
    u = b | Unresolved(sigma_zeros=sigma_zeros, detailed_listing=True)
    h = u | Heating(kerma=[302, 318, 402])
    p = h | ProbabilityTables(sigma_zeros=sigma_zeros, ladders=4)
    check("pu241-unresr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(u),
                           "tape25": binary(h), "tape26": binary(p), "tape29": text(p)})
