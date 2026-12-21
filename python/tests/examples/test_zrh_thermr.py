"""examples/zrh-thermr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, Reconstruct, Thermal

from example_tools import binary, check, example, tape, text


def test_zrh_thermr() -> None:
    zr = example("zrh-thermr")
    law = example("zrh-thermr", "tape30")
    r = zr | Reconstruct(label="reconr/pendf tape for 4025")
    b = r | Broaden(temperatures=[296.0])
    step = Thermal(law=law, reaction=227, angle_bins=20, elastic=False, layout="energy-angle-energy", atoms=1,
                   max_energy=1.00022, detailed_listing=True)
    t24 = b | step
    t25 = b | step.replace(layout="energy-energy-angle")
    check("zrh-thermr", {"tape21": binary(zr), "tape22": binary(r), "tape23": binary(b), "tape24": binary(t24),
                         "tape25": binary(t25), "tape31": binary(law), "tape34": text(t24), "tape35": text(t24)})
