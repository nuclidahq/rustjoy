"""examples/sn119-heatr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, Heating, Reconstruct

from example_tools import binary, check, example, tape, text


def test_sn119_heatr() -> None:
    e = example("sn119-heatr")
    r = e | Reconstruct(label="pendf tape for ENDF/B-VIII Sn122")
    b = r | Broaden(temperatures=[296.0])
    h = b | Heating(kerma=[302, 402, 443, 444], listing="long")
    check("sn119-heatr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(h),
                          "tape30": text(h)})
