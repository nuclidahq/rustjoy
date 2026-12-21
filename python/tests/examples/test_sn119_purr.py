"""examples/sn119-purr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, ProbabilityTables, Reconstruct

from example_tools import binary, check, example, tape, text


def test_sn119_purr() -> None:
    e = example("sn119-purr")
    r = e | Reconstruct(label="reconr/pendf tape for 5046")
    b = r | Broaden(temperatures=[293.6])
    p = b | ProbabilityTables(ladders=4)
    check("sn119-purr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": binary(p),
                         "tape34": text(p)})
