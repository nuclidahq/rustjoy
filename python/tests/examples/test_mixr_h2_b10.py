"""examples/mixr-h2-b10/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Mix, Pointwise, Reconstruct, mix, njoy

from example_tools import check, direct_text, example, tape, text


def test_mixr_h2_b10() -> None:
    e20, e30 = example("mixr-h2-b10"), example("mixr-h2-b10", "tape30")
    h2 = e20 | Reconstruct(label="pendf tape for h-2")
    b10 = e30 | Reconstruct(label="pendf tape for b-10")
    t21 = direct_text(h2, lambda mode: njoy.reconr(e20.tape, mat=128, err=0.001, label="pendf tape for h-2",
                                                   output=mode))
    t31 = direct_text(b10, lambda mode: njoy.reconr(e30.tape, mat=525, err=0.001, label="pendf tape for b-10",
                                                    output=mode))
    # The deck mixes the text tapes 21 and 31: read them back as the deck does
    parts = [(Pointwise.from_bytes(t21), 0.99), (Pointwise.from_bytes(t31), 0.01)]
    m = mix(parts, Mix(temperature=0.0, description="99% h-2 and 1% b-10 (atom fractions)"))
    check("mixr-h2-b10", {"tape21": t21, "tape31": t31, "tape40": text(m)})
