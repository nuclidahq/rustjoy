"""examples/sn119-resxsr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, Reconstruct, Resxs, njoy, resxs

from example_tools import binary, check, direct_text, example, tape, text


def test_sn119_resxsr() -> None:
    e = example("sn119-resxsr")
    r = e | Reconstruct(label="pendf tape for sn-119")
    t21 = direct_text(r, lambda mode: njoy.reconr(e.tape, mat=5046, err=0.001, label="pendf tape for sn-119",
                                                  output=mode))
    b = r | Broaden(temperatures=[293.6, 600.0])
    # The deck broadens the text tape21 (7 digits); the operations broaden the
    # binary data (all digits), so tape22 is not the same. The RESXS file
    # is made from the binary data in both cases ("resxsr 30 / ... 22", and
    # tape22 is binary in a deck that writes binary): compare the NJOY
    # function on the same data.
    t22 = njoy.broadr(e.tape, r.tape, mat=5046, temperatures=[293.6, 600.0], errthn=0.001)
    assert b.tape.to_bytes() == t22.to_bytes()
    # NJOY keeps the first 12 characters of the user name; the operation refuses
    # a longer one
    x = resxs([("sn119", b)], Resxs(min_energy=1.0, max_energy=1000.0, user="rustjoy exam", version=1,
                                    text=["sn-119 from endf/b-viii.0"]))
    check("sn119-resxsr", {"tape21": t21})
    assert x.to_bytes() == njoy.resxsr([t22], materials=[("sn119", 5046, 0)], maxt=2, efirst=1, elast=1000,
                                       eps=0.001, user="rustjoy example", version=1,
                                       text=["sn-119 from endf/b-viii.0"]).to_bytes()
