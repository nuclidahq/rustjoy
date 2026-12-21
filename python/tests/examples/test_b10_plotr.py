"""examples/b10-plotr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from rustjoy import Broaden, Reconstruct, njoy

from example_tools import binary, check, example, tape, text

if TYPE_CHECKING:
    from rustjoy.njoy import PlotrCurve, PlotrData


def test_b10_plotr() -> None:
    e = example("b10-plotr")
    r = e | Reconstruct(tolerance=0.01, label="pendf for b-10 plotr example")
    b = r | Broaden(temperatures=[600.0], tolerance=0.01)

    def data(tape: int, mf: int, mt: int, temperature: float = 0.0, nth: int = 0, ntp: int = 0) -> PlotrData:
        return {"iverf": 6, "tape": tape, "mat": 525, "mf": mf, "mt": mt, "temperature": temperature, "nth": nth,
                "ntp": ntp}

    curves: list[PlotrCurve] = [
        dict(iplot=1, axes=dict(title1="<b>-10 (n,alpha) and capture", title2="endf, 0 k and 600 k",
                                itype=4, jtype=0, igrid=2, ileg=1, x=(1e-5, 2e7, 1)),
             data=data(0, 3, 107), legend="endf"),
        dict(iplot=2, data=data(1, 3, 107, temperature=600), icon=0, isym=0, idash=1, iccol=3, legend="600 k"),
        dict(iplot=3, data=data(0, 3, 102), icon=0, isym=0, idash=2, iccol=1, legend="capture"),
        dict(iplot=1, axes=dict(title1="<b>-10 elastic", title2="600 k vs endf", itype=1, x=(1e5, 2e7, 5e6)),
             data=data(1, 3, 2, temperature=600, nth=1, ntp=3), second=data(0, 3, 2, temperature=0, nth=1, ntp=1)),
        dict(iplot=1, axes=dict(title1="<b>-10 elastic angular distribution", title2=" ", itype=-1, jtype=2,
                                y=(1e6, 2e7, 5e6)),
             data=data(0, 4, 2)),
    ]
    plot = njoy.plotr([tape(e.to_bytes()), tape(b.to_bytes())], curves=curves)
    ps = njoy.viewr(plot)
    check("b10-plotr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(b),
                        "tape31": text(plot), "tape32": text(ps)})
