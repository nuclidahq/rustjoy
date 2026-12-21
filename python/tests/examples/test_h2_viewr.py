"""examples/h2-viewr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import njoy

from example_tools import binary, check, example, tape, text, h2_pendf, h2_covr_plots


def test_h2_viewr() -> None:
    e, r, b = h2_pendf("h2-viewr", "pendf for h-2 viewr example", 0.01, 300.0)
    t24 = njoy.errorr(e.tape, b.tape, mat=128, ign=3, output="text")
    t35, t36 = h2_covr_plots(t24)
    check("h2-viewr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape24": text(t24),
                       "tape35": text(t35), "tape36": text(t36), "tape37": text(njoy.viewr(t35))})
