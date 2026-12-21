"""examples/fe-groupr/input written with the operations of rustjoy, compared with
NJOY2016 (see example_tools.py)."""

from __future__ import annotations

from rustjoy import Broaden, GroupAverage, Reconstruct

from example_tools import EXAMPLES, binary, check, example, text


def fe_groups() -> list[float]:
    """The 141 group bounds of examples/fe-groupr/input."""
    lines = (EXAMPLES / "fe-groupr" / "input").read_text().splitlines()
    i = [line.strip() for line in lines].index("140 /")
    v: list[float] = []
    for line in lines[i + 1:]:
        v += [float(x) for x in line.replace("/", " ").split()]
        if line.rstrip().endswith("/"):
            break
    assert len(v) == 141
    return v


def test_fe_groupr() -> None:
    e = example("fe-groupr")
    r = e | Reconstruct(tolerance=0.1, label="PENDF for data from IRDF2")
    b = r | Broaden(temperatures=[300.0], tolerance=0.001, max_energy=6e7, max_tolerance=0.003,
                    start_temperature=293.6)
    group = GroupAverage(groups=fe_groups(), weight="constant", legendre_order=0, temperatures=[300.0],
                         title="Fe Reactions", detailed_listing=True, reactions=[(10, None)])
    g31 = b | group
    g32 = b | group.replace(reactions=[(40240510, 5), (40250540, 5), (40250560, 5), (40260530, 5)])
    check("fe-groupr", {"tape21": binary(e), "tape22": binary(r), "tape23": binary(b), "tape31": text(g31),
                        "tape32": text(g32)})
