"""Small fake ENDF text tapes, made in memory for the unit tests.

A fake material has only its MF1/MT451 header (ZA, AWR, NSUB and the
temperature) and one line for each section. That is enough for the data
types and the checks of the operations, which read the headers only. No NJOY
module can run on these tapes, and the unit tests do not run one.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Sequence

from rustjoy import Evaluation, Library, Pointwise

NEUTRON = 10
PHOTON = 3
THERMAL_SCATTERING = 12


@dataclass(frozen=True)
class Fake:
    """One material: MAT, ZA, NSUB, one block for each temperature, and the
    sections (MF, MT) of each block after MF1/MT451."""

    mat: int = 128
    za: float = 1002.0
    nsub: int = NEUTRON
    temperatures: Sequence[float] = (0.0,)
    sections: Sequence[tuple[int, int]] = field(default=((3, 1), (3, 2)))

    def but(self, **changes: object) -> Fake:
        return replace(self, **changes)  # type: ignore[arg-type]

    def lines(self) -> list[str]:
        out = []
        for t in self.temperatures:
            head = [
                [f(self.za), f(2.0 * self.za / 1000.0), i(0), i(0), i(0), i(0)],
                [f(0.0), f(0.0), i(0), i(0), i(0), i(6)],
                [f(1.0), f(2.0e7), i(0), i(0), i(self.nsub), i(8)],
                [f(t), f(0.0), i(0), i(0), i(0), i(0)],
            ]
            for n, h in enumerate(head):
                out.append(line(h, self.mat, 1, 451, n + 1))
            out.append(line(BLANK, self.mat, 1, 0, 99999))
            out.append(line(BLANK, self.mat, 0, 0, 0))
            for mf, mt in self.sections:
                out.append(line([f(self.za), f(1.0), i(0), i(0), i(0), i(0)], self.mat, mf, mt, 1))
                out.append(line(BLANK, self.mat, mf, 0, 99999))
            out.append(line(BLANK, 0, 0, 0, 0))
        return out

    def bytes(self) -> bytes:
        return tape_of([self])

    def evaluation(self) -> Evaluation:
        return Evaluation.from_bytes(self.bytes())

    def pointwise(self) -> Pointwise:
        return Pointwise.from_bytes(self.bytes())


H2 = Fake()
FE56 = Fake(mat=2631, za=26056.0)


def tape_of(materials: Sequence[Fake]) -> bytes:
    """One text tape with the materials, in order."""
    lines = [f"{' fake tape':<66}{1:>4}{0:>2}{0:>3}{0:>5}"]
    for m in materials:
        lines += m.lines()
    lines.append(line(BLANK, -1, 0, 0, 0))
    return ("\n".join(lines) + "\n").encode()


def library(materials: Sequence[Fake]) -> Library:
    return Library.from_bytes(tape_of(materials))


def f(x: float) -> str:
    """An ENDF number field (11 characters)."""
    return f"{x:.5E}".rjust(11)


def i(n: int) -> str:
    return str(n).rjust(11)


BLANK = [f(0.0), f(0.0), i(0), i(0), i(0), i(0)]


def line(fields: Sequence[str], mat: int, mf: int, mt: int, ns: int) -> str:
    return "".join(fields) + f"{mat:>4}{mf:>2}{mt:>3}{ns:>5}"
