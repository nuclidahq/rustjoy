"""Shared tools of the example tests in this folder.

Each file test_NAME.py in this folder does the work of the NJOY input deck
examples/NAME/input with the operations of ``rustjoy`` (``Evaluation |
Reconstruct() | ...``). The modules that do not have an operation yet (ERRORR,
COVR, PLOTR, VIEWR, ACER, MATXSR, WIMSR, CCCCR) run with the functions of
``rustjoy.njoy`` on ``data.tape``. Then each file that the deck writes is compared with the
checksum of the NJOY2016 file in examples/NAME/reference.txt: the text ENDF
tapes byte for byte, and the binary tapes with the bytes that NJOY2016 fills
from uninitialised memory masked (as tests/examples.rs does).

The reference files are from Linux x86-64, so the comparison runs there
only. On other platforms the operations still run.
"""

from __future__ import annotations

import hashlib
import platform
import re
from pathlib import Path
from typing import Callable, Literal, Union

import rustjoy
from rustjoy import Broaden, Evaluation, Groupwise, Pointwise, Product, Reconstruct, njoy

Mode = Literal["text", "binary"]

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parent.parent.parent / "examples"
LINUX_X86_64 = platform.system() == "Linux" and platform.machine() in ("x86_64", "AMD64")

Output = Union[bytes, njoy.Tape, Evaluation, Pointwise, Groupwise, Product]


# ---------------------------------------------------------------------------
# The comparison


def reference(name: str) -> dict[str, str]:
    """The SHA-256 of each file in examples/NAME/reference.txt (or in its
    reference-pure-libm.txt, when the package is built with pure-libm)."""
    sums = {}
    path = EXAMPLES / name / "reference-pure-libm.txt"
    if not (rustjoy.PURE_LIBM and path.exists()):
        path = EXAMPLES / name / "reference.txt"
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 3 and not line.startswith("#"):
            sums[parts[2]] = parts[0]
    return sums


ACE_DATE = re.compile(rb"(?m)^(.{10}(?:...)?.{12} .{7}E.{3}   )\d\d/\d\d/\d\d$")


def text(x: Output) -> bytes:
    """A text tape: ENDF text for data, the bytes of a tape."""
    if isinstance(x, bytes):
        return x
    if isinstance(x, njoy.Tape):
        assert x.mode == "text"
        return x.to_bytes()
    return x.to_bytes()


def binary(x: Union[Evaluation, Pointwise, Groupwise, njoy.Tape]) -> bytes:
    """A binary (NJOY blocked binary) tape."""
    if isinstance(x, njoy.Tape):
        assert x.mode == "binary"
        return x.to_bytes()
    return x.to_bytes("njoy-binary")


def int_at(b: Union[bytes, bytearray], i: int) -> int:
    return int.from_bytes(b[i:i + 4], "little", signed=True)


def mask_binary(b: bytes) -> bytes:
    """Zero bytes 68..135 of the tape label and of each Hollerith card of
    MF1/MT451, as tests/common/mod.rs (mask_tape) does: NJOY2016 fills them
    from uninitialised memory."""
    out = bytearray(b)
    off, first, in_hol = 0, True, False
    while off + 4 <= len(out):
        n = int_at(out, off)
        d0 = off + 4
        if n < 0:
            break
        if n < 20 or d0 + 20 > len(out):
            first, in_hol = False, False
            off += 8 + n
            continue
        mf, mt, nb, nw = int_at(out, d0 + 4), int_at(out, d0 + 8), int_at(out, d0 + 12), int_at(out, d0 + 16)
        data = d0 + 20

        def zero(start: int) -> None:
            end = min(start + 136, len(out))
            for i in range(min(start + 68, end), end):
                out[i] = 0

        if first:
            if mf == 0 and mt == 0 and n == 20 + 136:
                zero(data)
                if nw != 17:
                    out[d0 + 16:d0 + 20] = bytes(4)
            first = False
        elif mf == 1 and mt == 451:
            # the cards follow the 6 words of the first record; each card is
            # 17 words (136 bytes)
            blocks = None
            if not in_hol and nw > 6 and (nw - 6) % 17 == 0 and n == 20 + 8 * nw:
                blocks = (data + 48, (nw - 6) // 17)
                in_hol = nb > 0
            elif in_hol and nw % 17 == 0:
                blocks = (data, nw // 17)
                in_hol = nb > 0
            if blocks is not None:
                for k in range(blocks[1]):
                    zero(blocks[0] + 136 * k)
        else:
            in_hol = False
        off += 8 + n
    return bytes(out)


def check(name: str, files: dict[str, bytes]) -> None:
    """The files have the NJOY2016 checksums of examples/NAME/reference.txt."""
    if not LINUX_X86_64:
        return
    sums = reference(name)
    bad = []
    for file, b in files.items():
        if b[:4] != b"" and len(b) >= 8 and int_at(b, 0) > 0 and int_at(b, 0) + 8 <= len(b) \
                and b[4 + int_at(b, 0):8 + int_at(b, 0)] == b[:4]:
            b = mask_binary(b)
        else:
            b = ACE_DATE.sub(rb"\1##/##/##", b)
        if hashlib.sha256(b).hexdigest() != sums[file]:
            bad.append(file)
    assert not bad, f"{name}: these files are not the NJOY2016 files: {', '.join(bad)}"


def example(name: str, file: str = "tape20") -> Evaluation:
    return Evaluation.from_file(EXAMPLES / name / file)


def tape(b: bytes) -> njoy.Tape:
    return njoy.Tape.from_bytes(b, "text")


def direct_text(data: Union[Pointwise, Groupwise], run: Callable[[Mode], njoy.Tape]) -> bytes:
    """The text tape of a module that writes text itself.

    When RECONR or MIXR write text, NJOY numbers the lines on from section
    to section; the operations (and MODER) start the numbers again in each
    section. The data is the same. So: the operations give the same binary tape
    as the NJOY function (``run("binary")``), and the text that the
    function writes is compared with NJOY2016.
    """
    assert data.tape.to_bytes() == run("binary").to_bytes()
    return run("text").to_bytes()


# ---------------------------------------------------------------------------
# Shared by more than one deck


def h2_pendf(name: str, label: str, tolerance: float, temperature: float) -> tuple[Evaluation, Pointwise,
                                                                                      Pointwise]:
    e = example(name)
    r = e | Reconstruct(tolerance=tolerance, label=label)
    return e, r, r | Broaden(temperatures=[temperature], tolerance=tolerance)


def h2_covr_plots(t24: njoy.Tape) -> tuple[njoy.Tape, njoy.Tape]:
    t35 = njoy.covr(t24, cases=[(128, 1, 128, 1), (128, 2, 128, 2), (128, 2, 128, 102)], icolor=1)
    t36 = njoy.covr(t24, cases=[(128,)], icolor=2, levels=[0.05, 0.3, 0.7, 1.0], epmin=1e3)
    assert t35 is not None and t36 is not None
    return t35, t36


def join(tapes: list[bytes]) -> bytes:
    """One text tape of the materials of text tapes: the tape label of the
    first, the materials of each, the tape end of the last (as a deck that
    does more than one material in one module run writes them)."""
    lines = [t.splitlines(keepends=True) for t in tapes]
    out = lines[0][:-1]
    for x in lines[1:-1]:
        out += x[1:-1]
    return b"".join(out + lines[-1][1:])
