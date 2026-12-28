#!/usr/bin/env python3
"""Put the static `rustjoy` program in a wheel, as its `rustjoy` command.

    wheel_command.py WHEEL PROGRAM

maturin makes a command that starts Python first, which takes about 20 ms. With the program itself in the wheel, `pip install rustjoy` gives the same
command as the release on GitHub. `python -m rustjoy` does not change. The wheel
is changed in its place.
"""

import base64
import hashlib
import os
import sys
import zipfile


def main(wheel: str, program: str) -> None:
    with open(program, "rb") as f:
        code = f.read()
    if code[:4] != b"\x7fELF":
        sys.exit(f"{program} is not a Linux program")
    with zipfile.ZipFile(wheel) as z:
        files = [(i, z.read(i)) for i in z.infolist()]
    info = next(i.filename.split("/")[0] for i, _ in files if i.filename.endswith(".dist-info/RECORD"))
    record, points = f"{info}/RECORD", f"{info}/entry_points.txt"
    command = f"{info.removesuffix('.dist-info')}.data/scripts/rustjoy"
    names = [i.filename for i, _ in files]
    if command in names:
        sys.exit(f"{wheel} has the program already")
    # this command is the only entry point of the package
    if [t.split() for i, t in files if i.filename == points] != [
        [b"[console_scripts]", b"rustjoy=rustjoy._cli:main"]
    ]:
        sys.exit(f"{wheel}: the entry points are not as expected")
    new = zipfile.ZipInfo(command, next(i.date_time for i, _ in files))
    new.external_attr = 0o100755 << 16
    kept = [(i, t) for i, t in files if i.filename not in (record, points)] + [(new, code)]
    lines = []
    for i, t in kept:
        digest = base64.urlsafe_b64encode(hashlib.sha256(t).digest()).rstrip(b"=").decode()
        lines.append(f"{i.filename},sha256={digest},{len(t)}\n")
    lines.append(f"{record},,\n")
    kept.append((next(i for i, _ in files if i.filename == record), "".join(lines).encode()))
    part = wheel + ".part"
    with zipfile.ZipFile(part, "w") as z:
        for i, t in kept:
            z.writestr(i, t, zipfile.ZIP_DEFLATED, 9)
    os.replace(part, wheel)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
