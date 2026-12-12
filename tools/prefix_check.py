#!/usr/bin/env python3
"""Check a module that is only partly ported: run the port on each case
(the tapes come from the pre/ directory of a compare.py work dir) and
check that its listing, up to the 'not ported yet' error, is the same as
the first lines of the Fortran listing.

Usage: prefix_check.py RUST_BIN FF_WORK_DIR OUT_DIR [case ...]
"""
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import mask_text  # noqa: E402


def lines(b):
    return mask_text(b).decode("latin-1").split("\n")


def main():
    rust, ff, out = sys.argv[1:4]
    cases = sys.argv[4:] or sorted(os.listdir(ff))
    for case in cases:
        pre = os.path.join(ff, case, "pre")
        ft = os.path.join(ff, case, "fortran")
        if not os.path.isfile(os.path.join(ft, "output")):
            print("%-10s no fortran output" % case)
            continue
        d = os.path.join(out, case)
        os.makedirs(d)
        for f in os.listdir(pre):
            if f.startswith("tape") or f == "run.input":
                shutil.copy(os.path.join(pre, f), d)
        with open(os.path.join(d, "run.input"), "rb") as fi:
            p = subprocess.run([rust], stdin=fi, stdout=subprocess.PIPE, stderr=subprocess.PIPE, cwd=d)
        ro = lines(open(os.path.join(d, "output"), "rb").read())
        fo = lines(open(os.path.join(ft, "output"), "rb").read())
        msg = ""
        for i, l in enumerate(ro):
            if "is not ported yet" in l:
                msg = l.split("***")[-1].strip()
                ro = ro[:i]
                # the blank line that error() writes before its message
                if ro and ro[-1] == "":
                    ro = ro[:-1]
                break
        same = fo[:len(ro)] == ro
        if not same:
            k = next(i for i, (a, b) in enumerate(zip(ro, fo)) if a != b) if any(a != b for a, b in zip(ro, fo)) else min(len(ro), len(fo))
            print("%-10s DIFF at line %d: rust %r fortran %r" % (case, k + 1, ro[k] if k < len(ro) else None, fo[k] if k < len(fo) else None))
        else:
            print("%-10s prefix ok (%d of %d lines) rc=%d %s" % (case, len(ro), len(fo), p.returncode, msg))


if __name__ == "__main__":
    main()
