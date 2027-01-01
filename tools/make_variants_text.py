#!/usr/bin/env python3
"""Text variants: cases of the other corpora with letters that are not ASCII.

A Fortran character is a byte. NJOY2016 copies text without a look at its
encoding, and cuts it at a fixed number of bytes, also in the middle of a
UTF-8 letter. These variants check that rustjoy writes the same bytes.

From each corpus, the script takes up to 3 cases for each of 6 kinds:

  utf8    UTF-8 letters in the quoted text of the deck
  latin1  bytes from 80 to FF there (Latin-1 letters; they are not UTF-8)
  edge    the bytes A0 and 85 at the two ends of a text, after a "$" and in the
          last module name: Unicode has them as white space, Fortran does not;
          also a carriage return, which gfortran drops in quoted text
  cut0    a long text of two-byte letters, which starts at an even place
  cut1    the same at an odd place: one of the two is cut in a letter
  tape    letters of both kinds in the label and the descriptive text (MF1
          MT451) of the ENDF tapes

For VIEWR, the text is that of its input tape. The choice of the cases and of
the letters is always the same. Only cases with small tapes are used.

Usage: make_variants_text.py OUT_DIR CORPUS_DIR...
"""
import hashlib
import os
import random
import re
import shutil
import sys

PER_KIND = 3
MAX_BYTES = 1500000
# the synthetic RECONR data where NJOY2016 reads an unset value, and the LEAPR
# run of test 80, which takes minutes
SKIP = ("syn_", "80_")
KINDS = ("utf8", "latin1", "edge", "cut0", "cut1", "tape")
QUOTED = re.compile(rb"'([^'\n]*)'|\"([^\"\n]*)\"")
EDGES = (b"\xa0", b"\x85", b"\r")
LETTERS = [c.encode() for c in "\u00e9\u00fc\u00df\u00f8\u00c5\u00b5\u00b0\u00b2"]


def latin1(rng, last=0xFF):
    return rng.randint(0x80, last)


def change_text(data, kind, rng, last=0xFF):
    """Change the quoted texts of a deck or of a VIEWR input tape."""

    def change(m):
        quote = m.group(0)[:1]
        s = m.group(1) if m.group(1) is not None else m.group(2)
        if kind == "latin1":
            b = bytearray(s or b"abc")
            for _ in range(rng.randint(1, 3)):
                b[rng.randrange(len(b))] = latin1(rng, last)
            s = bytes(b)
        elif kind == "edge":
            a, b = rng.choice(EDGES), rng.choice(EDGES)
            s = a + s + b if s.strip() else b"$" + b
        elif kind == "utf8":
            for _ in range(rng.randint(1, 3)):
                i = rng.randint(0, len(s))
                s = s[:i] + rng.choice(LETTERS) + s[i:]
        else:
            n = rng.randint(0, min(len(s), 12))
            n += (n + int(kind[-1])) % 2
            s = (s + b"x" * 12)[:n] + b"".join(rng.choice(LETTERS) for _ in range(60))
        return quote + s + quote

    return QUOTED.sub(change, data)


def change_stop(deck, rng):
    """Make the last `stop` a name that is not a module."""
    i = deck.rfind(b"stop")
    return deck[:i] + rng.choice((b"stop\xa0", b"stop\x85", b"abc\xc3\xa0")) + deck[i + 4 :]


def change_tape(data, rng):
    """Change the text of an ENDF tape (columns 1 to 66); None if it has none."""
    lines = data.split(b"\n")
    if len(lines[0]) < 70 or b"\0" in data[:200]:
        return None

    def change(line):
        b = bytearray(line)
        for _ in range(rng.randint(1, 4)):
            k = rng.randrange(65)
            if rng.random() < 0.5:
                b[k] = latin1(rng)
            else:
                b[k : k + 2] = rng.choice(LETTERS)
        return bytes(b)

    lines[0] = change(lines[0])
    mat, k, found = None, 0, False
    for i, line in enumerate(lines[1:], 1):
        if line[70:75] != b" 1451":
            mat = None
            continue
        if line[66:70] != mat:
            mat, k = line[66:70], 0
        k += 1
        # the text comes after 4 number cards; the directory has only numbers
        if k > 4 and not re.match(rb"^[ \d+\-.E]*$", line[:66]):
            lines[i] = change(line)
            found = True
    return b"\n".join(lines) if found else None


def read(path):
    with open(path, "rb") as f:
        return f.read()


def write(path, data):
    with open(path, "wb") as f:
        f.write(data)


def variant(case, kind, rng):
    """The changed files of a case, or None if there is no text to change."""
    tapes = os.path.join(case, "tapes")
    files = {f: os.path.realpath(os.path.join(tapes, f)) for f in sorted(os.listdir(tapes))}
    files = {f: p for f, p in files.items() if os.path.isfile(p)}
    if sum(os.path.getsize(p) for p in files.values()) > MAX_BYTES:
        return None
    deck = read(os.path.join(case, "run.input"))
    if kind == "tape":
        new = {f: change_tape(read(p), rng) for f, p in files.items()}
        new = {os.path.join("tapes", f): b for f, b in new.items() if b is not None}
    elif deck.split()[0] == b"viewr":
        # the input tape, if pre.input does not make it
        f = "tape" + deck.split()[1].decode()
        # (in the symbol font, NJOY2016 takes the width of the bytes from E0
        # from outside its table)
        new = {os.path.join("tapes", f): change_text(read(files[f]), kind, rng, 0xDF)} if f in files else {}
    else:
        new = {"run.input": change_text(deck, kind, rng)} if QUOTED.search(deck) else {}
    if new and kind == "edge":
        new["run.input"] = change_stop(new.get("run.input", deck), rng)
    return new or None


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out = sys.argv[1]
    os.makedirs(out)
    total = 0
    for corpus in sys.argv[2:]:
        name = os.path.basename(os.path.normpath(corpus))
        cases = [c for c in os.listdir(corpus) if os.path.isfile(os.path.join(corpus, c, "run.input")) and not c.startswith(SKIP)]
        cases.sort(key=lambda c: hashlib.sha256(c.encode()).hexdigest())
        for kind in KINDS:
            n = 0
            for c in cases:
                if n == PER_KIND:
                    break
                src = os.path.join(corpus, c)
                new = variant(src, kind, random.Random(c + kind))
                if new is None:
                    continue
                dst = os.path.join(out, "%s_%s_%s" % (name, kind, c))
                shutil.copytree(src, dst, symlinks=True)
                for f, data in new.items():
                    p = os.path.join(dst, f)
                    os.remove(p)
                    write(p, data)
                n += 1
            total += n
    print("cases:", total)


if __name__ == "__main__":
    main()
