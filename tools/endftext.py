"""Build ENDF text records, sections and tapes for the variant generators.

A record is a list of 66-column lines. The numbers of the filler functions
are always the same ones.
"""


def num(x):
    """An 11-column ENDF number."""
    m, e = ("%.6e" % x).split("e")
    return ("%s%+d" % (m, int(e))).rjust(11) if abs(int(e)) < 10 else ("%s%+d" % (m[:-1], int(e))).rjust(11)


def body(v):
    return ["".join(num(w) for w in v[k:k + 6]) for k in range(0, len(v), 6)]


def cont(c1=0., c2=0., l1=0, l2=0, n1=0, n2=0):
    return [num(c1) + num(c2) + "%11d%11d%11d%11d" % (l1, l2, n1, n2)]


def ranges(n, inter):
    """The interpolation table: one law, or [(nbt, int), ...]."""
    v = [w for p in (inter if isinstance(inter, list) else [(n, inter)]) for w in p]
    return len(v) // 2, ["".join("%11d" % w for w in v[k:k + 6]) for k in range(0, len(v), 6)]


def tab1(c1, c2, l1, l2, pts, inter=2):
    nr, table = ranges(len(pts), inter)
    return cont(c1, c2, l1, l2, nr, len(pts)) + table + body([w for p in pts for w in p])


def tab2(c1, c2, l1, l2, nz, inter=2):
    nr, table = ranges(nz, inter)
    return cont(c1, c2, l1, l2, nr, nz) + table


def lst(c1, c2, l1, l2, v, n2=0):
    return cont(c1, c2, l1, l2, len(v), n2) + body(v)


def vals(n, k=0):
    """n numbers with different signs and exponents."""
    return [(-1) ** (i // 3) * (1 + ((i + k) * 37 % 89) / 10.) * 10. ** ((i * 7 + k) % 23 - 11) for i in range(n)]


def pts(n, k=0):
    """n points with energies that rise."""
    v = vals(n, k)
    return [(1.e-5 if i == 0 else 1.5e3 * i * (i + 1), abs(v[i])) for i in range(n)]


def section(mat, mf, mt, recs):
    """The lines of a section, with its SEND record."""
    n = 0
    out = []
    for r in recs:
        for x in r:
            n += 1
            out.append(x.ljust(66) + "%4d%2d%3d%5d\n" % (mat, mf, mt, n))
    return "".join(out) + " " * 66 + "%4d%2d%3d%5d\n" % (mat, mf, 0, 99999)


def material(mat, secs):
    """secs: [(mf, mt, records)] in order; adds the FEND and MEND records."""
    out, last = "", None
    for mf, mt, recs in secs:
        if last is not None and mf != last:
            out += " " * 66 + "%4d%2d%3d%5d\n" % (mat, 0, 0, 0)
        out += section(mat, mf, mt, recs)
        last = mf
    return out + " " * 66 + "%4d%2d%3d%5d\n" % (mat, 0, 0, 0) + " " * 66 + "%4d%2d%3d%5d\n" % (0, 0, 0, 0)


def tape(mats, title="made for a test"):
    return title.ljust(66) + "%4d%2d%3d%5d\n" % (1, 0, 0, 0) + "".join(mats) + " " * 66 + "%4d%2d%3d%5d\n" % (-1, 0, 0, 0)


def info(za, awr, ver=6, text=5, lrp=0, lfi=0, dic=((1, 451),), nsub=10):
    """MF1 MT451 for ENDF-4, 5 or 6. dic gives the (mf, mt) or (mf, mt,
    number of lines) of the dictionary; without it, the number is not right."""
    n = len(dic)
    words = [("comment line %d" % i).ljust(66) for i in range(text)]
    d = [" " * 22 + "%11d%11d%11d%11d" % (x[0], x[1], x[2] if len(x) > 2 else text + 5, 1) for x in dic]
    if ver == 4:
        return [cont(za, awr, lrp, lfi, 0, n), cont(0., 0., 0, 0, text, 0), words, d]
    if ver == 5:
        return [cont(za, awr, lrp, lfi, 0, 1), cont(0., 0., 0, 0, 0, 0), cont(0., 0., 0, 0, text, n), words, d]
    return [cont(za, awr, lrp, lfi, 0, 1), cont(0., 0., 0, 0, 0, 6), cont(1., 2.e7, 0, 0, nsub, 8),
            cont(0., 0., 0, 0, text, n), words, d]
