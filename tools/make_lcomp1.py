#!/usr/bin/env python3
"""Make a synthetic ENDF file with MF32 LRF=7 LCOMP=1 from one with
LRF=7 LCOMP=2.

No evaluation in the NJOY2016 test resources has MF32 LRF=7 LCOMP=1, so
this script converts one. The MF32 section is written in the layout that
ERRORR `rpxsamm` reads for LCOMP=1:

    HEAD, CONT (isotope), CONT (range), CONT (SPI, AP, 0, LCOMP=1, NJS, 0),
    CONT (0, 0, 0, 0, NSRS=1, NLRS=0), CONT (0, 0, NJSX, 0, 0, 0),
    NJS LIST records (the resonance parameters of each spin group),
    LIST (0, 0, 0, 0, N*(N+1)/2, N): the upper triangle of the covariance
    matrix of the N parameters, SEND.

The covariance matrix is made from the LCOMP=2 data: the standard
deviations and the compact correlation matrix (as rpxsamm reads them).
All other sections are copied without change. Only one isotope and one
energy range in MF32 are supported.

Usage: make_lcomp1.py IN_ENDF OUT_ENDF
"""
import math
import sys


def fnum(s):
    s = s.strip()
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:
        pass
    # ENDF floats without 'E': 1.234567+5, 1.0-5
    for i in range(len(s) - 1, 0, -1):
        if s[i] in "+-" and s[i - 1] not in "eE":
            return float(s[:i] + "e" + s[i:])
    raise ValueError(s)


def fint(s):
    s = s.strip()
    return int(float(s)) if s else 0


def cont(line):
    f = [line[11 * i:11 * i + 11] for i in range(6)]
    return fnum(f[0]), fnum(f[1]), fint(f[2]), fint(f[3]), fint(f[4]), fint(f[5])


def values(line):
    return [fnum(line[11 * i:11 * i + 11]) for i in range(6)]


def fmt(x):
    """ENDF 11-column float: as many digits as fit."""
    if x == 0:
        return " 0.000000+0"
    for nd in (6, 5, 4):
        m, e = ("%.*e" % (nd, x)).split("e")
        r = m + "%+d" % int(e)
        if len(r) <= 11:
            return r.rjust(11)
    raise ValueError(x)


def ifmt(i):
    return ("%d" % i).rjust(11)


def main(src, dst):
    lines = open(src).read().splitlines()
    mf32 = [i for i, l in enumerate(lines) if l[70:72].strip() == "32" and l[72:75].strip() == "151"]
    i0, i1 = mf32[0], mf32[-1] + 1
    sec = lines[i0:i1]
    ident = sec[0][66:70] + "32151"

    head, iso, rng, spi = sec[0], sec[1], sec[2], sec[3]
    c = cont(spi)
    assert c[3] == 2, "MF32 is not LCOMP=2"
    njs = c[4]
    p = 4

    def read_list(p):
        h = cont(sec[p])
        npl = h[4]
        nl = (npl + 5) // 6
        vals = []
        for k in range(nl):
            vals += values(sec[p + 1 + k])
        return h, vals[:npl], sec[p:p + 1 + nl], p + 1 + nl

    # particle pairs (not used by LCOMP=1)
    _, _, _, p = read_list(p)
    plists = []
    sdev = []
    for _ in range(njs):
        h, _, _, p = read_list(p)          # channels
        nch = h[5]
        h2, v, raw, p = read_list(p)       # parameters
        nx = h2[5]
        plists.append(raw)
        for i1_ in range(nx):
            for i2 in range(1 + nch):
                sdev.append(v[i1_ * 12 + 6 + i2])
    npar = len(sdev)
    # compact correlations
    h = cont(sec[p])
    nd = h[2] or 2
    nm = h[4]
    p += 1
    corr = {}
    # INTG layout: (2I5, 1X, 18I3), (2I5, 1X, 13I4), (2I5, 1X, 11I5),
    # (2I5, 1X, 9I6) or (2I5, 8I7) for NDIGIT 2 to 6
    width = {2: 3, 3: 4, 4: 5, 5: 6, 6: 7}[nd]
    nk = {2: 18, 3: 13, 4: 11, 5: 9, 6: 8}[nd]
    start = 10 if nd == 6 else 11
    for _ in range(nm):
        l = sec[p]
        p += 1
        ii = int(l[0:5])
        jj = int(l[5:10])
        for k in range(nk):
            fld = l[start + width * k:start + width * (k + 1)].strip()
            j = jj + k
            if j >= ii:
                break
            if fld and int(fld) != 0:
                kij = int(fld)
                fact = 2 * 10 ** nd
                r = (2 * kij + 1) / fact if kij > 0 else -(-2 * kij + 1) / fact
                corr[(ii, j)] = r
    rest = sec[p:]

    out = [head, iso, rng]
    n2 = cont(spi)[5]
    out.append(spi[:33] + ifmt(1) + ifmt(njs) + ifmt(n2) + spi[66:])
    out.append(fmt(0) + fmt(0) + ifmt(0) + ifmt(0) + ifmt(1) + ifmt(0) + ident)
    out.append(fmt(0) + fmt(0) + ifmt(njs) + ifmt(0) + ifmt(0) + ifmt(0) + ident)
    for raw in plists:
        out += raw
    cov = []
    for i in range(1, npar + 1):
        for j in range(i, npar + 1):
            r = 1.0 if i == j else corr.get((j, i), 0.0)
            cov.append(r * sdev[i - 1] * sdev[j - 1])
    out.append(fmt(0) + fmt(0) + ifmt(0) + ifmt(0) + ifmt(len(cov)) + ifmt(npar) + ident)
    for k in range(0, len(cov), 6):
        out.append("".join(fmt(x) for x in cov[k:k + 6]).ljust(66) + ident)
    out += rest
    new = lines[:i0] + out + lines[i1:]
    # line numbers in columns 76-80 are dropped for changed lines
    open(dst, "w").write("\n".join(l[:75] for l in new) + "\n")
    return npar, len(corr)


if __name__ == "__main__":
    print("npar=%d correlations=%d" % main(sys.argv[1], sys.argv[2]))
