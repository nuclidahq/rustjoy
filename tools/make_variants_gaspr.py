#!/usr/bin/env python3
"""Make extra GASPR cases with other materials and input options.

Each case runs the Fortran RECONR (and for some cases BROADR, MODER or a
first GASPR) on a neutron ENDF file from the NJOY2016 test resources
(pre.input, loose tolerance to keep it fast) and then GASPR on the PENDF
tape (run.input). GASPR reads the first material of the ENDF tape, so the
first material is used for the multi-material tapes (t404, t511).

  *_g      every neutron file: one temperature, text tapes
  *_t      three temperatures (BROADR)
  *_bin    blocked-binary PENDF tapes (MODER)
  *_again  a second GASPR on a tape that has gas data (old data deleted)
  mt_*     tapes made with endftext.py: every reaction that GASPR knows
           (MT 5 to 200, and the levels with a flag LR), for light and heavy
           targets, incident neutrons, protons and alphas, ENDF-4, 5 and 6,
           two temperatures, gas data on the input tape
  yld_*    the same with MF6 MT5 (yields for each energy, all File 6 laws)
  err_mode text input and binary output (error exit)

Usage: make_variants_gaspr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

from endftext import cont, info, lst, material, tab1, tab2, tape, vals

MORE = ["J33Pu239", "J33U235", "J33U238", "e6pu241c", "eni61", "t404", "t511"]
SOME = ["n-005_B_010-ENDF8.0.endf", "n-026_Fe_056-JEFF3.3.endf", "n-072_Hf_177-TENDL2021.endf",
        "n-092_U_235-ENDF8.0.endf", "n-082_Pb_208-TENDL2021.endf", "eni61"]


def first_mat(path):
    with open(path, errors="replace") as f:
        f.readline()
        return int(f.readline()[66:70])


def reconr(mat, nout=21):
    return "reconr\n 20 %d/\n 'gaspr variant'/\n %d 0/\n .01/\n 0/\n" % (nout, mat)


def gaspr(nendf, nin, nout):
    return "gaspr\n %d %d %d/\n" % (nendf, nin, nout)


GRID = [(1.e-5 if i == 0 else 10. ** (i / 10. - 5)) for i in range(120)] + [1.e7 + 5.e4 * i for i in range(201)]


def made(za, ver=6, nsub=10, mf6=None, temps=1, gas=False, levels=None, text=5):
    """An ENDF tape with all reactions, for the ENDF and the PENDF unit."""
    awr = max(1, za % 1000 - .01)
    if levels is None:
        levels = (600, 649, 650, 699, 700, 749, 750, 799, 800, 849) if ver == 6 else \
            (700, 718, 720, 738, 740, 758, 760, 768, 780, 798)
    lr = {51 + i: v for i, v in enumerate((0, 22, 23, 24, 25, 28, 29, 30, 32, 33, 34, 35, 36, 39, 40, 31))}
    mts = [m for m in range(1, 201) if (m <= 50 or m in lr or m in (90, 91) or m > 91)]
    mts += [201, 202] + ([203, 207] if gas else []) + [301, 444] + list(levels)
    mats = []
    for t in range(temps):
        sec = []
        for m in mts:
            grid = [e for e in GRID if m <= 4 or m == 102 or e >= 1.e5 * (1 + m % 37)]
            x = [(e, (1 + t) * (1 + m % 7) * (1. + i % 5) / 8.) for i, e in enumerate(grid)]
            if grid[0] > 1.e-5:
                x[0] = (x[0][0], 0.)
            sec.append((3, m, [cont(za, awr), tab1(0., -1.e6, 0, lr.get(m, 0), x)]))
        i = info(za, awr, ver, text=text, dic=[(1, 451), (6, 5)] if mf6 else [(1, 451)], nsub=nsub)
        secs = [(1, 451, i), (2, 151, [cont(za, awr, 0, 0, 1, 0), cont(za, 1., 0, 0, 1, 0),
                                       cont(1.e-5, 2.e7, 0, 0, 0, 0), cont(0., .5, 0, 0, 0, 0)])] + sec
        if mf6:
            secs.append((6, 5, [cont(za, awr, 0, 2, len(mf6), 0)] + [r for sub in mf6 for r in sub]))
        mats.append(material(1234, secs))
    return tape(mats)


def yields(np=2):
    """The subsections of MF6 MT5: each gas, and each law."""
    def y(izap, law, n=30, k=0):
        return tab1(izap, 1., 0, law, [(1.e5 + 1.e6 * i, .1 * (1 + (i + k) % 9)) for i in range(n)])
    seven = [tab2(0, 0, 0, 0, 2)] + [r for e in (1.e6, 2.e7) for r in
                                     (tab2(0, e, 0, 0, 2), tab1(0, -1., 0, 0, [(1.e4 * i, 1. - i / (np - 1.)) for i in range(np)]),
                                      tab1(0, 1., 0, 0, [(0., 1.), (1.e6, 0.)]))]
    one = [tab2(0, 0, 1, 2, 2), lst(0, 1.e6, 0, 0, vals(400)), lst(0, 2.e7, 0, 0, vals(8))]
    return [[y(1, 7)] + seven, [y(1001, 1)] + one, [y(1002, 2)] + one, [y(1003, 5)] + one,
            [y(2003, 6), cont(4., 3., 0, 0, 0, 3)], [y(2004, 0, k=3)], [y(0, 3)], [y(7014, 4)]]


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    n = 0

    def case(name, f, pre_in, run_in):
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists (nothing is deleted)" % d)
        os.makedirs(os.path.join(d, "tapes"))
        os.symlink(os.path.join(res, f), os.path.join(d, "tapes", "tape20"))
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write(pre_in + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    def two(name, text, run_in, pre_in="moder\n 20 21/\n"):
        nonlocal n
        d = os.path.join(corpus, name)
        os.makedirs(os.path.join(d, "tapes"))
        with open(os.path.join(d, "tapes", "tape20"), "w") as fo:
            fo.write(text)
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write(pre_in + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    for za in (1001, 1002, 1003, 2003, 2004, 3006, 3007, 4009, 5010, 5011, 6000, 6012, 7014, 8016, 26056, 94238):
        two("mt_%d" % za, made(za), gaspr(20, 21, 22))
    for name, nsub, za in (("p", 10010, 6012), ("a", 20040, 4009), ("g", 0, 8016), ("d", 10020, 3006)):
        two("mt_%s_%d" % (name, za), made(za, nsub=nsub), gaspr(20, 21, 22))
    for ver in (4, 5):
        two("mt_v%d" % ver, made(7014, ver), gaspr(20, 21, 22))
        two("mt_v%d_gas" % ver, made(7014, ver, gas=True), gaspr(20, 21, 22))
    two("mt_temps", made(6012, temps=3, gas=True), gaspr(20, 21, 22))
    two("mt_again", made(6012, temps=2), gaspr(20, 21, 23), "moder\n 20 22/\n" + gaspr(20, 22, 21))
    two("mt_bin", made(6012, temps=2, gas=True), gaspr(-22, -21, -23), "moder\n 20 -21/\nmoder\n 20 -22/\n")
    two("mt_nolev", made(8016, levels=()), gaspr(20, 21, 22))
    y = yields()
    y1 = lambda izap, law: tab1(izap, 1., 0, law, [(1.e5 + 1.e4 * i, 1. + i % 3) for i in range(200)])  # noqa: E731
    two("yld_all", made(8016, mf6=y), gaspr(20, 21, 22))
    two("yld_temps", made(8016, mf6=y, temps=2, gas=True), gaspr(20, 21, 22))
    two("yld_p", made(4009, mf6=y, nsub=10010), gaspr(20, 21, 22))
    two("yld_long", made(8016, mf6=[[y1(1001, 0)], [y1(2004, 3)], [y1(0, 4)]] + yields(400)[:1], text=60),
        gaspr(20, 21, 22))
    for k in range(len(y)):
        two("yld_%d" % k, made(26056, mf6=y[k:k + 1], levels=()), gaspr(20, 21, 22))

    files = sorted(f for f in os.listdir(res) if f.startswith("n-")) + MORE
    for f in files:
        mat = first_mat(os.path.join(res, f))
        name = f.split("-ENDF")[0].split("-tendl")[0].split("-TENDL")[0].split("-JEFF")[0]
        name = name.split("-IRDFF")[0].split("-beta")[0].replace("-", "_")
        if f.endswith("JEFF3.3.endf"):
            name += "j"
        elif f.endswith("TENDL19.endf"):
            name += "t"
        elif f.endswith("ENDF7.1.endf"):
            name += "7"
        case(name + "_g", f, reconr(mat), gaspr(20, 21, 22))
        if f in SOME:
            case(name + "_t", f, reconr(mat, 22) +
                 "broadr\n 20 22 21/\n %d 3 0 0 0./\n .01/\n 300 900 1800/\n 0/\n" % mat,
                 gaspr(20, 21, 22))
            case(name + "_bin", f, reconr(mat) + "moder\n 21 -23/\n", gaspr(20, -23, -24))
            case(name + "_again", f, reconr(mat, 22) + gaspr(20, 22, 21), gaspr(20, 21, 23))
    f = "n-026_Fe_058-ENDF8.0-Beta4.endf"
    case("err_mode", f, reconr(first_mat(os.path.join(res, f))), gaspr(20, 21, -22))
    print("%d cases in %s" % (n, corpus))


if __name__ == "__main__":
    main()
