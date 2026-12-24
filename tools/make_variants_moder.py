#!/usr/bin/env python3
"""Make extra MODER cases from the ENDF files of the NJOY2016 test resources.

For every resource file (incident neutrons, photons, charged particles,
thermal scattering, photo-atomic, atomic relaxation, decay and covariance
data) two cases are made:

  <file>_tb   text -> binary   (run: moder 20 -21)
  <file>_bt   binary -> text   (pre: moder 20 -21 by the Fortran;
                                run: moder -21 22)

and a few material-selection (loop mode, nin=1) cases:

  sel_tt      two text tapes, one material each, onto a text tape
  sel_tb      the same onto a binary tape
  sel_bb      binary input tapes (made by the Fortran moder in pre.input)
  sel_same    two materials from the same tape in one call
  sel_order   materials in descending order (the error exit)
  sel_blank   a blank tape id
  sel_g*      materials from GENDF tapes (nin=2); sel_c* from ERRORR tapes
              (nin=3); and the error exits for a tape of the wrong kind

The files of the test resources do not have all ENDF formats. Tapes made
with endftext.py have the others, most with records longer than a page:

  fmt_*_tb, fmt_*_tt   text -> binary and text -> text (the binary tape goes
                       back to text in the same run)
  bad_*                a value that MODER refuses

Usage: make_variants_moder.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

from endftext import cont, info, lst, material, pts, section, tab1, tab2, tape, vals

SKIP = {"thermalscattering.ace"}


def mat_of(path):
    with open(path, errors="replace") as f:
        f.readline()
        line = f.readline()
    return int(line[66:70])


def case(corpus, name, tapes, pre, run):
    d = os.path.join(corpus, name)
    if os.path.exists(d):
        sys.exit("%s exists (nothing is deleted)" % d)
    os.makedirs(os.path.join(d, "tapes"))
    for t, src in tapes.items():
        if isinstance(src, tuple):  # ("text", the tape)
            with open(os.path.join(d, "tapes", t), "w") as f:
                f.write(src[1])
            continue
        os.symlink(src, os.path.join(d, "tapes", t))
    with open(os.path.join(d, "pre.input"), "w") as f:
        f.write(pre + "stop\n")
    with open(os.path.join(d, "run.input"), "w") as f:
        f.write(run + "stop\n")


def formats():
    """name: (ENDF version, [(mf, mt, records)])"""
    za, awr = 94238., 236.167
    L = 320                                   # more numbers than a page has
    long1, long2 = pts(L), pts(200, 5)

    def head(l1=0, l2=0, n1=0, n2=0):
        return cont(za, awr, l1, l2, n1, n2)

    def t1(l1=0, l2=0, n=4, k=0, c1=0., c2=0.):
        return tab1(c1, c2, l1, l2, pts(n, k))

    def li(n=6, l1=0, l2=0, n2=0, k=0, c1=0., c2=0.):
        return lst(c1, c2, l1, l2, vals(n, k), n2)

    def intg(nd, n):
        fmt = {2: (18, 3, 1), 3: (13, 4, 3), 4: (11, 5, 0), 5: (9, 6, 1), 6: (8, 7, 0)}[nd]
        return ["%5d%5d " % (i + 2, i + 1)
                + "".join("%*d" % (fmt[1], (i * 7 + j * 3) % 19 - 9) for j in range(fmt[0])) for i in range(n)]

    f = {}
    # File 1
    f["mf1_nu"] = 6, [(1, 452, [head(l2=1), li(4)]), (1, 455, [head(l2=1), li(6), li(1)]), (1, 456, [head(l2=1), li(1)])]
    f["mf1_nul"] = 6, [(1, 452, [head(l2=2), tab1(0, 0, 0, 0, long1)]),
                       (1, 455, [head(l2=2), li(L), tab1(0, 0, 0, 0, long1)]),
                       (1, 456, [head(l2=2), tab1(0, 0, 0, 0, long2)])]
    f["mf1_nup"] = 6, [(1, 452, [head(l2=1), li(L)]), (1, 455, [head(l2=1), li(6), li(L)]), (1, 456, [head(l2=1), li(L)])]
    f["mf1_453"] = 4, [(1, 453, [head(n1=2), li(L, n2=2), li(6), li(L), li(3, n2=0)]),
                       (1, 454, [head(l1=2), li(L), li(8)]),
                       (1, 457, [head(n2=2), li(6), li(L), li(12), li(L)])]
    f["mf1_458"] = 6, [(1, 458, [head(l2=0), li(18, n2=9)])]
    f["mf1_458p"] = 6, [(1, 458, [head(l2=0), li(L, l2=1, n2=9)])]
    f["mf1_458t"] = 6, [(1, 458, [head(l2=1, n2=2), li(18, l2=0, n2=9), t1(), tab1(0, 0, 0, 0, long1)])]
    f["mf1_460"] = 6, [(1, 460, [head(l1=1, n1=2), t1(), tab1(0, 0, 0, 0, long1)])]
    f["mf1_460l"] = 6, [(1, 460, [head(l1=2), li(7)])]
    f["mf1_v5"] = 5, [(1, 452, [head(l2=2), t1()])]
    f["mf1_v4"] = 4, [(1, 452, [head(l2=2), t1()])]

    # File 2: iso(l1, lfw) [range(lru, lrf, nro) ...]
    def rng(lru, lrf, nro=0, naps=0):
        return cont(1.e-5, 1.e3, lru, lrf, nro, naps)

    def f2(lfw, ner, recs, ver=6):
        return ver, [(2, 151, [head(n1=1), cont(za, 1., 0, lfw, ner, 0)] + recs)]
    f["mf2_urr"] = f2(1, 1, [rng(2, 1), li(L, n2=2), cont(236., 0., 0, 0, 2, 0), li(L), li(12),
                             cont(236., 0., 1, 0, 1, 0), li(12)])
    f["mf2_urr2"] = f2(0, 1, [rng(2, 2), cont(0., .9, 0, 0, 2, 0), cont(236., 0., 0, 0, 2, 0), li(L), li(12),
                              cont(236., 0., 1, 0, 1, 0), li(18)])
    f["mf2_urr1"] = f2(0, 1, [rng(2, 1), cont(0., .9, 0, 0, 2, 0), li(12), li(L)])
    f["mf2_urr3"] = f2(1, 1, [rng(2, 3), cont(0., .9, 0, 0, 1, 0), li(12), cont(0., 0., 0, 0, 2, 0), li(L), li(6)])
    f["mf2_aa"] = f2(0, 1, [rng(1, 4), cont(0., .9, 0, 0, 1, 0), li(12), cont(0., 0., 0, 0, 2, 0), li(L), li(12)])
    f["mf2_ap"] = f2(0, 2, [rng(1, 2, nro=1), t1(n=30), cont(0., .9, 0, 0, 1, 0), li(L),
                            rng(1, 3, nro=1), t1(n=5), cont(0., .9, 0, 0, 0, 0)])
    f["mf2_rml"] = f2(0, 1, [rng(1, 7), cont(0., .9, 0, 3, 4, 0), li(24, n2=2),
                             li(12, l1=0, l2=0, n2=2), li(L),
                             li(12, l1=3, l2=0, n2=2), li(12),
                             cont(0., 0., 0, 1, 0, 0), t1(), tab1(0, 0, 0, 0, long1),
                             cont(0., 0., 0, 2, 0, 0), li(L), cont(0., 0., 0, 3, 0, 0), li(5),
                             li(12, l1=1, l2=1, n2=2), li(12), cont(0., 0., 0, 1, 0, 0),
                             tab1(0, 0, 0, 0, long1), t1(), lst(0, 0, 0, 0, [1.]), tab1(0, 0, 0, 0, long1),
                             li(L, l1=0, l2=1, n2=2), li(12), li(3)])
    f["mf2_152"] = 6, [(2, 151, [head(n1=1), cont(za, 1., 0, 0, 1, 0), rng(0, 0), cont(0., .9, 0, 0, 0, 0)]),
                       (2, 152, [head(n2=3), li(L)]), (2, 153, [head(n2=3), li(L, k=2)])]

    # Files 3 to 6. LT is the number of lists for more temperatures (ENDF-4)
    f["mf3_lt"] = 4, [(3, 1, [head(), tab1(0, 0, 2, 0, long1), li(L), li(6)]), (3, 2, [head(), t1()])]
    f["mf4_leg"] = 6, [(4, 2, [head(l1=0, l2=1), cont(0., awr, 0, 1), tab2(0, 0, 0, 0, 2), li(L), li(4, l1=2), li(L), li(6)])]
    f["mf4_tab"] = 6, [(4, 2, [head(l1=0, l2=2), cont(0., awr, 0, 1), tab2(0, 0, 0, 0, 2),
                               tab1(0, 1.e3, 2, 0, long1), li(L), li(6), t1()])]
    f["mf4_both"] = 6, [(4, 2, [head(l1=0, l2=3), cont(0., awr, 0, 1), tab2(0, 0, 0, 0, 1), li(4),
                                tab2(0, 0, 0, 0, 2), tab1(0, 0, 0, 0, long1), t1()])]
    f["mf4_lvt"] = 5, [(4, 2, [head(l1=1, l2=1), li(L), tab2(0, 0, 0, 0, 1), li(4)]),
                       (4, 16, [head(l1=0, l2=0), cont(0., awr, 1, 1)]),
                       (4, 51, [head(l1=0, l2=1, n1=2), cont(0., awr, 1, 1), cont(0., awr, 0, 1), tab2(0, 0, 0, 0, 1), li(4)])]
    one = [t1(l2=5), tab1(0, 0, 0, 0, long1), tab1(0, 0, 0, 0, long2)]
    f["mf5_law"] = 6, [(5, 18, [head(n1=8)] + one + [tab1(0, 0, 0, 7, long1), tab1(0, 0, 0, 0, long1), t1(l2=9), t1(),
                                t1(l2=11), t1(), t1(), t1(l2=12), t1(), t1(l2=3), t1(l2=10), li(L),
                                t1(l2=1), tab2(0, 0, 0, 0, 2), tab1(0, 0, 0, 0, long1), t1()])]
    f["mf6_law"] = 6, [(6, 5, [head(l2=1, n1=8), tab1(1., .99, 0, 1, long1), tab2(0, 0, 1, 2, 2), li(L), li(4),
                               t1(l2=2), tab2(0, 0, 0, 0, 1), li(L), t1(l2=5), tab2(0, 0, 0, 0, 1), li(6),
                               t1(l2=6), cont(3., 0., 0, 0, 0, 3), t1(l2=0), t1(l2=3), t1(l2=4),
                               t1(l2=7), tab2(0, 0, 0, 0, 2), tab2(0, 1.e6, 0, 0, 2), tab1(0, 0, 0, 0, long1), t1(),
                               tab2(0, 2.e6, 0, 0, 1), t1()]),
                       (6, 18, [head(l2=1, n1=1), t1(l2=-5)])]
    # File 7
    b0, b1 = [1., 20.4, 1., 10., 0., 2.], [0., 3.7, 15.8, 0., 0., 1.]
    b2 = [1., 3.7, 15.8, 0., 0., 1.]

    def s7(b, ns=0):
        return lst(0., 0., 0, 0, b, ns)
    f["mf7_v6"] = 6, [(7, 2, [head(l1=1), tab1(296., 0, 2, 0, long1), li(L), li(6)]),
                      (7, 4, [head(l2=1), s7(b0 + b1, 1), tab2(0, 0, 0, 0, 2), tab1(296., 0, 2, 0, long1), li(L), li(6),
                              t1(), tab1(0, 0, 0, 0, long2), tab1(0, 0, 0, 0, long1)]),
                      (7, 451, [head(l1=2), li(L), li(6)])]
    f["mf7_inc"] = 6, [(7, 2, [head(l1=2), tab1(296., 0, 0, 0, long1)]),
                       (7, 4, [head(l2=1), s7(b0 + b2 + b1 + b2, 3), tab2(0, 0, 0, 0, 1), t1(), t1(), t1()])]
    f["mf7_mix"] = 6, [(7, 2, [head(l1=3), t1(l1=1), li(4), t1()]), (7, 4, [head(), s7([0.] + b0[1:])])]
    f["mf7_v4"] = 4, [(7, 4, [head(), s7(b0), tab2(0, 0, 0, 0, 1), t1(l1=1), li(4)])]
    # File 8
    f["mf8_dec"] = 6, [(8, 457, [head(n2=4), li(6), li(L), li(12, l1=0, n2=2), li(12), li(12),
                                 li(12, l1=1), tab1(0, 0, 0, 0, long1), li(12, l1=2, n2=1), li(12), t1(), li(6, l1=0)])]
    f["mf8_dec0"] = 5, [(8, 457, [head(n2=0), li(6), li(12)])]
    f["mf8_fpy"] = 6, [(8, 454, [head(l1=2), li(L), li(8)]), (8, 459, [head(l1=1), li(L)])]
    f["mf8_prod"] = 6, [(8, 16, [head(n1=2, n2=0), li(L), li(6)]), (8, 17, [head(n1=2, n2=1), cont(1.), cont(2.)])]
    f["mf9"] = 6, [(9, 102, [head(n1=2), tab1(0, 0, 0, 0, long1), t1()]), (10, 16, [head(n1=1), tab1(0, 0, 0, 0, long1)])]
    # Files 12 to 15
    f["mf12"] = 6, [(12, 4, [head(l1=1, n1=1), tab1(0, 0, 0, 0, long1)]), (12, 16, [head(l1=1, n1=2), t1(), t1(), t1()]),
                    (12, 51, [head(l1=2, l2=1, n1=1), li(L)]), (12, 460, [head(l1=1, n1=1), t1(), tab1(0, 0, 0, 0, long1)]),
                    (13, 3, [head(n1=2), t1(), tab1(0, 0, 0, 0, long1), t1()])]
    f["mf12_460"] = 6, [(12, 460, [head(l1=2), li(L)])]
    f["mf14"] = 6, [(14, 3, [head(l1=0, l2=1, n1=2, n2=1), cont(1.e6), tab2(2.e6, 0, 0, 0, 2), li(L), li(4)]),
                    (14, 4, [head(l1=0, l2=2, n1=1, n2=0), tab2(2.e6, 0, 0, 0, 2), tab1(0, 0, 0, 0, long1), t1()]),
                    (14, 102, [head(l1=1, n1=1)])]
    f["mf15"] = 6, [(15, 3, [head(n1=1), tab1(0, 0, 0, 1, long1), tab2(0, 0, 0, 0, 2), tab1(0, 0, 0, 0, long1), t1()]),
                    (15, 102, [head(n1=1), t1(l2=2), tab2(0, 0, 0, 2, 2), li(L), li(4)])]
    # Files 23 to 30
    f["mf23"] = 6, [(23, 501, [head(), tab1(0, 0, 0, 0, long1)]),
                    (24, 502, [head(l1=0, l2=1), cont(0., awr, 0, 1), tab2(0, 0, 0, 0, 1), li(4)]),
                    (25, 504, [head(n1=1), t1(l2=7), t1()]),
                    (26, 525, [head(l2=1, n1=1), t1(l2=2), tab2(0, 0, 0, 0, 1), li(6)]),
                    (27, 502, [head(), tab1(0, 0, 0, 0, long1)]), (28, 533, [head(n1=2), li(L), li(12)]),
                    (30, 3, [head(l1=2), li(L)])]
    # covariances: a sub-subsection with NC and NI
    nc = [cont(1.e-5, 2.e7, 0, 0), li(L)]
    f["mf33"] = 6, [(31, 452, [head(n2=1), cont(0, 0, 0, 452, 0, 1), li(L)]),
                    (33, 1, [head(n2=2), cont(0, 0, 0, 1, 1, 2)] + nc + [li(L), li(6), cont(0, 0, 0, 2, 0, 0)]),
                    (33, 851, [head(l2=1)]),
                    (34, 2, [head(n2=2), cont(0, 0, 0, 2, 2, 2), cont(0, 0, 1, 1, 0, 1), li(L), cont(0, 0, 1, 2, 0, 2),
                             li(6), li(L), cont(0, 0, 2, 2, 0, 0), cont(0, 0, 0, 51, 1, 1), cont(0, 0, 1, 1, 0, 1), li(6)]),
                    (35, 18, [head(n1=2), li(L), li(10)]),
                    (40, 16, [head(n1=2), cont(0, 0, 0, 0, 0, 1), cont(0, 0, 0, 16, 1, 1)] + nc + [li(L),
                              cont(0, 0, 0, 1, 0, 1), cont(0, 0, 0, 16, 0, 0)])]
    f["mf33_v4"] = 4, [(33, 1, [head(l2=1), cont(0, 0, 0, 1, 1, 1), li(L), li(6)])]

    def f32(ner, recs):
        return 6, [(32, 151, [head(n1=1), cont(za, 1., 0, 0, ner, 0)] + recs)]
    f["mf32_nro"] = f32(1, [rng(1, 1, nro=1), cont(0, 0, 0, 1, 0, 2), li(L), li(6), cont(0, .9, 0, 0, 2, 0), li(L), li(18)])
    f["mf32_c1"] = f32(2, [rng(1, 3), cont(0, .9, 0, 1, 0, 1), li(6), cont(0, 0, 0, 0, 2, 1), li(L), li(6), li(L), li(6),
                           rng(1, 2), cont(0, .9, 0, 1, 0, 1), cont(0, .01), cont(0, 0, 0, 0, 1, 0), li(6)])
    f["mf32_urr"] = f32(1, [rng(2, 1), cont(0, .9, 0, 0, 2, 0), li(L), li(6), li(L)])
    f["mf32_c2"] = f32(6, [x for nd in (2, 3, 4, 5, 6, 0) for x in
                           (rng(1, 3), cont(0, .9, 0, 2, 0, 0), li(L if nd == 2 else 12), cont(0, 0, nd, 6, 5, 0),
                            intg(nd or 2, 5))])
    f["mf32_r1"] = f32(1, [rng(1, 7), cont(0, .9, 0, 1, 0, 0), cont(0, 0, 0, 0, 1, 0), cont(0, 0, 2), li(L), li(6), li(L)])
    f["mf32_r2"] = f32(2, [x for nd in (4, 0) for x in
                           (rng(1, 7), cont(0, .9, 0, 2, 2, 0), li(L), li(12), li(L), li(L), li(12),
                            cont(0, 0, nd, 6, 3, 0), intg(nd or 2, 3))])

    # values that MODER refuses
    def bad(mf, mt, *recs, ver=6):
        return ver, [(mf, mt, list(recs))]
    f["bad_mf"] = bad(11, 1, head())
    f["bad_mf1"] = bad(1, 461, head())
    f["bad_458"] = bad(1, 458, head(l2=1, n2=1), li(18, l2=2, n2=9))
    f["bad_458c"] = bad(1, 458, head(l2=2, n2=1), li(18, l2=0, n2=9))
    f["bad_460"] = bad(1, 460, head(l1=3))
    f["bad_mf2"] = bad(2, 154, head())
    f["bad_mf5"] = bad(5, 18, head(n1=1), t1(l2=8))
    f["bad_mf6"] = bad(6, 5, head(n1=1), t1(l2=8))
    f["bad_mf6n"] = bad(6, 5, head(n1=1), t1(l2=-5))
    f["bad_mf7"] = bad(7, 3, head())
    f["bad_mf7l"] = bad(7, 2, head(l1=4))
    f["bad_mf7e"] = bad(7, 2, head(l1=1), t1(), ver=5)
    f["bad_mf7n"] = bad(7, 4, head(), s7(b0 + b1 * 4, 4))
    f["bad_12460"] = bad(12, 460, head(l1=3))
    f["bad_mf15"] = bad(15, 3, head(n1=1), t1(l2=3))
    f["bad_32i"] = f32(1, [rng(1, 3), cont(0, .9, 0, 1, 0, 2)])
    f["bad_32c"] = f32(1, [rng(1, 3), cont(0, .9, 0, 3, 0, 0)])
    f["bad_32d"] = f32(1, [rng(1, 3), cont(0, .9, 0, 2, 0, 0), li(12), cont(0, 0, 7, 6, 5, 0)])
    f["bad_32r"] = f32(1, [rng(1, 7), cont(0, .9, 0, 1, 0, 1)])
    f["bad_32s"] = f32(1, [rng(1, 7), cont(0, .9, 0, 3, 0, 0)])
    f["bad_32t"] = f32(1, [rng(1, 7), cont(0, .9, 0, 2, 0, 0), li(12), cont(0, 0, 1, 6, 5, 0)])
    f["bad_long"] = bad(3, 1, head(), t1(), t1())
    return f


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    n = 0
    for f in sorted(os.listdir(res)):
        if f in SKIP:
            continue
        src = os.path.join(res, f)
        base = f.replace(".endf", "").replace(".", "_")
        case(corpus, base + "_tb", {"tape20": src}, "", "moder\n 20 -21/\n")
        case(corpus, base + "_bt", {"tape20": src}, "moder\n 20 -21/\n", "moder\n -21 22/\n")
        n += 2

    # material selection (loop mode)
    a = os.path.join(res, "n-001_H_002-ENDF8.0.endf")      # mat 128
    b = os.path.join(res, "n-026_Fe_000-IRDFF-II.endf")    # mat 2600
    c = os.path.join(res, "n-050_Sn_119-ENDF8.0.endf")     # mat 5046
    ma, mb, mc = mat_of(a), mat_of(b), mat_of(c)
    two = {"tape20": a, "tape21": b, "tape24": c}
    case(corpus, "sel_tt", two, "",
         "moder\n 1 22/\n 'selected materials'/\n 20 %d/\n 21 %d/\n 0/\n" % (ma, mb))
    case(corpus, "sel_tb", two, "",
         "moder\n 1 -22/\n 'selected materials, binary'/\n 20 %d/\n 21 %d/\n 24 %d/\n 0/\n" % (ma, mb, mc))
    case(corpus, "sel_bb", two, "moder\n 20 -30/\nmoder\n 21 -31/\n",
         "moder\n 1 -22/\n 'from binary tapes'/\n -30 %d/\n -31 %d/\n 0/\n" % (ma, mb))
    # a tape with two materials, made by the Fortran moder
    case(corpus, "sel_same", two,
         "moder\n 1 23/\n 'two materials'/\n 20 %d/\n 21 %d/\n 0/\n" % (ma, mb),
         "moder\n 1 22/\n 'both from one tape'/\n 23 %d/\n 23 %d/\n 0/\n" % (ma, mb))
    case(corpus, "sel_order", two, "",
         "moder\n 1 22/\n 'wrong order'/\n 21 %d/\n 20 %d/\n 0/\n" % (mb, ma))
    case(corpus, "sel_blank", two, "",
         "moder\n 1 22/\n ' '/\n 20 %d/\n 0/\n" % ma)
    n += 6

    # GENDF and ERRORR tapes in loop mode, and tapes of the wrong kind
    pu = os.path.join(res, "t404")                         # mat 1050
    group = ("moder\n 20 -21/\nreconr\n -21 -22/\n 'pendf'/\n 1050 0/\n .1/\n 1296 0/\n .1/\n 0/\n"
             "groupr\n -21 -22 0 %d/\n 1050 3 0 3 1 1 2 0/\n 'pu'/\n 0./\n 1.e10 100./\n 3 1/\n 3 102/\n 6 2/\n 0/\n"
             " 1296/\n 3 1/\n 6 2/\n 0/\n 0/\n")
    gt = {"tape20": pu}
    for name, unit in (("t", 24), ("b", -24)):
        p = group % unit
        case(corpus, "sel_g%s" % name, gt, p, "moder\n 2 25/\n 'gendf'/\n %d 1296/\n 0/\n" % unit)
        case(corpus, "sel_g%sb" % name, gt, p, "moder\n 2 -25/\n 'gendf'/\n %d 1050/\n 0/\nmoder\n -25 26/\n" % unit)
        case(corpus, "sel_g%s2" % name, gt, p, "moder\n 2 25/\n 'gendf'/\n %d 1050/\n %d 1296/\n 0/\n" % (unit, unit))
        case(corpus, "sel_g%sno" % name, gt, p, "moder\n 2 25/\n 'gendf'/\n %d 1200/\n 0/\n" % unit)
        case(corpus, "sel_g%sall" % name, gt, p, "moder\n %d 25/\nmoder\n %d -26/\n" % (unit, unit))
        case(corpus, "sel_g%sx1" % name, gt, p, "moder\n 1 25/\n 'gendf as endf'/\n %d 1050/\n 0/\n" % unit)
        case(corpus, "sel_g%sx3" % name, gt, p, "moder\n 3 25/\n 'gendf as covariance'/\n %d 1050/\n 0/\n" % unit)
        n += 7
    case(corpus, "sel_ex2", two, "", "moder\n 2 25/\n 'endf as gendf'/\n 20 %d/\n 0/\n" % ma)
    case(corpus, "sel_ex3", two, "", "moder\n 3 25/\n 'endf as covariance'/\n 20 %d/\n 0/\n" % ma)
    case(corpus, "sel_more", gt, "", "moder\n 1 25/\n 'three materials'/\n 20 1050/\n 20 1289/\n 20 1296/\n 0/\n")
    case(corpus, "sel_none", gt, "", "moder\n 1 25/\n 'not there'/\n 20 1111/\n 0/\n")
    n += 4
    h2 = {"tape20": a}
    for name, unit in (("t", 24), ("b", -24)):
        p = ("moder\n 20 -21/\nreconr\n -21 -22/\n 'pendf'/\n 128 0/\n .1/\n 0/\n"
             "errorr\n -21 -22 0 %d/\n 128 3 6 1 1/\n 0 0./\n 0 33/\n" % unit)
        case(corpus, "sel_c%s" % name, h2, p, "moder\n 3 25/\n 'covariance'/\n %d 128/\n 0/\n" % unit)
        case(corpus, "sel_c%sb" % name, h2, p, "moder\n 3 -25/\n 'covariance'/\n %d 128/\n 0/\nmoder\n -25 26/\n" % unit)
        case(corpus, "sel_c%sx1" % name, h2, p, "moder\n 1 25/\n 'covariance as endf'/\n %d 128/\n 0/\n" % unit)
        case(corpus, "sel_c%sx2" % name, h2, p, "moder\n 2 25/\n 'covariance as gendf'/\n %d 128/\n 0/\n" % unit)
        n += 4

    # formats that no file has
    for name, (ver, secs) in sorted(formats().items()):
        text = tape([material(1234, [(1, 451, info(94238., 236.167, ver))] + secs)])
        tt = {"tape20": ("text", text)}
        name = name if name.startswith("bad_") else "fmt_" + name
        case(corpus, name + "_tb", tt, "", "moder\n 20 -21/\nmoder\n -21 22/\n")
        case(corpus, name + "_tt", tt, "", "moder\n 20 22/\n")
        n += 2
    print("variants:", n)


if __name__ == "__main__":
    main()
