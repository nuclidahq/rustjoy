#!/usr/bin/env python3
"""Make extra VIEWR cases.

Each case has a plot file (tape30) written here; pre.input does nothing
(VIEWR reads the plot file directly), and run.input is VIEWR alone.

  v2_*     2D plots: the four axis types, auto and given scales (fraction
           and scaled numbers, short log axes), the grid options, all 25
           symbols, the dash patterns and colours, shading and hatching,
           legend blocks and tags, error bars, alternate y axes, several
           windows on a page, page and window colours, portrait pages,
           the roman font, text instructions, titles only, factors
  v3_*     3D plots: linear and log axes, flipped boxes, grids, view
           points, curves out of the y range, a curve that is truncated
  err_*    error exits

Usage: make_variants_viewr.py CORPUS_DIR
"""
import math
import os
import sys


def logdata(n=60, a=-2.0, b=6.0, f=lambda x: 10 + 5 * math.sin(math.log(x)) + 3 / math.sqrt(x)):
    pts = []
    for i in range(n):
        x = 10 ** (a + (b - a) * i / (n - 1))
        pts.append((x, f(x)))
    return pts


def lindata(n=41, a=0.0, b=20.0, f=lambda x: 3 + 2 * math.sin(x / 2)):
    return [(a + (b - a) * i / (n - 1), f(a + (b - a) * i / (n - 1))) for i in range(n)]


def data2(pts, err=None):
    """card 13 lines; err(i, x, y) gives the 4 error values or None."""
    s = ""
    for i, (x, y) in enumerate(pts):
        e = err(i, x, y) if err else None
        if e:
            s += " %.6e %.6e %s/\n" % (x, y, " ".join("%.6e" % v for v in e))
        else:
            s += " %.6e %.6e/\n" % (x, y)
    return s + " /\n"


def data3(curves):
    """card 14 and 14a: [(y, [(x, z), ...]), ...]"""
    s = ""
    for y, pts in curves:
        s += " %.6e/\n" % y
        for x, z in pts:
            s += " %.6e %.6e/\n" % (x, z)
        s += " /\n"
    return s + " /\n"


def first(card2="1", t1="'title one'", t2="'title two'", c4="4 0 2 0",
          c5="", xl="'<e>nergy (e<v>)'", c6="", yl="'<c>ross section (barns)'",
          c7=None, rl="'right axis'"):
    """cards 2 to 8 of a new set of axes."""
    s = " %s/\n %s/\n %s/\n %s/\n %s/\n %s/\n %s/\n %s/\n" % (
        card2, t1, t2, c4, c5, xl, c6, yl)
    if c7 is not None:
        s += " %s/\n %s/\n" % (c7, rl)
    return s + " 0/\n"


def curve(c9="0 0 0 0 1 0", leg=None, tag=None):
    s = " %s/\n" % c9
    if leg is not None:
        s += " %s/\n" % leg
    if tag is not None:
        s += " %s/\n" % tag
    return s


def more(card2):
    return " %s/\n 0/\n" % card2


def main():
    corpus = sys.argv[1]
    n = 0

    def case(name, plot, c1="1 2 .30 0"):
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists (nothing is deleted)" % d)
        os.makedirs(os.path.join(d, "tapes"))
        with open(os.path.join(d, "tapes", "tape30"), "w") as fo:
            fo.write(" %s/\n" % c1 + plot + " 99/\n")
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write("stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write("viewr\n 30 31/\nstop\n")
        n += 1

    L = logdata()
    LIN = lindata()

    # the four axis types, auto scales, each grid option
    for it in (1, 2, 3, 4):
        pts = LIN if it in (1, 2) else L
        if it in (1, 3):
            pts2 = pts
        else:
            pts2 = [(x, abs(y) + 0.5) for x, y in pts]
        if it in (1, 2):
            pts2 = [(x + 0.0, y) for x, y in pts2]
        for ig in (0, 1, 2, 3):
            case("v2_type%d_grid%d" % (it, ig),
                 first(c4="%d 0 %d 0" % (it, ig)) + curve() + " 0/\n" + data2(pts2))

    # given scales: fractions, scale factors, negative values
    case("v2_lin_frac", first(c4="1 0 2 0", c5="0 2.5 .25", c6="-1 1 .5")
         + curve() + " 0/\n" + data2([(x / 8, math.sin(x)) for x, _ in LIN]))
    case("v2_lin_big", first(c4="1 0 3 0", c5="0 1e5 2e4", c6="0 3e6 5e5")
         + curve() + " 0/\n" + data2([(x * 5e3, 1e5 * (y + 10)) for x, y in LIN]))
    case("v2_lin_small", first(c4="1 0 2 0", c5="0 .004 .001", c6="0 5e-5 1e-5")
         + curve() + " 0/\n" + data2([(x * 2e-4, 1e-5 * y) for x, y in LIN]))
    case("v2_lin_auto_small", first(c4="1 0 2 0")
         + curve() + " 0/\n" + data2([(1 + x * 1e-6, 2e-3 + 1e-4 * y) for x, y in LIN]))
    case("v2_lin_auto_neg", first(c4="1 0 1 0")
         + curve() + " 0/\n" + data2([(x - 10, -y * 1e3) for x, y in LIN]))
    case("v2_lin_auto_flat", first(c4="1 0 2 0")
         + curve() + " 0/\n" + data2([(x, 5.0 + 1e-6 * y) for x, y in LIN]))
    case("v2_log_given", first(c4="4 0 2 0", c5="1e-1 1e5", c6="1 100")
         + curve() + " 0/\n" + data2(L))
    case("v2_log_short", first(c4="4 0 1 0", c5="2 50", c6="3 8")
         + curve() + " 0/\n" + data2(logdata(30, 0.3, 1.7, lambda x: 4 + math.log(x))))
    case("v2_log_short2", first(c4="4 0 3 0", c5="5 200", c6=".2 .6")
         + curve() + " 0/\n" + data2(logdata(30, 0.7, 2.3, lambda x: 0.3 + 0.01 * x)))
    case("v2_log_wide", first(c4="4 0 2 0")
         + curve() + " 0/\n" + data2(logdata(80, -5, 7, lambda x: 1e-3 * x + 1e-8)))
    case("v2_log_20mev", first(c4="3 0 2 0")
         + curve() + " 0/\n" + data2(logdata(40, -5, math.log10(2e7), lambda x: 2 + math.log10(x))))
    case("v2_nolabels", first(c4="4 0 2 0", xl="'.'", yl="''")
         + curve() + " 0/\n" + data2(L))

    # symbols, dash patterns, colours
    plot = first(c4="1 0 2 0", c5="0 26 2", c6="0 30 5")
    for k in range(25):
        if k:
            plot += more(str(k + 1))
        plot += curve("%d %d %d %d 1 0" % (-1 if k % 2 else 2, k, k % 6, k % 9))
        plot += " 0/\n" + data2([(x + k * 0.05, y + k) for x, y in lindata(9, 1, 25)])
    case("v2_symbols", plot)
    plot = first(c4="4 0 2 0")
    for k in range(9):
        if k:
            plot += more(str(k + 1))
        plot += curve("0 0 %d %d %d 0" % (k % 6, k, 1 + k % 3))
        plot += " 0/\n" + data2([(x, y * (1 + k / 4)) for x, y in L])
    case("v2_dash_colour", plot)

    # shading and hatching
    for grp, shades in (("gray", range(1, 11)), ("hatch", (11, 15, 20, 21, 25, 30, 31, 35, 40)),
                        ("colour", (41, 45, 50, 51, 55, 60, 61, 65, 70, 71, 75, 80))):
        plot = first(c4="1 0 2 0", c5="0 20 5", c6="0 %d 5" % (5 * len(shades) + 5))
        for k, sh in enumerate(shades):
            if k:
                plot += more(str(k + 1))
            plot += curve("0 0 0 0 %d %d" % (k % 2, sh))
            pts = [(0, k * 5), (5 + k % 3, k * 5 + 4), (12, k * 5 + 2), (20, k * 5)]
            plot += " 0/\n" + data2(pts)
        case("v2_shade_" + grp, plot)

    # legend block (default place and given place) and tags
    for nm, c4 in (("v2_legend_default", "4 0 2 1"), ("v2_legend_given", "4 0 2 1 1 60")):
        plot = first(c4=c4)
        for k in range(4):
            if k:
                plot += more(str(k + 1))
            plot += curve("%d %d %d %d 1 0" % (5 if k == 2 else (-3 if k == 3 else 0), k, k, k),
                          leg="'curve <n>o. %d [a]#EH.5<%d#HXEX<'" % (k + 1, k))
            plot += " 0/\n" + data2([(x, y * (1 + k)) for x, y in L])
        case(nm, plot)
    for it in (1, 2, 3, 4):
        pts = LIN if it <= 2 else L
        xp = pts[17][0]
        plot = first(c4="%d 0 2 2" % it)
        plot += curve(leg="'tag one'", tag="%.4e %.4e %.4e" % (pts[5][0], pts[5][1] + 2, xp))
        plot += " 0/\n" + data2(pts)
        plot += more("2")
        plot += curve("0 0 1 1 1 0", leg="'tag two'", tag="%.4e %.4e 0" % (pts[30][0], pts[30][1] * 1.5))
        plot += " 0/\n" + data2([(x, y * 1.2) for x, y in pts])
        case("v2_tag_type%d" % it, plot)

    # error bars
    yb = lambda i, x, y: (0.1 * y, 0, 0, 0) if i % 3 == 0 else None
    yb2 = lambda i, x, y: (0.1 * y, 0.2 * y, 0, 0) if i % 3 == 0 else None
    xb = lambda i, x, y: (0, 0, 0.1 * x, 0) if i % 4 == 0 else None
    xyb = lambda i, x, y: (0.05 * y, 0.08 * y, 0.1 * x, 0.2 * x) if i % 5 == 0 else None
    for nm, f, it in (("y", yb, 4), ("y2", yb2, 1), ("x", xb, 4), ("xy", xyb, 4), ("xy_lin", xyb, 1)):
        pts = L if it == 4 else [(x, y) for x, y in LIN]
        case("v2_err_" + nm, first(c4="%d 0 2 0" % it) + curve("-1 15 5 0 1 0") + " 0/\n"
             + data2(pts, f))
    case("v2_err_clip", first(c4="1 0 2 0", c5="0 20 5", c6="2 4 .5") + curve("-1 2 0 0 1 0")
         + " 0/\n" + data2(LIN, yb))

    # alternate y axes (linear and log)
    for jt in (1, 2):
        plot = first(c4="4 %d 2 0" % jt, c7="" if jt == 1 else "1e-3 10", rl="'<r>ight [s]'")
        plot += curve() + " 0/\n" + data2(L)
        plot += more("-2") + curve("0 0 1 1 1 0") + " 0/\n" + data2([(x, 1e-2 * y * (1 + math.log10(x) + 3)) for x, y in L])
        plot += more("3") + curve("0 0 2 2 1 0") + " 0/\n" + data2([(x, 2e-2 * y) for x, y in L])
        case("v2_alt%d" % jt, plot)
    plot = first(c4="1 1 3 0", c5="0 20 5", c7="0 100 20", rl="'alt'")
    plot += curve() + " 0/\n" + data2(LIN)
    plot += more("-2") + curve("0 0 1 1 1 0") + " 0/\n" + data2([(x, 10 * y) for x, y in LIN])
    case("v2_alt_given", plot)

    # several windows on one page, colours, rotation
    plot = ""
    wins = [("1 1 1. 1. 0 0 5 3.75 0", "4 0 2 0"), ("-1 2 1. 1. 5 0 5 3.75 0", "1 0 1 0"),
            ("-1 3 1. 1. 0 3.75 5 3.75 0", "3 0 3 0"), ("-1 7 1. 1. 5 3.75 5 3.75 0", "2 0 0 0")]
    for c2, c4 in wins:
        pts = L if c4[0] in "34" else LIN
        pts = pts if c4[0] in "13" else [(x, abs(y) + 1) for x, y in pts]
        plot += first(card2=c2, c4=c4) + curve() + " 0/\n" + data2(pts)
    case("v2_windows", plot, c1="1 2 -.05 3")
    case("v2_rotated", first(card2="1 4 1. 1. 1 1 6 4 15") + curve() + " 0/\n" + data2(L),
         c1="0 1 .2 5")
    for pc in (1, 2, 4, 6, 7):
        case("v2_pcol%d" % pc, first(card2="1 %d" % ((pc + 3) % 8)) + curve() + " 0/\n" + data2(L),
             c1="1 2 .30 %d" % pc)
    case("v2_portrait", first() + curve() + " 0/\n" + data2(L), c1="0 2 .25 0")
    case("v2_roman", first() + curve() + " 0/\n" + data2(L), c1="1 1 .30 0")
    case("v2_defaults", first(card2="") + curve("") + " /\n" + data2(L), c1="")
    case("v2_two_pages", first() + curve() + " 0/\n" + data2(L)
         + first(t1="'page two'", c4="1 0 2 0") + curve() + " 0/\n" + data2(LIN))
    case("v2_factors", first(card2="1 0 1e-6 1e3") + curve() + " 0/\n" + data2(L))

    # text: shifts, greek, instructions, fonts, modes, escapes
    case("v2_text", first(
        t1="'<u>ranium-#EH.5<238#HXEX< ((n,]g[)) [s]##[[ <<>> ]]'",
        t2="'#F1<r>oman #F2<s>wiss #F3<s>ym #M1abc#M0 #L.3<low#X #E<up#X #H.8<sm#X'",
        xl="'<e>-#ED<2#X ]m[ #LD<x#X #HD<d#X \\\\ back'", yl="'[abcdefghijklmnopqrstuvwxyz]'")
        + curve() + " 0/\n" + data2(L))
    case("v2_text2", first(
        t1="'#M1<abc#M0< #E-.3<a#X #L-.2<b#X #O.1<c #O-.1<d (x) ]p[ #M1<]ab['",
        t2="'#E.2<up#X #L.2<down#X #F1<rom#F2<'",
        xl="'##x <<y>> [[z]] #M1<abc#M0< #E-.3<a#X #L-.2<b#X #O.1<c'",
        yl="'#F3<abc#F2< #E.3<e#X #HD<d#X #M1<]a[#M0<'")
        + curve() + " 0/\n" + data2(L))

    # automatic scales: equal values, a large ratio, a step of 2
    case("v2_scale_equal", first(c4="1 0 2 0") + curve() + " 0/\n"
         + data2([(x, 5.0) for x, _ in LIN]))
    case("v2_scale_ratio", first(c4="1 0 2 0") + curve() + " 0/\n"
         + data2([(x, -1000 + 1000.5 * i / 40) for i, (x, _) in enumerate(LIN)]))
    case("v2_scale_two", first(c4="1 0 2 0") + curve() + " 0/\n"
         + data2([(x * 0.6, 12 * i / 40) for i, (x, _) in enumerate(LIN)]))
    case("v2_scale_tiny", first(c4="1 0 2 0", c5="0 4e-11 1e-11") + curve() + " 0/\n"
         + data2([(x * 2e-12, y) for x, y in LIN]))
    case("v2_log_tiny", first(c4="4 0 2 0", c5="1e-15 1e-11", c6="1e-14 1e-10") + curve()
         + " 0/\n" + data2(logdata(30, -15, -11, lambda x: 10 * x)))

    # ten pages and more (the page count in the trailer)
    plot = ""
    for k in range(12):
        plot += first(t1="'page %d'" % (k + 1)) + curve() + " 0/\n" + data2(L[::6])
    case("v2_pages12", plot)

    # circle symbols on a portrait page, and a symbol number past the list
    plot = first(c4="1 0 2 0", c5="0 10 2", c6="0 10 2")
    for k, sym in enumerate((15, 16, 22, 23, 30)):
        if k:
            plot += more(str(k + 1))
        plot += curve("-1 %d 0 %d 1 0" % (sym, k))
        plot += " 0/\n" + data2([(x, 1 + 1.8 * k + 0.3 * y) for x, y in lindata(9, 0.5, 9.5)])
    case("v2_portrait_circles", plot, c1="0 2 .25 0")

    # titles only (itype 0 reads no cards 5 to 8); not the first plot, as
    # nform has no initial value in the Fortran
    titles = " 1/\n 'titles only'/\n 'second line'/\n 0/\n"
    case("v2_titles_only", first() + curve() + " 0/\n" + data2(L) + titles)
    case("v2_titles_only2", first() + curve() + " 0/\n" + data2(L) + titles
         + first(card2="-1 0 1. 1. 0 0 5 4 0") + curve() + " 0/\n" + data2(L))

    # 3D plots
    def fam(nc=6, npt=25, logx=False, logz=False):
        out = []
        for j in range(nc):
            y = 1.0 + j * 2.0
            pts = []
            for i in range(npt):
                x = 10 ** (-1 + 4 * i / (npt - 1)) if logx else i * 0.5
                z = 2 + math.sin(0.4 * i + j) + 0.2 * j
                if logz:
                    z = 10 ** (z - 2)
                pts.append((x, z))
            out.append((y, pts))
        return out

    def plot3(c4, c5="", c6="", c7="", c11="", d=None, card2="1"):
        return (first(card2=card2, c4=c4, c5=c5, xl="'<e>nergy'", c6=c6, yl="'<y> value'",
                      c7=c7, rl="'<z> value'") + " %s/\n" % c11 + " 1/\n" + data3(d))

    case("v3_lin", plot3("-1 1 2 0", d=fam()))
    case("v3_lin_grid", plot3("-1 1 1 0", d=fam(), c11="15 -15 15 2.5 6.5 2.5"))
    case("v3_flip", plot3("-1 1 1 0", d=fam(), c11="15 -15 15 -2.5 6.5 2.5"))
    case("v3_logx", plot3("-3 1 2 0", d=fam(logx=True)))
    case("v3_logz", plot3("-1 2 2 0", d=fam(logz=True)))
    case("v3_logall", plot3("-4 2 1 0", d=fam(logx=True, logz=True)))
    case("v3_logy", plot3("-2 1 2 0", d=fam(nc=5, logz=False)))
    case("v3_given", plot3("-1 1 2 0", c5="0 10 2", c6="2 8 2", c7="0 4 1", d=fam(nc=8)))
    case("v3_view", plot3("-1 1 2 0", d=fam(), c11="-10 -20 8 3 5 2"))
    long = [(2.0, [(i * 0.01, 1 + math.sin(i / 50)) for i in range(2100)]),
            (4.0, [(i * 0.5, 2.0) for i in range(40)])]
    case("v3_long_curve", plot3("-1 1 2 0", d=long))
    # error exit: more than 2000 curves in a 3D plot
    many = [(1.0 + j * 0.01, [(0.0, 1.0), (1.0, 2.0)]) for j in range(2001)]
    case("err_3d_curves", plot3("-1 1 2 0", d=many))
    case("v3_two", plot3("-1 1 2 0", d=fam()) + plot3("-4 2 2 0", d=fam(logx=True, logz=True)))
    print("%d cases" % n)


if __name__ == "__main__":
    main()
