#!/usr/bin/env python3
"""Make extra PLOTR cases.

The input tapes are ENDF files of the NJOY2016 test resources (linked as
tape20 to tape24). pre.input makes the PENDF, GENDF and THERMR tapes when
a case needs them (by the Fortran); run.input is PLOTR alone.

  e_*      ENDF and PENDF 2D curves: MF3 (all four axis types, alternate
           axis, thinning, threshold reactions, the automatic reaction
           loop), MF4, MF5, MF6 (law 1, law 7, thermal MT221), MF7 (S
           against alpha and beta, a LASYM tape), MF15, percent and
           ratio plots of two tapes, input data with error bars, page
           and window options, legends and tags
  g_*      GENDF 2D curves: MF3 at each sigma zero, flux, self-shielding
           factors, percent and ratio of two tapes, MF6 spectra
  d_*      3D plots: MF4 (LTT 1, 2, 3), MF5, MF6 (laws 0, 1, 2, 3, 7 and
           MT221), the automatic loop, GENDF matrices
  err_*    error exits

A case must not start with input data (iverf=0), and input data must
not come after an automatic curve: the Fortran then uses a value of
iauto that is not set (see docs/PLOTR_PLAN.md). A 3D plot must not use
an isotropic MF4 section (LTT=0). The two curves of a percent or ratio
plot must come from different tapes (the Fortran reads both from one
unit), and a 3D GENDF plot must name a matrix that is on the tape (the
Fortran reads past the end of the tape).

Usage: make_variants_plotr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

BE9 = ("n-004_Be_009-ENDF8.0.endf", 425)
H1 = ("n-001_H_001-ENDF8.0-Beta6.endf", 125)
H2 = ("n-001_H_002-ENDF8.0.endf", 128)
B10 = ("n-005_B_010-ENDF8.0.endf", 525)
AL27 = ("n-013_Al_027-ENDF8.0.endf", 1325)
FE56 = ("n-026_Fe_056-JEFF3.3.endf", 2631)
FE56T = ("n-026_Fe_056-TENDL19.endf", 2631)
NI61 = ("eni61", 2834)
KR83 = ("n-036_Kr_083-ENDF8.0.endf", 3640)
AG7 = ("n-047_Ag_109-ENDF7.1.endf", 4731)
AG8 = ("n-047_Ag_109-ENDF8.0.endf", 4731)
U235 = ("n-092_U_235-ENDF8.0.endf", 9228)
PU241 = ("n-094_Pu_241-ENDF8.0.endf", 9443)
CO58M = ("n-027_Co_058m1-ENDF8.0.endf", 2723)
HH2O = ("tsl-HinH2O-ENDF8.0-Beta6.endf", 1)
HZRH = ("tsl-HinZrH-ENDF8.0.endf", 7)
U234 = ("t404", 1043)
HE3 = ("t511", 1146)


def card(s):
    return " %s/\n" % s


def axes(t1, t2, c4="", c5="", xl="", c6="", yl="", c7=None, rl="", c2="1"):
    """cards 2 to 7a of a new set of axes (a label "" is a blank card)."""
    w = c4.split()
    if c7 is None and len(w) > 1 and int(w[1]) > 0:
        c7 = ""
    s = card(c2) + card("'%s'" % t1) + card("'%s'" % t2) + card(c4)
    s += card(c5) + card("'%s'" % xl if xl else "") + card(c6)
    s += card("'%s'" % yl if yl else "")
    if c7 is not None:
        s += card(c7) + card("'%s'" % rl if rl else "")
    return s


def c9(c="", leg=None, tag=None):
    s = card(c)
    if leg is not None:
        s += card("'%s'" % leg)
    if tag is not None:
        s += card(tag)
    return s


def data(pts):
    """input data (card 13 and the empty card at the end)."""
    s = card("0")
    for p in pts:
        s += card(" ".join("%.6g" % v for v in p))
    return s + card("")


def run(body, c1="", nplt=31):
    return "plotr\n" + card(str(nplt)) + card(c1) + body + card("99") + "stop\n"


def mat_temp(ev, nin, mat, mf, mt, temp=None, rest=""):
    s = "%d %d %d %d %d" % (ev, nin, mat, mf, mt)
    if temp is not None:
        s += " %s" % temp
    if rest:
        s += " " + rest
    return card(s)


def pendf(mat, temps=None, out=22):
    """reconr (tape 21), and broadr to the given temperatures (tape out)."""
    s = "reconr\n 20 21/\n 'pendf'/\n %d 0/\n .005/\n 0/\n" % mat
    if temps:
        s += "broadr\n 20 21 %d/\n %d %d 0 0 0./\n .005/\n %s/\n 0/\n" % (
            out, mat, len(temps), " ".join(temps))
    return s


def gendf(mat, out, iwt=3, nsigz=2, lord=1, extra="6 2/\n"):
    sig = "1e10 100." if nsigz == 2 else "1e10"
    return ("groupr\n 20 21 0 %d/\n %d 3 0 %d %d 1 %d 0/\n 'gendf'/\n 0./\n %s/\n"
            " 3/\n %s 0/\n 0/\n" % (out, mat, iwt, lord, nsigz, sig, extra))


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    n = 0

    def case(name, tapes, pre_in, run_in, files=None):
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists" % d)
        os.makedirs(os.path.join(d, "tapes"))
        for i, f in enumerate(tapes):
            os.symlink(os.path.join(res, f[0]), os.path.join(d, "tapes", "tape%d" % (20 + i)))
        for t, text in (files or {}).items():
            with open(os.path.join(d, "tapes", t), "w") as fh:
                fh.write(text)
        with open(os.path.join(d, "pre.input"), "w") as fh:
            fh.write(pre_in + "stop\n" if pre_in else "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fh:
            fh.write(run_in)
        n += 1

    # ------------------------------------------------------------------
    # ENDF and PENDF 2D curves
    m = BE9[1]
    case("e_auto_be9", [BE9], None, run(axes("<b>e-9 auto", " ") + mat_temp(6, 20, m, 3, 0) + c9()))

    b = axes("<u>-235 fission spectrum", "mf5", "4 0 2 1", "1e3 2e7 1", "<e>nergy")
    b += mat_temp(6, 20, U235[1], 5, 18, "0.", "2") + c9("0 0 1 2 1 0", "second energy")
    b += axes("<n>i-61 capture gammas", "mf15", "1 0 1 2 1e5 1e-6")
    b += mat_temp(6, 21, NI61[1], 15, 102, "0.", "1") + c9("1 3", "one", "2e5 1e-4 3e5")
    b += axes("be-9 mf4", "p1", "2") + mat_temp(6, 22, BE9[1], 4, 2, "0.", "1") + c9()
    b += card("2") + mat_temp(6, 22, BE9[1], 4, 2, "0.", "2") + c9()
    case("e_mf5_mf15_mf4", [U235, NI61, BE9], None, run(b, "1 2 .25 1"))

    b = axes("<n>i-61 (n,2n)", "mf6 law 1", "4") + mat_temp(6, 20, NI61[1], 6, 16, "0.", "2 1 1") + c9()
    b += card("2") + mat_temp(6, 20, NI61[1], 6, 16, "0.", "3 2 1") + c9()
    b += axes("be-9 (n,2n)", "mf6 law 7", "1") + mat_temp(6, 21, BE9[1], 6, 16, "0.", "2 3 1") + c9()
    b += card("2") + mat_temp(6, 21, BE9[1], 6, 16, "0.", "4 5 1") + c9()
    case("e_mf6", [NI61, BE9], None, run(b))

    b = axes("h in h2o", "alpha", "4") + mat_temp(6, 20, 1, 7, 4, "293.6", "1 1 1") + c9()
    b += card("2") + mat_temp(6, 20, 1, 7, 4, "293.6", "5 1 2") + c9()
    b += axes("h in h2o", "beta", "4") + mat_temp(6, 20, 1, 7, 4, "293.6", "3 2 3") + c9()
    b += card("2") + mat_temp(6, 20, 1, 7, 4, "350.", "3 2 1") + c9()
    b += axes("h in zrh", "beta", "3") + mat_temp(6, 21, HZRH[1], 7, 4, "296.", "2 3 2") + c9()
    case("e_mf7", [HH2O, HZRH], None, run(b))

    # a copy of H in H2O with LASYM=1 (the data are the same)
    with open(os.path.join(res, HH2O[0])) as fh:
        lines = fh.read().split("\n")
    for i, l in enumerate(lines):
        if l[70:75] == " 7  4":
            lines[i] = l[:44] + "%11d" % 1 + l[55:]
            break
    b = axes("h in h2o lasym", "beta", "1") + mat_temp(6, 30, 1, 7, 4, "293.6", "1 2 1") + c9()
    case("e_mf7_lasym", [], None, run(b), {"tape30": "\n".join(lines)})

    b = axes("fe-56 jeff vs tendl", "percent", "1", "1e5 2e7 5e6")
    b += mat_temp(6, 20, FE56[1], 3, 102, "0.", "1 2") + mat_temp(6, 21, FE56[1], 3, 102, "0.", "1 1") + c9()
    b += axes("fe-56 jeff vs tendl", "ratio", "2")
    b += mat_temp(6, 20, FE56[1], 3, 16, "0.", "1 3") + mat_temp(6, 21, FE56[1], 3, 16, "0.", "1 1") + c9()
    case("e_percent_ratio", [FE56, FE56T], None, run(b))

    b = axes("ag-109 7.1 / 8.0", " ", "", "", "", ".5 1.5 .1")
    b += mat_temp(6, 20, AG7[1], 3, 0, "0.", "1 3") + mat_temp(6, 21, AG8[1], 3, 0, "0.", "1 1") + c9()
    case("e_auto_ratio", [AG7, AG8], None, run(b))
    b = axes("ag-109 8.0 / 7.1", " ")
    b += mat_temp(6, 20, AG8[1], 3, 0, "0.", "1 3") + mat_temp(6, 21, AG7[1], 3, 0, "0.", "1 1") + c9()
    case("e_auto_ratio2", [AG7, AG8], None, run(b))

    # older ENDF formats (iverf 4 and 5) and a PENDF tape with many points
    b = axes("u-234 endf/b-iv", " ") + mat_temp(4, 20, U234[1], 3, 0) + c9()
    case("e_auto_endf4", [U234], None, run(b))
    b = axes("he-3 endf/b-v", " ") + mat_temp(5, 20, HE3[1], 3, 0) + c9()
    case("e_auto_endf5", [HE3], None, run(b))
    b = axes("ni-61 pendf", " ") + mat_temp(6, 21, NI61[1], 3, 0) + c9()
    case("e_auto_pendf", [NI61], pendf(NI61[1]), run(b))

    # log alternate axis
    for it in (1, 3):
        b = axes("fe-56", "log alternate axis", "%d 2" % it, c7="1e-3 10 1", rl="capture")
        b += mat_temp(6, 20, FE56[1], 3, 2) + c9()
        b += card("-2") + mat_temp(6, 20, FE56[1], 3, 102) + c9("0 0 1")
        case("e_alt_log_%d" % it, [FE56], None, run(b))

    # axis types, alternate axis, page and window options
    for it in (1, 2, 3, 4):
        b = axes("fe-56", "type %d" % it, "%d 1 %d 1 1e6 50" % (it, it - 1), "", "", "", "",
                 "", "", c2="1 %d 1e-6 1 .5 .5 7 5 .2" % it)
        b += mat_temp(6, 20, FE56[1], 3, 1, "0.") + c9("0 0 0 1 2 0", "total")
        b += card("-2") + mat_temp(6, 20, FE56[1], 3, 102, "0.") + c9("1 %d 1 2 1 0" % it, "capture")
        b += card("2 0 1e-6 1") + mat_temp(6, 20, FE56[1], 3, 2, "0.") + c9("0 0 2 3 0 1", "elastic")
        size = "-.03" if it % 2 else ".2"
        case("e_types_%d" % it, [FE56], None, run(b, "%d %d %s %d" % (it % 2, 1 + it % 2, size, it)))

    b = axes("kr-83 lin", "thresholds", "1", "0 20 5", "", "0 3 .5", "", c2="1 0 1e-6")
    b += mat_temp(6, 20, KR83[1], 3, 16, "0.") + c9()
    b += card("2 0 1e-6") + mat_temp(6, 20, KR83[1], 3, 28, "0.") + c9()
    b += card("3 0 1e-6") + mat_temp(6, 20, KR83[1], 3, 103, "0.") + c9()
    b += axes("kr-83 log", "capture", "4", "1e-5 1e7 1", "", "1e-6 1e4 1")
    b += mat_temp(6, 20, KR83[1], 3, 102, "0.") + c9()
    b += axes("kr-83 lin-log", "elastic", "2", "1 1e3 100", "", "1 1e3 1")
    b += mat_temp(6, 20, KR83[1], 3, 2, "0.") + c9()
    b += axes("kr-83 log-lin", "elastic", "3", "1 1e3 1", "", "0 100 20")
    b += mat_temp(6, 20, KR83[1], 3, 2, "0.") + c9()
    case("e_lin_log", [KR83], None, run(b))

    # pendf tapes at two temperatures, data with error bars
    pre = pendf(NI61[1], ["300.", "1200."])
    b = axes("ni-61 pendf", "300 k", "4 0 0 2", "1e3 1e5 1")
    b += mat_temp(6, 22, NI61[1], 3, 2, "300.") + c9("0 0 0 0 1 0", "300 k", "2e3 10 3e3")
    b += card("2") + mat_temp(6, 22, NI61[1], 3, 2, "1200.") + c9("0 0 1 0 1 0", "1200 k", "2e3 20 3e3")
    b += card("2") + mat_temp(0, 0, 0, 0, 0) + c9("1 2 0 0 1 0", "data", "1e4 30 2e4")
    b += data([(2e3, 9, 1), (3e3, 8, 1, 2), (5e3, 7, 0, 0, 100), (8e3, 6, 1, 1, 200, 300)])
    b += axes("ni-61 pendf", "0 k vs 1200 k", "1", "1e3 1e5 2e4", "", "", "")
    b += mat_temp(6, 22, NI61[1], 3, 102, "1200.", "1 2") + mat_temp(6, 21, NI61[1], 3, 102, "0.", "1 1")
    b += c9()
    b += axes("ni-61 0 k vs 300 k", "auto ratio", "", "", "", "", "")
    b += mat_temp(6, 21, NI61[1], 3, 0, "0.", "1 3") + mat_temp(6, 22, NI61[1], 3, 0, "300.", "1 1")
    b += c9()
    case("e_pendf", [NI61], pre, run(b))

    # thermr free-gas data in MF6 (MT221)
    pre = pendf(H1[1], ["296."])
    pre += "thermr\n 0 22 23/\n 0 %d 16 1 1 0 0 1 221 0/\n 296./\n .005 4./\n" % H1[1]
    b = axes("h-1 free gas", "mf6 mt221", "4") + mat_temp(6, 23, H1[1], 6, 221, "296.", "1 1") + c9()
    b += card("2") + mat_temp(6, 23, H1[1], 6, 221, "296.", "5 1") + c9()
    b += axes("h-1 free gas", "3d", "-4 2") + mat_temp(6, 23, H1[1], 6, 221, "296.") + card("")
    case("e_thermr", [H1], pre, run(b))

    # ------------------------------------------------------------------
    # GENDF 2D curves
    pre = pendf(NI61[1]) + gendf(NI61[1], 22, 3) + gendf(NI61[1], 23, 5)
    g = NI61[1]
    b = axes("ni-61 gendf", "total", "4 0 2 1") + mat_temp(1, 22, g, 3, 1, "0.", "1 1 1") + c9("0 0 0 1", "sigz 1")
    b += card("2") + mat_temp(1, 22, g, 3, 1, "0.", "1 2 1") + c9("0 0 1 2", "sigz 2")
    b += axes("ni-61 gendf", "flux", "4") + mat_temp(1, 22, g, 3, 1, "0.", "0 1 1") + c9()
    b += card("2") + mat_temp(1, 22, g, 3, 1, "0.", "0 2 1") + c9()
    b += axes("ni-61 gendf", "self-shielding", "1") + mat_temp(1, 22, g, 3, 102, "0.", "1 -2 1") + c9()
    b += card("2") + mat_temp(1, 22, g, 3, 2, "0.", "1 -2 2") + c9()
    b += axes("ni-61 gendf", "percent and ratio", "1")
    for ntp in ("21", "42", "-22", "-42", "22", "41", "-21", "-41"):
        b += mat_temp(1, 22, g, 3, 2, "0.", "1 %s 1" % ntp) + mat_temp(1, 23, g, 3, 2, "0.", "1 1 1")
        b += c9() + card("2")
    b += mat_temp(1, 22, g, 3, 2, "0.", "1 1 1") + c9()
    b += axes("ni-61 gendf", "elastic spectra", "4") + mat_temp(1, 22, g, 6, 2, "0.", "20 1 1") + c9()
    b += card("2") + mat_temp(1, 23, g, 6, 2, "0.", "10 1 1") + c9()
    b += card("2") + mat_temp(1, 22, g, 3, 16, "0.", "1 1 1") + c9()
    case("g_ni61", [NI61], pre, run(b))

    pre = pendf(FE56[1]) + gendf(FE56[1], 22, 3, 1, 3, "6 2/\n 6 51/\n")
    g = FE56[1]
    b = axes("fe-56 gendf", "p0 p1 p3", "2") + mat_temp(1, 22, g, 6, 2, "0.", "5 1 1") + c9()
    b += card("2") + mat_temp(1, 22, g, 6, 51, "0.", "20 1 1") + c9()
    b += card("2") + mat_temp(1, 22, g, 3, 51, "0.", "1 1 2") + c9()
    b += axes("fe-56 gendf", "matrices", "-4 2") + mat_temp(1, 22, g, 6, 2, "0.") + card("")
    b += axes("fe-56 gendf", "matrices", "-1 2", "1e6 2e7 5e6", "", "1e5 2e7 5e6")
    b += mat_temp(1, 22, g, 6, 51, "0.") + card("10 -10 10 2 6 2")
    b += axes("fe-56 gendf", "after", "1") + mat_temp(1, 22, g, 3, 1, "0.", "1 1 1") + c9()
    case("g_fe56", [FE56], pre, run(b))

    # ------------------------------------------------------------------
    # 3D plots
    b = axes("al-27", "mf4 ltt=2", "-1 2", "", "", "1e6 2e7 5e6") + mat_temp(6, 20, AL27[1], 4, 2) + card("")
    b += axes("fe-56", "mf4 ltt=3", "-2 2", "", "", "1e5 2e7 5e6") + mat_temp(6, 21, FE56[1], 4, 2)
    b += card("20 -20 20 3 7 3")
    b += axes("b-10", "mf6 law 2", "-1 2") + mat_temp(6, 22, B10[1], 6, 700) + card("")
    b += axes("h-1", "mf6 law 2", "-3 2") + mat_temp(6, 23, H1[1], 6, 102) + card("")
    case("d_angular", [AL27, FE56, B10, H1], None, run(b))

    b = axes("ni-61", "mf6 law 1", "-4 2", "1e4 2e7") + mat_temp(6, 20, NI61[1], 6, 16) + card("")
    b += axes("ni-61", "mf6 law 3", "-1 2") + mat_temp(6, 20, NI61[1], 6, 51) + card("")
    b += axes("be-9", "mf6 law 7", "-3 2") + mat_temp(6, 21, BE9[1], 6, 16) + card("")
    b += axes("be-9", "mf6 law 7 second", "-3 2") + mat_temp(6, 21, BE9[1], 6, 16, "0.", "1 1 2") + card("")
    b += axes("u-235", "mf5", "-1 2", "", "", "1e6 1e7 1e6") + mat_temp(6, 22, U235[1], 5, 18) + card("")
    b += axes("pu-241", "mf5 lf=7", "-1 2") + mat_temp(6, 23, PU241[1], 5, 18) + card("")
    b += axes("ni-61", "after", "1") + mat_temp(6, 20, NI61[1], 3, 1) + c9()
    case("d_energy", [NI61, BE9, U235, PU241], None, run(b))

    b = axes("kr-83", " ", "-1 2", "", "", "1e6 2e7 5e6") + mat_temp(6, 20, KR83[1], 4, 0) + card("")
    case("d_auto_kr83", [KR83], None, run(b))
    b = axes("kr-83", " ", "-4 2", "1e4 2e7") + mat_temp(6, 20, KR83[1], 5, 0) + card("")
    case("d_auto_mf5", [KR83], None, run(b))

    # ------------------------------------------------------------------
    # error exits
    def err(name, tapes, body, pre_in=None):
        case("err_" + name, tapes, pre_in, run(body))

    err("mat", [BE9], axes("x", "y") + mat_temp(6, 20, 999, 3, 1) + c9())
    err("mat2", [FE56, FE56T], axes("x", "y", "1") + mat_temp(6, 20, FE56[1], 3, 1, "0.", "1 2")
        + mat_temp(6, 21, 999, 3, 1, "0.", "1 1") + c9())
    err("temp", [BE9], axes("x", "y") + mat_temp(6, 20, BE9[1], 3, 1, "300.") + c9())
    err("mf5_lf", [CO58M], axes("x", "y") + mat_temp(6, 20, CO58M[1], 5, 16) + c9())
    err("mf6_law", [B10], axes("x", "y") + mat_temp(6, 20, B10[1], 6, 700) + c9())
    err("mf7_nth", [HH2O], axes("x", "y") + mat_temp(6, 20, 1, 7, 4, "293.6", "1000 1 1") + c9())
    err("mf7_temp", [HH2O], axes("x", "y") + mat_temp(6, 20, 1, 7, 4, "2000.", "1 1 1") + c9())
    err("mf7_temp2", [HH2O], axes("x", "y") + mat_temp(6, 20, 1, 7, 4, "2000.", "1 2 1") + c9())
    err("mf6_nkh", [BE9], axes("x", "y") + mat_temp(6, 20, BE9[1], 6, 16, "0.", "1 2 2") + c9())
    err("mf4_ltt", [AL27], axes("x", "y") + mat_temp(6, 20, AL27[1], 4, 2, "0.", "1") + c9())
    err("mf7_3d", [HH2O], axes("x", "y", "-1 2") + mat_temp(6, 20, 1, 7, 4, "293.6") + card(""))
    err("mf6_3d_law", [H2], axes("x", "y", "-1 2") + mat_temp(6, 20, H2[1], 6, 16) + card(""))
    err("xaxis", [BE9], axes("x", "y", "1", "1e3 2e7"))
    err("yaxis", [BE9], axes("x", "y", "1", "", "", "0 10"))
    err("raxis", [BE9], axes("x", "y", "1 1", c7="10 1 1"))
    pre = pendf(NI61[1]) + gendf(NI61[1], 22, 3) + gendf(NI61[1], 23, 5)
    err("gendf_mat", [NI61], axes("x", "y") + mat_temp(1, 22, 999, 3, 1, "0.") + c9(), pre)
    err("gendf_mat2", [NI61], axes("x", "y") + mat_temp(1, 22, NI61[1], 3, 1, "0.", "1 22 1")
        + mat_temp(1, 23, 999, 3, 1, "0.", "1 1 1") + c9(), pre)
    err("gendf_temp", [NI61], axes("x", "y") + mat_temp(1, 22, NI61[1], 3, 1, "300.") + c9(), pre)
    print("%d cases written to %s" % (n, corpus))


if __name__ == "__main__":
    main()
