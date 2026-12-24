#!/usr/bin/env python3
"""Make extra WIMSR cases (NJOY2016 test 11 is the only deck that calls it).

pre.input makes the GENDF tape (MODER, RECONR, BROADR, sometimes UNRESR,
THERMR, then GROUPR, by the Fortran); run.input is WIMSR alone (one or more
runs).

  pu_*     the Pu-238 tape of test 11, with each option of WIMSR
  u5_*     U-235 (ENDF/B-V): nubar, delayed neutrons, fission spectra
  h_*      H in ZrH: elastic and inelastic thermal data, two temperatures
  g172_*   172 groups
  m_*      a sweep of real materials
  s_*      GENDF tapes written by this script: each reaction that WIMSR
           uses, fission from partial reactions, constant spectra, upscatter,
           data that is missing at a higher temperature
  bug_*    input with which NJOY2016 can give wrong data: the port must give
           the same wrong data
  lim_*    input at and past the limits of the arrays of NJOY2016
  err_*    error exits
  x_*      synthetic tapes with one damaged line, always the same ones

Usage: make_variants_wimsr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

from make_variants_matxsr import Gendf, gr, pre


def wimsr(unit, out, card2="1", mat="1050 1 1050.", card4="3 7 1e10 3 10.890 221 0", lam="13*1.", groups=None,
          burn="", p1=""):
    """The cards of one run. groups: card 2a; burn: cards 5 and 6; p1: card 8."""
    s = "wimsr\n %d %d/\n %s/\n" % (unit, out, card2)
    if groups:
        s += " %s/\n" % groups
    return s + " %s/\n %s/\n%s %s/\n%s" % (mat, card4, burn, lam, p1)


def thermr(mat, temps, nin=-23, nout=-24):
    n = len(temps.split())
    return "thermr\n 0 %d %d/\n 0 %d 8 %d 1 0 0 1 221 0/\n %s/\n .05 4.2/\n" % (nin, nout, mat, n, temps)


def chain(mat, temps, sigz, nout, first, later, tol=".005", unresr=False, ign=9, lord=1, iwt=5, nz=None):
    """The GENDF tape of one material on unit nout."""
    s = pre([mat], temps=temps, tol=tol)
    npend = -22
    if unresr:
        s += "unresr\n -21 -22 -23/\n %d %d %d 1/\n %s/\n %s/\n 0/\n" % (
            mat, len(temps.split()), len(sigz.split()), temps, sigz)
        npend = -23
    s += thermr(mat, temps, npend, -24)
    cards = first + " 0/\n" + (later + " 0/\n") * (len(temps.split()) - 1)
    return s + gr(nout, mat, "%d 0 %d %d %d %d 1" % (ign, iwt, lord, len(temps.split()), len(sigz.split())),
                  temps, sigz, cards + " 0/\n", units="-21 -24 0")


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    n = 0

    def case(name, pre_in, run_in, tapes=(), text=()):
        """tapes: (unit, resource file); text: (unit, contents)."""
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists (nothing is deleted)" % d)
        os.makedirs(os.path.join(d, "tapes"))
        for u, f in tapes:
            os.symlink(os.path.join(res, f), os.path.join(d, "tapes", "tape%d" % u))
        for u, t in text:
            with open(os.path.join(d, "tapes", "tape%d" % u), "w") as fo:
                fo.write(t)
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write(pre_in + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    # --------------------------------------------- the Pu-238 of test 11 --
    first = " 3 1/\n 3 2/\n 3 16/\n 3 17/\n 3 18/\n 3 102/\n 3 221/\n 6 2/\n 6 16/\n 6 17/\n 6 18/\n 6 51/\n 6 -59/\n 6 91/\n 6 221/\n"
    later = " 3 1/\n 3 2/\n 3 18/\n 3 102/\n 3 221/\n 6 2/\n 6 221/\n"
    SZ = "1.e10 1.e5 1.e4 1000. 100. 10. 1"
    pu = (chain(1050, "300. 900. 2100.", SZ, -26, first, later, tol=".02", unresr=True, lord=3)
          + "moder\n -26 27/\n")
    t404 = [(20, "t404")]
    LAM = ".9 .8 .7 .6 .5 .4 .3 .2 .1 0. 1. 1. .55"
    P1 = " " + " ".join("%.2f" % (1 + .1 * k) for k in range(20)) + "/\n"
    B2 = " 2 3.2e-11/\n 1051 1./\n 0 2.5e-10/\n"
    B1 = " 1 3.2e-11/\n 1051 .9/\n"
    B6 = " 6 3.2e-11/\n 1051 1./\n 0 2.5e-10/\n 4135 .06/\n 4149 .01/\n 4001 .9/\n 1234567 .5/\n"
    for name, a in (
            ("base2", dict(card2="2")),
            ("quiet", dict(card2="0")),
            ("null", dict(card2="")),
            ("neg", dict(card2="-1")),
            ("e", dict(card2="2 5")),
            ("e_quiet", dict(card2="0 5")),
            ("lam", dict(lam=LAM, card2="2")),
            ("p1", dict(card4="3 7 1e10 3 10.890 221 0 0", card2="2")),
            ("p1_e", dict(card4="3 7 1e10 3 10.890 221 0 0", card2="0 5")),
            ("p1_t1", dict(card4="1 7 1e10 1 10.890 221 0 0", card2="1")),
            ("p1_sig", dict(card4="2 7 1000. 1 10.890 221 0 0", card2="1")),
            ("nofis", dict(card4="3 7 1e10 3 10.890 221 0 1 1", card2="1 5")),
            ("chi", dict(card4="3 7 1e10 3 10.890 221 0 1 0 1", card2="1")),
            ("chi_q", dict(card4="3 7 1e10 0 10.890 221 0 1 0 1", card2="0 5")),
            ("fp1", dict(card4="3 7 1e10 0 10.890 221 0 1 0 0 1", burn=B2, mat="1050 1 1050. 1")),
            ("fp2", dict(card4="3 7 1e10 2 10.890 221 0 1 0 0 1", burn=B2, mat="1050 1 1050. 1")),
            ("jp1", dict(card4="3 7 1e10 3 10.890 221 0 1 0 0 0 20", p1=P1)),
            ("jp1_t1", dict(card4="1 7 1e10 0 10.890 221 0 0 0 0 0 20", p1=P1, card2="2")),
            ("burn1", dict(burn=B1, mat="1050 1 1050.1 1")),
            ("burn2", dict(burn=B2, mat="1050 1 1050.2 1", card2="1 5")),
            ("burn6", dict(burn=B6, mat="1050 1 1050.6 1")),
            ("burnm", dict(mat="1050 1 1050. -1", card2="0 5")),
            ("sig3", dict(card4="3 7 1e3 3 10.890 221 0", card2="2")),
            ("sig1", dict(card4="3 7 1. 3 0. 221 0", card2="2 5")),
            ("signot", dict(card4="3 7 555. 3 10.890 221 0")),
            ("sigp0", dict(card4="3 7 1e10 3 0. 221 0", card2="1")),
            ("nz3", dict(card4="3 3 1e10 3 10.890 221 0", card2="2")),
            ("nz0", dict(card4="0 0 1e10 1 10.890 221 0", card2="2 5")),
            ("nz99", dict(card4="99 99 1e10 99 10.890 221 0", card2="2")),
            ("t1", dict(card4="1 7 1e10 0 10.890 221 0")),
            ("t1r3", dict(card4="1 7 1e10 3 10.890 221 0", card2="2")),
            ("t2r2", dict(card4="2 7 1e10 2 10.890 221 0", card2="2")),
            ("ref", dict(card2="2 4 9", groups="69 14 13 20")),
            ("ref_far", dict(card2="2 4 9", groups="69 14 13 60")),
            ("grp", dict(card2="2 5 9", groups="69 10 20", lam="20*.5")),
            ("grp2", dict(card2="2 4 9", groups="69 27 5 27", lam="5*1.", card4="3 7 100. 3 10.890 221 0 0")),
            ("noth", dict(card4="3 7 1e10 0 10.890 0 0")),
            ("mtc", dict(card4="3 7 1e10 0 10.890 0 221")),
            ("mtc2", dict(card4="3 7 1e10 0 10.890 0 221 0")),
            ("iverw3", dict(card2="1 3")),
            ("nout0", dict(card2="2"))):
        u, o = ((-26, 28), (27, -28))[n % 2]
        case("pu_" + name, pu, wimsr(u, 0 if name == "nout0" else o, **a), t404)
    # two runs in one deck: the values of the first one stay
    case("pu_again", pu, wimsr(-26, 28, card2="1 5", card4="3 7 1e3 3 10.890 221 0 0", burn=B6, mat="1050 1 1050. 1")
         + "wimsr\n 27 29/\n/\n/\n/\n 13*.5/\n" + wimsr(27, 30, card4="1"), t404)

    # ------------------------------------------------------------- U-235 --
    c511 = [(20, "t511")]
    uf = (" 3 1/\n 3 2/\n 3 16/\n 3 17/\n 3 18/\n 3 102/\n%s 3 221/\n 6 2/\n 6 16/\n 6 17/\n 6 18/\n 6 51/\n 6 -66/\n 6 91/\n"
          " 6 221/\n%s")
    ul = " 3 1/\n 3 2/\n 3 18/\n 3 102/\n 3 221/\n 6 2/\n 6 221/\n"
    MU = "1395 2235 2235.4"
    C4 = "2 0 1e10 %d 0. 221 0 %d 0 %d"
    for name, rx in (("nu", (" 3 452/\n 3 252/\n", "")),
                     ("nud", (" 3 452/\n 3 455/\n 3 252/\n", " 5 455/\n")),
                     ("dly", (" 3 455/\n 5 455/\n", "")),
                     ("mat", ("", ""))):
        u = chain(1395, "300. 900.", "1.e10 1.e3 50.", -26, uf % rx, ul, tol=".05", lord=1) + "moder\n -26 27/\n"
        for k, (ires, ip1, isof) in enumerate(((2, 1, 1), (0, 0, 1), (1, 1, 0))):
            case("u5_%s%d" % (name, k), u, wimsr((-26, 27)[k % 2], 28, card2=("2", "1 5", "0")[k], mat=MU,
                                                  card4=C4 % (ires, ip1, isof)), c511)

    # ------------------------------------------------------- thermal data --
    zrh = ("moder\n 20 -30\nmoder\n 21 -40\nreconr\n -30 -31 /\n 'pendf'/\n 125 0 0 /\n .01 /\n 0 /\n"
           "broadr\n -30 -31 -32\n 125 2 /\n .01 /\n 296 400 /\n 0 /\n"
           "thermr\n -40 -32 -50 /\n 7 125 8 2 2 1 0 1 225 0 /\n 296 400 /\n .05 1. /\n")
    hx = " 3 1/\n 3 2/\n 3 102/\n 3 225/\n 3 226/\n%s 6 2/\n 6 225/\n 6 226/\n"
    zrh += gr(-26, 125, "9 0 5 1 2 1 1", "296. 400.", "1.e10", hx % " 3 252/\n" + " 0/\n" + hx % "" + " 0/\n 0/\n",
              units="-30 -50 0") + "moder\n -26 27/\n"
    HT = [(20, "n-001_H_001-ENDF8.0-Beta6.endf"), (21, "tsl-HinZrH-ENDF8.0.endf")]
    for name, c2, c4 in (("both", "2", "2 1 1e10 0 20.478 225 226"), ("both1", "1 5", "2 1 1e10 0 20.478 225 226 0"),
                         ("in", "1", "2 1 1e10 0 20.478 225 0 0"), ("res", "2", "2 1 1e10 2 20.478 225 226 0")):
        case("h_" + name, zrh, wimsr((-26, 27)[n % 2], 28, card2=c2, mat="125 1 1.", card4=c4), HT)

    # --------------------------------------------------------- 172 groups --
    h2 = [(20, "n-001_H_002-ENDF8.0.endf")]
    dx = " 3 1/\n 3 2/\n 3 16/\n 3 102/\n 3 221/\n 6 2/\n 6 221/\n"
    g172 = chain(128, "300.", "1.e10", -26, dx, "", tol=".05", ign=18) + "moder\n -26 27/\n"
    for name, u, c2, c4 in (("b", -26, "1 4 9", "1 1 1e10 1 3.39 221 0 1"), ("p1", -26, "1 5 9", "1 1 1e10 0 3.39 221 0 0")):
        case("g172_" + name, g172, wimsr(u, 28, card2=c2, mat="128 2 2.", card4=c4, groups="172 45 47", lam="47*1."), h2)
    case("g172_text", g172, wimsr(27, 28, card2="1 4 9", mat="128 2 2.", card4="1 1 1e10 1 3.39 221 0 1",
                                   groups="172 45 47", lam="47*1."), h2)

    # ----------------------------------------------------- real materials --
    mf = " 3/\n 6/\n"
    ml = " 3 1/\n 3 2/\n 3 102/\n 3 221/\n 6 2/\n 6 221/\n"
    for k, (name, mat, f) in enumerate((
            ("be9", 425, "n-004_Be_009-ENDF8.0.endf"),
            ("b10", 525, "n-005_B_010-ENDF8.0.endf"),
            ("al27", 1325, "n-013_Al_027-ENDF8.0.endf"),
            ("ca40", 2025, "n-020_Ca_040-ENDF8.0.endf"),
            ("fe56", 2631, "n-026_Fe_056-JEFF3.3.endf"),
            ("zn67", 3034, "n-030_Zn_067-ENDF8.0.endf"),
            ("kr83", 3640, "n-036_Kr_083-ENDF8.0.endf"),
            ("zr90", 4025, "n-040_Zr_090-ENDF8.0.endf"),
            ("ag109", 4731, "n-047_Ag_109-ENDF8.0.endf"),
            ("hf177", 7234, "n-072_Hf_177-TENDL2021.endf"),
            ("pb208", 8237, "n-082_Pb_208-TENDL2021.endf"),
            ("pu241", 9443, "n-094_Pu_241-ENDF8.0.endf"),
            ("pu245", 9455, "n-094_Pu_245-ENDF8.0-Beta6.endf"),
            ("am242m", 9547, "n-095_Am_242m1-ENDF8.0.endf"))):
        fis = " 3 18/\n" if mat > 9000 else ""
        case("m_" + name, chain(mat, "296. 900.", "1.e10 100. 10.", (-26, 26)[k % 2], mf, fis + ml, tol=".05"),
             wimsr((-26, 26)[k % 2], 28, card2="2 %d" % (4 + k // 2 % 2), mat="%d 1 %d." % (mat, mat),
                   card4="2 3 %s 2 0. 221 0 %d 0 %d" % (("1e10", "100.")[k % 2], k // 3 % 2, k // 2 % 2)), [(20, f)])

    # ---------------------------------------------------- synthetic tapes --
    MS, GS, L2 = "9228 5 9228.1", "8 3 2", "1. .5"

    def syn(vecs=(), mats=(), later=None, temps=(300.0,), nz=1, nl=2, thermal=True, **kw):
        """8 groups; vecs: (mt, scale, options); mats: (mf, mt, scale, options)
        or a function of the tape; later: vecs and mats of the next
        temperatures (the thermal ones if None)."""
        g = Gendf(9228, 8, 4)
        for k, temp in enumerate(temps):
            v, m = (vecs, mats) if k == 0 else later or ((), ())
            g.head(temp, [1.e10, 1000.0, 100.0, 10.0, 1.0, .5, .4, .3, .2, .1][:nz], **kw)
            g.vec(3, 1, 9.0, nl=nl, nz=nz, temp=temp)
            g.vec(3, 2, 6.0, nl=1, nz=nz, temp=temp)
            for mt, scale, o in v:
                g.vec(3, mt, scale, **dict(dict(nz=nz, temp=temp), **o))
            if thermal:
                g.vec(3, 221, 5.0, last=4, temp=temp)
            g.fend()
            g.matrix(6, 2, 3.0, nl=nl, nz=nz, temp=temp)
            for x in m:
                if callable(x):
                    x(g, temp)
                else:
                    g.matrix(x[0], x[1], x[2], **dict(dict(nl=nl, temp=temp), **x[3]))
            if thermal:
                g.section(6, 221, nl, 1, [(ig, 1, 5, lambda k, iz, il, ig=ig: 1.0 if k == 0 else .4 * ig / (k + 1) / (1 + il))
                                          for ig in range(1, 5)] + [(8, 8, 2, lambda k, iz, il: 0.0)], temp=temp)
            g.fend()
            g.mend()
        return g

    def run(u, o, c2="2 4 9", c4="1 1 1e10 0 7. 221 0", mat=MS, groups=GS, lam=L2, **kw):
        return wimsr(u, o, card2=c2, mat=mat, card4=c4, groups=groups, lam=lam, **kw)

    def both(name, g, **kw):
        """The tape as text and as a binary tape."""
        case(name + "_a", "", run(24, 31, **kw), text=[(24, g.text())])
        case(name + "_b", "moder\n 24 -25/\n", run(-25, 31, **kw), text=[(24, g.text())])

    CAP = (102, 1.0, {})
    FIS = [(18, 2.0, {}), (452, 2.4, dict(nz=1))]
    C1 = lambda ires=0, ip1=1, isof=0, nt=1, nz=1, sg="1e10", mtc=0, inorf=0: "%d %d %s %d 7. 221 %d %d %d %d" % (
        nt, nz, sg, ires, mtc, ip1, inorf, isof)
    both("s_plain", syn([CAP]))
    both("s_p1", syn([CAP], [(6, 51, .5, dict(first=5)), (6, 16, .2, dict(first=8))]), c4=C1(ip1=0))
    both("s_abs", syn([CAP] + [(mt, .1, {}) for mt in (103, 107, 150, 151, 101, 4, 51)]))
    both("s_n2n", syn([CAP] + [(mt, .3, dict(first=7)) for mt in (16, 17, 24, 25, 875, 880, 891, 892)]), c2="2 5 9")
    both("s_n2nl", syn([CAP] + [(mt, .3, dict(first=7)) for mt in (875, 880, 891, 24)]), c2="1 5 9")
    both("s_f18", syn([CAP] + FIS, [lambda g, t: g.spectrum(6, 18, 3, 8, temp=t)]), c4=C1(1, isof=1))
    both("s_f18m", syn([CAP, (18, 2.0, {})], [lambda g, t: g.spectrum(6, 18, 3, 8, temp=t)]), c4=C1(1, isof=1))
    both("s_f18f", syn([CAP, (18, 2.0, {})], [lambda g, t: g.spectrum(6, 18, 8, 6, lo=3, temp=t)]), c4=C1(isof=1))
    both("s_f19", syn([CAP] + [(mt, .7, {}) for mt in (19, 20, 21, 38)],
                      [lambda g, t: [g.matrix(6, mt, .5, first=2, temp=t) for mt in (19, 20, 21, 38)]]), c4=C1(1, isof=1))
    both("s_f1819", syn([CAP] + [(mt, .7, {}) for mt in (18, 19, 20)],
                        [lambda g, t: [g.matrix(6, mt, .5, temp=t) for mt in (18, 38)]]), c4=C1(1, isof=1))
    both("s_f1819v", syn([CAP] + [(mt, .7, {}) for mt in (18, 19, 20, 22, 38)],
                         [lambda g, t: [g.matrix(6, mt, .5, temp=t) for mt in (18, 22)]]), c4=C1(0, isof=1))
    both("s_inorf", syn([CAP] + FIS), c4=C1(1, inorf=1))
    dl = lambda g, t: (g.fend(), g.section(5, 455, 6, 1, [(8, 2, 6, lambda k, iz, il: .1 / (k + 1) / (il + 1))], temp=t))
    nud = lambda g, t: g.section(3, 455, 1, 1, [(ig, 1, 3, lambda k, iz, il, ig=ig: (1.0, .016, 1.1)[k])
                                                for ig in range(1, 9)], temp=t)
    ds = Gendf(9228, 8, 4)
    ds.head(300.0, [1.e10])
    for mt, s in ((1, 9.0), (2, 6.0), (18, 2.0), (102, 1.0), (221, 5.0)):
        ds.vec(3, mt, s, nl=2 if mt == 1 else 1, last=4 if mt == 221 else None)
    nud(ds, 300.0)
    dl(ds, 300.0)
    ds.fend()
    ds.matrix(6, 2, 3.0, nl=2)
    ds.matrix(6, 18, .8)
    ds.matrix(6, 221, .8, nl=2, down=1)
    ds.fend()
    ds.mend()
    both("s_delay", ds, c4=C1(1, isof=1))
    chi = lambda g, t: (g.fend(), g.section(5, 452, 1, 1, [(8, 1, 9, lambda k, iz, il: .1 / (k + 1))], temp=t), g.fend())
    both("s_chi", syn([CAP] + FIS, [chi]), c4=C1(1, isof=1))
    both("s_mt252", syn([CAP, (252, .1, {})]))
    T2 = (300.0, 600.0)
    L = ([CAP], [])
    both("s_t2", syn([CAP], [(6, 51, .5, dict(first=5))], later=L, temps=T2, nz=3), c4=C1(2, nt=2, nz=3, ip1=0))
    both("s_t2sg", syn([CAP], [(6, 51, .5, dict(first=5, nz=3))], later=L, temps=T2, nz=3),
         c4=C1(2, nt=2, nz=3, sg="100.", ip1=0))
    both("s_t2f", syn([CAP] + FIS, later=([CAP, (18, 1.0, {})], []), temps=T2, nz=2), c4=C1(2, nt=2, nz=2), c2="2 5 9")
    both("s_t3n2", syn([CAP], later=L, temps=(300.0, 600.0, 900.0), nz=2), c4=C1(3, nt=2, nz=2))
    both("s_nz10", syn([CAP], nz=10, nl=2), c4=C1(1, nz=10), c2="2 5 9")
    both("s_nz9", syn([CAP], nz=9, nl=1), c4=C1(1, nz=9), c2="2 4 9")
    for k, nz in ((4, 9), (5, 10)):
        both("s_t2nz%d" % nz, syn([CAP] + FIS, later=([CAP, (18, 1.0, {})], []), temps=T2, nz=nz), c4=C1(2, nt=2, nz=nz),
             c2="2 %d 9" % k)
    both("s_wide", syn([CAP], [(6, 51, .5, dict(first=1, down=8))]), c4=C1(ip1=0))
    both("s_nothird", syn([CAP], [(6, 16, .5, dict(first=8, down=0))]), c4=C1(ip1=0))
    both("s_mtc", syn([CAP, (222, 1.0, dict(last=4))], [(6, 222, .3, dict(first=1, down=0))]), c4=C1(ip1=0, mtc=222))
    # (MODER does not take this tape)
    case("s_title", "", run(24, 31), text=[(24, syn([CAP], title="a title of seventeen words " + "x" * 39).text())])
    both("s_bounds", syn([CAP], bounds=["1.0000-5", "2.0000-2", "1.0000-1", "6.2500-1", "4.0000+0", "1.0000+1", "9.1188+3",
                                        "8.2100+5", "2.0000+7"]))
    one = Gendf(9228, 8, 4, za=1001.0, awr=1.0)
    one.lines += syn([CAP]).lines[1:]
    both("s_awr1", one)

    # ---------------------------------------- input that gives wrong data --
    # only in-group scattering: a band of one group gets a count but no value
    g = Gendf(9228, 8, 4)
    g.head(300.0, [1.e10])
    for mt, x, o in ((1, 9.0, dict(nl=2)), (2, 6.0, {}), (102, 1.0, {}), (221, 5.0, dict(last=4))):
        g.vec(3, mt, x, **o)
    g.fend()
    g.matrix(6, 2, 3.0, nl=2, down=0)
    g.matrix(6, 221, 1.0, nl=2, down=0)
    g.fend()
    g.mend()
    both("bug_band", g, c4=C1(ip1=0))
    # the bounds of more groups than there are on the first page of the record
    # (306 words). The other bounds are 0: memory from the system that the
    # Fortran did not set, so these two cases change with MALLOC_PERTURB_
    g = Gendf(9228, 320, 4)
    g.head(300.0, [1.e10])
    g.vec(3, 1, 9.0, nl=2)
    g.vec(3, 102, 1.0)
    g.vec(3, 221, 1.0, last=20)
    g.fend()
    g.matrix(6, 51, .5, down=1)
    g.matrix(6, 221, .5, down=1)
    g.fend()
    g.mend()
    both("bug_bounds", g, groups="320 200 80", lam="80*1.")
    # a cross section record of more than one page of a text tape
    # (20 orders and 10 sigma zeroes: more than 306 words)
    both("bug_page", syn([(102, 1.0, dict(nl=20))], nz=10, nl=20), c4=C1(1, nz=10), c2="2 5 9")
    both("bug_page2", syn([CAP], later=L, temps=T2, nz=10, nl=20), c4=C1(2, nt=2, nz=7))
    # capture is missing at the second temperature
    both("bug_nocap", syn([CAP], later=([], []), temps=T2, nz=2), c4=C1(2, nt=2, nz=2))
    # the first temperature has a thermal reaction, the second one has not
    noth = syn([CAP], temps=T2)
    noth.lines = [x for k, x in enumerate(noth.lines) if x[72:75] != "221" or k < len(noth.lines) // 2]
    both("bug_nomti", noth, c4=C1(0, nt=2))
    both("bug_nomti1", syn([CAP], thermal=False), c4=C1(0))
    # fission without nubar
    both("bug_nonu", syn([CAP, (18, 1.0, {})]), c4=C1(1, inorf=1))
    # a flux of less than 1, and more than 1, for the current in the listing
    lowf = syn([CAP])
    both("bug_p1nrm", lowf, c2="1 4 9", groups="8 3 2 7")
    both("bug_dup", syn([CAP, CAP]))

    # p1scat uses its group number before it sets it; then the first section of
    # file 6 can be lost (here it is not mt2)
    def swap(g):
        """Move the first section of file 6 (mt2) after the second one."""
        out, k = [], 0
        while k < len(g.lines):
            if g.lines[k][70:75] == " 6  2" and g.lines[k - 1][70:75] == " 0  0":
                j = next(i for i in range(k, len(g.lines)) if g.lines[i][72:75] == "  0") + 1
                e = next(i for i in range(j, len(g.lines)) if g.lines[i][72:75] == "  0") + 1
                out += g.lines[j:e] + g.lines[k:j]
                k = e
            else:
                out.append(g.lines[k])
                k += 1
        g.lines = out
        return g

    for name, ires, isof in (("ires", 2, 0), ("chi", 0, 1), ("no", 0, 0), ("both", 1, 1)):
        both("bug_first6_" + name, swap(syn([CAP] + FIS, [(6, 16, .5, dict(first=5)), (6, 18, .8, {})],
                                            later=([CAP, (18, 1.0, {})], []), temps=T2, nz=2)),
             c4=C1(ires, nt=(2, 1)[isof], nz=2, ip1=0, isof=isof))
    both("bug_first6_nz4", swap(syn([CAP], [(6, 16, .5, dict(first=5))], nz=4)), c4=C1(2, nz=4, ip1=0))

    # ------------------------------------------- at and past the limits --
    # mt2 as the thermal reaction: only its thermal groups are special
    th2 = syn([CAP] + FIS, [(6, 51, .5, dict(first=5))], later=([CAP, (18, 1.0, {})], []), temps=T2, nz=2)
    both("lim_mtc2", th2, c4="2 2 1e10 1 7. 221 2")
    both("lim_mtc2sg", th2, c4="2 2 1000. 2 0. 221 2 1 0 0", c2="1 5 9")
    both("lim_mti2", th2, c4="1 2 1e10 0 7. 2 221 1 0 0", c2="2 5 9")
    both("lim_mti2t", th2, c4="2 2 1e10 0 7. 2 0")
    # more than 10 temperatures on the tape (NJOY2016 crashes with 13)
    for k in (10, 11, 12):
        many = syn([CAP], later=L, temps=[300.0 + 100 * i for i in range(k)], nz=2)
        both("lim_temp%d" % k, many, c4="0 2 1e10 0 7. 221 0", c2="1 5 9")
        both("lim_temp%dr" % k, many, c4="0 2 1e10 %d 7. 221 0 0" % k)
        both("lim_temp%du" % k, many, c4="2 2 1e10 1 7. 221 0")
    # a reference group that is not in the arrays: NJOY2016 reads the memory
    # next to them for the listing (farther away than here, or with more
    # temperatures, that memory changes with MALLOC_PERTURB_)
    for k in (0, 9):
        both("lim_ref%d" % k, syn([CAP], later=L, temps=T2, nz=2), groups="8 %d %d" % ((0, 3) if k == 0 else (3, 2)) + " %d" % k,
             lam="1. .5 .2" if k == 0 else L2, c4=C1(1, nt=2, nz=2))
    both("lim_nfg0", syn([CAP] + FIS), groups="8 0 3", lam="1. .5 .2", c4=C1(0, ip1=0, isof=1), c2="1 5 9")
    both("lim_nrg0", syn([CAP] + FIS), groups="8 0 0", lam="", c4=C1(0, isof=1))
    for k in (0, 70, 71, 72, 75):
        case("lim_pu_ref%d" % k, pu, wimsr(-26, 28, card2="2 %d 9" % (4 + k % 2), groups="69 %s %d" % ("0 27" if k == 0 else "14 13", k),
                                           lam="27*1." if k == 0 else "13*1."), t404)
    # up to 100 isotopes: the numbers 99 and 100 go past the arrays, to the
    # fission flag and to the fission product flag
    for k, last in ((98, 7), (99, 7), (100, 7), (100, 1), (100, 2)):
        ids = ["%d %.3f" % (1000 + i, .001 * i) for i in range(k - 1)] + ["%d .5" % last]
        for ires, fp in ((1, 0), (0, 1)):
            deck = run(24, 31, mat=MS + " 1", burn=" %d 3.2e-11/\n" % k + "".join(" %s/\n" % x for x in ids), c4=C1(ires) + " %d" % fp)
            case("lim_burn%d_%d%d" % (k, last, fp), "", deck, text=[(24, syn([CAP] + FIS).text())])
    # the second run has no numbers of its own
    again = "wimsr\n 24 32/\n 1 4 9/\n/\n 9228 5 9228.1 1/\n/\n 100 1./\n" + "/\n" * 100 + " 1. .5/\n"
    case("lim_burn_again", "", deck + again, text=[(24, syn([CAP] + FIS).text())])

    # --------------------------------------------------------- error exits --
    P = syn([CAP])
    E = [(24, P.text())]
    case("err_mat", "", run(24, 31, mat="9229 1 1."), text=E)
    case("err_grp", "", run(24, 31, groups="9 3 2"), text=E)
    case("err_grp69", "", run(24, 31, groups=None, c2="1"), text=E)
    case("err_ntis", "", run(24, 31, mat="9228 1 1. 1", burn=" 101 1./\n"), text=E)
    case("err_tape", "", run(23, 31), text=E)
    case("err_lam", "", "wimsr\n 24 31/\n 1 4 9/\n 8 3 2/\n 9228 1 1./\n 1 1 1e10 0 7. 221/\n", text=E)
    case("err_mode", "", run(-24, 31), text=E)
    case("err_nop1", "", run(24, 31, c4=C1(ip1=0)), text=[(24, syn([CAP], nl=1).text())])
    # a p1 matrix of one reaction that does not change with temperature
    g = Gendf(9228, 8, 4)
    g.head(300.0, [1.e10])
    for mt, x in ((1, 9.0), (2, 6.0), (102, 1.0)):
        g.vec(3, mt, x)
    g.fend()
    g.matrix(6, 51, .5, nl=2, first=5)
    g.fend()
    g.mend()
    both("err_notd", g, c4=C1(ip1=0))
    for name, mf, mt, c4 in (("xs", 3, 2, C1()), ("xs6", 6, 51, C1()), ("xs7", 6, 51, C1(1, ip1=0))):
        g = Gendf(9228, 8, 4)
        g.head(300.0, [1.e10])
        g.section(mf, mt, 1, 1, [(ig, 1, 2, lambda k, iz, il: 1.0) for ig in range(1, 9)], words=30100)
        g.fend()
        g.mend()
        both("err_" + name, g, c4=c4)
    # the scratch storage of xseco: full matrices, about 130 words too many, in
    # the part without and in the part with the thermal groups
    for name, ngn, last, low, cards in (("store", 243, 1, 243, "243 120 122"), ("store_t", 245, 244, 1, "245 1 1")):
        g = Gendf(9228, ngn, 4)
        g.head(300.0, [1.e10])
        g.vec(3, 1, 9.0, nl=2)
        g.vec(3, 102, 1.0)
        g.vec(3, 221, 1.0, last=last + 1)
        g.fend()
        if last == 1:
            g.matrix(6, 51, .5, down=ngn)
        g.section(6, 221, 1, 1, [(ig, 1, ig + 1, lambda k, iz, il: 1.0) for ig in range(1, last + 1)]
                  + [(ngn, low, ngn - low + 2, lambda k, iz, il: .5)])
        g.fend()
        g.mend()
        case("err_" + name, "moder\n 24 -25/\n", run(-25, 31, groups=cards, lam="122*1.", c2="0 4 9"),
             text=[(24, g.text())])

    # tapes with one damaged line, from a fixed generator
    seed = 20162

    def rnd(k):
        nonlocal seed
        seed = (seed * 1103515245 + 12345) % 2 ** 31
        return (seed >> 8) % k

    B = [syn([CAP] + FIS, [lambda g, t: g.spectrum(6, 18, 3, 8, temp=t), (6, 51, .5, dict(first=5))],
             later=([CAP, (18, 1.0, {})], []), temps=T2, nz=2).text().split("\n"),
         syn([CAP, (16, .1, dict(first=8)), (252, .1, {})], [(6, 16, .2, dict(first=8)), (6, 51, .5, dict(first=5))],
             later=L, temps=T2, nz=3).text().split("\n")]
    # (with these, NJOY2016 uses memory that it did not set, or that is not its
    # own: the output changes with MALLOC_PERTURB_)
    UNSET = (14, 15, 38, 44, 45, 71, 74, 97, 104, 127, 131, 157, 189, 194, 217, 218, 219, 226, 246, 248, 297)
    for k in range(300):
        lines = list(B[k % 2])
        i = 1 + rnd(len(lines) - 2)
        how, col = k // 6 % 5, 11 * (2 + rnd(4))
        if how == 0:
            lines = lines[:i] + [""]
        elif how == 1:
            del lines[i]
        elif how == 2:
            j = 1 + rnd(len(lines) - 2)
            lines[i], lines[j] = lines[j], lines[i]
        elif how == 3:
            col = 11 * rnd(2)
            lines[i] = lines[i][:col] + (" 1.234567+3", "-9.876543-2", " 0.000000+0")[rnd(3)] + lines[i][col + 11:]
        else:
            lines[i] = lines[i][:col] + "%11d" % (0, 1, 2, 3, 5, 8, 17, -1)[rnd(8)] + lines[i][col + 11:]
        if k in UNSET:
            continue
        case("x_%03d" % k, "", run(24, 31, c2="2 %d 9" % (4 + k // 30 % 2),
                                   c4=C1(k // 2 % 3, nt=2, nz=2, ip1=k // 3 % 2, isof=1)), text=[(24, "\n".join(lines))])
    print("cases: %d" % n)


if __name__ == "__main__":
    main()
