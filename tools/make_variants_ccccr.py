#!/usr/bin/env python3
"""Make extra CCCCR cases (NJOY2016 tests 02 and 76 are the only decks that
call it).

pre.input makes the GENDF tape (MODER, RECONR, BROADR, sometimes UNRESR, then
GROUPR, by the Fortran); run.input is CCCCR alone (one or more runs).

  t76      the CCCCR run of test 76 (its module names are in quotes)
  pu_*     Pu-238 (ENDF/B-IV) with three temperatures and six sigma zeros:
           each option, each file
  u5_*     U-235 (ENDF/B-V): delayed neutrons, fission matrices, DLAYXS
  two_*    two or three materials on one tape, also in another order, two
           times, and not there
  g_*      69, 172 and 187 groups: matrices with a block for each group, BRKOXS with
           a record for each reaction
  m_*      a sweep of real materials
  s_*      GENDF tapes written by this script: every reaction, fission from
           partial reactions, spectra from the input, average velocities
  bug_*    input with which NJOY2016 gives wrong data: the port must give the
           same wrong data
  err_*    error exits
  x_*      synthetic tapes with one damaged line, always the same ones

Usage: make_variants_ccccr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

from make_variants_matxsr import Gendf, gr, pre


def iso(mat, name, xspo="10.", dat="0 235.04 3.2e-11 1.2e-12 300. 11.5 .02"):
    """One isotope: its names and number, and its card for ISOTXS."""
    return (mat, name, xspo, dat)


def ccccr(units, isos, ngps, ifopt=1, lord=3, uid="1 1 'njoy user'", title="ccccr variant", nsblk=1, up=0, down=None,
          ichix=-1, spec=None, sh=None, card=None):
    """The cards of one run. spec: the numbers of the chi card; sh: the
    temperatures and the sigma zeros for BRKOXS (a number of values below
    zero takes all those on the tape)."""
    u = [int(x) for x in units.split()]
    s = "ccccr\n %s/\n %s/\n '%s'/\n %d 0 %d %d %d/\n" % (units, uid, title, ngps, len(isos), lord, ifopt)
    for mat, name, xspo, _ in isos:
        s += " '%s' '%s' endfb '%5d' %d %s/\n" % (name, name, mat, mat, xspo)
    if u[1]:
        s += " %s/\n" % (card or "%d %d %d %d" % (nsblk, up, ngps if down is None else down, ichix))
        if ichix > 0:
            s += " %s/\n" % spec
        for i in isos:
            s += " %s/\n" % i[3]
    if u[2]:
        nt, temps, nz, sigz = sh
        s += " %d %d/\n" % (nt, nz)
        s += "".join(" %s/\n" % v for k, v in ((nt, temps), (nz, sigz)) if k > 0)
    return s


ALL = " 3/\n 6/\n"


def later(card, temps):
    """The GROUPR cards of all the temperatures."""
    return card + " 0/\n" + (" 3 1/\n 3 2/\n 3 18/\n 3 102/\n 6 2/\n 0/\n") * (len(temps.split()) - 1)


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
        with open(os.path.join(d, "run.input"), "w", encoding="utf-8", errors="surrogateescape") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    # -------------------------------------------------- Pu-238 of test 02 --
    T3, Z6 = "300. 900. 2100.", "1.e10 1.e5 1.e4 1000. 100. 10."
    pu = (pre([1050], temps=T3, tol=".02", unresr="1050 3 6 1/\n %s/\n %s/\n 0" % (T3, Z6))
          + gr(-24, 1050, "3 0 3 3 3 6 1", T3, Z6, later(" 3/\n 6 2/\n 6 16/\n 6 17/\n 6 18/\n 6 51/\n 6 -59/\n 6 91/\n", T3) + " 0/\n")
          + "moder\n -24 25/\n")
    t404 = [(20, "t404")]
    P = [iso(1050, "pu238", "10.89", "0 2.3821e02 3.3003e-11 1.7461e-12 0. 1.e10 0.0")]
    SH = (3, T3, 6, Z6)
    CHI = " ".join("%.3f" % (1. / (k + 1)) for k in range(30))
    for name, un, kw in (
            ("base", "30 31 0", {}),
            ("iso", "30 0 0", {}),
            ("brk", "0 31 0", {}),
            ("quiet", "30 31 0", dict(uid="0")),
            ("uid", "30 31 0", dict(uid="1 77 'abcdefghijklmnop'", title="x" * 80)),
            ("null", "30 31 0", dict(uid="", title="")),
            ("p0", "30 31 0", dict(lord=0)),
            ("p1", "30 31 0", dict(lord=1)),
            ("p5", "30 31 0", dict(lord=5)),
            ("p8", "30 0 0", dict(lord=8)),
            ("p9", "30 0 0", dict(lord=9)),
            ("p9q", "30 0 0", dict(lord=9, uid="0")),
            ("blk", "30 31 0", dict(nsblk=30)),
            ("blk5", "30 0 0", dict(nsblk=5)),
            ("blk7", "30 0 0", dict(nsblk=7, lord=1)),
            ("opt2", "30 31 0", dict(ifopt=2)),
            ("opt2p0", "30 0 0", dict(ifopt=2, lord=0)),
            ("opt2p1", "30 0 0", dict(ifopt=2, lord=1)),
            ("opt2p4", "30 0 0", dict(ifopt=2, lord=4)),
            ("opt2p7", "30 0 0", dict(ifopt=2, lord=7, uid="0")),
            ("opt2blk", "30 31 0", dict(ifopt=2, nsblk=30)),
            ("opt2blkp0", "30 0 0", dict(ifopt=2, nsblk=30, lord=0)),
            ("opt2blkp1", "30 0 0", dict(ifopt=2, nsblk=30, lord=1)),
            ("opt2blk5", "30 0 0", dict(ifopt=2, nsblk=5)),
            ("chi", "30 0 0", dict(ichix=1, spec=CHI)),
            ("chi2", "30 0 0", dict(ichix=1, spec=CHI, ifopt=2, nsblk=30)),
            ("chinull", "30 0 0", dict(ichix=1, spec="5*1. 3*,2*.5 .1234567891234 1.5+1 2d0")),
            ("bands", "30 31 0", dict(up=3, down=7)),
            ("t1", "0 31 0", dict(sh=(1, "300.", 6, Z6))),
            ("t2", "0 31 0", dict(sh=(2, "900. 2100.", 3, "1e10 100. 10."))),
            ("t2b", "0 31 0", dict(sh=(2, "2100. 300.", 3, "10. 1e10 1000."))),
            ("tall", "0 31 0", dict(sh=(-3, T3, -6, Z6))),
            ("tall9", "0 31 0", dict(sh=(-9, T3, -9, Z6))),
            ("tnear", "0 31 0", dict(sh=(3, "300.02 900.1 2100.", 6, "1.00001e10 1.0002e5 1e4 999.95 100. 10."))),
            ("z1", "0 31 0", dict(sh=(3, T3, 1, "1e10"))),
            ("zno", "0 31 0", dict(sh=(3, T3, 1, "55."))),
            ("tno", "0 31 0", dict(sh=(1, "700.", 2, "1e10 10."))),
            ("tmany", "0 31 0", dict(sh=(6, "100. 200. " + T3 + " 5000.", 8, "1e12 1. " + Z6)))):
        u, o = ((-24, 25), (25, -24))[n % 2]
        case("pu_" + name, pu, ccccr("%d %s" % (u, un), P, 30, **dict(dict(sh=SH), **kw)), t404)
    # more runs in one deck: the module keeps its values and its container
    case("pu_again", pu, ccccr("-24 30 31 0", P, 30, sh=SH, ifopt=2) + ccccr("25 32 33 0", P, 30, sh=(2, T3, 3, Z6), nsblk=30)
         + ccccr("25 0 34 0", P, 30, sh=(-3, T3, -6, Z6)), t404)
    case("pu_nulls", pu, ccccr("-24 30 31 0", P, 30, sh=SH) +
         "ccccr\n -24 32 33/\n/\n/\n/\n/\n 1 0 30 -1/\n/\n/\n/\n/\n", t404)
    case("pu_chiagain", pu, ccccr("-24 30 31 0", P, 30, sh=SH, ichix=1, spec=CHI) + ccccr("25 32 0 0", P, 30, ichix=1, spec="4*2."), t404)

    # --------------------------------------------------------------- U-235 --
    # test 76: tools/build_corpus.py does not find its modules, because their
    # names are in quotes
    with open(os.path.join(res, "..", "76", "input")) as f:
        head, tail = f.read().split(" 'ccccr'\n")
    case("t76", head, "ccccr\n" + tail.split(" 'stop'")[0], [(20, "n-092_U_235-ENDF8.0.endf")])

    c511 = [(20, "t511")]
    U = iso(1395, "u235", "11.5", "2 235.04 3.2e-11 1.2e-12 300. 11.5 .02")
    C = iso(1306, "cnat", "4.75", "4 11.89 0. 1.e-12 300. 4.7 .08")
    T2, Z3 = "300. 900.", "1.e10 1.e3 50."
    SH2 = (2, T2, 3, Z3)
    for name, rx in (("dly", " 3/\n 3 452/\n 3 455/\n 3 251/\n 3 252/\n 3 259/\n 5 455/\n 6 18/\n 6 2/\n 6 16/\n 6 17/\n 6 51/\n 6 -66/\n 6 91/\n"),
                     ("mat", " 3/\n 3 251/\n 3 252/\n 3 455/\n 3 259/\n 5 455/\n 6/\n"), ("no", ALL)):
        tape = (pre([1395], temps=T2, tol=".05") + gr(-24, 1395, "3 0 3 3 2 3 1", T2, Z3, later(rx, T2) + " 0/\n")
                + "moder\n -24 25/\n")
        for k, (un, kw) in enumerate((("30 31 32", {}), ("30 31 0", dict(ifopt=2)), ("30 0 32", dict(ichix=1, spec=CHI)),
                                      ("0 31 32", {}), ("0 0 32", {}), ("0 0 32", dict(uid="0")),
                                      ("30 31 32", dict(nsblk=30, lord=1)))):
            case("u5_%s%d" % (name, k), tape, ccccr("%d %s" % ((-24, 25)[k % 2], un), [U], 30, sh=SH2, **kw), c511)

    # ------------------------------------------------- more than one material --
    ND = " 3/\n 3 455/\n 5 455/\n 6/\n"
    ab = (pre([1306, 1395], temps=T2, tol=".05")
          + gr(-28, 1306, "3 0 3 3 2 3 1", T2, Z3, later(ALL, T2).replace(" 3 18/\n", "") + " 1395/\n" + later(ND, T2) + " 0/\n")
          + "moder\n -28 27/\n")
    N1, N2 = iso(1234, "none"), iso(9999, "miss")
    # (NJOY2016 stops at the second isotope of an ISOTXS run with a binary tape)
    for name, tape, un, isos, kw in (
            ("cu", ab, "30 31 32", [C, U], {}), ("uc", ab, "30 31 32", [U, C], {}), ("cu2", ab, "30 31 32", [C, U], dict(ifopt=2)),
            ("cublk", ab, "30 31 0", [C, U], dict(nsblk=30)), ("cu2blk", ab, "30 0 0", [C, U], dict(nsblk=30, ifopt=2)),
            ("u", ab, "30 31 32", [U], {}), ("c", ab, "30 31 0", [C], {}), ("cd", ab, "30 0 0", [C], dict(ichix=0)),
            ("miss1", ab, "30 0 32", [C, U, N1], {}), ("miss2", ab, "30 0 0", [N1, C, U, N2], {}),
            ("miss3", ab, "30 0 0", [N1, C], dict(ifopt=2)), ("miss4", ab, "30 0 0", [N1, N2, C], dict(uid="0")),
            ("missall", ab, "30 0 0", [N1, N2], {}), ("missq", ab, "30 0 32", [N1, U, C], dict(uid="0")),
            ("missd", ab, "0 0 32", [N1, U], {}), ("missb", ab, "0 31 0", [C, U, N1], {}), ("brk", ab, "0 31 32", [U, C], {}),
            ("same", ab, "30 0 32", [C, C, U], {})):
        case("two_" + name, tape, ccccr("%d %s" % (-28 if name in ("cu", "missd", "missb", "u", "brk") else 27, un), isos, 30, sh=SH2, **kw), c511)
    case("two_again", ab, ccccr("27 30 31 32", [C, U], 30, sh=SH2) + ccccr("-28 33 0 34", [U], 30)
         + ccccr("27 0 35 36", [C, U], 30, sh=(-2, T2, -3, Z3)), c511)

    # ------------------------------------------- 69, 172 and 187 groups --
    h2 = [(20, "n-001_H_002-ENDF8.0.endf")]
    D = [iso(128, "d", "3.39", "7 1.997 0. 1.e-12 300. 3.39 .06")]
    for ign, ng in ((9, 69), (18, 172), (10, 187)):
        T5 = " ".join("%d." % (300 + 100 * k) for k in range(5))
        Z7 = "1.e10 1.e4 1.e3 300. 100. 30. 10."
        tape = (pre([128], temps=T5, tol=".05") + gr(-24, 128, "%d 0 3 5 5 7 1" % ign, T5, Z7, later(ALL, T5).replace(" 3 18/\n", "") + " 0/\n")
                + "moder\n -24 25/\n")
        for name, un, kw in (("a", "30 31 0", {}), ("b", "30 0 0", dict(lord=5)), ("c", "30 0 0", dict(ifopt=2, lord=5, uid="0")),
                             ("d", "30 0 0", dict(ifopt=2, nsblk=ng)), ("e", "30 0 0", dict(nsblk=ng, lord=5)),
                             ("f", "0 31 0", dict(uid="0", sh=(20, T5 + " 15*1.", 5, Z7))),
                             ("g", "0 31 0", dict(uid="1", sh=(20, T5 + " 15*1.", 5, Z7)))):
            case("g_%d%s" % (ng, name), tape, ccccr("%d %s" % ((-24, 25)[n % 2], un), D, ng, **dict(dict(sh=(5, T5, 7, Z7)), **kw)), h2)

    # ----------------------------------------------------- real materials --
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
        dl = " 3 455/\n 5 455/\n" if name == "pu241" else ""
        sf = later(" 3/\n" + dl + " 6/\n", T2)
        if mat < 9000:
            sf = sf.replace(" 3 18/\n", "")
        tape = pre([mat], temps=T2, tol=".05") + gr(-24, mat, "3 0 3 3 2 3 1", T2, Z3, sf + " 0/\n") + "moder\n -24 25/\n"
        for j, (un, kw) in enumerate((("30 31 0", {}), ("30 31 32" if dl else "30 31 0", dict(ifopt=2, nsblk=(1, 30)[k % 2])))):
            case("m_%s%d" % (name, j), tape, ccccr("%d %s" % ((-24, 25)[(k + j) % 2], un), [iso(mat, name)], 30, sh=SH2, **kw), [(20, f)])

    # ---------------------------------------------------- synthetic tapes --
    def syn(vecs=(), mats=(), later=None, temps=(300.0,), nz=1, nl=2, ngn=8, mat=9228, tail=None, elastic=True, **kw):
        """vecs: (mt, scale, options); mats: (mt, scale, options) or a function
        of the tape; later: vecs and mats of the next temperatures; tail: a
        function that writes file 5 (before file 6)."""
        g = Gendf(mat, ngn, 4)
        for k, temp in enumerate(temps):
            v, m = (vecs, mats) if k == 0 else later or ((), ())
            g.head(temp, [1.e10, 1000.0, 100.0, 10.0, 1.0, .5, .4, .3, .2, .1][:nz], **kw)
            g.vec(3, 1, 9.0 + k, nl=nl, nz=nz, temp=temp)
            g.vec(3, 2, 6.0 + k, nl=1, nz=nz, temp=temp)
            for x in v:
                if callable(x):
                    x(g, temp)
                else:
                    g.vec(3, x[0], x[1], **dict(dict(nz=nz, temp=temp), **x[2]))
            g.fend()
            if tail:
                tail(g, temp)
                g.fend()
            if elastic:
                g.matrix(6, 2, 3.0 + k, nl=nl, nz=nz, temp=temp)
            for x in m:
                if callable(x):
                    x(g, temp)
                else:
                    g.matrix(6, x[0], x[1], **dict(dict(nl=nl, temp=temp), **x[2]))
            g.fend()
            g.mend()
        return g

    def join(*tapes):
        """One tape with the materials of all of them."""
        g = Gendf(tapes[0].mat, 8, 4)
        for t in tapes:
            g.lines += t.lines[1:]
        return g

    X = [iso(9228, "syn")]
    S1 = (1, "300.", 1, "1e10")

    def both(name, g, units="31 32 0", isos=X, ngps=8, **kw):
        """The tape as text and as a binary tape."""
        kw.setdefault("sh", S1)
        case(name + "_a", "", ccccr("24 " + units, isos, ngps, **kw), text=[(24, g.text())])
        case(name + "_b", "moder\n 24 -25/\n", ccccr("-25 " + units, isos, ngps, **kw), text=[(24, g.text())])

    CAP = (102, 1.0, {})
    FIS = (18, 2.0, {})
    IN = (51, .5, dict(first=2))
    both("s_plain", syn([CAP], [IN]))
    both("s_opt2", syn([CAP], [IN]), ifopt=2)
    both("s_all", syn([CAP] + [(mt, .1 + .01 * k, {}) for k, mt in enumerate((16, 17, 103, 104, 105, 107, 6, 7, 8, 9, 251, 252))],
                      [(mt, .1, {}) for mt in (6, 7, 8, 9, 16, 17, 46, 47, 48, 49, 50, 51, 91)]), lord=1)
    both("s_all2", syn([CAP] + [(mt, .1, {}) for mt in (16, 103, 104, 105, 107)],
                       [(mt, .1, {}) for mt in (9, 16, 46, 49, 51, 91)]), ifopt=2, nsblk=8)
    both("s_n2n7", syn([CAP, (7, .2, dict(first=5))], [(7, .4, dict(first=5))]))
    for name, mt in (("p", 103), ("d", 104), ("t", 105), ("a", 107)):
        both("s_n" + name, syn([CAP, (mt, .3, {})]))
    sp = lambda mt, nconst=3, ng=8, **kw: lambda g, t: g.spectrum(6, mt, nconst, ng, temp=t, **kw)
    chi8 = "1. .5 .25 .1 .2 .3 .4 .6"
    for name, kw in (("", {}), ("c", dict(ichix=1, spec=chi8)), ("2", dict(ifopt=2))):
        both("s_f18" + name, syn([CAP, FIS], [sp(18)]), **kw)
        both("s_f18m" + name, syn([CAP, FIS], [(18, .8, {})]), **kw)
        both("s_f19" + name, syn([CAP, FIS] + [(mt, .7, {}) for mt in (19, 20, 21, 38)], [(mt, .5, dict(first=2)) for mt in (19, 20, 21, 38)]), **kw)
        both("s_f1819" + name, syn([CAP, FIS, (19, 1.0, {})], [(18, .5, {}), sp(19), (20, .1, dict(first=6))]), **kw)
    both("s_f19only", syn([CAP, (19, 1.0, {})], [(19, .5, {})]))
    both("s_f18lo", syn([CAP, FIS], [sp(18, 8, 6, lo=3)]))
    both("s_f18z", syn([CAP, (18, 0.0, {})], [(18, .5, {})]))
    # chi for more than one incident group (ichix > 1): full matrices
    for k in (2, 3, 8):
        s = " ".join("%d" % (1 + j * k // 8) for j in range(8))
        both("s_chi%d" % k, syn([CAP, FIS], [(18, .8, {})]), ichix=k, spec=s)
        both("s_chi%dopt2" % k, syn([CAP, FIS], [(18, .8, {}), IN]), ichix=k, spec=s, ifopt=2, nsblk=8)
    vel = lambda g, t: g.vec(3, 259, 1.e-3, temp=t)
    both("s_vel", syn([CAP, vel]))
    nud = lambda g, t: g.section(3, 455, 1, 1, [(ig, 1, 3, lambda k, iz, il, ig=ig: (1.0 / ig, .016, 1.1)[k]) for ig in range(1, 9)], temp=t)
    dl = lambda g, t: g.section(5, 455, 6, 1, [(8, 2, 6, lambda k, iz, il: .1 / (k + 1) / (il + 1))], temp=t)
    dly = syn([CAP, FIS, nud], [(18, .8, {})], tail=dl)
    both("s_delay", dly, units="31 32 33")
    both("s_delayc", dly, units="31 0 33", ichix=1, spec=chi8)
    both("s_delay2", dly, units="31 0 33", ichix=2, spec="4*1 4*2")
    both("s_delaysp", syn([CAP, FIS, nud], [sp(18)], tail=dl), units="31 0 33")
    dl8 = lambda g, t: g.section(5, 455, 8, 1, [(8, 1, 9, lambda k, iz, il: .1 / (k + 1) / (il + 1))], temp=t)
    both("s_delay8", syn([CAP, FIS, nud], [(18, .8, {})], tail=dl8), units="0 0 33")
    dl9 = lambda g, t: g.section(5, 455, 9, 1, [(8, 1, 9, lambda k, iz, il: .1 / (k + 1) / (il + 1))], temp=t)
    both("s_delay9", syn([CAP, FIS, nud], [(18, .8, {})], tail=dl9), units="0 0 33")
    dl0 = lambda g, t: g.section(5, 455, 0, 1, [(8, 1, 9, lambda k, iz, il: .1)], temp=t)
    both("s_delay0", syn([CAP, FIS, nud], [(18, .8, {})], tail=dl0), units="0 0 33")
    chi5 = lambda g, t: g.section(5, 18, 1, 1, [(8, 1, 9, lambda k, iz, il: .1 / (k + 1))], temp=t)
    both("s_nodelay", syn([CAP, FIS], [(18, .8, {})], tail=chi5), units="0 0 33")
    mt456 = lambda g, t: g.section(5, 456, 1, 1, [(8, 1, 9, lambda k, iz, il: .1 / (k + 1))], temp=t)
    both("s_mt456", syn([CAP, FIS], [(18, .8, {})], tail=mt456), units="0 0 33")
    # rows of zeros at the end of a printed table
    dlz = lambda g, t: g.section(5, 455, 6, 1, [(8, 5, 5, lambda k, iz, il: .1 / (k + 1) / (il + 1))], temp=t)
    both("s_delayz", syn([CAP, FIS, nud], [(18, .8, {})], tail=dlz), units="0 0 33")
    dly8 = lambda g, t: g.section(5, 455, 6, 1, [(8, 1, 9, lambda k, iz, il: 0. if 1 <= k <= 3 else .1 / (k + 1) / (il + 1))], temp=t)
    both("s_delayy", syn([CAP, FIS, nud], [(18, .8, {})], tail=dly8), units="0 0 33")
    # a delayed neutron section that is not the first one of file 5
    both("s_delayl", syn([CAP, FIS, nud], [(18, .8, {})], tail=lambda g, t: (chi5(g, t), dl(g, t))), units="31 0 33")
    # file 5 without delayed neutrons as the last file, before a material that
    # has them, and before MT456
    n5 = syn([CAP, FIS, nud], tail=chi5, elastic=False)
    d2 = syn([CAP, FIS, nud], tail=dl, mat=1111, elastic=False)
    XY = [X[0], iso(1111, "two")]
    both("s_dly18", n5, units="0 0 33")
    both("s_dly18n", join(n5, d2), isos=XY, units="0 0 33")
    both("s_dly18f", join(syn([CAP, FIS, nud], [IN], tail=chi5), d2), isos=XY, units="0 0 33")
    both("s_dlynof5", join(syn([CAP, FIS, nud], elastic=False), d2), isos=XY, units="0 0 33")
    both("s_dlyboth", join(syn([CAP, FIS, nud], tail=lambda g, t: (chi5(g, t), dl(g, t))), d2), isos=XY, units="0 0 33")
    both("s_dly456", syn([CAP, FIS, nud], tail=lambda g, t: (chi5(g, t), mt456(g, t))), units="0 0 33")
    # text that is not ASCII, also cut between the two bytes of a character
    both("s_utf8", dly, isos=[iso(9228, "\u00fcran")], uid="1 1 'abcde\u00e9 \u00e9'", title="spectre d\u00e9 r\u00e9f\u00e9rence \u00e9\u00e9\u00e9\u00e9\u00e9", units="31 32 33")
    # the same where the end of the item cuts a character
    both("s_utf8c", dly, isos=[iso(9228, "abcde\u00e9")], uid="1 1 'abcdefghijk\u00e9'", title="x" * 71 + "\u00e9", units="31 32 33")
    # Latin-1 text (\udcXX is the byte XX)
    both("s_latin1", dly, isos=[iso(9228, "\udcfcran")], uid="1 1 'abcde\udce9 \udce9'", title="spectre d\udce9 r\udce9f\udce9rence", units="31 32 33")
    # shielding: temperatures, sigma zeros, matrices at the later temperatures
    T2f, L2 = (300.0, 600.0), ([CAP], [])
    ZF = "1.e10 1000. 100."
    for name, L, kw, s in (
            ("a", L2, {}, {}), ("b", L2, {}, dict(sh=(2, "300. 600.", 2, "1000. 100."))), ("c", L2, {}, dict(sh=(1, "600.", 3, ZF))),
            ("d", ([CAP, FIS], []), {}, {}), ("e", ([], []), {}, {}), ("f", None, {}, {}), ("g", L2, dict(nl=1), {}),
            ("h", ([CAP], [IN]), {}, {}), ("i", L2, dict(nl=4), dict(lord=4)), ("j", L2, dict(elastic=False), {})):
        both("s_t2" + name, syn([CAP, FIS], [IN], later=L, temps=T2f, nz=3, **kw), **dict(dict(sh=(2, "300. 600.", 3, ZF), units="0 32 0"), **s))
    both("s_nz10", syn([CAP], nz=10), sh=(1, "300.", 10, "1.e10 1000. 100. 10. 1. .5 .4 .3 .2 .1"), units="0 32 0")
    both("s_nz10q", syn([CAP], nz=10), sh=(1, "300.", 10, "1.e10 1000. 100. 10. 1. .5 .4 .3 .2 .1"), units="0 32 0", uid="0")
    both("s_nz9", syn([CAP], nz=9), sh=(1, "300.", 9, "1.e10 1000. 100. 10. 1. .5 .4 .3 .2"), units="0 32 0")
    both("s_nz8", syn([CAP], nz=8, later=L2, temps=T2f), sh=(2, "300. 600.", 8, "1.e10 1000. 100. 10. 1. .5 .4 .3"), units="0 32 0")
    both("s_t3", syn([CAP], later=L2, temps=(273.16, 600.0, 900.0), nz=3), sh=(-3, "1. 1. 1.", -3, "3*1."))
    both("s_mt1zero", syn([(102, 0.0, {})], later=L2, temps=T2f, nz=2), sh=(2, "300. 600.", 2, ZF), units="0 32 0")
    # several synthetic materials
    A, B, G = (syn([CAP] + v, m, later=L2, temps=T2f, nz=3, mat=mt) for mt, v, m in (
        (9228, [FIS], [(18, .8, {})]), (1111, [], [IN]), (2222, [(103, .1, {}), (16, .2, {})], [(16, .3, {}), (91, .2, {})])))
    three = join(A, B, G)
    I3 = [iso(9228, "aaa"), iso(1111, "bbb", "5.5"), iso(2222, "ccc", "6.5")]
    SH3 = (2, "300. 600.", 3, ZF)
    both("s_three", three, isos=I3, sh=SH3)
    both("s_three2", three, isos=I3[::-1], sh=SH3, ifopt=2, nsblk=8)
    both("s_threeb", three, isos=I3[1:], sh=(-2, "", -3, ""))
    both("s_threer", join(G, B, A), isos=I3, sh=SH3, ifopt=2)
    both("s_threeq", join(G, B, A), isos=I3[:2], sh=SH3, units="31 32 0", uid="0")
    both("s_threechi", three, isos=I3, ichix=2, spec="4*1 4*2", units="31 0 0")
    odd = join(*[syn([CAP, FIS], [(18, .8, {}), IN], ngn=7, mat=m) for m in (9228, 1111)])
    both("s_odd", odd, isos=I3[:2], ngps=7)
    both("s_odd2", odd, isos=I3[:2], ngps=7, ifopt=2, nsblk=7, ichix=1, spec="7*1.")
    many = join(*[syn([CAP], [IN], mat=100 + k) for k in range(12)])
    both("s_many", many, isos=[iso(100 + k, "i%d" % k) for k in range(12)])
    both("s_rows", syn([CAP], [(51, .5, dict(first=1, down=8)), (52, 0.0, {})], nl=3))
    both("s_rowsq", syn([CAP], [(51, .5, dict(first=1, down=8)), (52, 0.0, {})], nl=3), uid="0")
    both("s_zeros", syn([CAP], [(51, .5, dict(first=4, down=0)), (60, .5, dict(first=7, down=2))]))
    both("s_none", syn([CAP], elastic=False))

    # 320 groups: the bounds are in more than one page of the record
    big = syn([CAP], [(51, .5, dict(down=2))], ngn=320, nl=1)
    for name, un, kw in (("a", "31 0 0", {}), ("b", "0 32 0", {}), ("c", "31 0 0", dict(ifopt=2, nsblk=320)), ("d", "31 0 0", dict(nsblk=320))):
        both("s_big" + name, big, units=un, ngps=320, lord=0, **kw)
    # matrices that need more than one pass over the tape
    full = syn([CAP], [(51, .5, dict(down=230))], ngn=230, nl=2)
    for k, kw in enumerate((dict(lord=1, nsblk=230), dict(lord=1, ifopt=2, nsblk=230), dict(lord=3, ifopt=2), dict(lord=2, ifopt=2, nsblk=230),
                            dict(lord=3), dict(lord=0, ifopt=2, nsblk=230), dict(lord=3, ifopt=2, nsblk=230))):
        case("s_full%d" % k, "moder\n 24 -25/\n", ccccr("-25 31 0 0", X, 230, **dict(dict(uid="0"), **kw)), text=[(24, full.text())])
    # too many groups for the container
    for k, (ngn, kw) in enumerate(((330, dict(lord=5)), (300, dict(lord=8)), (200, dict(lord=19)), (260, dict(lord=15, ifopt=2)))):
        case("err_store%d" % k, "", ccccr("24 31 0 0", X, ngn, uid="0", **kw), text=[(24, syn([CAP], [IN], ngn=ngn, nl=2, nz=2).text())])

    two = syn([CAP], ngn=2, nl=1).text()
    for lord in (40000, 25000):
        case("err_lord%d" % lord, "", ccccr("24 31 0 0", X, 2, uid="0", lord=lord), text=[(24, two)])
    case("err_bounds", "", ccccr("24 0 32 0", X, 8000, sh=S1), text=[(24, syn([CAP], ngn=8000, nl=1, elastic=False).text())])
    dw = syn([CAP, FIS], ngn=330, nl=1, elastic=False, tail=lambda g, t: g.section(5, 455, 8, 1, [(330, 1, 9, lambda k, iz, il: .1)], temp=t))
    case("err_families", "", ccccr("24 0 0 33", X + [iso(100 + k, "i%d" % k) for k in range(39)], 330), text=[(24, dw.text())])

    # ---------------------------------------- input that gives wrong data --
    # constant spectra with a chi matrix: NJOY2016 uses an old group number
    # (with more groups than here it destroys its own data and crashes)
    for ngn, s in ((2, "1 2"), (3, "1 1 2"), (3, "2 2 1"), (4, "1 1 2 2"), (4, "0 0 0 1")):
        for ns in (1, 2):
            small = Gendf(9228, ngn, 4)
            small.head(300.0, [1.e10])
            for mt, x in ((1, 9.0), (18, 2.0), (102, 1.0)):
                small.vec(3, mt, x)
            small.section(3, 455, 1, 1, [(ig, 1, 3, lambda k, iz, il: (1.0, .016, 1.1)[k]) for ig in range(1, ngn + 1)])
            small.fend()
            small.matrix(6, 2, 3.0, nl=1)
            small.spectrum(6, 18, ns, ngn)
            small.fend()
            small.mend()
            both("bug_chisp%d%s_%d" % (ngn, s.replace(" ", ""), ns), small, ngps=ngn, ichix=2, spec=s, units="31 0 0")
    both("bug_chi0", syn([CAP, FIS], [(18, .8, {})]), ichix=0)
    both("bug_chi0d", dly, ichix=0)
    both("bug_chi0_3", three, isos=I3, sh=SH3, ichix=0)
    both("bug_chineg2", syn([CAP, FIS], [(18, .8, {})]), ichix=-2)
    both("bug_chineg3", dly, ichix=-3)
    # the same with a constant spectrum: the group number has no value, which
    # is 1 after a binary tape (and a crash after a text tape), or comes from
    # the delayed neutrons
    fsp, dsp = syn([CAP, FIS], [sp(18)]), syn([CAP, FIS, nud], [sp(18)], tail=dl)
    for k in (0, -2, -3, 2):
        kw = dict(ichix=k, spec="8*1", ifopt=1 + k % 2, lord=1)
        case("bug_chisp%d_b" % k, "moder\n 24 -25/\n", ccccr("-25 31 0 0", X, 8, **kw), text=[(24, fsp.text())])
        both("bug_chispd%d" % k, dsp, units="31 0 0", **kw)
    # a second run without input spectrum numbers: NJOY2016 takes words that
    # the first run left (text gives a number that is too large for an integer)
    for ngn in (2, 3, 8):
        vf = syn([CAP, FIS, lambda g, t: g.section(3, 455, 1, 1, [(ig, 1, 3, lambda k, iz, il, ig=ig: (1.0 / ig, .016, 1.1)[k])
                                                                  for ig in range(1, ngn + 1)], temp=t)], [(18, .8, {})], ngn=ngn)
        # (with 8 groups and a user name, the number makes NJOY2016 crash)
        for name, u, kw in (("brk", "0 52 0", dict(uid="0")), ("brku", "0 52 0", {}), ("iso", "51 0 0", {}), ("dly", "0 0 53", {})):
            if (ngn, name) == (8, "brku"):
                continue
            for k in (0, -2, -3):
                for sfx, t, mod in (("a", "24 ", ""), ("b", "-25 ", "moder\n 24 -25/\n")):
                    case("bug_two_%s%d_%d_%s" % (name, ngn, -k, sfx), mod,
                         ccccr(t + u, X, ngn, sh=S1, **kw) + ccccr(t + "31 0 0", X, ngn, ichix=k, lord=1), text=[(24, vf.text())])
    both("bug_noth", three, isos=I3 + [N1, N2], units="31 0 0")
    both("bug_nsblk3", syn([CAP], [IN]), nsblk=3)
    both("bug_nsblk3o", syn([CAP], [IN]), nsblk=3, ifopt=2)
    both("bug_opt0", syn([CAP], [IN]), ifopt=0, lord=0)
    # ifopt=0: a number of blocks of 0 or less, and pointers before the
    # container array
    for lord, uid in ((1, "1"), (1, "0"), (4, "1")):
        both("bug_opt0p%d%s" % (lord, uid), syn([CAP], [IN]), ifopt=0, lord=lord, uid=uid)
    both("bug_opt0big", syn([CAP], [IN]), ifopt=0, lord=8, nsblk=8)
    # no isotope of the input is on the tape
    both("bug_empty", syn([CAP], [IN]), isos=[N1], units="31 32 0")
    both("bug_opt3", syn([CAP], [IN]), ifopt=3, lord=0)
    both("bug_dup", syn([CAP, CAP], [IN, IN]))
    both("bug_dlyorder", join(B, syn([CAP, FIS, nud], [(18, .8, {})], tail=dl)), isos=I3[1::-1], units="31 32 33")

    # --------------------------------------------------------- error exits --
    E = [(24, syn([CAP], [IN]).text())]
    case("err_grp", "", ccccr("24 31 0 0", X, 9), text=E)
    case("err_grpb", "", ccccr("24 0 32 0", X, 9, sh=S1), text=E)
    case("err_grpd", "", ccccr("24 0 0 33", X, 9), text=[(24, dly.text())])
    case("err_tape", "", ccccr("23 31 0 0", X, 8), text=E)
    case("err_mode", "", ccccr("-24 31 0 0", X, 8), text=E)
    for k, u in enumerate(("-31 0 0", "0 -32 0", "0 0 -33")):
        case("err_neg%d" % k, "", ccccr("24 " + u, X, 8, sh=S1), text=[(24, dly.text())])
    case("err_missb", "", ccccr("24 0 32 0", [N1], 8, sh=S1), text=E)
    case("err_nofile5", "", ccccr("24 0 0 33", X, 8), text=E)
    case("err_cards", "", "ccccr\n 24 31/\n 1/\n 'x'/\n 8 0 1 3 1/\n", text=E)
    case("err_word", "", "ccccr\n 24 31/\n one/\n", text=E)
    for name, u in (("iso", "31 0 0"), ("brk", "0 32 0"), ("dly", "0 0 33")):
        for mf, mt in ((1, 451), (3, 2), (5, 455), (6, 2)):
            g = Gendf(9228, 8, 4)
            g.head(300.0, [1.e10])
            if mf == 1:
                g = Gendf(9228, 8000, 4)
                g.head(300.0, [1.e10])
            else:
                g.section(mf, mt, 1, 1, [(ig, 1, 2, lambda k, iz, il: 1.0) for ig in range(1, 9)], words=8200)
                g.fend()
                if mf < 5:
                    dl(g, 300.0)
                    g.fend()
            g.mend()
            case("err_long_%s%d" % (name, mf), "", ccccr("24 " + u, X, 8, sh=S1), text=[(24, g.text())])

    # tapes with one damaged line, from a fixed generator
    seed = 20164

    def rnd(k):
        nonlocal seed
        seed = (seed * 1103515245 + 12345) % 2 ** 31
        return (seed >> 8) % k

    B = [syn([CAP, FIS, nud], [(18, .8, {}), IN], later=([CAP, FIS], []), temps=T2f, nz=2, tail=dl).text().split("\n"),
         join(syn([CAP, (16, .1, dict(first=8)), (252, .1, {})], [(16, .2, dict(first=8)), IN], later=L2, temps=T2f, nz=3),
              syn([CAP, FIS], [sp(18)], mat=1111, nz=3)).text().split("\n")]
    UNSET = ()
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
        un = ("31 32 33", "31 0 0", "0 32 0")[k // 2 % 3] if k % 2 == 0 else ("31 32 0", "0 32 0")[k // 2 % 2]
        case("x_%03d" % k, "", ccccr("24 " + un, X if k % 2 == 0 else [I3[1], X[0]], 8, sh=(2, "300. 600.", 2, ZF),
                                     ifopt=1 + k // 5 % 2, nsblk=(1, 8)[k // 7 % 2]), text=[(24, "\n".join(lines))])
    print("cases: %d" % n)


if __name__ == "__main__":
    main()
