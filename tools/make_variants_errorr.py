#!/usr/bin/env python3
"""Make extra ERRORR cases.

pre.input makes the PENDF tape (MODER, RECONR, BROADR) and, when ERRORR
reads group cross sections, the GENDF tape (GROUPR), by the Fortran;
run.input is ERRORR alone (sometimes two ERRORR runs).

  ign_*    built-in neutron group structures, read-in structures (ign=1)
           and read-in structures with the ENDF grid added (ign=-1)
  iwt_*    each weight function (iwt=1 reads a tab1 card, iwt=4 the
           analytic flux parameters)
  opt_*    print options, absolute covariances, the fast test options
           (mfcov=-33 and 333), the input lists (iread=1 with and
           without derived cross sections, iread=2), binary and ASCII
           tapes, two ERRORR runs in one deck, a GENDF input tape
  m32_*    MF32: MLBW with LCOMP=2 (Pt-190, Ni-63, Ge-71, Ar-37 with an
           unresolved range), Reich-Moore with LCOMP=1 (Mn-55, Pu-240),
           the area-sensitivity method (irespr=0), a user scattering-radius
           uncertainty (dap), and SAMMY (Cl-35 and Mo-95, LRF=7; Mo-95
           also converted to LCOMP=1 by make_lcomp1.py)
  m31_*    MF31 (nubar): Pu-240, Pu-241
  m34_*    MF34 (angular distributions): Fe-56, Mn-55
  m35_*    MF35 (fission spectra): Pu-240, the subsection options
  m40_*    MF40 (production cross sections): Hf-177
  syn_*    tapes made with errorr_tapes.py, for data that no evaluation
           has: each LB form, NC sub-subsections (derived cross sections
           and ratios to a standard, with the redefinition cards), lumped
           reactions, ENDF-4 and ENDF-5 formats, MF32 LCOMP=0, 1 and 2 with
           LRF=1, 2 and 3, all options of the unresolved range (LRF=1 and
           2, MPAR 1 to 5, degrees of freedom), the area method
  err_*    error exits

Usage: make_variants_errorr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import errorr_tapes as et  # noqa: E402
import make_lcomp1  # noqa: E402
from endftext import cont, lst, tape  # noqa: E402

H2 = ("n-001_H_002-ENDF8.0.endf", 128)
FE56 = ("n-026_Fe_056-JEFF3.3.endf", 2631)
PT190 = ("n-078_Pt_190-ENDF8.1.endf", 7825)
NI63 = ("n-028_Ni_063-ENDF8.0.endf", 2840)
GE71 = ("n-032_Ge_071-ENDF8.0.endf", 3228)
AR37 = ("n-018_Ar_37-tendl2023.endf", 1828)
MN55 = ("n-025_Mn_055-ENDF8.0.endf", 2525)
PU240 = ("n-094_Pu_240-ENDF8.0.endf", 9440)
PU241 = ("n-094_Pu_241-ENDF8.0.endf", 9443)
HF177 = ("n-072_Hf_177-TENDL2021.endf", 7234)
CL35 = ("cl35rml", 1725)
MO95 = ("n-042_Mo_095-beta.endf", 4234)

# a 12-group read-in structure
EG12 = "1.e-5 .1 1. 10. 100. 1.e3 1.e4 1.e5 5.e5 1.e6 5.e6 1.e7 2.e7"


def pre(mat, tol=".01", temp="300.", gendf=None):
    """moder + reconr + broadr (tape -23, binary) and, with gendf=(ign,
    iwt, lists), groupr onto tape -24."""
    s = "moder\n 20 -21/\n"
    s += "reconr\n -21 -22/\n 'pendf'/\n %d 0/\n %s/\n 0/\n" % (mat, tol)
    s += "broadr\n -21 -22 -23/\n %d 1 0 0 0./\n %s/\n %s/\n 0/\n" % (mat, tol, temp)
    if gendf:
        ign, iwt, lists = gendf
        s += "groupr\n -21 -23 0 -24/\n %d %d 0 %d 1 1 1 1/\n 'gendf'/\n %s/\n 1.e10/\n" % (
            mat, ign, iwt, temp)
        if ign == 1:
            s += " 12/\n %s/\n" % EG12
        s += lists + " 0/\n 0/\n"
    return s


def er(units, card2, card3, card7, more=""):
    return "errorr\n %s/\n %s/\n %s/\n %s/\n%s" % (units, card2, card3, card7, more)


PRE = "reconr\n 20 21/\n 'pendf'/\n %d 0/\n .02/\n 0/\n"


def synthetic(syn):
    """syn(name, material text, run.input, pre.input, {unit: tape text})"""
    m = et.MAT
    ni, nc0, ncs, sub, sec = et.ni, et.nc0, et.ncs, et.sub, et.sec
    base = (1, 2, 4, 16, 18, 51, 52, 91, 102)
    c3 = " 12/\n %s/\n" % EG12

    def run(c7="0 33", ign=3, more="", nstan=0, iwt=6, irelco=1, c3line="1 0."):
        return er("20 21 0 25 0 %d" % nstan, "%d %d %d 1 %d" % (m, ign, iwt, irelco), c3line, c7,
                  more + (c3 if ign == 1 else ""))

    simple = [sec(2, [sub(2, [ni(1)]), sub(102, [ni(5)])]), sec(102, [sub(102, [ni(5, 1)])])]
    # one LB form for each reaction
    for name, lb, lt in (("lb0", 0, 0), ("lb1", 1, 0), ("lb2", 2, 0), ("lb3", 3, 3), ("lb4", 4, 3), ("lb5", 5, 0),
                         ("lb5s", 5, 1), ("lb6", 6, 0), ("lb8", 8, 0), ("lb7", 7, 1), ("lb9", 9, 0), ("lb1lt", 1, 2)):
        cov = [sec(2, [sub(2, [ni(lb, lt)]), sub(18, [ni(lb, lt, k=2)])]), sec(18, [sub(18, [ni(lb, lt, k=3)])])]
        syn("syn_" + name, et.material_(6, base, cov), run(ign=1))
        if name in ("lb3", "lb4", "lb8"):
            syn("syn_%s_abs" % name, et.material_(6, base, cov), run(irelco=0, iwt=2))
    syn("syn_lbmix", et.material_(6, base, [sec(18, [sub(18, [ni(1), ni(0, k=1), ni(8), ni(5, 1), ni(6), ni(3, 3)]),
                                                     sub(102, [ni(6), ni(2)])]),
                                            sec(102, [sub(102, [ni(1, e=(1.e3, 1.e5, 1.e6)), ni(4, 3)])])]), run())
    # derived cross sections
    lo, hi = 1.e-5, 2.e7
    der = [sec(1, [sub(1, ncs=[nc0(lo, hi, [(1., 2.), (1., 4.), (1., 16.), (1., 18.), (1., 102.)])])]),
           sec(2, [sub(2, [ni(1)]), sub(18, [ni(1, k=1)])]),
           sec(4, [sub(4, [ni(5, 1, k=4)], [nc0(5.1e4, 1.e6, [(1., 51.), (1., 52.)])])]),
           sec(16, [sub(16, [ni(1, e=(5.03e6, 2.e7))])]), sec(18, [sub(18, [ni(5, 1)]), sub(102, [ni(5)])]),
           sec(51, [sub(51, [ni(1)])]), sec(52, [sub(52, [ni(5, 1)])]),
           sec(102, [sub(102, ncs=[nc0(lo, 1.e3, [(-1., 2.), (.5, 18.)]), nc0(1.e3, hi, [(2., 18.)])])])]
    syn("syn_nc0", et.material_(6, base, der), run())
    syn("syn_nc0_v5", et.material_(5, base, der), run(ign=1))
    syn("syn_nc0_nomt", et.material_(6, base, [sec(1, [sub(1, ncs=[nc0(lo, hi, [(1., 2.), (1., 77.)])])]), simple[0],
                                               simple[1]]), run())
    syn("syn_nc0_iread1", et.material_(6, base, der), run("1 33", more=" 3 0/\n 2 18 102/\n"))
    syn("syn_lty4", et.material_(6, base, [sec(2, [sub(2, ncs=[ncs(4, lo, hi, 1395, 18)])])]), run())
    # ratios to a standard on unit 22
    std = {mat: et.material_(6, (1, 18), c, mat=mat) for mat, c in (
        (1395, [sec(18, [sub(18, [ni(1, k=2), ni(5, 1), ni(4, 3)]),
                         sub(18, [ni(5, 1)], [ncs(3, 1.e3, 1.e6, 1396, 18)], mat1=1396)])]),
        (1396, [sec(18, [sub(18, [ni(5, 0, k=1), ni(8)], [ncs(1, 1.e3, 1.e6, 1395, 18)])])]),
        (1394, [sec(18, [sub(18, [ni(6)])])]), (1397, [sec(18, [sub(18)])]), (1398, [sec(18, [])]), (1399, [sec(18, [sub(18, [ni(0)])])]))}
    st = {22: tape(std[k] for k in sorted(std))}

    def ratio(mats, extra=()):
        return et.material_(6, base, [
            sec(18, [sub(18, [ni(1)], [ncs(1, 1.e3, 1.e6, mats, 18)]), sub(102, ncs=[ncs(3, 1.e3, 1.e6, mats, 18)])]
                + list(extra)),
            sec(102, [sub(102, [ni(5, 1)], [ncs(1, 1., 5.e6, mats, 18), ncs(2, 1.e3, 1.e7, mats, 18)])])])
    for k in (1394, 1395, 1396, 1397, 1398, 1399):
        syn("syn_std_%d" % k, ratio(k), run(nstan=22, more=" 0/\n"), extra=st)
    syn("syn_std_redef", ratio(1395), run(nstan=22, more=" 1395 18 1396 18/\n 1 1 1 1/\n 0/\n"), extra=st)
    syn("syn_std_none", ratio(1395), run())
    syn("syn_std_same", ratio(1395), run(nstan=20, more=" 0/\n"))
    syn("syn_std_many", ratio(1395), run(nstan=22, more=" 1395 18 1396 18/\n" * 11 + " 0/\n"), extra=st)
    # cross-material matrices: a GENDF tape with three materials
    gen = "groupr\n 20 21 0 24/\n %d 3 0 6 1 1 1 1/\n 'gendf'/\n 0./\n 1.e10/\n 3/\n 0/\n 0/\n" % m
    three = ratio(1395, [sub(18, [ni(1)], [ncs(2, 1.e3, 1.e6, 1395, 18)], mat1=1395)]) + std[1395] + std[1396]
    grp = "reconr\n 20 21/\n 'pendf'/\n" + "".join(
        " %d 0/\n .02/\n" % k for k in (m, 1395, 1396)) + " 0/\n"
    grp += gen[:-3] + " 1395/\n 3/\n 0/\n 1396/\n 3/\n 0/\n 0/\n"
    for name, cards in (("a", " 1395 18/\n 1396 18/\n 0/\n 0/\n"),
                        ("b", " 1395 18/\n 1396 18/\n 0/\n -1395 -18 1396 18/\n 0/\n"),
                        ("c", " 1396 18/\n 0/\n -1395 -18 1396 18/\n 0/\n")):
        syn("syn_xmat_" + name, three, er("20 0 24 25 0 22", "%d 3 6 1 1" % m, "1 0.", "2 33", cards), grp, st)
    # lumped reactions
    lump = [sec(2, [sub(2, [ni(1)]), sub(851, [ni(1, k=2)])]), sec(51, [], 851), sec(52, [], 851), sec(91, [], 852),
            sec(851, [sub(851, [ni(5, 1)]), sub(852, [ni(5)])]), sec(852, [sub(852, [ni(1, k=1)])])]
    syn("syn_lump", et.material_(6, base, lump), run())
    syn("syn_lump_v5", et.material_(5, base, lump), run(ign=1))
    syn("syn_lump_iread1", et.material_(6, base, lump), run("1 33", more=" 3 0/\n 2 851 852/\n"))
    syn("syn_lump_gendf", et.material_(6, base, lump), er("20 0 24 25", "%d 3 6 1 1" % m, "1 0.", "0 33"), PRE % m + gen)
    syn("syn_lump_one", et.material_(6, base, lump[1:3] + [sec(851, [sub(851, [ni(5, 1)])])]), run())
    syn("syn_mt850", et.material_(6, base, simple + [sec(850, [sub(850, [ni(1)])])]), run())
    syn("syn_mt1zero", et.material_(6, base, [sec(2, [sub(0, [ni(1)])])]), run())
    # ENDF-4: card 4 to 6 give the derived cross sections
    v4 = et.material_(4, base, [(33, 2, [cont4(2, 2), sub(2, [ni(1)]), sub(102, [ni(1, k=1)])]),
                                (33, 102, [cont4(1, 1), sub(102, [ni(5, 1)])])])
    four = "errorr\n 20 21 0 25%s/\n %d 3 6 1 %d/\n 1 0./\n%s"
    d1, d2 = " 1/\n 1.e-5/\n 1. 1./\n 0. 1./\n", " 2/\n 1.e-5 1.e4/\n 1. 1./\n 0. 1./\n 1. 0./\n -1. 1./\n"
    syn("syn_v4", v4, four % ("", m, 1, " 0/\n"))
    syn("syn_v4_derived", v4, four % ("", m, 0, d1))
    syn("syn_v4_two", v4, four % ("", m, 1, d2))
    syn("syn_v4_many", v4, four % ("", m, 1, " 200/\n"))
    v4s = et.material_(4, base, [(33, 18, [cont4(1, 1), sub(18, [ni(1)], [lst(1.e-5, 2.e7, 0, 0, [1., 2., 3., 4.], 2)])])])
    syn("syn_v4_nc", v4s, four % ("", m, 1, " 0/\n"))
    # MF32 LCOMP=0
    for name, ver, lrf, kw in (("slbw", 6, 1, {}), ("mlbw", 6, 2, dict(ls=(0, 1, 2))),
                               ("mlbw_naps", 6, 2, dict(ls=(0, 1), naps=1)), ("slbw_neg", 6, 1, dict(neg=True)),
                               ("mlbw_nofis", 6, 2, dict(fis=0.)), ("slbw_v5", 5, 1, dict(aj=True, ls=(0, 1, 2))),
                               ("mlbw_v5", 5, 2, dict(aj=True, neg=True, ls=(0, 2), naps=1)),
                               ("isr", 6, 2, dict(isr=1)), ("high", 6, 2, dict(n=30, eh=2.e4)),
                               ("badaj", 6, 2, dict(aj=True)), ("badneg", 6, 2, dict(bad=(3, -1.))),
                               ("badcorr", 6, 1, dict(bad=(2, 1.))), ("badoff", 6, 1, dict(bad=(4, 1.)))):
        f2kw = {k: v for k, v in kw.items() if k not in ("isr", "aj", "bad")}
        t = et.material_(ver, base, simple, [et.rr(lrf, **f2kw)], [et.c0(lrf, **kw)])
        syn("syn_c0_%s" % name, t, run(ign=1 if ver == 5 else 3))
    # the area method (irespr=0). NJOY reads the number of ranges from the
    # second word for ENDF-6 (n2), steps badly after the first resonance, and
    # clears only a part of the matrices, so: one resonance for each l, one group
    for name, ver, lrf, kw in (("slbw", 5, 1, {}), ("mlbw", 5, 2, dict(ls=(0, 1), naps=1, aj=True)),
                               ("neg", 5, 1, dict(neg=True)), ("nofis", 5, 2, dict(fis=0.)),
                               ("v6", 6, 1, dict(ls=(0, 1, 2))), ("badaj", 6, 2, dict(aj=True)),
                               ("badneg", 5, 2, dict(bad=(3, -1.))), ("badcorr", 5, 1, dict(bad=(2, 1.))),
                               ("corr15", 5, 1, dict(bad=(2, 6.0e-7))), ("badoff", 5, 1, dict(bad=(4, 1.)))):
        kw = dict(kw, n=1)
        f2kw = {k: v for k, v in kw.items() if k not in ("aj", "bad")}
        t = et.material_(ver, base, simple, [et.rr(lrf, **f2kw)], [et.c0(lrf, **kw)], n2=1)
        for g, bounds in (("", "1.e-5 2.e7"), ("_low", "1.e-5 2.")):
            if name in ("slbw", "mlbw", "v6") or not g:
                syn("syn_area_%s%s" % (name, g), t, "errorr\n 20 21 0 25/\n %d 1 %s/\n 1 0./\n 0 33 0/\n 1/\n %s/\n%s" % (
                    m, "4 1 0" if name == "mlbw" else "6 1 1", bounds,
                    " .1 .025 8.2e5 1.4e6/\n" if name == "mlbw" else ""))
    t = et.material_(5, base, simple, [et.rr(2, ls=(0, 1)), et.ur(2)], [et.c0(2, ls=(0, 1)), et.cu(2)])
    syn("syn_x_area_unres", t, run("0 33 0"))
    syn("syn_c0_dap", t, run("0 33 1 1 -1 0. .1"))
    for name, f32 in (("nro", et.c0(2, nro=1)), ("lcomp1", et.c0(2, lcomp=1)), ("lrf3", et.c1(3)),
                      ("lrf4", et.c0(4))):
        t = et.material_(5, base, simple, [et.rr(3 if name == "lrf3" else 2)], [f32])
        syn("syn_x_area_" + name, t, run("0 33 0"))
        if name in ("nro", "lrf4"):
            syn("syn_x32_" + name, t, run())
    # MF32 LCOMP=1 and 2
    for name, lrf, ls, kw in (("mlbw1", 2, (0,), dict(mpar=1)), ("mlbw", 2, (0, 1), dict(mpar=2)),
                              ("mlbw4", 2, (0,), dict(mpar=4, naps=1)), ("mlbw_isr", 2, (0, 1), dict(isr=1)),
                              ("rm", 3, (0,), dict(mpar=3)), ("rm5", 3, (0, 1), dict(mpar=5, neg=True)),
                              ("rm_nsrs2", 3, (0,), dict(nsrs=2, n=2)), ("rm_nlrs", 3, (0,), dict(nlrs=1, n=2)),
                              ("rm_nlrs0", 3, (0,), dict(nsrs=0, nlrs=1)), ("mlbw5", 2, (0,), dict(mpar=5)),
                              ("rm_isr", 3, (0, 1), dict(isr=1, n=2)), ("rm_mls2", 3, (0, 1), dict(isr=1, mls=2, n=1)),
                              ("rm_mls3", 3, (0, 1), dict(isr=1, mls=3, n=1)),
                              ("rm_mls5", 3, (0, 1), dict(isr=1, mls=5, n=1)),
                              ("off", 3, (0,), dict(off=.5)), ("lrf", 2, (0,), dict(lrf2=1)), ("isr2", 2, (0,), dict(isr=2))):
        f2kw = {k: v for k, v in kw.items() if k in ("n", "naps", "neg")}
        f2kw.setdefault("n", 2)
        kw = dict(kw, n=f2kw["n"])
        t = et.material_(6, base, simple, [et.rr(lrf, ls, **f2kw)], [et.c1(lrf, ls, **kw)])
        syn("syn_c1_" + name, t, run("0 333", ign=1))
    for name, lrf, ls, kw in (("mlbw", 2, (0,), dict(mpar=3)), ("mlbw4", 2, (0, 1), dict(mpar=4, ndigit=3)),
                              ("rm4", 3, (0, 1), dict(mpar=4, ndigit=4)), ("rm5", 3, (0,), dict(mpar=5, ndigit=5)),
                              ("rm6", 3, (0,), dict(mpar=3, ndigit=6)), ("nodig", 3, (0,), dict(nd=0)),
                              ("baddig", 3, (0,), dict(nd=7)), ("nocorr", 3, (0,), dict(intg=False)),
                              ("isr", 3, (0,), dict(isr=1)), ("mlbw_isr", 2, (0,), dict(isr=1, mpar=5))):
        t = et.material_(6, base, simple, [et.rr(lrf, ls, n=2)], [et.c2(lrf, ls, n=2, **kw)])
        syn("syn_c2_" + name, t, run("0 333", ign=1))
    # the unresolved range
    for mpar in (1, 2, 3, 4, 5):
        for lfw in (0, 1):
            gx = 1 if mpar != 4 else 0
            t = et.material_(6, base, simple, [et.ur(2, (0, 1, 2), gx=gx, gf=lfw)],
                             [et.cu(2, (0, 1, 2), mpar, gx=gx, gf=lfw)], lfw)
            syn("syn_u%d_lfw%d" % (mpar, lfw), t, run("0 33 1", ign=1))
    for i, (gx, gf, dof) in enumerate(((0, 0, (1, 1, 1)), (0, 1, (2, 2, 1)), (1, 0, (1, 1, 2)), (1, 1, (2, 3, 3)),
                                       (1, 1, (1, 4, 4)))):
        t = et.material_(6, base, simple, [et.ur(2, gx=gx, gf=gf, dof=dof, naps=i % 2)],
                         [et.cu(2, gx=gx, gf=gf, naps=i % 2)])
        syn("syn_u_dof%d" % i, t, run("0 33 1", ign=1))
    syn("syn_u_ls", et.material_(6, base, simple, [et.ur(2, (0, 1))], [et.cu(2, (0,))]), run())
    syn("syn_u_lsbad", et.material_(6, base, simple, [et.ur(2, (0,))], [et.cu(2, (0, 1))]), run())
    # Files 34, 35 and 40, and large GENDF tapes
    more_synthetic(syn, base, simple, run, PRE % m, gen)
    # input errors
    good = et.material_(6, base, simple)
    for name, c7 in (("iread", "3 33"), ("legord", "0 34 1 -1"), ("ifissp", "0 34 1 1 -2")):
        syn("syn_x_" + name, good, run(c7))
    syn("syn_x_iread1", good, run("1 33", more=" 1000 0/\n"))
    syn("syn_x_iread1mt", good, run("1 33", more=" 2 0/\n 2 77/\n"))


def gendf(lists, ign=3, sig="1.e10", temps="0.", lord=1, own="", nend=20, pend=21, iwt=6):
    """GROUPR input; own: a read-in group structure; tape 24."""
    return "groupr\n %d %d 0 24/\n %d %d 0 %d %d %d %d 1/\n 'gendf'/\n %s/\n %s/\n%s%s 0/\n" % (
        nend, pend, et.MAT, ign, iwt, lord, len(temps.split()), len(sig.split()), temps, sig, own, lists) \
        + (lists + " 0/\n") * (len(temps.split()) - 1) + " 0/\n"


def more_synthetic(syn, base, simple, run, pre0, gen):
    m, ni = et.MAT, et.ni
    fine = " 400/\n" + "".join(" %.5e%s" % (10. ** (-5 + i * 12.301 / 400), "/\n" if i == 400 else "\n" if i % 6 == 5 else "")
                               for i in range(401))
    two = " 2/\n 1.4e-4 1.e6 1.6e7/\n"

    def g(c7, ign="3 6", more="", t="0.", nend=20):
        return er("%d 0 24 25" % nend, "%d %s 1 1" % (m, ign), "1 " + t, c7, more)

    # angular distributions
    one = [(1, 1, 0, [ni(5, 1)])]
    for name, f4, f34, kw in (
            ("ltt1", {}, (one,), {}), ("lab", dict(lct=1), ([(1, 1, 1, [ni(1), ni(0), ni(2)])],), {}),
            ("ltt3", dict(ltt=3), (one,), {}), ("ltt3hi", dict(ltt=3, et=2.e7), ([(1, 1, 0, [ni(6), ni(8)])],), {}),
            ("ltt2", dict(ltt=2), (one,), {}), ("iso", dict(ltt=0), (one,), {}),
            ("lb3", {}, ([(1, 1, 0, [ni(3, 3)])],), {}), ("lb4", {}, ([(1, 1, 0, [ni(4, 3)])],), {}),
            ("lb7", {}, ([(1, 1, 0, [ni(7)])],), {}), ("inter", dict(inter=[(4, 2), (12, 3)]), (one,), {}),
            ("nl2", {}, ([(1, 1, 0, [ni(5, 1)]), (1, 2, 0, [ni(1)]), (2, 2, 0, [ni(5, 1, k=2)])],), dict(nl=2, nl1=2)),
            ("nmt1", {}, (one,), dict(nmt1=2)), ("cross", {}, (one,), dict(mt1=51))):
        t = et.material_(6, base, [et.mf34(*f34, **kw)], extra=[et.mf4(**f4)])
        for lab, c7 in (("", "0 34"),) + ((("_12", "0 34 1 1 2"), ("_22", "0 34 1 2 2"), ("_33", "0 34 1 3 3")) if name == "nl2" else ()):
            syn("syn_34_%s%s" % (name, lab), t, run(c7))
        if name in ("ltt1", "ltt2", "ltt3"):
            p = pre0 + gendf(" 3/\n 3 251/\n", 1, own=fine) if name == "ltt2" else pre0 + gendf(" 3/\n 3 251/\n")
            syn("syn_34_%s_gendf" % name, t, g("0 34"), p)
            syn("syn_34_%s_wide" % name, t, g("0 34", "1 6", two), p)
    t = et.material_(6, base, [et.mf34(one), et.mf34(one, mt=51, mt1=51)], extra=[et.mf4()])
    syn("syn_34_mt51", t, run("0 34"))
    # fission spectra
    P = pre0 + gendf(" 3/\n 5 18/\n")
    t5 = et.material_(6, base, [et.mf35()], extra=[et.nubar(452), et.nubar(), et.mf4(0, 1, mt=18), et.mf5()])
    for name, c7 in (("1", "0 35 1 1 1"), ("2", "0 35 1 1 2"), ("3", "0 35 1 1 3"), ("ef", "0 35 1 1 -1 5.e5"),
                     ("none", "0 35 1 1 -1 3.e7")):
        syn("syn_35_mf5_" + name, t5, g(c7), P)
        syn("syn_35_mf6_" + name, t5, g(c7), pre0 + gendf(" 3/\n 6 18/\n"))
    syn("syn_35_nospec", t5, g("0 35 1 1 1"), pre0 + gen)
    syn("syn_35_fine", t5, g("0 35 1 1 1"), pre0 + gendf(" 3/\n 5 18/\n", 1, own=fine))
    syn("syn_35_fine6", t5, g("0 35 1 1 1"), pre0 + gendf(" 3/\n 6 18/\n", 1, own=fine))
    syn("syn_35_wide", t5, g("0 35 1 1 1", "1 6", two), P)
    for name, kw, c7 in (("onerange", dict(rngs=((1.e-5, 1.e6),)), "0 35 1 1 -1 5.e6"), ("ls0", dict(ls=0), "0 35 1 1 1"),
                         ("onein", dict(rngs=((1.e-5, 1.e6),)), "0 35 1 1 -1 5.e4"), ("lb5", dict(lb=5), "0 35 1 1 1"),
                         ("sums", dict(zero=False), "0 35 1 1 1")):
        syn("syn_35_" + name, et.material_(6, base, [et.mf35(**kw)], extra=[et.mf5()]), g(c7), P)
    # the zero-sum test reads the spectrum of the ENDF tape: other laws, File 6
    for name, spec in (("lf7", [et.mf5(7)]), ("nk2", [et.mf5(nk=2)]), ("dup", [et.mf5(dup=60)]), ("dup6", [et.mf6(dup=60)]),
                       ("f6", [et.mf6()]), ("f6izap", [et.mf6(izap=0.)]), ("f6law", [et.mf6(law=7)]), ("missing", [])):
        t = et.material_(6, base, [et.mf35()], extra=spec)
        syn("syn_35_sum_" + name, t, g("0 35 1 1 1"), pre0.replace("20 21/", "23 21/")
            + gendf(" 3/\n 5 18/\n", nend=23), {23: tape([t5])})
    # production of states
    for name, izap, lfs in (("m", 95240, (0, 1)), ("izap0", 0, (0,)), ("izap0m", 0, (1,)), ("m1", 95240, (1,))):
        t = et.material_(6, base, simple, extra=et.states(16, izap, lfs))
        syn("syn_40_" + name, t, g("0 40"), pre0 + gendf(" 3/\n 10/\n"))
    # GENDF tapes with many groups, sigma zeroes, temperatures and materials
    t = et.material_(6, base, simple, extra=[et.mf4()])
    hot = pre0.replace("20 21/", "20 22/") + "broadr\n 20 22 21/\n %d 2/\n .02/\n 300. 20000./\n 0/\n" % m
    syn("syn_g_fine", t, g("0 33"), pre0 + gendf(" 3/\n", 1, own=fine))
    syn("syn_g_fine_wide", t, g("0 33", "1 6", two), pre0 + gendf(" 3/\n", 1, own=fine))
    syn("syn_g_sigz", t, g("0 33"), pre0 + gendf(" 3/\n 6 2/\n", 1, "1.e10 1.e3 10. 1.", own=fine, lord=3))
    syn("syn_g_temp", t, g("0 33", t="20000."), hot + gendf(" 3/\n", temps="300. 20000."))
    syn("syn_g_temp1", t, g("0 33", t="300."), hot + gendf(" 3/\n", temps="300. 20000."))
    syn("syn_g_notemp", t, g("0 33", t="600."), hot + gendf(" 3/\n", temps="300. 20000."))
    syn("syn_g_nomat", t, er("20 0 24 25", "999 3 6 1 1", "1 0.", "0 33"), pre0 + gen)
    syn("syn_g_notgendf", t, er("20 0 21 25", "%d 3 6 1 1" % m, "1 0.", "0 33"))
    syn("syn_g_narrow", t, g("0 33"), pre0 + gendf(" 3/\n", 1, own=" 2/\n 1. 1.e4 1.e6/\n"))
    syn("syn_p_temp", t, run(c3line="1 300."), hot)
    syn("syn_p_temp2", t, run(c3line="1 20000."), hot)
    syn("syn_p_notemp", t, run(c3line="1 1000."), hot)
    # a fine output structure, long records, two isotopes, high l
    long_ = tuple(1.e-5 * 10. ** (i * 12.301 / 200) for i in range(201))
    syn("syn_r_fine", t, run(ign=1).replace(" 12/\n %s/\n" % EG12, fine))
    syn("syn_r_long", et.material_(6, base, [et.sec(2, [et.sub(2, [ni(1, e=long_)]), et.sub(102, [ni(1, e=long_, k=1)])]),
                                             et.sec(18, [et.sub(18, ncs=[et.nc0(1.e-5, 2.e7, [(1. + .01 * i, 2.) for i in range(60)])])]),
                                             et.sec(102, [et.sub(102, [ni(5, 1, e=long_[::8])])])]), run())
    syn("syn_r_manync", et.material_(6, base, simple[:1] + [et.sec(18, [et.sub(18, ncs=[et.nc0(1.e-5, 2.e7, [(1., 2.)] * 180)])])]),
        run())
    std = {22: tape([et.material_(6, (1, 18), [et.sec(18, [et.sub(18, [ni(1, e=long_)], [et.nc0(1.e-5, 2.e7, [(1., 2.)] * 180)])])],
                                  mat=1395)])}
    syn("syn_r_longstd", et.material_(6, base, [et.sec(18, [et.sub(18, ncs=[et.ncs(1, 1., 1.e6, 1395, 18)])])]),
        run(nstan=22, more=" 0/\n"), extra=std)
    v4 = et.material_(4, base, [(33, 2, [cont4(1, 1), et.sub(2, [ni(1, e=long_)])])])
    syn("syn_r_long4", v4, "errorr\n 20 21 0 25/\n %d 3 6 1 1/\n 1 0./\n 0/\n" % m)
    ls = (0, 1, 2, 3, 4)
    for name, lrf, c in (("c0", 2, et.c0(2, ls, n=1)), ("c1", 2, et.c1(2, ls, n=1)), ("c2", 3, et.c2(3, ls, n=1)),
                         ("many", 2, et.c1(2, (0,), n=18, mpar=1))):
        n = 18 if name == "many" else 1
        syn("syn_l4_" + name, et.material_(6, base, simple, [et.rr(lrf, (0,) if n > 1 else ls, n=n)], [c]), run("0 333", ign=1))
    # unresolved LRF=1, and a tabulated scattering radius in File 2
    for lfw in (0, 1):
        t = et.material_(6, base, simple, [et.rr(2, n=1), et.ur(1 if lfw else 10, (0, 1))], [et.c0(2, n=1), et.cu(1, (0, 1))], lfw)
        syn("syn_u_lrf1_lfw%d" % lfw, t, run("0 33 1", ign=1))
    # other fluxes and grids
    for iwt, more in ((4, " .1 .025 8.2e5 1.4e6/\n"), (1, " 0. 0. 0 0 2 6 3 2 6 5\n 1.e-5 1. 1.e3 1. 1.e4 .1 1.e5 .01 1.e6 1.e-3 2.e7 1.e-4/\n")):
        syn("syn_w%d" % iwt, et.material_(6, base, simple), run(iwt=iwt, more=more))


def cont4(nk, nl):
    """The ENDF-4 head record of a File 33 section (NL is the fourth word)."""
    return cont(et.ZA, et.AWR, 0, nl, 0, nk)


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    n = 0

    def case(name, f, pre_in, run_in, extra_tapes=(), make_tape20=None):
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists (nothing is deleted)" % d)
        os.makedirs(os.path.join(d, "tapes"))
        for u, ff in ((20, f),) + tuple(extra_tapes):
            t = os.path.join(d, "tapes", "tape%d" % u)
            if u == 20 and make_tape20:
                make_tape20(os.path.join(res, ff), t)
            else:
                os.symlink(os.path.join(res, ff), t)
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write(pre_in + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    def syn(name, text, run_in, pre_in=PRE % et.MAT, extra=None):
        nonlocal n
        d = os.path.join(corpus, name)
        os.makedirs(os.path.join(d, "tapes"))
        for u, t in (extra or {}).items():
            with open(os.path.join(d, "tapes", "tape%d" % u), "w") as fo:
                fo.write(t)
        with open(os.path.join(d, "tapes", "tape20"), "w") as fo:
            fo.write(tape([text]))
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write(pre_in + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    synthetic(syn)

    # group cross sections in errorr (ngout=0), H-2
    f, m = H2
    P = pre(m)
    for ign in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 16, 17, 18, 19, 21, 22,
                23, 24, 25, 26, 27, 28, 33):
        case("ign_%d" % ign, f, P, er("-21 -23 0 25", "%d %d 2 1 1" % (m, ign), "0 300.", "0 33"))
    case("ign_1", f, P, er("-21 -23 0 25", "%d 1 2 1 1" % m, "0 300.", "0 33", " 12/\n %s/\n" % EG12))
    case("ign_m1", f, P, er("-21 -23 0 25", "%d -1 2 1 1" % m, "0 300.", "0 33",
                            " 3/\n 1.e3 1.e5 1.e6 1.e7/\n"))
    for iwt in (2, 3, 5, 6, 7, 8, 9, 10, 11, 12):
        case("iwt_%d" % iwt, f, P, er("-21 -23 0 25", "%d 3 %d 1 1" % (m, iwt), "0 300.", "0 33"))
    case("iwt_1", f, P, er("-21 -23 0 25", "%d 3 1 1 1" % m, "0 300.", "0 33",
                           " 0. 0. 0 0 1 4 4 2\n 1.e-5 1. 1.e3 1.e-3 1.e6 1.e-6 2.e7 1.e-7/\n"))
    case("iwt_4", f, P, er("-21 -23 0 25", "%d 3 4 1 1" % m, "0 300.", "0 33",
                           " .1 .025 8.2e5 1.4e6/\n"))
    case("opt_iprint0", f, P, er("-21 -23 0 25", "%d 3 6 0 1" % m, "0 300.", "0 33"))
    case("opt_mprint1", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "1 300.", "0 33"))
    case("opt_abs", f, P, er("-21 -23 0 25", "%d 3 6 1 0" % m, "0 300.", "0 33"))
    case("opt_mfm33", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "0 -33"))
    case("opt_mf333", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "0 333"))
    case("opt_ascii", f, P, er("-21 -23 0 -25", "%d 3 6 1 1" % m, "0 300.", "0 33"))
    case("opt_noout", f, P, er("-21 -23 0 0", "%d 3 6 1 1" % m, "0 300.", "0 33"))
    # defaults: ign=1 reads a group structure, iwt=6
    case("opt_defaults", f, P, er("-21 -23", "%d" % m, "", "0", " 2/\n 1.e-5 1.e5 2.e7/\n"))
    case("opt_iread1", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "1 33",
                                " 3 0/\n 1 2 102/\n"))
    case("opt_iread1_ek", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "1 33",
                                   " 3 1/\n 1 2 102/\n 1.e-5 2.e7/\n 0. 1. 1./\n 0. 1. 0./\n 0. 0. 1./\n"))
    # no MF34 data: the rest of the input is read and skipped
    case("opt_nodata_ign1", f, P, er("-21 -23 0 25", "%d 1 1 1 1" % m, "0 300.", "0 34", " 12/\n %s/\n" % EG12
                                     + " 0. 0. 0 0 1 2 2 2\n 1.e-5 1. 2.e7 1./\n"))
    case("opt_nodata_iwt4", f, P, er("-21 -23 0 25", "%d -1 4 1 1" % m, "0 300.", "0 34",
                                     " 3/\n 1.e3 1.e5 1.e6 1.e7/\n .1 .025 8.2e5 1.4e6/\n"))
    case("opt_two", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "0 33")
         + er("-21 -23 0 26", "%d 5 2 0 0" % m, "0 300.", "0 33"))
    # a GENDF input tape (colaps), and the same with ASCII tapes
    PG = pre(m, gendf=(3, 6, " 3/\n"))
    case("opt_gendf", f, PG, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 33"))
    case("opt_gendf_ign1", f, pre(m, gendf=(1, 2, " 3/\n")),
         er("-21 0 -24 -25", "%d 1 2 1 1" % m, "1 300.", "0 33", " 12/\n %s/\n" % EG12))

    # MF32
    for name, (f, m), dap in (("pt190", PT190, ""), ("ni63", NI63, ""), ("ge71", GE71, ""),
                              ("ar37", AR37, ""), ("mn55", MN55, ""), ("pu240", PU240, "")):
        P = pre(m, gendf=(3, 6, " 3/\n"))
        case("m32_%s" % name, f, P, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 33 1"))
    for name, (f, m) in (("pt190", PT190), ("mn55", MN55)):
        P = pre(m, gendf=(3, 6, " 3/\n"))
        case("m32_%s_area" % name, f, P, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 33 0"))
        case("m32_%s_dap" % name, f, P,
             er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 33 1 1 -1 0. .1"))
        case("m32_%s_ngout0" % name, f, P, er("-21 -23 0 -25", "%d 3 6 1 1" % m, "1 300.", "0 33"))
    for name, (f, m) in (("cl35", CL35), ("mo95", MO95)):
        P = pre(m, temp="293.6", gendf=(3, 2, " 3/\n"))
        case("m32_%s_ign3" % name, f, P, er("-21 0 -24 -25", "%d 3 2 1 1" % m, "1 293.6", "0 33 1 1 -1"))
    # no evaluation has MF32 LRF=7 LCOMP=1: make_lcomp1.py converts Mo-95
    f, m = MO95
    P = pre(m, temp="293.6", gendf=(3, 2, " 3/\n"))
    case("m32_mo95_lcomp1", f, P, er("-21 0 -24 -25", "%d 3 2 1 1" % m, "1 293.6", "0 33 1 1 -1"),
         make_tape20=make_lcomp1.main)

    # MF31, MF34, MF35, MF40
    for name, (f, m) in (("pu240", PU240), ("pu241", PU241)):
        P = pre(m, gendf=(3, 6, " 3/\n 3 452/\n 3 455/\n 3 456/\n"))
        case("m31_%s" % name, f, P, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 31"))
    for name, (f, m) in (("fe56", FE56), ("mn55", MN55)):
        P = pre(m, gendf=(3, 6, " 3/\n 3 251/\n"))
        case("m34_%s" % name, f, P, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 34 1 1 1"))
    f, m = PU240
    P = pre(m, gendf=(3, 6, " 3/\n 6 18/\n"))
    for name, c7 in (("default", "0 35"), ("ifissp1", "0 35 1 1 1"),
                     ("efmean", "0 35 1 1 -1 5.e5"), ("efmean_hi", "0 35 1 1 -1 1.5e7")):
        case("m35_pu240_%s" % name, f, P, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", c7))
    f, m = HF177
    P = pre(m, gendf=(3, 6, " 3/\n 10/\n"))
    case("m40_hf177", f, P, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 300.", "0 40"))

    # error exits
    f, m = H2
    P = pre(m)
    PG = pre(m, gendf=(3, 6, " 3/\n"))
    case("err_mat", f, P, er("-21 -23 0 25", "9999 3 6 1 1", "0 300.", "0 33"))
    case("err_ign", f, P, er("-21 -23 0 25", "%d 99 6 1 1" % m, "0 300.", "0 33"))
    case("err_iwt", f, P, er("-21 -23 0 25", "%d 3 99 1 1" % m, "0 300.", "0 33"))
    case("err_mfcov", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "0 36"))
    case("err_mf31_ngout0", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "0 31"))
    case("err_mf35_ngout0", f, P, er("-21 -23 0 25", "%d 3 6 1 1" % m, "0 300.", "0 35"))
    case("err_units", f, PG, er("-21 0 -24 25 -26", "%d 3 6 1 1" % m, "1 300.", "0 33"))
    case("err_temp", f, PG, er("-21 0 -24 -25", "%d 3 6 1 1" % m, "1 600.", "0 33"))

    print("%d cases" % n)


if __name__ == "__main__":
    main()
