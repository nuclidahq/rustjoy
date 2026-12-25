#!/usr/bin/env python3
"""Make extra GROUPR cases.

pre.input makes the PENDF tape (MODER, RECONR, BROADR and sometimes
UNRESR, THERMR or a first GROUPR run, by the Fortran); run.input is
GROUPR alone.

  ign_*    each built-in neutron group structure (C-nat, ENDF/B-V)
  igg_*    each gamma group structure (C-nat photon production)
  iwt_*    each weight function, the flux calculator (iwt<0) and a
           flux read back from ninwt (iwt=0)
  opt_*    Legendre orders, print option, two temperatures, sigma
           zeroes with unresolved data, auto lists, special mt numbers
  out_*    gout tapes: replace a material, add mts, a material below the
           first one on the tape, two materials, all materials
  u5_*     U-235: fission spectra, nubar, delayed neutrons, photons
  t76      the GROUPR call of test 76 (its deck quotes module names, so
           build_corpus.py does not find it)
  mf6_*    File 4, 5 and 6 matrices (laws 1, 2, 3, 6, 7, discrete
           capture gamma), particle and nuclide production
  th_*     thermal MF6 data from THERMR (H in ZrH, Al)
  cp_*     incident protons, deuterons and alphas
  g_*      incident photons (photonuclear data)
  f6_*     File 6 forms that no evaluation of the test suite has: each LANG
           and LEP, discrete lines, laws 0 to 7, several subsections for a
           particle, capture with a primary photon, charged-particle elastic
           scattering with each LTP (tapes from groupr_tapes.py)
  f5_*     File 5 LF=1 with more interpolation laws, delayed neutrons
  unr_*    unresolved data at other temperatures and sigma zeroes
  f4_*     File 4: tables, both forms, laboratory system, recoils
  ph*_*    photons: angular distributions in File 14, continua, primaries
  mn_*     Madland-Nix fission spectra (MF5 LF=12): no evaluation of the test
           suite has them, so the section replaces the one of Pu-238
           (ENDF/B-IV), U-235 (ENDF/B-V) or Pu-241 (ENDF/B-VI)
  err_*    error exits

Usage: make_variants_groupr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

import groupr_tapes as gt
from endftext import cont, tab1


def pre(mats, files, temps="296.", tol=".005", unresr=None, extra=""):
    """moder + reconr + broadr for mats (list of mat numbers) on tape20."""
    s = "moder\n 20 -21/\n"
    s += "reconr\n -21 -22/\n 'pendf'/\n"
    for m in mats:
        s += " %d 0/\n %s/\n" % (m, tol)
    s += " 0/\n"
    nt = len(temps.split())
    s += "broadr\n -21 -22 -23/\n %d %d 0 0 0./\n %s/\n %s/\n" % (mats[0], nt, tol, temps)
    for m in mats[1:]:
        s += " %d/\n" % m
    s += " 0/\nmoder\n -23 -22/\n"
    if unresr:
        s += "unresr\n -21 -22 -23/\n %s/\n" % unresr
        s += "moder\n -23 -22/\n"
    return s + extra


def gr(units, mat, card2, title, temps, sigz, cards, more=""):
    """A groupr deck. card2 is 'ign igg iwt lord ntemp nsigz iprint ismooth'
    (matb is put first); cards are the group/weight cards and reactions."""
    s = "groupr\n %s/\n %d %s/\n '%s'/\n %s/\n %s/\n" % (units, mat, card2, title, temps, sigz)
    s += cards
    s += more
    return s


ONE = [(1.e-5, 1.), (2.e7, 1.)]


def lf12(efl, efh, tm, p=ONE, inter=2):
    """A Madland-Nix subsection: the kinetic energies of the light and of the
    heavy fragment, and the maximum temperature TM(E)."""
    return tab1(-3.e7, 0., 0, 12, p) + tab1(efl, efh, 0, 0, tm, inter)


def lf7(tm, p=ONE):
    return tab1(-3.e7, 0., 0, 7, p) + tab1(0., 0., 0, 0, tm)


def newmf5(path, mat, mt, subs):
    """The ENDF file with subs as the subsections of MF5 MT."""
    tail = "%4d 5%3d" % (mat, mt)
    out, done = [], False
    for line in open(path):
        if line[66:75] != tail:
            out.append(line)
        elif not done:
            done = True
            sec = [line[:44] + "%11d%11d" % (len(subs), 0)] + [x for s in subs for x in s]
            out += [x.ljust(66) + tail + "%5d\n" % (i + 1) for i, x in enumerate(sec)]
    assert done
    return "".join(out)


def synthetic(case):
    """The f6_*, f4_* and ph_* cases: tapes from groupr_tapes."""
    M = gt.MAT

    def syn(name, text, cards, card2="3 3 3 3 1 1 1", nsub=10, own=""):
        pre_in = ("moder\n 20 -21/\nreconr\n -21 %d/\n 'pendf'/\n %d 0/\n .02/\n 0/\n" % (-22 if nsub != 10 else -23, M)
                  + ("broadr\n -21 -23 -22/\n %d 1/\n .02/\n 296./\n 0/\n" % M if nsub == 10 else ""))
        nend = 20 if name[-1] == "x" else -21  # MODER stops at the tapes of these cases
        case(name, pre_in.replace("moder\n 20 -21/\n", "").replace("-21 ", "20 ") if nend == 20 else pre_in,
             gr("%d -22 0 -24" % nend, M, card2, name, "296." if nsub == 10 else "0.", "1.e10",
                              own + cards + " 0/\n 0/\n"), [(20, ("text", text))])

    def n2n(name, recs, law=1, lct=2, cards=" 3 16/\n 8 16/\n", card2="3 3 3 3 1 1 1", **kw):
        syn("f6_" + name, gt.make((1, 2, 16), [gt.f4(2), gt.one(16, law, recs, lct=lct, **kw)]), cards, card2)

    # law 1: each LANG and LEP, laboratory and centre of mass, discrete lines
    for lct in (1, 2, 3):
        for lang, na in ((1, 0), (1, 3), (2, 1), (2, 2), (11, 6), (12, 6), (13, 8), (14, 6), (15, 6)):
            if lct == 3 and lang not in (1, 12):
                continue
            n2n("lct%d_lang%d_%d" % (lct, lang, na), gt.law1(16, lang, na=na), lct=lct)
        for lep in (1, 3, 4, 5):
            n2n("lct%d_lep%d" % (lct, lep), gt.law1(16, 1, lep, low=1.), lct=lct)
        for lang, na, nd in ((1, 2, 1), (1, 2, 3), (2, 1, 2), (2, 2, 2), (12, 6, 2)):
            n2n("lct%d_disc%d_%d_%d" % (lct, lang, na, nd), gt.law1(16, lang, na=na, nd=nd), lct=lct)
            if nd == 1:  # NJOY2016 reads memory that is not set
                continue
            n2n("lct%d_only%d_%d_%d" % (lct, lang, na, nd), gt.law1(16, lang, na=na, nd=nd, all_disc=True), lct=lct)
    for inter in (1, 3, 12, 13, 15, 22, 23, 25):
        n2n("int%d" % inter, gt.law1(16, 1, inter=inter), lct=1)
        n2n("intcm%d" % inter, gt.law1(16, 2, na=1, inter=inter))
    n2n("grids", gt.law1(16, 1, inter=12, grow=1), lct=1)
    n2n("gridscm", gt.law1(16, 1, inter=12, grow=1))
    n2n("slow", gt.law1(16, 1, emax=1.e-5))
    for na in (1, 2):  # with NA=2 NJOY2016 makes NaN below the first point
        for low in (1., 1.e5):
            for lep in (1, 2):
                n2n("low%d_%.0f_%d" % (na, low, lep), gt.law1(16, 2, lep, na=na, low=low))
    # discrete lines without a continuum: only without the smoothing, which
    # adds continuum points
    for lct in (2, 3):
        for lang, na, nd in ((1, 0, 1), (1, 2, 3), (2, 1, 2), (2, 2, 2), (12, 6, 2), (15, 6, 3)):
            for own, d in (("only", True), ("both", False)):
                n2n("dns%d_%s%d_%d_%d" % (lct, own, lang, na, nd), gt.law1(16, lang, 1, na=na, nd=nd, all_disc=d), lct=lct,
                    card2="3 0 3 3 1 1 1 0")
    n2n("lang3o", gt.law1(16, 3, nd=2, all_disc=True), card2="3 0 3 3 1 1 1 0")
    for lep in (1, 2):
        for na in (5, 12):
            n2n("low1_%d_%d" % (na, lep), gt.law1(16, 1, lep, na=na, low=1.e5), card2="3 0 3 5 1 1 1 0")
    n2n("vert0", gt.law1(16, 12, na=6, low=1.e5, vert=0))
    n2n("vert01", gt.law1(16, 12, 1, na=6, low=1.e5, vert=0), card2="3 0 3 3 1 1 1 0")
    for n in (4, 5, 6):
        n2n("law6_%d" % n, [cont(float(n), 0., 0, 0, 0, n)], law=6)
    n2n("nep2", gt.law1(16, 1, nep=2), lct=1)
    n2n("nep2cm", gt.law1(16, 1, nep=2))
    n2n("long", gt.law1(16, 1, nep=120, ne=12), dup=700)
    n2n("vert", gt.law1(16, 2, na=1, vert=2))
    n2n("vert12", gt.law1(16, 12, na=6, vert=2))
    n2n("vert1", gt.law1(16, 1, vert=2))
    n2n("lang3", gt.law1(16, 3))
    n2n("lang3d", gt.law1(16, 3, nd=2))
    n2n("yld", gt.law1(16, 1), y=((0., 2.), (.5, 2.), (.6, 0.), (1., 0.)))
    n2n("p0", gt.law1(16, 1, nd=2), card2="9 0 3 0 1 1 1 0")
    n2n("nosm", gt.law1(16, 1, 1), card2="3 0 6 1 1 1 0 0")
    n2n("low", gt.law1(16, 1, first=1.5e7))
    # laws 0, 3, 6 and 7, and a law that does not exist
    n2n("law0", [], law=0)
    n2n("law3", [], law=3)
    n2n("law6", [cont(3., 0., 0, 0, 0, 3)], law=6, y=((0., 2.), (1., 2.)))
    for dup in (1, 60):
        n2n("law7_%d" % dup, gt.law7(16, dup=dup), law=7, lct=1)
    n2n("law8x", [], law=8)
    # smoothing of the emission at low energies (ismooth): LEP=1 and 2
    for lep in (1, 2):
        for lang, na in ((1, 0), (1, 2), (2, 1)):
            syn("f6_sm%d_%d_%d" % (lep, lang, na), gt.make((1, 2, 91), [gt.f4(2), gt.one(91, 1, gt.law1(
                91, lang, lep, na=na, nep=14, low=0.), lct=2)]), " 8 91/\n", "3 0 3 1 1 1 1 1")
    # more than one subsection for a particle, other particles, photons
    sub = lambda mt, zap, awp, law, recs, **kw: [gt.prod(zap, awp, law, mt, **kw)] + recs
    half = ((0., .5), (1., .5))
    syn("f6_multi", gt.make((1, 2, 28), [gt.f4(2), gt.f6(28, [
        sub(28, 1., 1., 1, gt.law1(28, 1), y=half), sub(28, 1., 1., 1, gt.law1(28, 2, na=1), y=half),
        sub(28, 1., 1., 7, gt.law7(28), y=half),
        sub(28, 1001., .99862, 1, gt.law1(28, 2, na=1)), sub(28, 25055., 54.47, 1, gt.law1(28, 1, na=0, emax=.05)),
        sub(28, 0., 0., 1, gt.law1(28, 1, 1, na=0, nd=3, disc=(5.e6, 2.e6, -1.e6)))])]),
        " 8 28/\n 21 28/\n 26 28/\n 18 28/\n")
    syn("f6_many", gt.make((1, 2, 28), [gt.f4(2), gt.f6(28, [
        sub(28, 1., 1., 1, gt.law1(28, 1), y=((0., .1), (1., .1))) for _ in range(10)])]), " 8 28/\n")
    for k, (lang, na, lep) in enumerate(((1, 0, 1), (1, 2, 2), (2, 1, 1), (12, 6, 2))):
        for d in ("lines", "only", "none"):
            syn("f6_g%d%s" % (k, d), gt.make((1, 2, 91), [gt.f4(2), gt.f6(91, [
                sub(91, 1., 1., 1, gt.law1(91, 1)),
                sub(91, 0., 0., 1, gt.law1(91, lang, lep, na=na, nd=0 if d == "none" else 3, all_disc=d == "only",
                                           disc=(5.e6, 2.e6, -1.e6)))])]), " 18 91/\n 3/\n")
    # two-body reactions, their recoils
    for name, recs in (("leg", gt.law2(51)), ("t12", gt.law2(51, 12, 5)), ("t14", gt.law2(51, 14, 5)), ("zero", gt.law2(51, zero=True)),
                       ("iso2", gt.law2(51, zero=True, ne=2)), ("int1", gt.law2(51, inter=1)), ("long", gt.law2(51, 12, 60))):
        syn("f6_two_" + name, gt.make((1, 2, 51), [gt.f4(2), gt.f6(51, [
            sub(51, 1., 1., 2, recs), sub(51, gt.ZA, gt.AWR, 4, []), sub(51, 0., 0., 1, gt.law1(51, 1, 1, na=0, nd=1, all_disc=True,
                                                                                            disc=(8.e5,)))])]),
            " 8 51/\n 26 51/\n 18 51/\n")
    syn("f6_two_l3", gt.make((1, 2, 51), [gt.f4(2), gt.f6(51, [sub(51, 1., 1., 3, []), sub(51, gt.ZA, gt.AWR, 4, [])])]),
        " 8 51/\n 26 51/\n")
    for mt, zap, awp, mfd in ((600, 1001., .99862, 21), (650, 1002., 1.99626, 22), (700, 1003., 2.98960, 23),
                              (750, 2003., 2.98903, 24), (800, 2004., 3.96713, 25)):
        syn("f6_cp%d" % mt, gt.make((1, 2, mt), [gt.f4(2), gt.f6(mt, [
            sub(mt, zap, awp, 2, gt.law2(mt)), sub(mt, 1000. * int((gt.ZA - zap) / 1000) + 50, 50., 4, [])])]),
            " %d %d/\n 26 %d/\n" % (mfd, mt, mt))
        syn("f4_cp%d" % mt, gt.make((1, 2, mt), [gt.f4(2), gt.f4(mt)]), " %d %d/\n 36 %d/\n" % (mfd + 10, mt, mt))
    # radiative capture with a primary photon (AWP is its energy); for the
    # recoil NJOY2016 uses memory that is not set
    for awr in (.99916733, 55.454):
        syn("f6_cap%d" % awr, gt.make((1, 2, 102), [gt.f4(2), gt.f6(102, [
            sub(102, 0., 2.2246e6, 2, gt.law2(102)), sub(102, 1002., 1.99626, 4, [])])], awr=awr), " 18 102/\n")
    # charged-particle elastic scattering: each LTP, the same particles or not
    for lidp, za, awr in ((0, 6012., 11.8979), (1, 1001., .99862)):
        for ltp, nl in ((1, 3), (1, 0), (2, 3), (12, 6), (14, 6), (15, 6)):
            syn("f6_el%d_%d_%d" % (lidp, ltp, nl), gt.make((1, 2), [
                (6, 2, [(0, 2, 1, 0), gt.tab1(1001., .99862, 0, 5, [(1.e5, 1.), (2.e7, 1.)])] + gt.law5(ltp, lidp, nl=nl))],
                10010, za, awr, 1.e5), " 21 2/\n", nsub=10010)
    # File 4: tables, both, laboratory system, a transformation matrix
    for name, kw in (("ltt2", dict(ltt=2)), ("ltt3", dict(ltt=3)), ("lab", dict(lct=1)), ("lab2", dict(lct=1, ltt=2)), ("lvt", dict(lvt=1)),
                     ("iso", dict(li=1, ltt=0)), ("int1", dict(inter=1)), ("ints", dict(inter=[(2, 1), (5, 3)])), ("two", dict(ne=2, nl=1)),
                     ("nl40", dict(nl=40))):
        for awr in (.99916733, 55.454):
            syn("f4_%s_%d" % (name, awr), gt.make((1, 2, 51, 91), [gt.f4(2, **kw), gt.f4(51, **kw), gt.f4(91, li=1, ltt=0),
                                                              (5, 91, [(0, 0, 1, 0), tab1(0., 0., 0, 9, [(1.e-5, 1.), (2.e7, 1.)]),
                                                                       tab1(0., 0., 0, 0, [(1.e-5, 1.e6), (2.e7, 2.e6)])])], awr=awr),
                " 3 251/\n 3 252/\n 3 253/\n 6 2/\n 6 51/\n 6 91/\n 36 2/\n 36 51/\n")
    syn("f4_lab51", gt.make((1, 2, 51), [gt.f4(2), gt.f4(51, lct=1)]), " 6 51/\n")
    # names and File 4 of the charged-particle levels in ENDF-5 and ENDF-6
    for ver, mts, last in ((5, (700, 710, 718, 720, 735, 740, 755, 760, 775, 780, 790), (719, 739, 759, 779, 799)),
                           (6, (600, 602, 603, 612, 650, 652, 653, 700, 703, 704, 750, 752, 753, 765, 800, 802, 803), (649, 699, 749, 799, 849, 891))):
        text = gt.make((1, 2) + tuple(sorted(mts + last)), [gt.f4(m) for m in (2,) + mts], ver=ver)
        lev = [(31 + k, m) for k in range(5) for m in mts if (m - (700 if ver == 5 else 600)) // (20 if ver == 5 else 50) == k]
        syn("f4_v%d_3" % ver, text, "".join(" 3 %d/\n" % m for m in mts + last))
        syn("f4_v%d_auto" % ver, text, " 3/\n 6/\n")
        syn("f4_v%d_31" % ver, text, "".join(" %d %d/\n" % x for x in lev))
        syn("f4_v%d_36" % ver, text, "".join(" 36 %d/\n" % m for m in mts[::2]))
    syn("f4_n2n", gt.make((1, 2, 875, 876, 890, 891), [gt.f4(m) for m in (2, 875, 876, 890)]),
        " 3 875/\n 3 890/\n 3 891/\n 31 875/\n")
    # fission: File 6, delayed spectra, more forms of File 5
    nu = [(1, m, [(0, 2, 0, 0), tab1(0., 0., 0, 0, [(1.e-5, 2.4), (2.e7, 5.)])]) for m in (452, 456)]
    nd = (1, 455, [(0, 2, 0, 0), gt.lst(0., 0., 0, 0, [.01, .1, 1.]), tab1(0., 0., 0, 0, [(1.e-5, .02), (2.e7, .01)])])
    syn("f6_fis", gt.make((1, 2, 18), nu + [gt.f4(2), gt.one(18, 1, gt.law1(18))]), " 3 452/\n 8 18/\n")
    chi = lambda e, inter, h=False: tab1(0., e, 0, 0, [(1.e-5, 1.e-7), (1.e5, 3.e-7), (1.e6, 3.e-7), (3.e6, 1.e-7), (1.5e7, 0.)],
                                         1 if h else inter)
    f5 = lambda mt, es, inter, h=False, n=1: (5, mt, [(0, 0, n, 0)] + ([tab1(0., 0., 0, 1, [(1.e-5, 1. / n), (2.e7, 1. / n)]), gt.tab2(
        0., 0., 0, 0, len(es), inter)] + [chi(e, 2, h) for e in es]) * n)
    for name, es, inter, h in (("ranges", (1.e-5, 1.e5, 1.e6, 2.e7), [(2, 2), (4, 1)], False), ("int1", (1.e-5, 1.e6, 1.e7), 1, False),
                               ("short", (1.e3, 1.e6, 1.e7), 2, False), ("shortl", (1.e3, 1.e6, 1.e7), 5, False),
                               ("hist", (1.e-5, 2.e7), 2, True), ("int3", (1.e-5, 1.e5, 1.e6, 2.e7), [(3, 3), (4, 4)], False)):
        syn("f5_" + name, gt.make((1, 2, 18), nu[:1] + [nd] + nu[1:] + [gt.f4(2), gt.f4(18, li=1, ltt=0), f5(18, es, inter, h), f5(455, es, inter, h, 3)]),
            " 5 18/\n 6 18/\n 5 455/\n")
    for name, es, inter in (("up", (1.2e7, 1.3e7, 2.e7), 3), ("up2", (1.2e7, 1.3e7, 2.e7), 2)):
        syn("f5_" + name, gt.make((1, 2, 16), [gt.f4(2), gt.f4(16, li=1, ltt=0), f5(16, es, inter)]), " 6 16/\n")
    # photons of Files 12 to 15 (with two subsections in File 15 NJOY2016 uses
    # memory that is not set)
    eg = [6.e6, 3.e6, 1.e6]
    ph = lambda mf, m: [gt.f12(m, eg, mf), gt.f14(m, eg, li=1)]
    for mf in (12, 13):
        text = gt.make((1, 2, 4, 51, 52, 53, 55, 102, 103), [gt.f4(2)] + [x for m in (51, 52, 53, 55, 102) for x in ph(mf, m)])
        syn("ph%d_range" % mf, text, " 16 51/\n 16 52/\n 16 53/\n 16 55/\n 13 53/\n")
        syn("ph%d_auto" % mf, text, " 13/\n 16/\n")
        syn("ph%d_none" % mf, text, " 16 103/\n")
    for name, secs, mt in (
            ("leg", [gt.f12(51, eg), gt.f14(51, eg)], 51), ("tab", [gt.f12(51, eg), gt.f14(51, eg, 2)], 51),
            ("ni", [gt.f12(51, eg), gt.f14(51, eg, 1, 1)], 51), ("ni2", [gt.f12(51, eg), gt.f14(51, eg, 2, 2)], 51),
            ("order", [gt.f12(51, eg), gt.f14(51, eg[::-1])], 51), ("int1", [gt.f12(51, eg), gt.f14(51, eg, inter=1)], 51),
            ("lp", [gt.f12(102, eg, lps=[2, 1, 0]), gt.f14(102, eg, li=1)], 102),
            ("cont", [gt.f12(102, eg, cont_=True), gt.f14(102, eg + [0.], li=1), gt.f15(102)], 102),
            ("long", [gt.f12(102, [], cont_=True), gt.f14(102, [0.], li=1), gt.f15(102, dup=60)], 102),
            ("lf5x", [gt.f12(102, [], cont_=True), gt.f14(102, [0.], li=1), gt.f15(102, lf=5)], 102),
            ("many", [gt.f12(51, [1.e5 * (60 - i) for i in range(50)]), gt.f14(51, [1.e5 * (60 - i) for i in range(50)], nl=20)], 51)):
        for mf in (12, 13):
            text = gt.make((1, 2, mt), [gt.f4(2)] + ([gt.f4(51)] if mt == 51 else []) + [s if s[0] != 12 else (mf, s[1], [
                (0 if mf == 13 else 1,) + s[2][0][1:]] + s[2][1:]) for s in secs])
            syn("ph%d_%s" % (mf, name), text, " %d %d/\n %d %d/\n" % (mf, mt, mf + 4 if mf == 12 else 17, mt), "3 3 3 3 1 1 1")


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    n = 0

    def case(name, pre_in, run_in, tapes):
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists (nothing is deleted)" % d)
        os.makedirs(os.path.join(d, "tapes"))
        for u, f in tapes:
            if isinstance(f, tuple):  # ("text", the tape)
                with open(os.path.join(d, "tapes", "tape%d" % u), "w") as fo:
                    fo.write(f[1])
                continue
            os.symlink(os.path.join(res, f), os.path.join(d, "tapes", "tape%d" % u))
        with open(os.path.join(d, "pre.input"), "w") as fo:
            fo.write(pre_in + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as fo:
            fo.write(run_in + "stop\n")
        n += 1

    c511 = [(20, "t511")]
    PC = pre([1306], "t511")
    U = "-21 -22 0 -24"

    # every built-in neutron group structure
    for ign in range(2, 37):
        case("ign_%d" % ign, PC, gr(U, 1306, "%d 0 3 0 1 1 1" % ign, "c ign %d" % ign, "296.", "1.e10",
                                    " 3 1 'total'/\n 3 2/\n 0/\n 0/\n"), c511)
    # every gamma group structure, photon production cross sections and matrices
    for igg in range(1, 11):
        g = " 6/\n 1.e4 1.e5 1.e6 3.e6 7.e6 2.e7/\n" if igg == 1 else ""
        case("igg_%d" % igg, PC, gr(U, 1306, "3 %d 3 2 1 1 1" % igg, "c igg %d" % igg, "296.", "1.e10",
                                    g + " 13/\n 16/\n 0/\n 0/\n"), c511)

    # weight functions (iwt 1 and 4 read cards)
    wt1 = " 0. 0. 0 0 1 4 4 2 1.e-5 1. 1.e3 .5 1.e6 2. 2.e7 1./\n"
    wt4 = " .1 .025 .8208e6 1.4e6/\n"
    for iwt in range(1, 13):
        w = wt1 if iwt == 1 else wt4 if iwt == 4 else ""
        case("iwt_%d" % iwt, PC, gr(U, 1306, "3 0 %d 1 1 1 1" % iwt, "c iwt %d" % iwt, "296.", "1.e10",
                                    w + " 3 1/\n 3 2/\n 6 2/\n 0/\n 0/\n"), c511)

    # self-shielding with unresolved data: Pu-238 (ENDF/B-IV), 3 sigma zeroes
    p404 = [(20, "t404")]
    PPU = pre([1050], "t404", temps="300.",
              unresr="1050 1 3 1/\n 300./\n 1.e10 1.e3 10./\n 0")
    case("opt_pu", PPU, gr(U, 1050, "3 0 3 3 1 3 1", "pu238 sigz", "300.", "1.e10 1.e3 10.",
                           " 3 1/\n 3 2/\n 3 18/\n 3 102/\n 6 2/\n 6 18/\n 0/\n 0/\n"), p404)
    case("opt_pu0", PPU, gr(U, 1050, "3 0 3 1 1 3 0", "pu238 sigz", "300.", "1.e10 1.e3 10.",
                            " 3 1/\n 3 2/\n 6 2/\n 0/\n 0/\n"), p404)
    # flux calculator (iwt<0), writing ninwt, then a run with iwt=0 reading it
    fc = " 50. 10. 3000 30 2 0 0 0 0 0/\n"
    case("iwt_m3", PPU, gr("-21 -22 0 -24", 1050, "3 0 -3 1 1 3 1", "pu flux", "300.", "1.e10 1.e3 10.",
                           fc + " 3 1/\n 3 2/\n 3 102/\n 0/\n 0/\n"), p404)
    case("iwt_m4", PPU, gr("-21 -22 0 -24", 1050, "3 0 -4 1 1 3 1", "pu flux", "300.", "1.e10 1.e3 10.",
                           " 50. 10. 3000 0 1 .1 2. .2 .05 .3/\n" + wt4 + " 3 1/\n 3 102/\n 0/\n 0/\n"), p404)
    case("iwt_0", PPU + gr("-21 -22 0 -24", 1050, "3 0 -3 1 1 3 1", "pu flux", "300.", "1.e10 1.e3 10.",
                           fc + " 3 1/\n 0/\n 0/\n"),
         gr("-21 -22 0 -25", 1050, "3 0 0 1 1 3 1", "pu ninwt", "300.", "1.e10 1.e3 10.",
            " 30/\n 3 1/\n 3 2/\n 3 102/\n 0/\n 0/\n"), p404)

    # options on C: Legendre orders, print, two temperatures, auto lists
    PC2 = pre([1306], "t511", temps="296. 600.")
    for lord in (0, 3, 5, 8):
        case("opt_lord%d" % lord, PC, gr(U, 1306, "3 3 3 %d 1 1 1" % lord, "c lord", "296.", "1.e10",
                                         " 6/\n 16/\n 0/\n 0/\n"), c511)
    case("opt_ip0", PC, gr(U, 1306, "3 3 3 1 1 1 0", "c iprint 0", "296.", "1.e10",
                           " 3/\n 6/\n 13/\n 16/\n 0/\n 0/\n"), c511)
    case("opt_t2", PC2, gr(U, 1306, "3 3 3 1 2 1 1", "c two temps", "296. 600.", "1.e10",
                           " 3 1/\n 3 2/\n 6 2/\n 16 102/\n 0/\n 3 1/\n 6 2/\n 0/\n 0/\n"), c511)
    case("opt_auto3", PC, gr(U, 1306, "5 0 3 0 1 1 1", "c auto", "296.", "1.e10", " 3/\n 0/\n 0/\n"), c511)
    case("opt_mts", PC, gr(U, 1306, "9 0 3 2 1 1 1", "c special", "296.", "1.e10",
                           " 3 251/\n 3 252/\n 3 253/\n 3 257/\n 3 258/\n 3 259/\n 3 -4/\n 3 51 'x'/\n"
                           " 3 -55/\n 0/\n 0/\n"), c511)
    case("opt_sz", PC, gr(U, 1306, "3 0 3 1 1 3 1", "c sigz", "296.", "1.e10 100. 1.",
                          " 3 1/\n 3 2/\n 6 2/\n 0/\n 0/\n"), c511)

    # gout tapes: replace a material on an input gout tape, add mts to a
    # material (matb<0 on card 10: on card 2 NJOY2016 does not make matb
    # positive, and findf fails), a material below the first one on the
    # tape, all materials of the ENDF tape (matb<0, no input gout tape:
    # NJOY2016 takes the tape label as the first material and fails)
    PCU = pre([1306, 1395], "t511")
    g2 = gr("-21 -22 0 -24", 1306, "3 0 3 1 1 1 1", "c", "296.", "1.e10",
            " 3 1/\n 3 4/\n 0/\n", " 1395/\n 3 1/\n 3 18/\n 0/\n 0/\n")
    case("out_rep", PCU + g2, gr("-21 -22 -24 -25", 1395, "3 0 3 1 1 1 1", "u rep", "296.", "1.e10",
                                 " 3 1/\n 3 2/\n 0/\n 0/\n"), c511)
    case("out_add", PCU + g2, gr("-21 -22 -24 -25", 1306, "3 0 3 1 1 1 1", "c rep", "296.", "1.e10",
                                 " 3 2/\n 0/\n", " -1395/\n 3 2/\n 3 1/\n 3 102/\n 0/\n 0/\n"), c511)
    case("out_add1", PC + gr("-21 -22 0 -24", 1306, "3 0 3 1 1 1 1", "c", "296.", "1.e10",
                             " 3 1/\n 3 4/\n 0/\n 0/\n"),
         gr("-21 -22 -24 -25", -1306, "3 0 3 1 1 1 1", "c add", "296.", "1.e10",
            " 3 2/\n 0/\n 0/\n"), c511)
    case("out_lo", PCU + gr("-21 -22 0 -24", 1395, "3 0 3 1 1 1 1", "u", "296.", "1.e10",
                            " 3 1/\n 0/\n 0/\n"),
         gr("-21 -22 -24 -25", 1306, "3 0 3 1 1 1 1", "c lo", "296.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("out_all", PCU, gr(U, -1306, "3 0 3 0 1 1 1", "all mats", "296.", "1.e10",
                            " 3 1/\n 3 102/\n 0/\n 3 1/\n 3 102/\n 0/\n"), c511)
    case("out_two", PCU, gr("-21 -22 0 24", 1306, "3 3 3 1 1 1 1", "two mats", "296.", "1.e10",
                            " 3 1/\n 16/\n 13 102/\n 13 51/\n 16 51/\n 0/\n",
                            " 1395/\n 3 1/\n 3 18/\n 3 452/\n 5 18/\n 0/\n 0/\n"), c511)

    # thermal MF6 data from THERMR: H in ZrH (incoherent inelastic and
    # incoherent elastic) and Al (coherent elastic)
    th = ("moder\n 20 -30\nmoder\n 21 -40\nreconr\n -30 -31 /\n 'pendf'/\n %d 0 0 /\n 0.001 /\n 0 /\n"
          "broadr\n -30 -31 -32\n %d 1 /\n 0.001 /\n %s /\n 0 /\n"
          "thermr\n -40 -32 -50 /\n %d %d 20 1 2 1 0 1 %d 0 /\n %s /\n 0.001 1. /\n")
    case("th_zrh", th % (125, 125, "296", 7, 125, 225, "296"),
         gr("-30 -50 0 -24", 125, "3 0 3 3 1 1 1", "h in zrh", "296.", "1.e10",
            " 3 225/\n 3 226/\n 6 225/\n 6 226/\n 0/\n 0/\n"),
         [(20, "n-001_H_001-ENDF8.0-Beta6.endf"), (21, "tsl-HinZrH-ENDF8.0.endf")])
    case("th_al", th % (1325, 1325, "293.6", 53, 1325, 243, "293.6"),
         gr("-30 -50 0 -24", 1325, "3 0 3 3 1 1 1", "al", "293.6", "1.e10",
            " 3 243/\n 3 244/\n 6 243/\n 6 244/\n 0/\n 0/\n"),
         [(20, "n-013_Al_027-ENDF8.0.endf"), (21, "tsl-013_Al_027-ENDF8.0.endf")])

    # U-235 (ENDF/B-V): fission spectra, nubar, delayed data, photons
    PU = pre([1395], "t511")
    case("u5_fis", PU, gr(U, 1395, "3 3 3 1 1 1 1", "u235", "296.", "1.e10",
                          " 3 452/\n 3 455/\n 3 456/\n 5 18/\n 5 455/\n 6 18/\n 6 16/\n 0/\n 0/\n"), c511)
    case("u5_fis0", PU, gr(U, 1395, "3 3 3 1 1 1 0 0", "u235 nosmooth", "296.", "1.e10",
                           " 5 18/\n 5 455/\n 6 18/\n 0/\n 0/\n"), c511)
    case("u5_auto", PU, gr(U, 1395, "3 3 3 1 1 1 1", "u235 auto", "296.", "1.e10",
                           " 6/\n 13/\n 16/\n 0/\n 0/\n"), c511)
    # ENDF/B-VIII U-235 with unresolved data (test 76 deck)
    t76p = (" moder\n 20  -21\n reconr\n -21 -22\n 'pendf tape for  U235'/\n 9228 3 0\n .0005 /\n"
            " 'U 235'/\n 'processed by the njoy nuclear data processing system'/\n"
            " 'see original file for details of evaluation'/\n 0/\n broadr\n -21 -22 -23\n"
            " 9228  1 0 0 0\n .0005 1.e6 /\n 300.\n 0/\n unresr\n -21 -23 -24\n 9228    1 1 1\n"
            " 300.\n 1.e10\n 0/\n")
    case("t76", t76p, gr("-21 -24 0 25", 9228, "9 0 5 5 1 1 1 1", "U 235", "300.", "1.e10",
                         " 3 /\n 3 452 'nu-t' /\n 3 455 'nu-d' /\n 3 456 'nu-p' /\n 5 18 'chi ' /\n"
                         " 5 455 'chid' /\n 6 /\n 0/\n 0/\n"), [(20, "n-092_U_235-ENDF8.0.endf")])

    # a flux file with two temperatures; the thermal break of the iwt=4 flux
    # near kT; unresolved data at other temperatures and sigma zeroes
    PPT = pre([1050], "t404", temps="300. 600.", unresr="1050 2 3 1/\n 300. 600./\n 1.e10 1.e3 10./\n 0")
    for name, t in (("0t", "300. 600."), ("0t2", "600."), ("0t3", "300."), ("0tx", "900.")):
        case("iwt_" + name, PPT + gr(U, 1050, "3 0 -3 1 2 3 1", "pu flux", "300. 600.", "1.e10 1.e3 10.",
                                     fc + " 3 1/\n 0/\n 3 1/\n 0/\n 0/\n"),
             gr("-21 -22 0 -25", 1050, "3 0 0 1 %d 3 1" % len(t.split()), "pu ninwt", t, "1.e10 1.e3 10.",
                " 30/\n" + " 3 1/\n 3 102/\n 0/\n" * len(t.split()) + " 0/\n"), p404)
    case("iwt_4b", PC, gr(U, 1306, "3 0 4 1 1 1 1", "c iwt 4", "296.", "1.e10", " 2. .025 .8208e6 1.4e6/\n 3 1/\n 6 2/\n 0/\n 0/\n"), c511)
    for name, tu, zu, t, z in (("t2", "300. 600.", "1.e10 1.e3 10.", "600.", "1.e10 1.e3 10."), ("z", "300.", "1.e10 1.e3 10.", "300.", "1.e10 5.e3 2.e2 3."),
                               ("z1", "300.", "1.e10", "300.", "1.e10 1.e3"), ("tx", "600.", "1.e10 1.e3", "300.", "1.e10 1.e3"),
                               ("z5", "300.", "1.e10 1.e5 1.e4 1.e3 1.e2", "300.", "1.e10 3.e5 3.e4 3.e3 3.e2 3.e1")):
        case("unr_" + name, pre([1050], "t404", temps="300. 600.", unresr="1050 %d %d 1/\n %s/\n %s/\n 0" % (
            len(tu.split()), len(zu.split()), tu, zu)),
             gr(U, 1050, "3 0 3 1 1 %d 1" % len(z.split()), "pu unr", t, z, " 3 1/\n 3 2/\n 3 18/\n 3 102/\n 6 2/\n 0/\n 0/\n"), p404)

    # Madland-Nix fission spectra: TM(E) of U-235, constant, and with a few
    # points; group bounds at the fragment energies (NJOY2016 then stops); two subsections; the flux calculator, whose
    # beta this law changes; and values that have no meaning
    def mn(name, subs, cards=" 5 18/\n 6 18/\n 0/\n 0/\n", card2="3 0 3 1 1 1 1", temps="300.", sigz="1.e10",
           mat=1050, f="t404", mt=18, pretemps="300."):
        case("mn_" + name, pre([mat], f, temps=pretemps, tol=".02"),
             gr(U, mat, card2, "mn " + name, temps, sigz, cards),
             [(20, ("text", newmf5(os.path.join(res, f), mat, mt, subs)))])
    tm = [(1.e-5, 1.3652e6), (5.e5, 1.3748e6), (1.e6, 1.3843e6), (2.e6, 1.403e6), (5.e6, 1.4571e6),
          (1.e7, 1.5409e6), (2.e7, 1.6912e6)]
    u5 = lf12(1.029979e6, 5.467297e5, tm)
    fis = " 5 18/\n 6 18/\n 0/\n 0/\n"
    for ign in (2, 3, 4, 9, 13, 17, 18, 24, 34):
        mn("ign%d" % ign, [u5], card2="%d 0 3 1 1 1 1" % ign)
    for iwt in (2, 3, 6, 8, 11):
        mn("iwt%d" % iwt, [u5], card2="3 0 %d 3 1 1 0" % iwt, cards=" 3 18/\n" + fis)
    mn("const", [lf12(1.e6, 6.e5, [(1.e-5, 1.2e6), (2.e7, 1.2e6)])])
    mn("steep", [lf12(2.e5, 8.e5, [(1.e-5, 4.e5), (1.e7, 9.e5), (2.e7, 1.1e6)])])
    mn("same", [lf12(8.e5, 8.e5, tm)])
    mn("cold", [lf12(1.e6, 6.e5, [(1.e-5, 2.e3), (1.e6, 2.e4), (2.e7, 1.e5)])])
    mn("hot", [lf12(1.e3, 1.e2, [(1.e-5, 3.e7), (2.e7, 8.e7)])])
    mn("slow", [lf12(1.e-3, 5.e-4, tm)], card2="9 0 3 0 1 1 1")
    mn("hist", [lf12(1.029979e6, 5.467297e5, tm, inter=1)])
    mn("log", [lf12(1.029979e6, 5.467297e5, tm, inter=5)])
    mn("late", [lf12(1.e6, 6.e5, [(2.e5, 1.2e6), (1.e6, 1.3e6), (5.e6, 1.4e6)])])
    # group bounds at the fragment energies, or very close to them
    for k, (efl, efh) in enumerate([(1.e6, 6.e5), (6.e5, 1.e6), (1.e6, 1.e6), (1.e6, 7.7e5), (7.7e5, 6.e5),
                                    (1.00001e6, 5.99999e5), (1.e-5, 1.e6), (2.e7, 1.e6)]):
        mn("bound%d" % k, [lf12(efl, efh, tm)], card2="1 0 3 1 1 1 1",
           cards=" 8/\n 1.e-5 1. 1.e4 1.e5 6.e5 1.e6 2.e6 5.e6 2.e7/\n" + fis)
    # ... and so close that there is no formula for the group, but no error
    for k, b in enumerate(["1.00000000001e6", ".99999999999e6"]):
        mn("near%d" % k, [lf12(1.e6, 6.e5, tm)], card2="1 0 3 1 1 1 1",
           cards=" 5/\n 1.e-5 1.e5 5.e5 %s 2.e6 2.e7/\n" % b + fis)
        mn("near%d" % (k + 2), [lf12(6.e5, 1.e6, tm)], card2="1 0 3 1 1 1 1",
           cards=" 5/\n 1.e-5 1.e5 5.e5 %s 2.e6 2.e7/\n" % b + fis)
    half = [(1.e-5, .5), (2.e7, .5)]
    rise = [(1.e-5, .9), (1.e6, .7), (2.e7, .2)]
    fall = [(1.e-5, .1), (1.e6, .3), (2.e7, .8)]
    mn("two", [lf12(1.e6, 6.e5, tm, half), lf12(8.e5, 4.e5, tm, half)])
    mn("mix", [lf12(1.e6, 6.e5, tm, rise), lf7(tm, fall)])
    mn("mix2", [lf7(tm, rise), lf12(1.e6, 6.e5, tm, fall)], card2="3 0 3 3 1 1 0")
    mn("sigz", [u5], card2="3 0 3 1 1 3 1", sigz="1.e10 1.e3 10.", cards=" 3 18/\n" + fis)
    mn("temps", [u5], card2="3 0 3 1 2 1 1", temps="300. 600.", pretemps="300. 600.",
       cards=" 3 18/\n 5 18/\n 6 18/\n 0/\n 3 18/\n 6 18/\n 0/\n 0/\n")
    for k, (fc, sec) in enumerate([
            (" 50. 10. 3000 0 1 .1 2. .2 .05 .3/\n", " 3 18/\n 6 18/\n"),
            (" 50. 10. 3000 0 1 .1 2. .2 .05 .3/\n", " 3 18/\n 3 102/\n"),
            (" 50. 10. 3000 0 1 0. 0. .4/\n", " 3 18/\n 5 18/\n 6 18/\n")]):
        mn("beta%d" % k, [u5], card2="3 0 -3 1 2 2 1", temps="300. 600.", pretemps="300. 600.", sigz="1.e10 50.",
           cards=fc + sec + " 0/\n" + sec + " 0/\n 0/\n")
    # File 5 of the partial fission reactions, other tapes, photons too
    mn("u235", [u5], mat=1395, f="t511", temps="296.", pretemps="296.", card2="3 3 3 1 1 1 1",
       cards=" 3 452/\n 5 18/\n 5 455/\n 6 18/\n 6/\n 16/\n 0/\n 0/\n")
    mn("u235n", [u5], mat=1395, f="t511", temps="296.", pretemps="296.", card2="17 0 3 0 1 1 0",
       cards=" 5 18/\n 6 18/\n 0/\n 0/\n")
    mn("delay", [u5] * 6, mt=455, mat=1395, f="t511", temps="296.", pretemps="296.", cards=" 5 455/\n 0/\n 0/\n")
    mn("pu241", [u5], mat=9443, f="e6pu241c", temps="296.", pretemps="296.",
       cards=" 5 18/\n 6 18/\n 6 16/\n 0/\n 0/\n")
    # values that have no meaning
    mn("x_tm0", [lf12(1.e6, 6.e5, [(1.e-5, 0.), (1.e6, 1.3e6), (2.e7, 1.5e6)])])
    mn("x_neg", [lf12(1.e6, 6.e5, [(1.e-5, 1.e6), (5.e6, -1.), (2.e7, 1.5e6)])])
    mn("x_ef0", [lf12(1.e6, 0., tm)])
    mn("x_ef00", [lf12(0., 0., tm)])
    mn("x_efn", [lf12(-1.e6, 6.e5, tm)])
    # a law that does not exist (MODER and RECONR stop at it, so only GROUPR
    # reads this tape)
    bad = newmf5(os.path.join(res, "t404"), 1050, 18, [[x if k else x[:33] + "%11d" % 13 + x[44:] for k, x in enumerate(u5)]])
    case("mn_x_lf13", pre([1050], "t404", temps="300.", tol=".02"),
         gr("30 -22 0 -24", 1050, "3 0 3 1 1 1 1", "mn lf13", "300.", "1.e10", " 5 18/\n 0/\n 0/\n"),
         [(20, "t404"), (30, ("text", bad))])

    synthetic(case)

    # File 6 matrices and production
    def m6(name, f, mat, cards, tol=".005", card2="3 3 3 1 1 1 1"):
        case(name, pre([mat], f, tol=tol), gr(U, mat, card2, name, "296.", "1.e10", cards), [(20, f)])
    m6("mf6_be9", "n-004_Be_009-ENDF8.0.endf", 425, " 6/\n 16/\n 21/\n 25/\n 10/\n 0/\n 0/\n")
    m6("mf6_h1", "n-001_H_001-ENDF8.0-Beta6.endf", 125, " 3/\n 6/\n 16/\n 26/\n 0/\n 0/\n")
    m6("mf6_h2", "n-001_H_002-ENDF8.0.endf", 128, " 3/\n 6/\n 16/\n 10/\n 0/\n 0/\n")
    m6("mf6_h2b", "n-001_H_002-ENDF8.0.endf", 128,
       " -1/\n 9 102 1003 0/\n -1/\n 3 102 1003 0/\n -1/\n 6 16 1001 0/\n 3 102/\n 0/\n 0/\n")
    m6("mf6_al", "n-013_Al_027-ENDF8.0.endf", 1325, " 6/\n 10/\n 21/\n 22/\n 23/\n 24/\n 25/\n 26/\n 0/\n 0/\n",
       tol=".02", card2="3 3 3 1 1 1 1")
    m6("mf6_alg", "n-013_Al_027-ENDF8.0.endf", 1325, " 16/\n 0/\n 0/\n", tol=".02")
    m6("mf6_fe", "n-026_Fe_056-JEFF3.3.endf", 2631, " 6/\n 21/\n 25/\n 26/\n 16/\n 0/\n 0/\n", tol=".02")
    m6("mf6_b10", "n-005_B_010-ENDF8.0.endf", 525, " 6/\n 13/\n 16/\n 21/\n 25/\n 31/\n 35/\n 26 51/\n 26 2/\n 0/\n 0/\n")
    m6("mf6_co", "n-027_Co_058-ENDF8.0.endf", 2722, " 21/\n 25/\n 16 102/\n 0/\n 0/\n", tol=".02")
    m6("mf6_ni", "eni61", 2834, " 6/\n 16/\n 21/\n 25/\n 0/\n 0/\n", tol=".02")
    m6("mf6_pu1", "e6pu241c", 9443, " 5 18/\n 6 16/\n 6 18/\n 8/\n 16/\n 0/\n 0/\n", tol=".02")

    # incident charged particles
    def cpre(mat, tol=".005"):
        return "moder\n 20 -21/\nreconr\n -21 -22/\n 'cp pendf'/\n %d 0/\n %s/\n 0/\n" % (mat, tol)
    # (MF3 MT2 for a charged particle makes the Fortran getmf6 write past
    # its 2-word feed-function array; that case is not used here)
    case("cp_pd", cpre(128), gr(U, 128, "3 0 3 3 1 1 1", "p+d", "0.", "1.e10",
                                " 3 1/\n 3 102/\n 21/\n 22/\n 0/\n 0/\n"), [(20, "p-001_H_002-ENDF8.0.endf")])
    case("cp_pd2", cpre(128), gr(U, 128, "3 0 3 3 1 1 1", "p+d", "0.", "1.e10",
                                 " 21 2/\n 22 2/\n 6/\n 0/\n 0/\n"), [(20, "p-001_H_002-ENDF8.0.endf")])
    case("cp_aa", cpre(228), gr(U, 228, "3 0 3 2 1 1 1", "a+a", "0.", "1.e10",
                                " 25 2/\n 0/\n 0/\n"), [(20, "a-002_He_004-ENDF8.0.endf")])

    case("cp_dd", cpre(128), gr(U, 128, "3 0 3 3 1 1 1", "d+d", "0.", "1.e10",
                                " 3 1/\n 6/\n 22/\n 0/\n 0/\n"), [(20, "d-001_H_002-ENDF8.0.endf")])
    case("cp_dpt", cpre(7807, ".02"), gr(U, 7807, "3 0 3 2 1 1 1", "d+pt184", "0.", "1.e10",
                                         " 3 5/\n 6/\n 21/\n 22/\n 26/\n 0/\n 0/\n"),
         [(20, "d-078_Pt_184-TENDL2021.endf")])
    case("cp_pn14", cpre(725, ".02"), gr(U, 725, "3 0 3 2 1 1 1", "p+n14", "0.", "1.e10",
                                         " 3 5/\n 6/\n 21/\n 25/\n 0/\n 0/\n"), [(20, "epn14")])
    # incident photons (photonuclear data): initial groups are gamma groups
    case("g_co59", cpre(2725, ".02"), gr(U, 2725, "3 3 3 1 1 1 1", "g+co59", "0.", "1.e10",
                                         " 3/\n 6/\n 16/\n 21/\n 26/\n 0/\n 0/\n"),
         [(20, "g-027_Co_59-IAEA.endf")])
    case("g_u5", cpre(9228, ".02"), gr(U, 9228, "3 3 3 1 1 1 1", "g+u235", "0.", "1.e10",
                                       " 3/\n 6/\n 16/\n 0/\n 0/\n"), [(20, "g-092_U_235-ENDF8.0.endf")])
    m6("mf6_ca", "n-020_Ca_040-ENDF8.0.endf", 2025, " 6/\n 16/\n 21/\n 25/\n 0/\n 0/\n", tol=".02")

    # error exits
    case("err_mfd", PC, gr(U, 1306, "3 0 3 0 1 1 1", "e", "296.", "1.e10", " 7 1/\n 0/\n 0/\n"), c511)
    case("err_ign", PC, gr(U, 1306, "37 0 3 0 1 1 1", "e", "296.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("err_ignm", PC, gr(U, 1306, "-1 0 3 0 1 1 1", "e", "296.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("err_igg", PC, gr(U, 1306, "3 11 3 0 1 1 1", "e", "296.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("err_iwt", PC, gr(U, 1306, "3 0 13 0 1 1 1", "e", "296.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("err_sm", PC, gr(U, 1306, "3 0 3 0 1 1 1 2", "e", "296.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("err_g0", PC, gr(U, 1306, "3 0 3 0 1 1 1", "e", "296.", "1.e10", " 16 102/\n 0/\n 0/\n"), c511)
    case("err_ord", PC, gr(U, 1306, "1 0 3 0 1 1 1", "e", "296.", "1.e10",
                           " 3/\n 1.e-5 1.e3 1.e2 2.e7/\n 3 1/\n 0/\n 0/\n"), c511)
    case("err_temp", PC, gr(U, 1306, "3 0 3 0 1 1 1", "e", "900.", "1.e10", " 3 1/\n 0/\n 0/\n"), c511)
    case("err_mt", PC, gr(U, 1306, "3 0 3 0 1 1 1", "e", "296.", "1.e10", " 3 1/\n 3 600/\n 0/\n 0/\n"), c511)
    case("err_ff", PC, gr(U, 1306, "3 0 3 0 1 1 1", "e", "296.", "1.e10", " 3 1/\n 6 102/\n 0/\n 0/\n"), c511)
    case("err_9a", PC, gr(U, 1306, "3 0 3 0 1 1 1", "e", "296.", "1.e10", " -1/\n 4 1 1 0/\n 0/\n 0/\n"), c511)
    print("cases: %d" % n)


if __name__ == "__main__":
    main()
