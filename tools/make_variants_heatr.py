#!/usr/bin/env python3
"""Make extra HEATR cases with other materials and input options.

Each case runs the Fortran RECONR on an ENDF file from the NJOY2016 test
resources (pre.input, a loose tolerance to keep it fast) and then HEATR on
the PENDF tape with one of these option sets (run.input):

  A  14 partial kermas incl. damage (302 303 304 318 401 402 403 407 442 443
     444 445 446 447), iprint=1 (no plot file: without iprint=2 the plot
     reads columns that are never set, see README)
  B  kinematic check (iprint=2) with 303 304 402 443 444 447, plot file
  C  user q values: mt102 with an energy-dependent q (qa >= 99e6 and a
     TAB1 card), mt16 with a constant q; 301 in the kerma list
  D  local photon deposition, given damage energy (35 eV), ntemp=1
  E  defaults (only the material number)

Every material gets two option sets, rotated over the list, so that each
set meets several kinds of data (File 6, File 12/13 photons, fission, old
ENDF formats).

The syn_* cases use tapes made by groupr_tapes.py with forms that these
materials do not have: File 4 and File 6 in each system and representation,
the laws of File 5 (Madland-Nix too), the fission energy release of MT458
as polynomials and tables, and File 12 to 15 photons.

Usage: make_variants_heatr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

import groupr_tapes as gt
from endftext import cont, lst, tab1, tab2

MATERIALS = [
    ("n-001_H_001-ENDF8.0-Beta6.endf", 125),
    ("n-001_H_002-ENDF8.0.endf", 128),
    ("n-004_Be_009-ENDF8.0.endf", 425),
    ("n-005_B_010-ENDF8.0.endf", 525),
    ("n-013_Al_027-ENDF8.0.endf", 1325),
    ("n-018_Ar_37-tendl2023.endf", 1828),
    ("n-020_Ca_040-ENDF8.0.endf", 2025),
    ("n-025_Mn_055-ENDF8.0.endf", 2525),
    ("n-026_Fe_000-IRDFF-II.endf", 2600),
    ("n-026_Fe_056-JEFF3.3.endf", 2631),
    ("n-026_Fe_056-TENDL19.endf", 2631),
    ("n-026_Fe_058-ENDF8.0-Beta4.endf", 2637),
    ("n-027_Co_058-ENDF8.0.endf", 2722),
    ("n-027_Co_058m1-ENDF8.0.endf", 2723),
    ("n-028_Ni_063-ENDF8.0.endf", 2840),
    ("n-030_Zn_067-ENDF8.0.endf", 3034),
    ("n-032_Ge_071-ENDF8.0.endf", 3228),
    ("n-036_Kr_083-ENDF8.0.endf", 3640),
    ("n-038_Sr_088-ENDF8.1.endf", 3837),
    ("n-040_Zr_090-ENDF8.0.endf", 4025),
    ("n-042_Mo_095-beta.endf", 4234),
    ("n-047_Ag_109-ENDF8.0.endf", 4731),
    ("n-050_Sn_119-ENDF8.0.endf", 5046),
    ("n-072_Hf_177-TENDL2021.endf", 7234),
    ("n-078_Pt_190-ENDF8.1.endf", 7825),
    ("n-082_Pb_208-TENDL2021.endf", 8237),
    ("n-094_Pu_241-ENDF8.0.endf", 9443),
    ("n-094_Pu_245-ENDF8.0-Beta6.endf", 9455),
    ("n-095_Am_242-ENDF8.0.endf", 9546),
    ("n-095_Am_242m1-ENDF8.0.endf", 9547),
    ("t404", 1043),
    ("t511", 1146),
    ("eni61", 2834),
    ("epn14", 725),
    ("e6pu241c", 9443),
    ("cl35rml", 1725),
    ("J33U235", 9228),
    ("J33U238", 9237),
    ("J33Pu239", 9437),
    # charged-particle and light-ion incident data (File 6 discrete lines,
    # other kinematics)
    ("p-001_H_001-ENDF8.0.endf", 125),
    ("p-001_H_002-ENDF8.0.endf", 128),
    ("p-001_H_003-ENDF8.0.endf", 131),
    ("d-001_H_002-ENDF8.0.endf", 128),
    ("d-002_He_003.endf", 225),
    ("a-002_He_004-ENDF8.0.endf", 228),
    ("d-078_Pt_184-TENDL2021.endf", 7807),
]

QBAR = " 0. 0. 0 0 1 3 3 2 1.e-5 5.0e6 1.e6 5.5e6 2.e7 6.0e6/"


def deck(opt, mat):
    if opt == "A":
        return ("heatr\n 20 21 22/\n %d 14 0 0 0 1/\n"
                " 302 303 304 318 401 402 403 407 442 443 444 445 446 447/\n" % mat)
    if opt == "B":
        return "heatr\n 20 21 22 31/\n %d 6 0 0 0 2/\n 303 304 402 443 444 447/\n" % mat
    if opt == "C":
        return ("heatr\n 20 21 22/\n %d 3 2 0 0 1/\n 301 444 445/\n 102 16/\n"
                " 1.0e8 -1.0e7/\n%s\n" % (mat, QBAR))
    if opt == "D":
        return "heatr\n 20 21 22/\n %d 2 0 1 1 0 35./\n 302 444/\n" % mat
    return "heatr\n 20 21 22/\n %d/\n" % mat


def mf5(mt, lf, *recs, nk=1):
    """nk equal subsections of File 5."""
    return (5, mt, [(0, 0, nk, 0)] + ([tab1(gt.thr(mt) if mt != 18 else -3.e7, 0., 0, lf, [(gt.thr(mt), 1. / nk), (gt.TOP, 1. / nk)])]
                                      + list(recs)) * nk)


def mt458(nply=0, tabs=(), etab=2.e7, bad=False):
    """The energy release in fission, in eV; tabs: the IFC of the tables."""
    v = [1.7e8, 1.e6, 4.8e6, 7.e4, 7.4e3, 1.e3, 7.3e6, 5.e5, 6.3e6, 5.e4, 6.5e6, 5.e4, 8.8e6, 5.e4, 2.02e8, 1.e5, 1.93e8, 1.e5]
    c = v + [w * .1 ** (7 * k) for k in range(1, nply + 1) for w in v]
    r = [(0, 1 if tabs else 0, 0, len(tabs)), lst(0., 0., 2 if bad else 0, nply, c, 9 * (nply + 1))]
    return (1, 458, r + [tab1(0., 0., 1, i, [(1.e-5, v[2 * i - 2]), (1.e6, v[2 * i - 2] * 1.01), (etab, v[2 * i - 2] * .9)]) for i in tabs])


def synthetic(case):
    M = gt.MAT

    def syn(name, text, opts="AB"):
        for o in opts:
            case("syn_%s_%s" % (name, o), M, deck(o, M), text)

    def n2n(name, recs, law=1, lct=2, opts="A", mt=16, zap=1., awp=1., **kw):
        syn("f6_" + name, gt.make((1, 2, mt), [gt.f4(2), gt.one(mt, law, recs, zap, awp, lct, **kw)]), opts)

    # File 6: each LANG and LEP, laboratory and centre of mass, discrete lines
    for lct in (1, 2, 3):
        for lang, na in ((1, 0), (1, 3), (1, 12), (2, 1), (2, 2), (11, 6), (12, 6), (13, 8), (14, 6), (15, 6)):
            for lep in (1, 2):
                if lang > 10 and lep == 2 and lct > 1:  # NJOY2016 reads past the record
                    continue
                n2n("lct%d_%d_%d_%d" % (lct, lang, na, lep), gt.law1(16, lang, lep, na=na), lct=lct)
        for lang, na, nd in ((1, 0, 1), (1, 2, 3), (2, 1, 2), (2, 2, 2), (12, 6, 2)):
            for d in (True, False):
                if d and lang == 1 and lct > 1:  # NJOY2016 reads memory that is not set
                    continue
                n2n("lct%d_%s%d_%d_%d" % (lct, "only" if d else "disc", lang, na, nd),
                    gt.law1(16, lang, 1, na=na, nd=nd, all_disc=d), lct=lct)
    for lep in (3, 4, 5):
        n2n("lep%d" % lep, gt.law1(16, 1, lep, low=1.))
    for lang, na in ((1, 2), (1, 12), (2, 1), (2, 2), (12, 6)):
        if lang < 3:  # (NJOY2016 reads past the record)
            n2n("low%d_%d" % (lang, na), gt.law1(16, lang, na=na, low=1.e5))
        n2n("vert%d_%d" % (lang, na), gt.law1(16, lang, na=na, low=1.e5, vert=0))
        n2n("p%d_%d" % (lang, na), gt.law1(28, lang, na=na), mt=28, zap=1001., awp=.99862)
    for inter in (1, 3, 12, 13, 15, 22, 23):
        n2n("int%d" % inter, gt.law1(16, 1, inter=inter), lct=1)
        n2n("intcm%d" % inter, gt.law1(16, 2, na=1, inter=inter))
    n2n("long", gt.law1(16, 1, nep=60, ne=6), dup=120)
    n2n("lang3", gt.law1(16, 3))
    for n in (3, 4, 5, 6):
        n2n("law6_%d" % n, [cont(float(n), 0., 0, 0, 0, n)], law=6)
    for dup in (1, 60):
        n2n("law7_%d" % dup, gt.law7(16, dup=dup), law=7, lct=1)
    sub = lambda mt, zap, awp, law, recs, **kw: [gt.prod(zap, awp, law, mt, **kw)] + recs
    syn("f6_all", gt.make((1, 2, 28), [gt.f4(2), gt.f6(28, [
        sub(28, 1., 1., 1, gt.law1(28, 1)), sub(28, 1001., .99862, 1, gt.law1(28, 2, na=1)),
        sub(28, 25055., 54.47, 1, gt.law1(28, 1, na=0, emax=.05)),
        sub(28, 0., 0., 1, gt.law1(28, 1, 1, na=0, nd=3, disc=(5.e6, 2.e6, -1.e6)))])]), "ABCD")
    for name, recs in (("leg", gt.law2(51)), ("t12", gt.law2(51, 12, 5)), ("t14", gt.law2(51, 14, 5)), ("iso", gt.law2(51, zero=True)),
                       ("int1", gt.law2(51, inter=1)), ("long", gt.law2(51, 12, 60))):
        syn("f6_two_" + name, gt.make((1, 2, 51), [gt.f4(2), gt.f6(51, [
            sub(51, 1., 1., 2, recs), sub(51, gt.ZA, gt.AWR, 4, []),
            sub(51, 0., 0., 1, gt.law1(51, 1, 1, na=0, nd=1, all_disc=True, disc=(8.e5,)))])]))
    # File 4
    lf9 = tab1(0., 0., 0, 0, [(1.e-5, 1.e6), (2.e7, 2.e6)])
    for name, kw in (("ltt1", {}), ("ltt2", dict(ltt=2)), ("ltt3", dict(ltt=3)), ("lvt", dict(lvt=1)), ("iso", dict(li=1, ltt=0)),
                     ("int1", dict(inter=1)), ("int5", dict(inter=5)), ("ints", dict(inter=[(2, 1), (5, 3)])), ("two", dict(ne=2, nl=1)),
                     ("nl40", dict(nl=40))):
        syn("f4_" + name, gt.make((1, 2, 51, 91, 102, 103), [gt.f4(2, **kw), gt.f4(51, **kw), gt.f4(91, li=1, ltt=0), mf5(91, 9, lf9)]))
    syn("f4_lab", gt.make((1, 2, 51), [gt.f4(2), gt.f4(51, lct=1)]))
    syn("f4_lab2", gt.make((1, 2, 51), [gt.f4(2, lct=1), gt.f4(51)]))
    syn("f4_none", gt.make((1, 2, 16, 51, 91), [gt.f4(2), gt.f4(91, li=1, ltt=0), mf5(91, 9, lf9)]))
    # File 5
    tm = tab1(0., 0., 0, 0, [(1.e-5, 1.e6), (1.e6, 1.1e6), (2.e7, 1.6e6)])
    chi = lambda e, inter: tab1(0., e, 0, 0, [(1.e-5, 1.e-9), (1.e3, 1.e-8), (1.e6, 3.e-7), (3.e6, 1.e-7), (1.5e7, 1.e-10)], inter)
    fis = {"12": (12, tab1(1.029979e6, 5.467297e5, 0, 0, [(1.e-5, 1.3652e6), (1.e6, 1.3843e6), (2.e7, 1.6912e6)])),
           "7": (7, tm), "9": (9, tm), "11": (11, tm, tab1(0., 0., 0, 0, [(1.e-5, 2.e-6), (2.e7, 3.e-6)])),
           "5": (5, tm, tab1(0., 0., 0, 0, [(0., 0.), (1., .4), (3., .2), (10., 0.)]))}
    for k in range(1, 6):
        fis["1_%d" % k] = (1, tab2(0., 0., 0, 0, 3, 2)) + tuple(chi(e, k) for e in (1.e-5, 1.e6, 2.e7))
    nu = [(1, m, [(0, 2, 0, 0), tab1(0., 0., 0, 0, [(1.e-5, 2.4), (2.e7, 5.)])]) for m in (452, 456)]
    f4 = [gt.f4(2), gt.f4(18, li=1, ltt=0)]
    nd = (1, 455, [(0, 2, 0, 0), lst(0., 0., 0, 0, [.01, .1, 1., 1.5, 2., 3.]), tab1(0., 0., 0, 0, [(1.e-5, .02), (2.e7, .01)])])
    for name, (lf, *recs) in fis.items():
        for nk in (1, 2):
            syn("f5_lf%s_nk%d" % (name, nk), gt.make((1, 2, 18, 102), nu + f4 + [mf5(18, lf, *recs, nk=nk)]), "AB" if nk == 1 else "D")
        if lf != 12:
            syn("f5_n2n_lf" + name, gt.make((1, 2, 16), [gt.f4(2), gt.f4(16, li=1, ltt=0), mf5(16, lf, *recs)]), "AC")
    # MT458
    F = f4 + [mf5(18, *fis["11"])]
    for name, kw in (("n0", {}), ("n1", dict(nply=1)), ("n2", dict(nply=2)), ("n3", dict(nply=3)), ("t1", dict(tabs=(1,))), ("t2", dict(tabs=(2,))),
                     ("t4", dict(tabs=(4,))), ("t356", dict(tabs=(3, 5, 6))), ("tall", dict(tabs=(1, 2, 3, 4, 5, 6))),
                     ("low", dict(tabs=(1, 2), etab=1.e7))):
        for nmt in ((452,), (452, 455, 456)):
            syn("458_%s_%d" % (name, len(nmt)), gt.make((1, 2, 18, 102), [x for x in nu + [nd] if x[1] in nmt] + [mt458(**kw)] + F), "AB")
    syn("452_poly", gt.make((1, 2, 18, 102), [(1, 452, [(0, 1, 0, 0), lst(0., 0., 0, 0, [2.4, 1.e-7])]), mt458()] + F))
    # fission in File 6
    syn("f6_fis", gt.make((1, 2, 18), nu + [gt.f4(2), gt.one(18, 1, gt.law1(18))]))
    # photons
    eg = [6.e6, 3.e6, 1.e6]
    for mf in (12, 13):
        for name, secs, mt in (("disc", [gt.f12(102, eg, mf), gt.f14(102, eg, li=1)], 102),
                               ("prim", [gt.f12(102, eg, mf, lps=[2, 1, 0]), gt.f14(102, eg, li=1)], 102),
                               ("cont", [gt.f12(102, eg, mf, cont_=True), gt.f14(102, eg + [0.], li=1), gt.f15(102)], 102),
                               ("long", [gt.f12(102, [], mf, cont_=True), gt.f14(102, [0.], li=1), gt.f15(102, dup=60)], 102),
                               ("inel", [gt.f4(51), gt.f12(51, eg[2:], mf), gt.f14(51, eg[2:], 1)], 51),
                               ("gap", [gt.f4(51), gt.f4(53), gt.f12(51, eg[2:], mf), gt.f14(51, eg[2:], 1),
                                        gt.f12(53, eg[2:], mf), gt.f14(53, eg[2:], 1)], 53)):
            mts = (1, 2, 51, 53) if name == "gap" else (1, 2, mt)
            syn("ph%d_%s" % (mf, name), gt.make(mts, [gt.f4(2)] + secs), "ABD")


def main():
    njoy, corpus = sys.argv[1], sys.argv[2]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    opts = "ABCDE"
    n = 0
    for k, (f, mat) in enumerate(MATERIALS):
        for o in (opts[k % 5], opts[(k + 2) % 5]):
            name = "%s_%s" % (f.split("-ENDF")[0].split(".endf")[0].replace(".", "_"), o)
            d = os.path.join(corpus, name)
            if os.path.exists(d):
                sys.exit("%s exists (nothing is deleted)" % d)
            os.makedirs(os.path.join(d, "tapes"))
            os.symlink(os.path.join(res, f), os.path.join(d, "tapes", "tape20"))
            with open(os.path.join(d, "pre.input"), "w") as fo:
                fo.write("reconr\n 20 21/\n 'heatr variant'/\n %d 0/\n .01/\n 0/\nstop\n" % mat)
            with open(os.path.join(d, "run.input"), "w") as fo:
                fo.write(deck(o, mat) + "stop\n")
            n += 1

    def case(name, mat, run_in, text):
        nonlocal n
        d = os.path.join(corpus, name)
        if os.path.exists(d):
            sys.exit("%s exists (nothing is deleted)" % d)
        os.makedirs(os.path.join(d, "tapes"))
        for f, t in (("tapes/tape20", text), ("run.input", run_in + "stop\n"),
                     ("pre.input", "reconr\n 20 21/\n 'heatr variant'/\n %d 0/\n .02/\n 0/\nstop\n" % mat)):
            with open(os.path.join(d, f), "w") as fo:
                fo.write(t)
        n += 1

    synthetic(case)
    print("variants:", n)


if __name__ == "__main__":
    main()
