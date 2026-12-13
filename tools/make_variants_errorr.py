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
  err_*    error exits

Usage: make_variants_errorr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_lcomp1  # noqa: E402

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
