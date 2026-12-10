#!/usr/bin/env python3
"""Make extra COVR cases.

pre.input makes the PENDF tape (MODER, RECONR, BROADR), sometimes the
GENDF tape (GROUPR), and the covariance tape (ERRORR), by the Fortran;
run.input is COVR alone (sometimes two COVR runs).

  plt_*    plot option: icolor 0, 1 and 2 (card 2'), epmin, irelco=0,
           noleg, nstart, ndiv, negative mt/mat1/mt1, mat1 not equal to
           mat, a binary input tape, two COVR runs in one deck (the
           saved tlev), large group counts
  mf_*     MF31 (nubar), MF34 (angular distributions), MF35 (fission
           spectra) and MF40 tapes, plot and library options
  lib_*    library option: matype 3 and 4, 1 and more cases, group
           counts for each ncf, a matrix of more than one page, a
           first matrix that is null (hlibid not set), nout < 0
  err_*    error exits

Usage: make_variants_covr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys

H2 = ("n-001_H_002-ENDF8.0.endf", 128)
FE56 = ("n-026_Fe_056-JEFF3.3.endf", 2631)
PU240 = ("n-094_Pu_240-ENDF8.0.endf", 9440)
HF177 = ("n-072_Hf_177-TENDL2021.endf", 7234)


def pre(mat, ign=3, mfcov=33, gendf=None, ascii=True, c7=None):
    """moder + reconr + broadr (tape -23), with gendf=lists groupr onto
    tape -24, and errorr onto tape 25 (ASCII) or -25 (binary)."""
    s = "moder\n 20 -21/\n"
    s += "reconr\n -21 -22/\n 'pendf'/\n %d 0/\n .01/\n 0/\n" % mat
    s += "broadr\n -21 -22 -23/\n %d 1 0 0 0./\n .01/\n 300./\n 0/\n" % mat
    out = 25 if ascii else -25
    c7 = c7 or "0 %d" % mfcov
    if gendf:
        s += "groupr\n -21 -23 0 -24/\n %d %d 0 6 1 1 1 1/\n 'gendf'/\n 300./\n 1.e10/\n" % (
            mat, ign)
        s += gendf + " 0/\n 0/\n"
        s += "errorr\n -21 0 -24 %d/\n %d %d 6 1 1/\n 1 300./\n %s/\n" % (out, mat, ign, c7)
    else:
        s += "errorr\n -21 -23 0 %d/\n %d %d 6 1 1/\n 0 300./\n %s/\n" % (out, mat, ign, c7)
    return s


def plot(units, cards):
    """A plot-option COVR deck: card 1, then cards 2..4 as given."""
    return "covr\n %s/\n" % units + "".join(" %s/\n" % c for c in cards)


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

    # plot option, H-2 MF33 in 30 groups
    f, m = H2
    P = pre(m)
    M = "%d" % m
    case("plt_icolor0", f, P, plot("25 0 35", ["0", "", "", M]))
    case("plt_icolor1", f, P, plot("25 0 35", ["1", "", "", M]))
    case("plt_icolor2", f, P, plot("25 0 35", ["2", "6 .001 .1 .2 .3 .6 1.", "", "", M]))
    case("plt_icolor2_n4", f, P, plot("25 0 35", ["2", "4 .05 .3 .7 1.", "", "", M]))
    case("plt_icolor2_n9", f, P, plot("25 0 35", ["2", "9 .01 .02 .05 .1 .2 .3 .5 .8 1.", "",
                                                  "", M]))
    case("plt_icolor2_reset", f, P, plot("25 0 35", ["2", "3 .1 .5 .9", "", "", M]))
    case("plt_epmin", f, P, plot("25 0 35", ["1", "1.e5", "", M]))
    case("plt_epmin_hi", f, P, plot("25 0 35", ["1", "1.e9", "", M]))
    case("plt_irelco0", f, P, plot("25 0 35", ["1", "", "0", M]))
    pairs = ["%d 1 %d 1" % (m, m), "%d 1 %d 2" % (m, m), "%d 2 %d 2" % (m, m),
             "%d 102 %d 102" % (m, m)]
    case("plt_noleg_m1", f, P, plot("25 0 35", ["1", "", "1 4 -1", *pairs]))
    case("plt_noleg1", f, P, plot("25 0 35", ["1", "", "1 4 1", *pairs]))
    case("plt_nstart0", f, P, plot("25 0 35", ["1", "", "1 4 0 0", *pairs]))
    case("plt_nstart7", f, P, plot("25 0 35", ["0", "", "1 4 0 7", *pairs]))
    case("plt_ndiv2", f, P, plot("25 0 35", ["0", "", "1 1 0 1 2", M]))
    case("plt_ndiv3_color", f, P, plot("25 0 35", ["1", "", "1 1 0 1 3", M]))
    case("plt_ndiv0", f, P, plot("25 0 35", ["1", "", "1 1 0 1 0", M]))
    case("plt_negmt", f, P, plot("25 0 35", ["1", "", "", "%d -2" % m]))
    case("plt_negmt3", f, P, plot("25 0 35", ["1", "", "", "%d -2 -16 -102" % m]))
    case("plt_mat1", f, P, plot("25 0 35", ["1", "", "", "%d 2 9999 2" % m]))
    case("plt_noplot", f, P, plot("25 0 0", ["1", "", "", M]))
    case("plt_binary", f, pre(m, ascii=False), plot("-25 0 35", ["1", "", "", M]))
    case("plt_two", f, P, plot("25 0 35", ["2", "4 .05 .3 .7 1.", "", "", M])
         + plot("25 0 36", ["1", "", "", M]))
    for ign in (7, 10):
        case("plt_ign%d" % ign, f, pre(m, ign=ign), plot("25 0 35", ["1", "", "", M]))

    # other covariance files
    f, m = PU240
    PN = pre(m, mfcov=31, gendf=" 3/\n 3 452/\n 3 455/\n 3 456/\n")
    PS = pre(m, mfcov=35, gendf=" 3/\n 6 18/\n")
    case("mf_31_plot", f, PN, plot("25 0 35", ["1", "", "", "%d" % m]))
    case("mf_31_lib", f, PN, "covr\n 25 26/\n 3/\n 'pu240'/\n 'nubar'/\n %d/\n" % m)
    case("mf_35_plot", f, PS, plot("25 0 35", ["1", "1.e3", "", "%d" % m]))
    case("mf_35_lib4", f, PS, "covr\n 25 26/\n 4/\n 'pu240'/\n 'spectra'/\n %d/\n" % m)
    f, m = FE56
    PA = pre(m, mfcov=34, gendf=" 3/\n 3 251/\n", c7="0 34 1 1 1")
    case("mf_34_plot", f, PA, plot("25 0 35", ["1", "", "", "%d" % m]))
    case("mf_34_lib", f, PA, "covr\n 25 26/\n 3/\n 'fe56'/\n 'mubar'/\n %d/\n" % m)
    f, m = HF177
    PP = pre(m, mfcov=40, gendf=" 3/\n 10/\n")
    case("mf_40_plot", f, PP, plot("25 0 35", ["1", "", "", "%d" % m]))

    # library option, H-2
    f, m = H2
    for ign, mat in ((3, 3), (3, 4), (7, 3), (10, 4)):
        case("lib_ign%d_m%d" % (ign, mat), f, pre(m, ign=ign),
             "covr\n 25 26/\n %d/\n 'h2'/\n 'deuterium'/\n %d/\n" % (mat, m))
    case("lib_pairs", f, P, "covr\n 25 26/\n 4 4/\n 'h2'/\n 'four pairs'/\n%s"
         % "".join(" %s/\n" % p for p in pairs))
    # the first pair (mt 1, mt 2) is null: hlibid is written before it is set
    case("lib_null_first", f, P, "covr\n 25 26/\n 4 2/\n 'h2'/\n 'null first'/\n"
         " %d 1 %d 2/\n %d 2 %d 2/\n" % (m, m, m, m))
    case("lib_defaults", f, P, "covr\n 25 26/\n /\n 'h2'/\n /\n %d/\n" % m)
    case("lib_matype9", f, P, "covr\n 25 26/\n 9 0/\n 'h2'/\n 'matype 9'/\n %d/\n" % m)
    case("lib_noutneg", f, P, "covr\n 25 -26/\n 3/\n 'h2'/\n 'nout < 0'/\n %d/\n" % m)
    case("lib_binary", f, pre(m, ascii=False), "covr\n -25 26/\n 3/\n 'h2'/\n 'binary'/\n %d/\n" % m)

    # error exits
    case("err_tape", f, P, plot("-23 0 35", ["1", "", "", M]))
    case("err_nlev", f, P, plot("25 0 35", ["2", "10 .01 .02 .05 .1 .2 .3 .5 .8 .9 1.", "", "",
                                            M]))
    case("err_tlev", f, P, plot("25 0 35", ["2", "4 .1 .3 .2 1.", "", "", M]))
    case("err_ncase", f, P, plot("25 0 35", ["1", "", "1 999", M]))
    case("err_ncase_lib", f, P, "covr\n 25 26/\n 3 999/\n 'h2'/\n 'too many'/\n %d/\n" % m)
    case("err_mat", f, P, plot("25 0 35", ["1", "", "", "9999"]))

    print("%d cases" % n)


if __name__ == "__main__":
    main()
