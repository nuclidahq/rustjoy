#!/usr/bin/env python3
"""Make extra ACER cases.

The corpus of the NJOY2016 tests (build_corpus.py --module acer) has no
dosimetry, no binary input ACE file and no MCNPX format, and only a few
of the options of each card. These cases cover the rest:

  d_*      dosimetry (iopt=3): type 1 and 2, MCNPX, a PENDF tape, no
           temperature, the fix path (text and binary)
  e_*      input errors and options of cards 2 to 7 (iopt, iopp,
           ismooth, izaopt, newfor, the (iz,aw) list)
  p_*      photoatomic (iopt=4): binary, MCNPX, no relaxation tape, old
           ENDF format (gam23 + gam27), hydrogen, a wrong MAT, the four
           fluorescence branches (the U data with a new MAT), the fix
           path; p_t* fix the thermal ACE files of the corpus
  t_*      thermal (iopt=2): binary, MCNPX, emax reset, no print, no
           output, the fix path
  g_*      photonuclear (iopt=5): MCNPX, type 2, nxtra, the fix path
  f_*      fast data (iopt=1): the GENDF photon path of test 7, iopp=0,
           newfor=0, thinning, URR tables with no purr data, MF5 LF=12
           (Madland-Nix, made from the Pu-241 MF5 LF=7 section), nubar
           that is not linear, Legendre angles with newfor=0, He-3 and
           H-1, proton and deuteron projectiles with recoils; these
           also make a check run and its plot
  m_*      fast data from the tapes of the syn_* cases of
           make_variants_heatr.py: Files 4, 5, 6 and 12 to 15 in forms that
           the evaluations do not have; then a check run

A case that fixes a binary ACE file links fort.N to tapeN: the Fortran
reads the zaid from unit N with no openz, so gfortran opens fort.N.

Usage: make_variants_acer.py NJOY2016_DIR ACER_CORPUS_DIR OUT_DIR

ACER_CORPUS_DIR is the corpus of build_corpus.py --module acer; the p_t*
and t_* cases take the pre.input and the tapes of its thermal cases.
OUT_DIR must not exist yet.
"""
import os
import sys

from make_variants_heatr import synthetic

FE = "n-026_Fe_000-IRDFF-II.endf"      # examples/endf
B10 = "n-005_B_010-ENDF8.0.endf"       # examples/endf
UPA = "photoat-092_U_000-ENDF8.0.endf"
URX = "atrelax-092_U_000-ENDF8.0.endf"
HPA = "photoat-001_H_000-ENDF8.0.endf"
PU241 = "n-094_Pu_241-ENDF8.0.endf"
SN119 = "n-050_Sn_119-ENDF8.0.endf"
H1B6 = "n-001_H_001-ENDF8.0-Beta6.endf"
HE3 = "n-002_He_003-ENDF8.0.endf"      # examples/endf
SI32 = "n-014_Si_032-ENDF8.0.endf"     # examples/endf
PC13 = "p-006_C_013-ENDF8.0.endf"      # examples/endf
DLI6 = "d-003_Li_006-ENDF8.0.endf"     # examples/endf


def main():
    njoy, corpus, out = sys.argv[1:4]
    res = os.path.join(os.path.abspath(njoy), "tests", "resources")
    ex = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "endf")
    ex = os.path.abspath(ex)
    corpus = os.path.abspath(corpus)
    if os.path.exists(out):
        sys.exit("%s exists; give a new directory" % out)
    os.makedirs(out)
    n = 0

    def src(name):
        p = os.path.join(res, name)
        return p if os.path.exists(p) else os.path.join(ex, name)

    def case(name, tapes, pre, run):
        """tapes: {tape: path | ('text', str) | ('link', target)}"""
        nonlocal n
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, "tapes"))
        for t, s in tapes.items():
            p = os.path.join(d, "tapes", t)
            if isinstance(s, tuple) and s[0] == "text":
                with open(p, "w") as f:
                    f.write(s[1])
            elif isinstance(s, tuple):
                os.symlink(s[1], p)
            else:
                os.symlink(s, p)
        with open(os.path.join(d, "pre.input"), "w") as f:
            f.write(pre + "stop\n")
        with open(os.path.join(d, "run.input"), "w") as f:
            f.write(run + "stop\n")
        n += 1

    def newmat(name, old, new):
        """the tape with the MAT field changed from old to new"""
        s = open(src(name)).read().splitlines(True)
        return ("text", "".join(l[:66] + new + l[70:] if l[66:70] == old else l for l in s))

    def base(c, with_run):
        """pre.input (and run.input) and the tapes of a corpus case"""
        d = os.path.join(corpus, c)
        pre = open(os.path.join(d, "pre.input")).read()
        if with_run:
            pre += open(os.path.join(d, "run.input")).read()
        pre = "".join(l for l in pre.splitlines(True) if l.strip() != "stop")
        tapes = {t: os.readlink(os.path.join(d, "tapes", t)) for t in os.listdir(os.path.join(d, "tapes"))}
        return pre, tapes

    def nace(c):
        """the ACE unit of the run.input of a corpus case"""
        w = open(os.path.join(corpus, c, "run.input")).read().split("\n")[1].split()
        return abs(int(w[3]))

    # ------------------------------------------------------------------
    # dosimetry
    fe = {"tape20": src(FE)}
    m20 = "moder\n 20 21/\n"
    case("d_b10", {"tape20": src(B10)},
         "moder\n 20 -21/\nreconr\n -21 -22/\n 'b-10'/\n 525 0/\n .01/\n 0/\n",
         "acer\n 0 -22 0 31 32/\n 3 1 1 .01/\n 'b-10 pendf as dosimetry'/\n 525 0./\n")
    case("d_fe_bin", fe, "moder\n 20 -21/\n",
         "acer\n 0 -21 0 31 32/\n -3 1 1 .123 2/\n 'irdff fe dosimetry, mcnpx'/\n"
         " 26000 55.8 26054 53.9/\n 2600 293.6/\n")
    case("d_fe_t1", fe, m20, "acer\n 0 21 0 31 32/\n 3 1 1 .10/\n 'irdff fe dosimetry'/\n 2600 293.6/\n")
    case("d_fe_t2", fe, m20, "acer\n 0 21 0 31 32/\n 3 0 2 .20/\n 'irdff fe dosimetry'/\n 2600 293.6/\n")
    case("d_notemp", fe, m20, "acer\n 0 21 0 31 32/\n 3 1 1 .10/\n 'irdff fe dosimetry'/\n 2600 300./\n")
    case("d_iopt9", fe, m20, "acer\n 0 21 0 31 32/\n 9/\n 'x'/\n")
    case("d_fix1", fe,
         m20 + "acer\n 0 21 0 31 32/\n 3 0 1 .10 1/\n 'irdff fe dosimetry'/\n 1001 0.99917/\n 2600 293.6/\n",
         "acer\n 0 31 0 41 42/\n 7 1 1 .35 2/\n 'changed comment'/\n 9 9. 8 8./\n")
    dfe = "acer\n 0 21 0 31 32/\n 3 0 1 .10/\n 'irdff fe dosimetry'/\n 2600 293.6/\n"
    case("d_fix2", fe, m20 + dfe, "acer\n 0 31 0 41 42/\n 7 0 1 -1/\n /\n")
    case("d_fix3", {"tape20": src(FE)},
         "acer\n  0 20 0 31 32/\n 3 0 1 .10/\n 'irdff fe dosimetry'/\n 2600 293.6/\n",
         "acer\n 0 31 0 41 42/\n 7 1 1 -1/\n /\n")
    dbin = m20 + "acer\n 0 21 0 31 32/\n 3 0 2 .20/\n 'irdff fe dosimetry'/\n 2600 293.6/\n"
    fe31 = dict(fe, **{"fort.31": ("link", "tape31")})
    case("d_fix2b", fe31, dbin, "acer\n 0 31 0 41 42/\n 8 1 1 .40 1/\n 'binary fix'/\n 1001 1.0/\n")
    case("d_fix2c", fe31, dbin, "acer\n 0 31 0 41 42/\n 8 1 1 -1/\n /\n")

    # ------------------------------------------------------------------
    # input errors and options
    def e(name, run, pre=m20):
        case("e_" + name, fe, pre, "acer\n" + run)

    e("iopp", " 20 21 0 31 32/\n 1 1 1 .1/\n 'x'/\n 2600/\n 1 3/\n /\n")
    e("iopt0", " 20 21 0 31 32/\n /\n 'x'/\n")
    e("iopt8", " 0 31 0 41 42/\n 8 1 1 .35/\n 'changed comment'/\n",
      m20 + "acer\n 0 21 0 31 32/\n 3 0 2 .10/\n 'irdff fe dosimetry'/\n 2600 293.6/\n")
    e("ismooth", " 20 21 0 31 32/\n -1 1 1 .1/\n 'x'/\n 2600/\n 0 0 7/\n /\n")
    e("izaopt", " 20 21 0 31 32/\n 1 1 1 .1 0 2/\n 'x'/\n 2600/\n 0 0 0/\n 1. 2. 3/\n")
    e("izn", " 20 21 0 31 32/\n 2 1 1 .1/\n 'x'/\n 2600 296. 'abcdefgh' 4/\n 1001 -8016 0 0/\n")
    e("izn0", " 20 21 0 31 32/\n 2 1 1 .1/\n 'x'/\n 2600 296. 'a' 2/\n 0 0/\n")
    e("newfor", " 20 21 0 31 32/\n 1 1 1 .1/\n 'x'/\n 2600 293.6/\n 2/\n /\n")
    e("nza", " 20 21 0 31 32/\n 2 1 1 .1/\n 'x'/\n 2600 296. 'abc' 17/\n")

    # ------------------------------------------------------------------
    # photoatomic
    u = {"tape20": src(UPA), "tape21": src(URX)}
    upa = "acer\n 20 21 0 31 32/\n 4 0 1 .31/\n 'u photoatomic'/\n 9200/\n"
    case("p_bin", u, "", "acer\n 20 21 0 31 32/\n 4 1 2 .31/\n 'u binary'/\n 9200/\n")
    case("p_deck", u, "", upa + "acer\n 0 31 0 41 42/\n 7 1 1 -1/\n /\n")
    case("p_emat2", u, "", "acer\n 20 21 0 31 32/\n 4 1 1 .12/\n 'missing mat'/\n 9300/\n")
    case("p_fix1", u, upa, "acer\n 0 31 0 41 42/\n 7 1 1 .50 2/\n 'new comment'/\n 92235 235.0 8016 16.0/\n")
    case("p_fix1b", u, upa, "acer\n 0 31 0 41 42/\n 7 1 1 -1/\n /\n")
    case("p_fix1c", u, upa, "acer\n 0 31 0 0 42/\n 7 1 1 -1/\n /\n")
    case("p_fix2", u, "acer\n 20 21 0 31 32/\n 4 0 2 .31/\n 'u binary'/\n 9200/\n",
         "acer\n 0 31 0 41 42/\n 8 1 1 .40/\n /\n")
    ubin = "acer\n 20 21 0 31 32/\n 4 0 2 .31/\n 'u binary'/\n 9200/\n"
    u31 = dict(u, **{"fort.31": ("link", "tape31")})
    case("p_fix2b", u31, ubin, "acer\n 0 31 0 41 42/\n 8 1 1 .40 1/\n 'binary fix'/\n 1001 1.0/\n")
    case("p_fix2c", u31, ubin, "acer\n 0 31 0 41 42/\n 8 1 1 -1/\n /\n")
    case("p_h", {"tape20": src(HPA), "tape21": src(URX)}, "",
         "acer\n 20 21 0 31 32/\n 4 1 1 .12/\n 'hydrogen'/\n 100/\n")
    case("p_mcnpx", u, "", "acer\n 20 21 0 31 32/\n -4 1 1 .31/\n 'u mcnpx'/\n 9200/\n")
    case("p_mcnpxfix", u, "acer\n 20 21 0 31 32/\n -4 0 1 .31/\n 'u mcnpx'/\n 9200/\n",
         "acer\n 0 31 0 41 42/\n -7 1 1 .40/\n /\n")
    case("p_nolax", {"tape20": src(UPA)}, "",
         "acer\n 20 0 0 31 32/\n 4 1 1 .31/\n 'u no relaxation'/\n 9200/\n")
    for m in ("1100", "1500", "2600", "3300"):
        case("p_z" + m, {"tape20": newmat(UPA, "9200", m), "tape21": newmat(URX, "9200", m)}, "",
             "acer\n 20 21 0 31 32/\n 4 1 1 .12/\n 'mat %s'/\n %s/\n" % (m, m))
    case("p_emat", {"tape20": newmat(UPA, "9200", "1500"), "tape21": newmat(URX, "9200", "2600")}, "",
         "acer\n 20 21 0 31 32/\n 4 1 1 .12/\n 'wrong relaxation mat'/\n 1500/\n")
    # old format: MAT 26 of gam23 (MF23) and gam27 (MF27) on one tape
    g23 = open(src("gam23")).read().splitlines(True)
    a = [l for l in g23 if l[66:70] == "  26"]
    b = [l for l in open(src("gam27")) if l[66:70] == "  26" and l[70:72] == "27"]
    gam26 = [g23[0]] + a + b + [a[-1], " " * 69 + "0 0  0    0\n", " " * 68 + "-1 0  0    0\n"]
    case("p_old", {"tape20": ("text", "".join(gam26))}, "",
         "acer\n 20 0 0 31 32/\n 4 1 1 .01/\n 'old format fe'/\n 26/\n")

    # ------------------------------------------------------------------
    # thermal: fix the ACE files of the corpus cases, and new runs on the
    # tapes of case 25_1 (H in H2O)
    for c in ("25_3", "49_1", "67_1", "69_1", "70_1", "74_1"):
        pre, tapes = base(c, True)
        case("p_t" + c.replace("_", ""), tapes, pre,
             "acer\n 0 %d 93 91 92/\n 7 1 1 .30 0/\n /\n" % nace(c))
    pre, tapes = base("25_1", False)
    t = "acer\n -30 -50 0 70 75/\n"
    case("t_bin", tapes, pre, t + " 2 1 2 .10 1/\n 'binary'/\n 1001 0.9991673/\n"
         " 125 300 'lwtr'/\n 1001/\n 222 20 0 0 1 10. 0/\n")
    case("t_emax", tapes, pre, t + " 2 1 1 .10 0/\n 'emax reset'/\n 125 300 'lwtr'/\n 1001/\n"
         " 222 16 0 0 1 1000. 1/\n")
    case("t_mcnpx", tapes, pre, t + " -2 1 1 .10 0/\n 'mcnpx'/\n 125 500 'lwtr' 2/\n 1001 8016/\n"
         " 222 20 0 0 2 10. 2/\n")
    case("t_none", tapes, pre, "acer\n -30 -50 0 0 75/\n 2 0 1 .10 0/\n 'nothing'/\n"
         " 125 400 'h2o'/\n 1001/\n 222 20 0 0 1 5. 0/\n")
    case("t_noprt", tapes, pre, t + " 2 0 1 .10 0/\n 'no print'/\n 125 400 'h2o'/\n 1001/\n"
         " 222 20 0 0 1 5. 0/\n")
    case("t_fixb", tapes, pre + t + " 2 0 2 .10 0/\n 'binary'/\n 125 300 'lwtr'/\n 1001/\n"
         " 222 20 0 0 1 10. 0/\n", "acer\n 0 70 80 71 76/\n 8 1 2 .25 0/\n /\n")
    case("t_fixm", tapes, pre + t + " -2 0 1 .10 0/\n 'mcnpx'/\n 125 300 'lwtr'/\n 1001/\n"
         " 222 20 0 0 1 10. 2/\n", "acer\n 0 70 80 71 76/\n -7 1 1 .25 0/\n /\n")
    pre, tapes = base("25_1", True)
    case("t_fix1", tapes, pre, "acer\n 0 70 80 71 76/\n 7 1 1 .20 0/\n /\n")
    case("t_fix2", tapes, pre, "acer\n 0 70 80 0 76/\n 7 0 1 -1 1/\n 'new comment'/\n 1001 0.999/\n")

    # ------------------------------------------------------------------
    # photonuclear
    def rec(mat, name):
        return "moder\n20 -30\nreconr\n-30 -21/\n'%s'/\n%d /\n0.001 /\n0/\n" % (name, mat)

    def g(name, f, mat, label, pre_acer, run):
        r = rec(mat, label)
        if pre_acer:
            case("g_" + name, {"tape20": src(f)}, r + pre_acer, run)
        else:
            case("g_" + name, {"tape20": src(f)}, "", r + run)

    g("fx0", "g-027_Co_59-IAEA.endf", 2725, "Co59",
      "acer\n-30 -21 0 31 32/\n5 0 1 .31/\n'Co'/\n2725/\n",
      "acer\n0 31 0 34 35\n7 0 1 .66 1/\n'Co check nxtra'/\n27059 58.4/\n")
    g("fx1", "g-088_Ra226-tendl2019.endf", 8834, "Ra226",
      "acer\n-30 -21 0 31 32/\n5 0 1 .31/\n'Ra'/\n8834/\n",
      "acer\n0 31 33 34 35\n7 1 1 .31/\n'Ra check'/\n")
    g("mx5", "g-092_U_235-ENDF8.0.endf", 9228, "U235", "",
      "acer\n-30 -21 0 31 32/\n-5 1 1 .77/\n'U235 mcnpx'/\n9228/\n")
    g("mx7", "g-083_Bi_209-ENDF8.0.endf", 8325, "Bi209",
      "acer\n-30 -21 0 31 32/\n-5 0 1 .31/\n'Bi mcnpx'/\n8325/\n",
      "acer\n0 31 33 34 35\n-7 1 1 .55/\n'Bi mcnpx check'/\n")
    g("nx5", "g-002-He-3-IAEA.endf", 225, "He3", "",
      "acer\n-30 -21 0 31 32/\n5 1 1 .02 2/\n'He3 nxtra'/\n2003 2.99 1001 0.9991/\n225/\n")
    g("t2", "g-094-Pu-239-IAEA.endf", 9437, "Pu239", "",
      "acer\n-30 -21 0 31 32/\n5 1 2 .33/\n'Pu type 2'/\n9437/\n")
    g("t2fix", "g-002-He-3-IAEA.endf", 225, "He3",
      "acer\n-30 -21 0 31 32/\n5 0 2 .41/\n'He3 type 2'/\n225/\n",
      "acer\n0 31 33 34 35\n8 1 2 -1/\n'He3 type 2 check'/\n")

    # ------------------------------------------------------------------
    # fast data
    t7 = ("moder\n 20 -21/\nreconr\n -21 -22/\n 'pendf tape for u-235 from endf/b-v tape 511' /\n"
          " 1395 3 /\n .005 /\n '92-u-235 from endf/b-v tape 511 ' /\n"
          " 'processed by the njoy nuclear data processing system' /\n"
          " 'see original endf/b-v tape for details of evaluation' /\n 0 /\n"
          "broadr\n -21 -22 -23/\n 1395 1 0 1 0 /\n .005 /\n 300./\n 0 /\n"
          "heatr\n -21 -23 -24/\n 1395/\nmoder\n -24 28/\n"
          "groupr\n -21 -24 0 -25/\n 1395 3 2 9 0 1 1 1 /\n 'u-235 from tape 511' /\n"
          " 300./\n 1.0e10/\n 16 /\n 0 /\n 0 /\n")
    for nm, c6 in (("io0", "0 0"), ("n1", "1 1")):
        case("f_07" + nm, {"tape20": src("t511")}, t7,
             "acer\n -21 -24 -25 26 27 /\n 1/\n 'njoy test problem 7'/\n 1395 300. /\n %s /\n /\n" % c6)
    pu = ("moder\n 20 -21\nreconr\n -21 -22/\n 'reconr/pendf tape for 9443'/\n 9443 0/\n .001/\n 0 /\n"
          "broadr\n -21 -22 -23/\n 9443 1 0 0/\n .001/\n 293.6/\n 0/\n")
    fa = "acer\n -21 -23 0 31 32\n 1 0 1 .10 /\n 'fast acer tape for material 9443' /\n 9443 293.6 /\n"
    case("f_iopp0", {"tape20": src(PU241)}, pu, fa + " 1 0 /\n /\n")
    case("f_old0", {"tape20": src(PU241)}, pu, fa + " 0 0 /\n /\n")
    case("f_thin1", {"tape20": src(PU241)}, pu, fa + " 1 1 /\n 1.e3 1.e5 3 /\n")
    case("f_thin2", {"tape20": src(PU241)}, pu, fa + " 1 1 /\n -1 400 1000. /\n")
    sn = ("moder\n 20 -21\nreconr\n -21 -22/\n 'reconr/pendf tape for 5046'/\n 5046 0/\n .001/\n 0 /\n"
          "broadr\n -21 -22 -23/\n 5046 1 0 0/\n .001/\n 293.6/\n 0/\n"
          "purr\n -21 -23 -24/\n 5046 1 1 20 4/\n 293.6 /\n 1.e10 /\n 0/\nmoder\n -24 34\n")
    fs = "acer\n -21 -24 0 41 42\n 1 0 1 .10 /\n 'fast acer tape for material 5046' /\n 5046 293.6 /\n"
    case("f_old36", {"tape20": src(SN119)}, sn, fs + " 0 1 /\n /\n")
    case("f_thin2e", {"tape20": src(SN119)}, sn, fs + " 1 1 1 /\n -2 300 10. /\n")
    # MF5 LF=12: the Pu-241 (e6pu241c) MT18 LF=7 section with LF=12, the
    # same TM(E) values and the EFL and EFH of U-235 (same line count)
    lf = []
    for l in open(src("e6pu241c")):
        if l[70:75] == " 5 18" and l[75:80].strip() == "2031":
            l = " 0.000000+0 0.000000+0          0         12          1          2" + l[66:]
        elif l[70:75] == " 5 18" and l[75:80].strip() == "2034":
            l = " 1.029979+6 5.473556+5          0          0          1          4" + l[66:]
        lf.append(l)
    case("f_lf12", {"tape20": ("text", "".join(lf))},
         "moder\n 20 -21\nreconr\n -21 -22/\n 'pendf for 9443'/\n 9443 0/\n .01/\n 0 /\n"
         "broadr\n -21 -22 -23/\n 9443 1 0 0/\n .01/\n 293.6/\n 0/\nmoder\n -23 34\n",
         "acer\n 20 34 0 41 42\n 1 1 1 .10 /\n 'fast acer for 9443 lf12' /\n 9443 293.6 /\n 0 1 /\n /\n")

    # the made tapes (with LANG=13 to 15 NJOY2016 makes NaN and then cannot
    # read its own scratch file)
    made = set()

    def acer(name, mat, _, text):
        base = name[4:].rsplit("_", 1)[0]  # without the HEATR option set
        if base in made or any("_%d_" % k in base for k in (13, 14, 15)):
            return
        made.add(base)
        case("m_" + base, {"tape20": ("text", text)},
             "reconr\n 20 21/\n 'pendf'/\n %d 0/\n .02/\n 0/\nbroadr\n 20 21 22/\n %d 1/\n .02/\n 293.6/\n 0/\n" % (mat, mat),
             "acer\n 20 22 0 31 32/\n 1 1 1 .10/\n '%s'/\n %d 293.6/\n %d 1/\n /\n"
             "acer\n 0 31 33 34 35/\n 7 1 1 -1/\n /\n" % (base, mat, len(made) % 2))
    synthetic(acer)

    # fast data with a check run and its plot (iopt=7, viewr)
    def fx(name, tape, mat, c6, temp=True):
        if temp:
            pre = ("moder\n 20 -21\nreconr\n -21 -22/\n 'pendf for %d'/\n %d 0/\n .01/\n 0 /\n"
                   "broadr\n -21 -22 -23/\n %d 1 0 0/\n .01/\n 293.6/\n 0/\nmoder\n -23 34\n"
                   % (mat, mat, mat))
            run = "acer\n 20 34 0 41 42\n 1 1 1 .10 /\n 'fast acer for %d' /\n %d 293.6 /\n" % (mat, mat)
        else:
            pre = "moder\n 20 -21\nmoder\n -21 -34\n"
            run = "acer\n -21 -34 0 41 42\n 1 1 1 .10 /\n 'fast acer for %d' /\n %d 0.0 /\n" % (mat, mat)
        run += " %s /\n /\nacer\n 0 41 43 44 45\n 7 1 1 -1/\n 'check'/\nviewr\n 43 46 /\n" % c6
        case(name, {"tape20": tape}, pre, run)

    # nubar that is not linear (tabize): the Pu-241 MT452, 455 and 456
    # sections with log-log, lin-log and log-lin interpolation
    nu, k = [], 0
    for l in open(src(PU241)):
        mt = l[70:75]
        if mt in (" 1452", " 1455", " 1456") and l[:11].strip().isdigit() \
                and l[11:22].strip() == "2" and l[22:66].strip() == "":
            l = l[:11] + "%11d" % {" 1452": 5, " 1455": 4, " 1456": 3}[mt] + l[22:]
            k += 1
        nu.append(l)
    assert k == 3
    fx("f_nulog", ("text", "".join(nu)), 9443, "1 1")
    # MF6 law 1 with Legendre angles and newfor=0 (Kalbach parameters
    # from the Legendre data: fndar1)
    fx("f_si32", src(SI32), 1437, "0 1")
    # He-3 (n,p) and (n,d) data; H-1 with the deuteron recoil of MT102
    fx("f_he3", src(HE3), 225, "1 1")
    fx("f_h1", src(H1B6), 125, "1 1")
    # charged-particle projectiles with recoils (MF6 law 4): heating from
    # the recoil nuclides
    fx("f_pc13", src(PC13), 628, "1 1", temp=False)
    fx("f_dli6", src(DLI6), 325, "1 1", temp=False)

    # ------------------------------------------------------------------
    # sweeps over the fast cases of the corpus (iopt=1 in the first ACER
    # run): newfor=0 (equal probability bins: ptleg and pttab), MCNPX
    # format and its fix, a type 2 file and its fix (iopt=8), and a text
    # fix of the charged-particle cases
    def cards(c):
        """the cards of the first ACER run of a corpus case"""
        w = [l for l in open(os.path.join(corpus, c, "run.input")).read().split("\n")]
        k = [i for i, l in enumerate(w) if l.strip().split(" ")[0] == "acer"][0]
        return w[k + 1:]

    def toks(l, dflt):
        t = l.split("/")[0].split()
        return t + dflt[len(t):]

    def fast(c, iopt=None, itype=None, newfor=None, iprint=None):
        """the first ACER run of a corpus case with other options"""
        w = cards(c)
        c2 = w[1].split("/")[0].split()
        if iprint is not None or itype is not None:
            c2 = toks(w[1], ["1", "1", "1"])     # defaults of iprint, itype
        if iopt is not None:
            c2[0] = iopt
        if iprint is not None:
            c2[1] = iprint
        if itype is not None:
            c2[2] = itype
        k = 3 + (1 if len(c2) > 4 and int(c2[4]) > 0 else 0)   # card 4 if nxtra>0
        c6 = w[k + 1].split("/")[0].split()
        if newfor is not None:
            c6 = toks(w[k + 1], ["1"])
        if newfor is not None:
            c6[0] = newfor
        c7 = w[k + 2]
        r = "acer\n %s/\n %s/\n%s\n" % (w[0].split("/")[0].strip(), " ".join(c2), w[2])
        if k == 4:
            r += w[3] + "\n"
        r += "%s\n %s/\n%s\n" % (w[k], " ".join(c6), c7)
        return r, abs(int(w[0].split()[3]))

    def fastcases():
        out = []
        for c in sorted(os.listdir(corpus)):
            if c.endswith("_a"):
                continue
            w = open(os.path.join(corpus, c, "run.input")).read().split("\n")
            if w[0].split()[0] == "acer" and w[2].split()[0] in ("1", "-1"):
                out.append(c)
        return out

    charged = ("14_1", "50_1", "51_1", "52_1", "53_1", "54_1", "62_1", "71_1")
    for c in fastcases():
        pre, tapes = base(c, False)
        r, na = fast(c, newfor="0")
        case("s_nf0_" + c, tapes, pre, r)
        r, na = fast(c, iopt="-1", iprint="0")
        case("s_mx_" + c, tapes, pre + r, "acer\n 0 %d 93 91 92/\n -7 1 1 .66/\n 'mcnpx fix'/\n" % na)
        r, na = fast(c, itype="2", iprint="0")
        bt = dict(tapes, **{"fort.%d" % na: ("link", "tape%d" % na)})
        case("s_bin_" + c, bt, pre + r, "acer\n 0 %d 93 91 92/\n 8 1 1 .55/\n 'binary fix'/\n" % na)
        if c in charged:
            r, na = fast(c, iprint="0")
            case("s_fix_" + c, tapes, pre + r, "acer\n 0 %d 93 91 92/\n 7 1 1 .44/\n 'text fix'/\n" % na)

    # triton and He-3 projectiles: the d + He-3 tape of case 62_1 with
    # another AWI and NSUB in MF1 (only to reach the ACER branches for
    # these particles)
    pre, tapes = base("62_1", False)
    d3 = open(tapes["tape20"]).read().splitlines(True)
    for nm, awi, nsub in (("t", "2.990140+0", "10030"), ("s", "2.989032+0", "20030")):
        s = list(d3)
        s[3] = " %s%s%11s%s" % (awi, s[3][11:44], nsub, s[3][55:])
        tp = dict(tapes, tape20=("text", "".join(s)))
        run = "acer\n -21 -22 0 31 32\n 1 0 1 .10 /\n '%s + He3' /\n 225 0.0 /\n /\n /\n" % nm
        case("s_proj_" + nm, tp, pre, run)
        case("s_projfix_" + nm, tp, pre + run, "acer\n 0 31 93 91 92/\n 7 1 1 .44/\n 'text fix'/\n")
        mx = run.replace(" 1 0 1 .10 /", " -1 0 1 .10 /")
        case("s_projmx_" + nm, tp, pre + mx, "acer\n 0 31 93 91 92/\n -7 1 1 .66/\n 'mcnpx fix'/\n")

    print("%d cases written to %s" % (n, out))


if __name__ == "__main__":
    main()
