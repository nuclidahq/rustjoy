#!/usr/bin/env python3
"""Make extra MATXSR cases (NJOY2016 tests 03 and 30 are the only decks
that call it).

pre.input makes the GENDF tapes (MODER, RECONR, BROADR and sometimes
UNRESR, THERMR or GAMINR, then GROUPR, by the Fortran); run.input is MATXSR
alone (one or more runs).

  c_*      C-nat (ENDF/B-V): binary and text tapes in each combination, two
           temperatures, three sigma zeros, two runs in one deck
  pu_*     Pu-238 (ENDF/B-IV) with unresolved data: self-shielded matrices
           at two temperatures and three sigma zeros
  u5_*     U-235: fission, nubar, delayed neutrons, photon production
  two_*    two materials; a data type that has no data
  th_*     thermal data from THERMR (H in ZrH, Al)
  mf6_*    outgoing charged particles and nuclide production
  cp_*     incident protons, deuterons and alphas
  g_*      photonuclear and photoatomic data
  s_*      GENDF tapes written by this script: every reaction name, the LR
           flags, nuclide production, repeated names, a matrix that needs
           two passes, bounds without an exponent, 17 title words, constant
           spectra, charged-particle elastic, 1 to 10 particles
  err_*    error exits
  m_*      a sweep of real materials: neutrons, photons, each outgoing
           charged particle and nuclide production (File 10)
  bug_*    input with which NJOY2016 can give wrong data: the port must give the
           same wrong data
  x_*      synthetic tapes with one damaged line, always the same ones

Usage: make_variants_matxsr.py NJOY2016_DIR CORPUS_DIR
"""
import os
import sys


def pre(mats, temps="296.", tol=".005", unresr=None):
    """moder + reconr + broadr for mats on tape20; the PENDF is tape22."""
    s = "moder\n 20 -21/\nreconr\n -21 -22/\n 'pendf'/\n"
    for m in mats:
        s += " %d 0/\n %s/\n" % (m, tol)
    s += " 0/\nbroadr\n -21 -22 -23/\n %d %d 0 0 0./\n %s/\n %s/\n" % (mats[0], len(temps.split()), tol, temps)
    for m in mats[1:]:
        s += " %d/\n" % m
    s += " 0/\nmoder\n -23 -22/\n"
    if unresr:
        s += "unresr\n -21 -22 -23/\n %s/\n moder\n -23 -22/\n" % unresr
    return s


def cpre(mat, tol=".005"):
    return "moder\n 20 -21/\nreconr\n -21 -22/\n 'cp pendf'/\n %d 0/\n %s/\n 0/\n" % (mat, tol)


def gr(nout, mat, card2, temps, sigz, cards, units="-21 -22 0"):
    """groupr; card2 is 'ign igg iwt lord ntemp nsigz iprint'."""
    return "groupr\n %s %d/\n %d %s/\n 'gendf'/\n %s/\n %s/\n%s" % (units, nout, mat, card2, temps, sigz, cards)


def matxsr(units, parts, types, mats, holl=("matxsr variant",), uid="1 'njoy user'"):
    """parts: (name, groups); types: (name, jinp, joutp); mats: cards."""
    s = "matxsr\n %s/\n %s/\n %d %d %d %d/\n" % (units, uid, len(parts), len(types), len(holl), len(mats))
    for h in holl:
        s += " '%s'/\n" % h
    s += " %s/\n" % " ".join("'%s'" % p[0] for p in parts)
    s += " %s/\n" % " ".join("%d" % p[1] for p in parts)
    s += " %s/\n" % " ".join("'%s'" % t[0] for t in types)
    s += " %s/\n" % " ".join("%d" % t[1] for t in types)
    s += " %s/\n" % " ".join("%d" % t[2] for t in types)
    for m in mats:
        s += " %s/\n" % m
    return s


# ------------------------------------------------------ synthetic tapes --

def e11(x):
    """An 11-column real, as NJOY writes it with 7 digits."""
    if isinstance(x, str):
        return "%11s" % x
    if x == 0:
        return " 0.000000+0"
    m, e = ("%.6e" % x).split("e")
    e = int(e)
    return "%s%s%s%d" % ("" if x < 0 else " ", m if abs(e) < 10 else m[:-1], "-" if e < 0 else "+", abs(e))


class Gendf:
    """A GENDF tape of one material, written line by line."""

    def __init__(self, mat, ngn, ngg, za=92235.0, awr=233.025):
        self.mat, self.ngn, self.ngg, self.za, self.awr = mat, ngn, ngg, za, awr
        self.lines = ["%-66s%4d%2d%3d%5d" % ("synthetic gendf tape", 0, 0, 0, 0)]

    def line(self, text, mf, mt):
        self.lines.append("%-66s%4d%2d%3d%5d" % (text, self.mat, mf, mt, 1))

    def cont(self, c1, c2, l1, l2, n1, n2, mf, mt):
        self.line(e11(c1) + e11(c2) + "%11d%11d%11d%11d" % (l1, l2, n1, n2), mf, mt)

    def data(self, v, mf, mt):
        for i in range(0, len(v), 6):
            self.line("".join(e11(x) for x in v[i:i + 6]), mf, mt)

    def head(self, temp, sigz, title=None, bounds=None):
        """File 1. title: the text of a tape with 17 title words."""
        egn = bounds or [1.e-5 * (2.e12 ** (i / self.ngn)) for i in range(self.ngn + 1)]
        egg = [1.e4 * (2.e3 ** (i / self.ngg)) for i in range(self.ngg + 1)]
        ntw = 17 if title else 1
        self.cont(self.za, self.awr, 0, len(sigz), -1, ntw, 1, 451)
        v = list(sigz) + egn + egg + [0.0]
        self.cont(temp, 0.0, self.ngn, self.ngg, ntw + len(v), 0, 1, 451)
        if title:
            self.line(title, 1, 451)
        else:
            self.line(" " * 11 + "".join(e11(x) for x in v[:5]), 1, 451)
            v = v[5:]
        self.data(v, 1, 451)
        self.send(1)
        self.fend()

    def section(self, mf, mt, nl, nz, groups, lr=0, c2=0.0, temp=300.0, n2=None, words=0):
        """groups: (ig, ig2lo, ng2, function(ig2, iz, il)). Each record is
        filled up with ones to `words` words."""
        self.cont(self.za, c2, nl, nz, lr, n2 or self.ngn, mf, mt)
        for ig, ig2lo, ng2, f in groups:
            v = [f(k, iz, il) for k in range(ng2) for iz in range(nz) for il in range(nl)]
            v += [1.0] * (words - len(v))
            self.cont(temp, 0.0, ng2, ig2lo, len(v), ig, mf, mt)
            self.data(v, mf, mt)
        self.send(mf)

    def vec(self, mf, mt, scale=1.0, nl=1, nz=1, first=1, last=None, **kw):
        """Flux and a cross section for the groups from first to last."""
        n = last or self.ngn
        self.section(mf, mt, nl, nz, [
            (ig, 1, 2, lambda k, iz, il, ig=ig: (1.0 / (il + 1) if k == 0 else
                                                 scale * (1 + .1 * ig) / (1 + iz) / (1 + il)))
            for ig in range(first, n + 1)], **kw)

    def matrix(self, mf, mt, scale=1.0, nl=1, nz=1, first=1, down=3, **kw):
        """Scattering to the group and to `down` groups below it."""
        gs = []
        for ig in range(first, self.ngn + 1):
            lo = max(1, ig - down)
            gs.append((ig, lo, ig - lo + 2, lambda k, iz, il, ig=ig:
                       1.0 if k == 0 else scale * (.5 + .01 * ig + .1 * k) / (1 + iz) / (1 + 2 * il)))
        self.section(mf, mt, nl, nz, gs, **kw)

    def spectrum(self, mf, mt, nconst, ng, scale=1.0, lo=1, nl=1, nz=1, **kw):
        """A constant spectrum for the first nconst groups, then full rows."""
        gs = [(0, lo, ng, lambda k, iz, il: 1.0 / (k + 2))]
        gs += [(ig, 0, 2, lambda k, iz, il, ig=ig: 1.0 if k == 0 else scale * ig) for ig in range(1, nconst + 1)]
        gs += [(ig, 1, ng + 1, lambda k, iz, il, ig=ig: 1.0 if k == 0 else scale * .1 * (ig + k))
               for ig in range(nconst + 1, self.ngn + 1)]
        self.section(mf, mt, nl, nz, gs, **kw)

    def send(self, mf):
        self.lines.append("%-66s%4d%2d%3d%5d" % ("", self.mat, mf, 0, 99999))

    def fend(self):
        self.lines.append("%-66s%4d%2d%3d%5d" % ("", self.mat, 0, 0, 0))

    def mend(self):
        self.lines.append("%-66s%4d%2d%3d%5d" % ("", 0, 0, 0, 0))

    def text(self):
        return "\n".join(self.lines + ["%-66s%4d%2d%3d%5d" % ("", -1, 0, 0, 0)]) + "\n"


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

    NG = [("nscat", 1, 1), ("ng", 1, 2)]
    c511 = [(20, "t511")]
    P30 = [("n", 30), ("g", 12)]

    # carbon: binary and text tapes
    PC = pre([1306]) + gr(-24, 1306, "3 3 3 3 1 1 1", "296.", "1.e10", " 3/\n 6/\n 13/\n 16/\n 0/\n 0/\n")
    PC += "moder\n -24 25/\n"
    MC = ["'cnat' 1306"]
    case("c_bb", PC, matxsr("-24 0 -31", P30, NG, MC), c511)
    case("c_ba", PC, matxsr("-24 0 31", P30, NG, MC), c511)
    case("c_ab", PC, matxsr("25 0 -31", P30, NG, MC, holl=()), c511)
    case("c_aa", PC, matxsr("25 0 31", P30, NG, MC, holl=("first card", "x" * 72, "third card"),
                            uid="7 'abcdefghijklmnop'"), c511)
    case("c_null", PC, matxsr("-24 0 0", P30, NG, MC, uid=""), c511)
    # two runs in one deck: the module keeps its arrays
    case("c_again", PC, matxsr("-24 0 -31", P30, NG, MC) +
         matxsr("25 0 -32", P30[:1], NG[:1], ["'c2' 1306"], holl=()) +
         matxsr("25 0 33", P30[:1], NG[:1], ["'c3' 1306"]), c511)
    PC2 = pre([1306], temps="296. 600.") + gr(-24, 1306, "3 3 3 2 2 3 1", "296. 600.", "1.e10 100. 1.",
                                              " 3/\n 6/\n 16/\n 0/\n 3/\n 6 2/\n 6 51/\n 0/\n 0/\n") + "moder\n -24 25/\n"
    case("c_t2", PC2, matxsr("-24 0 -31", P30, NG, MC), c511)
    case("c_t2a", PC2, matxsr("25 0 31", P30, NG, MC), c511)

    # self-shielding with unresolved data
    PPU = (pre([1050], temps="300. 900.", unresr="1050 2 3 1/\n 300. 900./\n 1.e10 1.e3 10./\n 0") +
           gr(-24, 1050, "3 0 3 3 2 3 1", "300. 900.", "1.e10 1.e3 10.",
              " 3/\n 5 18/\n 6/\n 0/\n 3/\n 6 2/\n 6 18/\n 0/\n 0/\n") + "moder\n -24 25/\n")
    MPU = ["'pu238' 1050"]
    case("pu_b", PPU, matxsr("-24 0 31", P30[:1], NG[:1], MPU), [(20, "t404")])
    case("pu_a", PPU, matxsr("25 0 -31", P30[:1], NG[:1], MPU), [(20, "t404")])

    # U-235: fission, nubar, delayed neutrons, photons; two materials
    RXU = " 3/\n 3 452/\n 3 455/\n 3 456/\n 3 251/\n 3 252/\n 3 253/\n 3 259/\n 5 18/\n 5 455/\n 6/\n 13/\n 16/\n 0/\n"
    PU = pre([1306, 1395]) + gr(-24, 1306, "3 3 3 1 1 2 1", "296.", "1.e10 50.",
                                " 3/\n 6/\n 16/\n 0/\n 1395/\n" + RXU + " 0/\n") + "moder\n -24 25/\n"
    case("u5_b", PU, matxsr("-24 0 31", P30, NG, ["'u235' 1395"]), c511)
    case("u5_a", PU, matxsr("25 0 -31", P30, NG, ["'u235' 1395"]), c511)
    case("two_ab", PU, matxsr("25 0 31", P30, NG, ["'cnat' 1306", "'u235' 1395"]), c511)
    case("two_ba", PU, matxsr("-24 0 -31", P30, NG, ["'u235' 1395", "'cnat' 1306", "'cagain' 1306"]), c511)
    case("two_none", PU, matxsr("25 0 31", P30, NG + [("ntherm", 1, 1)], ["'cnat' 1306", "'u235' 1395"]), c511)

    # thermal data
    th = ("moder\n 20 -30\nmoder\n 21 -40\nreconr\n -30 -31 /\n 'pendf'/\n %d 0 0 /\n .001 /\n 0 /\n"
          "broadr\n -30 -31 -32\n %d 1 /\n .001 /\n %s /\n 0 /\n"
          "thermr\n -40 -32 -50 /\n %d %d 20 1 2 1 0 1 %d 0 /\n %s /\n .001 1. /\n")
    THT = [("nscat", 1, 1), ("ntherm", 1, 1)]
    case("th_zrh", th % (125, 125, "296", 7, 125, 225, "296") +
         gr(-24, 125, "3 0 3 3 1 1 1", "296.", "1.e10", " 3/\n 3 225/\n 3 226/\n 6/\n 6 225/\n 6 226/\n 0/\n 0/\n",
            units="-30 -50 0"),
         matxsr("-24 0 31", P30[:1], THT, ["'hzrh' 125"]),
         [(20, "n-001_H_001-ENDF8.0-Beta6.endf"), (21, "tsl-HinZrH-ENDF8.0.endf")])
    case("th_al", th % (1325, 1325, "293.6", 53, 1325, 243, "293.6") +
         gr(24, 1325, "3 0 3 3 1 1 1", "293.6", "1.e10", " 3 1/\n 3 2/\n 3 243/\n 3 244/\n 6 2/\n 6 243/\n 6 244/\n 0/\n 0/\n",
            units="-30 -50 0"),
         matxsr("24 0 -31", P30[:1], THT, ["'al27' 1325"]),
         [(20, "n-013_Al_027-ENDF8.0.endf"), (21, "tsl-013_Al_027-ENDF8.0.endf")])

    # outgoing particles from incident neutrons
    PP = [("n", 30), ("g", 12), ("p", 30), ("d", 30), ("t", 30), ("h", 30), ("a", 30)]
    NX = NG + [("np", 1, 3), ("nd", 1, 4), ("nt", 1, 5), ("nh", 1, 6), ("na", 1, 7)]
    case("mf6_b10", pre([525]) + gr(-24, 525, "3 3 3 3 1 1 1", "296.", "1.e10",
                                    " 3/\n 6/\n 13/\n 16/\n 21/\n 25/\n 0/\n 0/\n"),
         matxsr("-24 0 31", PP, NX, ["'b10' 525"]), [(20, "n-005_B_010-ENDF8.0.endf")])
    case("mf6_h2", pre([128]) + gr(24, 128, "3 3 3 3 1 1 1", "296.", "1.e10",
                                   " 3/\n 6/\n 10/\n 16/\n 21/\n 0/\n 0/\n"),
         matxsr("24 0 -31", PP, NX, ["'h2' 128"]), [(20, "n-001_H_002-ENDF8.0.endf")])
    case("mf6_be9", pre([425]) + gr(-24, 425, "3 3 3 3 1 1 1", "296.", "1.e10",
                                    " 3/\n 6/\n 10/\n 16/\n 21/\n 25/\n 0/\n 0/\n"),
         matxsr("-24 0 31", PP, NX, ["'be9' 425"]), [(20, "n-004_Be_009-ENDF8.0.endf")])

    # incident charged particles
    CP = [("p", 30), ("d", 30), ("n", 30), ("a", 30)]
    case("cp_pd", cpre(128) + gr(-24, 128, "3 0 3 3 1 1 1", "0.", "1.e10", " 3 1/\n 3 102/\n 6/\n 21/\n 22/\n 0/\n 0/\n"),
         matxsr("0 0 31 -24", CP, [("pp", 1, 1), ("pd", 1, 2), ("pn", 1, 3)], ["'h2' 128"]),
         [(20, "p-001_H_002-ENDF8.0.endf")])
    case("cp_dd", cpre(128) + gr(24, 128, "3 0 3 3 1 1 1", "0.", "1.e10", " 3 1/\n 3 50/\n 6/\n 0/\n 0/\n"),
         matxsr("0 0 -31 0 24", CP, [("dn", 2, 3)], ["'h2' 128"]),
         [(20, "d-001_H_002-ENDF8.0.endf")])
    case("cp_aa", cpre(228) + gr(24, 228, "3 0 3 2 1 1 1", "0.", "1.e10", " 3 1/\n 25 2/\n 0/\n 0/\n"),
         matxsr("0 0 31 0 0 0 0 24", CP, [("aa", 4, 4)], ["'he4' 228"]), [(20, "a-002_He_004-ENDF8.0.endf")])

    # photonuclear data
    case("g_co59", cpre(2725, ".02") + gr(-24, 2725, "3 3 3 1 1 1 1", "0.", "1.e10",
                                          " 3/\n 0/\n 0/\n"),
         matxsr("0 0 31 0 0 0 0 0 -24", P30, [("gg", 2, 2)], ["'co59' 2725"]),
         [(20, "g-027_Co_59-IAEA.endf")])
    PG = cpre(9228, ".02") + gr(24, 9228, "3 3 3 1 1 1 1", "0.", "1.e10", " 3/\n 6/\n 16/\n 0/\n 0/\n")
    case("g_u5", PG, matxsr("0 0 -31 0 0 0 0 0 24", P30, [("gg", 2, 2), ("gn", 2, 1)], ["'u235' 9228"]),
         [(20, "g-092_U_235-ENDF8.0.endf")])
    # photoatomic data, alone and with neutron data
    PA = "reconr\n 30 31/\n 'photoatomic'/\n 9200 0/\n .001/\n 0/\ngaminr\n 30 31 0 %d/\n 9200 3 3 4 1/\n 'u'/\n -1/\n 0/\n"
    pat = [(30, "photoat-092_U_000-ENDF8.0.endf")]
    case("g_u_a", PA % 33, matxsr("0 33 34", [("g", 12)], [("gscat", 1, 1)], ["'u' 9228"]), pat)
    case("g_u_b", PA % -33, matxsr("0 -33 -34", [("g", 12)], [("gscat", 1, 1)], ["'u' 1 9200"]), pat)
    case("g_mix", PU + PA % 33, matxsr("25 33 34", P30, NG + [("gscat", 2, 2)], ["'u235' 1395 9200"]), c511 + pat)
    case("err_fm", PA % 33, matxsr("0 33 34", [("g", 12)], [("gscat", 1, 1)], ["'fm255' 9936"]), pat)

    for name, mat, f in (("he3", 225, "g-002-He-3-IAEA.endf"), ("bi209", 8325, "g-083_Bi_209-ENDF8.0.endf"),
                         ("pu239", 9437, "g-094-Pu-239-IAEA.endf")):
        case("g_" + name, cpre(mat, ".02") + gr(24, mat, "3 3 3 1 1 1 1", "0.", "1.e10", " 3/\n 0/\n 0/\n"),
             matxsr("0 0 31 0 0 0 0 0 24", P30, [("gg", 2, 2), ("gn", 2, 1)], ["'%s' %d" % (name, mat)]), [(20, f)])
    # old photon data (its heating is MT621)
    case("g_dlc7e", "reconr\n 30 31/\n 'photon'/\n 1 0/\n .001/\n 92 0/\n .001/\n 0/\ngaminr\n 32 31 0 33/\n"
         " 1 3 3 4 1/\n 'dlc7e'/\n -1/\n 92/\n -1/\n 0/\n",
         matxsr("0 33 34", [("g", 12)], [("gscat", 1, 1)], ["'h' 125 1", "'u' 9228 92"]),
         [(30, "gam23"), (32, "gam27")])

    # ------------------------------------------------------ real materials --
    MA = " 3/\n 6/\n 10/\n 13/\n 16/\n 21/\n 22/\n 23/\n 24/\n 25/\n 0/\n"
    for k, (name, mat, f) in enumerate((
            ("be9", 425, "n-004_Be_009-ENDF8.0.endf"),
            ("al27", 1325, "n-013_Al_027-ENDF8.0.endf"),
            ("ar37", 1828, "n-018_Ar_37-tendl2023.endf"),
            ("ca40", 2025, "n-020_Ca_040-ENDF8.0.endf"),
            ("mn55", 2525, "n-025_Mn_055-ENDF8.0.endf"),
            ("fe56j", 2631, "n-026_Fe_056-JEFF3.3.endf"),
            ("fe56t", 2631, "n-026_Fe_056-TENDL19.endf"),
            ("fe58", 2637, "n-026_Fe_058-ENDF8.0-Beta4.endf"),
            ("co58", 2722, "n-027_Co_058-ENDF8.0.endf"),
            ("co58m", 2723, "n-027_Co_058m1-ENDF8.0.endf"),
            ("ni63", 2840, "n-028_Ni_063-ENDF8.0.endf"),
            ("zn67", 3034, "n-030_Zn_067-ENDF8.0.endf"),
            ("ge71", 3228, "n-032_Ge_071-ENDF8.0.endf"),
            ("kr83", 3640, "n-036_Kr_083-ENDF8.0.endf"),
            ("sr88", 3837, "n-038_Sr_088-ENDF8.1.endf"),
            ("zr90", 4025, "n-040_Zr_090-ENDF8.0.endf"),
            ("mo95", 4234, "n-042_Mo_095-beta.endf"),
            ("ag109", 4731, "n-047_Ag_109-ENDF8.0.endf"),
            ("sn119", 5046, "n-050_Sn_119-ENDF8.0.endf"),
            ("hf177", 7234, "n-072_Hf_177-TENDL2021.endf"),
            ("pt190", 7825, "n-078_Pt_190-ENDF8.1.endf"),
            ("pb208", 8237, "n-082_Pb_208-TENDL2021.endf"),
            ("pu241", 9443, "n-094_Pu_241-ENDF8.0.endf"),
            ("pu245", 9455, "n-094_Pu_245-ENDF8.0-Beta6.endf"),
            ("am242", 9546, "n-095_Am_242-ENDF8.0.endf"),
            ("am242m", 9547, "n-095_Am_242m1-ENDF8.0.endf"))):
        # each combination of a binary and a text tape, in turns
        i, o = (-24, 24)[k % 2], (31, -31)[k // 2 % 2]
        case("m_" + name, pre([mat], temps="296. 900.", tol=".02") +
             gr(i, mat, "3 3 3 3 2 2 1", "296. 900.", "1.e10 10.", MA + " 3/\n 6/\n 16/\n 0/\n 0/\n"),
             matxsr("%d 0 %d" % (i, o), PP, NX, ["'%s' %d" % (name, mat)]), [(20, f)])

    # ------------------------------------ input that gives wrong data ------
    # incident charged particles: the partials are added to the total again
    # (MT1), or to the second vector (no MT1 or MT2), or vectors are lost (MT2)
    for name, rx in (("mt1", (1, 28, 102)), ("none", (28, 102)), ("one", (102,))):
        cards = "".join(" 3 %d/\n" % mt for mt in rx)
        for s, i, o in (("a", 24, 31), ("b", -24, -31)):
            case("bug_p_%s_%s" % (name, s),
                 cpre(128) + gr(i, 128, "3 0 3 1 1 1 1", "0.", "1.e10", cards + " 0/\n 0/\n"),
                 matxsr("0 0 %d %d" % (o, i), CP, [("pp", 1, 1)], ["'h2' 128"]), [(20, "p-001_H_002-ENDF8.0.endf")])
    case("bug_p_h3", cpre(131) + "groupr\n -21 -22 0 24/\n 131 1 0 3 1 1 1 1/\n 'gendf'/\n 0./\n 1.e10/\n 30/\n %s/\n"
         % " ".join("%.1fe5" % (4 * k) for k in range(31)) + " 3 50/\n 3 650/\n 0/\n 0/\n",
         matxsr("0 0 31 24", [("p", 30), ("n", 30)], [("pp", 1, 1), ("pn", 1, 2)], ["'h3' 131"]),
         [(20, "p-001_H_003-ENDF8.0.endf")])
    # with MT2 the tapes are written here: GROUPR writes outside its arrays
    # for the elastic scattering of charged particles, and can crash
    for k, rx in enumerate(((2,), (2, 28), (2, 28, 102), (1, 2, 28, 102), (1, 2), (1, 28, 102), (28, 102))):
        for unit, part in ((23, "p"), (24, "d"), (25, "t"), (26, "h"), (27, "a")):
            g = Gendf(128, 8, 4, za=1002.0, awr=1.9968)
            for temp in (300.0, 600.0)[:1 + k % 2]:
                g.head(temp, [1.e10])
                for mt in rx:
                    g.vec(3, mt, {1: 9.0, 2: 6.0, 28: 2.0, 102: 1.0}[mt], nl=1 + k % 3 if mt == 1 else 1, temp=temp)
                g.fend()
                g.matrix(6, 2, 6.0, nl=2, temp=temp)
                g.fend()
                g.mend()
            u = [0] * 9
            for s, i, o in (("a", unit, 31), ("b", -30, -31)):
                u[2], u[unit - 20 if unit > 22 else 0] = o, i
                case("bug_c%s%d_%s" % (part, k, s), "moder\n %d -30/\n" % unit if s == "b" else "",
                     matxsr(" ".join(str(x) for x in u), [(part, 8)], [("el", 1, 1)], ["'h2' 128"]),
                     text=[(unit, g.text())])
    # the constant sub-block is not a difference at the second temperature
    PH = pre([128], temps="300. 600.", tol=".01") + gr(
        -24, 128, "3 3 6 3 2 3 1", "300. 600.", "1.e10 10. 1.", (" 3/\n 6/\n 16/\n 0/\n" * 2) + " 0/\n") + "moder\n -24 25/\n"
    H2, MH = [(20, "n-001_H_002-ENDF8.0.endf")], ["'h2' 128"]
    case("bug_const_a", PH, matxsr("25 0 31", P30, NG, MH), H2)
    case("bug_const_b", PH, matxsr("-24 0 -31", P30, NG, MH), H2)
    # group counts and particles that are not those of the tape
    for name, parts, types in (("n29", [("n", 29), ("g", 12)], NG), ("n31", [("n", 31), ("g", 12)], NG),
                               ("g11", [("n", 30), ("g", 11)], NG), ("g13", [("n", 30), ("g", 13)], NG),
                               ("n0", [("n", 0), ("g", 12)], NG),
                               ("gfirst", [("g", 12), ("n", 30)], [("nscat", 2, 2), ("ng", 2, 1)]),
                               ("swapped", [("n", 30), ("g", 12)], [("nscat", 2, 1), ("ng", 1, 2)]),
                               ("twice", [("n", 30), ("n", 30)], [("nscat", 1, 2), ("nagain", 2, 1)]),
                               ("unknown", [("n", 30), ("x", 30)], [("nscat", 1, 1), ("xs", 2, 2)])):
        for s, i, o in (("a", 25, 31), ("b", -24, -31)):
            case("bug_grp_%s_%s" % (name, s), PH, matxsr("%d 0 %d" % (i, o), parts, types, MH), H2)
    # photonuclear data with the photons first: they get the neutron bounds
    for name, parts, k in (("gn", [("g", 12), ("n", 30)], 1), ("g", [("g", 12)], 1), ("ng", P30, 2)):
        case("bug_phn_" + name, cpre(9228, ".02") + gr(24, 9228, "3 3 3 1 1 1 1", "0.", "1.e10", " 3/\n 0/\n 0/\n"),
             matxsr("0 0 31 0 0 0 0 0 24", parts, [("gg", k, k)], ["'u5' 9228"]), [(20, "g-092_U_235-ENDF8.0.endf")])

    # 1102 groups: long group records, many blocks
    nf = 1102
    fine = ["%.7e" % (1.e-5 * 2.e12 ** (i / nf)) for i in range(nf + 1)]
    fine = " %d/\n %s/\n" % (nf, "\n ".join(" ".join(fine[i:i + 5]) for i in range(0, nf + 1, 5)))
    for s, i, o in (("a", 24, 31), ("b", -24, -31)):
        case("fine_" + s, pre([128], tol=".01") + "groupr\n -21 -22 0 %d/\n 128 1 0 3 3 1 1 1/\n 'gendf'/\n 296./\n 1.e10/\n" % i
             + fine + " 3/\n 6 2/\n 0/\n 0/\n", matxsr("%d 0 %d" % (i, o), [("n", nf)], NG[:1], MH), H2)

    # ---------------------------------------------------- synthetic tapes --
    N8, NS = [("n", 8)], [("nscat", 1, 1)]
    MS = ["'syn' 9228"]

    def both(name, g, run, **kw):
        """The tape as text and as a binary tape."""
        case(name + "_a", "", run(24, 31), text=[(24, g.text())], **kw)
        case(name + "_b", "moder\n 24 -25/\n", run(-25, -32), text=[(24, g.text())], **kw)

    # every reaction name, in vectors and matrices
    for part, mts in enumerate([list(range(1, 150)), list(range(150, 460)), list(range(500, 700)),
                                list(range(700, 850)) + list(range(875, 900))]):
        g = Gendf(9228, 8, 4)
        g.head(300.0, [1.e10])
        for mt in mts:
            if mt != 451:
                g.vec(3, mt, 1.0 + mt / 100.0, first=1 + mt % 7)
        g.fend()
        for mt in mts[::3]:
            if mt not in (1, 451, 501):
                g.matrix(6, mt, 1.0 + mt / 100.0)
        g.fend()
        g.mend()
        both("s_names%d" % part, g, lambda u, o: matxsr("%d 0 %d" % (u, o), N8, NS, MS))
        if part == 1:
            both("s_therm", g, lambda u, o: matxsr("%d 0 %d" % (u, o), N8, [("ntherm", 1, 1)], MS))

    # the lr flags and nuclide production (mf 93 to 99 and 10), with
    # repeated names, which are added up
    g = Gendf(9228, 8, 4)
    g.head(300.0, [1.e10])
    for k, lr in enumerate([31, 16, 17, 22, 23, 24, 25, 26, 28, 29, 30, 32, 33, 34, 35, 36, 37, 39, 40, 38]):
        g.vec(3, 51 + k, 1.0 + k, lr=lr)
    for k, lr in enumerate([22, 28, 99]):
        g.vec(3, 600 + k, 2.0 + k, lr=lr)
    g.vec(3, 876, 2.5, lr=16)
    g.vec(3, 91, 2.5, lr=22)
    g.vec(3, 95, 2.5)
    g.fend()
    g.matrix(6, 51, lr=22)
    g.matrix(6, 91, lr=16)
    g.fend()
    for mf, mt, za in [(93, 102, 922360), (93, 102, 922361), (93, 16, 922340), (93, 17, 922340), (93, 107, 902320),
                       (96, 103, 20040), (96, 102, 10020), (96, 28, 10030), (99, 102, 922360), (99, 5, 9990009)]:
        g.vec(mf, mt, 0.5, c2=float(za))
    g.fend()
    g.mend()
    both("s_lr", g, lambda u, o: matxsr("%d 0 %d" % (u, o), N8, NS, MS))

    # sigma zeros and temperatures: sections with fewer sigma zeros, groups
    # that stop early, zero sections, constant spectra, delayed neutrons
    g = Gendf(9228, 8, 4)
    for it, temp in enumerate([300.0, 600.0, 1200.0]):
        g.head(temp, [1.e10, 100.0, 10.0])
        g.vec(3, 1, 5.0 + it, nl=3, nz=3, temp=temp)
        g.vec(3, 2, 3.0 + .001 * it, nz=3, temp=temp)
        g.vec(3, 4, 2.0, temp=temp, first=5)
        g.vec(3, 18, 2.0 + it, nz=3, temp=temp, first=2 + it)
        g.vec(3, 102, 1.0, nz=3, temp=temp)
        g.vec(3, 16, 1.0e-9, temp=temp, first=8)
        g.vec(3, 452, 2.4, temp=temp)
        g.vec(3, 107, 1.0e-35, temp=temp)
        g.fend()
        g.section(5, 455, 6, 1, [(8, 1, 5, lambda k, iz, il: .1 * (k + il))], temp=temp)
        g.section(5, 18, 1, 1, [(8, 1, 5, lambda k, iz, il: .1 * k)], temp=temp)
        g.fend()
        g.matrix(6, 2, 3.0 + it, nl=3, nz=3, temp=temp)
        g.matrix(6, 4, 1.0, nl=3, temp=temp, first=5, down=7)
        if it < 2:
            g.spectrum(6, 18, 5, 7, temp=temp)
        g.spectrum(6, 102, 8, 4, 2.0, lo=2, temp=temp)
        g.matrix(6, 18 if it == 2 else 91, 1.0 + it, nl=3, nz=3, temp=temp, down=4)
        g.fend()
        g.mend()
    both("s_shield", g, lambda u, o: matxsr("%d 0 %d" % (u, o), N8, NS, MS))
    case("s_shield_p", "", matxsr("24 0 31", N8 + [("p", 8)], [("np", 1, 2), ("nn", 1, 1)], MS), text=[(24, g.text())])

    # many groups: blocks at the size limit, and two passes for a matrix
    g = Gendf(9228, 420, 4)
    g.head(300.0, [1.e10, 1.0])
    for mt in list(range(1, 30)) + [102]:
        g.vec(3, mt, 1.0 + mt, nz=2)
    g.fend()
    g.matrix(6, 2, 2.0, nl=3, nz=2, down=420)
    g.matrix(6, 16, 2.0, nl=3, nz=2, down=300, first=350)
    g.matrix(6, 4, 2.0, nl=2, down=10)
    g.fend()
    g.mend()
    both("s_big", g, lambda u, o: matxsr("%d 0 %d" % (u, o), [("n", 420)], NS, MS))

    # records of more than one page with sigma zeros (12 orders: the last
    # names overflow their digit); a second temperature with no file 1
    g = Gendf(9228, 8, 4)
    g.head(300.0, [1.e10] + [1000.0 / k for k in range(1, 15)])
    g.vec(3, 1, 5.0, nl=12, nz=15)
    g.vec(3, 2, 5.0, nl=12, nz=15)
    g.fend()
    g.matrix(6, 2, 2.0, nl=12, nz=15)
    g.fend()
    g.mend()
    both("s_wide", g, lambda u, o: matxsr("%d 0 %d" % (u, o), N8, NS, MS))
    g = Gendf(9228, 8, 4)
    g.head(300.0, [1.e10, 1.0])
    g.vec(3, 2, nz=2)
    g.fend()
    g.mend()
    g.section(3, 1, 1, 1, [(8, 1, 2, lambda k, iz, il: 1.0)], temp=600.0, words=700)
    g.vec(3, 2, 2.0, nz=2, temp=600.0)
    g.fend()
    g.mend()
    # (text only: MODER stops on such a tape)
    case("s_nohead", "", matxsr("24 0 31", N8, NS, MS), text=[(24, g.text())])
    # bands that are larger than a block
    g = Gendf(9228, 1300, 4)
    g.head(300.0, [1.e10])
    g.vec(3, 2)
    g.fend()
    g.section(21, 103, 4, 1, [(ig, 1, 4, lambda k, iz, il, ig=ig: 1.0 / (ig + k + il + 1)) for ig in range(1, 1301)])
    g.fend()
    g.mend()
    both("s_fat", g, lambda u, o: matxsr("%d 0 %d" % (u, o), [("n", 1300), ("p", 3)], [("np", 1, 2)], MS))

    # group bounds that NJOY writes without an exponent: the 1p of the
    # first line of file 1 divides them by ten
    bounds = ["1.00000-5", "0.12345678", "1.23456789", "123.456789", "1234.56789", "12345.6789", 2.e5, 3.e6, 2.e7]
    g = Gendf(9228, 8, 4)
    g.head(300.0, ["1234567.89"], bounds=bounds)
    g.vec(3, 2)
    g.fend()
    g.mend()
    both("s_noexp", g, lambda u, o: matxsr("%d 0 %d" % (u, o), N8, NS, MS))

    # 17 title words
    g = Gendf(9228, 8, 4)
    g.head(300.0, [1.e10], title="a title with seventeen words of four characters each, 66 columns  ")
    g.vec(3, 2)
    g.fend()
    g.mend()
    # (text only: MODER stops on such a tape)
    case("s_title", "", matxsr("24 0 31", N8, NS, MS), text=[(24, g.text())])

    # charged-particle elastic and level sums for each particle
    for h, unit in [("p", 3), ("d", 4), ("t", 5), ("h", 6), ("a", 7)]:
        g = Gendf(9228, 8, 4)
        g.head(0.0, [1.e10])
        g.vec(3, 2, 7.0, nl=2)
        for mt in (4, 16, 50, 51, 91, 103, 600, 649, 104, 650, 105, 700, 106, 750, 107, 800, 875, 203, 5):
            g.vec(3, mt, 1.0 + mt / 100.0)
        g.fend()
        g.matrix(6, 50, nl=2)
        g.fend()
        g.matrix(21, 5, nl=2)
        g.fend()
        g.matrix(25, 2, nl=2)
        g.fend()
        g.mend()
        u = ["0"] * 9
        u[unit] = "24"
        u[2] = "31"
        case("s_in_%s" % h, "", matxsr(" ".join(u), [(h, 8), ("n", 8), ("p", 8), ("a", 8), ("d", 8), ("h", 8), ("t", 8)],
                                       [("x" + q, 1, k + 1) for k, q in enumerate("xnpadht")], MS),
             text=[(24, g.text())])

    # photon types: gg, and the photon header lines of 1 to 10 particles
    g = Gendf(9228, 8, 8)
    g.head(0.0, [1.e10])
    g.vec(3, 2)
    g.vec(3, 500)
    g.fend()
    g.vec(13, 102)
    g.fend()
    g.matrix(16, 2)
    g.matrix(16, 102)
    g.fend()
    g.matrix(17, 18)
    g.fend()
    g.mend()
    both("s_gg", g, lambda u, o: matxsr("0 0 %d 0 0 0 0 0 %d" % (o, u), [("g", 8), ("n", 8)],
                                        [("gg", 1, 1), ("gx", 1, 1), ("gn", 1, 2)], MS))
    names = "ngpdthabr"
    for np in (2, 5, 6, 7, 10):
        parts = [((names + "x")[k], 4 if k == 1 else 8) for k in range(np)]
        parts[0] = ("n", 8)
        case("s_part%d" % np, "", matxsr("24 0 31", [(p, 8) for p, _ in parts], NS, MS), text=[(24, g.text())])
    # group structures of 4 and 5 groups: one full line
    for ng in (1, 4, 5, 10):
        g = Gendf(9228, ng, 4)
        g.head(0.0, [1.e10])
        g.vec(3, 1)
        g.vec(3, 2)
        g.fend()
        g.matrix(6, 2)
        g.fend()
        g.mend()
        both("s_ng%d" % ng, g, lambda u, o: matxsr("%d 0 %d" % (u, o), [("n", ng)], NS, MS))

    # ------------------------------------------------------- error exits --
    case("err_mat", "", matxsr("24 0 31", [("n", 10)], NS, ["'syn' 9999"]), text=[(24, g.text())])
    case("err_matb", "moder\n 24 -25/\n", matxsr("-25 0 31", [("n", 10)], NS, ["'syn' 9999"]), text=[(24, g.text())])
    case("err_mat0", "", matxsr("24 0 31", [("n", 10)], NS, ["'syn' 0"]), text=[(24, g.text())])
    case("err_nin", "", matxsr("0 0 31", [("n", 10)], NS, MS))
    case("err_file", "", matxsr("24 0 31", [("n", 10)], NS, MS))
    case("err_unit", "", matxsr("24 0 31", [("n", 10), ("p", 10)], [("pp", 2, 2)], MS), text=[(24, g.text())])
    g = Gendf(9228, 2, 2)
    for it in range(11):
        g.head(300.0 + it, [1.e10] + [100.0 - k for k in range(9)])
        g.vec(3, 2, 1.0 + it, nz=10)
        g.fend()
        g.mend()
    case("err_subm", "", matxsr("24 0 31", [("n", 2)], NS, MS), text=[(24, g.text())])
    g = Gendf(9228, 2100, 4)
    g.head(300.0, [1.e10])
    g.vec(3, 2)
    g.fend()
    g.mend()
    case("err_store", "moder\n 24 -25/\n", matxsr("-25 0 31", [("n", 2100)], NS, MS), text=[(24, g.text())])
    # a group record that does not fit in the input arrays
    for mf, name in ((3, "err_vec"), (6, "err_band")):
        g = Gendf(9228, 8, 4)
        g.head(300.0, [1.e10])
        g.section(mf, 2, 10, 1, [(ig, 1, 3100, lambda k, iz, il: 1.0) for ig in range(1, 9)])
        g.fend()
        g.mend()
        case(name, "", matxsr("24 0 31", N8, NS, MS), text=[(24, g.text())])
    # the same with a second temperature, for the data of the first one: the
    # limit is reached before (1) or in (2) its record; the limit of shufl is
    # one word less than the limit of band
    for name, mf, first, second in (("err_vec2", 3, 29000, 10000), ("err_band1", 6, 10, 29800),
                                    ("err_band2", 6, 29000, 10000), ("err_shuf1", 6, 10, 29691),
                                    ("err_shuf2", 6, 306 * 22, 29691 - 312 - 306 * 20)):
        g = Gendf(9228, 8, 4)
        for temp, words in ((300.0, first), (600.0, second)):
            g.head(temp, [1.e10])
            g.section(mf, 2, 1, 1, [(ig, 1, 3, lambda k, iz, il: 1.0) for ig in range(1, 9)], temp=temp, words=words)
            g.fend()
            g.mend()
        case(name, "", matxsr("24 0 31", N8, NS, MS), text=[(24, g.text())])
    # tapes with one damaged line. The numbers come from a fixed generator,
    # so the cases are the same in each run and with each Python version.
    seed = 20161

    def rnd(k):
        nonlocal seed
        seed = (seed * 1103515245 + 12345) % 2 ** 31
        return (seed >> 8) % k

    def base(kind):
        g = Gendf(9228, 8, 4)
        nz = 1 + kind % 3
        for temp in (300.0, 600.0)[:1 + kind % 2]:
            g.head(temp, [1.e10, 10.0, 1.0][:nz])
            g.vec(3, 1, 5.0, nl=2, nz=nz, temp=temp)
            g.vec(3, 2, 4.0, nz=nz, temp=temp)
            g.vec(3, 51, 0.5, lr=22 * (kind % 2), last=8, first=5, temp=temp)
            g.vec(3, 102, 0.1, nz=nz, temp=temp)
            g.fend()
            g.matrix(6, 2, 2.0, nl=4, nz=nz, temp=temp)
            g.spectrum(6, 18, 3, 8, temp=temp)
            g.matrix(6, 51, 0.3, nl=2, first=5, temp=temp)
            g.fend()
            g.spectrum(16, 102, 5, 4, 0.1, temp=temp)
            g.fend()
            g.mend()
        return g.text().split("\n")

    for k in range(120):
        lines = base(k % 6)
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
            lines[i] = lines[i][:col] + "%11d" % (0, 1, 2, 3, 5, 9, 17, -1)[rnd(8)] + lines[i][col + 11:]
        case("x_%03d" % k, "", matxsr("24 0 %d" % (31, -31)[k // 30 % 2], [("n", 8), ("g", 4)], NG, MS),
             text=[(24, "\n".join(lines))])
    print("cases: %d" % n)


if __name__ == "__main__":
    main()
