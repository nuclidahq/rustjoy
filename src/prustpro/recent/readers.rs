//! RECENT: reading and listing the resonance parameters (READ2, RDBW,
//! RDRM1, RDAA, RDHRF, RDGRM, RDUR, RDAP and their helpers).

use super::*;
use crate::fmath::{pow, sqrt};

/// SAVEd values and the small COMMON blocks of the readers.
#[derive(Default)]
pub(crate) struct ReadSave {
    // /JFIX/
    pub(crate) gjset: Vec<f64>,
    pub(crate) gjbad: f64,
    pub(crate) tabj: Vec<f64>,
    pub(crate) jok: Vec<i32>,
    pub(crate) jmiss: i32,
    pub(crate) numj: i32,
    pub(crate) igjbad: i32,
    gjsum: f64,
    // /HRFTAB/
    pub(crate) qhrf: [f64; 5],
    pub(crate) mthrf: [i32; 5],
    pub(crate) nhrf: i32,
    // LIMIT1
    addsec: i32,
    addres: i32,
    // RDRM1
    imboth: i32,
    // RDUR: DUMSET (DX, AJ, AMUN, GNO, GG), DUMBO and the values kept
    dumset: [f64; 7],
    dumbo: [f64; 7],
    lowp1x: i32,
    muf: i32,
    intx: i32,
}

fn jvec(s: &mut ReadSave) {
    if s.gjset.is_empty() {
        s.gjset = vec![0.0; 52];
        s.tabj = vec![0.0; 52];
        s.jok = vec![0; 52];
    }
}

const C3: f64 = 1.23e-01;
const C5: f64 = 8.0e-2;
const C4: f64 = 1.00866491578;
const C6: f64 = 2.196807122623e-3;

impl Recent {
    /// CARDIO, storing the six values in the variables the caller names.
    fn cio(&mut self) -> Card {
        self.e.cardio()
    }

    /// `READ2`: read all the MF=2 parameters of a MAT.
    pub(crate) fn read2(&mut self) {
        let fislst: [&str; 3] =
            [" (No Fission Widths)        ", " (Fission Widths Given)     ", " (ERROR - MUST be 0 or 1)   "];
        let reglst: [&str; 4] = [
            " (No Parameters)            ",
            " (Resolved Region)          ",
            " (Unresolved Region)        ",
            " (ERROR - See Below)        ",
        ];
        let rtype: [&str; 8] = [
            " (Single Level Breit-Wigner)",
            " (Multi-Level Breit-Wigner) ",
            " (Reich-Moore)              ",
            " (Adler-Adler)              ",
            " (General R-Matrix)         ",
            " (Hybrid R-Function)        ",
            " (Reich-Moore + Competition)",
            " (ERROR - see Below)        ",
        ];
        let utype: [&str; 4] = [
            " (All Energy Independent)   ",
            " (Fission Energy Dependent) ",
            " (All Energy Dependent)     ",
            " (ERROR - see Below)        ",
        ];
        let holnro: [&str; 3] =
            ["(Energy Independent)        ", "(Energy Dependent)          ", "(ERROR - MUST be 0 or 1)    "];
        let holnap: [&str; 3] =
            ["(Calculate)                 ", "(= Scattering Radius)       ", "(ERROR - MUST be 0 to 2)    "];
        let etherm = 2.53e-02f64;
        let eminl = 0.999 * self.emin;
        self.za = self.e.h.c1;
        self.awr = self.e.h.c2;
        self.nis = self.e.h.n1;
        self.lfwx = 0;
        self.lfwsum = 0;
        let iza = self.za as i32;
        let mut z = [b' '; 12];
        zaholm(iza, self.liso, &mut z);
        self.zabcdi = z;
        let mut f1 = [b' '; 11];
        out9(self.awr, &mut f1);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl().s(" Listing of All Resonance Parameters").nl().s(&rule('=', 78)).nl();
        t.s(" Element or Material------------------").b(&self.zabcdi.clone()).nl();
        t.s(" Atomic Weight Ratio------------------").b(&f1).nl();
        t.s(" Number of Isotopes-------------------").i(self.nis, 11).nl();
        self.e.both(&t);
        self.nsect = 0;
        self.numrho = 0;
        for i in 1..=MAXSEC {
            self.nrho[i] = 0;
        }
        self.nodes = 0;
        self.lhi = 0;
        let mut abnsum = 0.0f64;
        for is in 1..=self.nis {
            if self.lfwx > 0 {
                self.lfwsum = self.lfwx;
            }
            self.lfwx = 0;
            let c = self.cio();
            self.zai = c.c1;
            self.abn = c.c2;
            self.e.ld.l1 = c.l1;
            self.lfw = c.l2;
            self.ner = c.n1;
            self.e.ld.n2 = c.n2;
            abnsum = abnsum + self.abn;
            let izai = self.zai as i32;
            let mut z = [b' '; 12];
            zaholm(izai, self.liso, &mut z);
            self.zabcdi = z;
            let mut lfwo = self.lfw + 1;
            if self.lfw != 0 && self.lfw != 1 {
                lfwo = 3;
            }
            out9(self.abn, &mut f1);
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" Isotope Number-----------------------").i(is, 11).nl();
            t.s(" Isotope------------------------------").b(&self.zabcdi.clone()).nl();
            t.s(" Fractional Abundance-----------------").b(&f1).nl();
            t.s(" LFW (Fission Widths)-----------------").i(self.lfw, 11).s(fislst[(lfwo - 1) as usize]).nl();
            t.s(" Number of Energy Ranges--------------").i(self.ner, 11).nl();
            self.e.both(&t);
            if is == self.nis && !((abnsum - 1.0).abs() <= 0.001) {
                let mut t = L::new();
                t.s(&rule('=', 78)).nl();
                warn7(&mut t);
                t.s(" For ENDF/B Evaluations the Fractional Abundance is Defined").nl();
                t.s(" to be the Fraction of Each Isotope in the Evaluation.").nl();
                t.s(" It is NOT the Naturally Occurring Isotopic Abundance").nl();
                t.s(" Unless the Evaluation Contains Data for ALL Isotopes of").nl();
                t.s(" an Element. For Any Evaluation the Sum of the Fractional").nl();
                t.s(" Abundances for All Isotopes Included in the Evaluation").nl();
                t.s(" Should be 1.0.").nl();
                if self.nis == 1 {
                    t.s(" For this Evaluation there is Only ONE Isotope").nl();
                    t.s(" and the Fractional Abundance is").f(abnsum, 10, 5).s(" Rather Than 1.0.").nl();
                }
                if self.nis > 1 {
                    t.s(" For this Evaluation the Sum of the Fractional").nl();
                    t.s(" Abundances is").f(abnsum, 10, 5).s(" Rather than 1.0.").nl();
                }
                t.s(" Either You are Doing this on Purpose for Some Special").nl();
                t.s(" Application or Else the ENDF/B Data is Incorrect.").nl();
                t.s(" This Program will Continue with the Calculations Asuuming").nl();
                t.s(" that the Abundances Read from the Evaluation are Correct.").nl();
                t.s(" Check ENDF/B Data and Correct the Fractional Abundances.").nl();
                self.e.lst(&t);
                self.e.tty(&t);
            }
            // 20
            for _ie in 1..=self.ner {
                let c = self.e.cardi();
                self.elx = c.c1;
                self.ehx = c.c2;
                self.lruin = c.l1;
                self.lrf = c.l2;
                self.e.ld.n1 = c.n1;
                self.e.ld.n2 = c.n2;
                self.lrfin = self.lrf;
                if self.nsect > 0 {
                    for m in 1..=self.nsect as usize {
                        let (el, eh, demin) = (self.el[m], self.eh[m], self.demin);
                        if (self.elx - el).abs() <= demin * el {
                            self.elx = el;
                        }
                        if (self.ehx - eh).abs() <= demin * eh {
                            self.ehx = eh;
                        }
                        if (self.elx - eh).abs() <= demin * eh {
                            self.elx = eh;
                        }
                        if (self.ehx - el).abs() <= demin * el {
                            self.ehx = el;
                        }
                    }
                }
                // 40
                self.nro = self.e.ld.n1;
                self.naps = self.e.ld.n2;
                let mut lruout = self.lruin;
                if self.iverse != 6 && lruout >= 0 && lruout <= 2 {
                    lruout += 3;
                }
                self.lru = self.lruin;
                if self.lru > 2 {
                    self.lru -= 3;
                }
                let mut lrulst = self.lruin + 1;
                if self.lruin >= 3 && self.lruin <= 5 {
                    lrulst -= 3;
                }
                if self.lruin < 0 || self.lruin > 5 {
                    self.lruin = 4;
                }
                let mut f = [[b' '; 11]; 2];
                out9(self.elx, &mut f[0]);
                out9(self.ehx, &mut f[1]);
                let mut t = L::new();
                t.s(&rule('=', 78)).nl();
                t.s(" Lower Limit of the Energy Range------").b(&f[0]).s(" eV").nl();
                t.s(" Upper Limit of the Energy Range------").b(&f[1]).s(" eV").nl();
                t.s(" LRU (Type of Region)-----------------")
                    .i(self.lruin, 11)
                    .s(reglst[((lrulst - 1).clamp(0, 3)) as usize])
                    .nl();
                self.e.both(&t);
                let lrf = self.lrf;
                if self.lru == 1 {
                    let mut lrflst = lrf;
                    if lrf < 1 || lrf > 7 {
                        lrflst = 8;
                    }
                    let mut t = L::new();
                    t.s(" LRF (Type of Resolved Parameters)----").i(lrf, 11).s(rtype[(lrflst - 1) as usize]).nl();
                    self.e.both(&t);
                } else if self.lru == 2 {
                    let mut lrflst = 4;
                    if lrf == 1 && self.lfw == 0 {
                        lrflst = 1;
                    }
                    if lrf == 1 && self.lfw == 1 {
                        lrflst = 2;
                    }
                    if lrf == 2 {
                        lrflst = 3;
                    }
                    let mut t = L::new();
                    t.s(" LRF (Energy Dependence of Widths)----").i(lrf, 11).s(utype[(lrflst - 1) as usize]).nl();
                    self.e.both(&t);
                }
                // 70
                let mut knro = self.nro + 1;
                if self.nro < 0 || self.nro > 1 {
                    knro = 3;
                }
                let mut t = L::new();
                t.s(" NRO (Scattering Radius)--------------").i(self.nro, 11).x(1).s(holnro[(knro - 1) as usize]).nl();
                self.e.both(&t);
                let mut knaps = self.naps + 1;
                if knaps == 3 {
                    knaps = 2;
                }
                if self.naps < 0 || self.naps > 2 {
                    knaps = 3;
                }
                let mut t = L::new();
                t.s(" NAPS (Channel Radius)----------------")
                    .i(self.naps, 11)
                    .x(1)
                    .s(holnap[(knaps - 1) as usize])
                    .nl();
                self.e.both(&t);
                if self.lruin >= 3 && self.lruin <= 5 {
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl();
                    warn7(&mut t);
                    t.s(" Note, LRU=").i(self.lruin, 2).s(" Indicates that the Resonance Contribution").nl();
                    t.s(" has Already been Added to the Cross Sections. This Section").nl();
                    t.s(" will be Read, but Ignored in All Resonance Calculations.").nl();
                    self.e.both(&t);
                }
                let mut ok = false;
                if self.elx < self.ehx {
                    if self.elx >= eminl && self.elx <= self.emax && self.ehx >= eminl && self.ehx <= self.emax {
                        ok = true;
                    } else {
                        if self.elx < self.emin {
                            self.elx = self.emin;
                        }
                        if self.elx > self.emax {
                            self.elx = self.emax;
                        }
                        if self.ehx < self.emin {
                            self.ehx = self.emin;
                        }
                        if self.ehx > self.emax {
                            self.ehx = self.emax;
                        }
                        let mut f = [[b' '; 11]; 2];
                        out9(self.emin, &mut f[0]);
                        out9(self.emax, &mut f[1]);
                        let mut t = L::new();
                        warn7(&mut t);
                        t.s(" Program Expects Resonance Region Between ").b(&f[0]).s(" and").b(&f[1]).s(" eV.").nl();
                        self.e.both(&t);
                        out9(self.elx, &mut f[0]);
                        out9(self.ehx, &mut f[1]);
                        let mut t = L::new();
                        t.s(" Program Will Truncate Resonance Region to").b(&f[0]).s(" and").b(&f[1]).s(" eV.").nl();
                        t.s(" Check Evaluated Data.").nl().s(&rule('=', 78)).nl();
                        self.e.both(&t);
                        if self.elx < self.ehx {
                            ok = true;
                        }
                    }
                }
                if !ok {
                    let mut t = L::new();
                    t.nl().nl().nl().s(" ERROR - Resonance Region Energy Limits MUST be in").nl();
                    t.s("            Ascending Energy Order.").nl();
                    t.s("            Execution Terminated.").nl().nl().nl().nl();
                    self.e.both(&t);
                    self.e.enderror();
                }
                // 100
                let mut c = Card {
                    c1: self.elx,
                    c2: self.ehx,
                    l1: lruout,
                    l2: self.lrf,
                    n1: self.e.ld.n1,
                    n2: self.e.ld.n2,
                    ..Default::default()
                };
                self.e.cardo(&mut c);
                if self.nro == 1 {
                    self.rdap();
                }
                if !(self.lruin >= 0 && self.lruin <= 5) {
                    let mut t = L::new();
                    t.nl().nl().nl().s(" ERROR - Illegal LRU=").i(self.lruin, 5).s(" (Expect 0 to 5).").nl();
                    t.s("         Cannot Determine Format of ENDF/B Data.").nl();
                    t.s("         Execution Terminated.").nl().nl().nl().nl();
                    self.e.both(&t);
                    self.e.enderror();
                }
                if self.lru == 0 {
                    // 180
                    let c = self.cio();
                    self.spi = c.c1;
                    self.ap = c.c2;
                    self.leader_set_l(&c);
                    let mut f = [[b' '; 11]; 2];
                    out9(self.spi, &mut f[0]);
                    out9(self.ap, &mut f[1]);
                    // FORMAT 530 gets FIELD(1..2,1), FIELD(1..2,2): four characters
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl().s(" No Parameters").nl().s(&rule('=', 78)).nl();
                    t.s(" Nuclear Spin of Target---------------").b(&f[0][0..2]).b(&f[1][0..2]).nl();
                    self.e.both(&t);
                    continue;
                }
                if self.lru == 1 {
                    if !(self.lrf >= 1 && self.lrf <= 7) {
                        let mut t = L::new();
                        t.nl().nl().nl().s(" ERROR - Illegal LRF=").i(self.lrf, 5).s(" (Expect 1 to 7).").nl();
                        t.s("         Cannot Determine Format of ENDF/B Data").nl();
                        t.s("         Execution Terminated").nl().nl().nl().nl();
                        self.e.both(&t);
                        self.e.enderror();
                    }
                } else if self.lru == 2 {
                    let mut lrflst = 4;
                    if self.lrf == 1 && self.lfw == 0 {
                        lrflst = 1;
                    }
                    if self.lrf == 1 && self.lfw == 1 {
                        lrflst = 2;
                    }
                    if self.lrf == 2 {
                        lrflst = 3;
                    }
                    if lrflst == 4 {
                        let mut t = L::new();
                        t.nl()
                            .nl()
                            .nl()
                            .s(" ERROR - Illegal LRF=")
                            .i(self.lrf, 5)
                            .s(" LFW=")
                            .i(self.lfw, 5)
                            .s(" Combination")
                            .nl();
                        t.s("         (Expect LRF=1,LFW=0 OR LRF=1,LFW=1 OR LRF=2)").nl();
                        t.s("         Cannot Determine Format of ENDF/B Data").nl();
                        t.s("         Execution Terminated").nl().nl().nl().nl();
                        self.e.both(&t);
                        self.e.enderror();
                    }
                }
                // 160
                if knro == 3 {
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl();
                    warn7(&mut t);
                    t.s(" WARNING - NRO=").i(self.nro, 5).s(" (Illegal Value)").nl();
                    t.x(10).s(" in Order to Continue this Program will Set NRO=0").nl();
                    t.s(" WARNING - This May Result in Errors - Check ENDF/B Data.").nl();
                    self.e.both(&t);
                    self.nro = 0;
                }
                if knaps == 3 {
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl();
                    warn7(&mut t);
                    t.s(" WARNING - NAPS=").i(self.naps, 5).s(" (Illegal Value)").nl();
                    t.x(10).s(" In Order to Continue this Program will Set NAPS=0").nl();
                    t.s(" WARNING - This May Result in Errors - Check ENDF/B Data.").nl();
                    self.e.both(&t);
                    self.naps = 0;
                }
                // 190
                let nsecti = self.nsect;
                let nodesi = self.nodes;
                let lhii = self.lhi;
                if self.lru == 2 {
                    self.rdur();
                } else {
                    match self.lrf {
                        1 | 2 => self.rdbw(),
                        3 => self.rdrm1(),
                        4 => self.rdaa(),
                        5 => self.rdgrm(),
                        6 => self.rdhrf(),
                        7 => self.rdrml(),
                        _ => {}
                    }
                }
                // 270
                if self.lruin != 1 && self.lruin != 2 {
                    self.nsect = nsecti;
                    self.nodes = nodesi;
                    self.lhi = lhii;
                    continue;
                }
                let (ex, eh, emin, emax) = (self.elx, self.ehx, self.emin, self.emax);
                self.noodle(ex, 0.0, emin, emax);
                self.noodle(eh, 0.0, emin, emax);
            }
            // after the energy ranges of this isotope
            let mut t = L::new();
            let w540 = |t: &mut L, lfw: i32| {
                t.s(&rule('=', 78)).nl();
                warn7(t);
                t.s(" WARNING - LFW=").i(lfw, 2).s(" (Indicates NO Fission Widths Given).").nl();
                t.s("           but Fission Data Read are NOT ZERO. Will Ignor").nl();
                t.s("           LFW and Assume Data Read is Correct.").nl().s(&rule('=', 78)).nl();
            };
            let w550 = |t: &mut L, lfw: i32| {
                t.s(&rule('=', 78)).nl();
                warn7(t);
                t.s(" WARNING - LFW=").i(lfw, 2).s(" (Indicates Fission Widths Given).").nl();
                t.s("           but Fission Data Read are ALL ZERO. Will Ignor").nl();
                t.s("           LFW and Assume Data Read is Correct.").nl().s(&rule('=', 78)).nl();
            };
            if self.lfw == 0 && self.lfwx > 0 {
                w540(&mut t, self.lfw);
            }
            if self.lfw > 0 && self.lfwx == 0 {
                w550(&mut t, self.lfw);
            }
            self.e.lst(&t);
            self.e.tty(&t);
            if self.mt451 > 0 {
                let mut t = L::new();
                if self.lfi == 0 && self.lfwx > 0 {
                    t.s(&rule('=', 78)).nl();
                    warn7(&mut t);
                    t.s(" WARNING - LFI=")
                        .i(self.lfi, 2)
                        .s(" from MF=1, MT=451 (Indicates Material is NOT Fissile)")
                        .nl();
                    t.s("           but Fission Data Read are NOT ZERO. Will Ignor LFI and Assume").nl();
                    t.s("           Data Read is Correct.").nl().s(&rule('=', 78)).nl();
                }
                if self.lfi > 0 && self.lfwx == 0 {
                    t.s(&rule('=', 78)).nl();
                    warn7(&mut t);
                    t.s(" WARNING - LFI=").i(self.lfi, 2).s(" from MF=1, MT=451 (Indicates Material is Fissile)").nl();
                    t.s("           but Fission Data Read are ALL ZERO. Will Ignor LFI and Assume").nl();
                    t.s("           Data Read is Correct.").nl().s(&rule('=', 78)).nl();
                }
                self.e.lst(&t);
                self.e.tty(&t);
            }
            // 310
            if self.lfwx > 0 {
                self.lfwsum = 1;
            }
            if self.lfwsum > 0 || self.lfwx > 0 {
                self.lfwx = 1;
            }
        }
        self.rmback2();
        self.listrmbk();
        self.e.copyf();
        if self.nsect <= 0 {
            return;
        }
        let mut irange = 0usize;
        for is in 1..=self.nsect as usize {
            let mut eltnow = self.el[is];
            let mut ehtnow = self.eh[is];
            if eltnow < self.emin {
                eltnow = self.emin;
            }
            if ehtnow > self.emax {
                ehtnow = self.emax;
            }
            if eltnow >= ehtnow {
                continue;
            }
            let mut dup = false;
            if irange >= 2 {
                let mut i = 1;
                while i <= irange {
                    if eltnow == self.erange[i] && ehtnow == self.erange[i + 1] {
                        dup = true;
                        break;
                    }
                    i += 2;
                }
            }
            if dup {
                continue;
            }
            irange += 1;
            self.erange[irange] = eltnow;
            irange += 1;
            self.erange[irange] = ehtnow;
        }
        sortd(&mut self.erange[1..], irange);
        self.nrange = 1;
        for is in 2..=irange {
            let nr = self.nrange as usize;
            if (self.erange[is] - self.erange[nr]).abs() <= (self.demin * self.erange[nr]).abs() {
                continue;
            }
            self.nrange += 1;
            self.erange[self.nrange as usize] = self.erange[is];
        }
        let (e1, en) = (self.erange[1], self.erange[self.nrange as usize]);
        self.noodle(etherm, 0.0, e1, en);
        let mut in1 = 1i32;
        let mut in2 = 1i32;
        for ir in 2..=self.nrange {
            self.irange = ir;
            if in1 < self.nodes {
                let mut found = false;
                in2 = in1;
                while in2 <= self.nodes {
                    if self.b[x_enode(in2)] >= self.erange[ir as usize] {
                        found = true;
                        break;
                    }
                    in2 += 1;
                }
                if !found {
                    in2 = self.nodes;
                }
            }
            self.nodlow[ir as usize] = in1;
            self.nodhi[ir as usize] = in2;
            in1 = in2;
        }
        self.irange = self.nrange + 1;
    }

    /// CARDIO(SPI,AP,L1,L2,N1,N2): L1..N2 to LEADER
    fn leader_set_l(&mut self, c: &Card) {
        let ld = &mut self.e.ld;
        ld.l1 = c.l1;
        ld.l2 = c.l2;
        ld.n1 = c.n1;
        ld.n2 = c.n2;
    }

    /// `WARNRRR` / `WARNURR`
    pub(crate) fn warn_rr(&mut self, ereslast: f64, unres: bool) {
        if ereslast >= self.ehx {
            return;
        }
        let mut f = [[b' '; 11]; 2];
        out9(ereslast, &mut f[0]);
        out9(self.ehx, &mut f[1]);
        let mut t = L::new();
        t.s(&rule('-', 78)).nl();
        if unres {
            // FORMAT without '/' before the second line
            t.s(" WARNING - Above (L, j) sequence tabulates resonances up to").b(&f[0]);
            t.s("           Does not span the entire Unresolved Region up to").b(&f[1]).nl();
        } else {
            t.s(" WARNING - Above (L, j) sequence tabulates resonances up to").b(&f[0]).nl();
            t.s("           Does not span the entire Resolved Region up to  ").b(&f[1]).nl();
        }
        self.e.lst(&t);
        self.e.tty(&t);
    }

    fn sect_rho(&mut self, ak1: f64) {
        let ns = self.nsect as usize;
        if self.nro > 0 {
            self.nrho[ns] = self.numrho;
            let nr = self.numrho as usize;
            let inx3 = self.inxrho[nr][3];
            let inx4 = self.inxrho[nr][4];
            for i in inx3..=inx4 {
                self.rhotab[i as usize] = self.aptab[i as usize] * ak1;
            }
        }
    }

    fn rs(&self, k: i32, i: i32) -> f64 {
        self.b[x_restab(k, i)]
    }
    fn set_rs(&mut self, k: i32, i: i32, v: f64) {
        self.b[x_restab(k, i)] = v;
    }

    /// `RDBW`: single and multi-level Breit-Wigner parameters.
    fn rdbw(&mut self) {
        let lrxhol: [&str; 3] = [
            "(No Competitive Widths)                 ",
            "(WARNING - Defined LC=LRX-1)            ",
            "(ERROR - < 0 Illegal - Will Assume = 0) ",
        ];
        let mut negsum = 0;
        let c = self.cio();
        self.spi = c.c1;
        self.ap = c.c2;
        self.e.ld.l1 = c.l1;
        self.e.ld.l2 = c.l2;
        self.nls = c.n1;
        self.e.ld.n2 = c.n2;
        let mut f = [[b' '; 11]; 7];
        out9(self.spi, &mut f[0]);
        let mut t = L::new();
        if self.nro != 0 {
            t.s(&rule('=', 78)).nl();
            t.s(" Nuclear Spin of Target---------------").b(&f[0]).nl();
            t.s(" Energy Dependent Scattering Radius---(LISTED ABOVE)").nl();
            t.s(" Number of L Values-------------------").i(self.nls, 11).nl();
        } else {
            out9(self.ap, &mut f[1]);
            t.s(&rule('=', 78)).nl();
            t.s(" Nuclear Spin of Target---------------").b(&f[0]).nl();
            t.s(" Effective Scattering Radius (A+)-----").b(&f[1]).nl();
            t.s(" Number of L Values-------------------").i(self.nls, 11).nl();
        }
        self.e.both(&t);
        for _il in 1..=self.nls {
            let c = self.cio();
            self.awri = c.c1;
            self.qx = c.c2;
            let lnow = c.l1;
            let mut lrx = c.l2;
            let nrs6x = c.n1;
            self.nrs = c.n2;
            let mut lrxout = 1;
            if lrx > 0 {
                lrxout = 2;
            }
            if lrx < 0 {
                lrxout = 3;
            }
            out9(self.awri, &mut f[0]);
            out9(self.qx, &mut f[1]);
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" Atomic Weight Ratio of Isotope-------").b(&f[0]).nl();
            t.s(" Competitive Reaction Q Value---------").b(&f[1]).s(" eV").nl();
            t.s(" Angular Momentum (L)-----------------").i(lnow, 11).nl();
            t.s(" LRX (Competitive Widths)-------------").i(lrx, 11).x(1).s(lrxhol[(lrxout - 1) as usize]).nl();
            self.e.both(&t);
            if lrx < 0 {
                lrx = 0;
            }
            if lrx > 0 {
                let mut t = L::new();
                t.s(" LC (Competitive L Value: LRX-1)------").i(lrx - 1, 11).nl();
                self.e.both(&t);
            }
            let mut t = L::new();
            t.s(" Number of Resonances-----------------").i(self.nrs, 11).nl();
            self.e.both(&t);
            self.setj(lnow);
            let mut lrxin = 0;
            let mut lrxneg = 0;
            self.limit1(1);
            let awricm = self.awri / (self.awri + self.one);
            let apx = if self.naps != 0 { self.ap } else { C3 * pow(C4 * self.awri, self.one / self.three) + C5 };
            let ak1 = C6 * awricm;
            let ak2 = ak1 * ak1;
            let ns = self.nsect as usize;
            self.beta[ns] = self.pi * self.abn / ak2;
            self.rhox2[ns] = apx * apx * ak2;
            self.rhop1[ns] = self.ap * ak1;
            self.el[ns] = self.elx;
            self.eh[ns] = self.ehx;
            self.qvalue[ns] = self.qx / awricm;
            self.nlow[ns] = self.low;
            self.nhigh[ns] = self.lhi;
            self.lvalue[ns] = lnow;
            self.lfwl[ns] = 0;
            self.potl[ns] = (4 * lnow + 2) as f64;
            self.addl[ns] = 0.0;
            self.lrxtab[ns] = lrx;
            self.naptab[ns] = self.naps;
            self.mode[ns] = self.lrf;
            self.sect_rho(ak1);
            let low = self.low;
            self.lispar6(low, nrs6x);
            if self.imedit != 0 {
                let mut t = L::new();
                t.s(&rule('=', 78)).nl();
                if self.lrf == 1 {
                    t.s(" Single Level Breit-Wigner Resonance Parameters").nl();
                } else {
                    t.s(" Multi-Level Breit-Wigner Resonance Parameters").nl();
                }
                t.s(&rule('=', 78)).nl();
                t.s("      Energy  J Value      Total    Neutron    Capture    Fission Competition").nl();
                t.x(8).s("(eV)").x(9).rep(4, "       (eV)").x(8).s("(eV)").nl().s(&rule('=', 78)).nl();
                if self.lrf == 1 || self.lrf == 2 {
                    self.e.both(&t);
                }
            }
            // 50
            let (low, lhi) = (self.low, self.lhi);
            self.order(low, lhi);
            let mut ajnow = self.rs(2, low);
            let mut gj = 0.0f64;
            let lrf = self.lrf;
            self.checkj(ajnow, lnow, &mut gj, lrf);
            for jr in low..=lhi {
                if self.lrfin == 3 {
                    let w3 = self.rs(3, jr).abs();
                    let w4 = self.rs(4, jr).abs();
                    let w5 = self.rs(5, jr).abs();
                    let w6 = self.rs(6, jr).abs();
                    self.set_rs(6, jr, w5 + w6);
                    self.set_rs(5, jr, w4);
                    self.set_rs(4, jr, w3);
                    self.set_rs(3, jr, w3 + w4 + w5 + w6);
                }
                if self.rs(6, jr).abs() != 0.0 {
                    self.lfwx = 1;
                }
                if self.rs(6, jr).abs() != 0.0 {
                    self.lfwl[ns] += 1;
                }
                if !((ajnow - self.rs(2, jr)).abs() <= 0.01) {
                    let e = self.rs(1, jr - 1);
                    self.warn_rr(e, false);
                    ajnow = self.rs(2, jr);
                    self.checkj(ajnow, lnow, &mut gj, lrf);
                    if self.imedit != 0 {
                        let mut t = L::new();
                        t.s(&rule('-', 78)).nl();
                        self.e.lst(&t);
                    }
                }
                // 60
                let mut gamc = self.rs(3, jr) - (self.rs(4, jr) + self.rs(5, jr) + self.rs(6, jr));
                if gamc.abs() <= 0.00001 * self.rs(3, jr) {
                    gamc = 0.0;
                }
                if gamc < 0.0 {
                    lrxneg += 1;
                }
                if gamc != 0.0 {
                    lrxin += 1;
                }
                let mut negres = 0;
                for i in 3..=6 {
                    if self.rs(i, jr) < 0.0 {
                        negres += 1;
                    }
                }
                if !(self.imedit == 0 && negres == 0) {
                    for i in 1..=6 {
                        out9(self.rs(i, jr), &mut f[(i - 1) as usize]);
                    }
                    out9(gamc, &mut f[6]);
                    let mut t = L::new();
                    t.s(" ")
                        .b(&f[0])
                        .f(self.rs(2, jr), 7, 2)
                        .x(2)
                        .b(&f[2])
                        .b(&f[3])
                        .b(&f[4])
                        .b(&f[5])
                        .x(1)
                        .b(&f[6])
                        .nl();
                    self.e.lst(&t);
                    if negres > 0 {
                        negsum += negres;
                        self.e.tty(&t);
                        let mut t = L::new();
                        t.s(" ERROR - ").i(negres, 1).s(" Negative Widths").nl();
                        self.e.tty(&t);
                        self.e.lst(&t);
                    }
                }
                // 90
                self.b[x_resjtab(jr)] = self.rs(2, jr);
                self.set_rs(2, jr, gj);
                if self.nro == 1 && self.naps == 1 {
                    let erabs = self.rs(1, jr).abs();
                    let k = self.nsect;
                    self.setrho1(erabs, k);
                }
                if lrx > 0 && gamc > 0.0 {
                    let rhoz2 = (self.rs(1, jr).abs() + self.qvalue[ns]).abs() * self.rhox2[ns];
                    let penfacc = self.facts3(lrx - 1, rhoz2);
                    if penfacc != 0.0 {
                        self.set_rs(3, jr, gamc / penfacc);
                    } else {
                        self.set_rs(3, jr, 0.0);
                    }
                } else {
                    self.set_rs(3, jr, 0.0);
                }
                // 110
                let rho2x = self.rs(1, jr).abs() * self.rhox2[ns];
                let (sf2, penfac) = self.facts2(self.lvalue[ns], rho2x);
                self.b[x_shift2(jr)] = sf2;
                if penfac != 0.0 {
                    let v = self.rs(4, jr) / penfac;
                    self.set_rs(4, jr, v);
                } else {
                    self.set_rs(4, jr, 0.0);
                }
            }
            let e = self.rs(1, lhi);
            self.warn_rr(e, false);
            let mut t = L::new();
            if lrx == 0 && lrxin > 0 {
                t.s(&rule('=', 78)).nl();
                warn7(&mut t);
                t.s(" LRX=0 IndicateS ALL Competitive Widths Should be ZERO and").nl();
                t.s(" Data Should have Total Width = (Elastic+Capture+Fission).").nl();
                t.i(lrxin, 5).s(" Resonances do NOT Satisfy this Condition.").nl();
                t.s(" This Program will Assume that LRX is Correct and that ALL").nl();
                t.s(" Competitive Widths are ZERO and will Define the Total Width").nl();
                t.s(" to be the Sum of Elastic+Capture+Fission for ALL Resonances.").nl();
                t.s(" Check Evaluated Data. Correct Either Sum of Widths or LRX.").nl();
            }
            if lrx > 0 && lrxneg > 0 {
                t.s(&rule('=', 78)).nl();
                warn7(&mut t);
                t.s(" LRX=1 Indicates Competitive Widths Present.").nl();
                t.i(lrxneg, 5).s(" Competitive Widths are Negative.").nl();
                t.s(" Will Set ALL Negative Competitive Widths Equal to ZERO.").nl();
                t.s(" Check Evaluated Data. Correct Either Sum of Widths or LRX.").nl();
            }
            if lrx > 0 && lrxin == 0 {
                t.s(&rule('=', 78)).nl();
                warn7(&mut t);
                t.s(" LRX=1 Indicates Competitive Widths Present.").nl();
                t.s(" There are NO Positive Competitive Widths.").nl();
                t.s(" Will Assume Competitive Widths are ALL ZERO.").nl();
                t.s(" Check Evaluated Data. Correct Either Sum of Widths or LRX.").nl();
            }
            self.e.lst(&t);
            if lrxin == 0 {
                self.lrxtab[ns] = 0;
            }
            if self.lrf == 2 {
                let lsect = self.nsect;
                self.missingj(lnow, lsect);
            }
        }
        if negsum > 0 {
            let mut t = L::new();
            t.nl()
                .nl()
                .nl()
                .s(" ERROR - Execution Terminated because of")
                .i(negsum, 8)
                .s(" Negative Widths.")
                .nl()
                .nl()
                .nl()
                .nl();
            self.e.tty(&t);
            self.e.lst(&t);
            self.e.enderror();
        }
    }

    /// `RDRM1`: Reich-Moore parameters.
    fn rdrm1(&mut self) {
        let allow = 0.01f64;
        let mut negsum = 0;
        let mut nocapsum = 0;
        let mut imold = 1;
        let c = self.cio();
        self.spi = c.c1;
        self.ap = c.c2;
        self.e.ld.l1 = c.l1;
        self.e.ld.l2 = c.l2;
        self.nls = c.n1;
        self.e.ld.n2 = c.n2;
        let mut f = [[b' '; 11]; 7];
        out9(self.spi, &mut f[0]);
        out9(self.ap, &mut f[1]);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Nuclear Spin of Target---------------").b(&f[0]).nl();
        t.s(" Scattering Radius--------------------").b(&f[1]).nl();
        t.s(" Number of L Values-------------------").i(self.nls, 11).nl();
        self.e.both(&t);
        for _il in 1..=self.nls {
            let c = self.cio();
            self.awri = c.c1;
            let mut apl = c.c2;
            let lnow = c.l1;
            self.e.ld.l2 = c.l2;
            let nrs6x = c.n1;
            self.nrs = c.n2;
            let awricm = self.awri / (self.awri + self.one);
            out9(self.awri, &mut f[0]);
            out9(apl, &mut f[1]);
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" Atomic Weight Ratio of Isotope-------").b(&f[0]).nl();
            t.s(" L Dependent Scattering Radius--------").b(&f[1]).nl();
            t.s(" Angular Momentum (L)-----------------").i(lnow, 11).nl();
            t.s(" Number of Resonances-----------------").i(self.nrs, 11).nl();
            self.e.both(&t);
            if !(apl > 0.0) {
                apl = self.ap;
                out9(apl, &mut f[1]);
                let mut t = L::new();
                warn7(&mut t);
                t.s(" L Dependent Scattering Radius in the Evaluation is ZERO.").nl();
                t.s(" Have Defined it to be Equal to the Scattering Radius").b(&f[1]).nl();
                t.s(" (see, ENDF/B-6 Formats and Procedures Manual, page 2.11)").nl();
                self.e.both(&t);
            }
            self.setj(lnow);
            self.limit1(1);
            let apx = if self.naps != 0 { apl } else { C3 * pow(C4 * self.awri, self.one / self.three) + C5 };
            let ak1 = C6 * awricm;
            let ak2 = ak1 * ak1;
            let ns = self.nsect as usize;
            self.beta[ns] = self.pi * self.abn / ak2;
            self.rhox2[ns] = apx * apx * ak2;
            self.rhop1[ns] = apl * ak1;
            self.el[ns] = self.elx;
            self.eh[ns] = self.ehx;
            self.nlow[ns] = self.low;
            self.nhigh[ns] = self.lhi;
            self.lvalue[ns] = lnow;
            self.lfwl[ns] = 0;
            self.potl[ns] = (4 * lnow + 2) as f64;
            self.addl[ns] = 0.0;
            self.naptab[ns] = self.naps;
            self.mode[ns] = self.lrf;
            self.sect_rho(ak1);
            let low = self.low;
            self.lispar6(low, nrs6x);
            if self.imedit != 0 {
                let mut t = L::new();
                t.s(&rule('=', 78)).nl().s(" Reich-Moore Resonance Parameters").nl().s(&rule('=', 78)).nl();
                t.s("      Energy  J Value    Neutron    Capture  Fission-1  Fission-2").nl();
                t.x(8).s("(eV)").x(9).rep(4, "       (eV)").nl().s(&rule('=', 78)).nl();
                self.e.lst(&t);
            }
            let (low, lhi) = (self.low, self.lhi);
            self.order(low, lhi);
            let mut ajnow = self.rs(2, low);
            let mut gj = 0.0f64;
            self.checkj(ajnow, lnow, &mut gj, 2);
            for jr in low..=lhi {
                if !((ajnow - self.rs(2, jr)).abs() <= 0.01) {
                    let e = self.rs(1, jr - 1);
                    self.warn_rr(e, false);
                    ajnow = self.rs(2, jr);
                    self.checkj(ajnow, lnow, &mut gj, 2);
                    if self.imedit != 0 {
                        let mut t = L::new();
                        t.s(&rule('-', 78)).nl();
                        self.e.lst(&t);
                    }
                }
                // 40
                let mut negres = 0;
                let mut nocapt = 0;
                for i in 3..=4 {
                    if self.rs(i, jr) < 0.0 {
                        negres += 1;
                    }
                }
                if self.rs(4, jr) <= 0.0 {
                    nocapt = 1;
                }
                if !(self.imedit == 0 && negres == 0) {
                    for i in 1..=6 {
                        out9(self.rs(i, jr), &mut f[(i - 1) as usize]);
                    }
                    let mut t = L::new();
                    t.s(" ").b(&f[0]).f(self.rs(2, jr), 7, 2).x(2).b(&f[2]).b(&f[3]).b(&f[4]).b(&f[5]).nl();
                    self.e.lst(&t);
                    if negres > 0 {
                        negsum += negres;
                        self.e.lst(&t);
                        let mut m = L::new();
                        m.s(" ERROR - ").i(negres, 1).s(" Negative Widths").nl();
                        self.e.tty(&m);
                        self.e.lst(&m);
                    }
                    if nocapt > 0 {
                        nocapsum += nocapt;
                        self.e.lst(&t);
                        let mut m = L::new();
                        m.s(" ERROR - Capture MUST be Positive").nl();
                        self.e.tty(&m);
                        self.e.lst(&m);
                    }
                }
                // 80
                if imold > 0 {
                    if (self.rs(3, jr) - (self.rs(4, jr) + self.rs(5, jr))).abs() > (allow * self.rs(3, jr)).abs()
                        || self.rs(6, jr).abs() != 0.0
                    {
                        imold = 0;
                    }
                }
                // 100
                self.b[x_resjtab(jr)] = self.rs(2, jr);
                self.set_rs(2, jr, gj);
                let mut gamf1 = sqrt((0.5 * self.rs(5, jr)).abs());
                if self.rs(5, jr) < 0.0 {
                    gamf1 = -gamf1;
                }
                self.set_rs(5, jr, gamf1);
                let mut gamf2 = sqrt((0.5 * self.rs(6, jr)).abs());
                if self.rs(6, jr) < 0.0 {
                    gamf2 = -gamf2;
                }
                self.set_rs(6, jr, gamf2);
                if gamf1 != 0.0 || gamf2 != 0.0 {
                    self.lfwx = 1;
                    self.lfwl[ns] += 1;
                }
                if gamf1 != 0.0 && gamf2 != 0.0 {
                    self.rd.imboth += 1;
                }
                let erabs = self.rs(1, jr).abs();
                if self.nro == 1 && self.naps == 1 {
                    let k = self.nsect;
                    self.setrho1(erabs, k);
                }
                let rho2x = erabs * self.rhox2[ns];
                let penfac = self.facts3(self.lvalue[ns], rho2x);
                if penfac != 0.0 {
                    let v = 0.5 * self.rs(3, jr) / penfac;
                    self.set_rs(3, jr, v);
                } else {
                    self.set_rs(3, jr, 0.0);
                }
                let v = 0.5 * self.rs(4, jr);
                self.set_rs(4, jr, v);
            }
            let e = self.rs(1, lhi);
            self.warn_rr(e, false);
            let lsect = self.nsect;
            self.missingj(lnow, lsect);
            let iii = (self.nhigh[ns] - self.nlow[ns]) + 1;
            let mut t = L::new();
            t.s(&rule('-', 78)).nl().s(" Summary of the Above Section").nl().s(&rule('-', 78)).nl();
            t.s(" Section Number.........--------------").i(self.nsect, 11).nl();
            t.s(" L Value................--------------").i(self.lvalue[ns], 11).nl();
            t.s(" Total Number of Resonances-----------").i(iii, 11).nl();
            t.s(" Number With Non-ZERO Fission Width---").i(self.lfwl[ns], 11).nl();
            t.s(" Number With 2 Non-ZERO Fission Widths").i(self.rd.imboth, 11).nl();
            self.e.both(&t);
        }
        if imold > 0 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR").nl();
            t.s(" Data are in the Preliminary ENDF/B-6 Format, which is No").nl();
            t.s(" Longer Used. Data MUST be Reformated to Comform to the").nl();
            t.s(" Current ENDF/B-6 Reich-Moore Format Before it can be").nl();
            t.s(" Processed by this Program. Execution Terminated.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        if negsum > 0 {
            let mut t = L::new();
            t.nl()
                .nl()
                .nl()
                .s(" ERROR - Execution Terminated because of")
                .i(negsum, 8)
                .s(" Negative Widths.")
                .nl()
                .nl()
                .nl()
                .nl();
            self.e.tty(&t);
            self.e.lst(&t);
            self.e.enderror();
        }
        if nocapsum > 0 {
            let mut t = L::new();
            t.nl()
                .nl()
                .nl()
                .s(" Execution Terminated because of No Capture in")
                .i(nocapsum, 8)
                .s(" Resonances.")
                .nl()
                .nl()
                .nl()
                .nl();
            self.e.tty(&t);
            self.e.lst(&t);
            self.e.enderror();
        }
    }

    /// LISTIO of n values into RESTAB(1..,k) (column k).
    fn listio_restab(&mut self, k: i32, n: i32) {
        let mut x = vec![0.0f64; n.max(0) as usize];
        for (i, v) in x.iter_mut().enumerate() {
            *v = self.b[x_restab(1, k) + i];
        }
        self.e.listio(&mut x, n);
        for (i, v) in x.iter().enumerate() {
            self.b[x_restab(1, k) + i] = *v;
        }
    }

    /// `RDAA`: Adler-Adler parameters.
    fn rdaa(&mut self) {
        let reactr: [&[u8; 8]; 3] = [b"Total   ", b"Fission ", b"Capture "];
        let c = self.cio();
        self.spi = c.c1;
        self.ap = c.c2;
        self.e.ld.l1 = c.l1;
        self.e.ld.l2 = c.l2;
        self.nls = c.n1;
        self.e.ld.n2 = c.n2;
        let mut f = [[b' '; 11]; 8];
        out9(self.spi, &mut f[0]);
        out9(self.ap, &mut f[1]);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Nuclear Spin of Target---------------").b(&f[0]).nl();
        t.s(" Effective Scattering Radius (A+)-----").b(&f[1]).nl();
        t.s(" Number of L Values-------------------").i(self.nls, 11).nl();
        self.e.both(&t);
        let c = self.cio();
        self.awri = c.c1;
        let mut xn = c.c2;
        let li = c.l1;
        self.e.ld.l2 = c.l2;
        let _nrs6x = c.n1;
        self.nrs = c.n2;
        out9(self.awri, &mut f[0]);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Atomic Weight Ratio of Isotope-------").b(&f[0]).nl();
        t.s(" LI-----------------------------------").i(li, 11).nl();
        t.s(" Number of Background Sets------------").i(self.nrs, 11).nl();
        self.e.both(&t);
        self.limit1(1);
        let ak1 = C6 * self.awri / (self.awri + self.one);
        let ns = self.nsect as usize;
        self.beta[ns] = self.pi * self.abn / (ak1 * ak1);
        self.rhop1[ns] = self.two * self.ap * ak1;
        self.el[ns] = self.elx;
        self.eh[ns] = self.ehx;
        self.nlow[ns] = self.low;
        self.mode[ns] = self.lrf;
        self.sect_rho(ak1);
        if self.iverse < 5 {
            self.mode[ns] = 8;
        }
        self.lvalue[ns] = li;
        self.naptab[ns] = self.naps;
        self.lhi = self.low + 2;
        let low = self.low;
        for i in low..=self.lhi {
            for k in 1..=6 {
                self.set_rs(k, i, 0.0);
            }
        }
        if self.nrs > 0 {
            match li {
                1 => self.listio_restab(low, 6),
                2 => self.listio_restab(low + 1, 6),
                3 => {
                    self.listio_restab(low, 6);
                    self.listio_restab(low + 1, 6);
                }
                4 => self.listio_restab(low + 2, 6),
                5 => {
                    self.listio_restab(low, 6);
                    self.listio_restab(low + 2, 6);
                }
                6 => {
                    self.listio_restab(low + 1, 6);
                    self.listio_restab(low + 2, 6);
                }
                7 => {
                    self.listio_restab(low, 6);
                    self.listio_restab(low + 1, 6);
                    self.listio_restab(low + 2, 6);
                }
                _ => {}
            }
        }
        // 80
        for i in 1..=6 {
            if self.rs(i, low + 1).abs() != 0.0 {
                self.lfwx = 1;
                self.lfwl[ns] += 1;
            }
        }
        if self.imedit > 0 {
            let mut t = L::new();
            t.s(&rule('=', 78)).nl().s(" Adler-Adler Resonance Parameters").nl().s(&rule('=', 78)).nl();
            t.s(" Background").nl().s(&rule('=', 78)).nl().s(" Reaction");
            t.s("         A1         A2         A3         A4         B1         B2").nl().s(&rule('=', 78)).nl();
            self.e.lst(&t);
            for (r, k) in [(0usize, low), (1, low + 1), (2, low + 2)] {
                let mut t = L::new();
                t.s(" ").a(reactr[r], 8);
                for i in 1..=6 {
                    let mut g = [b' '; 11];
                    out9(self.rs(i, k), &mut g);
                    t.b(&g);
                }
                t.nl();
                self.e.lst(&t);
            }
        }
        // 90
        for _il in 1..=self.nls {
            let c = self.cio();
            xn = c.c1;
            xn = c.c2;
            let lnow = c.l1;
            self.e.ld.l2 = c.l2;
            let njs = c.n1;
            self.e.ld.n2 = c.n2;
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" L Value------------------------------").i(lnow, 11).nl();
            t.s(" Number of J Values-------------------").i(njs, 11).nl();
            self.e.lst(&t);
            for _ij in 1..=njs {
                let c = self.cio();
                let aj = c.c1;
                self.e.ld.c2 = c.c2;
                self.e.ld.l1 = c.l1;
                self.e.ld.l2 = c.l2;
                let nrs12 = c.n1;
                self.nrs = c.n2;
                let mut t = L::new();
                t.s(" J Value------------------------------").x(5).f(aj, 6, 2).nl();
                t.s(" Number of Resonances-----------------").i(self.nrs, 11).nl();
                self.e.lst(&t);
                self.limit1(2);
                let low = self.low;
                self.lispar12(low, nrs12);
                if self.imedit != 0 {
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl().s(" Resonance Parameters").nl().s(&rule('=', 78)).nl().s(" Reaction");
                    t.s("  Resonance HALF-Width  Symmetric Asymmetric").nl();
                    t.x(9).s("   Energy     (eV)      Parameter Parameter").nl();
                    t.x(9).s("    (eV)                  (GRT)     (GIT)  ").nl().s(&rule('=', 78)).nl();
                    self.e.lst(&t);
                }
                for jr in self.low..=self.lhi {
                    if self.rs(7, jr).abs() != 0.0 || self.rs(8, jr).abs() != 0.0 {
                        self.lfwx = 1;
                        self.lfwl[ns] = 1;
                    }
                    if self.imedit == 0 {
                        continue;
                    }
                    for (r, base) in [(0usize, 0), (1, 4), (2, 8)] {
                        let mut t = L::new();
                        t.s(" ").a(reactr[r], 8);
                        for i in 1..=4 {
                            let mut g = [b' '; 11];
                            out9(self.rs(i + base, jr), &mut g);
                            t.b(&g);
                        }
                        t.nl();
                        self.e.lst(&t);
                    }
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl();
                    self.e.lst(&t);
                }
            }
        }
        let _ = xn;
        let ns = self.nsect as usize;
        self.nhigh[ns] = self.lhi;
    }

    /// `RDHRF`: hybrid R-function parameters.
    fn rdhrf(&mut self) {
        let answer: [[&[u8; 4]; 2]; 3] = [[b" (No", b")   "], [b" (Ye", b"s)  "], [b" (ER", b"ROR)"]];
        let mtok = [51, 52, 53, 54, 103, 104, 105, 106, 107];
        let mthol: [[&[u8; 4]; 3]; 10] = [
            [b"Inel", b"asti", b"c   "],
            [b"Inel", b"asti", b"c   "],
            [b"Inel", b"asti", b"c   "],
            [b"Inel", b"asti", b"c   "],
            [b"n,p ", b"    ", b"    "],
            [b"n,d ", b"    ", b"    "],
            [b"n,t ", b"    ", b"    "],
            [b"n,He", b"-3  ", b"    "],
            [b"n,Al", b"pha ", b"    "],
            [b"NOT ", b"Allo", b"wed "],
        ];
        let c = self.cio();
        self.spi = c.c1;
        self.e.ld.c2 = c.c2;
        self.e.ld.l1 = c.l1;
        self.e.ld.l2 = c.l2;
        self.nls = c.n1;
        self.e.ld.n2 = c.n2;
        let mut f = [[b' '; 11]; 8];
        out9(self.spi, &mut f[0]);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Nuclear Spin of Target---------------").b(&f[0]).nl();
        t.s(" Number of L Values-------------------").i(self.nls, 11).nl();
        self.e.both(&t);
        let c = self.cio();
        self.e.ld.c1 = c.c1;
        self.e.ld.c2 = c.c2;
        let (ngre, nfre, nire, ncre) = (c.l1, c.l2, c.n1, c.n2);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Number of Capture Reactions----------").i(ngre, 11).s(" (0 TO 1)").nl();
        t.s(" Number of Fission Reactions----------").i(nfre, 11).s(" (0 TO 1)").nl();
        t.s(" Number of Inelastic Reactions--------").i(nire, 11).s(" (0 TO 4)").nl();
        t.s(" Number of Charged Particle Reactions-").i(ncre, 11).s(" (0 TO 4)").nl();
        self.e.both(&t);
        let bad = ngre < 0 || ngre > 1 || nfre < 0 || nfre > 1 || nire < 0 || nire > 4 || ncre < 0 || ncre > 4;
        if !bad {
            self.rd.nhrf = nire + ncre;
        }
        if bad || self.rd.nhrf > 4 {
            let mut t = L::new();
            t.s(" ERROR - Illegal Number of Reactions").i(self.rd.nhrf, 3).s(" (Must be 4)").nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        // 30
        let c = self.cio();
        self.e.ld.c1 = c.c1;
        self.e.ld.c2 = c.c2;
        self.rd.mthrf[1] = c.l1;
        self.rd.mthrf[2] = c.l2;
        self.rd.mthrf[3] = c.n1;
        self.rd.mthrf[4] = c.n2;
        let c = self.cio();
        self.leader_set(&c);
        let mut q = [0.0f64; 4];
        let n1 = c.n1;
        {
            let mut buf = vec![0.0f64; n1.max(0) as usize];
            for (k, v) in buf.iter_mut().enumerate() {
                if k < 4 {
                    *v = self.rd.qhrf[k + 1];
                }
            }
            self.e.listio(&mut buf, n1);
            for (k, v) in buf.iter().enumerate() {
                if k < 4 {
                    self.rd.qhrf[k + 1] = *v;
                }
                q[k.min(3)] = *v;
            }
        }
        let _ = q;
        if self.rd.nhrf > 0 {
            if self.imedit != 0 {
                let mut t = L::new();
                t.s(&rule('=', 78)).nl();
                self.e.lst(&t);
            }
            let mut ierr = 0;
            for i in 1..=self.rd.nhrf as usize {
                let mut j = 10;
                for (k, m) in mtok.iter().enumerate() {
                    if self.rd.mthrf[i] == *m {
                        j = k + 1;
                        break;
                    }
                }
                if j == 10 {
                    ierr = 1;
                }
                if j > 4 && j <= 9 {
                    ierr = 2;
                }
                let mut g = [b' '; 11];
                out9(self.rd.qhrf[i], &mut g);
                if self.imedit != 0 {
                    let mut t = L::new();
                    t.s(" MT and Q-Value (eV)------------------").i(self.rd.mthrf[i], 11).b(&g).x(1);
                    for k in 0..3 {
                        t.a(mthol[j - 1][k], 4);
                    }
                    t.nl();
                    self.e.lst(&t);
                }
                if self.rd.mthrf[i] >= 51 && self.rd.mthrf[i] <= 54 {
                    self.rd.mthrf[i] = 51;
                }
            }
            if ierr == 1 {
                let mut t = L::new();
                t.nl().nl().nl().s(" ERROR - Illegal MT Number. Execution Terminated.").nl().nl().nl().nl();
                self.e.both(&t);
                self.e.enderror();
            }
            if ierr == 2 {
                let mut t = L::new();
                t.nl().nl().nl().s(" ERROR - Currently Program Does NOT Allow Charged Particle Reactions.").nl();
                t.s(" Execution Terminated.").nl().nl().nl().nl();
                self.e.both(&t);
                self.e.enderror();
            }
        }
        // 100
        for _il in 1..=self.nls {
            let c = self.cio();
            self.awri = c.c1;
            self.e.ld.c1 = c.c2;
            let lnow = c.l1;
            self.e.ld.l2 = c.l2;
            let nss = c.n1;
            self.e.ld.n2 = c.n2;
            let awricm = self.awri / (self.awri + self.one);
            let mut apx = C3 * pow(C4 * self.awri, self.one / self.three) + C5;
            let ak1 = C6 * awricm;
            let ak2 = ak1 * ak1;
            out9(self.awri, &mut f[0]);
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" Atomic Weight Ratio of Isotope-------").b(&f[0]).nl();
            t.s(" L-Value------------------------------").i(lnow, 11).nl();
            t.s(" Number of S-Values (Channel Spin)----").i(nss, 11).nl();
            self.e.lst(&t);
            self.setj(lnow);
            for _is in 1..=nss {
                let c = self.cio();
                let as_ = c.c1;
                self.e.ld.c2 = c.c2;
                self.e.ld.l1 = c.l1;
                self.e.ld.l2 = c.l2;
                let njs = c.n1;
                self.e.ld.n2 = c.n2;
                out9(as_, &mut f[0]);
                let mut t = L::new();
                t.s(&rule('=', 78)).nl();
                t.s(" S-Value------------------------------").b(&f[0]).nl();
                t.s(" Number of J-Values-------------------").i(njs, 11).nl();
                self.e.lst(&t);
                for _ij in 1..=njs {
                    let c = self.cio();
                    let aj = c.c1;
                    let ac = c.c2;
                    let lbk = c.l1;
                    let lps = c.l2;
                    let nlsj12 = c.n1;
                    let nlsj = c.n2;
                    let mut gj = 0.0f64;
                    self.checkj(aj, lnow, &mut gj, 2);
                    if self.naps != 0 {
                        apx = ac;
                    }
                    let mut lbkin = lbk + 1;
                    if lbk < 0 || lbk > 1 {
                        lbkin = 3;
                    }
                    let mut lpsin = lps + 1;
                    if lps < 0 || lps > 1 {
                        lpsin = 3;
                    }
                    out9(aj, &mut f[0]);
                    out9(ac, &mut f[1]);
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl();
                    t.s(" J-Value------------------------------").b(&f[0]).nl();
                    t.s(" Channel Radius (10E-12 cm)-----------").b(&f[1]).nl();
                    let a1 = answer[(lbkin - 1) as usize];
                    let a2 = answer[(lpsin - 1) as usize];
                    t.s(" Background Tabulated-----------------").i(lbk, 11).a(a1[0], 4).a(a1[1], 4).nl();
                    t.s(" Optical Model Phase SshiftTabulated--").i(lps, 11).a(a2[0], 4).a(a2[1], 4).nl();
                    t.s(" Number of Resonances-----------------").i(nlsj, 11).nl();
                    self.e.lst(&t);
                    if lbkin != 2 && lpsin != 2 {
                        // (only an error when neither flag is 1: then the next test stops)
                    } else {
                        let mut t = L::new();
                        t.nl().nl().nl().s(" ERROR - Background and Optical Phase Shift Flags MUST be 0 or 1.").nl();
                        t.s(" Execution Terminated.").nl().nl().nl().nl();
                        self.e.both(&t);
                        self.e.enderror();
                    }
                    if !(lbk == 0 && lps == 0) {
                        let mut t = L::new();
                        t.nl().nl().nl().s(" ERROR - Currently Program Does NOT Allow Tabulated Background or").nl();
                        t.s(" Optical Phase Shift. Execution Terminated.").nl().nl().nl().nl();
                        self.e.both(&t);
                        self.e.enderror();
                    }
                    // 140
                    self.nrs = nlsj;
                    self.limit1(1);
                    let ns = self.nsect as usize;
                    self.beta[ns] = self.pi * self.abn / ak2;
                    self.rhox2[ns] = apx * apx * ak2;
                    self.rhop1[ns] = ac * ak1;
                    self.el[ns] = self.elx;
                    self.eh[ns] = self.ehx;
                    self.gjtab[ns] = gj;
                    self.nlow[ns] = self.low;
                    self.nhigh[ns] = self.lhi;
                    self.lvalue[ns] = lnow;
                    self.lrxtab[ns] = self.rd.nhrf;
                    self.naptab[ns] = self.naps;
                    self.mode[ns] = self.lrf;
                    self.sect_rho(ak1);
                    for i in 1..=self.rd.nhrf.max(0) as usize {
                        self.excite[ns][i] = self.rd.qhrf[i] / awricm;
                    }
                    let low = self.low;
                    self.lispar12(low, nlsj12);
                    if self.imedit != 0 {
                        let mut t = L::new();
                        t.s(" ")
                            .rep(112, "=")
                            .nl()
                            .s(" Hybrid R-Function Resonance Parameters")
                            .nl()
                            .s(" ")
                            .rep(112, "=")
                            .nl();
                        t.s("                                              Competitive Widths                          Exit Channel").nl();
                        t.s("      Energy    Neutron    Capture    Fission Reaction-1 Reaction-2 Reaction-3 Reaction-4 L-Values").nl();
                        t.s("        (eV)       (eV)       (eV)       (eV)       (eV)       (eV)       (eV)       (eV) L-1 L-2 L-3 L-4").nl();
                        t.s(" ").rep(112, "=").nl();
                        self.e.lst(&t);
                    }
                    for jr in self.low..=self.lhi {
                        if self.imedit != 0 {
                            let lout1 = self.rs(9, jr) as i32;
                            let lout2 = self.rs(10, jr) as i32;
                            let lout3 = self.rs(11, jr) as i32;
                            let lout4 = self.rs(12, jr) as i32;
                            let mut t = L::new();
                            t.s(" ");
                            for i in 1..=8 {
                                let mut g = [b' '; 11];
                                out9(self.rs(i, jr), &mut g);
                                t.b(&g);
                            }
                            t.i(lout1, 4).i(lout2, 4).i(lout3, 4).i(lout4, 4).nl();
                            self.e.lst(&t);
                        }
                        let erabs = self.rs(1, jr).abs();
                        if self.nro == 1 && self.naps == 1 {
                            let k = self.nsect;
                            self.setrho1(erabs, k);
                        }
                        let rho2x = erabs * self.rhox2[ns];
                        let (sf2, penfac) = self.facts2(self.lvalue[ns], rho2x);
                        self.b[x_shift2(jr)] = sf2;
                        if penfac != 0.0 {
                            let v = self.rs(2, jr) / penfac;
                            self.set_rs(2, jr, v);
                        } else {
                            self.set_rs(2, jr, 0.0);
                        }
                        if self.rd.nhrf <= 0 {
                            continue;
                        }
                        let mut jj1 = 4;
                        let mut jj2 = 8;
                        for ihrf in 1..=self.rd.nhrf as usize {
                            jj1 += 1;
                            jj2 += 1;
                            if self.rd.mthrf[ihrf] != 51 {
                                continue;
                            }
                            let rhoz2 = (self.rs(1, jr) + self.excite[ns][ihrf]).abs() * self.rhox2[ns];
                            let lcom = self.rs(jj2, jr) as i32;
                            let penfac = self.facts3(lcom, rhoz2);
                            if penfac != 0.0 {
                                let v = self.rs(jj1, jr) / penfac;
                                self.set_rs(jj1, jr, v);
                            } else {
                                self.set_rs(jj1, jr, 0.0);
                            }
                        }
                    }
                }
            }
            let lsect = self.nsect;
            self.missingj(lnow, lsect);
        }
    }

    /// `RDGRM`: general R-matrix (not treated): stop.
    fn rdgrm(&mut self) {
        let mut t = L::new();
        t.nl().nl().nl().s(" ERROR - General R-Matrix Parameters are NOT Yet Treated by this").nl();
        t.s(" Program....Execution Terminated.").nl().s(&rule('=', 78)).nl();
        t.s(" In Order to Demonstrate that this Formalism is Generally").nl();
        t.s(" Useful the Author of this Code Asks that Evaluators Send").nl();
        t.s(" Him Evaluations Using this Formalism and Their Calculated").nl();
        t.s(" Cross Sections for Comparison.").nl().s(&rule('=', 78)).nl();
        t.s(" Until Parameters and Calculated Cross Sections Using this").nl();
        t.s(" Formalism are Available it is NOT Possible to Verify the").nl();
        t.s(" Accuracy of Any Results Calculated by this Code.").nl().s(&rule('=', 78)).nl();
        self.e.both(&t);
        self.e.enderror();
    }

    /// `RDUR`: unresolved resonance parameters.
    fn rdur(&mut self) {
        let typint: [[&[u8; 4]; 4]; 6] = [
            [b"(His", b"togr", b"am) ", b"    "],
            [b"(Lin", b" X-L", b"in Y", b")   "],
            [b"(Log", b" X-L", b"in Y", b")   "],
            [b"(Lin", b" X-L", b"og Y", b")   "],
            [b"(Log", b" X-L", b"og Y", b")   "],
            [b"(ERR", b"OR) ", b"    ", b"    "],
        ];
        // DUMSET: 1 DX, 2 AJ, 3 AMUN, 4 GNO, 5 GG
        let mut negsum = 0;
        let mut t = L::new();
        if self.lrf == 1 && self.lfw == 0 {
            t.s(&rule('=', 78)).nl().s(" Energy Independent Unresolved Parameters").nl();
        }
        if self.lrf == 1 && self.lfw == 1 {
            t.s(&rule('=', 78)).nl().s(" Unresolved Fission Widths Energy Dependent").nl();
        }
        if self.lrf == 2 {
            t.s(&rule('=', 78)).nl().s(" All Unresolved Parameters Energy Dependent").nl();
        }
        self.e.lst(&t);
        self.e.tty(&t);
        let mut c = self.e.cardi();
        self.spi = c.c1;
        self.ap = c.c2;
        let lssf = c.l1;
        self.e.ld.l2 = c.l2;
        let ne = c.n1;
        self.nls = c.n2;
        self.e.cardo(&mut c);
        if self.lfw != 1 || self.lrf != 1 {
            self.nls = ne;
        }
        let mut f = [[b' '; 11]; 7];
        out9(self.spi, &mut f[0]);
        out9(self.ap, &mut f[1]);
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Nuclear Spin of Target---------------").b(&f[0]).nl();
        t.s(" Effective Scattering Radius (A+)-----").b(&f[1]).nl();
        self.e.both(&t);
        if self.iverse == 6 {
            let mut t = L::new();
            if lssf == 0 {
                t.s(" LSSF---------------------------------").i(lssf, 11).s(" (Add to File 3)").nl();
            } else {
                t.s(" LSSF---------------------------------").i(lssf, 11).s(" (Included in File 3)").nl();
            }
            self.e.both(&t);
        }
        let mut t = L::new();
        t.s(" Number of L Values-------------------").i(self.nls, 11).nl();
        self.e.both(&t);
        if !(self.iverse != 6 || self.lruin == 5 || lssf == 0) {
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            warn7(&mut t);
            t.s(" Note, LSSF=").i(lssf, 2).s(" Indicates that the Resonance Contribution").nl();
            t.s(" of this section of Resonance Parameters (MF=2) has already").nl();
            t.s(" been added to the Cross Sections (MF=3). This section will be").nl();
            t.s(" read, but Ignored in ALL Resonance Calculations.").nl();
            self.e.both(&t);
            self.lruin = 5;
        }
        // 20
        if self.lrf == 1 && self.lfw == 1 {
            self.nrs = ne + 1;
            self.limit1(1);
            let lowp1 = self.low + 1;
            let jrc = (self.lhi - lowp1) + 1;
            let mut x = vec![0.0f64; jrc.max(0) as usize];
            for (k, v) in x.iter_mut().enumerate() {
                *v = self.b[x_enres(lowp1) + k];
            }
            self.e.listio(&mut x, jrc);
            for (k, v) in x.iter().enumerate() {
                self.b[x_enres(lowp1) + k] = *v;
            }
            for jr1 in lowp1..=self.lhi {
                let (e, elx, ehx) = (self.b[x_enres(jr1)], self.elx, self.ehx);
                self.noodle(e, 0.0, elx, ehx);
                let v = self.b[x_enres(jr1)];
                self.set_rs(1, jr1, v);
            }
            self.rd.lowp1x = lowp1;
        }
        // 40
        for il in 1..=self.nls {
            let c = self.cio();
            self.awri = c.c1;
            self.e.ld.c2 = c.c2;
            let lnow = c.l1;
            self.e.ld.l2 = c.l2;
            let mut njs = c.n1;
            let njsx = c.n2;
            if self.lrf == 1 && self.lfw == 0 {
                njs = njsx;
            }
            out9(self.awri, &mut f[0]);
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" Atomic Weight Ratio of Isotope-------").b(&f[0]).nl();
            t.s(" L Value------------------------------").i(lnow, 11).nl();
            t.s(" Number of J Values-------------------").i(njs, 11).nl();
            self.e.both(&t);
            let apx = if self.naps != 0 { self.ap } else { C3 * pow(C4 * self.awri, self.one / self.three) + C5 };
            let ak1 = C6 * self.awri / (self.awri + self.one);
            let betad = self.pi * self.abn / (ak1 * ak1);
            let rhox2d = (apx * ak1) * (apx * ak1);
            let rhop1d = self.ap * ak1;
            for ij in 1..=njs {
                let mut skip_limit = false;
                if self.lrf == 2 {
                    let c = self.cio();
                    self.rd.dumset[2] = c.c1;
                    self.e.ld.c2 = c.c2;
                    self.rd.intx = c.l1;
                    self.e.ld.l2 = c.l2;
                    let _net6p6 = c.n1;
                    let ne2 = c.n2;
                    self.nrs = ne2 + 1;
                } else if self.lfw != 0 {
                    let c = self.cio();
                    self.e.ld.c1 = c.c1;
                    self.e.ld.c2 = c.c2;
                    self.e.ld.l1 = c.l1;
                    self.rd.muf = c.l2;
                    let _nep6 = c.n1;
                    self.e.ld.n2 = c.n2;
                    if il == 1 && ij == 1 {
                        skip_limit = true;
                    }
                } else {
                    self.nrs = 3;
                }
                if !skip_limit {
                    self.limit1(1);
                }
                // 100
                let lowp1 = self.low + 1;
                let ns = self.nsect as usize;
                self.beta[ns] = betad;
                self.rhox2[ns] = rhox2d;
                self.rhop1[ns] = rhop1d;
                self.el[ns] = self.elx;
                self.eh[ns] = self.ehx;
                self.nlow[ns] = self.low;
                self.nhigh[ns] = self.lhi;
                self.lvalue[ns] = lnow;
                self.naptab[ns] = self.naps;
                self.mode[ns] = 11;
                self.sect_rho(ak1);
                let low = self.low;
                let lhi = self.lhi;
                if self.lrf == 2 {
                    // 160
                    self.listio_restab(low, 6);
                    let nrs = self.nrs;
                    self.lispar6(low + 1, 6 * (nrs - 1));
                } else if self.lfw == 0 {
                    let mut d = self.rd.dumset;
                    self.e.listio(&mut d[1..7], 6);
                    self.rd.dumset = d;
                    self.rd.intx = 1;
                    self.set_rs(3, low, 10.0);
                    self.set_rs(4, low, self.rd.dumset[3]);
                    self.set_rs(5, low, 10.0);
                    self.set_rs(6, low, 10.0);
                    self.b[x_enres(lowp1)] = self.elx;
                    self.b[x_enres(lhi)] = self.ehx;
                    self.set_rs(1, lowp1, self.elx);
                    self.set_rs(1, lhi, self.ehx);
                    for i in lowp1..=lhi {
                        self.set_rs(2, i, self.rd.dumset[1]);
                        self.set_rs(3, i, 0.0);
                        self.set_rs(4, i, self.rd.dumset[4]);
                        self.set_rs(5, i, self.rd.dumset[5]);
                        self.set_rs(6, i, 0.0);
                    }
                } else {
                    // 120
                    let mut d = self.rd.dumset;
                    self.e.listio(&mut d[1..7], 6);
                    self.rd.dumset = d;
                    let mut jr = lowp1;
                    let mut jr1 = lowp1;
                    while jr1 <= lhi {
                        let mut jr2 = jr1 + 5;
                        if jr2 > lhi {
                            jr2 = lhi;
                        }
                        let jr3 = (jr2 - jr1) + 1;
                        let mut d = self.rd.dumbo;
                        self.e.listio(&mut d[1..7], jr3);
                        self.rd.dumbo = d;
                        for k in 1..=jr3 as usize {
                            self.set_rs(6, jr, self.rd.dumbo[k]);
                            jr += 1;
                        }
                        jr1 += 6;
                    }
                    self.rd.intx = self.int45;
                    self.set_rs(3, low, 10.0);
                    self.set_rs(4, low, self.rd.dumset[3]);
                    self.set_rs(5, low, 10.0);
                    self.set_rs(6, low, self.rd.muf as f64);
                    let mut jrx = self.rd.lowp1x;
                    for jr in lowp1..=lhi {
                        self.b[x_enres(jr)] = self.b[x_enres(jrx)];
                        let v = self.rs(1, jrx);
                        self.set_rs(1, jr, v);
                        self.set_rs(2, jr, self.rd.dumset[1]);
                        self.set_rs(3, jr, 0.0);
                        self.set_rs(4, jr, self.rd.dumset[4]);
                        self.set_rs(5, jr, self.rd.dumset[5]);
                        jrx += 1;
                    }
                }
                // 170
                let intx = self.rd.intx;
                self.set_rs(1, low, intx as f64);
                let aj = self.rd.dumset[2];
                let gj = (self.two * aj + self.one) / (self.four * self.spi + self.two);
                self.set_rs(2, low, gj);
                let mut skip_check = false;
                if self.imedit != 0 {
                    let mut lstint = 6;
                    if intx >= 1 && intx <= 5 {
                        lstint = intx;
                    }
                    let tp = typint[(lstint - 1) as usize];
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl().x(32).s(" Degrees of Freedom").nl().s(&rule('=', 78)).nl();
                    t.s("   Interpolation  J Value  Competition    Neutron   Capture     Fission").nl();
                    t.x(7).s(" Law").nl().s(&rule('=', 78)).nl();
                    t.i(intx, 2).x(1).a(tp[0], 4).a(tp[1], 4).a(tp[2], 4).a(tp[3], 1);
                    t.f(aj, 9, 2).x(6).f(self.rs(3, low), 6, 2).x(1);
                    for k in 4..=6 {
                        t.x(5).f(self.rs(k, low), 6, 2);
                    }
                    t.nl().s(&rule('=', 78)).nl().s(" Resonance Parameters").nl().s(&rule('=', 78)).nl();
                    t.s("      Energy     Level Competition    Neutron    Capture    Fission      Total").nl();
                    t.x(12)
                        .s("    Spacing")
                        .rep(5, "      Width")
                        .nl()
                        .s(" ")
                        .rep(7, "       (eV)")
                        .nl()
                        .s(&rule('=', 78))
                        .nl();
                    self.e.lst(&t);
                    if self.imedit == 2 {
                        if lstint == 6 {
                            let mut t = L::new();
                            t.s(&rule('=', 78)).nl();
                            warn7(&mut t);
                            t.s(" Unresolved Interpolation Law=")
                                .i(intx, 5)
                                .s(" (MUST be 1 to 5). Cannot Interpolate Unresolved Data.")
                                .nl();
                            t.s(" Correct Evaluated Data Before Using it for Calculations.").nl();
                            t.s(" If Data is NOT Corrected this Program will Abort During Calculations.").nl();
                            t.s(" Execution Terminated").nl().s(&rule('=', 78)).nl();
                            self.e.lst(&t);
                        }
                        skip_check = true;
                    }
                }
                if !skip_check && !(intx >= 1 && intx <= 5) {
                    let mut t = L::new();
                    t.nl()
                        .nl()
                        .nl()
                        .s(" ERROR - Unresolved Interpolation Law=")
                        .i(intx, 5)
                        .s(" (MUST be 1 to 5).")
                        .nl();
                    t.s("         Cannot Interpolate Unresolved Data.").nl();
                    t.s("         Execution Terminated").nl().nl().nl().nl();
                    self.e.both(&t);
                    self.e.enderror();
                }
                // 200
                for jr in lowp1..=lhi {
                    if self.rs(6, jr).abs() != 0.0 {
                        self.lfwx = 1;
                        self.lfwl[ns] += 1;
                    }
                    let mut negres = 0;
                    for i in 3..=6 {
                        if self.rs(i, jr) < 0.0 {
                            negres += 1;
                        }
                    }
                    if self.imedit == 0 && negres == 0 {
                        continue;
                    }
                    for i in 1..=6 {
                        out9(self.rs(i, jr), &mut f[(i - 1) as usize]);
                    }
                    let gamt = self.rs(3, jr) + self.rs(4, jr) + self.rs(5, jr) + self.rs(6, jr);
                    out9(gamt, &mut f[6]);
                    // FORMAT(1X,77A1)
                    let mut t = L::new();
                    t.s(" ");
                    for k in 0..7 {
                        t.b(&f[k]);
                    }
                    t.nl();
                    self.e.lst(&t);
                    if negres > 0 {
                        negsum += negres;
                        self.e.tty(&t);
                        let mut m = L::new();
                        m.s(" ERROR - ").i(negres, 1).s(" Negative Widths").nl();
                        self.e.tty(&m);
                        self.e.lst(&m);
                    }
                }
                let e = self.rs(1, lhi);
                self.warn_rr(e, true);
                if ij == njs {
                    let lsect = self.nsect;
                    self.missingj(lnow, lsect);
                }
            }
        }
        if negsum > 0 {
            let mut t = L::new();
            t.nl()
                .nl()
                .nl()
                .s(" ERROR - Execution Terminated because of")
                .i(negsum, 8)
                .s(" Negative Widths.")
                .nl()
                .nl()
                .nl()
                .nl();
            self.e.tty(&t);
            self.e.lst(&t);
            self.e.enderror();
        }
    }

    /// `SETJ`: the possible J values for L.
    pub(crate) fn setj(&mut self, lnow: i32) {
        jvec(&mut self.rd);
        self.sumj(0.0, lnow, 1);
        let mut numj = 1usize;
        let ell = lnow as f64;
        let mut chspin = self.spi + 0.5;
        let tabj = &mut self.rd.tabj;
        tabj[numj] = (chspin - ell).abs();
        let mut endj = chspin + ell;
        while tabj[numj] != endj {
            tabj[numj + 1] = tabj[numj] + 1.0;
            numj += 1;
        }
        if self.spi != 0.0 {
            numj += 1;
            chspin = (self.spi - 0.5).abs();
            tabj[numj] = (chspin - ell).abs();
            endj = chspin + ell;
            while tabj[numj] != endj {
                tabj[numj + 1] = tabj[numj] + 1.0;
                numj += 1;
            }
        }
        if numj > 1 {
            sorts(&mut self.rd.tabj[1..], numj);
        }
        let mut numin = 0usize;
        let mut myerror = 0;
        let mut t = L::new();
        for i in 1..=numj {
            let mut dup = false;
            if i != 1 {
                for ii in 1..=numin {
                    if (self.rd.tabj[ii] - self.rd.tabj[i]).abs() < 0.01 {
                        dup = true;
                        break;
                    }
                }
            }
            if !dup {
                numin += 1;
                self.rd.tabj[numin] = self.rd.tabj[i];
                self.rd.jok[numin] = 0;
                let aj = self.rd.tabj[numin];
                self.rd.gjset[numin] = (self.two * aj + self.one) / (self.four * self.spi + self.two);
                continue;
            }
            if self.lrf == 1 {
                continue;
            }
            if myerror == 0 {
                t.s(&rule('-', 78)).nl();
                warn7(&mut t);
            }
            myerror += 1;
            t.s(" L=").i(lnow, 2).s(" J =").f(self.rd.tabj[i], 7, 3).s(" Corresponds to 2 Resonance Sequences.").nl();
        }
        if myerror > 0 {
            t.s(&rule('-', 78)).nl();
        }
        self.e.lst(&t);
        self.rd.numj = numin as i32;
    }

    /// `SUMJ`
    fn sumj(&mut self, gjnow: f64, lnow: i32, myway: i32) {
        match myway {
            1 => self.rd.gjsum = 0.0,
            2 => self.rd.gjsum = self.rd.gjsum + gjnow,
            _ => {
                let gjwant = (2 * lnow + 1) as f64;
                let gjsum = self.rd.gjsum;
                if !((gjwant - gjsum).abs() <= 0.01 * gjwant) {
                    let mut t = L::new();
                    t.s(&rule('-', 78)).nl();
                    warn7(&mut t);
                    t.s(" FOR L =").i(lnow, 3).s(" Expect Sum of Statistical Weights (GJ) to Equal").nl();
                    t.s(" (2*L + 1) =").f(gjwant, 7, 3).nl();
                    t.s(" Found     =").f(gjsum, 7, 3).nl();
                    if self.mypot != 0 {
                        t.s(" Corrective Action Will be Taken to Correctly Calculate").nl();
                        t.s(" the Potential Scattering Cross Section - This Procedure is").nl();
                        t.s(" Based on the Decision of the National Nuclear Data Center,").nl();
                        t.s(" Brookhaven National Laboratory, Private Communication,").nl();
                        t.s(" Charles Dunford, (April 1991)").nl();
                        self.e.lst(&t);
                        self.rd.igjbad = 1;
                        self.rd.gjbad = gjwant - gjsum;
                        return;
                    }
                    t.s(" No Corrective Action Taken - Based on Input Parameter").nl();
                    self.e.lst(&t);
                }
                self.rd.igjbad = 0;
                self.rd.gjbad = 0.0;
            }
        }
    }

    /// `CHECKJ`
    pub(crate) fn checkj(&mut self, ajnow: f64, lnow: i32, gj: &mut f64, myway: i32) {
        jvec(&mut self.rd);
        let ajplus = ajnow.abs();
        *gj = (self.two * ajplus + self.one) / (self.four * self.spi + self.two);
        self.sumj(*gj, lnow, 2);
        if myway != 2 {
            return;
        }
        for i in 1..=self.rd.numj as usize {
            if (ajplus - self.rd.tabj[i]).abs() <= 0.01 {
                self.rd.jok[i] = 1;
                return;
            }
        }
        let mut t = L::new();
        t.s(&rule('-', 78)).nl();
        warn7(&mut t);
        t.s(" Based on Target Spin and L=").i(lnow, 2).s(" J =").f(ajplus, 7, 3).s(" is NOT Physically Possible.").nl();
        t.s(" The Use of Fictitious J Values is NOT Allowed in ENDF/B.").nl();
        t.s(" Cross Sections Obtained from these Parameters will be Unreliable.").nl();
        t.s(" Correct Evaluation Before Attempting Reconstruction.").nl();
        t.s(&rule('-', 78)).nl();
        self.e.lst(&t);
    }

    /// `MISSINGJ`
    pub(crate) fn missingj(&mut self, lnow: i32, lsect: i32) {
        jvec(&mut self.rd);
        self.rd.jmiss = 0;
        let mut t = L::new();
        for j in 1..=self.rd.numj as usize {
            if self.rd.jok[j] > 0 {
                continue;
            }
            if self.rd.jmiss <= 0 {
                self.rd.jmiss = 1;
                t.s(&rule('-', 78)).nl();
                warn7(&mut t);
                t.s(" for L=").i(lnow, 2).s(" The Following J Sequences are Missing.").nl();
            }
            t.s(" J =").f(self.rd.tabj[j], 8, 2).nl();
        }
        if self.rd.jmiss > 0 {
            t.s(&rule('-', 78)).nl();
        }
        self.e.lst(&t);
        self.sumj(0.0, lnow, 3);
        if !(self.rd.igjbad == 0 || self.mypot <= 0) {
            self.addl[lsect as usize] = 2.0 * self.rd.gjbad;
        }
    }

    /// `RDAP`: an energy dependent scattering radius table.
    fn rdap(&mut self) {
        let mut c = self.e.cardi();
        self.leader_set(&c);
        self.e.cardo(&mut c);
        let (n1, n2) = (c.n1, c.n2);
        self.numrho += 1;
        let nr = self.numrho as usize;
        if self.numrho <= 1 {
            self.inxrho[1][1] = 1;
            self.inxrho[1][3] = 1;
        } else {
            self.inxrho[nr][1] = self.inxrho[nr - 1][2] + 1;
            self.inxrho[nr][3] = self.inxrho[nr - 1][4] + 1;
        }
        self.inxrho[nr][2] = self.inxrho[nr][1] + n1 - 1;
        self.inxrho[nr][4] = self.inxrho[nr][3] + n2 - 1;
        let inx1 = self.inxrho[nr][1];
        let inx2 = self.inxrho[nr][2];
        let inx3 = self.inxrho[nr][3];
        let inx4 = self.inxrho[nr][4];
        if !(inx2 <= MAXSEC as i32 && inx4 <= MAXRHO as i32) {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR").nl().s(" Energy Dependent Scattering Radius Table Overflow").nl();
            t.s(" Interpolation Regions---").i(inx2, 6).s(" (Cannot Exceed").i(MAXSEC as i32, 6).s(")").nl();
            t.s(" Tabulated Energies------").i(inx4, 6).s(" (Cannot Exceed").i(MAXRHO as i32, 6).s(")").nl();
            t.s(" Increase Dimension in COMMON/TABRHO/ and Re-Run")
                .nl()
                .s(" Execution Terminated.")
                .nl()
                .nl()
                .nl()
                .nl();
            self.e.both(&t);
            self.e.enderror();
        }
        let a = inx1 as usize;
        let n = n1.max(0) as usize;
        let mut nb = self.nbtrho[a..a + n].to_vec();
        let mut it = self.intrho[a..a + n].to_vec();
        self.e.terpi(&mut nb, &mut it, n1);
        self.e.terptest(&nb, &it, n1, n2, 1);
        self.e.terpo(&nb, &it, n1);
        self.nbtrho[a..a + n].copy_from_slice(&nb);
        self.intrho[a..a + n].copy_from_slice(&it);
        if self.imedit > 0 {
            let mut t = L::new();
            t.s(&rule('=', 78))
                .nl()
                .s(" Energy Dependent Scattering Radius Interpolation Law")
                .nl()
                .s(&rule('=', 78))
                .nl();
            t.i(n1, 5).s(" Interpolation Ranges").nl().i(n2, 5).s(" Tabulated Values").nl();
            t.s(&rule('=', 78)).nl().s(" Interpolation Law").nl().s(&rule('=', 78)).nl();
            t.s(" Index  Boundary       Law").nl().s(&rule('=', 78)).nl();
            self.e.lst(&t);
        }
        self.e.elast = 0.0;
        let a3 = inx3 as usize;
        let m = n2.max(0) as usize;
        let mut x = self.erhotb[a3..a3 + m].to_vec();
        let mut y = self.aptab[a3..a3 + m].to_vec();
        self.e.pointi(&mut x, &mut y, n2);
        self.e.pointo(&x, &y, n2);
        self.erhotb[a3..a3 + m].copy_from_slice(&x);
        self.aptab[a3..a3 + m].copy_from_slice(&y);
        if self.imedit > 0 {
            let mut t = L::new();
            t.s(&rule('=', 78)).nl().s(" Energy Dependent Scattering Radius").nl().s(&rule('=', 78)).nl();
            t.s(" Index      Energy      Radius").nl().s("             (eV)      (Fermi)").nl().s(&rule('=', 78)).nl();
            self.e.lst(&t);
        }
        let mut ierap = 0;
        for i in inx3..=inx4 {
            if self.aptab[i as usize] <= 0.0 {
                ierap = 1;
            }
            if self.imedit == 0 {
                continue;
            }
            let mut f = [[b' '; 11]; 2];
            out9(self.erhotb[i as usize], &mut f[0]);
            out9(self.aptab[i as usize], &mut f[1]);
            let mut t = L::new();
            t.i(i, 6).x(1).b(&f[0]).x(1).b(&f[1]).nl();
            self.e.lst(&t);
        }
        if ierap != 0 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Energy Dependent Scattering Law Error.").nl();
            t.s("         Energies MUST be Monotonically Increasing.").nl();
            t.s("         Scattering Radius MUST be Positive.").nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
    }

    /// `LIMIT1`: reserve a section (ipath 1) and nrs resonances.
    pub(crate) fn limit1(&mut self, ipath: i32) {
        if ipath != 2 {
            if self.nsect > 0 {
                self.lhi = self.nhigh[self.nsect as usize];
            } else {
                self.lhi = 0;
            }
            self.nsect += 1;
            if self.nsect + self.rd.addsec > self.nedsec {
                self.nedsec = self.nsect + self.rd.addsec;
            }
            if self.nsect > MAXSEC as i32 {
                if self.imedit != 2 {
                    let mut t = L::new();
                    t.nl().nl().nl().s(" ERROR - More than").i(MAXSEC as i32, 6).s(" Sections").nl();
                    t.s("         Re-Run Program in Edit Mode to Determine").nl();
                    t.s("         Memory Requirements.").nl();
                    t.s("         Execution Terminated").nl().nl().nl().nl();
                    self.e.both(&t);
                    self.e.enderror();
                }
                self.rd.addsec = MAXSEC as i32;
                self.nsect = 1;
            }
        }
        // 30
        self.low = self.lhi + 1;
        self.lhi += self.nrs;
        if self.lhi + self.rd.addres > self.nedres {
            self.nedres = self.lhi + self.rd.addres;
        }
        if self.lhi <= MAXRES as i32 {
            return;
        }
        if self.imedit != 2 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - More than").i(MAXRES as i32, 6).s(" Resonances").nl();
            t.s("         Re-Run Program in Edit Mode to Determine").nl();
            t.s("         Requirements.").nl();
            t.s("         Execution Terminated").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        self.rd.addres += self.low - 1;
        self.low = 1;
        self.lhi = self.nrs;
    }

    /// `ORDER`: sort resonances by J, then by energy (bubble sort).
    pub(crate) fn order(&mut self, low: i32, lhi: i32) {
        if low == lhi {
            return;
        }
        let mut ltop = lhi;
        let lowp1 = low + 1;
        for _ir in lowp1..=lhi {
            let mut jrm1 = low;
            let mut switch = 0;
            for jr in lowp1..=ltop {
                let (a, b) = (self.rs(2, jrm1), self.rs(2, jr));
                let swap = if a < b {
                    false
                } else if a > b {
                    true
                } else {
                    !(self.b[x_enres(jrm1)] <= self.b[x_enres(jr)])
                };
                if swap {
                    switch = 1;
                    self.b.swap(x_enres(jrm1), x_enres(jr));
                    for i in 1..=12 {
                        self.b.swap(x_restab(i, jrm1), x_restab(i, jr));
                    }
                }
                jrm1 = jr;
            }
            if switch <= 0 {
                return;
            }
            ltop -= 1;
        }
    }

    /// `LISPAR6` / `LISPAR12`: read the parameters, 6 or 12 to a resonance.
    fn lispar(&mut self, ixlow: i32, ix: i32, nw: i32) {
        let mut ehirrr = -1.0e10f64;
        let mut kxlow = ixlow - 1;
        let mut i1 = 1;
        while i1 <= ix {
            let mut xd1 = [0.0f64; 13];
            self.e.listio9(&mut xd1[1..(nw as usize + 1)], nw);
            kxlow += 1;
            self.b[x_enres(kxlow)] = xd1[1];
            for i in 1..=nw {
                self.set_rs(i, kxlow, xd1[i as usize]);
            }
            if self.rs(1, kxlow) > ehirrr {
                ehirrr = self.rs(1, kxlow);
            }
            let (elx, ehx) = (self.elx, self.ehx);
            if self.lru == 2 {
                self.noodle(xd1[1], 0.0, elx, ehx);
            } else {
                let widtot = match self.lrf {
                    1 | 2 => xd1[3],
                    3 => xd1[3] + xd1[4] + xd1[5].abs() + xd1[6].abs(),
                    4 => xd1[2],
                    5 => 0.0,
                    6 => xd1[2] + xd1[3] + xd1[4] + xd1[5] + xd1[6] + xd1[7] + xd1[8],
                    7 => xd1[2].abs() + xd1[3].abs() + xd1[4].abs() + xd1[5].abs(),
                    // a computed GO TO out of range falls through to statement 20
                    _ => xd1[3],
                };
                let widuse = if nw == 6 && xd1[1] == ehx { 0.0 } else { widtot };
                self.noodle(xd1[1], widuse, elx, ehx);
            }
            i1 += nw;
        }
    }
    pub(crate) fn lispar6(&mut self, ixlow: i32, ix: i32) {
        self.lispar(ixlow, ix, 6);
    }
    pub(crate) fn lispar12(&mut self, ixlow: i32, ix: i32) {
        self.lispar(ixlow, ix, 12);
    }

    /// `RMBACK(2,...)`: copy lines up to the SEND line of MF=2.
    fn rmback2(&mut self) {
        self.iskip = 0;
        loop {
            let rec = match self.e.itape.as_mut().and_then(|f| f.next().map(|r| r.to_vec())) {
                Some(r) => r,
                None => crate::prustpro::endfio_sr::fatal("Fortran runtime error: End of file"),
            };
            let r = crate::prustpro::endfio_sr::Rec(&rec);
            let mut line = [b' '; 66];
            r.col(0, 66, &mut line);
            let mat = r.int(66, 4, 10);
            let mf = r.int(70, 2, 10);
            let mt = r.int(72, 3, 10);
            self.e.ld.mat = mat;
            self.e.ld.mf = mf;
            self.e.ld.mt = mt;
            let mut t = L::new();
            t.b(&line).i(mat, 4).i(mf, 2).i(mt, 3);
            // WRITE(OTAPE,...) without the OTAPE <= 0 test: with IMEDIT=2
            // (OTAPE = 0) the output file is open on unit 0, so the line
            // is written all the same
            if let Some(o) = self.e.otape.as_mut() {
                o.line(&t.0);
            }
            if mt <= 0 {
                return;
            }
            // 50
            self.iskip += 1;
            let mut t = L::new();
            t.s(" SKIP=").b(&line).nl();
            self.e.lst(&t);
            if self.iskip == 1 {
                continue;
            }
            if self.iskip == 2 {
                let xn1 = in9(&line[44..55], &mut self.e.tty);
                let n1x = xn1 as i32;
                if n1x != 5 {
                    let mut t = L::new();
                    t.s(" WARNING - Expect 5 extra words - found").i(n1x, 3).nl();
                    self.e.tty(&t);
                    self.e.lst(&t);
                }
                continue;
            }
            if self.iskip == 3 {
                self.nskip += 1;
                let mut kk = 0usize;
                for k in 1..=5 {
                    let v = in9(&line[kk..kk + 11], &mut self.e.tty);
                    if (self.nskip as usize) < 21 {
                        self.rmbk[k][self.nskip as usize] = v;
                    }
                    kk += 11;
                }
            }
        }
    }

    /// `LISTRMBK`
    fn listrmbk(&mut self) {
        if self.nskip <= 0 {
            return;
        }
        let mut t = L::new();
        t.s(" ").rep(72, "=").nl();
        t.s(" WARNING - Nonsense background parameters with MF=2").nl();
        t.s("           Resonance Parameters ignored = NOT included").nl();
        t.s("           in tabulated MF=3 Cross Sections - PREPRO/RECENT").nl();
        t.s("           has no intention of encouraging or supporting").nl();
        t.s("           this type of change in the ENDF-102 definitions -").nl();
        t.s("           DO NOT USE THE OUTPUT IN ANY APPLICATIONS").nl();
        t.s(" ").rep(72, "=").nl();
        self.e.lst(&t);
        self.e.tty(&t);
        let mut t = L::new();
        t.s(" ").rep(71, "=").nl().s(" Reich-Moore Background Parameters").nl().s(" ").rep(71, "=").nl();
        for n in 1..=self.nskip as usize {
            t.i(n as i32, 3).x(1);
            for k in 1..=5 {
                t.d1p(self.rmbk[k][n.min(20)], 11, 4);
            }
            t.nl();
        }
        t.s(" ").rep(71, "=").nl();
        self.e.lst(&t);
    }
}

/// `SORTS` / `SORTD`: sort x(1..lx) in ascending order (x is 0-based here).
pub(crate) fn sorts(x: &mut [f64], lx: usize) {
    sortd(x, lx);
}

pub(crate) fn sortd(x: &mut [f64], lx: usize) {
    if lx < 2 {
        return;
    }
    let mut ltop = lx + 1;
    for _in in 2..=lx {
        let mut switch = 0;
        ltop -= 1;
        let mut lbig = 1usize;
        for j in 2..=ltop {
            if x[lbig - 1] > x[j - 1] {
                switch = 1;
            } else {
                lbig = j;
            }
        }
        if switch <= 0 {
            return;
        }
        x.swap(lbig - 1, ltop - 1);
    }
}
