//! Port of GROUPIE (PREPRO 2026-2): multi-group averages, self-shielded
//! cross sections and multi-band parameters from linearized ENDF/B data.
//! Input `GROUPIE.INP`, listing `GROUPIE.LST`.
//!
//! Arrays are 1-based as in the Fortran (element 0 is not used). The 2-
//! and 3-dimensional arrays keep the Fortran (column major) layout.

use crate::ffmt;
use crate::prustpro::endfio::{dp, ep1, fint, in9, out9g, zaholm, zaname, Endf};
use crate::prustpro::fio::{self, Rd, L};
use crate::prustpro::linear::{blank, rdi};
use std::ops::{Index, IndexMut};

const MAXPOINT: usize = 120000;
const MAXMAT: usize = 1000;
const MAXBAND: usize = 2;
const MAXGROUP: usize = 20000;
const MAXOUT: usize = 100000;
const MAXTART: usize = 1000;

/// A 1-based REAL*8 array A(N1,N2) in Fortran layout.
#[derive(Clone, Default)]
struct F2 {
    d: Vec<f64>,
    n1: usize,
}

impl F2 {
    fn new(n1: usize, n2: usize) -> F2 {
        F2 { d: vec![0.0; n1 * n2], n1 }
    }
    /// The column A(1,J), A(2,J), ... as a 0-based slice.
    fn col(&self, j: usize) -> &[f64] {
        &self.d[(j - 1) * self.n1..j * self.n1]
    }
    fn col_mut(&mut self, j: usize) -> &mut [f64] {
        &mut self.d[(j - 1) * self.n1..j * self.n1]
    }
}

impl Index<(usize, usize)> for F2 {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.d[(i - 1) + self.n1 * (j - 1)]
    }
}

impl IndexMut<(usize, usize)> for F2 {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.d[(i - 1) + self.n1 * (j - 1)]
    }
}

/// A 1-based REAL*8 array A(N1,N2,N3) in Fortran layout.
#[derive(Clone, Default)]
struct F3 {
    d: Vec<f64>,
    n1: usize,
    n2: usize,
}

impl F3 {
    fn new(n1: usize, n2: usize, n3: usize) -> F3 {
        F3 { d: vec![0.0; n1 * n2 * n3], n1, n2 }
    }
}

impl Index<(usize, usize, usize)> for F3 {
    type Output = f64;
    fn index(&self, (i, j, k): (usize, usize, usize)) -> &f64 {
        &self.d[(i - 1) + self.n1 * ((j - 1) + self.n2 * (k - 1))]
    }
}

impl IndexMut<(usize, usize, usize)> for F3 {
    fn index_mut(&mut self, (i, j, k): (usize, usize, usize)) -> &mut f64 {
        &mut self.d[(i - 1) + self.n1 * ((j - 1) + self.n2 * (k - 1))]
    }
}

/// One line of `GROUPIE.INP` (None at end of file).
fn rd_line(io: &mut Endf) -> Option<Vec<u8>> {
    let u = io.inp;
    match io.u.read(u) {
        Rd::Line(l) => Some(l),
        Rd::Eof => None,
    }
}

fn dash() -> String {
    format!(" {}", "-".repeat(78))
}

fn eqs() -> String {
    format!(" {}", "=".repeat(78))
}

/// All COMMON blocks and SAVEd locals of GROUPIE.
struct G {
    io: Endf,
    // /UNITS/
    otape2: i32,
    ntape: i32,
    list1: i32,
    list3: i32,
    list4: i32,
    iplot: i32,
    // /INPAGE/
    ixylow: [usize; 6],
    ixyhi: [usize; 6],
    iscr: [i32; 6],
    istat1: i32,
    istat2: i32,
    namein: Vec<u8>,
    nameout: Vec<u8>,
    libid: Vec<u8>,
    // /REALLY/
    xe: f64,
    xa: [f64; 6],
    ya: [f64; 6],
    yb: [f64; 6],
    yc: [f64; 6],
    nptab: [usize; 6],
    iptab: [usize; 6],
    nsect: usize,
    isect: usize,
    ntype: usize,
    // /WHATZA/
    atwt: f64,
    iza: i32,
    matnow: i32,
    mfnow: i32,
    // /TEMPO/, /TEMPC/, /ELPASD/, /ELPAS2/
    tmptab: [f64; 4],
    temp1: f64,
    ntemp: usize,
    tinout: [f64; 5],
    tunits: [[u8; 8]; 5],
    tmphol: [[u8; 4]; 4],
    egb: f64,
    tmpk: f64,
    // /TRASH/
    errok: f64,
    er10pc: f64,
    mgroup: i32,
    methodb: i32,
    nband: i32,
    nbmax: i32,
    nbneed: i32,
    mysigma0: i32,
    myxtend: i32,
    zabcd: [u8; 12],
    npage: usize,
    npagm1: usize,
    npt: usize,
    noself: i32,
    lsect: usize,
    fmthol: [u8; 4],
    okmin: [f64; 6],
    redmin: [f64; 6],
    temp3: f64,
    iverse: i32,
    fieldx: [[u8; 11]; 23],
    mylog: [i32; 9],
    liso: i32,
    // /RESCOM/
    res1: f64,
    res2: f64,
    ures1: f64,
    ures2: f64,
    lssf: i32,
    icomp: i32,
    intunr: i32,
    inpart: i32,
    mylawo: i32,
    modget: i32,
    nmatza: usize,
    matmin: [i32; 102],
    mfmin: [i32; 102],
    mtmin: [i32; 102],
    matmax: [i32; 102],
    mfmax: [i32; 102],
    mtmax: [i32; 102],
    imsp: i32,
    ops: [i32; 6],
    izabad: i32,
    sighl1: [[u8; 8]; 13],
    sighl2: [[u8; 8]; 13],
    e1: f64,
    e2: f64,
    e3: f64,
    nunr1: usize,
    nunr2: usize,
    nunrout: usize,
    nbt: [i32; 101],
    int: [i32; 101],
    // groupie.h
    erbtab: F2,
    erlib: F2,
    nbntab: Vec<i32>,
    izatab: Vec<i32>,
    lza: usize,
    egroup: Vec<f64>,
    totav: Vec<f64>,
    eav: Vec<f64>,
    avn: Vec<f64>,
    ngr: usize,
    ngrp1: usize,
    ngrp2: usize,
    igr: usize,
    wtband: F2,
    xcband: F3,
    xcint: F2,
    xcnorm: [f64; 26],
    ermat: F2,
    ernow: F2,
    xcfi: F2,
    avexp: [f64; 26],
    avnorm: [f64; 26],
    sigmab: [f64; 26],
    fst: [f64; 26],
    dfst: [f64; 26],
    ddfst: [f64; 26],
    deavst: [f64; 26],
    shield: [f64; 26],
    ylow: [f64; 6],
    yhigh: [f64; 6],
    ylowp1: [f64; 6],
    ylowp2: [f64; 6],
    ylowp3: [f64; 6],
    yhighp1: [f64; 6],
    yhighp2: [f64; 6],
    yhighp3: [f64; 6],
    point: [[u8; 4]; 26],
    react2: [[u8; 8]; 7],
    react3: [[u8; 8]; 7],
    xcurrlim: F2,
    eavurr: Vec<f64>,
    xcuall: F3,
    wtuband: F2,
    xcuband: F3,
    xgo: Vec<f64>,
    ygo: Vec<f64>,
    xp: F2,
    yp: F2,
    xcall: F3,
    // /FITCOM/, /NEWMOM/
    xcmom: F3,
    xcnew: F3,
    ae2: [f64; 6],
    ae3: [f64; 6],
    // SAVEd locals
    lstmat: i32,
    lstmf: i32,
    gu_xc: f64,
    gu_xalast: f64,
    lptab: [usize; 6],
    gs_ipass: i32,
    gs_xc: f64,
    gs_ratio: f64,
    gs_ratio2: f64,
    gs_avst1: f64,
    bd_err1: f64,
    bd_err2: f64,
    bd_ierr: i32,
    lv_lastza: i32,
    lv_ipass: i32,
    lv_lstmat: i32,
    lv_field1: [[u8; 11]; 7],
    lv_field2: [[u8; 11]; 7],
    t3_lastza: i32,
    t3_ipass: i32,
}

impl G {
    fn new() -> G {
        G {
            io: Endf::new("GROUPIE"),
            otape2: 0,
            ntape: 0,
            list1: 0,
            list3: 0,
            list4: 0,
            iplot: 0,
            ixylow: [0; 6],
            ixyhi: [0; 6],
            iscr: [0; 6],
            istat1: 0,
            istat2: 0,
            namein: vec![b' '; 72],
            nameout: vec![b' '; 72],
            libid: vec![b' '; 72],
            xe: 0.0,
            xa: [0.0; 6],
            ya: [0.0; 6],
            yb: [0.0; 6],
            yc: [0.0; 6],
            nptab: [0; 6],
            iptab: [0; 6],
            nsect: 0,
            isect: 0,
            ntype: 0,
            atwt: 0.0,
            iza: 0,
            matnow: 0,
            mfnow: 0,
            tmptab: [0.0; 4],
            temp1: 0.0,
            ntemp: 0,
            tinout: [0.0; 5],
            tunits: [[b' '; 8]; 5],
            tmphol: [[b' '; 4]; 4],
            egb: 0.0,
            tmpk: 0.0,
            errok: 0.0,
            er10pc: 0.0,
            mgroup: 0,
            methodb: 0,
            nband: 0,
            nbmax: 0,
            nbneed: 0,
            mysigma0: 0,
            myxtend: 0,
            zabcd: [b' '; 12],
            npage: 0,
            npagm1: 0,
            npt: 0,
            noself: 0,
            lsect: 0,
            fmthol: [b' '; 4],
            okmin: [0.0; 6],
            redmin: [0.0; 6],
            temp3: 0.0,
            iverse: 0,
            fieldx: [[b' '; 11]; 23],
            mylog: [0; 9],
            liso: 0,
            res1: 0.0,
            res2: 0.0,
            ures1: 0.0,
            ures2: 0.0,
            lssf: 0,
            icomp: 0,
            intunr: 0,
            inpart: 0,
            mylawo: 0,
            modget: 0,
            nmatza: 0,
            matmin: [0; 102],
            mfmin: [0; 102],
            mtmin: [0; 102],
            matmax: [0; 102],
            mfmax: [0; 102],
            mtmax: [0; 102],
            imsp: 0,
            ops: [0; 6],
            izabad: 0,
            sighl1: [[b' '; 8]; 13],
            sighl2: [[b' '; 8]; 13],
            e1: 0.0,
            e2: 0.0,
            e3: 0.0,
            nunr1: 0,
            nunr2: 0,
            nunrout: 0,
            nbt: [0; 101],
            int: [0; 101],
            erbtab: F2::new(6, MAXMAT),
            erlib: F2::new(25, MAXBAND),
            nbntab: vec![0; MAXMAT + 1],
            izatab: vec![0; MAXMAT + 1],
            lza: 0,
            egroup: vec![0.0; MAXGROUP + 3],
            totav: vec![0.0; MAXGROUP + 3],
            eav: vec![0.0; MAXGROUP + 3],
            avn: vec![0.0; MAXGROUP + 3],
            ngr: 0,
            ngrp1: 0,
            ngrp2: 0,
            igr: 0,
            wtband: F2::new(MAXBAND, MAXGROUP + 2),
            xcband: F3::new(6, MAXBAND, MAXGROUP + 2),
            xcint: F2::new(25, 6),
            xcnorm: [0.0; 26],
            ermat: F2::new(25, MAXBAND),
            ernow: F2::new(25, MAXBAND),
            xcfi: F2::new(25, 6),
            avexp: [0.0; 26],
            avnorm: [0.0; 26],
            sigmab: [0.0; 26],
            fst: [0.0; 26],
            dfst: [0.0; 26],
            ddfst: [0.0; 26],
            deavst: [0.0; 26],
            shield: [0.0; 26],
            ylow: [0.0; 6],
            yhigh: [0.0; 6],
            ylowp1: [0.0; 6],
            ylowp2: [0.0; 6],
            ylowp3: [0.0; 6],
            yhighp1: [0.0; 6],
            yhighp2: [0.0; 6],
            yhighp3: [0.0; 6],
            point: [[b' '; 4]; 26],
            react2: [[b' '; 8]; 7],
            react3: [[b' '; 8]; 7],
            xcurrlim: F2::new(2, 5),
            eavurr: vec![0.0; MAXTART + 1],
            xcuall: F3::new(3, 6, MAXTART),
            wtuband: F2::new(MAXBAND, MAXTART),
            xcuband: F3::new(6, MAXBAND, MAXTART),
            xgo: vec![0.0; MAXOUT + 1],
            ygo: vec![0.0; MAXOUT + 1],
            xp: F2::new(MAXPOINT, 5),
            yp: F2::new(MAXPOINT, 5),
            xcall: F3::new(25, 6, MAXGROUP + 2),
            xcmom: F3::new(3, 5, MAXGROUP + 2),
            xcnew: F3::new(3, 5, MAXGROUP + 2),
            ae2: [0.0; 6],
            ae3: [0.0; 6],
            lstmat: 0,
            lstmf: 0,
            gu_xc: 0.0,
            gu_xalast: 0.0,
            lptab: [1; 6],
            gs_ipass: 0,
            gs_xc: 0.0,
            gs_ratio: 0.0,
            gs_ratio2: 0.0,
            gs_avst1: 0.0,
            bd_err1: 0.0,
            bd_err2: 0.0,
            bd_ierr: 0,
            lv_lastza: -9999,
            lv_ipass: 0,
            lv_lstmat: -9999,
            lv_field1: [[b' '; 11]; 7],
            lv_field2: [[b' '; 11]; 7],
            t3_lastza: -9999,
            t3_ipass: 0,
        }
    }
}

impl G {
    // ------------------------------------------------------------------
    // the main program

    fn warn_min(&mut self, i: usize) {
        let mut f = [b' '; 11];
        out9g(self.redmin[i], &mut f);
        let name = ["Other  ", "Total  ", "Elastic", "Capture", "Fission"][(i - 1).min(4)];
        let s = L::new().s(" WARNING....Minimum ").s(name).s(" in Above Material is ").b(&f).s(" barns.");
        self.lst(&s);
    }

    fn main(&mut self) -> ! {
        const MTNEED: [[i32; 6]; 4] = [[0; 6], [0, 0, 1, 2, 102, 18], [0, 0, 501, 522, 502, 504], [0; 6]];
        self.matnow = 0;
        self.io.timer();
        self.filio1();
        self.block();
        self.npage = MAXPOINT;
        self.npagm1 = self.npage - 1;
        let mut npttot = [0i32; 6];
        let mut nptuse = [0i32; 6];
        for isect in 1..=5 {
            self.okmin[isect] = 0.0;
        }
        self.mylog = [0; 9];
        self.okmin[2] = 0.001;
        self.okmin[3] = 0.001;
        self.lza = 0;
        self.inpart = 1;
        self.res1 = 0.0;
        self.res2 = 0.0;
        self.ures1 = 0.0;
        self.ures2 = 0.0;
        self.lssf = 0;
        self.icomp = 0;
        self.liso = 0;
        self.readin();
        self.io.copyl();
        let d = dash();
        let s = L::new()
            .s(&d)
            .s("\n ENDF/B Tape Label\n")
            .s(&d)
            .s("\n ")
            .b(&self.io.card)
            .s(&ffmt::i(self.io.mfield[0], 4))
            .s("\n")
            .s(&d)
            .s("\n Isotope      MAT MF Fmt Kelvin      Total Elastic Capture Fission   Other\n")
            .s(&" ".repeat(34))
            .s("  Points  Points  Points  Points  Points\n")
            .s(&d);
        self.both(&s);
        let mut lastza = 0;
        let mut mfhout;
        'l20: loop {
            self.nxtmat();
            if self.io.h.mat <= 0 {
                break;
            }
            let (mfh, mth) = (self.io.h.mf, self.io.h.mt);
            if mfh == 1 && mth == 451 {
                self.file1();
                continue;
            }
            if mfh == 2 && mth == 151 {
                self.file2();
                continue;
            }
            if !(mfh == 3 || mfh == 10 || mfh == 23) {
                self.contog();
                self.copysg();
                continue;
            }
            // label 50
            mfhout = mfh;
            if self.iza != lastza {
                lastza = self.iza;
                self.zabcd = zaholm(self.iza, self.liso);
            }
            let mut mpass = 0;
            for isect in 2..=5 {
                nptuse[isect] = 0;
                self.nptab[isect] = 0;
            }
            nptuse[1] = 0;
            for i in 1..=5 {
                self.redmin[i] = 2.0 * self.okmin[i];
            }
            let mut imdone = if self.noself != 0 { 1 } else { 0 };
            #[derive(PartialEq, Clone, Copy)]
            enum Lb {
                L90,
                L110,
                L120,
                L200,
            }
            let mut lb = Lb::L90;
            loop {
                match lb {
                    Lb::L90 => {
                        let mytype = if self.mfnow == 23 {
                            2
                        } else if self.mfnow == 10 {
                            3
                        } else {
                            1
                        };
                        let mth = self.io.h.mt;
                        let mut found = false;
                        self.isect = 6;
                        for isect in 2..=5 {
                            if mth == MTNEED[mytype][isect] {
                                self.isect = isect;
                                found = true;
                                break;
                            }
                        }
                        if found {
                            self.ntype = self.isect;
                            if self.noself > 0 {
                                self.isect = self.lsect;
                            }
                        } else {
                            self.ntype = 1;
                            if !(self.io.otape > 0 || self.list4 > 0) {
                                lb = Lb::L110;
                                continue;
                            }
                            self.isect = self.lsect;
                        }
                        // label 150
                        let mut ns = 1;
                        if self.io.h.mf == 10 {
                            ns = self.io.h.n1;
                        }
                        if self.io.otape > 0 {
                            self.contog();
                        }
                        let isect = self.isect;
                        let ntype = self.ntype;
                        for _ in 0..ns.max(0) {
                            let (temp, _q, _l1, _l2, n1, n2) = self.io.cardi_ld();
                            if mpass <= 0 {
                                mpass = 1;
                                self.temp1 = temp;
                                if self.iverse >= 6 {
                                    self.temp1 = self.temp3;
                                }
                                let mut ntemp = 4;
                                for k in 1..=3 {
                                    if self.temp1 <= self.tmptab[k] {
                                        ntemp = k;
                                        break;
                                    }
                                }
                                self.ntemp = ntemp;
                                self.tmpk = self.temp1 * self.tinout[ntemp];
                                self.tmphol[2].copy_from_slice(&self.tunits[ntemp][0..4]);
                                self.tmphol[3].copy_from_slice(&self.tunits[ntemp][4..8]);
                            }
                            // label 180
                            let n1u = (n1.max(0) as usize).min(100);
                            self.io.terpi(&mut self.nbt[1..], &mut self.int[1..], n1u);
                            self.io.terptest(&self.nbt[1..], &self.int[1..], n1, n2, 3);
                            self.nptab[isect] = n2.max(0) as usize;
                            if ntype != 1 {
                                nptuse[ntype] = n2;
                            } else {
                                nptuse[ntype] += n2;
                            }
                            let t = self.io.itape;
                            self.pagin5(t, isect, ntype);
                            let mth = self.io.h.mt;
                            if mth != 1 && self.io.otape <= 0 && self.list4 <= 0 {
                                continue;
                            }
                            self.isect = isect;
                            self.groupu();
                            if mth != MTNEED[mytype][isect] {
                                self.nptab[isect] = 0;
                            }
                        }
                        if self.io.otape > 0 {
                            let (m, f) = (self.io.h.mat, self.io.h.mf);
                            self.io.outs(m, f);
                        }
                        lb = if self.io.h.mt < 102 { Lb::L110 } else { Lb::L200 };
                    }
                    Lb::L110 => {
                        self.io.skips();
                        lb = Lb::L120;
                    }
                    Lb::L120 => {
                        self.contig();
                        if self.io.h.mt > 0 {
                            lb = Lb::L90;
                        } else if self.io.h.mf <= 0 {
                            lb = Lb::L200;
                        }
                    }
                    Lb::L200 => {
                        if imdone <= 0 {
                            imdone = 1;
                            self.nsect = 2;
                            for ns in (2..=5).rev() {
                                if self.nptab[ns] > 0 {
                                    self.nsect = ns;
                                    break;
                                }
                            }
                            self.groups();
                        }
                        // label 220
                        if self.io.h.mf > 0 {
                            lb = Lb::L110;
                            continue;
                        }
                        break;
                    }
                }
            }
            if mfhout == 3 {
                let s = if self.ures2 > 0.0 {
                    if self.ngr == 616 && self.mysigma0 == 0 {
                        " WARNING - Unresolved Self-Shielding ENDF data is included.\n           ENDF Format MF=2/152 and 2/153 Unresolved Region\n           Output is ALWAYS Cross sections - not F-Factors".to_string()
                    } else {
                        " WARNING - Unresolved Self-Shielding ENDF data NOT included.\n           This would require that you use as your input\n           1) TART 616 groups\n           2) GROUPIE Standard definition of Sigma0\n              (multiples of total cross section in each group)".to_string()
                    }
                } else {
                    format!(" Unresolved Resonance Region... NONE\n WARNING - NO Unresolved Self-Shielding\n{}", dash())
                };
                self.both(&s);
            }
            self.both(dash());
            out9g(self.temp1, &mut self.fieldx[1]);
            let mut l = L::new()
                .b(&self.zabcd)
                .s(&ffmt::i(self.matnow, 5))
                .s(&ffmt::i(mfhout, 3))
                .s("  ")
                .b(&self.fmthol[..1])
                .b(&self.fieldx[1]);
            for i in [2, 3, 4, 5, 1] {
                l = l.s(&ffmt::i(nptuse[i], 8));
            }
            self.both(&l);
            if mfhout == 3 && nptuse[2] <= 0 && self.noself == 0 {
                self.both(" WARNING...Total Cross Section is Not Given for Above Material.\n Self-Shielding and Multiband Calculation Skipped (i.e. Impossible)");
            }
            for i in 1..=self.nsect {
                if self.redmin[i] >= self.okmin[i] {
                    continue;
                }
                self.warn_min(i);
            }
            for i in 1..=5 {
                npttot[i] += nptuse[i];
            }
            continue 'l20;
        }
        // label 350
        if lastza <= 0 {
            self.both(format!(
                "\n WARNING....No Data Found That Satisfied Retrieval Criteria.\n{} Therefore No Data was Group Averaged or Written to OutputFILE.\n{}",
                " ".repeat(11),
                dash()
            ));
        } else {
            let mut s = format!("{}\n{}Totals ", dash(), " ".repeat(27));
            for i in [2, 3, 4, 5, 1] {
                s += &ffmt::i(npttot[i], 8);
            }
            self.both(&s);
            if self.lza > 0 {
                self.lst(format!(
                    "\n\n\n        Maximum per-cent Error During Sigma-0 INTERPOLATION\n{d}\n    ZA *    1 Band  *  2 Bands  *  3 Bands  *  4 Bands  *  5 Bands\n{d}",
                    d = dash()
                ));
                for llza in 1..=self.lza {
                    let nbneed = self.nbntab[llza];
                    let mut s =
                        format!("{} *{}  ", ffmt::i(self.izatab[llza], 6), ffmt::f(self.erbtab[(1, llza)], 10, 2));
                    let n = if (1..=5).contains(&nbneed) { nbneed as usize } else { 1 };
                    for i in 2..=n {
                        s += &format!("*{}  ", ffmt::f(self.erbtab[(i, llza)], 9, 2));
                    }
                    // the remaining ('*',11X) groups; the last 11X is not written
                    let rest = 5 - n;
                    for k in 0..rest {
                        s.push('*');
                        if k + 1 < rest {
                            s += &" ".repeat(11);
                        }
                    }
                    // FORMAT 630: the 2X after the last value is not written
                    let s = s.trim_end_matches(' ').to_string();
                    self.lst(&s);
                }
                self.lst(format!(
                    "\n\n\n        Maximum per-cent Error vs. Sigma-0 for Entire FILE\n{d}\n Index *    1 Band  *  2 Bands  *  3 Bands  *  4 Bands  *  5 Bands\n{d}",
                    d = dash()
                ));
                let nbmax = self.nbmax.max(0) as usize;
                for i in 1..=25 {
                    for nb in 1..=nbmax {
                        self.erlib[(i, nb)] *= 100.0;
                    }
                    let mut s = format!("{} *", ffmt::i(i as i32, 6));
                    for j in 1..=nbmax {
                        if j == 1 {
                            s += &ffmt::f(self.erlib[(i, j)], 10, 2);
                        } else {
                            s += &format!("*{}", ffmt::f(self.erlib[(i, j)], 9, 2));
                        }
                        if j < 5 {
                            s += "  ";
                        }
                    }
                    if nbmax < 5 {
                        s.push('*');
                    }
                    self.lst(&s);
                }
                let sum: i32 = self.mylog[1..=8].iter().sum();
                let lab = [
                    "",
                    " No Self-Shielding (Conserve 1 Moment)..........",
                    " Little Self-Shielding (Conserve 2 Moments).....",
                    " General Self-Shielding (Conserve 3 Moments)....",
                    " Strict Convergence.............................",
                    " Not Strict Convergence.........................",
                    " Soft Convergence...............................",
                    " Very Soft Convergence..........................",
                    " No Convergence.................................",
                ];
                let mut s = format!("{d}\n Summary of Multi-Band Results\n{d}", d = dash());
                for k in 1..=8 {
                    s += &format!("\n{}{}", lab[k], ffmt::i(self.mylog[k], 11));
                }
                s += &format!("\n Sum............................................{}", ffmt::i(sum, 11));
                s += &format!(
                    "\n Check (Evaluations x Groups)...................{}",
                    ffmt::i((self.lza * self.ngr) as i32, 11)
                );
                self.both(&s);
            }
        }
        // label 460
        self.io.h.mat = -1;
        self.io.h.mf = 0;
        self.io.h.mt = 0;
        self.contog();
        self.both(format!(
            "{d}\n Other Points = Points Other Than Total, Elastic, Capture or Fission.\n This Will Always be Zero Unless Unshielded Output is Requested.\n{d}",
            d = dash()
        ));
        self.io.otape = 11;
        self.io.maxie4(1);
        self.io.endit();
    }
}

pub fn run() -> ! {
    let mut g = G::new();
    g.main();
}

impl G {
    fn both<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io.both(s);
    }

    fn lst<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io.lst(s);
    }

    // ------------------------------------------------------------------
    // FILIO1 / FILIO2

    fn filio1(&mut self) {
        self.io.inp = 2;
        self.io.outp = 3;
        self.io.itape = 10;
        self.io.otape = 11;
        self.otape2 = 31;
        self.ntape = 32;
        self.list1 = 33;
        self.list3 = 34;
        self.list4 = 35;
        self.iplot = 16;
        self.iscr = [0, 8, 9, 12, 13, 14];
        self.io.u.open(3, "GROUPIE.LST");
        for k in 1..=5 {
            let u = self.iscr[k];
            self.io.u.open_scratch(u);
        }
        self.istat1 = if self.io.u.open_old(2, "GROUPIE.INP") { 0 } else { 1 };
    }

    fn filio2(&mut self) {
        if self.io.itape > 0 {
            let ni = String::from_utf8_lossy(&self.namein).into_owned();
            if !self.io.u.open_old(10, &ni) {
                self.istat2 = 1;
                return;
            }
        }
        if self.io.otape > 0 {
            let no = String::from_utf8_lossy(&self.nameout).into_owned();
            let u = self.io.otape;
            self.io.u.open(u, &no);
        }
        self.istat2 = 0;
    }

    // ------------------------------------------------------------------
    // BLOCK

    fn block(&mut self) {
        const SIGMAZ: [f64; 12] = [0.0, 1024.0, 512.0, 256.0, 128.0, 64.0, 32.0, 16.0, 8.0, 4.0, 2.0, 1.0];
        const SHIELX: [f64; 25] = [
            0.0, 40000.0, 20000.0, 10000.0, 7000.0, 4000.0, 2000.0, 1000.0, 700.0, 400.0, 200.0, 100.0, 70.0, 40.0,
            20.0, 10.0, 7.0, 4.0, 2.0, 1.0, 0.7, 0.4, 0.0, 0.0, 0.0,
        ];
        const SIGHX1: [&str; 12] = [
            "Averages", "     256", "      64", "      16", "       4", "       1", "     1/4", "    1/16", "    1/64",
            "   1/256", "  1/Tot ", "1/Tot**2",
        ];
        const SIGHX2: [&str; 12] = [
            "Averages", "   10000", "    4000", "    1000", "     400", "     100", "      40", "      10", "       4",
            "       1", "  1/Tot ", "1/Tot**2",
        ];
        for i in 1..=25 {
            self.sigmab[i] = if i <= 12 { SIGMAZ[i - 1] } else { 0.0 };
            self.shield[i] = SHIELX[i - 1];
        }
        let r2 = ["        ", "   Total", " Elastic", " Capture", " Fission", "   Other"];
        let r3 = ["        ", "Total   ", "Elast   ", "Capt.   ", "Fiss.   ", "Other   "];
        for j in 1..=6 {
            self.react2[j].copy_from_slice(r2[j - 1].as_bytes());
            self.react3[j].copy_from_slice(r3[j - 1].as_bytes());
        }
        let tu = ["Kelvin  ", "eV      ", "keV     ", "MeV     "];
        for j in 1..=4 {
            self.tunits[j].copy_from_slice(tu[j - 1].as_bytes());
        }
        for i in 1..=12 {
            self.sighl1[i].copy_from_slice(SIGHX1[i - 1].as_bytes());
            self.sighl2[i].copy_from_slice(SIGHX2[i - 1].as_bytes());
        }
    }

    // ------------------------------------------------------------------
    // READIN

    fn range_line(&self, k: usize) -> String {
        format!(
            "{}{}{}{}{}{}",
            ffmt::i(self.matmin[k], 7),
            ffmt::i(self.mfmin[k], 3),
            ffmt::i(self.mtmin[k], 4),
            ffmt::i(self.matmax[k], 7),
            ffmt::i(self.mfmax[k], 3),
            ffmt::i(self.mtmax[k], 4)
        )
    }

    fn fix_range(&mut self, k: usize) {
        if self.mfmin[k] < 0 {
            self.mfmin[k] = 0;
        }
        if self.mfmax[k] <= 0 {
            self.mfmax[k] = 99;
        }
        if self.mtmin[k] < 0 {
            self.mtmin[k] = 0;
        }
        if self.mtmax[k] <= 0 {
            self.mtmax[k] = 999;
        }
    }

    /// Label 560: ' Execution Terminated' and ENDERROR.
    fn terminated(&mut self) -> ! {
        self.both(" Execution Terminated");
        self.io.enderror();
    }

    fn readin(&mut self) {
        let mylaw = ["                ", "(Histogram)     ", "(Linear Linear) "];
        let messband = ["                            ", "Conserve 1/Total^2          ", "Conserve 1/[Total+<Total>]  "];
        let mess1 = [" MAT", "  ZA"];
        let typel = ["                        ", "(Cross Sections)        ", "(Resonance Integrals)   "];
        let mygrup = [
            "(From Input)    ",
            "(TART)          ",
            "(ORNL)          ",
            "(ORNL)          ",
            "(ORNL)          ",
            "(SAND-II)       ",
            "(SAND-II EXTEND)",
            "(WIMS)          ",
            "(GAM-I)         ",
            "(GAM-II)        ",
            "(MUFT)          ",
            "(ABBN)          ",
            "(TART)          ",
            "(TART)          ",
            "(SAND-II)       ",
            "(SAND-II EXTEND)",
            "(TART)          ",
            "(SAND-II 60 MeV)",
            "(SAND-II 150MeV)",
            "(SAND-II 200MeV)",
            "(UKAEA    1 GeV)",
        ];
        let mut mygrui: [i32; 21] =
            [0, 175, 50, 126, 171, 620, 640, 69, 68, 99, 74, 28, 616, 700, 665, 685, 666, 725, 755, 765, 1102];
        let hweigh = [
            "(Maxwellian-1/E-Fission-Constant)   ",
            "(1/E)                               ",
            "(Flat Weighted)                     ",
            "(From Input)                        ",
        ];
        let errmin = 1.0e-04;
        let erruse = 1.0e-03;
        self.io.h.mat = 0;
        self.io.h.mf = 0;
        self.io.h.mt = 0;
        let mut kerr = 0;
        let boltzm = 8.6348e-05;
        self.tmptab[1] = 0.9999e+00 / boltzm;
        self.tmptab[2] = 9.999e+02 / boltzm;
        self.tmptab[3] = 9.999e+05 / boltzm;
        self.tinout[1] = 1.0;
        self.tinout[2] = boltzm;
        self.tinout[3] = boltzm / 1.0e+03;
        self.tinout[4] = boltzm / 1.0e+06;
        self.lza = 0;
        self.both(format!(" Multi-Group and Multi-Band Parameters from ENDF/B Data (GROUPIE 2026-2)\n{}", dash()));
        let mut ok = false;
        let mut errin = 0.0;
        let mut mspect = 0;
        if self.istat1 != 1 {
            if let Some(l) = rd_line(&mut self.io) {
                let v = [rdi(&l, 0, 11), rdi(&l, 11, 11), rdi(&l, 22, 11), rdi(&l, 33, 11)];
                let f = fio::rd_a(&l, 44, 11);
                let e = rdi(&l, 55, 11);
                let g = rdi(&l, 66, 4);
                if let ([Some(a), Some(b), Some(c), Some(d)], Some(e), Some(g)) = (v, e, g) {
                    self.modget = a;
                    self.mgroup = b;
                    self.methodb = c;
                    mspect = d;
                    self.fieldx[1].copy_from_slice(&f);
                    self.mysigma0 = e;
                    self.myxtend = g;
                    ok = true;
                }
            }
        }
        if ok {
            errin = in9(&self.fieldx[1]);
        } else {
            self.istat1 = 1;
            self.modget = 0;
            self.mgroup = -11;
            self.methodb = 2;
            mspect = 0;
            self.mysigma0 = 0;
            self.myxtend = 0;
        }
        // label 30
        if self.mysigma0 < 0 {
            self.mysigma0 = 1;
            let u = self.io.inp;
            let mut i = 2usize;
            while i <= 22 {
                let l = self.io.u.read_req(u);
                for k in 0..6 {
                    if i > 22 {
                        break;
                    }
                    let f = fio::rd_a(&l, 11 * k, 11);
                    self.fieldx[i].copy_from_slice(&f);
                    i += 1;
                }
            }
            for i in 2..=22 {
                self.shield[i] = in9(&self.fieldx[i]);
            }
            let mut s = format!(" Sigma0 values read as input\n{}", dash());
            for (a, b) in [(2, 7), (8, 13), (14, 19), (20, 22)] {
                s.push_str("\n ");
                for i in a..=b {
                    s += &ep1(self.shield[i], 11, 4);
                }
            }
            s += &format!("\n{}", dash());
            self.both(&s);
            let mut myerr = 0;
            for i in 2..=22 {
                if self.shield[i] <= self.shield[i + 1] {
                    let s = format!(
                        " ERROR - Sigma0 NOT in DESCENDING value order{}{}{}",
                        ffmt::i(i as i32, 5),
                        ep1(self.shield[i], 11, 4),
                        ep1(self.shield[i + 1], 11, 4)
                    );
                    self.both(&s);
                    myerr += 1;
                }
            }
            if myerr != 0 {
                self.both(format!("{}\n Execution terminated due to error in input\n\n", dash()));
                self.io.enderror();
            }
            for i in 2..=10 {
                let z = self.shield[2 * i];
                out8(z, &mut self.sighl2[i]);
            }
        }
        // label 50: filenames
        let mut got_in = false;
        let mut got_out = false;
        if self.istat1 != 1 {
            if let Some(l) = rd_line(&mut self.io) {
                self.namein = fio::rd_a(&l, 0, 72);
                if blank(&self.namein) {
                    self.namein = fio::rd_a(b"ENDFB.IN", 0, 72);
                }
                got_in = true;
                if let Some(l) = rd_line(&mut self.io) {
                    self.nameout = fio::rd_a(&l, 0, 72);
                    if blank(&self.nameout) {
                        self.nameout = fio::rd_a(b"ENDFB.OUT", 0, 72);
                    }
                    got_out = true;
                }
            }
        }
        if !got_in {
            self.namein = fio::rd_a(b"ENDFB.IN", 0, 72);
        }
        if !got_out {
            self.nameout = fio::rd_a(b"ENDFB.OUT", 0, 72);
            self.istat1 = 1;
        }
        let s = L::new()
            .s(" ENDF/B Input and Output Data Filenames\n ")
            .b(&self.namein)
            .s("\n ")
            .b(&self.nameout)
            .s("\n")
            .s(&dash());
        self.both(&s);
        // options
        let mut tempmin = 0.0;
        let mut ok = false;
        if self.istat1 != 1 {
            if let Some(l) = rd_line(&mut self.io) {
                let v = [rdi(&l, 0, 11), rdi(&l, 11, 11), rdi(&l, 22, 11), rdi(&l, 33, 11), rdi(&l, 44, 11)];
                let f = fio::rd_a(&l, 55, 11);
                if v.iter().all(|x| x.is_some()) {
                    for k in 0..5 {
                        self.ops[k + 1] = v[k].unwrap();
                    }
                    self.fieldx[1].copy_from_slice(&f);
                    ok = true;
                }
            }
        }
        if ok {
            tempmin = in9(&self.fieldx[1]);
        } else {
            self.istat1 = 1;
            self.ops = [0, 1, 1, 1, 1, 1];
        }
        if self.istat1 != 1 {
            let u = self.io.inp;
            let l = self.io.u.read_req(u);
            self.libid = fio::rd_a(&l, 0, 72);
        } else {
            self.istat1 = 1;
            self.libid = vec![b' '; 72];
        }
        // label 160
        if self.modget != 0 {
            self.modget = 1;
        }
        if self.methodb != 0 {
            self.methodb = 2;
        }
        if self.ops[1] < 0 || self.ops[1] > 2 {
            self.ops[1] = 0;
        }
        if self.ops[5] < 0 || self.ops[5] > 2 {
            self.ops[5] = 0;
        }
        let imops1 = (self.ops[1] + 1) as usize;
        let imops5 = (self.ops[5] + 1) as usize;
        if self.ops[4].abs() > 2 {
            self.ops[4] = 0;
        }
        self.mylawo = self.ops[4];
        if self.methodb == 0 {
            self.ops[2] = 0;
            self.ops[3] = 0;
        } else if !(self.ops[2] != 0 || self.ops[3] != 0) {
            self.methodb = 0;
        }
        self.nbmax = self.methodb;
        if self.nbmax == 1 {
            self.nbmax = 2;
        }
        let msptab;
        if mspect < 0 {
            if mspect < -2 {
                mspect = -2;
            }
            if mspect == -1 {
                self.imsp = 2;
                msptab = 30000;
            } else {
                self.imsp = 1;
                msptab = 16724;
            }
        } else {
            if mspect <= 1 {
                mspect = 0;
            }
            let mut m = mspect;
            if m < 1 {
                m = 2;
            }
            msptab = m;
            self.imsp = 3;
            if mspect > 0 {
                self.imsp = 4;
            }
        }
        self.errok = erruse;
        if errin >= errmin {
            self.errok = errin;
        }
        self.er10pc = 0.1 * self.errok;
        if self.mysigma0 <= 0 {
            self.mysigma0 = 0;
        }
        if self.mysigma0 > 0 {
            self.mysigma0 = 1;
        }
        let mut ipick = 0;
        let mut opsc = [" Yes"; 6];
        for i in 1..=5 {
            if self.ops[i].abs() > 0 {
                opsc[i] = " Yes";
                ipick = 1;
                continue;
            }
            opsc[i] = "  No";
            match i {
                1 => {
                    self.list1 = 0;
                    self.iplot = 0;
                }
                2 => self.list3 = 0,
                3 => self.otape2 = 0,
                4 => self.io.otape = 0,
                _ => self.list4 = 0,
            }
        }
        self.filio2();
        if self.istat2 == 1 {
            let s = L::new().s("\n\n ERROR - Opening ENDF/B data file\n ").b(&self.namein).s("\n\n");
            self.both(&s);
            self.io.enderror();
        }
        if self.otape2 != 0 || self.list1 != 0 || self.list3 != 0 {
            self.noself = 0;
            self.lsect = 4;
        } else {
            self.noself = 1;
            self.lsect = 2;
        }
        if !(self.mgroup >= -19 && self.mgroup <= MAXGROUP as i32) {
            let s = format!(
                "\n Number of Groups={} (MUST be -19 to {})",
                ffmt::i(self.mgroup, 5),
                ffmt::i(MAXGROUP as i32, 5)
            );
            self.lst(&s);
            self.terminated();
        }
        // label 300
        let mut imgr = (self.mgroup.abs() + 2) as usize;
        if self.mgroup > 0 {
            imgr = 1;
        }
        mygrui[0] = self.mgroup;
        out9g(self.errok, &mut self.fieldx[1]);
        let s = L::new()
            .s(" Retrieval Criteria------------       ")
            .s(mess1[self.modget as usize])
            .s("\n Number of Energy Groups-------")
            .s(&ffmt::i(mygrui[imgr - 1], 11))
            .s(" ")
            .s(mygrup[imgr - 1])
            .s("\n Maximum Number of Bands/Group-")
            .s(&ffmt::i(self.nbmax, 11))
            .s(" ")
            .s(messband[self.methodb as usize])
            .s("\n Points in Weighting Spectrum--")
            .s(&ffmt::i(msptab, 11))
            .s(" ")
            .s(hweigh[self.imsp as usize - 1])
            .s("\n Band Selection Criteria-------")
            .b(&self.fieldx[1])
            .s(" (No Longer Used)");
        self.both(&s);
        if self.mysigma0 == 0 {
            self.both(" Sigma-0 Definition------------ Multiple of Unshielded Total in Each Group");
        } else {
            self.both(" Sigma-0 Definition------------ Same barns Values in Each Group");
        }
        if self.myxtend == 0 {
            self.both(" High E Cross Section Extension = Zero (ENDF Standard Definition)");
        } else {
            self.myxtend = 0;
            self.both(" High E Cross Section Extension = Input Ignored - will use = Zero (ENDF Standard)");
        }
        if self.mysigma0 != 0 && self.nbmax > 0 {
            let s = format!(
                "{}\n ERROR - Multi-Band Parameters Require that Sigma-0\n         be Multiples of the Unshielded Total. You MUST\n         Turn off either Multi-bands or Sigma-0 Definition.\n         EXECUTION TERMINATED.\n{}",
                dash(),
                eqs()
            );
            self.both(&s);
            self.io.enderror();
        }
        // MYLAW(MYLAWO+1) for a negative MYLAWO is outside the array in
        // the Fortran; these are the bytes the gfortran build has there
        // (the end of TYPEL, then zero padding).
        let law: &str = match self.mylawo {
            -1 => "                ",
            -2 => "rals)           ",
            m => mylaw[m as usize],
        };
        let s = format!(
            "{}\n Self-Shielded Listing---------       {} {}\n Multi-Band Listing------------       {}\n Multi-Band Library File-------       {}\n Unshielded Averages in ENDF/B-       {} {}\n Unshielded Averages Listing---       {} {}",
            dash(),
            opsc[1],
            typel[imops1 - 1],
            opsc[2],
            opsc[3],
            opsc[4],
            law,
            opsc[5],
            typel[imops5 - 1]
        );
        self.both(&s);
        if mspect == -2 {
            if tempmin > 1000.0 {
                tempmin = 1000.0;
            }
            if tempmin <= 0.0 {
                tempmin = 0.0253;
            }
            let s = format!(" Maxwellian Temperature--------{} eV", ep1(tempmin, 11, 4));
            self.both(&s);
        }
        let s = L::new()
            .s(&dash())
            .s("\n Multi-Band Library Identification (no longer used)\n")
            .s(&dash())
            .s("\n ")
            .b(&self.libid)
            .s("\n")
            .s(&dash());
        self.both(&s);
        if ipick == 0 {
            self.lst("\n No Output Options Selected---Execution Terminated");
            self.terminated();
        }
        // label 320
        if self.modget == 0 {
            self.both(format!(
                " MAT/MF/MT Ranges\n{d}\n    Minimum       Maximum\n    MAT MF  MT    MAT MF  MT\n{d}",
                d = dash()
            ));
        } else {
            self.both(format!(
                " ZA/MF/MT Ranges\n{d}\n    Minimum       Maximum\n     ZA MF  MT     ZA MF  MT\n{d}",
                d = dash()
            ));
        }
        let rng = |l: &[u8]| -> Option<[i32; 6]> {
            Some([rdi(l, 0, 6)?, rdi(l, 6, 2)?, rdi(l, 8, 3)?, rdi(l, 11, 6)?, rdi(l, 17, 2)?, rdi(l, 19, 3)?])
        };
        let mut have = false;
        if self.istat1 != 1 {
            if let Some(v) = rd_line(&mut self.io).and_then(|l| rng(&l)) {
                self.set_range(1, v);
                have = true;
            }
        }
        if !have {
            self.istat1 = 1;
            self.set_range(1, [0; 6]);
        }
        if !(self.matmin[1] > 0 || self.matmax[1] > 0) {
            self.matmax[1] = 9999;
            self.fix_range(1);
            self.modget = 0;
            self.nmatza = 2;
            let s = format!("{} (Default Option)", self.range_line(1));
            self.both(&s);
        } else {
            if self.matmax[1] < self.matmin[1] {
                self.matmax[1] = self.matmin[1];
            }
            self.fix_range(1);
            let s = self.range_line(1);
            self.both(&s);
            let mut n = 2usize;
            let mut stop = false;
            while n <= 101 {
                self.nmatza = n;
                if self.istat1 == 1 {
                    stop = true;
                    break;
                }
                let Some(v) = rd_line(&mut self.io).and_then(|l| rng(&l)) else {
                    self.istat1 = 1;
                    stop = true;
                    break;
                };
                self.set_range(n, v);
                if self.matmin[n] <= 0 && self.matmax[n] <= 0 {
                    stop = true;
                    break;
                }
                if self.matmax[n] < self.matmin[n] {
                    self.matmax[n] = self.matmin[n];
                }
                self.fix_range(n);
                let s = self.range_line(n);
                self.both(&s);
                n += 1;
            }
            if !stop {
                self.both("\n\n ERROR - Over 100 ranges----Execution Terminated");
                self.terminated();
            }
        }
        // label 390
        self.nmatza -= 1;
        if self.nmatza > 0 && !(1..=self.nmatza).any(|im| self.mfmin[im] <= 2 && self.mfmax[im] > 2) {
            let s = format!(
                "{e}\n WARNING - Requested MAT/MF/MT ranges IGNORS MF=2 Resonance Parameters.\n           This prevents Unresolved Resonance Region Calculation.\n           To include Unresolved Resonance Region CHANGE INPUT Parameters \n           and RE-RUN.\n{e}",
                e = eqs()
            );
            self.both(&s);
        }
        // label 410: group structure
        if self.mgroup <= 0 {
            if self.mgroup < 0 {
                self.mgroup = -self.mgroup;
            }
            let m = self.mgroup;
            self.ngr = self.grope(m);
            self.ngrp1 = self.ngr + 1;
            self.ngrp2 = self.ngr + 2;
        } else {
            self.ngr = self.mgroup as usize;
            self.ngrp1 = self.ngr + 1;
            self.ngrp2 = self.ngr + 2;
            let u = self.io.inp;
            let n = self.ngrp1;
            self.io.listiv(u, &mut self.egroup[1..], n);
            let mut s = format!("{d}\n Group Energy Boundaries\n{d}\n", d = dash());
            for _ in 0..6 {
                s += "   Energy-eV";
            }
            s += &format!("\n{}", dash());
            let mut i = 1;
            while i <= n {
                let ii = (i + 5).min(n);
                s.push('\n');
                for iii in i..=ii {
                    let mut f = [b' '; 11];
                    out9g(self.egroup[iii], &mut f);
                    s.push(' ');
                    s += &String::from_utf8_lossy(&f);
                }
                i += 6;
            }
            self.lst(&s);
        }
        // label 460
        for i in 1..=self.ngr {
            self.eav[i] = 0.5 * (self.egroup[i] + self.egroup[i + 1]);
            if self.egroup[i] < self.egroup[i + 1] {
                continue;
            }
            kerr = 1;
            let mut f1 = [b' '; 11];
            let mut f2 = [b' '; 11];
            out9g(self.egroup[i], &mut f1);
            out9g(self.egroup[i + 1], &mut f2);
            let s = L::new()
                .s("\n Group Energy Boundaries are NOT in Ascending Energy Order\n Group")
                .s(&ffmt::i(i as i32, 5))
                .s(" ")
                .b(&f1)
                .s(" to ")
                .b(&f2)
                .s(" eV");
            self.lst(&s);
        }
        if kerr > 0 {
            self.terminated();
        }
        if mspect == 0 {
            self.nptab[1] = 2;
            self.ixylow[1] = 0;
            self.ixyhi[1] = 2;
            self.yp[(1, 1)] = 1.0;
            self.yp[(2, 1)] = 1.0;
            self.xp[(1, 1)] = self.egroup[1];
            self.xp[(2, 1)] = self.egroup[self.ngrp1];
        } else if mspect > 0 {
            self.nptab[1] = mspect as usize;
            let u = self.io.inp;
            self.pagin5(u, 1, 1);
            let (elowd, _) = self.xypage(1, 1);
            let (ehighd, _) = self.xypage(mspect as usize, 1);
            if !(elowd <= self.egroup[1] && ehighd >= self.egroup[self.ngrp1]) {
                let mut f = [[b' '; 11]; 4];
                out9g(elowd, &mut f[0]);
                out9g(ehighd, &mut f[1]);
                out9g(self.egroup[1], &mut f[2]);
                out9g(self.egroup[self.ngrp1], &mut f[3]);
                let s = L::new()
                    .s("\n Energy Spectrum from")
                    .b(&f[0])
                    .s(" to ")
                    .b(&f[1])
                    .s(" eV\n Does NOT Span the Group Range from")
                    .b(&f[2])
                    .s(" to ")
                    .b(&f[3])
                    .s(" eV");
                self.lst(&s);
                self.terminated();
            }
        } else {
            let mut elow = self.egroup[1];
            let mut ehigh = self.egroup[self.ngrp1];
            if elow > 1.0e-05 {
                elow = 1.0e-05;
            }
            if ehigh < 2.0e+07 {
                ehigh = 2.0e+07;
            }
            if mspect != -2 {
                self.nptab[1] = msptab as usize;
                self.ixylow[1] = 0;
                self.ixyhi[1] = msptab as usize;
                let n = self.nptab[1];
                let mut xp = std::mem::take(&mut self.xp);
                let mut yp = std::mem::take(&mut self.yp);
                overe(xp.col_mut(1), yp.col_mut(1), n, elow, ehigh);
                self.xp = xp;
                self.yp = yp;
            } else {
                let tempm = tempmin;
                let wa = 9.65e+5;
                let wb = 2.29e-6;
                let mut etab = [0.0; 6];
                etab[1] = elow;
                etab[2] = 4.0 * tempm;
                etab[3] = 6.7e+04;
                etab[4] = 1.0e+07;
                etab[5] = ehigh;
                if etab[5] < etab[4] {
                    etab[5] = etab[4];
                }
                self.nptab[1] = msptab as usize;
                let mut xp = std::mem::take(&mut self.xp);
                let mut yp = std::mem::take(&mut self.yp);
                let mut n = self.nptab[1];
                spectm(xp.col_mut(1), yp.col_mut(1), &mut n, &etab, tempm, wa, wb);
                self.nptab[1] = n;
                self.xp = xp;
                self.yp = yp;
                self.ixylow[1] = 0;
                self.ixyhi[1] = self.nptab[1];
            }
        }
        // label 510
        self.nsect = 4;
        if self.nbmax >= 1 {
            for nb in 1..=MAXBAND {
                for i in 1..=25 {
                    self.erlib[(i, nb)] = 0.0;
                }
            }
        }
    }

    fn set_range(&mut self, k: usize, v: [i32; 6]) {
        self.matmin[k] = v[0];
        self.mfmin[k] = v[1];
        self.mtmin[k] = v[2];
        self.matmax[k] = v[3];
        self.mfmax[k] = v[4];
        self.mtmax[k] = v[5];
    }

    // ------------------------------------------------------------------
    // NXTMAT, MYWANT, CONTIG, CONTOG and the copy entries

    fn nxtmat(&mut self) {
        let found;
        loop {
            self.contig();
            if self.io.h.mf > 0 {
                self.iza = fint(self.io.h.c1);
                self.atwt = self.io.h.c2;
                let (iza, mat, mf, mt) = (self.iza, self.io.h.mat, self.io.h.mf, self.io.h.mt);
                let mmm = self.mywant(iza, mat, mf, mt);
                if mmm < 0 {
                    found = false;
                    break;
                }
                if mmm > 0 {
                    found = true;
                    break;
                }
                self.io.skips();
                continue;
            }
            if self.io.h.mat < 0 {
                found = false;
                break;
            }
        }
        if !found {
            // label 30
            self.io.h.mat = -1;
            self.io.h.mf = 0;
            self.io.h.mt = 0;
            if self.matnow > 0 {
                self.io.maxie3(1);
            }
        }
        // label 40
        if self.io.h.mat != self.matnow {
            if self.matnow > 0 {
                self.io.maxie3(1);
            }
            self.iverse = 6;
            self.fmthol = *b"    ";
            self.matnow = self.io.h.mat;
            self.io.maxie0();
            self.inpart = 1;
            self.res1 = 0.0;
            self.res2 = 0.0;
            self.ures1 = 0.0;
            self.ures2 = 0.0;
        }
        self.mfnow = self.io.h.mf;
    }

    fn mywant(&self, iza: i32, mat: i32, mf: i32, mt: i32) -> i32 {
        let mut low = if self.modget != 0 { 1 } else { 0 };
        for k in 1..=self.nmatza {
            if self.modget == 0 {
                if mat > self.matmax[k] {
                    continue;
                }
                low = 1;
                if mat < self.matmin[k] {
                    continue;
                }
            } else if iza < self.matmin[k] || iza > self.matmax[k] {
                continue;
            }
            if mf < self.mfmin[k] || mf > self.mfmax[k] {
                continue;
            }
            if mt < self.mtmin[k] || mt > self.mtmax[k] {
                continue;
            }
            return k as i32;
        }
        if low <= 0 {
            -1
        } else {
            0
        }
    }

    fn contig(&mut self) {
        loop {
            self.io.conti();
            let h = self.io.h;
            if h.mt > 0 {
                let izatry = fint(h.c1);
                let mmm = self.mywant(izatry, h.mat, h.mf, h.mt);
                if mmm < 0 {
                    break;
                }
                if mmm == 0 {
                    self.io.skips();
                    continue;
                }
                return;
            }
            if h.mf <= 0 || h.mat == 0 {
                return;
            }
            if h.mat < 0 {
                break;
            }
        }
        self.io.h.mat = -1;
        self.io.h.mf = 0;
        self.io.h.mt = 0;
    }

    fn contog(&mut self) {
        if self.io.otape <= 0 {
            return;
        }
        let (mat, mf) = (self.io.h.mat, self.io.h.mf);
        if self.lstmat > 0 && !(mat == self.lstmat && mf == self.lstmf) {
            let m = self.lstmat;
            self.io.outf(m);
            if mat != self.lstmat {
                self.io.outm();
            }
        }
        self.io.conto();
        self.lstmat = self.io.h.mat;
        self.lstmf = self.io.h.mf;
    }

    /// One line of ITAPE in the format (16A4,A2,I4,I2,I3,I5): the 66
    /// characters and MAT, MF, MT.
    fn rd_card(&mut self) -> (Vec<u8>, [i32; 3]) {
        let t = self.io.itape;
        let l = self.io.u.read_req(t);
        let card = fio::rd_a(&l, 0, 66);
        let mf = [fio::rd_i(&l, 66, 4, t), fio::rd_i(&l, 70, 2, t), fio::rd_i(&l, 72, 3, t)];
        (card, mf)
    }

    /// WRITE(OTAPE,'(16A4,A2,I4,I2,I3,I5)') CARDX,MFIELD: the list ends
    /// before the I5, so the line has no sequence number.
    fn wr_card(&mut self, card: &[u8], mf: [i32; 3]) {
        let o = self.io.otape;
        let line = L::new().b(card).s(&ffmt::i(mf[0], 4)).s(&ffmt::i(mf[1], 2)).s(&ffmt::i(mf[2], 3));
        self.io.u.write(o, line.0);
    }

    fn copysg(&mut self) {
        loop {
            let (card, mf) = self.rd_card();
            if self.io.otape > 0 {
                if mf[2] > 0 {
                    self.wr_card(&card, mf);
                } else {
                    self.io.outs(mf[0], mf[1]);
                }
            }
            self.lstmat = mf[0];
            self.lstmf = mf[1];
            if mf[2] <= 0 {
                return;
            }
        }
    }

    // ------------------------------------------------------------------
    // ACEENDF: the unresolved region 2-band data as MF=2 MT=152/153

    fn aceendf(&mut self) {
        let mut name = [b' '; 20];
        name[..20].copy_from_slice(b"ZA000000.URR.ENDF   ");
        zaname(self.iza, &mut name[..]);
        let myunit = self.io.otape;
        self.io.otape = self.ntape;
        let path = String::from_utf8_lossy(&name).trim_end().to_string();
        let o = self.io.otape;
        self.io.u.open(o, &path);
        let s = L::new().b(&self.zabcd).s(" Unresolved Region 2-Band Data  PREPRO/GROUPIE(2026-2)8000 0  0    0");
        self.io.u.write(o, s.0);
        self.lssf = 0;
        self.intunr = 2;
        self.io.h.c1 = self.iza as f64;
        self.io.h.c2 = self.atwt;
        self.io.h.l1 = 0;
        self.io.h.l2 = 0;
        self.io.h.n1 = 0;
        self.io.h.n2 = 0;
        self.io.ld.c1 = self.temp1;
        self.io.ld.c2 = 0.0;
        self.io.ld.l1 = 0;
        self.io.ld.l2 = 0;
        self.io.ld.n1 = 0;
        self.io.ld.n2 = 0;
        self.io.h.mat = self.matnow;
        self.io.h.mf = 2;
        self.finalout();
        self.mf2mt152();
        self.mf2mt153();
        let m = self.io.h.mat;
        self.io.outf(m);
        self.io.outm();
        self.io.outt();
        self.io.u.close(o);
        self.io.otape = myunit;
    }

    fn finalout(&mut self) {
        let (g1, g2) = (self.ngrp1, self.ngrp2);
        for ir in 1..=6 {
            self.xcuall[(1, ir, 1)] = self.xcall[(1, ir, g1)];
            self.xcuall[(2, ir, 1)] = self.xcall[(23, ir, g1)];
            self.xcuall[(3, ir, 1)] = self.xcall[(24, ir, g1)];
            self.xcuband[(ir, 1, 1)] = self.xcband[(ir, 1, g1)];
            self.xcuband[(ir, 2, 1)] = self.xcband[(ir, 2, g1)];
            let mut ii = 1;
            for igr in self.nunr1..=self.nunr2 {
                ii += 1;
                self.xcuall[(1, ir, ii)] = self.xcall[(1, ir, igr)];
                self.xcuall[(2, ir, ii)] = self.xcall[(23, ir, igr)];
                self.xcuall[(3, ir, ii)] = self.xcall[(24, ir, igr)];
                self.xcuband[(ir, 1, ii)] = self.xcband[(ir, 1, igr)];
                self.xcuband[(ir, 2, ii)] = self.xcband[(ir, 2, igr)];
            }
            ii += 1;
            self.xcuall[(1, ir, ii)] = self.xcall[(1, ir, g2)];
            self.xcuall[(2, ir, ii)] = self.xcall[(23, ir, g2)];
            self.xcuall[(3, ir, ii)] = self.xcall[(24, ir, g2)];
            self.xcuband[(ir, 1, ii)] = self.xcband[(ir, 1, g2)];
            self.xcuband[(ir, 2, ii)] = self.xcband[(ir, 2, g2)];
        }
        self.wtuband[(1, 1)] = self.wtband[(1, g1)];
        self.wtuband[(2, 1)] = self.wtband[(2, g1)];
        let mut ii = 1;
        for igr in self.nunr1..=self.nunr2 {
            ii += 1;
            self.wtuband[(1, ii)] = self.wtband[(1, igr)];
            self.wtuband[(2, ii)] = self.wtband[(2, igr)];
        }
        ii += 1;
        self.wtuband[(1, ii)] = self.wtband[(1, g2)];
        self.wtuband[(2, ii)] = self.wtband[(2, g2)];
    }

    fn mf2mt152(&mut self) {
        let sigz = [1.0e10, 0.0];
        self.io.h.mf = 2;
        self.io.h.mt = 152;
        self.io.h.l1 = self.lssf;
        self.io.h.l2 = 0;
        self.io.h.n1 = 0;
        self.io.h.n2 = self.intunr;
        self.io.ld.l1 = 5;
        self.io.ld.l2 = 2;
        self.io.ld.n2 = self.nunrout as i32;
        let nreac = 5;
        let mut ii = 0;
        for z in sigz {
            ii += 1;
            self.xgo[ii] = z;
        }
        for iunrx in 1..=self.nunrout {
            ii += 1;
            self.xgo[ii] = self.eavurr[iunrx];
            for ireac in 1..=nreac {
                let ireac1 = [0, 2, 3, 5, 4, 2][ireac];
                ii += 1;
                self.xgo[ii] = self.xcuall[(1, ireac1, iunrx)];
                ii += 1;
                let k9 = if ireac != 5 { 2 } else { 3 };
                self.xgo[ii] = self.xcuall[(k9, ireac1, iunrx)];
            }
        }
        self.io.ld.n1 = ii as i32;
        self.mf2_out(ii);
    }

    fn mf2_out(&mut self, n1: usize) {
        self.io.conto();
        let ld = self.io.ld;
        self.io.cardo(ld.c1, ld.c2, ld.l1, ld.l2, ld.n1, ld.n2);
        self.io.listo9(&self.xgo[1..], n1);
        let (m, f) = (self.io.h.mat, self.io.h.mf);
        self.io.outs(m, f);
    }

    fn mf2mt153(&mut self) {
        self.io.h.mf = 2;
        self.io.h.mt = 153;
        self.io.h.l1 = 0;
        self.io.h.l2 = 0;
        self.io.h.n1 = self.intunr;
        self.io.h.n2 = 2;
        self.io.ld.l1 = self.lssf;
        self.io.ld.l2 = self.icomp;
        self.io.ld.n2 = self.nunrout as i32;
        let nbin = 2;
        let mut ii = 0;
        for iunrx in 1..=self.nunrout {
            ii += 1;
            self.xgo[ii] = self.eavurr[iunrx];
            for ipar in 1..=6 {
                for ibin in 1..=nbin {
                    ii += 1;
                    self.xgo[ii] = if ipar == 1 {
                        self.wtuband[(ibin, iunrx)]
                    } else if ipar == 6 {
                        0.0
                    } else {
                        let ipar1 = [0, 0, 2, 3, 5, 4][ipar];
                        self.xcuband[(ipar1, ibin, iunrx)]
                    };
                }
            }
        }
        self.io.ld.n1 = ii as i32;
        self.mf2_out(ii);
    }
}

/// `INTOUT`: INTX right adjusted in FIELD (blank for zero).
fn intout(intx: i32, field: &mut [u8]) {
    for c in field.iter_mut() {
        *c = b' ';
    }
    let mut ii = intx;
    let mut i = field.len();
    while i >= 1 {
        if ii <= 0 {
            return;
        }
        let kk = ii / 10;
        let ll = ii - 10 * kk;
        field[i - 1] = b'0' + ll as u8;
        ii = kk;
        i -= 1;
    }
}

/// `OUT8`: an 8 character sigma-0 label.
fn out8(z: f64, zchar: &mut [u8; 8]) {
    *zchar = [b' '; 8];
    if !(z < 1.0) {
        let mut ii = fint(z);
        for i in (2..=8).rev() {
            let jj = ii / 10;
            let kk = ii - 10 * jj;
            zchar[i - 1] = b'0' + kk as u8;
            if jj <= 0 {
                return;
            }
            ii = jj;
        }
        return;
    }
    zchar[1] = b'.';
    for i in 3..=8 {
        zchar[i - 1] = b'0';
    }
    let mut ii = fint(1.0e+6 * z);
    for i in (3..=8).rev() {
        let jj = ii / 10;
        let kk = ii - 10 * jj;
        zchar[i - 1] = b'0' + kk as u8;
        if jj <= 0 {
            return;
        }
        ii = jj;
    }
}

impl G {
    fn copyfg(&mut self) {
        loop {
            let (card, mf) = self.rd_card();
            if mf[1] <= 0 {
                return;
            }
            if self.io.otape <= 0 {
                continue;
            }
            if mf[2] <= 0 {
                self.io.outs(mf[0], mf[1]);
                continue;
            }
            self.wr_card(&card, mf);
            self.lstmat = mf[0];
            self.lstmf = mf[1];
        }
    }

    fn copy1g(&mut self) {
        let (card, mf) = self.rd_card();
        if self.io.otape <= 0 {
            return;
        }
        if mf[2] > 0 {
            self.wr_card(&card, mf);
        } else {
            self.io.outs(mf[0], mf[1]);
        }
        self.lstmat = mf[0];
        self.lstmf = mf[1];
    }
}

impl G {
    // ------------------------------------------------------------------
    // FILE1: MF=1 MT=451, with the GROUPIE comment lines added

    fn file1(&mut self) {
        let fmttab = [b'4', b'5', b'6', b'7'];
        let mut pd = [[b' '; 66]; 6];
        let t: [&str; 6] = [
            " ***************** Program GROUPIE (VERSION 2026-2)***********",
            " Unshielded Group Averages Using 12345 Groups                 ",
            " Weighting Spectrum: Maxwellian,1/E,Fission,Constant Spectrum ",
            " Weighting Spectrum: 1/E Spectrum                             ",
            " Weighting Spectrum: Flat (Constant) Spectrum                 ",
            " Weighting Spectrum: Input Spectrum                           ",
        ];
        for (k, s) in t.iter().enumerate() {
            pd[k][..s.len()].copy_from_slice(s.as_bytes());
        }
        for k in 62..66 {
            pd[0][k] = b'*';
        }
        self.inpart = 1;
        self.contog();
        let (mut c1, mut c2, mut l1, mut l2, mut n1, mut n2) = self.cardi_f1();
        self.iverse = 4;
        let lisox = l2;
        if !(n1 > 0 && n2 == 0) {
            let n2in = n2;
            self.io.cardo(c1, c2, l1, l2, n1, n2);
            (c1, c2, l1, l2, n1, n2) = self.cardi_f1();
            self.iverse = 5;
            if n2in > 0 {
                let n1in = n1;
                self.io.cardo(c1, c2, l1, l2, n1, n2);
                (c1, c2, l1, l2, n1, n2) = self.cardi_f1();
                self.iverse = 6;
                self.temp3 = c1;
                self.inpart = n1in / 10;
                self.liso = lisox;
                l1 = 1;
                self.io.ld.l1 = 1;
            }
        }
        self.fmthol = [fmttab[(self.iverse - 4) as usize], b' ', b' ', b' '];
        if self.io.otape > 0 {
            self.io.cardo(c1, c2, l1, l2, n1 + 3, n2);
            for _ in 0..n1.max(0) {
                self.copy1g();
            }
            let p = pd[0];
            self.io.hollyo(&p);
            intout(self.ngr as i32, &mut pd[1][33..38]);
            let p = pd[1];
            self.io.hollyo(&p);
            let k = match self.imsp {
                1 => 2,
                2 => 3,
                3 => 4,
                4 => 5,
                _ => 0,
            };
            if k > 0 {
                let p = pd[k];
                self.io.hollyo(&p);
            }
        }
        self.copyfg();
    }

    /// CARDI(C1,C2,L1,L2,N1,N2) of FILE1: C1, C2 are local, L1..N2 are
    /// in /LEADER/.
    fn cardi_f1(&mut self) -> (f64, f64, i32, i32, i32, i32) {
        let r = self.io.cardi();
        let l = &mut self.io.ld;
        (l.l1, l.l2, l.n1, l.n2) = (r.2, r.3, r.4, r.5);
        r
    }

    // ------------------------------------------------------------------
    // FILE2: copy MF=2 MT=151 and find the resonance region limits

    /// CARDIO into /HEADER/ C1H, C2H, L1H, L2H, N1H, N2H.
    fn cardio_h(&mut self) -> (f64, f64, i32, i32, i32, i32) {
        let r = self.io.cardio();
        let h = &mut self.io.h;
        (h.c1, h.c2, h.l1, h.l2, h.n1, h.n2) = r;
        r
    }

    /// CARDIO into /LEADER/.
    fn cardio_l(&mut self) -> (f64, f64, i32, i32, i32, i32) {
        let r = self.io.cardio();
        let l = &mut self.io.ld;
        (l.c1, l.c2, l.l1, l.l2, l.n1, l.n2) = r;
        r
    }

    fn copy1g_n(&mut self, n: i32, step: i32) {
        let mut i = 1;
        while i <= n {
            self.copy1g();
            i += step;
        }
    }

    fn file2(&mut self) {
        self.inpart = 1;
        self.res1 = 0.0;
        self.res2 = 0.0;
        self.ures1 = 0.0;
        self.ures2 = 0.0;
        self.contog();
        let nis = self.io.h.n1;
        'l280: {
            for _is in 1..=nis {
                let (c1, c2, l1, lfw, ner, n2) = self.io.cardio();
                self.io.h.c1 = c1;
                self.io.h.c2 = c2;
                self.io.h.l1 = l1;
                self.io.h.n2 = n2;
                for _jer in 1..=ner {
                    let (el, eh, mut lru, lrf, n1h, n2h) = self.io.cardio();
                    self.io.h.n1 = n1h;
                    self.io.h.n2 = n2h;
                    if lru > 3 {
                        lru -= 3;
                    }
                    let nro = n1h;
                    if nro == 1 {
                        let (_, _, _, _, n1, n2) = self.cardio_l();
                        self.copy1g_n(n1, 3);
                        self.copy1g_n(n2, 3);
                    }
                    if lru < 1 {
                        self.cardio_h();
                        continue;
                    }
                    if lru == 1 {
                        if self.res2 <= 0.0 {
                            self.res1 = el;
                            self.res2 = eh;
                            if nis <= 1 && ner <= 1 {
                                self.io.list2g(self.res1, self.res2, self.ures1, self.ures2);
                                break 'l280;
                            }
                        } else {
                            if el < self.res1 {
                                self.res1 = el;
                            }
                            if eh > self.res2 {
                                self.res2 = eh;
                            }
                        }
                    } else if self.ures2 <= 0.0 {
                        self.ures1 = el;
                        self.ures2 = eh;
                        if nis <= 1 {
                            self.io.list2g(self.res1, self.res2, self.ures1, self.ures2);
                            break 'l280;
                        }
                    } else {
                        if el < self.ures1 {
                            self.ures1 = el;
                        }
                        if eh > self.ures2 {
                            self.ures2 = eh;
                        }
                    }
                    // label 30
                    if lru == 1 {
                        match lrf {
                            1 | 2 | 3 => {
                                let (_, _, _, _, nls, _) = self.cardio_h();
                                for _ in 0..nls.max(0) {
                                    let (_, _, _, _, _, nrs) = self.cardio_h();
                                    self.copy1g_n(nrs, 1);
                                }
                            }
                            4 => {
                                let (_, _, _, _, nls, _) = self.cardio_h();
                                let (_, _, _, _, nx6, _) = self.cardio_h();
                                self.copy1g_n(nx6, 6);
                                for _ in 0..nls.max(0) {
                                    let (_, _, _, _, njs, _) = self.cardio_h();
                                    for _ in 0..njs.max(0) {
                                        let (_, _, _, _, _, nlj) = self.cardio_h();
                                        for _ in 0..nlj.max(0) {
                                            self.copy1g();
                                            self.copy1g();
                                        }
                                    }
                                }
                            }
                            7 => {
                                let (_, _, _, _, njs, _) = self.cardio_l();
                                let (_, _, _, _, npp12, _) = self.cardio_l();
                                self.copy1g_n(npp12, 6);
                                for _ in 0..njs.max(0) {
                                    let (_, _, _, _, nch6, _) = self.cardio_l();
                                    self.copy1g_n(nch6, 6);
                                    let (_, _, _, _, _, nrs) = self.cardio_l();
                                    self.copy1g_n(nrs, 1);
                                }
                            }
                            _ => self.file2_error(),
                        }
                    } else if lru == 2 {
                        match lrf {
                            1 => {
                                if lfw <= 0 {
                                    let (_, _, l1h, _, nls, _) = self.cardio_h();
                                    self.lssf = l1h;
                                    for _ in 0..nls.max(0) {
                                        let (_, _, _, _, _, njs) = self.cardio_h();
                                        self.copy1g_n(njs, 1);
                                    }
                                } else {
                                    let (_, _, l1h, _, ne, nls) = self.cardio_h();
                                    self.lssf = l1h;
                                    self.copy1g_n(ne, 6);
                                    for _ in 0..nls.max(0) {
                                        let (_, _, _, _, njs, _) = self.cardio_h();
                                        for _ in 0..njs.max(0) {
                                            let (_, _, _, _, nep6, _) = self.cardio_h();
                                            self.copy1g_n(nep6, 6);
                                        }
                                    }
                                }
                            }
                            2 => {
                                let (_, _, l1h, _, nls, _) = self.cardio_h();
                                self.lssf = l1h;
                                for _ in 0..nls.max(0) {
                                    let (_, _, _, _, njs, _) = self.cardio_h();
                                    for _ in 0..njs.max(0) {
                                        let (_, _, _, _, ne6p6, _) = self.cardio_h();
                                        self.copy1g_n(ne6p6, 6);
                                    }
                                }
                            }
                            _ => self.file2_error(),
                        }
                    } else {
                        self.file2_error();
                    }
                }
            }
        }
        self.copyfg();
    }

    fn file2_error(&mut self) -> ! {
        let s = format!(
            "{e}\n ERROR - Reading MF/MT=2/151 Resonance Parameters.\n         Execution Terminated.\n{e}",
            e = eqs()
        );
        self.both(&s);
        self.io.enderror();
    }
}

impl G {
    // ------------------------------------------------------------------
    // PAGIN5, XYPAGE: tables in memory pages with scratch file overflow

    fn oblock(&mut self, nscr: i32, itype: usize) {
        let n = self.npage;
        let (x, y) = (&self.xp.col(itype)[..n], &self.yp.col(itype)[..n]);
        self.io.u.uwrite_arrs(nscr, &[x, y]);
    }

    fn iblock(&mut self, nscr: i32, itype: usize) {
        let n = self.npage;
        let x = &mut self.xp.col_mut(itype)[..n];
        let y = &mut self.yp.col_mut(itype)[..n];
        self.io.u.uread_arrs_req(nscr, &mut [x, y]);
    }

    fn pagin5(&mut self, ktape: i32, itype: usize, ntype: usize) {
        if itype == 1 {
            let d = dash();
            let s = format!(
                "{d}\n Weighting Spectrum (Linearly Interpolable)\n{d}\n   Energy-eV   Spectrum    Energy-eV   Spectrum    Energy-eV   Spectrum\n{d}"
            );
            self.lst(&s);
            self.io.maxie1(0, 0, 0);
        } else {
            let h = self.io.h;
            self.io.maxie1(h.mat, h.mf, h.mt);
        }
        let nscr = self.iscr[itype];
        let isave = self.io.itape;
        self.io.itape = ktape;
        self.io.elast = 0.0;
        let n2x = self.nptab[itype];
        let (mfh, mth) = (self.io.h.mf, self.io.h.mt);
        let mut npt = 1usize;
        while npt <= n2x {
            self.npt = npt;
            let nnpt = (npt + self.npagm1).min(n2x);
            let ihigh = nnpt - npt + 1;
            self.io.pointi(self.xp.col_mut(itype), self.yp.col_mut(itype), ihigh);
            if mfh == 3 && self.ures2 > 0.0 {
                let iurr = match mth {
                    1 => 2,
                    2 => 3,
                    102 => 4,
                    18 => 5,
                    _ => 0,
                };
                if iurr > 0 {
                    for k in 1..=ihigh {
                        let (x, y) = (self.xp[(k, itype)], self.yp[(k, itype)]);
                        if x < self.ures1 {
                            continue;
                        }
                        if x == self.ures1 {
                            self.xcurrlim[(1, iurr)] = y;
                        }
                        if x > self.ures1 && self.xcurrlim[(1, iurr)] <= 0.0 {
                            self.xcurrlim[(1, iurr)] = y;
                        }
                        if x < self.ures2 {
                            continue;
                        }
                        self.xcurrlim[(2, iurr)] = y;
                        break;
                    }
                }
            }
            // label 20
            let (x, y) = (self.xp[(ihigh, itype)], self.yp[(ihigh, itype)]);
            self.io.maxie2(x, y);
            if npt == 1 && mfh == 3 && self.xp[(1, itype)] < self.ures2 {
                if (51..=91).contains(&mth) {
                    self.icomp = mth;
                    if mth > 51 {
                        self.icomp = 4;
                    }
                }
                if (103..=107).contains(&mth) && self.icomp < 1000 {
                    self.icomp += 1000 * mth;
                }
            }
            // label 30
            if !(251..=253).contains(&mth) {
                for i in 1..=ihigh {
                    let (x, y) = (self.xp[(i, itype)], self.yp[(i, itype)]);
                    if x < self.egroup[1] || x > self.egroup[self.ngrp1] {
                        continue;
                    }
                    if y < self.redmin[ntype] {
                        self.redmin[ntype] = y;
                    }
                }
            }
            if itype == 1 {
                let mut s = String::new();
                let mut i = 1;
                while i <= ihigh {
                    let ii = (i + 2).min(ihigh);
                    if !s.is_empty() {
                        s.push('\n');
                    }
                    s.push(' ');
                    for iii in i..=ii {
                        if iii > i {
                            s += "  ";
                        }
                        let mut f = [b' '; 11];
                        out9g(self.xp[(iii, 1)], &mut f);
                        s += &String::from_utf8_lossy(&f);
                        out9g(self.yp[(iii, 1)], &mut f);
                        s += &String::from_utf8_lossy(&f);
                    }
                    i += 3;
                }
                if ihigh > 0 {
                    self.lst(&s);
                }
            }
            if n2x > self.npage {
                if npt == 1 {
                    self.io.u.rewind(nscr);
                }
                self.oblock(nscr, itype);
            }
            npt += self.npage;
        }
        self.npt = npt;
        if n2x <= self.npage {
            self.ixylow[itype] = 0;
            self.ixyhi[itype] = n2x;
        } else {
            self.io.u.endfile(nscr);
            self.io.u.rewind(nscr);
            self.iblock(nscr, itype);
            self.ixylow[itype] = 0;
            self.ixyhi[itype] = self.npage;
        }
        if itype == 1 && self.redmin[1] < self.okmin[1] {
            let mut f = [b' '; 11];
            out9g(self.redmin[1], &mut f);
            let s = L::new()
                .s(&eqs())
                .s("\n ERROR - Minimum Weighting Spectrum Value is ")
                .b(&f)
                .s("\n         It MUST be Positive for Calculations.\n         Execution Terminated.\n")
                .s(&eqs());
            self.both(&s);
            self.io.enderror();
        }
        self.io.itape = isave;
    }

    fn xypage(&mut self, i: usize, itype: usize) -> (f64, f64) {
        if !(i > 0 && i <= self.nptab[itype]) {
            let s = format!(
                " XYPAGE..Index={} (MUST be 1 TO{})",
                ffmt::i(i as i32, 6),
                ffmt::i(self.nptab[itype] as i32, 6)
            );
            self.lst(&s);
            return (0.0, 0.0);
        }
        if i <= self.ixylow[itype] {
            self.ixyhi[itype] = 0;
            let nscr = self.iscr[itype];
            self.io.u.rewind(nscr);
            self.next_block(itype);
        }
        while i > self.ixyhi[itype] {
            self.next_block(itype);
        }
        let icore = i - self.ixylow[itype];
        (self.xp[(icore, itype)], self.yp[(icore, itype)])
    }

    /// XYPAGE label 20.
    fn next_block(&mut self, itype: usize) {
        self.ixylow[itype] = self.ixyhi[itype];
        self.ixyhi[itype] += self.npage;
        let nscr = self.iscr[itype];
        self.iblock(nscr, itype);
    }

    // ------------------------------------------------------------------
    // GROUPU: unshielded group averages of section ISECT

    fn groupu(&mut self) {
        let isect = self.isect;
        let jj = self.nptab[isect];
        let mut j = 0usize;
        let mut found = false;
        for jp in 1..=jj {
            j = jp;
            (self.xa[2], self.ya[2]) = self.xypage(j, isect);
            if self.ya[2] > 0.0 {
                found = true;
                break;
            }
            self.gu_xalast = self.xa[2];
        }
        let mut igrlow = 0usize;
        if found {
            self.iptab[1] = 0;
            j -= 1;
            if j > 0 {
                self.xa[2] = self.gu_xalast;
            }
            if j < 1 {
                j = 1;
            }
            self.lptab[isect] = j;
            self.iptab[isect] = j - 1;
            match (2..=self.ngrp1).find(|&igr| self.xa[2] < self.egroup[igr]) {
                None => {
                    found = false;
                    self.igr = self.ngrp1 + 1;
                }
                Some(igr) => {
                    igrlow = igr - 1;
                    self.igr = igr;
                }
            }
        }
        if !found {
            // label 180
            igrlow = self.ngr;
            self.avn[self.ngr] = 0.0;
        } else {
            let jsect = [0, 1, isect];
            let mut xb = self.egroup[igrlow];
            for i in 1..=2 {
                let iisect = jsect[i];
                let mut l70 = false;
                loop {
                    if !(self.iptab[iisect] < self.nptab[iisect]) {
                        self.xa[i] = 2.0e+20;
                        break;
                    }
                    self.iptab[iisect] += 1;
                    let n = self.iptab[iisect];
                    (self.xa[i], self.ya[i]) = self.xypage(n, iisect);
                    if self.xa[i] > xb {
                        l70 = true;
                        break;
                    }
                    self.gu_xc = self.xa[i];
                    self.yb[i] = self.ya[i];
                }
                if l70 {
                    if !(self.iptab[iisect] > self.lptab[iisect]) {
                        self.ya[i] = 0.0;
                        self.yb[i] = 0.0;
                        self.iptab[iisect] = self.lptab[iisect] - 1;
                    } else {
                        let xc = self.gu_xc;
                        self.yb[i] = ((xb - xc) * self.ya[i] + (self.xa[i] - xb) * self.yb[i]) / (self.xa[i] - xc);
                    }
                }
            }
            for igr in igrlow..=self.ngr {
                self.igr = igr;
                self.xe = self.egroup[igr + 1];
                let xe = self.xe;
                let mut xcint1 = 0.0;
                let mut xcnrm1 = 0.0;
                loop {
                    // label 100
                    let xc = xb;
                    self.gu_xc = xc;
                    self.yc[1] = self.yb[1];
                    self.yc[2] = self.yb[2];
                    xb = xe;
                    if self.xa[1] < xb {
                        xb = self.xa[1];
                    }
                    if self.xa[2] < xb {
                        xb = self.xa[2];
                    }
                    for i in 1..=2 {
                        let iisect = jsect[i];
                        let mut l120 = self.xa[i] > xb;
                        if !l120 {
                            self.yb[i] = self.ya[i];
                            if self.iptab[iisect] < self.nptab[iisect] {
                                self.iptab[iisect] += 1;
                                let n = self.iptab[iisect];
                                (self.xa[i], self.ya[i]) = self.xypage(n, iisect);
                                continue;
                            }
                            if self.iptab[iisect] == self.nptab[iisect] {
                                self.iptab[iisect] += 1;
                                if self.myxtend <= 0 {
                                    self.ya[i] = 0.0;
                                }
                                continue;
                            }
                            self.xa[i] = 2.0e+20;
                            if self.myxtend <= 0 {
                                self.ya[i] = 0.0;
                                self.yb[i] = 0.0;
                                continue;
                            }
                            l120 = true;
                        }
                        if l120 {
                            self.yb[i] = ((xb - xc) * self.ya[i] + (self.xa[i] - xb) * self.yc[i]) / (self.xa[i] - xc);
                        }
                    }
                    let de = xb - xc;
                    if de > 0.0 {
                        let avsour = self.yb[1] + self.yc[1];
                        xcnrm1 += de * avsour;
                        xcint1 += de
                            * (avsour * (self.yb[2] + self.yc[2])
                                + (self.yb[1] - self.yc[1]) * (self.yb[2] - self.yc[2]) / 3.0);
                    }
                    if !(xb < xe) {
                        break;
                    }
                }
                self.avn[igr] = if xcnrm1 > 0.0 { 0.5 * xcint1 / xcnrm1 } else { 0.0 };
                if self.ntype == 2 {
                    self.totav[igr] = self.avn[igr];
                }
            }
            self.igr = self.ngr + 1;
        }
        // label 190
        if self.io.otape > 0 {
            self.tab1(igrlow);
        }
        if self.list4 > 0 {
            self.listav(igrlow);
        }
    }
}

impl G {
    // ------------------------------------------------------------------
    // GROUPS: self-shielded group averages (and multi-band parameters)

    fn groups(&mut self) {
        let (zero, one, two) = (0.0f64, 1.0f64, 2.0f64);
        let f3 = 2.0 / 3.0;
        let f5 = 2.0 / 5.0;
        let f7 = 2.0 / 7.0;
        let f9 = 2.0 / 9.0;
        let f11 = 2.0 / 11.0;
        let f13 = 2.0 / 13.0;
        let f15 = 2.0 / 15.0;
        let ratmin = 1.0e-4;
        if self.gs_ipass <= 0 {
            self.gs_ipass = 1;
            let mut ii = 22;
            for i in 2..=11 {
                self.sigmab[ii] = 1.0 / self.sigmab[i];
                ii -= 1;
            }
            self.sigmab[23] = 0.0;
        }
        self.nunr1 = 0;
        self.nunr2 = 0;
        self.e1 = 0.0;
        self.e2 = 0.0;
        self.e3 = 0.0;
        if self.nptab[2] == 0 {
            return;
        }
        self.izabad = 0;
        out9g(self.tmpk, &mut self.fieldx[4]);
        if self.nbmax >= 1 {
            for nb in 1..=self.nbmax as usize {
                for i in 1..=25 {
                    self.ermat[(i, nb)] = 0.0;
                }
            }
        }
        self.nbneed = 1;
        let nsect = self.nsect;
        let mut xb = self.egroup[1];
        for ksect in 1..=nsect {
            self.iptab[ksect] = 0;
            let mut l80 = false;
            loop {
                if !(self.iptab[ksect] < self.nptab[ksect]) {
                    self.xa[ksect] = 2.0e+20;
                    break;
                }
                self.iptab[ksect] += 1;
                let n = self.iptab[ksect];
                (self.xa[ksect], self.ya[ksect]) = self.xypage(n, ksect);
                if self.xa[ksect] > xb {
                    l80 = true;
                    break;
                }
                self.gs_xc = self.xa[ksect];
                self.yb[ksect] = self.ya[ksect];
            }
            if l80 {
                if !(self.iptab[ksect] > 1) {
                    self.ya[ksect] = 0.0;
                    self.yb[ksect] = 0.0;
                    self.iptab[ksect] = 0;
                } else {
                    let xc = self.gs_xc;
                    self.yb[ksect] =
                        ((xb - xc) * self.ya[ksect] + (self.xa[ksect] - xb) * self.yb[ksect]) / (self.xa[ksect] - xc);
                }
            }
        }
        let mut ybb = [0.0f64; 6];
        let mut ycc = [0.0f64; 6];
        for igr in 1..=self.ngr {
            // IGR is in /GROUPR/
            self.igr = igr;
            let mut notplus = 0;
            self.egb = xb;
            self.xe = self.egroup[igr + 1];
            let xe = self.xe;
            for l in 1..=25 {
                self.xcnorm[l] = 0.0;
            }
            for ksect in 2..=nsect {
                self.ylow[ksect] = self.yb[ksect];
                self.yhigh[ksect] = self.yb[ksect];
                for l in 1..=25 {
                    self.xcint[(l, ksect)] = 0.0;
                }
            }
            let avxcgp = self.totav[igr];
            if self.mysigma0 == 0 {
                for l in 2..=23 {
                    self.shield[l] = self.sigmab[l] * avxcgp;
                }
            } else if !(avxcgp > 0.0) {
                for l in 2..=23 {
                    self.sigmab[l] = 0.0;
                }
            } else {
                for l in 2..=23 {
                    self.sigmab[l] = self.shield[l] / avxcgp;
                }
            }
            loop {
                // label 190
                let xc = xb;
                self.gs_xc = xc;
                xb = xe;
                for ksect in 1..=nsect {
                    self.yc[ksect] = self.yb[ksect];
                    if self.xa[ksect] < xb {
                        xb = self.xa[ksect];
                    }
                }
                for ksect in 1..=nsect {
                    let mut l220 = self.xa[ksect] > xb;
                    if !l220 {
                        self.yb[ksect] = self.ya[ksect];
                        if self.iptab[ksect] < self.nptab[ksect] {
                            self.iptab[ksect] += 1;
                            let n = self.iptab[ksect];
                            (self.xa[ksect], self.ya[ksect]) = self.xypage(n, ksect);
                            continue;
                        }
                        if self.iptab[ksect] == self.nptab[ksect] {
                            self.iptab[ksect] += 1;
                            if self.myxtend <= 0 {
                                self.ya[ksect] = 0.0;
                            }
                            continue;
                        }
                        self.xa[ksect] = 2.0e+20;
                        if self.myxtend <= 0 {
                            self.ya[ksect] = 0.0;
                            self.yb[ksect] = 0.0;
                            continue;
                        }
                        l220 = true;
                    }
                    if l220 {
                        self.yb[ksect] = ((xb - xc) * self.ya[ksect] + (self.xa[ksect] - xb) * self.yb[ksect])
                            / (self.xa[ksect] - xc);
                    }
                }
                let de = xb - xc;
                if de > 0.0 {
                    for ksect in 1..=nsect {
                        ybb[ksect] = self.yb[ksect];
                        ycc[ksect] = self.yc[ksect];
                    }
                    if self.yb[2] <= 0.0 || self.yc[2] <= 0.0 {
                        notplus = 1;
                    }
                    if self.yb[3] <= 0.0 || self.yc[3] <= 0.0 {
                        notplus = 1;
                    }
                    for ksect in 2..=nsect {
                        if self.ylow[ksect] < ybb[ksect] {
                            if self.yhigh[ksect] < ybb[ksect] {
                                self.yhigh[ksect] = ybb[ksect];
                            }
                        } else if self.ylow[ksect] != ybb[ksect] {
                            self.ylow[ksect] = ybb[ksect];
                        }
                    }
                    let avsour = ybb[1] + ycc[1];
                    let dsour = ybb[1] - ycc[1];
                    let dst1 = ybb[2] - ycc[2];
                    for l in 2..=23 {
                        let ybp = ybb[2] + self.shield[l];
                        let ycp = ycc[2] + self.shield[l];
                        self.gs_avst1 = ybp + ycp;
                        let avst1 = self.gs_avst1;
                        if avst1 > 0.0 {
                            self.deavst[l] = de / avst1;
                            self.gs_ratio = dst1 / avst1;
                        } else {
                            self.deavst[l] = zero;
                            self.gs_ratio = zero;
                        }
                        let ratio = self.gs_ratio;
                        self.gs_ratio2 = ratio * ratio;
                        let ratio2 = self.gs_ratio2;
                        if !(ratio2 < ratmin) {
                            let mut xx = (one + ratio) / (one - ratio);
                            xx = crate::fmath::log(xx) / ratio;
                            self.fst[l] = xx;
                            xx = (two - xx) / ratio;
                            self.dfst[l] = xx;
                            self.ddfst[l] = -xx / ratio;
                        } else {
                            let xx = (((((f15 * ratio2 + f13) * ratio2 + f11) * ratio2 + f9) * ratio2 + f7) * ratio2
                                + f5)
                                * ratio2
                                + f3;
                            self.ddfst[l] = xx;
                            self.dfst[l] = -ratio * xx;
                            self.fst[l] = two + ratio2 * xx;
                        }
                    }
                    let (ratio, ratio2, avst1) = (self.gs_ratio, self.gs_ratio2, self.gs_avst1);
                    self.fst[24] = 2.0 / (1.0 - ratio2);
                    self.dfst[24] = ratio * (self.ddfst[23] - self.fst[24]);
                    self.ddfst[24] = self.fst[24] - 2.0 * self.ddfst[23];
                    self.fst[25] = 0.5 * (self.fst[24] * self.fst[24]);
                    self.dfst[25] = -ratio * self.fst[25];
                    self.ddfst[25] = self.ddfst[23] + ratio2 * self.fst[25];
                    self.deavst[24] = self.deavst[23] / avst1;
                    self.deavst[25] = self.deavst[24] / avst1;
                    self.xcnorm[1] += de * avsour;
                    for l in 2..=25 {
                        self.fst[l] *= self.deavst[l];
                        self.dfst[l] *= self.deavst[l];
                        self.ddfst[l] *= self.deavst[l];
                        self.xcnorm[l] += avsour * self.fst[l] + dsour * self.dfst[l];
                    }
                    for ksect in 2..=nsect {
                        let avstn = ybb[ksect] + ycc[ksect];
                        let dstn = ybb[ksect] - ycc[ksect];
                        let a1 = avstn * avsour;
                        let a2 = dstn * avsour + dsour * avstn;
                        let a3 = dstn * dsour;
                        self.xcint[(1, ksect)] += de * (a1 + a3 / 3.0);
                        for l in 2..=25 {
                            self.xcint[(l, ksect)] += a1 * self.fst[l] + a2 * self.dfst[l] + a3 * self.ddfst[l];
                        }
                    }
                }
                // label 330
                if !(xb < xe) {
                    break;
                }
            }
            for i in 1..=25 {
                if !(self.xcnorm[i] > 0.0) {
                    for ksect in 2..=nsect {
                        self.xcint[(i, ksect)] = 0.0;
                    }
                    continue;
                }
                self.xcnorm[i] *= 2.0;
                for ksect in 2..=nsect {
                    self.xcint[(i, ksect)] /= self.xcnorm[i];
                }
            }
            if notplus == 0 {
                for kk in 2..=25 {
                    if self.xcint[(kk, 2)] > 1.000001 * self.xcint[(kk - 1, 2)]
                        || self.xcint[(kk, 2)] > 1.000001 * self.xcint[(1, 2)]
                    {
                        let s = format!(" IGR={}", ffmt::i(igr as i32, 5));
                        self.both(&s);
                        let mut s = String::new();
                        for ii in 1..=25 {
                            if ii > 1 {
                                s.push('\n');
                            }
                            let x = self.xcint[(ii, 2)];
                            s += &format!(
                                "{}{}{} BEFORE SUM",
                                ffmt::i(ii as i32, 8),
                                dp(x, 20, 12),
                                ffmt::f(x / self.xcint[(1, 2)], 20, 12)
                            );
                        }
                        self.both(&s);
                    }
                }
            }
            for i in 1..=25 {
                let mut therest = 0.0;
                for ksect in 3..=nsect {
                    therest += self.xcint[(i, ksect)];
                }
                self.xcint[(i, 6)] = self.xcint[(i, 2)] - therest;
                if self.xcint[(i, 6)] < 1.0e-6 * self.xcint[(i, 2)] {
                    self.xcint[(i, 6)] = 0.0;
                    self.xcint[(i, 2)] = therest;
                }
            }
            if self.xcint[(23, 2)] > 0.9999 * self.xcint[(1, 2)] {
                notplus = 1;
            }
            if notplus != 0 {
                for ksect in 2..=6 {
                    for i in 2..=25 {
                        self.xcint[(i, ksect)] = self.xcint[(1, ksect)];
                    }
                }
            }
            out9g(self.egb, &mut self.fieldx[1]);
            for ksect in 2..=6 {
                if ksect == 6 && self.xcint[(1, ksect)] <= 1.0e-6 * self.xcint[(1, 2)] {
                    continue;
                }
                let mut xcints = self.xcint[(1, ksect)];
                out9g(xcints, &mut self.fieldx[2]);
                if self.ops[1] == 2 {
                    xcints = crate::fmath::log(self.egroup[igr + 1] / self.egroup[igr]) * xcints;
                }
                out9g(xcints, &mut self.fieldx[3]);
                if !(self.xcint[(1, ksect)] > 0.0) {
                    self.xcfi[(1, ksect)] = 1.0;
                    for l in 2..=25 {
                        self.xcfi[(l, ksect)] = 0.0;
                    }
                    continue;
                }
                for l in 2..=25 {
                    self.xcfi[(l, ksect)] = self.xcint[(l, ksect)] / self.xcint[(1, ksect)];
                }
            }
            if self.methodb != 0 {
                self.bandit();
            }
            for is in 1..=25 {
                for ir in 1..=6 {
                    self.xcall[(is, ir, igr)] = self.xcint[(is, ir)];
                }
            }
        }
        self.igr = self.ngr + 1;
        if self.methodb != 0 {
            let mut erbig = [0.0f64; 6];
            for nb in 1..=self.nbneed as usize {
                erbig[nb] = 0.0;
                for i in 1..=25 {
                    if self.ermat[(i, nb)] > self.erlib[(i, nb)] {
                        self.erlib[(i, nb)] = self.ermat[(i, nb)];
                    }
                    if i > 23 {
                        continue;
                    }
                    if self.ermat[(i, nb)] > erbig[nb] {
                        erbig[nb] = self.ermat[(i, nb)];
                    }
                }
                erbig[nb] *= 100.0;
            }
            self.lza += 1;
            if self.lza > MAXMAT {
                let s = format!(
                    "{e}\n ERROR - More than{} Materials.\n         Execution Terminated.\n{e}",
                    ffmt::i(MAXMAT as i32, 6),
                    e = eqs()
                );
                self.both(&s);
                self.io.enderror();
            }
            let lza = self.lza;
            self.izatab[lza] = self.iza;
            self.nbntab[lza] = self.nbneed;
            for i in 1..=self.nbneed as usize {
                self.erbtab[(i, lza)] = erbig[i];
            }
            if self.ures2 > 0.0 && self.ngr == 616 && self.mysigma0 == 0 {
                self.urrfit();
                self.aceendf();
            }
            if self.list3 > 0 {
                self.banlst();
            }
            if self.otape2 > 0 {
                self.banout();
            }
        }
        // label 460
        if self.list1 > 0 {
            self.xclst();
        }
        if self.iplot > 0 {
            self.plotit();
        }
    }
}

impl G {
    // ------------------------------------------------------------------
    // Unresolved resonance region: URRLIMIT, URRFIT, MOMENTS, FITZ, PLOTIT

    fn urrlimit(&mut self) {
        if self.ures2 <= 0.0 {
            return;
        }
        self.nunr1 = 0;
        self.nunr2 = 0;
        for igr in 1..=self.ngr {
            if self.egroup[igr] <= self.ures1 {
                continue;
            }
            if self.nunr1 == 0 {
                self.nunr1 = igr;
                continue;
            }
            if self.egroup[igr + 1] >= self.ures2 {
                continue;
            }
            self.nunr2 = igr;
        }
        self.eavurr[1] = self.ures1;
        self.nunrout = 1;
        for igr in self.nunr1..=self.nunr2 {
            self.nunrout += 1;
            self.eavurr[self.nunrout] = self.eav[igr];
        }
        self.nunrout += 1;
        self.eavurr[self.nunrout] = self.ures2;
        self.eav[self.ngrp1] = self.ures1;
        self.eav[self.ngrp2] = self.ures2;
        for k in 2..=5 {
            self.xcall[(1, k, self.ngrp1)] = self.xcurrlim[(1, k)];
            self.xcall[(1, k, self.ngrp2)] = self.xcurrlim[(2, k)];
        }
    }

    fn urrfit(&mut self) {
        if self.ures2 <= 0.0 {
            return;
        }
        self.urrlimit();
        self.moments();
        let (a, b) = (self.ures1, self.ures2);
        self.fitz(a, b);
        self.mbmaker();
    }

    fn moments(&mut self) {
        for igr in 1..=self.ngr {
            let (w1, w2) = (self.wtband[(1, igr)], self.wtband[(2, igr)]);
            let (t1, t2) = (self.xcband[(2, 1, igr)], self.xcband[(2, 2, igr)]);
            let avtotg = w1 * t1 + w2 * t2;
            let sum1t = 1.0;
            let sum2t = w1 / t1 + w2 / t2;
            let sum3t = w1 / (t1 + avtotg) + w2 / (t2 + avtotg);
            for ir in 2..=5 {
                let p1 = w1 * self.xcband[(ir, 1, igr)];
                let p2 = w2 * self.xcband[(ir, 2, igr)];
                let sum1r = p1 + p2;
                let sum2r = p1 / t1 + p2 / t2;
                let sum3r = p1 / (t1 + avtotg) + p2 / (t2 + avtotg);
                let m = &mut self.xcmom;
                m[(1, ir, igr)] = sum1r / sum1t;
                m[(2, ir, igr)] = sum2r / sum2t;
                m[(3, ir, igr)] = sum3r / sum3t;
                if m[(1, ir, igr)] > 0.0 {
                    // black_box: the divisions must not be done before
                    // the test (0/0 would set the invalid flag that the
                    // STOP note reports)
                    let d = std::hint::black_box(m[(1, ir, igr)]);
                    m[(3, ir, igr)] = m[(3, ir, igr)] / d;
                    m[(2, ir, igr)] = m[(2, ir, igr)] / d;
                    m[(1, ir, igr)] = m[(1, ir, igr)] / d;
                } else {
                    m[(3, ir, igr)] = 1.0;
                    m[(2, ir, igr)] = 1.0;
                    m[(1, ir, igr)] = 1.0;
                }
                for k in 1..=3 {
                    self.xcnew[(k, ir, igr)] = self.xcmom[(k, ir, igr)];
                }
            }
        }
    }

    fn fitz(&mut self, elow: f64, ehigh: f64) {
        self.e1 = 0.5 * elow;
        self.e2 = 0.9 * elow;
        self.e3 = 1.5 * ehigh;
        for ir in 2..=5 {
            let mut a2 = 0.0;
            let mut a3 = 0.0;
            let mut b23 = 0.0;
            for igr in 1..=self.ngr {
                let ave = self.eav[igr];
                if ave < self.e1 {
                    continue;
                }
                if ave > self.e2 {
                    break;
                }
                a2 += ave * (1.0 - self.xcmom[(2, ir, igr)]);
                a3 += ave * (1.0 - self.xcmom[(3, ir, igr)]);
                b23 += 1.0;
            }
            if b23 <= 0.0 {
                self.ae2[ir] = 0.0;
                self.ae3[ir] = 0.0;
            } else {
                self.ae2[ir] = a2 / b23;
                self.ae3[ir] = a3 / b23;
            }
            for igr in 1..=self.ngrp2 {
                let ave = self.eav[igr];
                if ave < self.e1 || ave > self.e3 {
                    continue;
                }
                let mut deurr = (ehigh - ave) / (ehigh - elow);
                if deurr < 0.0 {
                    deurr = 0.0;
                }
                if deurr > 1.0 {
                    deurr = 1.0;
                }
                self.xcnew[(1, ir, igr)] = 1.0;
                self.xcnew[(2, ir, igr)] = 1.0 - deurr * self.ae2[ir] / ave;
                self.xcnew[(3, ir, igr)] = 1.0 - deurr * self.ae3[ir] / ave;
            }
        }
    }

    fn plotit(&mut self) {
        let reacts = ["        ", "Total   ", "Elastic ", "Capture ", "Fission "];
        let mut name = *b"ZA000000.PLOT.CUR       ";
        zaname(self.iza, &mut name[..]);
        let path = String::from_utf8_lossy(&name).trim_end().to_string();
        let u = self.iplot;
        self.io.u.open(u, &path);
        let za = String::from_utf8_lossy(&self.zabcd).into_owned();
        let blank = format!("{}(BLANK LINE)", " ".repeat(30));
        let nsect = self.nsect;
        if !(self.e1 <= 0.0 && self.e2 <= 0.0) {
            for ir in 2..=nsect {
                for m in 1..=3 {
                    let t = format!("{za}{} {}", ffmt::i(m as i32, 2), reacts[ir - 1]);
                    self.io.u.write(u, &t);
                    for igr in 1..=self.ngr {
                        let ave = self.eav[igr];
                        if ave < self.e1 {
                            continue;
                        }
                        if ave > self.e2 {
                            break;
                        }
                        let s = format!("{}{}", dp(ave, 11, 4), dp(self.xcmom[(m, ir, igr)], 11, 4));
                        self.io.u.write(u, &s);
                    }
                    self.io.u.write(u, &blank);
                    self.io.u.write(u, &t);
                    for igr in 1..=self.ngr {
                        let ave = self.eav[igr];
                        if ave < self.e1 {
                            continue;
                        }
                        if ave > self.e3 {
                            break;
                        }
                        let s = format!("{}{}", dp(ave, 11, 4), dp(self.xcnew[(m, ir, igr)], 11, 4));
                        self.io.u.write(u, &s);
                    }
                    self.io.u.write(u, &blank);
                }
            }
        }
        // label 80
        for ir in 2..=nsect {
            for (k, tag) in [(1usize, " Unshielded"), (23, " Shielded")] {
                let t = format!("{za} {}{tag}", reacts[ir - 1]);
                self.io.u.write(u, &t);
                for igr in 1..=self.ngr {
                    out9g(self.egroup[igr], &mut self.fieldx[1]);
                    out9g(self.xcall[(k, ir, igr)], &mut self.fieldx[2]);
                    out9g(self.egroup[igr + 1], &mut self.fieldx[3]);
                    let f = &self.fieldx;
                    let a = L::new().b(&f[1]).b(&f[2]);
                    let b = L::new().b(&f[3]).b(&f[2]);
                    self.io.u.write(u, a.0);
                    self.io.u.write(u, b.0);
                }
                self.io.u.write(u, &blank);
            }
        }
        self.io.u.close(u);
    }
}

impl G {
    // ------------------------------------------------------------------
    // MBMAKER: 2-band parameters of the unresolved region

    fn mbmaker(&mut self) {
        let title4 = ["    ", "Totl", "Elas", "Capt", "Fiss"];
        let dxcnewok = 1.0e-01;
        let imuse = [0, 1, 23, 12];
        for lp in 1..=2 {
            let (nux1, nux2) = if lp == 2 { (self.ngrp1, self.ngrp2) } else { (self.nunr1, self.nunr2) };
            for igr in nux1..=nux2 {
                let totns = self.xcall[(1, 2, igr)];
                let sigt1 = totns * self.xcnew[(1, 2, igr)];
                let sigt2 = totns * self.xcnew[(2, 2, igr)];
                let sigt3 = totns * self.xcnew[(3, 2, igr)];
                let dsigt12 = sigt1 - sigt2;
                let dsigt13 = sigt1 - sigt3;
                let mut dband = 0.0;
                let (wt1, wt2, bandt1, bandt2);
                let mut l20 = sigt1 <= 0.0 || dsigt12 <= 0.0;
                let mut v = (0.5, 0.5, sigt1, sigt1);
                if !l20 {
                    if !(sigt2 <= 0.999 * sigt1) {
                        let aband = 1.0 / sigt2;
                        let bb2 = dsigt12 / sigt1;
                        if bb2 <= 0.0 {
                            l20 = true;
                        } else {
                            let bband = aband * bb2.sqrt();
                            dband = 0.0;
                            v = (0.5, 0.5, 1.0 / (aband + bband), 1.0 / (aband - bband));
                        }
                    } else {
                        let aband = dsigt12 / (2.0 * dsigt13 * sigt2);
                        let bb2 = (sigt2 * aband * (sigt1 * aband - 2.0) + 1.0) / (sigt1 * sigt2);
                        if bb2 <= 0.0 {
                            l20 = true;
                        } else {
                            let bband = bb2.sqrt();
                            dband = (1.0 - aband * sigt2) / (2.0 * sigt2 * bband);
                            v = (0.5 + dband, 0.5 - dband, 1.0 / (aband + bband), 1.0 / (aband - bband));
                        }
                    }
                }
                if l20 {
                    v = (0.5, 0.5, sigt1, sigt1);
                }
                (wt1, wt2, bandt1, bandt2) = v;
                self.wtband[(1, igr)] = wt1;
                self.wtband[(2, igr)] = wt2;
                self.xcband[(2, 1, igr)] = bandt1;
                self.xcband[(2, 2, igr)] = bandt2;
                let totnorm = if dsigt12 <= 0.0 {
                    0.0
                } else {
                    let btry = dband * dsigt12;
                    let ctry = (0.25 - dband * dband) * sigt1 * dsigt12;
                    let root = (btry * btry + ctry).sqrt();
                    let dtot = btry + root;
                    dtot / dsigt12
                };
                for ir in 3..=5 {
                    let parns = self.xcall[(1, ir, igr)];
                    let sigp1 = parns * self.xcnew[(1, ir, igr)];
                    let sigp2 = parns * self.xcnew[(2, ir, igr)];
                    let (bandp1, bandp2) = if sigp1 <= 0.0 {
                        (0.0, 0.0)
                    } else {
                        let cband = totnorm * (sigp1 - sigp2);
                        (sigp1 - cband / wt1, sigp1 + cband / wt2)
                    };
                    self.xcband[(ir, 1, igr)] = bandp1;
                    self.xcband[(ir, 2, igr)] = bandp2;
                }
            }
        }
        let mut bottom = [0.0f64; 26];
        let mut top = [0.0f64; 26];
        let mut sigma0 = [0.0f64; 26];
        for lp in 1..=2 {
            let (nux1, nux2) = if lp == 2 { (self.ngrp1, self.ngrp2) } else { (self.nunr1, self.nunr2) };
            for igr in nux1..=nux2 {
                let (w1, w2) = (self.wtband[(1, igr)], self.wtband[(2, igr)]);
                let (t1, t2) = (self.xcband[(2, 1, igr)], self.xcband[(2, 2, igr)]);
                let avtotg = w1 * t1 + w2 * t2;
                bottom[1] = 1.0;
                for is in 2..=23 {
                    sigma0[is] = avtotg * self.sigmab[is];
                    bottom[is] = w1 / (t1 + sigma0[is]) + w2 / (t2 + sigma0[is]);
                }
                bottom[24] = w1 / (t1 * t1) + w2 / (t2 * t2);
                bottom[25] = w1 / (t1 * t1 * t1) + w2 / (t2 * t2 * t2);
                for ir in 2..=5 {
                    let p1 = w1 * self.xcband[(ir, 1, igr)];
                    let p2 = w2 * self.xcband[(ir, 2, igr)];
                    top[1] = p1 + p2;
                    for is in 2..=23 {
                        top[is] = p1 / (t1 + sigma0[is]) + p2 / (t2 + sigma0[is]);
                    }
                    top[24] = p1 / (t1 * t1) + p2 / (t2 * t2);
                    top[25] = p1 / (t1 * t1 * t1) + p2 / (t2 * t2 * t2);
                    for is in 1..=25 {
                        self.xcall[(is, ir, igr)] = top[is] / bottom[is];
                    }
                }
            }
        }
        let mut imdiff = 0;
        for igr in self.nunr1..=self.nunr2 {
            for ir in 2..=5 {
                let xcnoshield = self.xcall[(1, ir, igr)];
                if !(xcnoshield > 0.0) {
                    continue;
                }
                for m in 1..=3 {
                    let im = imuse[m];
                    let xcbarns = xcnoshield * self.xcnew[(m, ir, igr)];
                    let x = self.xcall[(im, ir, igr)];
                    let dxcnew = 100.0 * (x - xcbarns) / x;
                    if dxcnew.abs() > dxcnewok {
                        if imdiff <= 0 {
                            imdiff = 1;
                            let s = format!(
                                "{d}\n Failed Moments Conservation Test by More than{} %\n Group React Mom#  New         Old         Difference %\n{d}",
                                ffmt::f(dxcnewok, 12, 4),
                                d = dash()
                            );
                            self.lst(&s);
                        }
                        let s = format!(
                            "{} {}{}{}{}{} %",
                            ffmt::i(igr as i32, 6),
                            title4[ir - 1],
                            ffmt::i(m as i32, 6),
                            dp(x, 12, 4),
                            dp(xcbarns, 12, 4),
                            ffmt::f(dxcnew, 12, 4)
                        );
                        self.lst(&s);
                    }
                }
            }
        }
        if imdiff > 0 {
            self.lst(dash());
        }
    }

    // ------------------------------------------------------------------
    // XCLST, TOP1: the self-shielded listing ZAzzzaaa.SHIELD.LST

    fn xclst(&mut self) {
        let itsig = [0, 1, 4, 6, 8, 10, 12, 14, 16, 18, 20, 23, 24];
        let mut name = *b"ZA000000.SHIELD.LST     ";
        zaname(self.iza, &mut name[..]);
        let path = String::from_utf8_lossy(&name).trim_end().to_string();
        let u = self.list1;
        self.io.u.open(u, &path);
        self.top1();
        let mut xcfis = [0.0f64; 12];
        for igr in 1..=self.ngr {
            self.igr = igr;
            out9g(self.egroup[igr], &mut self.fieldx[1]);
            for ksect in 2..=6 {
                out9g(self.xcall[(1, ksect, igr)], &mut self.fieldx[3]);
                if self.xcall[(1, ksect, igr)] <= 0.0 {
                    continue;
                }
                for l in 1..=11 {
                    let lout = itsig[l + 1];
                    xcfis[l] = self.xcall[(lout, ksect, igr)] / self.xcall[(1, ksect, igr)];
                }
                if ksect == 2 {
                    for kkk in 1..=11 {
                        if xcfis[kkk] > 1.000001 {
                            let mut s = String::new();
                            for lll in 1..=11 {
                                if lll > 1 {
                                    s.push('\n');
                                }
                                s += &format!("{}{}", ffmt::i(lll, 8), ffmt::f(xcfis[lll as usize], 20, 12));
                            }
                            self.both(&s);
                            let mut s = String::new();
                            for lll in 1..=25 {
                                if lll > 1 {
                                    s.push('\n');
                                }
                                s += &format!("{}{}", ffmt::i(lll, 8), ffmt::f(self.xcfi[(lll as usize, 2)], 20, 12));
                            }
                            self.both(&s);
                        }
                    }
                }
                let r = self.react3[ksect];
                let mut l = if ksect == 2 {
                    L::new().s(&ffmt::i(igr as i32, 5)).b(&self.fieldx[1]).s(" ").b(&r[..4]).b(&r[4..5])
                } else {
                    L::new().s(&" ".repeat(17)).b(&r[..4]).b(&r[4..5])
                };
                l = l.b(&self.fieldx[3]);
                for v in &xcfis[1..=11] {
                    l = l.s(&ffmt::f(*v, 8, 5));
                }
                self.io.u.write(u, l.0);
            }
        }
        self.igr = self.ngr + 1;
        out9g(self.egroup[self.ngrp1], &mut self.fieldx[1]);
        if !(self.list1 <= 0 || self.ngr <= 1) {
            let l = L::new().s(&ffmt::i(self.ngrp1 as i32, 5)).b(&self.fieldx[1]);
            self.io.u.write(u, l.0);
        }
        self.io.u.close(u);
    }

    fn top1(&mut self) {
        if self.list1 <= 0 {
            return;
        }
        if self.ops[1] == 2 {
            self.sighl1[1] = *b"R.I.    ";
            self.sighl2[1] = *b"R.I.    ";
        }
        let u = self.list1;
        let sig: Vec<u8> = if self.mysigma0 != 0 { self.sighl2[1..=12].concat() } else { self.sighl1[1..=12].concat() };
        let th2 = self.tmphol[2];
        let th3 = self.tmphol[3];
        let unsh = if self.mysigma0 != 0 {
            if self.ops[1] == 1 && self.ngr > 1 {
                "  Unshielded (Sigma-0 = the barns Values ListedBelow)"
            } else if self.ngr <= 1 && self.ops[1] == 1 {
                "  Unshielded (Sigma-0 = the barns Values ListedBelow)"
            } else {
                "  Unshielded (Sigma-0 = the barns Values Listed Below)"
            }
        } else {
            "  Unshielded (Sigma-0 = the Unshielded Total Cross Section in Each Group times Below Multipliers)"
        };
        if self.ngr <= 1 {
            out9g(self.tmpk, &mut self.fieldx[1]);
            out9g(self.egroup[1], &mut self.fieldx[2]);
            out9g(self.egroup[2], &mut self.fieldx[3]);
            if !(self.ops[1] == 1 || self.ops[1] == 2) {
                return;
            }
            let title =
                if self.ops[1] == 1 { " Self-Shielded Cross Sections" } else { " Self-Shielded Resonance Integrals" };
            let tf = if self.mysigma0 == 0 && self.ops[1] == 1 { 1 } else { 4 };
            let l = L::new()
                .s(title)
                .s("\n ")
                .b(&self.fieldx[tf])
                .s(" ")
                .b(&th2)
                .b(&th3[..2])
                .s("\n ")
                .b(&self.fieldx[2])
                .s(" to")
                .b(&self.fieldx[3])
                .s(" eV\n\n")
                .s(&" ".repeat(21))
                .s(unsh)
                .s("\n Material   MAT React  ")
                .b(&sig);
            self.io.u.write(u, l.0);
            return;
        }
        out9g(self.tmpk, &mut self.fieldx[4]);
        if !(self.ops[1] == 1 || self.ops[1] == 2) {
            return;
        }
        let (gap1, title, gap2) = if self.ops[1] == 1 {
            (12, " Self-Shielded Cross Sections", 28)
        } else {
            (9, " Self-Shielded Resonance Integrals", 26)
        };
        let l = L::new()
            .s(" MAT")
            .s(&ffmt::i(self.matnow, 5))
            .s(" ")
            .b(&self.zabcd)
            .s(&" ".repeat(gap1))
            .b(&self.fieldx[4])
            .s(" ")
            .b(&th2)
            .b(&th3[..2])
            .s(title)
            .s(&" ".repeat(gap2))
            .b(&self.zabcd)
            .s("\n\n")
            .s(&" ".repeat(21))
            .s(unsh)
            .s("\n  No.   Group-eV React   ")
            .b(&sig);
        self.io.u.write(u, l.0);
    }

    // ------------------------------------------------------------------
    // TAB1: the unshielded averages as an ENDF TAB1 (histogram or lin-lin)

    fn tab1(&mut self, igrlow: usize) {
        let mut ii = 0usize;
        self.io.minus3 = 0;
        self.io.implus = 0;
        let ld = self.io.ld;
        if self.mylawo <= 1 {
            let n2out = self.ngr - igrlow + 2;
            self.io.cardo(ld.c1, ld.c2, ld.l1, ld.l2, 1, n2out as i32);
            self.io.terpo(&[n2out as i32], &[1], 1);
            for ilow in igrlow..=self.ngr {
                ii += 1;
                self.xgo[ii] = self.egroup[ilow];
                self.ygo[ii] = self.avn[ilow];
                if ii >= MAXOUT {
                    self.io.pointo9(&self.xgo[1..], &self.ygo[1..], ii);
                    ii = 0;
                }
            }
            ii += 1;
            self.xgo[ii] = self.egroup[self.ngrp1];
            self.ygo[ii] = 0.0;
            self.io.pointo9(&self.xgo[1..], &self.ygo[1..], ii);
            return;
        }
        let mut n2out = 2 * (self.ngr - igrlow + 1);
        if !(igrlow <= 1 || self.avn[igrlow] <= 0.0) {
            self.xgo[1] = self.egroup[igrlow];
            self.ygo[1] = 0.0;
            n2out += 1;
            ii = 1;
        }
        self.io.cardo(ld.c1, ld.c2, ld.l1, ld.l2, 1, n2out as i32);
        self.io.terpo(&[n2out as i32], &[2], 1);
        for ilow in igrlow..=self.ngr {
            ii += 1;
            self.xgo[ii] = self.egroup[ilow];
            self.ygo[ii] = self.avn[ilow];
            if ii >= MAXOUT {
                self.io.pointo9(&self.xgo[1..], &self.ygo[1..], ii);
                ii = 0;
            }
            ii += 1;
            self.xgo[ii] = self.egroup[ilow + 1];
            self.ygo[ii] = self.avn[ilow];
            if ii >= MAXOUT {
                self.io.pointo9(&self.xgo[1..], &self.ygo[1..], ii);
                ii = 0;
            }
        }
        if ii > 0 {
            self.io.pointo9(&self.xgo[1..], &self.ygo[1..], ii);
        }
    }

    // ------------------------------------------------------------------
    // LISTAV, TOP3: the unshielded listing ZAzzzaaa.UNSHIELD.LST

    fn listav(&mut self, igrlow: usize) {
        let u = self.list4;
        if self.iza != self.lv_lastza {
            if self.lv_lastza > 0 {
                self.io.u.close(u);
            }
            self.lv_lastza = self.iza;
            self.lv_ipass = 0;
            let mut name = *b"ZA000000.UNSHIELD.LST   ";
            zaname(self.iza, &mut name[..]);
            let path = String::from_utf8_lossy(&name).trim_end().to_string();
            self.io.u.open(u, &path);
        }
        if self.lv_ipass <= 0 {
            self.lv_ipass = 1;
            self.top3();
        }
        let ngrp1 = self.ngrp1;
        let mth = self.io.h.mt;
        if ngrp1 <= 2 {
            if self.avn[1] <= 0.0 {
                return;
            }
            let mut avuse = self.avn[1];
            if self.ops[5] == 2 {
                avuse = crate::fmath::log(self.egroup[2] / self.egroup[1]) * avuse;
            }
            out9g(avuse, &mut self.lv_field2[1]);
            let l = if self.matnow != self.lv_lstmat {
                L::new().s(" ").b(&self.zabcd).s(&ffmt::i(self.matnow, 5)).s(&ffmt::i(mth, 4)).b(&self.lv_field2[1])
            } else {
                L::new().s(&" ".repeat(16)).s(&ffmt::i(mth, 4)).b(&self.lv_field2[1])
            };
            self.io.u.write(u, l.0);
            self.lv_lstmat = self.io.h.mat;
            return;
        }
        let lgr = (ngrp1 - igrlow) + 1;
        let lcol = (lgr + 3) / 4;
        let lcolm1 = lcol - 1;
        let lpage = 4 * lcol;
        let mut key = [0usize; 5];
        let mut i1 = igrlow;
        while i1 <= ngrp1 {
            self.top3();
            let i2 = (i1 + lcolm1).min(ngrp1);
            for i3 in i1..=i2 {
                key[1] = i3;
                out9g(self.egroup[i3], &mut self.lv_field1[1]);
                if i3 < ngrp1 {
                    let mut avuse = self.avn[i3];
                    if self.ops[5] == 2 {
                        avuse = crate::fmath::log(self.egroup[i3 + 1] / self.egroup[i3]) * avuse;
                    }
                    out9g(avuse, &mut self.lv_field2[1]);
                }
                let mut kk = i3;
                let mut k = 5;
                for kx in 2..=4 {
                    kk += lcol;
                    if kk > ngrp1 {
                        k = kx;
                        break;
                    }
                    key[kx] = kk;
                    out9g(self.egroup[kk], &mut self.lv_field1[kx]);
                    if kk >= ngrp1 {
                        continue;
                    }
                    let mut avuse = self.avn[kk];
                    if self.ops[5] == 2 {
                        avuse = crate::fmath::log(self.egroup[i3 + 1] / self.egroup[i3]) * avuse;
                    }
                    out9g(avuse, &mut self.lv_field2[kx]);
                }
                k -= 1;
                let mut l = L::new();
                if key[k] < ngrp1 {
                    for c in 1..=k {
                        let w = if c == 1 { 6 } else { 7 };
                        l = l.s(&ffmt::i(key[c] as i32, w)).b(&self.lv_field1[c]).b(&self.lv_field2[c]);
                    }
                } else if k > 1 {
                    for c in 1..k {
                        let w = if c == 1 { 6 } else { 7 };
                        l = l.s(&ffmt::i(key[c] as i32, w)).b(&self.lv_field1[c]).b(&self.lv_field2[c]);
                    }
                    l = l.s(&ffmt::i(key[k] as i32, 7)).b(&self.lv_field1[k]);
                } else {
                    l = l.s(&ffmt::i(ngrp1 as i32, 6)).b(&self.lv_field1[1]);
                }
                self.io.u.write(u, l.0);
            }
            self.io.u.write(u, " ");
            i1 += lpage;
        }
    }

    fn top3(&mut self) {
        if self.t3_lastza != self.iza {
            self.t3_lastza = self.iza;
            self.t3_ipass = 0;
        }
        if self.list4 <= 0 {
            return;
        }
        let u = self.list4;
        let th2 = self.tmphol[2];
        let th3 = self.tmphol[3];
        let mut f1 = [[b' '; 11]; 3];
        if self.t3_ipass <= 0 {
            self.t3_ipass = 1;
            if self.ngr > 1 {
                return;
            }
            out9g(self.tmpk, &mut f1[0]);
            out9g(self.egroup[1], &mut f1[1]);
            out9g(self.egroup[2], &mut f1[2]);
            let (t, h) = match self.ops[5] {
                1 => (" Unshielded Cross Sections", "   Material  MAT  MT Average"),
                2 => (" Unshielded ResonAnce Integrals", "   Material  MAT  MT R.I."),
                _ => return,
            };
            let l = L::new()
                .s(t)
                .s("\n ")
                .b(&f1[0])
                .s(" ")
                .b(&th2)
                .b(&th3[..2])
                .s("\n ")
                .b(&f1[1])
                .s(" to")
                .b(&f1[2])
                .s(" eV\n\n")
                .s(h)
                .s("\n");
            self.io.u.write(u, l.0);
            return;
        }
        if self.ngr <= 1 {
            return;
        }
        out9g(self.tmpk, &mut f1[0]);
        let (gap1, t, gap2, col) = match self.ops[5] {
            1 => (24, " Unshielded Cross Sections", 26, "  No.  Group-eV   Average"),
            2 => (22, " Unshielded Resonance Integrals", 23, "  No.  Group-eV   R.I.   "),
            _ => return,
        };
        let mut hdr = format!(" {col}");
        for _ in 0..3 {
            hdr += &format!("    {col}");
        }
        let l = L::new()
            .s(&" ".repeat(53))
            .s("MT=")
            .s(&ffmt::i(self.io.h.mt, 3))
            .s("\n MAT")
            .s(&ffmt::i(self.matnow, 5))
            .s(&" ".repeat(gap1))
            .b(&f1[0])
            .s(" ")
            .b(&th2)
            .b(&th3[..2])
            .s(t)
            .s(&" ".repeat(gap2))
            .b(&self.zabcd)
            .s("\n\n")
            .s(&hdr)
            .s("\n");
        self.io.u.write(u, l.0);
    }
}

impl G {
    // ------------------------------------------------------------------
    // BANDIT: 2-band parameters of group IGR

    fn bandit(&mut self) {
        let (zero, quarter, half, one, two) = (0.0f64, 0.25f64, 0.5f64, 1.0f64, 2.0f64);
        let igr = self.igr;
        let nsect = self.nsect;
        let nbuse = 2usize;
        self.nbneed = nbuse as i32;
        self.nband = nbuse as i32;
        for i in 1..=6 {
            for j in 1..=MAXBAND {
                self.xcband[(i, j, igr)] = 0.0;
            }
        }
        for k in 2..=nsect {
            self.ylowp1[k] = 0.99 * self.ylow[k];
            self.ylowp2[k] = 0.90 * self.ylow[k];
            self.ylowp3[k] = 0.50 * self.ylow[k];
            self.ylow[k] *= 0.50;
            self.yhighp1[k] = 1.01 * self.yhigh[k];
            self.yhighp2[k] = 1.10 * self.yhigh[k];
            self.yhighp3[k] = 2.00 * self.yhigh[k];
            self.yhigh[k] *= 2.00;
        }
        let sigt1 = self.xcint[(1, 2)];
        let sigt2 = self.xcint[(23, 2)];
        #[derive(PartialEq)]
        enum Go {
            L250,
            L270,
            L80,
            Fit,
        }
        let mut go = Go::Fit;
        let (mut aband, mut bband, mut dband) = (0.0, 0.0, 0.0);
        let (mut wt1, mut wt2, mut bandt1, mut bandt2) = (0.0, 0.0, 0.0, 0.0);
        let mut sigt3 = 0.0;
        let mut mylogx = 0usize;
        let mut dsigt12 = 0.0;
        if sigt1 <= zero || sigt2 >= sigt1 {
            go = Go::L250;
        } else if sigt2 > 0.999 * sigt1 {
            mylogx = 2;
            aband = one / sigt2;
            let bb2 = (sigt1 - sigt2) / sigt1;
            if bb2 <= 0.0 {
                go = Go::L250;
            } else {
                bband = bb2.sqrt() / sigt2;
                dband = zero;
                wt1 = half;
                wt2 = half;
                bandt1 = one / (aband + bband);
                bandt2 = one / (aband - bband);
            }
        } else {
            mylogx = 3;
            sigt3 = self.xcint[(12, 2)];
            aband = (sigt1 - sigt2) / (two * (sigt1 - sigt3) * sigt2);
            let bb2 = (sigt2 * aband * (sigt1 * aband - two) + one) / (sigt1 * sigt2);
            if bb2 <= 0.0 {
                go = Go::L250;
            } else {
                bband = bb2.sqrt();
                dband = (one - aband * sigt2) / (two * sigt2 * bband);
                wt1 = half + dband;
                wt2 = half - dband;
                bandt1 = one / (aband + bband);
                bandt2 = one / (aband - bband);
            }
        }
        if go == Go::Fit {
            // label 10
            let approx1 = wt1 * bandt1 + wt2 * bandt2;
            let approx2 = one / (wt1 / bandt1 + wt2 / bandt2);
            let approx3;
            if mylogx == 2 {
                sigt3 = self.xcint[(12, 2)];
                approx3 = sigt3;
            } else {
                let bb1 = bandt1 + sigt1;
                let bb2 = bandt2 + sigt1;
                approx3 = (wt1 * bandt1 / bb1 + wt2 * bandt2 / bb2) / (wt1 / bb1 + wt2 / bb2);
            }
            self.bd_err2 = (sigt1 - approx1) / sigt1;
            self.bd_err2 = (sigt2 - approx2) / sigt2;
            let err3 = (sigt3 - approx3) / sigt3;
            let (err1, err2) = (self.bd_err1, self.bd_err2);
            if err1.abs() > 1.0e-6 || err2.abs() > 1.0e-6 || err3.abs() > 1.0e-6 {
                let s = format!(
                    "{}{}{}{} moments   Method #{}\n      {}{}{} approximations\n      {}{}{} % differences",
                    ffmt::i(igr as i32, 6),
                    dp(sigt1, 12, 5),
                    dp(sigt2, 12, 5),
                    dp(sigt3, 12, 5),
                    ffmt::i(self.methodb, 1),
                    dp(approx1, 12, 5),
                    dp(approx2, 12, 5),
                    dp(approx3, 12, 5),
                    dp(100.0 * err1, 12, 5),
                    dp(100.0 * err2, 12, 5),
                    dp(100.0 * err3, 12, 5)
                );
                self.both(&s);
                self.io.enderror();
            }
            if dband.abs() > half || bband > aband {
                let s = format!(
                    " ERROR - IGR/D/A/B={}{}{}{} Method #{}",
                    ffmt::i(igr as i32, 6),
                    dp(dband, 20, 12),
                    dp(aband, 20, 12),
                    dp(bband, 20, 12),
                    ffmt::i(self.methodb, 1)
                );
                self.both(&s);
                self.io.enderror();
            }
            self.wtband[(1, igr)] = wt1;
            self.wtband[(2, igr)] = wt2;
            self.xcband[(2, 1, igr)] = bandt1;
            self.xcband[(2, 2, igr)] = bandt2;
            dsigt12 = sigt1 - sigt2;
            if dsigt12 == 0.0 {
                go = Go::L250;
            } else {
                let btry = dband * dsigt12;
                let ctry = (quarter - dband * dband) * sigt1 * dsigt12;
                let root = (btry * btry + ctry).sqrt();
                let dtot = btry + root;
                let totnorm = dtot / dsigt12;
                go = Go::L270;
                for msect in 3..=6 {
                    let sigp1 = self.xcint[(1, msect)];
                    let sigp2 = self.xcint[(23, msect)];
                    let (mut bandp1, mut bandp2);
                    if sigp1 <= zero {
                        bandp1 = sigp1;
                        bandp2 = sigp1;
                    } else {
                        let mut cband = totnorm * (sigp1 - sigp2);
                        bandp1 = sigp1 - cband / wt1;
                        bandp2 = sigp1 + cband / wt2;
                        let sixp1 = wt1 * bandp1 + wt2 * bandp2;
                        let sixp2 = (wt1 * bandp1 / bandt1 + wt2 * bandp2 / bandt2) / (wt1 / bandt1 + wt2 / bandt2);
                        self.bd_err1 = (sigp1 - sixp1).abs();
                        self.bd_err2 = (sigp2 - sixp2).abs();
                        let (err1, err2) = (self.bd_err1, self.bd_err2);
                        if sigp1.abs() != 0.0
                            && sigp2.abs() != 0.0
                            && (err1 > 1.0e-6 * sixp1.abs() || err2 > 1.0e-6 * sixp2.abs())
                        {
                            let s = format!(
                                "{}{}{}{} partials\n        {}{} approximations\n        {}{} % differences",
                                ffmt::i(igr as i32, 4),
                                ffmt::i(msect as i32, 4),
                                dp(sigp1, 12, 5),
                                dp(sigp2, 12, 5),
                                dp(sixp1, 12, 5),
                                dp(sixp2, 12, 5),
                                dp(100.0 * err1, 12, 5),
                                dp(100.0 * err2, 12, 5)
                            );
                            self.both(&s);
                        }
                        if cband >= 0.0 {
                            if cband > 0.999 * wt1 * sigp1 {
                                cband = 0.999 * wt1 * sigp1;
                                bandp1 = sigp1 - cband / wt1;
                                bandp2 = sigp1 + cband / wt2;
                            }
                        } else if cband < -0.999 * wt2 * sigp1 {
                            cband = -0.999 * wt2 * sigp1;
                            bandp1 = sigp1 - cband / wt1;
                            bandp2 = sigp1 + cband / wt2;
                        }
                        if msect != 6
                            && (bandp1 < self.ylow[msect]
                                || bandp1 > self.yhigh[msect]
                                || bandp2 < self.ylow[msect]
                                || bandp2 > self.yhigh[msect])
                        {
                            go = Go::L80;
                            break;
                        }
                    }
                    self.xcband[(msect, 1, igr)] = bandp1;
                    self.xcband[(msect, 2, igr)] = bandp2;
                }
                if go == Go::L270 {
                    self.mylog[mylogx] += 1;
                }
            }
        }
        if go == Go::L80 {
            go = Go::L270;
            let dbstart = dband;
            let mut dbstep = 1.0e-05;
            if dband > 0.0 {
                dbstep = -dbstep;
            }
            let mut done = false;
            'outer: for myloop in 1..=4 {
                let mut mychange = 0;
                for idb in -50000i32..=50000 {
                    dband = idb as f64 * dbstep;
                    let btry = dband * dsigt12;
                    let ctry = (quarter - dband * dband) * sigt1 * dsigt12;
                    let root = (btry * btry + ctry).sqrt();
                    let dtot = btry + root;
                    wt1 = half + dband;
                    wt2 = half - dband;
                    bandt1 = sigt1 - dtot / wt1;
                    bandt2 = sigt1 + dtot / wt2;
                    let mut ok = !(wt1 < zero || wt2 < zero);
                    if ok
                        && (bandt1 < self.ylow[2]
                            || bandt1 > self.yhigh[2]
                            || bandt2 < self.ylow[2]
                            || bandt2 > self.yhigh[2])
                    {
                        ok = false;
                    }
                    if ok {
                        let totnorm = dtot / dsigt12;
                        for msect in 3..=6 {
                            let sigp1 = self.xcint[(1, msect)];
                            let sigp2 = self.xcint[(23, msect)];
                            let (bandp1, bandp2);
                            if sigp1 <= zero {
                                bandp1 = sigp1;
                                bandp2 = sigp1;
                            } else {
                                let cband = totnorm * (sigp1 - sigp2);
                                bandp1 = sigp1 - cband / wt1;
                                bandp2 = sigp1 + cband / wt2;
                                if msect != 6 {
                                    let (lo, hi) = match myloop {
                                        1 => (self.ylowp1[msect], self.yhighp1[msect]),
                                        2 => (self.ylowp2[msect], self.yhighp2[msect]),
                                        3 => (self.ylowp3[msect], self.yhighp3[msect]),
                                        _ => (zero, f64::INFINITY),
                                    };
                                    let pass = if myloop == 4 {
                                        bandp1 >= zero && bandp2 >= zero
                                    } else {
                                        bandp1 >= lo && bandp1 <= hi && bandp2 >= lo && bandp2 <= hi
                                    };
                                    if !pass {
                                        ok = false;
                                        break;
                                    }
                                }
                            }
                            self.xcband[(msect, 1, igr)] = bandp1;
                            self.xcband[(msect, 2, igr)] = bandp2;
                        }
                    }
                    if ok {
                        mylogx = 3 + myloop;
                        self.mylog[mylogx] += 1;
                        if mychange != 0 {
                            self.wtband[(1, igr)] = wt1;
                            self.wtband[(2, igr)] = wt2;
                            self.xcband[(2, 1, igr)] = bandt1;
                            self.xcband[(2, 2, igr)] = bandt2;
                        }
                        done = true;
                        break 'outer;
                    }
                    mychange = 1;
                }
            }
            if !done {
                self.mylog[8] += 1;
                dband = dbstart;
                wt1 = half + dband;
                wt2 = half - dband;
                let btry = dband * dsigt12;
                let ctry = (quarter - dband * dband) * sigt1 * dsigt12;
                let root = (btry * btry + ctry).sqrt();
                let dtot = btry + root;
                bandt1 = sigt1 - dtot / wt1;
                bandt2 = sigt1 + dtot / wt2;
                self.wtband[(1, igr)] = wt1;
                self.wtband[(2, igr)] = wt2;
                self.xcband[(2, 1, igr)] = bandt1;
                self.xcband[(2, 2, igr)] = bandt2;
                let totnorm = dtot / dsigt12;
                for msect in 3..=6 {
                    let sigp1 = self.xcint[(1, msect)];
                    let sigp2 = self.xcint[(23, msect)];
                    let (mut bandp1, mut bandp2);
                    if sigp1 <= zero {
                        bandp1 = sigp1;
                        bandp2 = sigp1;
                    } else {
                        let mut cband = totnorm * (sigp1 - sigp2);
                        bandp1 = sigp1 - cband / wt1;
                        bandp2 = sigp1 + cband / wt2;
                        if bandp1 < zero {
                            cband = wt1 * sigp1;
                            bandp1 = sigp1 - cband / wt1;
                            bandp2 = sigp1 + cband / wt2;
                        }
                        if bandp2 < zero {
                            cband = -wt2 * sigp1;
                            bandp1 = sigp1 - cband / wt1;
                            bandp2 = sigp1 + cband / wt2;
                        }
                        if bandp1 < zero {
                            bandp1 = zero;
                        }
                        if bandp2 < zero {
                            bandp2 = zero;
                        }
                    }
                    self.xcband[(msect, 1, igr)] = bandp1;
                    self.xcband[(msect, 2, igr)] = bandp2;
                }
            }
        }
        if go == Go::L250 {
            self.mylog[1] += 1;
            self.wtband[(1, igr)] = 0.5;
            self.wtband[(2, igr)] = 0.5;
            for msect in 2..=6 {
                self.xcband[(msect, 1, igr)] = self.xcint[(1, msect)];
                self.xcband[(msect, 2, igr)] = self.xcint[(1, msect)];
            }
        }
        // label 270
        self.bandit_check(igr, nbuse);
    }

    /// BANDIT from label 270: band sums, errors and the error listing.
    fn bandit_check(&mut self, igr: usize, nbuse: usize) {
        let (zero, one) = (0.0f64, 1.0f64);
        self.xcband[(2, 1, igr)] = zero;
        self.xcband[(2, 2, igr)] = zero;
        for msect in 3..=6 {
            self.xcband[(2, 1, igr)] += self.xcband[(msect, 1, igr)];
            self.xcband[(2, 2, igr)] += self.xcband[(msect, 2, igr)];
        }
        let mut errmax = zero;
        let xcb = [0.0, self.xcband[(2, 1, igr)] / self.xcint[(1, 2)], self.xcband[(2, 2, igr)] / self.xcint[(1, 2)]];
        let wtb = [0.0, self.wtband[(1, igr)], self.wtband[(2, igr)]];
        for i in 2..=23 {
            let mut xctop = 0.0;
            self.avnorm[i] = zero;
            for nb in 1..=nbuse {
                let factor = wtb[nb] / (xcb[nb] + self.sigmab[i]);
                xctop += factor * xcb[nb];
                self.avnorm[i] += factor;
            }
            if self.avnorm[i] > 0.0 && self.xcfi[(i, 2)] > 0.0 {
                let xcav = xctop / self.avnorm[i];
                self.ernow[(i, nbuse)] = (one - xcav / self.xcfi[(i, 2)]).abs();
                if self.ernow[(i, nbuse)] > errmax {
                    errmax = self.ernow[(i, nbuse)];
                }
            } else {
                self.ernow[(i, nbuse)] = 0.0;
            }
        }
        self.avnorm[24] = wtb[1] / (xcb[1] * xcb[1]);
        self.avnorm[25] = self.avnorm[24] / xcb[1];
        for nb in 2..=nbuse {
            let factor = wtb[nb] / (xcb[nb] * xcb[nb]);
            self.avnorm[24] += factor;
            self.avnorm[25] += factor / xcb[nb];
        }
        let nband = self.nband as usize;
        let nbmax = self.nbmax as usize;
        for i in 2..=23 {
            if self.ernow[(i, nband)] > self.ermat[(i, nband)] {
                self.ermat[(i, nband)] = self.ernow[(i, nband)];
            }
        }
        if nband < nbmax {
            for nb in nband + 1..=nbmax {
                self.wtband[(nb, igr)] = zero;
                for msect in 2..=6 {
                    self.xcband[(msect, nb, igr)] = self.xcint[(1, msect)];
                }
            }
        }
        if self.xcint[(1, 2)] <= zero {
            return;
        }
        for nb in 1..=nband {
            let (summer, diff);
            if self.xcband[(2, nb, igr)] > zero {
                let mut s = 0.0;
                for ksect in 3..=6 {
                    s += self.xcband[(ksect, nb, igr)];
                }
                summer = s;
                diff = (self.xcband[(2, nb, igr)] - summer) / self.xcband[(2, nb, igr)];
                if diff.abs() <= 1.0e-03 {
                    continue;
                }
            } else {
                diff = zero;
                summer = zero;
            }
            let mut s = format!(
                " Band Sum ERROR{}{}{}{} %{}",
                ffmt::i(igr as i32, 6),
                ffmt::i(nb as i32, 2),
                ep1(self.wtband[(nb, igr)], 11, 4),
                ffmt::f(100.0 * diff, 10, 2),
                ep1(summer, 11, 4)
            );
            for k in 2..=6 {
                s += &ep1(self.xcband[(k, nb, igr)], 11, 4);
            }
            self.both(&s);
        }
        for i in 2..=25 {
            self.avnorm[i] = zero;
        }
        for nb in 1..=nband {
            for i in 2..=23 {
                self.avnorm[i] += self.wtband[(nb, igr)] / (self.xcband[(2, nb, igr)] + self.shield[i]);
            }
            let t = self.xcband[(2, nb, igr)];
            let sa2 = t * t;
            let sa3 = sa2 * t;
            self.avnorm[24] += self.wtband[(nb, igr)] / sa2;
            self.avnorm[25] += self.wtband[(nb, igr)] / sa3;
        }
        for isect in 2..=6 {
            // ISECT is in /FILLER/
            self.isect = isect;
            if self.xcint[(1, isect)] <= zero {
                continue;
            }
            for i in 1..=25 {
                self.avexp[i] = 0.0;
            }
            for nb in 1..=nband {
                let addnb = self.wtband[(nb, igr)] * self.xcband[(isect, nb, igr)];
                self.avexp[1] += addnb;
                for i in 2..=23 {
                    self.avexp[i] += addnb / (self.xcband[(2, nb, igr)] + self.shield[i]);
                }
                let t = self.xcband[(2, nb, igr)];
                let sa2 = t * t;
                let sa3 = sa2 * t;
                self.avexp[24] += addnb / sa2;
                self.avexp[25] += addnb / sa3;
            }
            for i in 2..=25 {
                self.avexp[i] /= self.avnorm[i];
            }
            for i in 1..=25 {
                self.ernow[(i, nband)] = if self.xcint[(i, isect)] > 0.0 {
                    (one - self.avexp[i] / self.xcint[(i, isect)]).abs()
                } else {
                    zero
                };
            }
            if isect == 2 {
                if self.ernow[(24, nband)] > self.ermat[(24, nband)] {
                    self.ermat[(24, nband)] = self.ernow[(24, nband)];
                }
                if self.ernow[(25, nband)] > self.ermat[(25, nband)] {
                    self.ermat[(25, nband)] = self.ernow[(25, nband)];
                }
                for i in 1..=25 {
                    if self.xcfi[(i, 2)] > zero {
                        self.ernow[(i, 1)] = (one - one / self.xcfi[(i, 2)]).abs();
                        if self.ernow[(i, 1)] > self.ermat[(i, 1)] {
                            self.ermat[(i, 1)] = self.ernow[(i, 1)];
                        }
                    } else {
                        self.ernow[(i, 1)] = 0.0;
                    }
                }
            }
            // label 500
            let mut bad = false;
            for nb in 1..=nbmax {
                let w = self.wtband[(nb, igr)];
                if w < zero || w > one {
                    bad = true;
                    break;
                }
                if isect >= 5 {
                    continue;
                }
                if self.xcint[(1, isect)] <= 0.005 * self.xcint[(1, 2)] {
                    continue;
                }
                let x = self.xcband[(isect, nb, igr)];
                if x < self.ylow[isect] || x > self.yhigh[isect] {
                    bad = true;
                    break;
                }
            }
            if !bad && self.ernow[(1, nband)] <= self.er10pc && self.ernow[(23, nband)] <= self.errok {
                continue;
            }
            // label 520
            let xes = self.xe;
            if isect > 5 {
                continue;
            }
            let s = L::new()
                .s(&dash())
                .s("\n ERROR in Group")
                .s(&ffmt::i(igr as i32, 5))
                .s(" ")
                .b(&self.zabcd)
                .b(&self.react2[isect])
                .s(&format!(
                    "\n Energy Range    {}{} eV\n Total Limits    {}{}\n Partial Limits  {}{}\n Total Averages  {}{}\n Partial Averages{}{}\n Approximation   {}{}\n Error           {}{} %",
                    ep1(self.egb, 11, 4),
                    ep1(xes, 11, 4),
                    ep1(self.ylow[2], 11, 4),
                    ep1(self.yhigh[2], 11, 4),
                    ep1(self.ylow[isect], 11, 4),
                    ep1(self.yhigh[isect], 11, 4),
                    ep1(self.xcint[(1, 2)], 11, 4),
                    ep1(self.xcint[(23, 2)], 11, 4),
                    ep1(self.xcint[(1, isect)], 11, 4),
                    ep1(self.xcint[(23, isect)], 11, 4),
                    ep1(self.avexp[1], 11, 4),
                    ep1(self.avexp[23], 11, 4),
                    ffmt::f(100.0 * self.ernow[(1, nband)], 11, 2),
                    ffmt::f(100.0 * self.ernow[(23, nband)], 11, 2)
                ));
            self.lst(&s);
            self.bd_ierr = 0;
            for i in 1..=3 {
                self.point[i] = *b"    ";
            }
            if self.ernow[(1, nband)] > self.er10pc {
                self.bd_ierr = 1;
                self.point[1] = *b"ERR ";
            }
            if self.ernow[(23, nband)] > self.errok {
                self.bd_ierr = 1;
                self.point[2] = *b"ERR ";
            }
            if self.bd_ierr > 0 {
                let s = self.point_line(2);
                self.lst(&s);
            }
            let mut s = String::from(" Weights         ");
            for nb in 1..=nbmax {
                s += &ep1(self.wtband[(nb, igr)], 11, 4);
            }
            self.lst(&s);
            if isect <= 2 {
                self.bd_ierr = 0;
                for nb in 1..=nbmax {
                    let w = self.wtband[(nb, igr)];
                    if w < zero || w > one {
                        self.bd_ierr = 1;
                        self.point[nb] = *b"ERR ";
                        if self.izabad <= 0 {
                            let s = format!(
                                " ERROR - Bad Weights in{} Group{}",
                                ffmt::i(self.iza, 6),
                                ffmt::i(igr as i32, 6)
                            );
                            self.lst(&s);
                        }
                        self.izabad = 1;
                    } else {
                        self.point[nb] = *b"    ";
                    }
                }
                if self.bd_ierr > 0 {
                    let s = self.point_line(nbmax);
                    self.lst(&s);
                }
            }
            let mut s = String::from(" Total Bands     ");
            for nb in 1..=nbmax {
                s += &ep1(self.xcband[(2, nb, igr)], 11, 4);
            }
            self.lst(&s);
            let mut s = String::from(" Partial Bands   ");
            for nb in 1..=nbmax {
                s += &ep1(self.xcband[(isect, nb, igr)], 11, 4);
            }
            self.lst(&s);
            self.bd_ierr = 0;
            for nb in 1..=nbmax {
                let x = self.xcband[(isect, nb, igr)];
                if x < self.ylow[isect] || x > self.yhigh[isect] {
                    self.bd_ierr = 1;
                    self.point[nb] = *b"ERR ";
                } else {
                    self.point[nb] = *b"    ";
                }
            }
            if self.bd_ierr > 0 {
                let s = self.point_line(nbmax);
                self.lst(&s);
            }
            self.lst(dash());
            if self.xcband[(isect, 1, igr)] < 0.0 || self.xcband[(isect, 2, igr)] < 0.0 {
                let s = format!(
                    " ERROR - Negative Partials..ISECT/IGR={}{}\n         Partialls={}{}",
                    ffmt::i(isect as i32, 5),
                    ffmt::i(igr as i32, 5),
                    dp(self.xcband[(isect, 1, igr)], 12, 5),
                    dp(self.xcband[(isect, 2, igr)], 12, 5)
                );
                self.both(&s);
                self.io.enderror();
            }
        }
        self.isect = 7;
    }

    /// FORMAT(17X,5(6X,A4)) of POINT(1..n).
    fn point_line(&self, n: usize) -> String {
        let mut s = " ".repeat(17);
        for k in 1..=n {
            s += "      ";
            s += &String::from_utf8_lossy(&self.point[k]);
        }
        s
    }
}

impl G {
    // ------------------------------------------------------------------
    // GROPE: built-in group structures; returns NGROUP

    fn grope(&mut self, iwant: i32) -> usize {
        grope(&mut self.egroup, iwant)
    }
}

/// `GROPE`: one of the built-in group structures into E(1...); returns
/// NGROUP (0 if IWANT is not 0 to 19). VIRGIN uses it too.
pub(crate) fn grope(e: &mut [f64], iwant: i32) -> usize {
    if !(0..=19).contains(&iwant) {
        return 0;
    }
    let copy = |e: &mut [f64], t: &[f64]| {
        e[1..=t.len()].copy_from_slice(t);
        t.len() - 1
    };
    match iwant + 1 {
        1 => copy(e, &TART),
        2 => copy(e, &ORNLA),
        3 => copy(e, &ORNLB),
        4 => copy(e, &ORNLC),
        5 => sand2gen(e, 1.0e-4, 1.8e+7),
        6 => sand2gen(e, 1.0e-4, 2.0e+7),
        7 => copy(e, &WIMS),
        8 => copy(e, &GAMI),
        9 => copy(e, &GAMII),
        10 => copy(e, &XMUFT),
        11 => copy(e, &ABBN),
        12 => tartgen(e, 2.0e+7),
        13 => tartgen(e, 1.0e+9),
        14 => sand2gen(e, 1.0e-5, 1.8e+7),
        15 => sand2gen(e, 1.0e-5, 2.0e+7),
        16 => tartgen(e, 2.0e+8),
        17 => sand2gen(e, 1.0e-5, 6.0e+7),
        18 => sand2gen(e, 1.0e-5, 1.5e+8),
        19 => sand2gen(e, 1.0e-5, 2.0e+8),
        _ => ukaeagen(e, 1.0e+9),
    }
}

fn tartgen(egroup: &mut [f64], egrpmax: f64) -> usize {
    let egrpmin = 1.0e-05;
    let ngroup = 700;
    let de = crate::fmath::exp(crate::fmath::log(10.0f64) / 50.0);
    let mut enow = egrpmin;
    for i in 1..=ngroup + 1 {
        egroup[i] = enow;
        if egroup[i] == egrpmax {
            return i - 1;
        }
        if egroup[i] > egrpmax {
            egroup[i] = egrpmax;
            return i - 1;
        }
        enow *= de;
    }
    ngroup
}

fn sand2gen(egroup: &mut [f64], egrpmin: f64, egrpmax: f64) -> usize {
    let mut ig = 0;
    for &s in SAND.iter() {
        if s >= egrpmin && s <= egrpmax {
            ig += 1;
            egroup[ig] = s;
        }
    }
    // NGROUP = IG - 1 (in the Fortran an INTEGER; IG is never 0 here)
    ig - 1
}

fn ukaeagen(egroup: &mut [f64], egrpmax: f64) -> usize {
    let (ngroup1, ngroup2, ngroup3, ngroup4, ngroup5) = (237, 615, 900, 1026, 1102);
    let deu = crate::fmath::exp(crate::fmath::log(10.0f64) / 50.0);
    let mut enow = 1.0e-05;
    for i in 1..=ngroup1 {
        egroup[i] = enow;
        enow *= deu;
    }
    enow = 5.5e-01;
    for i in ngroup1 + 1..=ngroup2 {
        egroup[i] = enow;
        enow += 2.5e-02;
    }
    enow = 1.0e+01;
    for i in ngroup2 + 1..=ngroup3 {
        egroup[i] = enow;
        enow *= deu;
    }
    enow = 5.0e+06;
    for i in ngroup3 + 1..=ngroup4 {
        egroup[i] = enow;
        enow += 2.0e+05;
    }
    let mut egrpmin5 = 1.0e+07;
    loop {
        egrpmin5 *= deu;
        if !(egrpmin5 <= 3.0e+07) {
            break;
        }
    }
    enow = egrpmin5;
    let mut i = ngroup4 + 1;
    while i <= ngroup5 + 1 {
        egroup[i] = enow;
        if egroup[i] > egrpmax {
            egroup[i] = egrpmax;
            return i - 1;
        }
        if egroup[i] == egrpmax {
            return i - 1;
        }
        enow *= deu;
        i += 1;
    }
    i = ngroup5 + 1;
    egroup[i] = egrpmax;
    i - 1
}

impl G {
    // ------------------------------------------------------------------
    // BANLST: ZAzzzaaa.MULTBAND.LST; BANOUT: ZAzzzaaa.MULTBAND.TAB

    fn zafile(&self, tmpl: &[u8; 24]) -> String {
        let mut name = *tmpl;
        zaname(self.iza, &mut name[..]);
        String::from_utf8_lossy(&name).trim_end().to_string()
    }

    fn fx(&self, k: usize) -> &[u8] {
        &self.fieldx[k][..]
    }

    fn banlst(&mut self) {
        let path = self.zafile(b"ZA000000.MULTBAND.LST   ");
        let u = self.list3;
        self.io.u.open(u, &path);
        out9g(self.tmpk, &mut self.fieldx[4]);
        let nsect = self.nsect;
        let th2 = self.tmphol[2];
        let th3 = self.tmphol[3];
        let mut l = L::new()
            .s(" MAT")
            .s(&ffmt::i(self.matnow, 5))
            .s(&" ".repeat(11))
            .b(self.fx(4))
            .s(" ")
            .b(&th2)
            .b(&th3[..3])
            .s(" Multi-Band Parameters")
            .s(&" ".repeat(13))
            .s("*       ")
            .s(" Unshielded Group Averages")
            .s(&" ".repeat(10))
            .b(&self.zabcd)
            .s("\n")
            .s(&" ".repeat(74))
            .s("*\n  No.   Group-eV Band  Weight");
        let (a, b): (Vec<usize>, Vec<usize>) =
            if nsect >= 5 { ((2..=5).collect(), (2..=6).collect()) } else { ((2..=4).collect(), vec![2, 3, 4, 6]) };
        for i in a {
            l = l.s("   ").b(&self.react2[i]);
        }
        l = l.s(" *");
        for i in b {
            l = l.s("   ").b(&self.react2[i]);
        }
        l = l.s("\n").s(&" ".repeat(74)).s("*");
        self.io.u.write(u, l.0);
        let zero = 0.0;
        for igr in 1..=self.ngr {
            self.igr = igr;
            out9g(self.egroup[igr], &mut self.fieldx[1]);
            let mut linout = 1;
            for nb in 2..=self.nband as usize {
                if self.wtband[(nb, igr)] > zero {
                    linout += 1;
                }
            }
            for nb in 1..=linout {
                for msect in 2..=5 {
                    if msect > nsect {
                        self.fieldx[msect] = [b' '; 11];
                    } else {
                        out9g(self.xcband[(msect, nb, igr)], &mut self.fieldx[msect]);
                    }
                }
                let w = ffmt::f(self.wtband[(nb, igr)], 8, 5);
                if nb > 1 {
                    let mut l = L::new().s(&" ".repeat(16)).s(&ffmt::i(nb as i32, 5)).s(&w);
                    let top = if nsect >= 5 { 5 } else { 4 };
                    for i in 2..=top {
                        l = l.b(self.fx(i));
                    }
                    l = l.s(" *");
                    self.io.u.write(u, l.0);
                    continue;
                }
                for msect in 2..=5 {
                    let isp4 = msect + 4;
                    if msect > nsect {
                        self.fieldx[isp4] = [b' '; 11];
                    } else {
                        out9g(self.xcall[(1, msect, igr)], &mut self.fieldx[isp4]);
                    }
                }
                let mut remain = self.xcall[(1, 2, igr)];
                for msect in 3..=nsect {
                    remain -= self.xcall[(1, msect, igr)];
                }
                if remain < 0.0005 * self.xcall[(1, 2, igr)] {
                    self.fieldx[10] = [b' '; 11];
                } else {
                    out9g(remain, &mut self.fieldx[10]);
                }
                let mut l = L::new().s(&ffmt::i(igr as i32, 5)).b(self.fx(1)).s(&ffmt::i(nb as i32, 5)).s(&w);
                let list: Vec<usize> =
                    if nsect >= 5 { vec![2, 3, 4, 5, 0, 6, 7, 8, 9, 10] } else { vec![2, 3, 4, 0, 6, 7, 8, 10] };
                for i in list {
                    if i == 0 {
                        l = l.s(" *");
                    } else {
                        l = l.b(self.fx(i));
                    }
                }
                self.io.u.write(u, l.0);
            }
        }
        self.igr = self.ngr + 1;
        out9g(self.egroup[self.ngrp1], &mut self.fieldx[1]);
        let gap = if nsect >= 5 { 58 } else { 47 };
        let l = L::new().s(&ffmt::i(self.ngrp1 as i32, 5)).b(self.fx(1)).s(&" ".repeat(gap)).s("*");
        self.io.u.write(u, l.0);
        self.io.u.close(u);
    }

    fn banout(&mut self) {
        let path = self.zafile(b"ZA000000.MULTBAND.TAB   ");
        let u = self.otape2;
        self.io.u.open(u, &path);
        let nbout = (self.nbneed as usize).max(2);
        out9g(self.temp1, &mut self.fieldx[1]);
        let l = L::new()
            .s(&ffmt::i(self.iza, 11))
            .s(&ffmt::i(self.ngr as i32, 11))
            .s(&ffmt::i(nbout as i32, 11))
            .b(self.fx(1))
            .s(" ")
            .b(&self.zabcd);
        self.io.u.write(u, l.0);
        for ig in 1..=self.ngr {
            out9g(self.egroup[ig], &mut self.fieldx[1]);
            for ib in 1..=nbout {
                out9g(self.wtband[(ib, ig)], &mut self.fieldx[2]);
                let mut iout = 2;
                for is in 2..=self.nsect {
                    iout += 1;
                    out9g(self.xcband[(is, ib, ig)], &mut self.fieldx[iout]);
                }
                let mut l = if ib == 1 { L::new().b(self.fx(1)) } else { L::new().s(&" ".repeat(11)) };
                for k in 2..=iout {
                    l = l.b(self.fx(k));
                }
                self.io.u.write(u, l.0);
            }
        }
        out9g(self.egroup[self.ngrp1], &mut self.fieldx[1]);
        let l = L::new().b(self.fx(1));
        self.io.u.write(u, l.0);
        self.io.u.close(u);
    }
}

/// `OVERE`: a 1/E spectrum of N points from ELOW to EHIGH.
fn overe(espect: &mut [f64], spect: &mut [f64], n: usize, elow: f64, ehigh: f64) {
    let fnn = (n as i32 - 1) as f64;
    let de = crate::fmath::exp(crate::fmath::log(ehigh / elow) / fnn);
    espect[0] = elow;
    spect[0] = 1.0 / elow;
    for j in 1..n {
        espect[j] = de * espect[j - 1];
        spect[j] = 1.0 / espect[j];
    }
    espect[n - 1] = ehigh;
    spect[n - 1] = 1.0 / ehigh;
}

/// `SPECTM`: Maxwellian, 1/E, fission and constant spectrum (0-based
/// slices; ETAB is 1-based). N is the number of points made.
fn spectm(e: &mut [f64], s: &mut [f64], n: &mut usize, etab: &[f64; 6], tempm: f64, wa: f64, wb: f64) {
    let erroks = 1.0e-6;
    let one = 1.0;
    let half = 0.5;
    let mut c1 = 1.0;
    let mut c2 = 1.0;
    let xn = 49.0;
    // 1-based N as in the Fortran; element N is e[N-1]
    let mut nn = 0usize;
    macro_rules! ex {
        ($k:expr) => {
            e[$k - 1]
        };
    }
    macro_rules! sp {
        ($k:expr) => {
            s[$k - 1]
        };
    }
    if etab[2] > etab[1] {
        let du = crate::fmath::log(etab[2] / etab[1]) / xn;
        let de = crate::fmath::exp(du);
        let mut enow = etab[1];
        loop {
            nn += 1;
            ex!(nn) = enow;
            sp!(nn) = enow * crate::fmath::exp(-enow / tempm) / tempm;
            if nn != 1 {
                loop {
                    let emid = half * (ex!(nn) + ex!(nn - 1));
                    let smid = emid * crate::fmath::exp(-emid / tempm) / tempm;
                    let sterp = half * (sp!(nn) + sp!(nn - 1));
                    if (sterp - smid).abs() <= erroks * smid.abs() {
                        break;
                    }
                    ex!(nn) = emid;
                    sp!(nn) = smid;
                }
            }
            if ex!(nn) >= etab[2] {
                break;
            }
            enow = ex!(nn) * de;
            if enow >= etab[2] {
                enow = etab[2];
            }
        }
        c1 = ex!(nn) * sp!(nn);
    }
    // label 50
    if etab[3] > etab[2] {
        let du = crate::fmath::log(etab[3] / etab[2]) / xn;
        let de = crate::fmath::exp(du);
        let mut enow = if nn > 0 { ex!(nn) * de } else { 0.0 };
        loop {
            nn += 1;
            ex!(nn) = enow;
            sp!(nn) = c1 / enow;
            if nn != 1 {
                loop {
                    let emid = half * (ex!(nn) + ex!(nn - 1));
                    let smid = c1 / emid;
                    let sterp = half * (sp!(nn) + sp!(nn - 1));
                    if (sterp - smid).abs() <= erroks * smid.abs() {
                        break;
                    }
                    ex!(nn) = emid;
                    sp!(nn) = smid;
                }
            }
            if ex!(nn) >= etab[3] {
                break;
            }
            enow = ex!(nn) * de;
            if enow >= etab[3] {
                enow = etab[3];
            }
        }
        let r = (ex!(nn) * wb).sqrt();
        let expr = crate::fmath::exp(r);
        c2 = sp!(nn) / (crate::fmath::exp(-ex!(nn) / wa) * (expr - one / expr));
    }
    // label 100
    if etab[4] > etab[3] {
        let du = crate::fmath::log(etab[4] / etab[3]) / xn;
        let de = crate::fmath::exp(du);
        let mut enow = if nn > 0 { ex!(nn) * de } else { 0.0 };
        loop {
            nn += 1;
            ex!(nn) = enow;
            let r = (enow * wb).sqrt();
            let expr = crate::fmath::exp(r);
            sp!(nn) = c2 * (crate::fmath::exp(-enow / wa) * (expr - one / expr));
            if nn != 1 {
                loop {
                    let emid = half * (ex!(nn) + ex!(nn - 1));
                    let r = (emid * wb).sqrt();
                    let expr = crate::fmath::exp(r);
                    let smid = c2 * (crate::fmath::exp(-emid / wa) * (expr - one / expr));
                    let sterp = half * (sp!(nn) + sp!(nn - 1));
                    if (sterp - smid).abs() <= erroks * smid.abs() {
                        break;
                    }
                    ex!(nn) = emid;
                    sp!(nn) = smid;
                }
            }
            if ex!(nn) >= etab[4] {
                break;
            }
            enow = ex!(nn) * de;
            if enow >= etab[4] {
                enow = etab[4];
            }
        }
    }
    // label 140
    nn += 1;
    ex!(nn) = etab[5];
    sp!(nn) = if nn >= 2 { sp!(nn - 1) } else { 0.0 };
    *n = nn;
}

// ----------------------------------------------------------------------
// built-in group structures (DATA of GROPE and SAND2GEN)

const TART: [f64; 176] = [
    1.3068e-03, 5.2271e-03, 2.0908e-02, 3.2669e-02, 4.7044e-02, 8.3215e-02, 1.3068e-01, 1.8817e-01, 2.5613e-01,
    3.3453e-01, 4.2339e-01, 5.1230e-01, 7.5270e-01, 1.1761e+00, 1.5106e+00, 2.0908e+00, 2.7411e+00, 3.5335e+00,
    4.7044e+00, 5.6578e+00, 6.7367e+00, 8.3215e+00, 9.6199e+00, 1.1012e+01, 1.3068e+01, 1.4683e+01, 1.5812e+01,
    1.7584e+01, 1.8817e+01, 2.0746e+01, 2.2769e+01, 2.4170e+01, 2.5613e+01, 2.7097e+01, 2.8623e+01, 2.9402e+01,
    3.0991e+01, 3.3453e+01, 3.6009e+01, 3.8659e+01, 4.0478e+01, 4.2339e+01, 4.3285e+01, 4.6186e+01, 4.7174e+01,
    4.9181e+01, 5.1230e+01, 5.3321e+01, 5.6536e+01, 5.7628e+01, 6.0968e+01, 6.3247e+01, 6.5568e+01, 6.6744e+01,
    7.0335e+01, 7.1553e+01, 7.5270e+01, 7.7800e+01, 7.9080e+01, 8.1673e+01, 8.4307e+01, 8.8337e+01, 9.1076e+01,
    9.3857e+01, 9.6680e+01, 9.8107e+01, 1.0245e+02, 1.0990e+02, 1.1761e+02, 1.2558e+02, 1.3381e+02, 1.4059e+02,
    1.5106e+02, 1.6008e+02, 1.6936e+02, 1.7890e+02, 1.8870e+02, 1.9876e+02, 2.0908e+02, 2.7411e+02, 3.2669e+02,
    3.8105e+02, 4.7044e+02, 4.9908e+02, 5.6578e+02, 6.0425e+02, 6.3666e+02, 7.1558e+02, 8.3215e+02, 9.1767e+02,
    1.0585e+03, 1.3068e+03, 1.5812e+03, 1.8817e+03, 2.2084e+03, 2.5613e+03, 2.9402e+03, 3.3453e+03, 3.7765e+03,
    4.2339e+03, 5.7628e+03, 7.5270e+03, 1.0245e+04, 1.5106e+04, 2.0908e+04, 2.6462e+04, 3.2669e+04, 3.9530e+04,
    4.7044e+04, 5.7615e+04, 7.0020e+04, 8.3215e+04, 9.8909e+04, 1.3068e+05, 1.8195e+05, 2.0746e+05, 2.4170e+05,
    2.7097e+05, 2.9402e+05, 3.3453e+05, 3.7765e+05, 4.2339e+05, 5.1230e+05, 6.3247e+05, 7.5270e+05, 8.8337e+05,
    1.0245e+06, 1.1761e+06, 1.3381e+06, 1.5106e+06, 1.6936e+06, 1.8870e+06, 2.0908e+06, 2.3051e+06, 2.5299e+06,
    2.7411e+06, 3.0108e+06, 3.2669e+06, 3.5335e+06, 3.8105e+06, 4.0688e+06, 4.3960e+06, 4.7044e+06, 4.9908e+06,
    5.3525e+06, 5.6578e+06, 6.0425e+06, 6.3666e+06, 6.7367e+06, 7.1558e+06, 7.5479e+06, 7.9096e+06, 8.3215e+06,
    8.7867e+06, 9.1767e+06, 9.6648e+06, 1.0120e+07, 1.0585e+07, 1.1012e+07, 1.1547e+07, 1.1993e+07, 1.2499e+07,
    1.3068e+07, 1.3542e+07, 1.3863e+07, 1.4134e+07, 1.4407e+07, 1.4683e+07, 1.5186e+07, 1.5754e+07, 1.6334e+07,
    1.6923e+07, 1.7523e+07, 1.8134e+07, 1.8755e+07, 2.0000e+07,
];
const ORNLA: [f64; 51] = [
    1.0000e-05, 6.8256e-01, 1.1250e+00, 1.8550e+00, 3.0590e+00, 5.0430e+00, 8.3150e+00, 1.3710e+01, 2.2600e+01,
    3.7270e+01, 6.1440e+01, 1.0130e+02, 1.6700e+02, 2.7540e+02, 3.5360e+02, 4.5400e+02, 5.8290e+02, 7.4850e+02,
    9.6110e+02, 1.2340e+03, 1.5850e+03, 2.0350e+03, 2.7470e+03, 3.3550e+03, 4.3070e+03, 5.5310e+03, 7.1020e+03,
    9.1190e+03, 1.1710e+04, 1.5030e+04, 1.9300e+04, 2.4790e+04, 3.1830e+04, 4.0870e+04, 5.2480e+04, 6.7380e+04,
    8.6520e+04, 1.1110e+05, 1.4260e+05, 1.8320e+05, 2.3520e+05, 3.0200e+05, 3.8770e+05, 4.9790e+05, 8.2080e+05,
    1.3530e+06, 2.2310e+06, 3.6790e+06, 6.0650e+06, 1.0000e+07, 1.9970e+07,
];
const ORNLB: [f64; 127] = [
    1.0000e-05, 1.0000e-01, 4.1399e-01, 1.1254e+00, 2.3724e+00, 5.0435e+00, 1.0677e+01, 2.2603e+01, 3.7267e+01,
    4.7851e+01, 6.1442e+01, 1.0130e+02, 1.6702e+02, 2.1445e+02, 2.7536e+02, 4.5400e+02, 7.4852e+02, 9.6112e+02,
    1.2341e+03, 1.5846e+03, 2.0347e+03, 2.2487e+03, 2.4852e+03, 2.6126e+03, 2.7465e+03, 3.0354e+03, 3.3546e+03,
    3.7074e+03, 4.3074e+03, 5.5308e+03, 7.1017e+03, 9.1188e+03, 1.1709e+04, 1.5034e+04, 1.9305e+04, 2.1875e+04,
    2.3579e+04, 2.4788e+04, 2.6058e+04, 2.7000e+04, 2.8500e+04, 3.1828e+04, 3.4307e+04, 4.0868e+04, 4.6309e+04,
    5.2475e+04, 5.6562e+04, 6.7379e+04, 7.2000e+04, 7.9500e+04, 8.2500e+04, 8.6517e+04, 9.8037e+04, 1.1109e+05,
    1.1679e+05, 1.2277e+05, 1.2907e+05, 1.3569e+05, 1.4264e+05, 1.4996e+05, 1.5764e+05, 1.6573e+05, 1.7422e+05,
    1.8316e+05, 1.9255e+05, 2.0242e+05, 2.1280e+05, 2.2371e+05, 2.4724e+05, 2.7324e+05, 2.8725e+05, 2.9452e+05,
    2.9720e+05, 2.9850e+05, 3.0197e+05, 3.3373e+05, 3.6883e+05, 4.0762e+05, 4.5049e+05, 4.9787e+05, 5.2340e+05,
    5.5023e+05, 5.7844e+05, 6.0810e+05, 6.3928e+05, 6.7206e+05, 7.0651e+05, 7.4274e+05, 7.8082e+05, 8.2085e+05,
    8.6294e+05, 9.0718e+05, 9.6164e+05, 1.0026e+06, 1.1080e+06, 1.1648e+06, 1.2246e+06, 1.2873e+06, 1.3534e+06,
    1.4227e+06, 1.4957e+06, 1.5724e+06, 1.6530e+06, 1.7377e+06, 1.8268e+06, 1.9205e+06, 2.0190e+06, 2.1225e+06,
    2.2313e+06, 2.3069e+06, 2.3653e+06, 2.3852e+06, 2.4660e+06, 2.5924e+06, 2.7253e+06, 2.8650e+06, 3.0119e+06,
    3.1664e+06, 3.6788e+06, 4.4933e+06, 5.4881e+06, 6.0653e+06, 6.7032e+06, 8.1873e+06, 1.0000e+07, 1.2214e+07,
    1.7333e+07,
];
const ORNLC: [f64; 172] = [
    1.0000e-05, 1.0000e-01, 4.1399e-01, 5.3158e-01, 6.8256e-01, 8.7642e-01, 1.1254e+00, 1.4450e+00, 1.8554e+00,
    2.3724e+00, 3.0590e+00, 3.9279e+00, 5.0435e+00, 6.4760e+00, 8.3153e+00, 1.0677e+01, 1.3710e+01, 1.7603e+01,
    2.2603e+01, 2.9203e+01, 3.7267e+01, 4.7851e+01, 6.1442e+01, 7.8893e+01, 1.0130e+02, 1.3007e+02, 1.6702e+02,
    2.1445e+02, 2.7536e+02, 3.5358e+02, 4.5400e+02, 5.8295e+02, 7.4852e+02, 9.6112e+02, 1.2341e+03, 1.5846e+03,
    2.0347e+03, 2.2487e+03, 2.4852e+03, 2.6126e+03, 2.7465e+03, 3.0354e+03, 3.3546e+03, 3.7074e+03, 4.3074e+03,
    5.5308e+03, 7.1017e+03, 9.1188e+03, 1.1709e+04, 1.5034e+04, 1.9305e+04, 2.1875e+04, 2.3579e+04, 2.4176e+04,
    2.4788e+04, 2.6058e+04, 2.7000e+04, 2.8500e+04, 3.1828e+04, 3.4307e+04, 4.0868e+04, 4.6309e+04, 5.2475e+04,
    5.6562e+04, 6.7379e+04, 7.2000e+04, 7.9500e+04, 8.2500e+04, 8.6517e+04, 9.8037e+04, 1.1109e+05, 1.1679e+05,
    1.2277e+05, 1.2907e+05, 1.3569e+05, 1.4264e+05, 1.4996e+05, 1.5764e+05, 1.6573e+05, 1.7422e+05, 1.8316e+05,
    1.9255e+05, 2.0242e+05, 2.1280e+05, 2.2371e+05, 2.3518e+05, 2.4724e+05, 2.7324e+05, 2.8725e+05, 2.9452e+05,
    2.9720e+05, 2.9850e+05, 3.0197e+05, 3.3373e+05, 3.6883e+05, 3.8774e+05, 4.0762e+05, 4.5049e+05, 4.9787e+05,
    5.2340e+05, 5.5023e+05, 5.7844e+05, 6.0810e+05, 6.3928e+05, 6.7206e+05, 7.0651e+05, 7.4274e+05, 7.8082e+05,
    8.2085e+05, 8.6294e+05, 9.0718e+05, 9.6164e+05, 1.0026e+06, 1.1080e+06, 1.1648e+06, 1.2246e+06, 1.2873e+06,
    1.3534e+06, 1.4227e+06, 1.4957e+06, 1.5724e+06, 1.6530e+06, 1.7377e+06, 1.8268e+06, 1.9205e+06, 2.0190e+06,
    2.1225e+06, 2.2313e+06, 2.3069e+06, 2.3457e+06, 2.3653e+06, 2.3852e+06, 2.4660e+06, 2.5924e+06, 2.7253e+06,
    2.8650e+06, 3.0119e+06, 3.1664e+06, 3.3287e+06, 3.6788e+06, 4.0657e+06, 4.4933e+06, 4.7237e+06, 4.9659e+06,
    5.2205e+06, 5.4881e+06, 5.7695e+06, 6.0653e+06, 6.3763e+06, 6.5924e+06, 6.7032e+06, 7.0469e+06, 7.4082e+06,
    7.7880e+06, 8.1873e+06, 8.6071e+06, 9.0484e+06, 9.5123e+06, 1.0000e+07, 1.0513e+07, 1.1052e+07, 1.1618e+07,
    1.2214e+07, 1.2840e+07, 1.3499e+07, 1.3840e+07, 1.4191e+07, 1.4550e+07, 1.4918e+07, 1.5683e+07, 1.6487e+07,
    1.7333e+07,
];
const WIMS: [f64; 70] = [
    0.0001e0,
    0.0050e0,
    0.0100e0,
    0.0150e0,
    0.0200e0,
    0.0250e0,
    0.0300e0,
    0.0350e0,
    0.0420e0,
    0.0500e0,
    0.0580e0,
    0.0670e0,
    0.0800e0,
    0.1000e0,
    0.1400e0,
    0.1800e0,
    0.2200e0,
    0.2500e0,
    0.2800e0,
    0.3000e0,
    0.3200e0,
    0.3500e0,
    0.4000e0,
    0.5000e0,
    0.6250e0,
    0.7800e0,
    0.8500e0,
    0.9100e0,
    0.9500e0,
    0.9720e0,
    0.9960e0,
    1.0200e0,
    1.0450e0,
    1.0710e0,
    1.0970e0,
    1.1230e0,
    1.1500e0,
    1.3000e0,
    1.5000e0,
    2.1000e0,
    2.6000e0,
    3.3000e0,
    4.0000e0,
    9.8770e0,
    15.968e0,
    27.7000e0,
    48.0520e0,
    75.5014e0,
    148.728e0,
    367.262e0,
    906.898e0,
    1425.10e0,
    2239.45e0,
    3519.10e0,
    5530.00e0,
    9118.00e0,
    15030.0e0,
    24780.0e0,
    40850.0e0,
    67340.0e0,
    111000.0e0,
    183000.0e0,
    302000.0e0,
    500000.0e0,
    821000.0e0,
    1353000.0e0,
    2231000.0e0,
    3679000.0e0,
    6065000.0e0,
    10000000.0e0,
];
const GAMI: [f64; 69] = [
    0.414e0, 0.532e0, 0.683e0, 0.876e0, 1.125e0, 1.44e0, 1.86e0, 2.38e0, 3.06e0, 3.93e0, 5.04e0, 6.48e0, 8.32e0,
    10.68e0, 13.7e0, 17.6e0, 22.6e0, 29.0e0, 37.3e0, 47.9e0, 61.4e0, 78.9e0, 101.0e0, 130.0e0, 167.0e0, 215.0e0,
    275.0e0, 354.0e0, 454.0e0, 583.0e0, 748.0e0, 961.0e0, 1230.0e0, 1590.0e0, 2040.0e0, 2610.0e0, 3360.0e0, 4310.0e0,
    5530.0e0, 7100.0e0, 9120.0e0, 11700.0e0, 15000.0e0, 19300.0e0, 24800.0e0, 31800.0e0, 40900.0e0, 52500.0e0,
    67400.0e0, 86500.0e0, 111000.0e0, 143000.0e0, 183000.0e0, 235000.0e0, 302000.0e0, 388000.0e0, 498000.0e0,
    639000.0e0, 821000.0e0, 1.0500e+06, 1.3600e+06, 1.7400e+06, 2.2300e+06, 2.8700e+06, 3.6800e+06, 4.7200e+06,
    6.0700e+06, 7.7900e+06, 1.0000e+07,
];
const GAMII: [f64; 100] = [
    0.414e0, 0.532e0, 0.683e0, 0.876e0, 1.125e0, 1.44e0, 1.86e0, 2.38e0, 3.06e0, 3.93e0, 5.04e0, 6.48e0, 8.32e0,
    10.68e0, 13.7e0, 17.6e0, 22.6e0, 29.0e0, 37.3e0, 47.9e0, 61.4e0, 78.9e0, 101.0e0, 130.0e0, 167.0e0, 215.0e0,
    275.0e0, 354.0e0, 454.0e0, 583.0e0, 748.0e0, 961.0e0, 1230.0e0, 1590.0e0, 2040.0e0, 2610.0e0, 3360.0e0, 4310.0e0,
    5530.0e0, 7100.0e0, 9120.0e0, 11700.0e0, 15000.0e0, 19300.0e0, 24800.0e0, 31800.00e0, 40900.0e0, 52500.0e0,
    67400.0e0, 86500.0e0, 111000.0e0, 128000.0e0, 136000.0e0, 150000.0e0, 166000.0e0, 183000.0e0, 202000.0e0,
    224000.0e0, 247000.0e0, 273000.0e0, 302000.0e0, 334000.0e0, 369000.0e0, 408000.0e0, 450000.0e0, 498000.0e0,
    550000.0e0, 608000.0e0, 672000.0e0, 743000.0e0, 821000.0e0, 907000.0e0, 1.0000e+06, 1.1100e+06, 1.2200e+06,
    1.3500e+06, 1.5000e+06, 1.6500e+06, 1.8300e+06, 2.0200e+06, 2.2300e+06, 2.4700e+06, 2.7300e+06, 3.0100e+06,
    3.3300e+06, 3.6800e+06, 4.0700e+06, 4.4900e+06, 4.9600e+06, 5.4900e+06, 6.0700e+06, 6.7000e+06, 7.4100e+06,
    8.1900e+06, 9.0500e+06, 1.0000e+07, 1.1100e+07, 1.2200e+07, 1.3500e+07, 1.4900e+07,
];
const XMUFT: [f64; 55] = [
    0.625e+0, 0.835e+0, 1.125e+0, 1.440e+0, 1.855e+0, 2.38e+0, 3.06e+0, 3.97e+0, 5.10e+0, 6.50e+0, 8.32e+0, 10.7e+0,
    13.7e+0, 17.6e+0, 22.6e+0, 29.0e+0, 37.2e+0, 47.8e+0, 61.3e+0, 78.7e+0, 101.0e+0, 130.0e+0, 167.0e+0, 275.0e+0,
    454.0e+0, 750.0e+0, 1230.0e+0, 2030.0e+0, 3350.0e+0, 5530.0e+0, 9120.0e+0, 15000.0e+0, 24800.0e+0, 40900.0e+0,
    67400.0e+0, 86500.0e+0, 1.11000e+5, 1.43000e+5, 1.83000e+5, 2.35000e+5, 3.02000e+5, 3.87000e+5, 4.98000e+5,
    6.39000e+5, 8.21000e+5, 1.0500e+06, 1.3500e+06, 1.7400e+06, 2.2300e+06, 2.8600e+06, 3.6800e+06, 4.7200e+06,
    6.0700e+06, 7.7900e+06, 1.0000e+07,
];
const ABBN: [f64; 29] = [
    2.500e-02, 2.560e-02, 2.150e-01, 4.650e-01, 1.000e+00, 2.150e+00, 4.650e+00, 1.000e+01, 2.150e+01, 4.650e+01,
    1.000e+02, 2.150e+02, 4.650e+02, 1.000e+03, 2.150e+03, 4.650e+03, 1.000e+04, 2.150e+04, 4.650e+04, 1.000e+05,
    2.000e+05, 4.000e+05, 8.000e+05, 1.400e+06, 2.500e+06, 4.000e+06, 6.500e+06, 1.050e+07, 1.500e+07,
];
const SAND: [f64; 766] = [
    1.0000e-05,
    1.0500e-05,
    1.1000e-05,
    1.1500e-05,
    1.2000e-05,
    1.2750e-05,
    1.3500e-05,
    1.4250e-05,
    1.5000e-05,
    1.6000e-05,
    1.7000e-05,
    1.8000e-05,
    1.9000e-05,
    2.0000e-05,
    2.1000e-05,
    2.2000e-05,
    2.3000e-05,
    2.4000e-05,
    2.5500e-05,
    2.7000e-05,
    2.8000e-05,
    3.0000e-05,
    3.2000e-05,
    3.4000e-05,
    3.6000e-05,
    3.8000e-05,
    4.0000e-05,
    4.2500e-05,
    4.5000e-05,
    4.7500e-05,
    5.0000e-05,
    5.2500e-05,
    5.5000e-05,
    5.7500e-05,
    6.0000e-05,
    6.3000e-05,
    6.6000e-05,
    6.9000e-05,
    7.2000e-05,
    7.6000e-05,
    8.0000e-05,
    8.4000e-05,
    8.8000e-05,
    9.2000e-05,
    9.6000e-05,
    1.0000e-04,
    1.0500e-04,
    1.1000e-04,
    1.1500e-04,
    1.2000e-04,
    1.2750e-04,
    1.3500e-04,
    1.4250e-04,
    1.5000e-04,
    1.6000e-04,
    1.7000e-04,
    1.8000e-04,
    1.9000e-04,
    2.0000e-04,
    2.1000e-04,
    2.2000e-04,
    2.3000e-04,
    2.4000e-04,
    2.5500e-04,
    2.7000e-04,
    2.8000e-04,
    3.0000e-04,
    3.2000e-04,
    3.4000e-04,
    3.6000e-04,
    3.8000e-04,
    4.0000e-04,
    4.2500e-04,
    4.5000e-04,
    4.7500e-04,
    5.0000e-04,
    5.2500e-04,
    5.5000e-04,
    5.7500e-04,
    6.0000e-04,
    6.3000e-04,
    6.6000e-04,
    6.9000e-04,
    7.2000e-04,
    7.6000e-04,
    8.0000e-04,
    8.4000e-04,
    8.8000e-04,
    9.2000e-04,
    9.6000e-04,
    1.0000e-03,
    1.0500e-03,
    1.1000e-03,
    1.1500e-03,
    1.2000e-03,
    1.2750e-03,
    1.3500e-03,
    1.4250e-03,
    1.5000e-03,
    1.6000e-03,
    1.7000e-03,
    1.8000e-03,
    1.9000e-03,
    2.0000e-03,
    2.1000e-03,
    2.2000e-03,
    2.3000e-03,
    2.4000e-03,
    2.5500e-03,
    2.7000e-03,
    2.8000e-03,
    3.0000e-03,
    3.2000e-03,
    3.4000e-03,
    3.6000e-03,
    3.8000e-03,
    4.0000e-03,
    4.2500e-03,
    4.5000e-03,
    4.7500e-03,
    5.0000e-03,
    5.2500e-03,
    5.5000e-03,
    5.7500e-03,
    6.0000e-03,
    6.3000e-03,
    6.6000e-03,
    6.9000e-03,
    7.2000e-03,
    7.6000e-03,
    8.0000e-03,
    8.4000e-03,
    8.8000e-03,
    9.2000e-03,
    9.6000e-03,
    1.0000e-02,
    1.0500e-02,
    1.1000e-02,
    1.1500e-02,
    1.2000e-02,
    1.2750e-02,
    1.3500e-02,
    1.4250e-02,
    1.5000e-02,
    1.6000e-02,
    1.7000e-02,
    1.8000e-02,
    1.9000e-02,
    2.0000e-02,
    2.1000e-02,
    2.2000e-02,
    2.3000e-02,
    2.4000e-02,
    2.5500e-02,
    2.7000e-02,
    2.8000e-02,
    3.0000e-02,
    3.2000e-02,
    3.4000e-02,
    3.6000e-02,
    3.8000e-02,
    4.0000e-02,
    4.2500e-02,
    4.5000e-02,
    4.7500e-02,
    5.0000e-02,
    5.2500e-02,
    5.5000e-02,
    5.7500e-02,
    6.0000e-02,
    6.3000e-02,
    6.6000e-02,
    6.9000e-02,
    7.2000e-02,
    7.6000e-02,
    8.0000e-02,
    8.4000e-02,
    8.8000e-02,
    9.2000e-02,
    9.6000e-02,
    1.0000e-01,
    1.0500e-01,
    1.1000e-01,
    1.1500e-01,
    1.2000e-01,
    1.2750e-01,
    1.3500e-01,
    1.4250e-01,
    1.5000e-01,
    1.6000e-01,
    1.7000e-01,
    1.8000e-01,
    1.9000e-01,
    2.0000e-01,
    2.1000e-01,
    2.2000e-01,
    2.3000e-01,
    2.4000e-01,
    2.5500e-01,
    2.7000e-01,
    2.8000e-01,
    3.0000e-01,
    3.2000e-01,
    3.4000e-01,
    3.6000e-01,
    3.8000e-01,
    4.0000e-01,
    4.2500e-01,
    4.5000e-01,
    4.7500e-01,
    5.0000e-01,
    5.2500e-01,
    5.5000e-01,
    5.7500e-01,
    6.0000e-01,
    6.3000e-01,
    6.6000e-01,
    6.9000e-01,
    7.2000e-01,
    7.6000e-01,
    8.0000e-01,
    8.4000e-01,
    8.8000e-01,
    9.2000e-01,
    9.6000e-01,
    1.0000e+00,
    1.0500e+00,
    1.1000e+00,
    1.1500e+00,
    1.2000e+00,
    1.2750e+00,
    1.3500e+00,
    1.4250e+00,
    1.5000e+00,
    1.6000e+00,
    1.7000e+00,
    1.8000e+00,
    1.9000e+00,
    2.0000e+00,
    2.1000e+00,
    2.2000e+00,
    2.3000e+00,
    2.4000e+00,
    2.5500e+00,
    2.7000e+00,
    2.8000e+00,
    3.0000e+00,
    3.2000e+00,
    3.4000e+00,
    3.6000e+00,
    3.8000e+00,
    4.0000e+00,
    4.2500e+00,
    4.5000e+00,
    4.7500e+00,
    5.0000e+00,
    5.2500e+00,
    5.5000e+00,
    5.7500e+00,
    6.0000e+00,
    6.3000e+00,
    6.6000e+00,
    6.9000e+00,
    7.2000e+00,
    7.6000e+00,
    8.0000e+00,
    8.4000e+00,
    8.8000e+00,
    9.2000e+00,
    9.6000e+00,
    1.0000e+01,
    1.0500e+01,
    1.1000e+01,
    1.1500e+01,
    1.2000e+01,
    1.2750e+01,
    1.3500e+01,
    1.4250e+01,
    1.5000e+01,
    1.6000e+01,
    1.7000e+01,
    1.8000e+01,
    1.9000e+01,
    2.0000e+01,
    2.1000e+01,
    2.2000e+01,
    2.3000e+01,
    2.4000e+01,
    2.5500e+01,
    2.7000e+01,
    2.8000e+01,
    3.0000e+01,
    3.2000e+01,
    3.4000e+01,
    3.6000e+01,
    3.8000e+01,
    4.0000e+01,
    4.2500e+01,
    4.5000e+01,
    4.7500e+01,
    5.0000e+01,
    5.2500e+01,
    5.5000e+01,
    5.7500e+01,
    6.0000e+01,
    6.3000e+01,
    6.6000e+01,
    6.9000e+01,
    7.2000e+01,
    7.6000e+01,
    8.0000e+01,
    8.4000e+01,
    8.8000e+01,
    9.2000e+01,
    9.6000e+01,
    1.0000e+02,
    1.0500e+02,
    1.1000e+02,
    1.1500e+02,
    1.2000e+02,
    1.2750e+02,
    1.3500e+02,
    1.4250e+02,
    1.5000e+02,
    1.6000e+02,
    1.7000e+02,
    1.8000e+02,
    1.9000e+02,
    2.0000e+02,
    2.1000e+02,
    2.2000e+02,
    2.3000e+02,
    2.4000e+02,
    2.5500e+02,
    2.7000e+02,
    2.8000e+02,
    3.0000e+02,
    3.2000e+02,
    3.4000e+02,
    3.6000e+02,
    3.8000e+02,
    4.0000e+02,
    4.2500e+02,
    4.5000e+02,
    4.7500e+02,
    5.0000e+02,
    5.2500e+02,
    5.5000e+02,
    5.7500e+02,
    6.0000e+02,
    6.3000e+02,
    6.6000e+02,
    6.9000e+02,
    7.2000e+02,
    7.6000e+02,
    8.0000e+02,
    8.4000e+02,
    8.8000e+02,
    9.2000e+02,
    9.6000e+02,
    1.0000e+03,
    1.0500e+03,
    1.1000e+03,
    1.1500e+03,
    1.2000e+03,
    1.2750e+03,
    1.3500e+03,
    1.4250e+03,
    1.5000e+03,
    1.6000e+03,
    1.7000e+03,
    1.8000e+03,
    1.9000e+03,
    2.0000e+03,
    2.1000e+03,
    2.2000e+03,
    2.3000e+03,
    2.4000e+03,
    2.5500e+03,
    2.7000e+03,
    2.8000e+03,
    3.0000e+03,
    3.2000e+03,
    3.4000e+03,
    3.6000e+03,
    3.8000e+03,
    4.0000e+03,
    4.2500e+03,
    4.5000e+03,
    4.7500e+03,
    5.0000e+03,
    5.2500e+03,
    5.5000e+03,
    5.7500e+03,
    6.0000e+03,
    6.3000e+03,
    6.6000e+03,
    6.9000e+03,
    7.2000e+03,
    7.6000e+03,
    8.0000e+03,
    8.4000e+03,
    8.8000e+03,
    9.2000e+03,
    9.6000e+03,
    1.0000e+04,
    1.0500e+04,
    1.1000e+04,
    1.1500e+04,
    1.2000e+04,
    1.2750e+04,
    1.3500e+04,
    1.4250e+04,
    1.5000e+04,
    1.6000e+04,
    1.7000e+04,
    1.8000e+04,
    1.9000e+04,
    2.0000e+04,
    2.1000e+04,
    2.2000e+04,
    2.3000e+04,
    2.4000e+04,
    2.5500e+04,
    2.7000e+04,
    2.8000e+04,
    3.0000e+04,
    3.2000e+04,
    3.4000e+04,
    3.6000e+04,
    3.8000e+04,
    4.0000e+04,
    4.2500e+04,
    4.5000e+04,
    4.7500e+04,
    5.0000e+04,
    5.2500e+04,
    5.5000e+04,
    5.7500e+04,
    6.0000e+04,
    6.3000e+04,
    6.6000e+04,
    6.9000e+04,
    7.2000e+04,
    7.6000e+04,
    8.0000e+04,
    8.4000e+04,
    8.8000e+04,
    9.2000e+04,
    9.6000e+04,
    1.0000e+05,
    1.0500e+05,
    1.1000e+05,
    1.1500e+05,
    1.2000e+05,
    1.2750e+05,
    1.3500e+05,
    1.4250e+05,
    1.5000e+05,
    1.6000e+05,
    1.7000e+05,
    1.8000e+05,
    1.9000e+05,
    2.0000e+05,
    2.1000e+05,
    2.2000e+05,
    2.3000e+05,
    2.4000e+05,
    2.5500e+05,
    2.7000e+05,
    2.8000e+05,
    3.0000e+05,
    3.2000e+05,
    3.4000e+05,
    3.6000e+05,
    3.8000e+05,
    4.0000e+05,
    4.2500e+05,
    4.5000e+05,
    4.7500e+05,
    5.0000e+05,
    5.2500e+05,
    5.5000e+05,
    5.7500e+05,
    6.0000e+05,
    6.3000e+05,
    6.6000e+05,
    6.9000e+05,
    7.2000e+05,
    7.6000e+05,
    8.0000e+05,
    8.4000e+05,
    8.8000e+05,
    9.2000e+05,
    9.6000e+05,
    1.0000e+06,
    1.1000e+06,
    1.2000e+06,
    1.3000e+06,
    1.4000e+06,
    1.5000e+06,
    1.6000e+06,
    1.7000e+06,
    1.8000e+06,
    1.9000e+06,
    2.0000e+06,
    2.1000e+06,
    2.2000e+06,
    2.3000e+06,
    2.4000e+06,
    2.5000e+06,
    2.6000e+06,
    2.7000e+06,
    2.8000e+06,
    2.9000e+06,
    3.0000e+06,
    3.1000e+06,
    3.2000e+06,
    3.3000e+06,
    3.4000e+06,
    3.5000e+06,
    3.6000e+06,
    3.7000e+06,
    3.8000e+06,
    3.9000e+06,
    4.0000e+06,
    4.1000e+06,
    4.2000e+06,
    4.3000e+06,
    4.4000e+06,
    4.5000e+06,
    4.6000e+06,
    4.7000e+06,
    4.8000e+06,
    4.9000e+06,
    5.0000e+06,
    5.1000e+06,
    5.2000e+06,
    5.3000e+06,
    5.4000e+06,
    5.5000e+06,
    5.6000e+06,
    5.7000e+06,
    5.8000e+06,
    5.9000e+06,
    6.0000e+06,
    6.1000e+06,
    6.2000e+06,
    6.3000e+06,
    6.4000e+06,
    6.5000e+06,
    6.6000e+06,
    6.7000e+06,
    6.8000e+06,
    6.9000e+06,
    7.0000e+06,
    7.1000e+06,
    7.2000e+06,
    7.3000e+06,
    7.4000e+06,
    7.5000e+06,
    7.6000e+06,
    7.7000e+06,
    7.8000e+06,
    7.9000e+06,
    8.0000e+06,
    8.1000e+06,
    8.2000e+06,
    8.3000e+06,
    8.4000e+06,
    8.5000e+06,
    8.6000e+06,
    8.7000e+06,
    8.8000e+06,
    8.9000e+06,
    9.0000e+06,
    9.1000e+06,
    9.2000e+06,
    9.3000e+06,
    9.4000e+06,
    9.5000e+06,
    9.6000e+06,
    9.7000e+06,
    9.8000e+06,
    9.9000e+06,
    1.0000e+07,
    1.0100e+07,
    1.0200e+07,
    1.0300e+07,
    1.0400e+07,
    1.0500e+07,
    1.0600e+07,
    1.0700e+07,
    1.0800e+07,
    1.0900e+07,
    1.1000e+07,
    1.1100e+07,
    1.1200e+07,
    1.1300e+07,
    1.1400e+07,
    1.1500e+07,
    1.1600e+07,
    1.1700e+07,
    1.1800e+07,
    1.1900e+07,
    1.2000e+07,
    1.2100e+07,
    1.2200e+07,
    1.2300e+07,
    1.2400e+07,
    1.2500e+07,
    1.2600e+07,
    1.2700e+07,
    1.2800e+07,
    1.2900e+07,
    1.3000e+07,
    1.3100e+07,
    1.3200e+07,
    1.3300e+07,
    1.3400e+07,
    1.3500e+07,
    1.3600e+07,
    1.3700e+07,
    1.3800e+07,
    1.3900e+07,
    1.4000e+07,
    1.4100e+07,
    1.4200e+07,
    1.4300e+07,
    1.4400e+07,
    1.4500e+07,
    1.4600e+07,
    1.4700e+07,
    1.4800e+07,
    1.4900e+07,
    1.5000e+07,
    1.5100e+07,
    1.5200e+07,
    1.5300e+07,
    1.5400e+07,
    1.5500e+07,
    1.5600e+07,
    1.5700e+07,
    1.5800e+07,
    1.5900e+07,
    1.6000e+07,
    1.6100e+07,
    1.6200e+07,
    1.6300e+07,
    1.6400e+07,
    1.6500e+07,
    1.6600e+07,
    1.6700e+07,
    1.6800e+07,
    1.6900e+07,
    1.7000e+07,
    1.7100e+07,
    1.7200e+07,
    1.7300e+07,
    1.7400e+07,
    1.7500e+07,
    1.7600e+07,
    1.7700e+07,
    1.7800e+07,
    1.7900e+07,
    1.8000e+07,
    1.8100e+07,
    1.8200e+07,
    1.8300e+07,
    1.8400e+07,
    1.8500e+07,
    1.8600e+07,
    1.8700e+07,
    1.8800e+07,
    1.8900e+07,
    1.9000e+07,
    1.9100e+07,
    1.9200e+07,
    1.9300e+07,
    1.9400e+07,
    1.9500e+07,
    1.9600e+07,
    1.9700e+07,
    1.9800e+07,
    1.9900e+07,
    2.0000e+07,
    20.500e+06,
    21.000e+06,
    21.500e+06,
    22.000e+06,
    22.500e+06,
    23.000e+06,
    23.500e+06,
    24.000e+06,
    24.500e+06,
    25.000e+06,
    25.500e+06,
    26.000e+06,
    26.500e+06,
    27.000e+06,
    27.500e+06,
    28.000e+06,
    28.500e+06,
    29.000e+06,
    29.500e+06,
    30.000e+06,
    31.000e+06,
    32.000e+06,
    33.000e+06,
    34.000e+06,
    35.000e+06,
    36.000e+06,
    37.000e+06,
    38.000e+06,
    39.000e+06,
    40.000e+06,
    42.000e+06,
    44.000e+06,
    46.000e+06,
    48.000e+06,
    50.000e+06,
    52.000e+06,
    54.000e+06,
    56.000e+06,
    58.000e+06,
    60.000e+06,
    62.000e+06,
    64.000e+06,
    66.000e+06,
    68.000e+06,
    70.000e+06,
    72.000e+06,
    74.000e+06,
    76.000e+06,
    78.000e+06,
    80.000e+06,
    82.000e+06,
    84.000e+06,
    86.000e+06,
    88.000e+06,
    90.000e+06,
    92.000e+06,
    94.000e+06,
    96.000e+06,
    98.000e+06,
    100.000e+06,
    105.000e+06,
    110.000e+06,
    115.000e+06,
    120.000e+06,
    125.000e+06,
    130.000e+06,
    135.000e+06,
    140.000e+06,
    145.000e+06,
    150.000e+06,
    155.000e+06,
    160.000e+06,
    165.000e+06,
    170.000e+06,
    175.000e+06,
    180.000e+06,
    185.000e+06,
    190.000e+06,
    195.000e+06,
    200.000e+06,
];
