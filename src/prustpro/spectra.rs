//! Port of SPECTRA (PREPRO 2026-1): linearize ENDF/B energy spectra
//! (MF=5 and MF=15) to within an allowable uncertainty. Analytical
//! spectra (LF=5, 7, 9, 11, 12) are changed to tabulated spectra (LF=1).
//! Input `SPECTRA.INP`, listing `SPECTRA.LST`.
//!
//! Arrays are 1-based as in the Fortran (element 0 is not used).

use crate::ffmt;
use crate::prustpro::endfio::{dp, fint, in9, incore10, out9, terpit, zaholm, Endf};
use crate::prustpro::fio::{self, Rd, Val, L};
use crate::prustpro::linear::{blank, rdi};

const MAXPAGE: usize = 120000;
const MAXADD: usize = 10000;

/// One line of `SPECTRA.INP` (None at end of file).
fn rd_line(io: &mut Endf) -> Option<Vec<u8>> {
    let u = io.inp;
    match io.u.read(u) {
        Rd::Line(l) => Some(l),
        Rd::Eof => None,
    }
}

/// A 1-based work array that grows when an index is past its end.
fn need(v: &mut Vec<f64>, n: usize) {
    if v.len() < n + 2 {
        v.resize(n + 2, 0.0);
    }
}

struct Spectra {
    io: Endf,
    // /COUNTS/
    matnow: i32,
    mfnow: i32,
    matin: i32,
    matout: i32,
    n2toti: i32,
    n2toto: i32,
    // /PAGER/
    npage: usize,
    npage2: usize,
    np1p1: usize,
    np2m1: usize,
    // /THRESE/
    ethres: f64,
    // /SLIM/
    istart: i32,
    nothin: i32,
    ithin1: usize,
    ithin2: usize,
    ithin3: usize,
    mtend: i32,
    // /OLDTAB/
    ixylow: usize,
    ixyhi: usize,
    left: usize,
    // /NEWTAB/
    n2core: usize,
    n2scr: usize,
    n2tot: usize,
    n2p1: usize,
    n2p2: usize,
    // /OKERR3/
    errxc3: f64,
    kerr3: i32,
    maxer3: usize,
    ener3: [f64; 22],
    er3: [f64; 22],
    // /PARAMS/
    xcmin: f64,
    iza: i32,
    fmthol: [u8; 4],
    liso: i32,
    temp3: f64,
    iverse: i32,
    iscr: i32,
    monitr: i32,
    field: [[u8; 11]; 6],
    // /MATZA/
    modget: i32,
    nmatza: usize,
    matmin: [i32; 102],
    mfmin: [i32; 102],
    mtmin: [i32; 102],
    matmax: [i32; 102],
    mfmax: [i32; 102],
    mtmax: [i32; 102],
    istat1: i32,
    istat2: i32,
    namein: Vec<u8>,
    nameout: Vec<u8>,
    // /NBTINT/
    nbt: [i32; 101],
    int: [i32; 101],
    // /NBTINT5/
    nbt5: [i32; 101],
    int5: [i32; 101],
    nr5: i32,
    // /CON5COM/
    u5: f64,
    efl: f64,
    efh: f64,
    lf5: i32,
    imsmooth: i32,
    // /E5P5COM/
    e5: Vec<f64>,
    p5: Vec<f64>,
    // /PARAMS5A-E/
    etheta: Vec<f64>,
    theta: Vec<f64>,
    it5: usize,
    nt5: usize,
    eg5: Vec<f64>,
    g5: Vec<f64>,
    ng5: usize,
    eawatt: Vec<f64>,
    awatt: Vec<f64>,
    ebwatt: Vec<f64>,
    bwatt: Vec<f64>,
    etm: Vec<f64>,
    tm: Vec<f64>,
    // /EGRIDCOM/
    egrid: Vec<f64>,
    ngrid: usize,
    // /ENRGYCOM/
    emin: f64,
    emax: f64,
    ethermal: f64,
    // /COMADDED/
    eadd: Vec<f64>,
    yadd: Vec<f64>,
    // blank COMMON
    xin: Vec<f64>,
    yin: Vec<f64>,
    xout: Vec<f64>,
    yout: Vec<f64>,
    // SAVEd locals
    progdoc: [[u8; 66]; 8],
    th_imused: i32,
    th_signt: f64,
    th_slpmax: f64,
    th_slpmin: f64,
    miner3: usize,
    sl: Slatec,
}

impl Spectra {
    fn new() -> Spectra {
        let mut pd = [[b' '; 66]; 8];
        let t: [&str; 8] = [
            " **************** Program SPECTRA (VERSION 2026-1) ***********",
            " For All Data Greater than12345678901 barns in Absolute Value ",
            " Data Linearized to Within an Accuracy of12345678901 per-cent ",
            " Data Linearized Using Energy Dependent Uncertainty           ",
            "      Energy    Accuracy                                      ",
            "        (eV)  (per-cent)                                      ",
            " ----------- -----------                                      ",
            " 12345678901 12345678901                                      ",
        ];
        for (k, s) in t.iter().enumerate() {
            pd[k][..s.len()].copy_from_slice(s.as_bytes());
        }
        Spectra {
            io: Endf::new("SPECTRA"),
            matnow: 0,
            mfnow: 0,
            matin: 0,
            matout: 0,
            n2toti: 0,
            n2toto: 0,
            npage: 0,
            npage2: 0,
            np1p1: 0,
            np2m1: 0,
            ethres: 0.0,
            istart: 0,
            nothin: 0,
            ithin1: 0,
            ithin2: 0,
            ithin3: 0,
            mtend: 0,
            ixylow: 0,
            ixyhi: 0,
            left: 0,
            n2core: 0,
            n2scr: 0,
            n2tot: 0,
            n2p1: 0,
            n2p2: 0,
            errxc3: 0.0,
            kerr3: 0,
            maxer3: 0,
            ener3: [0.0; 22],
            er3: [0.0; 22],
            xcmin: 0.0,
            iza: 0,
            fmthol: [b' '; 4],
            liso: 0,
            temp3: 0.0,
            iverse: 0,
            iscr: 12,
            monitr: 0,
            field: [[b' '; 11]; 6],
            modget: 0,
            nmatza: 0,
            matmin: [0; 102],
            mfmin: [0; 102],
            mtmin: [0; 102],
            matmax: [0; 102],
            mfmax: [0; 102],
            mtmax: [0; 102],
            istat1: 0,
            istat2: 0,
            namein: vec![b' '; 72],
            nameout: vec![b' '; 72],
            nbt: [0; 101],
            int: [0; 101],
            nbt5: [0; 101],
            int5: [0; 101],
            nr5: 0,
            u5: 0.0,
            efl: 0.0,
            efh: 0.0,
            lf5: 0,
            imsmooth: 0,
            e5: vec![0.0; 1002],
            p5: vec![0.0; 1002],
            etheta: vec![0.0; 1002],
            theta: vec![0.0; 1002],
            it5: 0,
            nt5: 0,
            eg5: vec![0.0; 10002],
            g5: vec![0.0; 10002],
            ng5: 0,
            eawatt: vec![0.0; 1002],
            awatt: vec![0.0; 1002],
            ebwatt: vec![0.0; 1002],
            bwatt: vec![0.0; 1002],
            etm: vec![0.0; 1002],
            tm: vec![0.0; 1002],
            egrid: vec![0.0; 2002],
            ngrid: 0,
            emin: 0.0,
            emax: 0.0,
            ethermal: 0.0,
            eadd: vec![0.0; MAXADD + 2],
            yadd: vec![0.0; MAXADD + 2],
            xin: vec![0.0; MAXPAGE + 2],
            yin: vec![0.0; MAXPAGE + 2],
            xout: vec![0.0; 2 * MAXPAGE + 4],
            yout: vec![0.0; 2 * MAXPAGE + 4],
            progdoc: pd,
            th_imused: 0,
            th_signt: 0.0,
            th_slpmax: 0.0,
            th_slpmin: 0.0,
            miner3: 2,
            sl: Slatec::default(),
        }
    }

    fn both<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io.both(s);
    }

    fn dash() -> String {
        format!("  {}", "-".repeat(78))
    }

    fn zab(&self) -> [u8; 12] {
        zaholm(self.iza, self.liso)
    }

    /// The listing line start `2X,12A1,I5,I4,I4,3X,A2,3X`.
    fn id_line(&self) -> L {
        let h = &self.io.h;
        L::new()
            .s("  ")
            .b(&self.zab())
            .s(&ffmt::i(h.mat, 5))
            .s(&ffmt::i(h.mf, 4))
            .s(&ffmt::i(h.mt, 4))
            .s("   ")
            .b(&self.fmthol[..2])
            .s("   ")
    }

    // ------------------------------------------------------------------

    fn fileio(&mut self) {
        self.io.inp = 2;
        self.io.outp = 3;
        self.io.itape = 10;
        self.io.otape = 11;
        self.iscr = 12;
        self.io.u.open(3, "SPECTRA.LST");
        self.io.u.open_scratch(12);
        self.istat1 = if self.io.u.open_old(2, "SPECTRA.INP") { 0 } else { 1 };
    }

    fn filio2(&mut self) {
        let no = String::from_utf8_lossy(&self.nameout).into_owned();
        self.io.u.open(11, &no);
        let ni = String::from_utf8_lossy(&self.namein).into_owned();
        self.istat2 = if self.io.u.open_old(10, &ni) { 0 } else { 1 };
    }

    fn readin(&mut self) {
        let errmin = 1.0e-03;
        let xclow = 1.0e-20;
        let mess1 = [" MAT", "  ZA"];
        let mess2 = [" Off", "  On"];
        self.imsmooth = 0;
        let mut ok = false;
        if self.istat1 != 1 {
            if let Some(l) = rd_line(&mut self.io) {
                let a = rdi(&l, 0, 11);
                let b = rdi(&l, 11, 11);
                let f = fio::rd_a(&l, 22, 11);
                let c = rdi(&l, 33, 11);
                if let (Some(a), Some(b), Some(c)) = (a, b, c) {
                    self.modget = a;
                    self.monitr = b;
                    self.field[0].copy_from_slice(&f);
                    self.nothin = c;
                    ok = true;
                }
            }
        }
        if ok {
            self.xcmin = in9(&self.field[0]);
        } else {
            self.istat1 = 1;
            self.modget = 0;
            self.monitr = 0;
            self.xcmin = 0.0;
            self.nothin = 1;
        }
        self.modget = if self.modget <= 0 { 0 } else { 1 };
        self.monitr = if self.monitr <= 0 { 0 } else { 1 };
        self.nothin = if self.nothin <= 0 { 0 } else { 1 };
        let s = format!(
            "  Retrieval Criteria-----------       {}\n  Monitor Mode-----------------       {}",
            mess1[self.modget as usize], mess2[self.monitr as usize]
        );
        self.both(&s);
        if self.xcmin > 0.0 {
            out9(self.xcmin, &mut self.field[0]);
            let s = L::new().s("  Minimum Spectra--------------").b(&self.field[0]);
            self.both(&s);
        } else {
            self.xcmin = xclow;
            out9(self.xcmin, &mut self.field[0]);
            let s = L::new().s("  Minimum Spectra--------------").b(&self.field[0]).s(" (Default Option)");
            self.both(&s);
        }
        if self.nothin == 0 {
            self.both("  Keep Evaluated Data Points---         No");
        } else {
            self.both("  Keep Evaluated Data Points---        Yes");
        }
        // filenames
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
            .s(&Self::dash())
            .s("\n  ENDF/B Input and Output Data Filenames\n  ")
            .b(&self.namein)
            .s("\n  ")
            .b(&self.nameout);
        self.both(&s);
        self.filio2();
        if self.istat2 == 1 {
            let s = L::new().s("\n\n ERROR - Opening ENDF/B data file\n ").b(&self.namein).s("\n\n");
            self.both(&s);
            self.io.enderror();
        }
        let d = Self::dash();
        if self.modget == 0 {
            self.both(format!(
                "{d}\n  Requested Ranges\n{d}\n       Minimum       Maximum   \n     MAT MF  MT    MAT MF  MT\n{d}"
            ));
        } else {
            self.both(format!(
                "{d}\n  Requested Ranges\n{d}\n       Minimum       Maximum   \n      ZA MF  MT     ZA MF  MT\n{d}"
            ));
        }
        let rng = |l: &[u8]| -> Option<[i32; 6]> {
            Some([rdi(l, 0, 6)?, rdi(l, 6, 2)?, rdi(l, 8, 3)?, rdi(l, 11, 6)?, rdi(l, 17, 2)?, rdi(l, 19, 3)?])
        };
        let mut have = false;
        if self.istat1 != 1 {
            if let Some(l) = rd_line(&mut self.io) {
                if let Some(v) = rng(&l) {
                    self.matmin[1] = v[0];
                    self.mfmin[1] = v[1];
                    self.mtmin[1] = v[2];
                    self.matmax[1] = v[3];
                    self.mfmax[1] = v[4];
                    self.mtmax[1] = v[5];
                    have = true;
                }
            }
        }
        if !have {
            self.istat1 = 1;
            self.matmin[1] = 0;
            self.mfmin[1] = 0;
            self.mtmin[1] = 0;
            self.matmax[1] = 0;
            self.mfmax[1] = 0;
            self.mtmax[1] = 0;
        }
        if self.matmin[1] <= 0 {
            self.matmin[1] = 0;
        }
        if self.mfmin[1] <= 0 {
            self.mfmin[1] = 0;
        }
        if self.mtmin[1] <= 0 {
            self.mtmin[1] = 0;
        }
        if !(self.matmin[1] > 0
            || self.mfmin[1] > 0
            || self.mtmin[1] > 0
            || self.matmax[1] > 0
            || self.mfmax[1] > 0
            || self.mtmax[1] > 0)
        {
            self.matmax[1] = 9999;
            self.mfmax[1] = 99;
            self.mtmax[1] = 999;
            self.modget = 0;
            let s = format!("{} (Default Option)", self.rline(1));
            self.both(&s);
            self.nmatza = 2;
        } else {
            self.fix_range(1);
            let s = self.rline(1);
            self.both(&s);
            let mut n = 2usize;
            let mut stop = false;
            while n <= 101 {
                self.nmatza = n;
                if self.istat1 == 1 {
                    stop = true;
                    break;
                }
                let v = rd_line(&mut self.io).and_then(|l| rng(&l));
                let Some(v) = v else {
                    self.istat1 = 1;
                    stop = true;
                    break;
                };
                self.matmin[n] = v[0];
                self.mfmin[n] = v[1];
                self.mtmin[n] = v[2];
                self.matmax[n] = v[3];
                self.mfmax[n] = v[4];
                self.mtmax[n] = v[5];
                if v.iter().all(|&x| x <= 0) {
                    stop = true;
                    break;
                }
                self.fix_range(n);
                let s = self.rline(n);
                self.both(&s);
                n += 1;
            }
            if !stop {
                self.both("  Over 100 Ranges----Execution Terminated");
                self.io.enderror();
            }
        }
        self.nmatza -= 1;
        // allowable uncertainty
        let mut l210;
        if self.istat1 == 1 {
            l210 = true;
        } else {
            match rd_line(&mut self.io) {
                Some(l) => {
                    let f = fio::rd_a(&l, 0, 22);
                    self.field[0].copy_from_slice(&f[..11]);
                    self.field[1].copy_from_slice(&f[11..22]);
                    self.ener3[1] = in9(&self.field[0]);
                    self.er3[1] = in9(&self.field[1]);
                    l210 = false;
                }
                None => l210 = true,
            }
        }
        loop {
            if l210 {
                self.istat1 = 1;
                self.ener3[1] = 0.0;
                self.er3[1] = 0.0;
            }
            // label 220
            out9(self.ener3[1], &mut self.field[0]);
            let hdr = format!("{d}\n  Allowable Uncertainty\n{d}\n      Energy Uncertainty   per-cent\n{d}\n");
            if self.er3[1] > 0.0 {
                let percnt = 100.0 * self.er3[1];
                out9(self.er3[1], &mut self.field[1]);
                let s = L::new().s(&hdr).s(" ").b(&self.field[0]).s(" ").b(&self.field[1]).s(&ffmt::f(percnt, 11, 4));
                self.both(&s);
            } else {
                self.er3[1] = errmin;
                let percnt = 100.0 * errmin;
                out9(self.er3[1], &mut self.field[1]);
                let s = L::new()
                    .s(&hdr)
                    .s(" ")
                    .b(&self.field[0])
                    .s(" ")
                    .b(&self.field[1])
                    .s(&ffmt::f(percnt, 11, 4))
                    .s(" (Default Option)");
                self.both(&s);
                if !(self.ener3[1] > 0.0) {
                    self.maxer3 = 2;
                    break;
                }
            }
            // label 240
            let mut m = 2usize;
            let mut restart = false;
            let mut done = false;
            while m <= 21 {
                self.maxer3 = m;
                if self.istat1 == 1 {
                    done = true;
                    break;
                }
                let Some(l) = rd_line(&mut self.io) else {
                    restart = true;
                    break;
                };
                let f = fio::rd_a(&l, 0, 22);
                self.field[0].copy_from_slice(&f[..11]);
                self.field[1].copy_from_slice(&f[11..22]);
                self.ener3[m] = in9(&self.field[0]);
                self.er3[m] = in9(&self.field[1]);
                if self.ener3[m] <= 0.0 && self.er3[m] <= 0.0 {
                    done = true;
                    break;
                }
                out9(self.ener3[m], &mut self.field[0]);
                if self.er3[m] > 0.0 {
                    let percnt = 100.0 * self.er3[m];
                    out9(self.er3[m], &mut self.field[1]);
                    let s = L::new().s(" ").b(&self.field[0]).s(" ").b(&self.field[1]).s(&ffmt::f(percnt, 11, 4));
                    self.both(&s);
                } else {
                    self.er3[m] = errmin;
                    let percnt = 100.0 * errmin;
                    out9(self.er3[m], &mut self.field[1]);
                    let s = L::new()
                        .s(" ")
                        .b(&self.field[0])
                        .s(" ")
                        .b(&self.field[1])
                        .s(&ffmt::f(percnt, 11, 4))
                        .s(" (Default Option)");
                    self.both(&s);
                }
                if self.ener3[m] < self.ener3[m - 1] {
                    self.both("  Energies MUST be in Ascending Order----Execution Terminated");
                    self.io.enderror();
                }
                m += 1;
            }
            if restart {
                l210 = true;
                continue;
            }
            if !done {
                self.both("  Over 20 Ranges----Execution Terminated");
                self.io.enderror();
            }
            break;
        }
        // label 280
        self.maxer3 -= 1;
        self.kerr3 = 0;
        if self.maxer3 > 1 {
            self.kerr3 = 1;
        }
        self.errxc3 = self.er3[1];
    }

    fn rline(&self, k: usize) -> String {
        format!(
            "  {}{}{}{}{}{}",
            ffmt::i(self.matmin[k], 6),
            ffmt::i(self.mfmin[k], 3),
            ffmt::i(self.mtmin[k], 4),
            ffmt::i(self.matmax[k], 7),
            ffmt::i(self.mfmax[k], 3),
            ffmt::i(self.mtmax[k], 4)
        )
    }

    fn fix_range(&mut self, n: usize) {
        if self.matmin[n] <= 0 {
            self.matmin[n] = 0;
        }
        if self.mfmin[n] <= 0 {
            self.mfmin[n] = 0;
        }
        if self.mtmin[n] <= 0 {
            self.mtmin[n] = 0;
        }
        if self.matmax[n] < self.matmin[n] {
            self.matmax[n] = self.matmin[n];
        }
        if self.matmax[n] <= 0 && self.modget == 0 {
            self.matmax[n] = 9999;
        }
        if self.matmax[n] <= 0 && self.modget != 0 {
            self.matmax[n] = 999999;
        }
        if self.mfmax[n] <= 0 {
            self.mfmax[n] = 99;
        }
        if self.mtmax[n] <= 0 {
            self.mtmax[n] = 999;
        }
    }

    fn mat_totals(&mut self, maxie3: bool) {
        let d = Self::dash();
        let s = format!("{d}\n{} MAT Totals{}{}\n{d}", " ".repeat(48), ffmt::i(self.matin, 7), ffmt::i(self.matout, 7));
        self.both(&s);
        if maxie3 {
            self.io.maxie3(1);
        }
        self.io.timemat();
        self.n2toti += self.matin;
        self.n2toto += self.matout;
    }

    fn end_tape(&mut self) {
        if self.matnow > 0 {
            let m = self.matnow;
            self.io.outf(m);
            self.io.outm();
            if !(self.matin <= 0 && self.matout <= 0) {
                self.mat_totals(true);
            }
        }
        self.io.h.mat = -1;
        self.io.h.mf = 0;
        self.io.h.mt = 0;
        self.matin = 0;
        self.matout = 0;
    }

    fn nextmt(&mut self) {
        loop {
            self.io.conti();
            if self.io.h.mt <= 0 {
                if self.io.h.mat < 0 {
                    self.end_tape();
                    return;
                }
                continue;
            }
            self.iza = fint(self.io.h.c1);
            let mut low = if self.modget != 0 { 1 } else { 0 };
            let mut iway = 1;
            let (math, mfh, mth) = (self.io.h.mat, self.io.h.mf, self.io.h.mt);
            let mut found = false;
            for k in 1..=self.nmatza {
                if self.modget == 0 {
                    if math < self.matmin[k] {
                        low = 1;
                        continue;
                    }
                    if !(math == self.matmin[k] || math <= self.matmax[k]) {
                        continue;
                    }
                    low = 1;
                } else {
                    if self.iza < self.matmin[k] {
                        continue;
                    }
                    if !(self.iza == self.matmin[k] || self.iza <= self.matmax[k]) {
                        continue;
                    }
                }
                // label 50
                if iway < 2 {
                    iway = 2;
                }
                if mfh < self.mfmin[k] {
                    continue;
                }
                if mfh != self.mfmin[k] && mfh > self.mfmax[k] {
                    continue;
                }
                iway = 3;
                if mth < self.mtmin[k] {
                    continue;
                }
                if mth == self.mtmin[k] || mth <= self.mtmax[k] {
                    found = true;
                    break;
                }
            }
            if found {
                // label 110
                if self.matnow > 0 {
                    if self.matnow == math && self.mfnow == mfh {
                        self.matnow = math;
                        self.mfnow = mfh;
                        return;
                    }
                    let m = self.matnow;
                    self.io.outf(m);
                    if self.matnow == math {
                        self.matnow = math;
                        self.mfnow = mfh;
                        return;
                    }
                    self.io.outm();
                    if !(self.matin <= 0 && self.matout <= 0) {
                        self.mat_totals(false);
                    }
                }
                self.matin = 0;
                self.matout = 0;
                self.fmthol = *b"VI  ";
                self.iverse = 6;
                self.temp3 = 0.0;
                self.io.maxie0();
                self.matnow = math;
                self.mfnow = mfh;
                return;
            }
            if low <= 0 {
                self.end_tape();
                return;
            }
            match iway {
                1 => self.io.skipm(),
                2 => self.io.skipf(),
                _ => self.io.skips(),
            }
        }
    }

    fn file1(&mut self) {
        let fmttab: [[u8; 4]; 4] = [*b"IV  ", *b"V   ", *b"VI  ", *b"VII "];
        for k in 62..66 {
            self.progdoc[0][k] = b'*';
        }
        let (mut c1, mut c2, mut l1, mut l2, mut n1, mut n2) = self.io.cardi_ld();
        self.iverse = 4;
        let lisox = l2;
        if !(n1 > 0 && n2 == 0) {
            let n2x = n2;
            self.io.cardo(c1, c2, l1, l2, n1, n2);
            (c1, c2, l1, l2, n1, n2) = self.io.cardi_ld();
            self.iverse = 5;
            if n2x > 0 {
                self.io.cardo(c1, c2, l1, l2, n1, n2);
                (c1, c2, l1, l2, n1, n2) = self.io.cardi_ld();
                self.iverse = 6;
                self.liso = lisox;
                self.temp3 = c1;
                l1 = 1;
                self.io.ld.l1 = 1;
            }
        }
        self.fmthol = fmttab[(self.iverse - 4) as usize];
        let n1out = if self.maxer3 <= 1 { n1 + 3 } else { n1 + 6 + self.maxer3 as i32 };
        self.io.cardo(c1, c2, l1, l2, n1out, n2);
        for _ in 0..n1.max(0) {
            self.io.copy1();
        }
        let p = self.progdoc[0];
        self.io.hollyo(&p);
        out9(self.xcmin, &mut self.progdoc[1][26..37]);
        let p = self.progdoc[1];
        self.io.hollyo(&p);
        if self.maxer3 <= 1 {
            let percnt = 100.0 * self.er3[1];
            out9(percnt, &mut self.progdoc[2][41..52]);
            let p = self.progdoc[2];
            self.io.hollyo(&p);
        } else {
            for k in 3..7 {
                let p = self.progdoc[k];
                self.io.hollyo(&p);
            }
            for i in 1..=self.maxer3 {
                let percnt = 100.0 * self.er3[i];
                out9(self.ener3[i], &mut self.progdoc[7][1..12]);
                out9(percnt, &mut self.progdoc[7][13..24]);
                let p = self.progdoc[7];
                self.io.hollyo(&p);
            }
        }
        self.io.copys();
    }

    // ------------------------------------------------------------------
    // MF=5 and MF=15

    fn lf_error(&mut self, lf5: i32, expect: &str) -> ! {
        let s = format!(" ERROR - LF={} (EXPECT {})\n\n", ffmt::i(lf5, 6), expect);
        self.both(&s);
        self.io.enderror();
    }

    /// FILE5 (mf15 = false) and FILE15 (mf15 = true).
    fn file5(&mut self, mf15: bool) {
        let nothinx = self.nothin;
        self.nothin = 0;
        self.imsmooth = 1;
        let nk = self.io.h.n1;
        for _ in 0..nk.max(0) {
            let (c1, q, l1, lf5, nr, np5) = self.io.cardi();
            self.io.ld.c1 = c1;
            self.io.ld.c2 = q;
            self.io.ld.l1 = l1;
            self.lf5 = lf5;
            self.u5 = c1;
            self.io.ld.c1 = 0.0;
            self.io.cardo(0.0, q, l1, 1, nr, np5);
            let nru = (nr.max(0) as usize).min(100);
            self.io.terpi(&mut self.nbt[1..], &mut self.int[1..], nru);
            self.io.terptest(&self.nbt[1..], &self.int[1..], nr, np5, 1);
            self.io.terpo(&self.nbt[1..], &self.int[1..], nru);
            self.io.elast = 0.0;
            let n = np5.max(0) as usize;
            need(&mut self.e5, n);
            need(&mut self.p5, n);
            self.io.pointi(&mut self.e5[1..], &mut self.p5[1..], n);
            self.io.pointo(&self.e5[1..], &self.p5[1..], n);
            let (math, mfh, mth) = (self.io.h.mat, self.io.h.mf, self.io.h.mt);
            self.io.maxie1(math, mfh, mth);
            let e = self.e5[n];
            self.io.maxie2(e, 1.0);
            if mf15 {
                if lf5 != 1 {
                    self.lf_error(lf5, "1");
                }
                self.file51();
                continue;
            }
            match lf5 {
                1 => self.file51(),
                5 => self.file55(),
                7 => self.file5t(7),
                9 => self.file5t(9),
                11 => self.file511(),
                12 => self.file512(),
                _ => self.lf_error(lf5, "1, 5, 7, 9, 11 OR 12"),
            }
        }
        self.io.copys();
        self.nothin = nothinx;
    }

    /// CARDI into /LEADER/ C1, C2, L1, L2 and /NBTINT5/ NR5; returns N2.
    fn card5(&mut self) -> i32 {
        let (c1, c2, l1, l2, nr5, n2) = self.io.cardi();
        self.io.ld.c1 = c1;
        self.io.ld.c2 = c2;
        self.io.ld.l1 = l1;
        self.io.ld.l2 = l2;
        self.nr5 = nr5;
        n2
    }

    fn terp5(&mut self, n2: i32, io: u8) {
        let n = (self.nr5.max(0) as usize).min(100);
        if io & 1 != 0 {
            self.io.terpi(&mut self.nbt5[1..], &mut self.int5[1..], n);
            self.io.terptest(&self.nbt5[1..], &self.int5[1..], self.nr5, n2, 1);
        }
        if io & 2 != 0 {
            self.io.terpo(&self.nbt5[1..], &self.int5[1..], n);
        }
    }

    fn cardo5(&mut self, n2: usize) {
        let ld = self.io.ld;
        self.io.cardo(ld.c1, ld.c2, ld.l1, ld.l2, self.nr5, n2 as i32);
    }

    fn maxie_c2(&mut self) {
        if self.io.ld.c2 > 0.0 {
            let (math, mfh, mth) = (self.io.h.mat, self.io.h.mf, self.io.h.mt);
            self.io.maxie1(math, mfh, mth);
            let c2 = self.io.ld.c2;
            self.io.maxie2(c2, 1.0);
        }
    }

    fn loop5f(&mut self) {
        for it5 in 1..=self.nt5 {
            self.it5 = it5;
            self.file5f();
        }
        self.it5 = self.nt5 + 1;
    }

    /// POINTI of a TAB1 into a pair of /PARAMS5x/ arrays.
    fn read_pair(&mut self, x: &mut Vec<f64>, y: &mut Vec<f64>, n: usize) {
        self.io.elast = 0.0;
        need(x, n);
        need(y, n);
        self.io.pointi(&mut x[1..], &mut y[1..], n);
    }

    fn file51(&mut self) {
        let (c1, c2, l1, l2, nr5, ne5) = self.io.cardio();
        self.io.ld.c1 = c1;
        self.io.ld.c2 = c2;
        self.io.ld.l1 = l1;
        self.io.ld.l2 = l2;
        self.nr5 = nr5;
        self.terp5(ne5, 3);
        for _ in 0..ne5.max(0) {
            self.filex();
        }
        self.maxie_c2();
    }

    /// The theta table of LF=5, 7, 9 (and 12): read, check, space out
    /// and write the TAB2 lead card.
    fn theta5(&mut self, etm: bool) {
        let ne5 = self.card5();
        self.terp5(ne5, 1);
        let mut n = ne5.max(0) as usize;
        let (mut x, mut y) = if etm {
            (std::mem::take(&mut self.etm), std::mem::take(&mut self.tm))
        } else {
            (std::mem::take(&mut self.etheta), std::mem::take(&mut self.theta))
        };
        self.read_pair(&mut x, &mut y, n);
        if etm {
            self.efl = self.io.ld.c1;
            self.efh = self.io.ld.c2;
        }
        self.nozero(&x, &mut y, n);
        let nts = self.nr5.max(0) as usize;
        self.spaceout(&mut x, &mut y, &mut n, nts);
        if etm {
            self.etm = x;
            self.tm = y;
        } else {
            self.etheta = x;
            self.theta = y;
        }
        self.nt5 = n;
        if etm {
            self.io.ld.c1 = 0.0;
            self.io.ld.c2 = 0.0;
        }
        self.cardo5(n);
        self.terp5(0, 2);
    }

    fn file55(&mut self) {
        self.theta5(false);
        let nf5 = self.card5();
        self.terp5(nf5, 1);
        let n = nf5.max(0) as usize;
        let (mut x, mut y) = (std::mem::take(&mut self.eg5), std::mem::take(&mut self.g5));
        self.read_pair(&mut x, &mut y, n);
        self.eg5 = x;
        self.g5 = y;
        self.ng5 = n;
        self.loop5f();
        self.maxie_c2();
    }

    /// FILE57 and FILE59.
    fn file5t(&mut self, lf: i32) {
        self.theta5(false);
        self.loop5f();
        self.maxie_c2();
        if lf == 7 {
            self.maxie_c2();
        }
    }

    fn file511(&mut self) {
        let ne5 = self.card5();
        self.terp5(ne5, 1);
        let n = ne5.max(0) as usize;
        let (mut x, mut y) = (std::mem::take(&mut self.eawatt), std::mem::take(&mut self.awatt));
        self.read_pair(&mut x, &mut y, n);
        self.nt5 = n;
        self.nozero(&x, &mut y, n);
        self.eawatt = x;
        self.awatt = y;
        self.cardo5(n);
        self.terp5(0, 2);
        let nf5 = self.card5();
        self.terp5(nf5, 1);
        let n = nf5.max(0) as usize;
        let (mut x, mut y) = (std::mem::take(&mut self.ebwatt), std::mem::take(&mut self.bwatt));
        self.read_pair(&mut x, &mut y, n);
        self.ng5 = n;
        self.nozero(&x, &mut y, n);
        self.ebwatt = x;
        self.bwatt = y;
        self.loop5f();
        self.maxie_c2();
    }

    fn file512(&mut self) {
        self.theta5(true);
        self.loop5f();
        self.maxie_c2();
    }

    fn file6(&mut self) {
        let h = self.io.h;
        let s = L::new()
            .s("  ")
            .b(&self.zab())
            .s(&ffmt::i(h.mat, 5))
            .s(&ffmt::i(h.mf, 4))
            .s(&ffmt::i(h.mt, 4))
            .s("   WARNING - MF=6 NOT YET IMPLEMENTED - Section Copied");
        self.both(&s);
        self.io.copys();
    }

    fn xy_lines(x: &[f64], y: &[f64], n: usize) -> String {
        let mut s = String::new();
        for i in 1..=n {
            if i > 1 {
                s.push('\n');
            }
            s += &format!("{}{}{}", ffmt::i(i as i32, 6), dp(x[i], 12, 4), dp(y[i], 12, 4));
        }
        s
    }

    fn nozero(&mut self, x: &[f64], y: &mut [f64], n: usize) {
        let Some(i1) = (1..=n).find(|&i| y[i] <= 0.0) else {
            return;
        };
        let s = format!(" ERROR - Non-positive Spectra Parameter\n{}", Self::xy_lines(x, y, n));
        self.both(&s);
        for i2 in i1..=n {
            if y[i2] > 0.0 {
                continue;
            }
            if i2 > 1 {
                y[i2] = y[i2 - 1];
                continue;
            }
            match (i2..=n).find(|&i3| y[i3] > 0.0) {
                Some(i3) => y[i2] = y[i3],
                None => {
                    self.both(" All values are non-positive - Execution Terminated");
                    self.io.enderror();
                }
            }
        }
        let s = format!(" Updated Positive Values\n{}", Self::xy_lines(x, y, n));
        self.both(&s);
    }

    fn nbt_lines(&self, nts: usize) -> String {
        let mut s = String::new();
        for i in 1..=nts {
            if i > 1 {
                s.push('\n');
            }
            s += &format!("{}{}{}", ffmt::i(i as i32, 6), ffmt::i(self.nbt5[i], 6), ffmt::i(self.int5[i], 6));
        }
        s
    }

    fn spaceout(&mut self, x: &mut Vec<f64>, y: &mut Vec<f64>, narray: &mut usize, nts: usize) {
        const ESPACE: [f64; 12] =
            [0.0, 0.0e6, 2.0e6, 3.0e6, 4.0e6, 6.0e6, 8.0e6, 10.0e6, 12.0e6, 14.0e6, 16.0e6, 18.0e6];
        if *narray < 2 {
            let s = format!(" WARNING - ONLY{} ENERGIES (EXPECT 2 OR MORE)", ffmt::i(*narray as i32, 6));
            self.both(&s);
            return;
        }
        let mut kadd = 1usize;
        for i in 2..=*narray {
            if x[i - 1] == x[i] && y[i - 1] == y[i] {
                continue;
            }
            if (x[i - 1] - x[i]).abs() <= 0.001 * y[i - 1] && (y[i - 1] - y[i]).abs() <= 0.001 * y[i - 1] {
                continue;
            }
            kadd += 1;
            x[kadd] = x[i];
            y[kadd] = y[i];
        }
        *narray = kadd;
        let n = kadd;
        self.nbt5[nts] = n as i32;
        if x[1] <= 1.0e5 || x[1] >= 16.0e6 || n > 5 {
            return;
        }
        self.both(" WARNING - INSERTING ENERGY POINTS");
        let s = self.nbt_lines(nts);
        self.both(&s);
        let s = Self::xy_lines(x, y, n);
        self.both(&s);
        let Some(is) = (1..=11).find(|&is| x[1] < ESPACE[is]) else {
            return;
        };
        let intype = self.int5[nts];
        self.both(" --------------------------------------");
        let mut i1 = 1usize;
        let mut i2 = 2usize;
        let mut kadd = 1usize;
        self.eadd[kadd] = x[i1];
        self.yadd[kadd] = y[i1];
        'l130: {
            for ks in is..=11 {
                let mut go130 = false;
                loop {
                    if x[i2] >= ESPACE[ks] {
                        break;
                    }
                    i1 = i2;
                    i2 += 1;
                    if !(self.eadd[kadd] >= x[i1]) && !((self.eadd[kadd] - x[i1]).abs() <= 0.01 * self.eadd[kadd]) {
                        kadd += 1;
                        need(&mut self.eadd, kadd);
                        need(&mut self.yadd, kadd);
                        self.eadd[kadd] = x[i1];
                        self.yadd[kadd] = y[i1];
                    }
                    if i1 >= n {
                        go130 = true;
                        break;
                    }
                }
                if go130 {
                    break 'l130;
                }
                // label 100
                if self.eadd[kadd] >= ESPACE[ks] {
                    continue;
                }
                if (self.eadd[kadd] - ESPACE[ks]).abs() <= 0.01 * self.eadd[kadd] {
                    continue;
                }
                kadd += 1;
                need(&mut self.eadd, kadd);
                need(&mut self.yadd, kadd);
                self.eadd[kadd] = ESPACE[ks];
                self.yadd[kadd] = terpit(self.eadd[kadd], x[i1], x[i2], y[i1], y[i2], intype);
            }
            if i2 > n {
                break 'l130;
            }
            for i1 in i2..=n {
                if self.eadd[kadd] == x[i1] && self.yadd[kadd] == y[i1] {
                    continue;
                }
                if (self.eadd[kadd] - x[i1]).abs() <= 0.001 * self.eadd[kadd]
                    && (self.yadd[kadd] - y[i1]).abs() <= 0.001 * self.yadd[kadd]
                {
                    continue;
                }
                kadd += 1;
                need(&mut self.eadd, kadd);
                need(&mut self.yadd, kadd);
                self.eadd[kadd] = x[i1];
                self.yadd[kadd] = y[i1];
            }
        }
        // label 130
        self.nbt5[nts] = kadd as i32;
        need(x, kadd);
        need(y, kadd);
        for i in 1..=kadd {
            x[i] = self.eadd[i];
            y[i] = self.yadd[i];
        }
        *narray = kadd;
        let s = self.nbt_lines(nts);
        self.both(&s);
        let s = Self::xy_lines(&self.eadd, &self.yadd, kadd);
        self.both(&s);
    }

    // ------------------------------------------------------------------
    // linearization

    fn point(&mut self, f5: bool, n: usize) -> (f64, f64) {
        if f5 {
            (self.xin[n], self.yin[n])
        } else {
            self.xypage(n)
        }
    }

    /// The common part of FILEX (f5 = false) and FILE5F (f5 = true):
    /// linearize /NBTINT/ and the input points into XOUT/YOUT.
    fn core(&mut self, f5: bool) {
        let mfh = self.io.h.mf;
        let eth = self.ethermal;
        let n1 = self.io.ld.n1;
        let n2in = self.io.ld.n2;
        self.istart = 1;
        self.ixylow = 0;
        self.ixyhi = 0;
        self.left = n2in.max(0) as usize;
        self.io.elast = 0.0;
        self.mtend = 0;
        self.ithin1 = 1;
        self.ithin2 = 2;
        self.ithin3 = 2;
        self.n2core = 1;
        self.n2p1 = 2;
        self.n2p2 = 3;
        self.n2scr = 0;
        (self.xout[1], self.yout[1]) = self.point(f5, 1);
        if mfh == 3 && !(self.xout[1] <= self.ethres || self.yout[1] == 0.0) {
            self.xout[2] = self.xout[1];
            self.yout[2] = self.yout[1];
            self.yout[1] = 0.0;
            self.n2core = 2;
            self.n2p1 = 3;
            self.n2p2 = 4;
        }
        let mut nr2: i64 = 1;
        for ir in 1..=n1.max(0) as usize {
            let nr1 = nr2 + 1;
            nr2 = self.nbt[ir] as i64;
            let mut intype = self.int[ir];
            if intype < 2 {
                let mut npt = nr1;
                while npt <= nr2 {
                    if self.n2core >= self.np2m1 {
                        self.thinit();
                    }
                    self.n2core += 2;
                    self.n2p1 = self.n2core + 1;
                    self.n2p2 = self.n2p1 + 1;
                    let c = self.n2core;
                    (self.xout[c], self.yout[c]) = self.point(f5, npt as usize);
                    if self.xout[c] == self.xout[c - 2] {
                        self.xout[c - 1] = self.xout[c];
                        self.yout[c - 1] = self.yout[c];
                        self.n2core -= 1;
                        self.n2p1 = self.n2core + 1;
                        self.n2p2 = self.n2p1 + 1;
                    } else {
                        self.xout[c - 1] = self.xout[c];
                        self.yout[c - 1] = self.yout[c - 2];
                    }
                    npt += 1;
                }
                if ir == n1 as usize {
                    if f5 {
                        self.n2core -= 1;
                        self.n2p1 = self.n2core + 1;
                        self.n2p2 = self.n2p1 + 1;
                    } else if intype == 1 {
                        let c = self.n2core;
                        self.yout[c] = 0.0;
                    }
                }
                continue;
            }
            if intype == 2 {
                let smooth = self.imsmooth > 0 && (f5 || mfh == 5 || mfh == 6);
                if smooth {
                    intype = 5;
                } else {
                    let mut npt = nr1;
                    while npt <= nr2 {
                        let (xend, yend) = self.point(f5, npt as usize);
                        if mfh == 3 && !(xend <= eth || self.xout[self.n2core] >= eth) {
                            let c = self.n2core;
                            let ythermal = terpit(eth, xend, self.xout[c], yend, self.yout[c], intype);
                            if self.n2core >= self.npage2 {
                                self.thinit();
                            }
                            self.n2core += 1;
                            let c = self.n2core;
                            self.xout[c] = eth;
                            self.yout[c] = ythermal;
                        }
                        if self.n2core >= self.npage2 {
                            self.thinit();
                        }
                        self.n2core += 1;
                        self.n2p1 = self.n2core + 1;
                        self.n2p2 = self.n2p1 + 1;
                        let c = self.n2core;
                        self.xout[c] = xend;
                        self.yout[c] = yend;
                        npt += 1;
                    }
                    continue;
                }
            } else if f5 {
                if self.imsmooth > 0 {
                    intype = 5;
                }
            } else if !(self.imsmooth < 0) && (mfh == 5 || mfh == 6) {
                intype = 5;
            }
            // label 90 (FILEX) / 200 (FILE5F)
            let mut npt = nr1;
            while npt <= nr2 {
                let mut imsaved = 0;
                let (mut xend, mut yend) = self.point(f5, npt as usize);
                let (mut xsave, mut ysave) = (0.0, 0.0);
                loop {
                    // label 100
                    let mut xtop = xend;
                    if mfh == 3 && xtop > eth && self.xout[self.n2core] < eth {
                        xtop = eth;
                    }
                    let c = self.n2core;
                    if !(self.xout[c] <= 0.0) {
                        if xtop > 2.0 * self.xout[c] {
                            xtop = 2.0 * self.xout[c];
                        }
                        if !(xtop >= xend) {
                            let ytop = terpit(xtop, xend, self.xout[c], yend, self.yout[c], intype);
                            imsaved = 1;
                            xsave = xend;
                            ysave = yend;
                            xend = xtop;
                            yend = ytop;
                        }
                    }
                    loop {
                        // label 120
                        let mut xn2p2 = xend;
                        let mut yn2p2 = yend;
                        let xn2 = self.xout[self.n2core];
                        let yn2 = self.yout[self.n2core];
                        let xcmin = self.xcmin;
                        let mut go180 = yn2 == yn2p2 || (yn2.abs() <= xcmin && yn2p2.abs() <= xcmin);
                        let mut xn2p1 = 0.0;
                        let mut yn2p1 = 0.0;
                        if !go180 {
                            loop {
                                // label 130
                                xn2p1 =
                                    if xn2 <= 0.0 || intype == 4 { 0.5 * (xn2 + xn2p2) } else { (xn2 * xn2p2).sqrt() };
                                incore10(&mut xn2p1);
                                if xn2p1 <= xn2 || xn2p1 >= xn2p2 {
                                    go180 = true;
                                    break;
                                }
                                if yn2.abs() < xcmin && yn2p2.abs() < xcmin {
                                    go180 = true;
                                    break;
                                }
                                yn2p1 = terpit(xn2p1, xn2, xn2p2, yn2, yn2p2, intype);
                                let yaprox = terpit(xn2p1, xn2, xn2p2, yn2, yn2p2, 2);
                                if self.kerr3 != 0 {
                                    self.errok3(xn2p1);
                                }
                                if (yn2p1 - yaprox).abs() <= (yn2p1 * self.errxc3).abs() {
                                    break;
                                }
                                xn2p2 = xn2p1;
                                yn2p2 = yn2p1;
                            }
                        }
                        if !go180 && self.nothin > 0 {
                            go180 = true;
                        }
                        if !go180 {
                            // label 170
                            if self.n2core >= self.np2m1 {
                                self.thinit();
                            }
                            let (p1, p2) = (self.n2p1, self.n2p2);
                            self.xout[p1] = xn2p1;
                            self.yout[p1] = yn2p1;
                            self.xout[p2] = xn2p2;
                            self.yout[p2] = yn2p2;
                            self.n2core = self.n2p2;
                        } else {
                            // label 180
                            if self.n2core >= self.npage2 {
                                self.thinit();
                            }
                            let p1 = self.n2p1;
                            self.xout[p1] = xn2p2;
                            self.yout[p1] = yn2p2;
                            self.n2core = self.n2p1;
                        }
                        self.n2p1 = self.n2core + 1;
                        self.n2p2 = self.n2p1 + 1;
                        // label 190
                        if self.xout[self.n2core] < xend {
                            continue;
                        }
                        break;
                    }
                    if imsaved <= 0 {
                        break;
                    }
                    imsaved = 0;
                    xend = xsave;
                    yend = ysave;
                }
                npt += 1;
            }
        }
        self.mtend = 1;
        self.thinit();
    }

    fn law6_warning(&mut self, im6: i32) {
        if im6 > 0 && self.io.ld.c2 < 0.0 {
            let c = " ".repeat(19);
            let s = format!("{c}WARNING - the Above Section Uses Interpolation Law 6\n{c}but, Has a Negative Q-Value? Results Will be Unreliable.");
            self.io.lst(&s);
        }
    }

    fn filex(&mut self) {
        let (_c1, _q, _l1, _l2, n1, n2in) = self.io.cardi_ld();
        let n1u = (n1.max(0) as usize).min(100);
        self.io.terpi(&mut self.nbt[1..], &mut self.int[1..], n1u);
        self.io.terptest(&self.nbt[1..], &self.int[1..], n1, n2in, 1);
        let mut im6 = 0;
        for ir in 1..=n1u {
            if self.int[ir] == 6 {
                im6 = 1;
            }
        }
        self.core(false);
        self.copout();
        self.law6_warning(im6);
    }

    fn file5f(&mut self) {
        let lf5 = self.lf5;
        let it5 = self.it5;
        let (n1, n2in, q): (usize, usize, f64);
        let mut to70 = true;
        match lf5 {
            5 => {
                n1 = self.nr5.max(0) as usize;
                for i in 1..=n1.min(100) {
                    self.nbt[i] = self.nbt5[i];
                    self.int[i] = self.int5[i];
                }
                n2in = self.ng5;
                q = self.etheta[it5];
                need(&mut self.xin, n2in);
                need(&mut self.yin, n2in);
                for i in 1..=n2in {
                    self.xin[i] = self.eg5[i] * self.theta[it5];
                    self.yin[i] = self.g5[i];
                }
                to70 = false;
            }
            7 => {
                n2in = self.ngrid;
                q = self.etheta[it5];
                for i in 1..=n2in {
                    self.xin[i] = self.egrid[i];
                    self.yin[i] = self.xin[i].sqrt() * crate::fmath::exp(-self.xin[i] / self.theta[it5]);
                }
                n1 = 1;
            }
            9 => {
                q = self.etheta[it5];
                let etop = q - self.u5;
                if etop <= self.emin {
                    self.xin[1] = self.emin;
                    self.yin[1] = 0.0;
                    self.xin[2] = 1.1 * self.emin;
                    self.yin[2] = 1.0;
                    self.xin[3] = 1.2 * self.emin;
                    self.yin[3] = 0.0;
                    n2in = 3;
                    n1 = 1;
                    self.nbt[1] = 3;
                    self.int[1] = 2;
                    to70 = false;
                } else {
                    let mut last = self.ngrid;
                    for i in 1..=self.ngrid {
                        self.xin[i] = self.egrid[i];
                        if self.xin[i] >= etop {
                            self.xin[i] = etop;
                        }
                        self.yin[i] = self.xin[i] * crate::fmath::exp(-self.xin[i] / self.theta[it5]);
                        if self.xin[i] >= etop {
                            last = i;
                            break;
                        }
                    }
                    n2in = last;
                    n1 = 1;
                }
            }
            11 => {
                n2in = self.ngrid;
                q = self.eawatt[it5];
                for i in 1..=n2in {
                    self.xin[i] = self.egrid[i];
                    let arga = self.xin[i] / self.awatt[it5];
                    let argb = (self.xin[i] * self.bwatt[it5]).sqrt();
                    let sinhb = 0.5 * (crate::fmath::exp(argb) - crate::fmath::exp(-argb));
                    self.yin[i] = crate::fmath::exp(-arga) * sinhb;
                }
                n1 = 1;
            }
            12 => {
                n2in = self.ngrid;
                q = self.etm[it5];
                let (efl, efh, tm) = (self.efl, self.efh, self.tm[it5]);
                for i in 1..=n2in {
                    self.xin[i] = self.egrid[i];
                    let sx = self.xin[i].sqrt();
                    let t = sx - efl.sqrt();
                    let u1l = t * t / tm;
                    let t = sx + efl.sqrt();
                    let u2l = t * t / tm;
                    let t = sx - efh.sqrt();
                    let u1h = t * t / tm;
                    let t = sx + efh.sqrt();
                    let u2h = t * t / tm;
                    let sl = &mut self.sl;
                    let al = crate::fmath::pow(u2l, 1.5) * sl.de1(u2l) - crate::fmath::pow(u1l, 1.5) * sl.de1(u1l);
                    let bl = sl.dgami(1.5, u2l) - sl.dgami(1.5, u1l);
                    let gl = (al + bl) / (3.0 * (efl * tm).sqrt());
                    let ah = crate::fmath::pow(u2h, 1.5) * sl.de1(u2h) - crate::fmath::pow(u1h, 1.5) * sl.de1(u1h);
                    let bh = sl.dgami(1.5, u2h) - sl.dgami(1.5, u1h);
                    let gh = (ah + bh) / (3.0 * (efh * tm).sqrt());
                    self.yin[i] = 0.5 * (gl + gh);
                }
                n1 = 1;
            }
            _ => {
                let s = format!(" LF={} (EXPECT 1, 5, 7, 9, 11 OR 12)\n\n", ffmt::i(lf5, 6));
                self.both(&s);
                self.io.enderror();
            }
        }
        if to70 {
            self.nbt[1] = n2in as i32;
            self.int[1] = 5;
        }
        self.io.ld.n1 = n1 as i32;
        self.io.ld.n2 = n2in as i32;
        self.io.ld.c2 = q;
        // label 80
        let mut im6 = 0;
        let mut bad = false;
        for ir in 1..=n1 {
            if self.int[ir] < 1 || self.int[ir] > 6 {
                bad = true;
                break;
            }
            if self.int[ir] == 6 {
                im6 = 1;
            }
            if ir > 1 && self.nbt[ir] <= self.nbt[ir - 1] {
                bad = true;
                break;
            }
        }
        if !bad && self.nbt[n1] != n2in as i32 {
            bad = true;
        }
        if bad {
            self.iza = fint(self.io.h.c1);
            let h = self.io.h;
            let mut s = L::new()
                .s("  ")
                .b(&self.zab())
                .s(&ffmt::i(h.mat, 5))
                .s(&ffmt::i(h.mf, 4))
                .s(&ffmt::i(h.mt, 4))
                .s("\n  Error in Interpolation Law---Execution Terminated\n  N2 =")
                .s(&ffmt::i(n2in as i32, 6))
                .s("\n   NBT  INT");
            for i in 1..=n1 {
                s = s.s("\n").s(&ffmt::i(self.nbt[i], 6)).s(&ffmt::i(self.int[i], 5));
            }
            self.both(&s);
            self.io.enderror();
        }
        self.core(true);
        let mut renorm = 0.0;
        for i in 2..=self.n2tot {
            renorm += (self.xout[i] - self.xout[i - 1]) * (self.yout[i] + self.yout[i - 1]);
        }
        renorm *= 0.5;
        for i in 1..=self.n2tot {
            self.yout[i] /= renorm;
        }
        self.copout();
        self.law6_warning(im6);
    }

    fn errok3(&mut self, e: f64) {
        let ener3 = &self.ener3;
        let er3 = &self.er3;
        let maxer3 = self.maxer3;
        if e <= ener3[1] {
            self.miner3 = 2;
            self.errxc3 = er3[1];
            return;
        }
        let mut nower3 = self.miner3;
        let mut hit = 0; // 1 = label 20, 2 = label 70
        while nower3 <= maxer3 {
            if e < ener3[nower3] {
                hit = 1;
                break;
            }
            if e == ener3[nower3] {
                hit = 2;
                break;
            }
            nower3 += 1;
        }
        if hit == 0 {
            self.miner3 = maxer3;
            self.errxc3 = er3[maxer3];
            return;
        }
        if hit == 2 {
            self.miner3 = nower3;
            self.errxc3 = er3[nower3];
            return;
        }
        let mut nm1 = nower3 - 1;
        if e == ener3[nm1] {
            self.miner3 = nm1;
            if self.miner3 <= 1 {
                self.miner3 = 2;
            }
            self.errxc3 = er3[nm1];
            return;
        }
        if !(e > ener3[nm1]) {
            nower3 = 2;
            let mut found = 0;
            while nower3 <= maxer3 {
                if e < ener3[nower3] {
                    found = 1;
                    break;
                }
                if e == ener3[nower3] {
                    found = 2;
                    break;
                }
                nower3 += 1;
            }
            if found == 0 {
                self.miner3 = maxer3;
                self.errxc3 = er3[maxer3];
                return;
            }
            if found == 2 {
                self.miner3 = nower3;
                self.errxc3 = er3[nower3];
                return;
            }
            nm1 = nower3 - 1;
        }
        // label 50
        self.miner3 = nower3;
        self.errxc3 = ((ener3[nower3] - e) * er3[nm1] + (e - ener3[nm1]) * er3[nower3]) / (ener3[nower3] - ener3[nm1]);
    }

    /// `XYPAGE`: point N of the input table.
    fn xypage(&mut self, n: usize) -> (f64, f64) {
        let n2in = self.io.ld.n2.max(0) as usize;
        if n <= self.ixylow || n > n2in {
            let s = format!(
                " Paging Index Error...Index={}MAT/MF/MT={}{}{}",
                ffmt::i(n as i32, 5),
                ffmt::i(self.io.h.mat, 5),
                ffmt::i(self.io.h.mf, 3),
                ffmt::i(self.io.h.mt, 4)
            );
            self.io.lst(&s);
            return (0.0, 0.0);
        }
        if n > self.ixyhi {
            let mut nn = self.npage;
            if self.left < nn {
                nn = self.left;
            }
            self.left -= nn;
            self.ixylow = self.ixyhi;
            self.ixyhi += nn;
            self.io.pointi(&mut self.xin[1..], &mut self.yin[1..], nn);
        }
        let index = n - self.ixylow;
        (self.xin[index], self.yin[index])
    }
    fn write_page(&mut self, which: usize) {
        let base = if which == 1 { 0 } else { self.npage };
        let mut rec = Vec::with_capacity(2 * self.npage);
        for i in 1..=self.npage {
            rec.push(Val::D(self.xout[base + i]));
        }
        for i in 1..=self.npage {
            rec.push(Val::D(self.yout[base + i]));
        }
        let u = self.iscr;
        self.io.u.uwrite(u, rec);
    }

    fn read_page(&mut self, which: usize) {
        let u = self.iscr;
        let rec = self.io.u.uread_req(u);
        let base = if which == 1 { 0 } else { self.npage };
        let n = self.npage;
        for i in 1..=n {
            self.xout[base + i] = rec[i - 1].d();
            self.yout[base + i] = rec[n + i - 1].d();
        }
    }

    fn monitor_line(&mut self, n: usize, es1: f64, es2: f64) {
        out9(es1, &mut self.field[0]);
        out9(es2, &mut self.field[1]);
        let s = L::new()
            .s(&" ".repeat(34))
            .s(&ffmt::i(n as i32, 8))
            .b(&self.field[0])
            .s(" to")
            .b(&self.field[1])
            .s(" eV Finished");
        self.both(&s);
    }

    fn thinit(&mut self) {
        let mfh = self.io.h.mf;
        'l160: {
            if self.nothin != 0 {
                self.ithin1 = self.n2core;
                self.ithin3 = self.n2core + 1;
                break 'l160;
            }
            if self.ithin2 > self.n2core {
                break 'l160;
            }
            if self.istart > 0 {
                self.istart = 0;
                self.th_signt = 1.0;
                if self.yout[1] > self.yout[2] {
                    self.th_signt = -1.0;
                }
            }
            let mut m = self.ithin2;
            while m <= self.n2core {
                let mm1 = m - 1;
                let mut dxc = self.yout[m] - self.yout[mm1];
                #[derive(Clone, Copy, PartialEq)]
                enum G {
                    L30,
                    L40,
                    L50,
                    L80,
                    L110,
                    L120,
                    L130,
                    L140,
                    L150,
                }
                let mut g = G::L30;
                if !(dxc * self.th_signt >= 0.0) {
                    self.th_signt = -self.th_signt;
                    if self.xout[m] <= self.xout[mm1] {
                        g = G::L50;
                    } else if m > self.ithin3 {
                        g = G::L110;
                    }
                }
                loop {
                    match g {
                        G::L30 => {
                            if self.yout[m] * self.yout[mm1] >= 0.0 {
                                g = G::L40;
                            } else if m <= self.ithin3 {
                                g = G::L130;
                            } else {
                                g = G::L120;
                            }
                        }
                        G::L40 => {
                            g = if self.xout[m] > self.xout[mm1] { G::L80 } else { G::L50 };
                        }
                        G::L50 => {
                            dxc = dxc.abs();
                            if m != self.ithin3 {
                                g = if dxc > 0.0 {
                                    G::L120
                                } else if m <= self.ithin3 {
                                    G::L130
                                } else {
                                    G::L120
                                };
                            } else if dxc <= 0.0 {
                                g = G::L140;
                            } else {
                                g = if m <= self.ithin3 { G::L130 } else { G::L120 };
                            }
                        }
                        G::L80 => {
                            if mfh == 3 && self.xout[m] == self.ethermal {
                                g = if m <= self.ithin3 { G::L130 } else { G::L120 };
                                continue;
                            }
                            let dxn = self.xout[m] - self.xout[self.ithin1];
                            let slope = (self.yout[m] - self.yout[self.ithin1]) / dxn;
                            if m == self.ithin3 {
                                if self.kerr3 != 0 {
                                    let x = self.xout[m];
                                    self.errok3(x);
                                }
                                let dslope = self.errxc3 * self.yout[m] / dxn;
                                self.th_slpmax = slope + dslope;
                                self.th_slpmin = slope - dslope;
                                g = G::L150;
                                continue;
                            }
                            if slope > self.th_slpmax || slope < self.th_slpmin {
                                g = G::L110;
                                continue;
                            }
                            if self.kerr3 != 0 {
                                let x = self.xout[m];
                                self.errok3(x);
                            }
                            let dslope = self.errxc3 * self.yout[m] / dxn;
                            let slp1 = slope + dslope;
                            if slp1 < self.th_slpmax {
                                self.th_slpmax = slp1;
                            }
                            let slp2 = slope - dslope;
                            if slp2 > self.th_slpmin {
                                self.th_slpmin = slp2;
                            }
                            g = G::L150;
                        }
                        G::L110 => {
                            self.ithin1 += 1;
                            let i1 = self.ithin1;
                            self.xout[i1] = self.xout[mm1];
                            self.yout[i1] = self.yout[mm1];
                            self.ithin3 = m;
                            g = G::L80;
                        }
                        G::L120 => {
                            self.ithin1 += 1;
                            let i1 = self.ithin1;
                            self.xout[i1] = self.xout[mm1];
                            self.yout[i1] = self.yout[mm1];
                            g = G::L130;
                        }
                        G::L130 => {
                            self.ithin1 += 1;
                            let i1 = self.ithin1;
                            self.xout[i1] = self.xout[m];
                            self.yout[i1] = self.yout[m];
                            g = G::L140;
                        }
                        G::L140 => {
                            self.ithin3 = m + 1;
                            g = G::L150;
                        }
                        G::L150 => break,
                    }
                }
                m += 1;
            }
        }
        // label 160
        if self.mtend <= 0 {
            let n2old = self.n2core;
            self.n2core = self.ithin1;
            self.n2p1 = self.n2core + 1;
            self.n2p2 = self.n2p1 + 1;
            if self.ithin3 <= n2old {
                let n2p = self.ithin1 + 1;
                self.xout[n2p] = self.xout[n2old];
                self.yout[n2p] = self.yout[n2old];
                self.n2core = n2p;
                self.n2p1 = self.n2core + 1;
                self.n2p2 = self.n2p1 + 1;
            }
            if self.ithin1 > self.np1p1 {
                if self.n2scr == 0 && self.th_imused > 0 {
                    let u = self.iscr;
                    self.io.u.rewind(u);
                }
                self.write_page(1);
                self.th_imused = 1;
                self.n2scr += self.npage;
                if self.monitr > 0 {
                    let (es1, es2) = (self.xout[1], self.xout[self.npage]);
                    let n = self.n2scr;
                    self.monitor_line(n, es1, es2);
                }
                let mut ll = 0;
                for lll in self.np1p1..=self.n2core {
                    ll += 1;
                    self.xout[ll] = self.xout[lll];
                    self.yout[ll] = self.yout[lll];
                }
                self.ithin1 -= self.npage;
                self.n2core -= self.npage;
                self.n2p1 = self.n2core + 1;
                self.n2p2 = self.n2core + 2;
            }
            self.ithin2 = self.n2core + 1;
            if self.ithin3 > n2old {
                self.ithin3 = self.ithin2;
            } else {
                self.ithin3 = 0;
            }
            return;
        }
        // label 230
        if self.ithin3 <= self.n2core {
            self.ithin1 += 1;
            let (i1, c) = (self.ithin1, self.n2core);
            self.xout[i1] = self.xout[c];
            self.yout[i1] = self.yout[c];
        }
        if self.n2scr > 0 {
            self.write_page(1);
            if self.monitr > 0 {
                let npout = if self.ithin1 < self.npage { self.ithin1 } else { self.npage };
                let (es1, es2) = (self.xout[1], self.xout[npout]);
                let n = self.n2scr + npout;
                self.monitor_line(n, es1, es2);
            }
            if self.ithin1 > self.npage {
                self.write_page(2);
                if self.monitr > 0 {
                    let (es1, es2) = (self.xout[self.np1p1], self.xout[self.ithin1]);
                    let n = self.n2scr + self.ithin1;
                    self.monitor_line(n, es1, es2);
                }
            }
            self.n2scr += self.ithin1;
            self.ithin1 = 0;
            let u = self.iscr;
            self.io.u.endfile(u);
            self.io.u.rewind(u);
        }
        self.n2tot = self.n2scr + self.ithin1;
    }

    fn copout(&mut self) {
        let ld = self.io.ld;
        let (c1, q, l1, l2, n2in) = (ld.c1, ld.c2, ld.l1, ld.l2, ld.n2);
        self.io.cardo(c1, q, l1, l2, 1, self.n2tot as i32);
        self.io.terpo(&[self.n2tot as i32], &[2], 1);
        let (math, mfh, mth) = (self.io.h.mat, self.io.h.mf, self.io.h.mt);
        let tail = format!("{}{}", ffmt::i(n2in, 7), ffmt::i(self.n2tot as i32, 7));
        if mfh != 3 && mfh != 5 && mfh != 6 {
            let s = self.id_line().s(&" ".repeat(24)).s(&tail);
            self.both(&s);
        } else {
            if mfh == 3 {
                let temp;
                if self.iverse >= 6 || l2 > 0 {
                    temp = self.temp3;
                } else {
                    temp = c1;
                    if mth == 1 {
                        self.temp3 = temp;
                    }
                }
                out9(temp, &mut self.field[0]);
                out9(q, &mut self.field[1]);
            } else {
                out9(q, &mut self.field[0]);
                self.field[1] = [b' '; 11];
            }
            let s = self.id_line().s(" ").b(&self.field[0]).s(" ").b(&self.field[1]).s(&tail);
            self.both(&s);
        }
        self.matin += n2in;
        self.matout += self.n2tot as i32;
        self.io.minus3 = 0;
        self.io.implus = 0;
        if self.n2scr == 0 {
            let n = self.n2tot;
            self.io.pointo(&self.xout[1..], &self.yout[1..], n);
            self.io.maxie1(math, mfh, mth);
            let (x, y) = (self.xout[n], self.yout[n]);
            self.io.maxie2(x, y);
        } else {
            let mut ithinx = self.npage2 as i64;
            let mut lp = 1usize;
            // N2SCR goes negative in the Fortran; it is set again before
            // any later use.
            let mut n2scr = self.n2scr as i64;
            loop {
                self.read_page(1);
                if n2scr > self.npage as i64 {
                    self.read_page(2);
                }
                if ithinx > n2scr {
                    ithinx = n2scr;
                }
                n2scr -= self.npage2 as i64;
                self.n2scr = n2scr.max(0) as usize;
                let n = ithinx.max(0) as usize;
                self.io.pointo(&self.xout[1..], &self.yout[1..], n);
                lp += self.npage2;
                if lp > self.n2tot {
                    break;
                }
            }
            self.io.maxie1(math, mfh, mth);
            let n = ithinx.max(0) as usize;
            let (x, y) = (self.xout[n], self.yout[n]);
            self.io.maxie2(x, y);
        }
        if ![5, 6, 9, 10, 15].contains(&mfh) {
            self.io.outs(math, mfh);
        }
        let col = " ".repeat(21);
        if self.io.minus3 > 0 {
            let s = format!("{col}WARNING - Above Spectra Negative at{} Energies", ffmt::i(self.io.minus3, 6));
            self.both(&s);
        }
        if self.io.implus <= 0 {
            let s = format!("{col}WARNING - Above Spectra NOT Positive at Any Energy");
            self.both(&s);
        }
    }

    fn egrid50(&mut self, elow: f64, ehigh: f64) {
        let de = crate::fmath::exp(crate::fmath::log(10.0f64) / 100.0);
        let mut enow = 1.0e-05;
        self.egrid[1] = elow;
        self.ngrid = 1;
        for _ in 1..=2000 {
            if !(enow <= self.egrid[1]) {
                self.ngrid += 1;
                need(&mut self.egrid, self.ngrid);
                self.egrid[self.ngrid] = enow;
                if self.egrid[self.ngrid] >= ehigh {
                    break;
                }
            }
            enow *= de;
        }
        self.egrid[self.ngrid] = ehigh;
        need(&mut self.xin, self.ngrid);
        need(&mut self.yin, self.ngrid);
    }
}

pub fn run() -> ! {
    let mut s = Spectra::new();
    s.io.timer();
    s.fileio();
    s.emin = 1.0e-05;
    s.emax = 2.0e+07;
    s.ethermal = 2.53e-02;
    let (lo, hi) = (s.emin, s.emax);
    s.egrid50(lo, hi);
    s.npage = MAXPAGE;
    s.npage2 = 2 * MAXPAGE;
    s.np1p1 = s.npage + 1;
    s.np2m1 = s.npage2 - 1;
    s.ethres = 1.0;
    let d = Spectra::dash();
    s.both(format!("  Linearize ENDF/B Spectra (SPECTRA 2026-1)\n{d}"));
    s.readin();
    s.io.copyl();
    let l = L::new()
        .s(&d)
        .s("\n  ENDF/B Tape Label\n")
        .s(&d)
        .s("\n  ")
        .b(&s.io.card)
        .s(&ffmt::i(s.io.mfield[0], 4))
        .s("\n")
        .s(&d)
        .s("\n    Material    MAT  MF  MT  ENDF/B  Kelvin or  Q-Value     Points Points\n")
        .s("                             Format  Incident E (eV)            In    Out\n")
        .s(&d);
    s.both(&l);
    s.n2toti = 0;
    s.n2toto = 0;
    s.matnow = 0;
    s.mfnow = 0;
    loop {
        s.nextmt();
        s.io.conto();
        let (math, mfh, mth) = (s.io.h.mat, s.io.h.mf, s.io.h.mt);
        if math <= 0 {
            break;
        }
        match mfh {
            1 if mth == 451 => s.file1(),
            5 => s.file5(false),
            6 => s.file6(),
            15 => s.file5(true),
            _ => s.io.copys(),
        }
    }
    if s.matnow <= 0 {
        s.both(format!(
            "  WARNING - No Data Found That Satisfied Retrieval Criteria.\n{} Therefore No Data was Linearized or Written to Output File.\n{d}",
            " ".repeat(12)
        ));
        s.io.enderror();
    }
    let t = format!("{d}\n{}Tape Totals{}{}\n{d}", " ".repeat(48), ffmt::i(s.n2toti, 7), ffmt::i(s.n2toto, 7));
    s.both(&t);
    s.io.maxie4(1);
    s.io.endit();
}

// ----------------------------------------------------------------------
// SLATEC functions (DE1, DGAMI and helpers) with their SAVEd state.

const DMACH: [f64; 5] = [2.22507385e-100, 1.79769313e+100, 1.11022302e-16, 2.22044605e-16, 0.30103001e+00];

fn d1mach(i: usize) -> f64 {
    DMACH[i - 1]
}

const PI: f64 = 3.14159265358979323846264338327950;
const SQ2PIL: f64 = 0.91893853320467274178032973640562;
const SQPI2L: f64 = 0.225791352644727432363097614947441;

fn initds(os: &[f64], nos: usize, eta: f64) -> usize {
    let mut err = 0.0f64;
    let mut i = nos;
    while i >= 1 {
        err += os[i - 1].abs();
        if err > eta {
            return i;
        }
        i -= 1;
    }
    1
}

fn dcsevl(x: f64, cs: &[f64], n: usize) -> f64 {
    let mut b1 = 0.0;
    let mut b0 = 0.0;
    let mut b2 = 0.0;
    let twox = 2.0 * x;
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        let ni = n + 1 - i;
        b0 = twox * b1 - b2 + cs[ni - 1];
    }
    0.5 * (b0 - b2)
}

/// Fortran SIGN(a, b).
fn fsign(a: f64, b: f64) -> f64 {
    a.abs().copysign(b)
}

#[derive(Default)]
struct Slatec {
    de1_init: bool,
    ntae10: usize,
    ntae11: usize,
    ntae12: usize,
    nte11: usize,
    nte12: usize,
    ntae13: usize,
    ntae14: usize,
    de1_xmax: f64,
    lng_init: bool,
    lng_xmax: f64,
    lgit_init: bool,
    lgit_eps: f64,
    lgmc_init: bool,
    nalgm: usize,
    lgmc_xbig: f64,
    lgmc_xmax: f64,
    git_init: bool,
    git_alneps: f64,
    git_algap1: f64,
    git_sgngam: f64,
    git_alx: f64,
    rg_init: bool,
    ngam: usize,
    rg_xmin: f64,
    gmit_init: bool,
    gmit_eps: f64,
    gmit_bot: f64,
    lgic_eps: f64,
}

impl Slatec {
    fn de1(&mut self, x: f64) -> f64 {
        if !self.de1_init {
            let eta = 0.1 * d1mach(3);
            self.ntae10 = initds(&AE10CS, 50, eta);
            self.ntae11 = initds(&AE11CS, 60, eta);
            self.ntae12 = initds(&AE12CS, 41, eta);
            self.nte11 = initds(&E11CS, 29, eta);
            self.nte12 = initds(&E12CS, 25, eta);
            self.ntae13 = initds(&AE13CS, 50, eta);
            self.ntae14 = initds(&AE14CS, 64, eta);
            let xmaxt = -crate::fmath::log(d1mach(1));
            self.de1_xmax = xmaxt - crate::fmath::log(xmaxt);
            self.de1_init = true;
        }
        if x <= -32.0 {
            crate::fmath::exp(-x) / x * (1.0 + dcsevl(64.0 / x + 1.0, &AE10CS, self.ntae10))
        } else if x <= -8.0 {
            crate::fmath::exp(-x) / x * (1.0 + dcsevl((64.0 / x + 5.0) / 3.0, &AE11CS, self.ntae11))
        } else if x <= -4.0 {
            crate::fmath::exp(-x) / x * (1.0 + dcsevl(16.0 / x + 3.0, &AE12CS, self.ntae12))
        } else if x <= -1.0 {
            -crate::fmath::log(-x) + dcsevl((2.0 * x + 5.0) / 3.0, &E11CS, self.nte11)
        } else if x <= 1.0 {
            if x == 0.0 {
                return 0.0;
            }
            (-crate::fmath::log(x.abs()) - 0.6875 + x) + dcsevl(x, &E12CS, self.nte12)
        } else if x <= 4.0 {
            crate::fmath::exp(-x) / x * (1.0 + dcsevl((8.0 / x - 5.0) / 3.0, &AE13CS, self.ntae13))
        } else if x <= self.de1_xmax {
            crate::fmath::exp(-x) / x * (1.0 + dcsevl(8.0 / x - 1.0, &AE14CS, self.ntae14))
        } else {
            0.0
        }
    }

    fn dgami(&mut self, a: f64, x: f64) -> f64 {
        if a <= 0.0 || x < 0.0 {
            return 0.0;
        }
        let mut r = 0.0;
        if x != 0.0 {
            let factor = crate::fmath::exp(self.dlngam(a) + a * crate::fmath::log(x));
            r = factor * self.dgamit(a, x);
        }
        r
    }

    fn dlgams(&mut self, x: f64) -> (f64, f64) {
        let dlgam = self.dlngam(x);
        let mut sgngam = 1.0;
        if x > 0.0 {
            return (dlgam, sgngam);
        }
        let intx = ((-x.trunc()) % 2.0 + 0.1) as i32;
        if intx == 0 {
            sgngam = -1.0;
        }
        (dlgam, sgngam)
    }

    fn dlngam(&mut self, x: f64) -> f64 {
        if !self.lng_init {
            let temp = 1.0 / crate::fmath::log(d1mach(2));
            self.lng_xmax = temp * d1mach(2);
            self.lng_init = true;
        }
        let y = x.abs();
        if y <= 10.0 {
            return crate::fmath::log(self.redgamma(x).abs());
        }
        if y > self.lng_xmax {
            return 0.0;
        }
        if x > 0.0 {
            SQ2PIL + (x - 0.5) * crate::fmath::log(x) - x + self.d9lgmc(y)
        } else {
            let sinpiy = crate::fmath::sin(PI * y).abs();
            if sinpiy == 0.0 {
                return 0.0;
            }
            SQPI2L + (x - 0.5) * crate::fmath::log(y) - x - crate::fmath::log(sinpiy) - self.d9lgmc(y)
        }
    }

    fn d9lgit(&mut self, a: f64, x: f64, algap1: f64) -> f64 {
        if !self.lgit_init {
            self.lgit_eps = 0.5 * d1mach(3);
            self.lgit_init = true;
        }
        if x <= 0.0 || a < x {
            return 0.0;
        }
        let eps = self.lgit_eps;
        let ax = a + x;
        let a1x = ax + 1.0;
        let mut r = 0.0;
        let mut p = 1.0;
        let mut s = p;
        for k in 1..=1000 {
            let fk = k as f64;
            let t = (a + fk) * x * (1.0 + r);
            r = t / ((ax + fk) * (a1x + fk) - t);
            p *= r;
            s += p;
            if p.abs() < eps * s {
                break;
            }
        }
        let hstar = 1.0 - x * s / a1x;
        -x - algap1 - crate::fmath::log(hstar)
    }

    fn d9lgmc(&mut self, x: f64) -> f64 {
        if !self.lgmc_init {
            self.nalgm = initds(&ALGMCS, 15, d1mach(3));
            self.lgmc_xbig = 1.0 / d1mach(3).sqrt();
            self.lgmc_xmax =
                crate::fmath::exp(crate::fmath::log(d1mach(2) / 12.0).min(-crate::fmath::log(12.0 * d1mach(1))));
            self.lgmc_init = true;
        }
        if x < 10.0 {
            return 0.0;
        }
        if x < self.lgmc_xmax {
            let mut r = 1.0 / (12.0 * x);
            if x < self.lgmc_xbig {
                let t = 10.0 / x;
                r = dcsevl(2.0 * (t * t) - 1.0, &ALGMCS, self.nalgm) / x;
            }
            r
        } else {
            0.0
        }
    }

    fn dgamit(&mut self, a: f64, x: f64) -> f64 {
        if !self.git_init {
            self.git_alneps = -crate::fmath::log(d1mach(3));
            self.git_init = true;
        }
        let alneps = self.git_alneps;
        if x < 0.0 {
            return 0.0;
        }
        if x != 0.0 {
            self.git_alx = crate::fmath::log(x);
        }
        let alx = self.git_alx;
        let mut sga = 1.0;
        if a != 0.0 {
            sga = fsign(1.0, a);
        }
        let ainta = (a + 0.5 * sga).trunc();
        let aeps = a - ainta;
        if x <= 0.0 {
            let mut r = 0.0;
            if ainta > 0.0 || aeps != 0.0 {
                r = self.dgamr(a + 1.0);
            }
            r
        } else if x <= 1.0 {
            if a >= -0.5 || aeps != 0.0 {
                (self.git_algap1, self.git_sgngam) = self.dlgams(a + 1.0);
            }
            let (algap1, sgngam) = (self.git_algap1, self.git_sgngam);
            self.d9gmit(a, x, algap1, sgngam)
        } else if a >= x {
            let l = self.dlngam(a + 1.0);
            let t = self.d9lgit(a, x, l);
            crate::fmath::exp(t)
        } else {
            let alng = self.d9lgic(a, x, alx);
            let mut h: f64 = 1.0;
            if aeps == 0.0 && ainta <= 0.0 {
                let t = -a * alx + crate::fmath::log(h.abs());
                fsign(crate::fmath::exp(t), h)
            } else {
                (self.git_algap1, self.git_sgngam) = self.dlgams(a + 1.0);
                let (algap1, sgngam) = (self.git_algap1, self.git_sgngam);
                let mut t = crate::fmath::log(a.abs()) + alng - algap1;
                if t > alneps {
                    t -= a * alx;
                    -sga * sgngam * crate::fmath::exp(t)
                } else {
                    if t > -alneps {
                        h = 1.0 - sga * sgngam * crate::fmath::exp(t);
                    }
                    let t = -a * alx + crate::fmath::log(h.abs());
                    fsign(crate::fmath::exp(t), h)
                }
            }
        }
    }

    fn dgamlm() -> (f64, f64) {
        let alnsml = crate::fmath::log(d1mach(1));
        let mut xmin = -alnsml;
        for _ in 1..=1000 {
            let xold = xmin;
            let xln = crate::fmath::log(xmin);
            xmin = xmin - xmin * ((xmin + 0.5) * xln - xmin - 0.2258 + alnsml) / (xmin * xln + 0.5);
            if (xmin - xold).abs() < 0.005 {
                break;
            }
        }
        xmin = -xmin + 0.01;
        let alnbig = crate::fmath::log(d1mach(2));
        let mut xmax = alnbig;
        for _ in 1..=1000 {
            let xold = xmax;
            let xln = crate::fmath::log(xmax);
            xmax = xmax - xmax * ((xmax - 0.5) * xln - xmax + 0.9189 - alnbig) / (xmax * xln - 0.5);
            if (xmax - xold).abs() < 0.005 {
                break;
            }
        }
        xmax -= 0.01;
        xmin = xmin.max(-xmax + 1.0);
        (xmin, xmax)
    }

    fn redgamma(&mut self, x: f64) -> f64 {
        if !self.rg_init {
            self.ngam = initds(&GAMCS, 42, 0.1 * d1mach(3));
            let (xmin, _xmax) = Self::dgamlm();
            self.rg_xmin = xmin;
            self.rg_init = true;
        }
        let mut y = x.abs();
        if y <= 10.0 {
            let mut n = x as i32;
            if x < 0.0 {
                n -= 1;
            }
            y = x - n as f64;
            n -= 1;
            let mut r = 0.9375 + dcsevl(2.0 * y - 1.0, &GAMCS, self.ngam);
            if n < 0 {
                n = -n;
                if x == 0.0 {
                    return 0.0;
                }
                if x < 0.0 && x + n as f64 - 2.0 == 0.0 {
                    return 0.0;
                }
                for i in 1..=n {
                    r /= x + i as f64 - 1.0;
                }
            } else if n > 0 {
                for i in 1..=n {
                    r *= y + i as f64;
                }
            }
            r
        } else {
            let mut r = 0.0;
            if x >= self.rg_xmin {
                r = crate::fmath::exp((y - 0.5) * crate::fmath::log(y) - y + SQ2PIL + self.d9lgmc(y));
                if x <= 0.0 {
                    let sinpiy = crate::fmath::sin(PI * y);
                    r = -PI / (y * sinpiy * r);
                }
            }
            r
        }
    }

    fn dgamr(&mut self, x: f64) -> f64 {
        if x <= 0.0 && x.trunc() == x {
            return 0.0;
        }
        if x.abs() <= 10.0 {
            1.0 / self.redgamma(x)
        } else {
            let (alngx, sgngx) = self.dlgams(x);
            sgngx * crate::fmath::exp(-alngx)
        }
    }

    fn d9gmit(&mut self, a: f64, x: f64, algap1: f64, sgngam: f64) -> f64 {
        if !self.gmit_init {
            self.gmit_eps = 0.5 * d1mach(3);
            self.gmit_bot = crate::fmath::log(d1mach(1));
            self.gmit_init = true;
        }
        let (eps, bot) = (self.gmit_eps, self.gmit_bot);
        if x <= 0.0 {
            return 0.0;
        }
        let mut ma = (a + 0.5) as i32;
        if a < 0.0 {
            ma = (a - 0.5) as i32;
        }
        let aeps = a - ma as f64;
        let mut ae = a;
        if a < -0.5 {
            ae = aeps;
        }
        let mut t;
        let mut te = ae;
        let mut s = 1.0;
        for k in 1..=1000 {
            let fk = k as f64;
            te = -x * te / fk;
            t = te / (ae + fk);
            s += t;
            if t.abs() < eps * s.abs() {
                break;
            }
        }
        if a >= -0.5 {
            let algs = -algap1 + crate::fmath::log(s);
            return crate::fmath::exp(algs);
        }
        let mut algs = -self.dlngam(1.0 + aeps) + crate::fmath::log(s);
        s = 1.0;
        let m = -ma - 1;
        if m > 0 {
            t = 1.0;
            for k in 1..=m {
                t = x * t / (aeps - (m + 1 - k) as f64);
                s += t;
                if t.abs() < eps * s.abs() {
                    break;
                }
            }
        }
        let mut r = 0.0;
        algs = -(ma as f64) * crate::fmath::log(x) + algs;
        if s == 0.0 || aeps == 0.0 {
            r = crate::fmath::exp(algs);
        } else {
            let sgng2 = sgngam * fsign(1.0, s);
            let alg2 = -x - algap1 + crate::fmath::log(s.abs());
            if alg2 > bot {
                r = sgng2 * crate::fmath::exp(alg2);
            }
            if algs > bot {
                r += crate::fmath::exp(algs);
            }
        }
        r
    }

    fn d9lgic(&mut self, a: f64, x: f64, alx: f64) -> f64 {
        if self.lgic_eps == 0.0 {
            self.lgic_eps = 0.5 * d1mach(3);
        }
        let eps = self.lgic_eps;
        let xpa = x + 1.0 - a;
        let xma = x - 1.0 - a;
        let mut r = 0.0;
        let mut p = 1.0;
        let mut s = p;
        for k in 1..=1000 {
            let fk = k as f64;
            let t = fk * (a - fk) * (1.0 + r);
            r = -t / ((xma + 2.0 * fk) * (xpa + 2.0 * fk) + t);
            p *= r;
            s += p;
            if p.abs() < eps * s {
                break;
            }
        }
        a * alx - x + crate::fmath::log(s / xpa)
    }
}

const AE10CS: [f64; 50] = [
    0.3284394579616699087873844201881e-1,
    -0.1669920452031362851476184343387e-1,
    0.2845284724361346807424899853252e-3,
    -0.7563944358516206489487866938533e-5,
    0.2798971289450859157504843180879e-6,
    -0.1357901828534531069525563926255e-7,
    0.8343596202040469255856102904906e-9,
    -0.6370971727640248438275242988532e-10,
    0.6007247608811861235760831561584e-11,
    -0.7022876174679773590750626150088e-12,
    0.1018302673703687693096652346883e-12,
    -0.1761812903430880040406309966422e-13,
    0.3250828614235360694244030353877e-14,
    -0.5071770025505818678824872259044e-15,
    0.1665177387043294298172486084156e-16,
    0.3166753890797514400677003536555e-16,
    -0.1588403763664141515133118343538e-16,
    0.4175513256138018833003034618484e-17,
    -0.2892347749707141906710714478852e-18,
    -0.2800625903396608103506340589669e-18,
    0.1322938639539270903707580023781e-18,
    -0.1804447444177301627283887833557e-19,
    -0.7905384086522616076291644817604e-20,
    0.4435711366369570103946235838027e-20,
    -0.4264103994978120868865309206555e-21,
    -0.3920101766937117541553713162048e-21,
    0.1527378051343994266343752326971e-21,
    0.1024849527049372339310308783117e-22,
    -0.2134907874771433576262711405882e-22,
    0.3239139475160028267061694700366e-23,
    0.2142183762299889954762643168296e-23,
    -0.8234609419601018414700348082312e-24,
    -0.1524652829645809479613694401140e-24,
    0.1378208282460639134668480364325e-24,
    0.2131311202833947879523224999253e-26,
    -0.2012649651526484121817466763127e-25,
    0.1995535662263358016106311782673e-26,
    0.2798995808984003464948686520319e-26,
    -0.5534511845389626637640819277823e-27,
    -0.3884995396159968861682544026146e-27,
    0.1121304434507359382850680354679e-27,
    0.5566568152423740948256563833514e-28,
    -0.2045482929810499700448533938176e-28,
    -0.8453813992712336233411457493674e-29,
    0.3565758433431291562816111116287e-29,
    0.1383653872125634705539949098871e-29,
    -0.6062167864451372436584533764778e-30,
    -0.2447198043989313267437655119189e-30,
    0.1006850640933998348011548180480e-30,
    0.4623685555014869015664341461674e-31,
];
const AE11CS: [f64; 60] = [
    0.20263150647078889499401236517381e+0,
    -0.73655140991203130439536898728034e-1,
    0.63909349118361915862753283840020e-2,
    -0.60797252705247911780653153363999e-3,
    -0.73706498620176629330681411493484e-4,
    0.48732857449450183453464992488076e-4,
    -0.23837064840448290766588489460235e-5,
    -0.30518612628561521027027332246121e-5,
    0.17050331572564559009688032992907e-6,
    0.23834204527487747258601598136403e-6,
    0.10781772556163166562596872364020e-7,
    -0.17955692847399102653642691446599e-7,
    -0.41284072341950457727912394640436e-8,
    0.68622148588631968618346844526664e-9,
    0.53130183120506356147602009675961e-9,
    0.78796880261490694831305022893515e-10,
    -0.26261762329356522290341675271232e-10,
    -0.15483687636308261963125756294100e-10,
    -0.25818962377261390492802405122591e-11,
    0.59542879191591072658903529959352e-12,
    0.46451400387681525833784919321405e-12,
    0.11557855023255861496288006203731e-12,
    -0.10475236870835799012317547189670e-14,
    -0.11896653502709004368104489260929e-13,
    -0.47749077490261778752643019349950e-14,
    -0.81077649615772777976249734754135e-15,
    0.13435569250031554199376987998178e-15,
    0.14134530022913106260248873881287e-15,
    0.49451592573953173115520663232883e-16,
    0.79884048480080665648858587399367e-17,
    -0.14008632188089809829248711935393e-17,
    -0.14814246958417372107722804001680e-17,
    -0.55826173646025601904010693937113e-18,
    -0.11442074542191647264783072544598e-18,
    0.25371823879566853500524018479923e-20,
    0.13205328154805359813278863389097e-19,
    0.62930261081586809166287426789485e-20,
    0.17688270424882713734999261332548e-20,
    0.23266187985146045209674296887432e-21,
    -0.67803060811125233043773831844113e-22,
    -0.59440876959676373802874150531891e-22,
    -0.23618214531184415968532592503466e-22,
    -0.60214499724601478214168478744576e-23,
    -0.65517906474348299071370444144639e-24,
    0.29388755297497724587042038699349e-24,
    0.22601606200642115173215728758510e-24,
    0.89534369245958628745091206873087e-25,
    0.24015923471098457555772067457706e-25,
    0.34118376888907172955666423043413e-26,
    -0.71617071694630342052355013345279e-27,
    -0.75620390659281725157928651980799e-27,
    -0.33774612157467324637952920780800e-27,
    -0.10479325703300941711526430332245e-27,
    -0.21654550252170342240854880201386e-28,
    -0.75297125745288269994689298432000e-30,
    0.19103179392798935768638084000426e-29,
    0.11492104966530338547790728833706e-29,
    0.43896970582661751514410359193600e-30,
    0.12320883239205686471647157725866e-30,
    0.22220174457553175317538581162666e-31,
];
const AE12CS: [f64; 41] = [
    0.63629589796747038767129887806803e+0,
    -0.13081168675067634385812671121135e+0,
    -0.84367410213053930014487662129752e-2,
    0.26568491531006685413029428068906e-2,
    0.32822721781658133778792170142517e-3,
    -0.23783447771430248269579807851050e-4,
    -0.11439804308100055514447076797047e-4,
    -0.14405943433238338455239717699323e-5,
    0.52415956651148829963772818061664e-8,
    0.38407306407844323480979203059716e-7,
    0.85880244860267195879660515759344e-8,
    0.10219226625855003286339969553911e-8,
    0.21749132323289724542821339805992e-10,
    -0.22090238142623144809523503811741e-10,
    -0.63457533544928753294383622208801e-11,
    -0.10837746566857661115340539732919e-11,
    -0.11909822872222586730262200440277e-12,
    -0.28438682389265590299508766008661e-14,
    0.25080327026686769668587195487546e-14,
    0.78729641528559842431597726421265e-15,
    0.15475066347785217148484334637329e-15,
    0.22575322831665075055272608197290e-16,
    0.22233352867266608760281380836693e-17,
    0.16967819563544153513464194662399e-19,
    -0.57608316255947682105310087304533e-19,
    -0.17591235774646878055625369408853e-19,
    -0.36286056375103174394755328682666e-20,
    -0.59235569797328991652558143488000e-21,
    -0.76030380926310191114429136895999e-22,
    -0.62547843521711763842641428479999e-23,
    0.25483360759307648606037606400000e-24,
    0.25598615731739857020168874666666e-24,
    0.71376239357899318800207052800000e-25,
    0.14703759939567568181578956800000e-25,
    0.25105524765386733555198634666666e-26,
    0.35886666387790890886583637333333e-27,
    0.39886035156771301763317759999999e-28,
    0.21763676947356220478805333333333e-29,
    -0.46146998487618942367607466666666e-30,
    -0.20713517877481987707153066666666e-30,
    -0.51890378563534371596970666666666e-31,
];
const E11CS: [f64; 29] = [
    -0.16113461655571494025720663927566180e+2,
    0.77940727787426802769272245891741497e+1,
    -0.19554058188631419507127283812814491e+1,
    0.37337293866277945611517190865690209e+0,
    -0.56925031910929019385263892220051166e-1,
    0.72110777696600918537847724812635813e-2,
    -0.78104901449841593997715184089064148e-3,
    0.73880933562621681878974881366177858e-4,
    -0.62028618758082045134358133607909712e-5,
    0.46816002303176735524405823868362657e-6,
    -0.32092888533298649524072553027228719e-7,
    0.20151997487404533394826262213019548e-8,
    -0.11673686816697793105356271695015419e-9,
    0.62762706672039943397788748379615573e-11,
    -0.31481541672275441045246781802393600e-12,
    0.14799041744493474210894472251733333e-13,
    -0.65457091583979673774263401588053333e-15,
    0.27336872223137291142508012748799999e-16,
    -0.10813524349754406876721727624533333e-17,
    0.40628328040434303295300348586666666e-19,
    -0.14535539358960455858914372266666666e-20,
    0.49632746181648636830198442666666666e-22,
    -0.16208612696636044604866560000000000e-23,
    0.50721448038607422226431999999999999e-25,
    -0.15235811133372207813973333333333333e-26,
    0.44001511256103618696533333333333333e-28,
    -0.12236141945416231594666666666666666e-29,
    0.32809216661066001066666666666666666e-31,
    -0.84933452268306432000000000000000000e-33,
];
const E12CS: [f64; 25] = [
    -0.3739021479220279511668698204827e-1,
    0.4272398606220957726049179176528e-1,
    -0.130318207984970054415392055219726e+0,
    0.144191240246988907341095893982137e-1,
    -0.134617078051068022116121527983553e-2,
    0.107310292530637799976115850970073e-3,
    -0.742999951611943649610283062223163e-5,
    0.453773256907537139386383211511827e-6,
    -0.247641721139060131846547423802912e-7,
    0.122076581374590953700228167846102e-8,
    -0.548514148064092393821357398028261e-10,
    0.226362142130078799293688162377002e-11,
    -0.863589727169800979404172916282240e-13,
    0.306291553669332997581032894881279e-14,
    -0.101485718855944147557128906734933e-15,
    0.315482174034069877546855328426666e-17,
    -0.923604240769240954484015923200000e-19,
    0.255504267970814002440435029333333e-20,
    -0.669912805684566847217882453333333e-22,
    0.166925405435387319431987199999999e-23,
    -0.396254925184379641856000000000000e-25,
    0.898135896598511332010666666666666e-27,
    -0.194763366993016433322666666666666e-28,
    0.404836019024630033066666666666666e-30,
    -0.807981567699845120000000000000000e-32,
];
const AE13CS: [f64; 50] = [
    -0.60577324664060345999319382737747e+0,
    -0.11253524348366090030649768852718e+0,
    0.13432266247902779492487859329414e-1,
    -0.19268451873811457249246838991303e-2,
    0.30911833772060318335586737475368e-3,
    -0.53564132129618418776393559795147e-4,
    0.98278128802474923952491882717237e-5,
    -0.18853689849165182826902891938910e-5,
    0.37494319356894735406964042190531e-6,
    -0.76823455870552639273733465680556e-7,
    0.16143270567198777552956300060868e-7,
    -0.34668022114907354566309060226027e-8,
    0.75875420919036277572889747054114e-9,
    -0.16886433329881412573514526636703e-9,
    0.38145706749552265682804250927272e-10,
    -0.87330266324446292706851718272334e-11,
    0.20236728645867960961794311064330e-11,
    -0.47413283039555834655210340820160e-12,
    0.11221172048389864324731799928920e-12,
    -0.26804225434840309912826809093395e-13,
    0.64578514417716530343580369067212e-14,
    -0.15682760501666478830305702849194e-14,
    0.38367865399315404861821516441408e-15,
    -0.94517173027579130478871048932556e-16,
    0.23434812288949573293896666439133e-16,
    -0.58458661580214714576123194419882e-17,
    0.14666229867947778605873617419195e-17,
    -0.36993923476444472706592538274474e-18,
    0.93790159936721242136014291817813e-19,
    -0.23893673221937873136308224087381e-19,
    0.61150624629497608051934223837866e-20,
    -0.15718585327554025507719853288106e-20,
    0.40572387285585397769519294491306e-21,
    -0.10514026554738034990566367122773e-21,
    0.27349664930638667785806003131733e-22,
    -0.71401604080205796099355574271999e-23,
    0.18705552432235079986756924211199e-23,
    -0.49167468166870480520478020949333e-24,
    0.12964988119684031730916087125333e-24,
    -0.34292515688362864461623940437333e-25,
    0.90972241643887034329104820906666e-26,
    -0.24202112314316856489934847999999e-26,
    0.64563612934639510757670475093333e-27,
    -0.17269132735340541122315987626666e-27,
    0.46308611659151500715194231466666e-28,
    -0.12448703637214131241755170133333e-28,
    0.33544574090520678532907007999999e-29,
    -0.90598868521070774437543935999999e-30,
    0.24524147051474238587273216000000e-30,
    -0.66528178733552062817107967999999e-31,
];
const AE14CS: [f64; 64] = [
    -0.1892918000753016825495679942820e+0,
    -0.8648117855259871489968817056824e-1,
    0.7224101543746594747021514839184e-2,
    -0.8097559457557386197159655610181e-3,
    0.1099913443266138867179251157002e-3,
    -0.1717332998937767371495358814487e-4,
    0.2985627514479283322825342495003e-5,
    -0.5659649145771930056560167267155e-6,
    0.1152680839714140019226583501663e-6,
    -0.2495030440269338228842128765065e-7,
    0.5692324201833754367039370368140e-8,
    -0.1359957664805600338490030939176e-8,
    0.3384662888760884590184512925859e-9,
    -0.8737853904474681952350849316580e-10,
    0.2331588663222659718612613400470e-10,
    -0.6411481049213785969753165196326e-11,
    0.1812246980204816433384359484682e-11,
    -0.5253831761558460688819403840466e-12,
    0.1559218272591925698855028609825e-12,
    -0.4729168297080398718476429369466e-13,
    0.1463761864393243502076199493808e-13,
    -0.4617388988712924102232173623604e-14,
    0.1482710348289369323789239660371e-14,
    -0.4841672496239229146973165734417e-15,
    0.1606215575700290408116571966188e-15,
    -0.5408917538957170947895023784252e-16,
    0.1847470159346897881370231402310e-16,
    -0.6395830792759094470500610425050e-17,
    0.2242780721699759457250233276170e-17,
    -0.7961369173983947552744555308646e-18,
    0.2859308111540197459808619929272e-18,
    -0.1038450244701137145900697137446e-18,
    0.3812040607097975780866841008319e-19,
    -0.1413795417717200768717562723696e-19,
    0.5295367865182740958305442594815e-20,
    -0.2002264245026825902137211131439e-20,
    0.7640262751275196014736848610918e-21,
    -0.2941119006868787883311263523362e-21,
    0.1141823539078927193037691483586e-21,
    -0.4469308475955298425247020718489e-22,
    0.1763262410571750770630491408520e-22,
    -0.7009968187925902356351518262340e-23,
    0.2807573556558378922287757507515e-23,
    -0.1132560944981086432141888891562e-23,
    0.4600574684375017946156764233727e-24,
    -0.1881448598976133459864609148108e-24,
    0.7744916111507730845444328478037e-25,
    -0.3208512760585368926702703826261e-25,
    0.1337445542910839760619930421384e-25,
    -0.5608671881802217048894771735210e-26,
    0.2365839716528537483710069473279e-26,
    -0.1003656195025305334065834526856e-26,
    0.4281490878094161131286642556927e-27,
    -0.1836345261815318199691326958250e-27,
    0.7917798231349540000097468678144e-28,
    -0.3431542358742220361025015775231e-28,
    0.1494705493897103237475066008917e-28,
    -0.6542620279865705439739042420053e-29,
    0.2877581395199171114340487353685e-29,
    -0.1271557211796024711027981200042e-29,
    0.5644615555648722522388044622506e-30,
    -0.2516994994284095106080616830293e-30,
    0.1127259818927510206370368804181e-30,
    -0.5069814875800460855562584719360e-31,
];
const ALGMCS: [f64; 15] = [
    0.1666389480451863247205729650822e+0,
    -0.1384948176067563840732986059135e-4,
    0.9810825646924729426157171547487e-8,
    -0.1809129475572494194263306266719e-10,
    0.6221098041892605227126015543416e-13,
    -0.3399615005417721944303330599666e-15,
    0.2683181998482698748957538846666e-17,
    -0.2868042435334643284144622399999e-19,
    0.3962837061046434803679306666666e-21,
    -0.6831888753985766870111999999999e-23,
    0.1429227355942498147573333333333e-24,
    -0.3547598158101070547199999999999e-26,
    0.1025680058010470912000000000000e-27,
    -0.3401102254316748799999999999999e-29,
    0.1276642195630062933333333333333e-30,
];
const GAMCS: [f64; 42] = [
    0.8571195590989331421920062399942e-2,
    0.4415381324841006757191315771652e-2,
    0.5685043681599363378632664588789e-1,
    -0.4219835396418560501012500186624e-2,
    0.1326808181212460220584006796352e-2,
    -0.1893024529798880432523947023886e-3,
    0.3606925327441245256578082217225e-4,
    -0.6056761904460864218485548290365e-5,
    0.1055829546302283344731823509093e-5,
    -0.1811967365542384048291855891166e-6,
    0.3117724964715322277790254593169e-7,
    -0.5354219639019687140874081024347e-8,
    0.9193275519859588946887786825940e-9,
    -0.1577941280288339761767423273953e-9,
    0.2707980622934954543266540433089e-10,
    -0.4646818653825730144081661058933e-11,
    0.7973350192007419656460767175359e-12,
    -0.1368078209830916025799499172309e-12,
    0.2347319486563800657233471771688e-13,
    -0.4027432614949066932766570534699e-14,
    0.6910051747372100912138336975257e-15,
    -0.1185584500221992907052387126192e-15,
    0.2034148542496373955201026051932e-16,
    -0.3490054341717405849274012949108e-17,
    0.5987993856485305567135051066026e-18,
    -0.1027378057872228074490069778431e-18,
    0.1762702816060529824942759660748e-19,
    -0.3024320653735306260958772112042e-20,
    0.5188914660218397839717833550506e-21,
    -0.8902770842456576692449251601066e-22,
    0.1527474068493342602274596891306e-22,
    -0.2620731256187362900257328332799e-23,
    0.4496464047830538670331046570666e-24,
    -0.7714712731336877911703901525333e-25,
    0.1323635453126044036486572714666e-25,
    -0.2270999412942928816702313813333e-26,
    0.3896418998003991449320816639999e-27,
    -0.6685198115125953327792127999999e-28,
    0.1146998663140024384347613866666e-28,
    -0.1967938586345134677295103999999e-29,
    0.3376448816585338090334890666666e-30,
    -0.5793070335782135784625493333333e-31,
];
