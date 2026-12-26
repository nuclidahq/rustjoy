//! Port of VIRGIN (PREPRO 2026-1): uncollided (virgin) flux and reaction
//! rates through layers of material, from linearized ENDF/B cross
//! sections. Input `VIRGIN.INP`, listing `VIRGIN.LST`, PLOTTAB output
//! `PLOTTAB.CUR`.
//!
//! Arrays are 1-based as in the Fortran (element 0 is not used).
//!
//! The Fortran keeps one page of each table in core and the rest on
//! scratch files. Here each table is kept whole in core: the values are
//! the same. The program always stops after the first case (the Fortran
//! calls ENDIT after it), so the values carried to a next case keep their
//! start values.

use crate::ffmt;
use crate::prustpro::endfio::{fint, in9, out9, Endf};
use crate::prustpro::fio::{self, Rd, L};
use crate::prustpro::groupie::grope;

const MAXPOINT: usize = 120000;
const MAXGROUP: usize = 30000;

const ANSWER: [&str; 2] = [" No ", " Yes"];
const HOLCOM: [&str; 8] = [
    "Uniform - Total             ",
    "Uniform - Total + Reaction  ",
    "Total + Linear Reaction     ",
    "Linear (Total + Reaction)   ",
    "Total + Square Reaction     ",
    "Square (Total + Reaction)   ",
    "Total + Cubic Reaction      ",
    "Cubic (Total + Reaction)    ",
];
const HOLWAY: [&str; 3] = ["(0 to Thickness)", "(Thickness to 0)", "                "];
const OPOUT: [&str; 7] = [
    "None                    ",
    "Incident Spectrum       ",
    "Transmitted Spectrum    ",
    "Incident Reactions      ",
    "Transmitted Reactions   ",
    "Total Cross Sections    ",
    "Reaction Cross Sections ",
];
const HOLGRP: [&str; 22] = [
    " (TART)             ",
    " (ORNL)             ",
    " (ORNL)             ",
    " (ORNL)             ",
    " (SAND-II)          ",
    " (SAND-II)          ",
    " (WIMS)             ",
    " (GAM-I)            ",
    " (GAM-II)           ",
    " (MUFT)             ",
    " (ABBN)             ",
    " (TART)             ",
    " (TART)             ",
    " (SAND-II)          ",
    " (SAND-II)          ",
    " (TART)             ",
    " (SAND-II)          ",
    " (SAND-II)          ",
    " (SAND-II)          ",
    " (UKAEA)            ",
    " (Read from Input)  ",
    " (ERROR)            ",
];
const HOLTHICK: [&str; 2] = ["                    ", " (ERROR)            "];
const HOLSP: [&str; 8] = [
    " (Last Case Incident)   ",
    " (Constant)             ",
    " (1/E)                  ",
    " (Blackbody-Photons)    ",
    " (Blackbody-Energy)     ",
    " (Last Case Transmitted)",
    " (Read From Input)      ",
    " (ERROR)                ",
];

fn dash72() -> String {
    format!(" {}", "-".repeat(72))
}

struct Virgin {
    io: Endf,
    iplot: i32,
    istat1: i32,
    istat2: i32,
    namein: Vec<u8>,
    // /ENDFB/
    izatot: i32,
    mttot: i32,
    denset: f64,
    izarac: i32,
    mtract: i32,
    denser: f64,
    // /TALLY/
    thickl: f64,
    nthick: usize,
    // /REALLY/
    xstart: [f64; 4],
    xfin: [f64; 4],
    ystart: [f64; 4],
    yfin: [f64; 4],
    iptab: [usize; 4],
    nptab: [usize; 4],
    // /GPPAGE/
    ngroup: usize,
    ngpp1: usize,
    ngrlow: usize,
    ngrhi: usize,
    // /GROUPY/
    eglow: f64,
    eghigh: f64,
    egp2: f64,
    // /LIMITS/
    emin: [f64; 4],
    emax: [f64; 4],
    splow: f64,
    // /CONJOB/ CTAB(5,3) as ctab[k][j]
    ctab: [[f64; 4]; 6],
    npage: usize,
    // /TITLES/: two lines of 72 characters
    title: [u8; 144],
    // /OUTIT/
    imout: [i32; 5],
    imopen: i32,
    // /NORMS/
    ynorm: [f64; 4],
    fluxnr: f64,
    spnorm: f64,
    imflat: i32,
    // /TRANST/
    espmax: f64,
    ntran: usize,
    // /LAST1/
    lzatot: i32,
    lzarac: i32,
    lttot: i32,
    ltract: i32,
    // /SPACE/
    xlast: f64,
    xnow: f64,
    ylast: [f64; 4],
    ynow: [f64; 4],
    // /FIELDC/
    fieldx: [[u8; 11]; 13],
    // /NBTINT/
    nbt: [i32; 101],
    int: [i32; 101],
    // blank COMMON
    xtab: [Vec<f64>; 4],
    ytab: [Vec<f64>; 4],
    etran: Vec<f64>,
    stran: Vec<f64>,
    flux: Vec<f64>,
    react: Vec<f64>,
    wttp: Vec<f64>,
    wtti: Vec<f64>,
    wtrp: Vec<f64>,
    wrtp: Vec<f64>,
    wrti: Vec<f64>,
    wrrp: Vec<f64>,
    dentab: Vec<f64>,
    thicki: Vec<f64>,
    fluxint: Vec<f64>,
    reactint: Vec<f64>,
    avxcint: Vec<f64>,
    egroup: Vec<f64>,
}

impl Virgin {
    fn new() -> Virgin {
        let g = || vec![0.0; MAXGROUP + 2];
        Virgin {
            io: Endf::new("VIRGIN"),
            iplot: 16,
            istat1: 0,
            istat2: 0,
            namein: vec![b' '; 72],
            izatot: 0,
            mttot: 0,
            denset: 0.0,
            izarac: 0,
            mtract: 0,
            denser: 0.0,
            thickl: 0.0,
            nthick: 0,
            xstart: [0.0; 4],
            xfin: [0.0; 4],
            ystart: [0.0; 4],
            yfin: [0.0; 4],
            iptab: [0; 4],
            nptab: [0; 4],
            ngroup: 0,
            ngpp1: 0,
            ngrlow: 0,
            ngrhi: 0,
            eglow: 0.0,
            eghigh: 0.0,
            egp2: 0.0,
            emin: [0.0; 4],
            emax: [0.0; 4],
            splow: 0.0,
            ctab: [[0.0; 4]; 6],
            npage: MAXPOINT,
            title: [b' '; 144],
            imout: [0; 5],
            imopen: 0,
            ynorm: [0.0; 4],
            fluxnr: 0.0,
            spnorm: 0.0,
            imflat: 0,
            espmax: 0.0,
            ntran: 0,
            lzatot: 0,
            lzarac: 0,
            lttot: 0,
            ltract: 0,
            xlast: 0.0,
            xnow: 0.0,
            ylast: [0.0; 4],
            ynow: [0.0; 4],
            fieldx: [[b' '; 11]; 13],
            nbt: [0; 101],
            int: [0; 101],
            xtab: [vec![], vec![], vec![], vec![0.0; MAXGROUP + 2]],
            ytab: [vec![], vec![], vec![], vec![0.0; MAXGROUP + 2]],
            etran: vec![0.0; MAXPOINT + 2],
            stran: vec![0.0; MAXPOINT + 2],
            flux: g(),
            react: g(),
            wttp: g(),
            wtti: g(),
            wtrp: g(),
            wrtp: g(),
            wrti: g(),
            wrrp: g(),
            dentab: g(),
            thicki: g(),
            fluxint: g(),
            reactint: g(),
            avxcint: g(),
            egroup: vec![0.0; MAXGROUP + 3],
        }
    }

    fn both<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io.both(s);
    }

    /// The fields FIELDX(.,a..=b) as one string of bytes.
    fn fx(&self, a: usize, b: usize) -> Vec<u8> {
        let mut v = Vec::new();
        for k in a..=b {
            v.extend_from_slice(&self.fieldx[k]);
        }
        v
    }

    fn o9(&mut self, x: f64, k: usize) {
        out9(x, &mut self.fieldx[k]);
    }

    fn plot<S: AsRef<[u8]>>(&mut self, s: S) {
        let u = self.iplot;
        self.io.u.write(u, s);
    }

    // ------------------------------------------------------------------
    // FILIO1 / FILIO2

    fn filio1(&mut self) {
        self.io.inp = 2;
        self.io.outp = 3;
        self.io.itape = 10;
        self.io.otape = 20;
        self.iplot = 16;
        self.io.u.open(3, "VIRGIN.LST");
        self.io.u.open(16, "PLOTTAB.CUR");
        for u in 11..=15 {
            self.io.u.open_scratch(u);
        }
        self.istat1 = if self.io.u.open_old(2, "VIRGIN.INP") { 0 } else { 1 };
    }

    fn filio2(&mut self) {
        let n = String::from_utf8_lossy(&self.namein).trim_end().to_string();
        self.istat2 = if self.io.u.open_old(10, &n) { 0 } else { 1 };
    }

    // ------------------------------------------------------------------
    // Main program

    fn main(&mut self) -> ! {
        let hdr = format!(
            "\n\n\n {e}\n UNCOLLIDED (I.E. VIRGIN) FLUX AND REACTION CALCULATION (VIRGIN 2026-1)\n {e}",
            e = "=".repeat(72)
        );
        self.io.timer();
        self.filio1();
        self.both(&hdr);
        if self.istat1 == 1 {
            self.both("\n\n ERROR - Opening VIRGIN.INP input parameter file\n\n");
            self.io.enderror();
        }
        self.npage = MAXPOINT;
        self.lzatot = 0;
        self.lzarac = 0;
        self.lttot = 0;
        self.ltract = 0;
        // factorials for the exponential expansions
        let mut factn = [0.0f64; 12];
        factn[1] = 1.0;
        let mut fmult = factn[1];
        for n in 2..=11 {
            fmult += factn[1];
            factn[n] = fmult * factn[n - 1];
        }
        let c = &mut self.ctab;
        c[1][1] = 2.0;
        c[2][1] = 2.0 / factn[3];
        c[3][1] = 2.0 / factn[5];
        c[4][1] = 2.0 / factn[7];
        c[5][1] = 2.0 / factn[9];
        c[1][2] = 4.0 / factn[3];
        c[2][2] = 8.0 / factn[5];
        c[3][2] = 12.0 / factn[7];
        c[4][2] = 16.0 / factn[9];
        c[5][2] = 20.0 / factn[11];
        c[1][3] = 4.0 / factn[3];
        c[2][3] = 24.0 / factn[5];
        c[3][3] = 60.0 / factn[7];
        c[4][3] = 112.0 / factn[9];
        c[5][3] = 180.0 / factn[11];
        self.imopen = 0;
        self.ngroup = 0;
        self.nthick = 0;
        self.thickl = 0.0;
        for i in 1..=3 {
            self.nptab[i] = 0;
        }
        // ENDF/B data filename
        let u = self.io.inp;
        let Rd::Line(l) = self.io.u.read(u) else { self.io.enderror() };
        self.namein = fio::rd_a(&l, 0, 72);
        if self.namein.iter().all(|&c| c == b' ') {
            self.namein = fio::rd_a(b"ENDFB.IN", 0, 72);
        }
        let s = L::new().s(" ENDF/B INPUT DATA FILENAMES\n ").b(&self.namein).s("\n").s(&dash72());
        self.both(s);
        self.filio2();
        if self.istat2 == 1 {
            let s = L::new().s("\n\n ERROR - Opening ENDF/B data file\n ").b(&self.namein).s("\n\n");
            self.both(s);
            self.io.enderror();
        }
        // (the last filename is always blank in the first case)
        self.lzatot = 0;
        self.lzarac = 0;
        self.lttot = 0;
        self.ltract = 0;
        // label 70
        self.ynorm = [0.0, 1.0, 1.0, 1.0];
        for k in 0..2 {
            let Rd::Line(l) = self.io.u.read(u) else { self.io.enderror() };
            self.title[72 * k..72 * k + 72].copy_from_slice(&fio::rd_a(&l, 0, 72));
        }
        let s = L::new()
            .s(" PROBLEM TITLE\n")
            .s(&dash72())
            .s("\n ")
            .b(&self.title[..72])
            .s("\n ")
            .b(&self.title[72..])
            .s("\n")
            .s(&dash72());
        self.both(s);
        // READ 90: I6,I5,11A1,I6,I5,11A1,I6,2I5,1X,4I1
        let l = fio::pad(self.io.u.read_req(u), 80);
        let ui = u;
        self.izatot = fio::rd_i(&l, 0, 6, ui);
        self.mttot = fio::rd_i(&l, 6, 5, ui);
        self.fieldx[1].copy_from_slice(&l[11..22]);
        self.izarac = fio::rd_i(&l, 22, 6, ui);
        self.mtract = fio::rd_i(&l, 28, 5, ui);
        self.fieldx[2].copy_from_slice(&l[33..44]);
        let nthin = fio::rd_i(&l, 44, 6, ui);
        let ngrin = fio::rd_i(&l, 50, 5, ui);
        let nptsp = fio::rd_i(&l, 55, 5, ui);
        for k in 1..=4 {
            self.imout[k] = fio::rd_i(&l, 60 + k, 1, ui);
        }
        self.denset = in9(&self.fieldx[1]);
        self.denser = in9(&self.fieldx[2]);
        // READ 100: 33A1,I11
        let l = fio::pad(self.io.u.read_req(u), 80);
        for k in 1..=3 {
            self.fieldx[k].copy_from_slice(&l[11 * (k - 1)..11 * k]);
        }
        self.imflat = fio::rd_i(&l, 33, 11, ui);
        let tempk = in9(&self.fieldx[1]);
        self.fluxnr = in9(&self.fieldx[2]);
        self.spnorm = in9(&self.fieldx[3]);
        if self.mtract < 0 {
            self.mtract = 0;
        }
        // type of group structure
        let mut ingrp = 22usize;
        if ngrin > 0 {
            ingrp = 21;
        }
        if (-19..=0).contains(&ngrin) {
            ingrp = (1 - ngrin) as usize;
        }
        let mut holgri = [0i32; 23];
        let hg = [175, 50, 126, 171, 620, 640, 69, 68, 99, 54, 28, 616, 700, 665, 685, 666, 725, 755, 765, 1102];
        holgri[1..=20].copy_from_slice(&hg);
        holgri[21] = ngrin;
        holgri[22] = ngrin;
        // type of weighting spectrum
        let mut insp = 8usize;
        if (-5..=0).contains(&nptsp) {
            insp = (1 - nptsp) as usize;
        }
        if nptsp >= 2 {
            insp = 7;
        }
        let holspa = [0, self.nptab[3] as i32, 2, 2000, 2000, 2000, self.ntran as i32, nptsp, nptsp];
        if self.fluxnr <= 0.0 {
            self.fluxnr = 1.0;
        }
        if self.spnorm <= 0.0 {
            self.spnorm = 1.0;
        }
        self.splow = 1.0e-20 / self.spnorm;
        let ia = self.imflat.wrapping_abs();
        if ia < 0 || ia > 7 {
            self.imflat = 0;
        }
        let mut kout = [""; 4];
        for i in 1..=3 {
            if self.imout[i] != 0 {
                self.imout[i] = 1;
            }
            kout[i] = ANSWER[self.imout[i] as usize];
        }
        if self.imout[4] < 0 || self.imout[4] > 6 {
            self.imout[4] = 0;
        }
        // list the input parameters
        let kthick = if nthin <= 0 { self.nthick as i32 } else { nthin };
        let mthick = if nthin <= 0 { 2 } else { 1 };
        let (a, b) = (self.denset, self.denser);
        self.o9(a, 1);
        self.o9(b, 2);
        let s = L::new()
            .s(" INTERPRETATION OF INPUT PARAMETERS\n")
            .s(&dash72())
            .s(&format!("\n TOTAL ZA/MT/DENSITY-----{}/{}/", ffmt::i(self.izatot, 6), ffmt::i(self.mttot, 4)))
            .b(&self.fieldx[1])
            .s(&format!("\n REACTION ZA/MT/DENSITY--{}/{}/", ffmt::i(self.izarac, 6), ffmt::i(self.mtract, 4)))
            .b(&self.fieldx[2])
            .s(&format!("\n THICKNESSES-------------{}{}", ffmt::i(kthick, 11), HOLTHICK[mthick - 1]))
            .s(&format!("\n TALLY GROUPS------------{}{}", ffmt::i(holgri[ingrp], 11), HOLGRP[ingrp - 1]))
            .s(&format!("\n SPECTRUM POINTS---------{}{}", ffmt::i(holspa[insp], 11), HOLSP[insp - 1]));
        self.both(s);
        let s = format!(
            " OUTPUT FLUX-------------{}\n OUTPUT REACTIONS--------{}\n OUTPUT CROSS SECTIONS---{}",
            kout[1], kout[2], kout[3]
        );
        self.both(s);
        let s = format!(" ENERGY DEPENDENT OUTPUT- {}", OPOUT[self.imout[4] as usize]);
        self.both(s);
        if nptsp == -3 || nptsp == -4 {
            self.o9(tempk, 1);
            let s = L::new().s(" BLACKBODY TEMPERATURE---").b(&self.fieldx[1]).s(" eV");
            self.both(s);
            if tempk <= 0.0 {
                insp = 8;
            }
        }
        // label 120
        let (a, b) = (self.fluxnr, self.spnorm);
        self.o9(a, 1);
        self.o9(b, 2);
        let s = L::new()
            .s(" FLUX NORMALIZATION------")
            .b(&self.fieldx[1])
            .s("\n REACTION NORMALIZATION--")
            .b(&self.fieldx[2]);
        self.both(s);
        let ii = self.imflat.wrapping_abs() as usize + 1;
        let iii = if self.imflat > 0 {
            1
        } else if self.imflat < 0 {
            2
        } else {
            3
        };
        let s = format!(" COMPOSITION------------- {} {}", HOLCOM[ii - 1], HOLWAY[iii - 1]);
        self.both(s);
        // all input parameters acceptable?
        let mg = MAXGROUP as i32;
        if !(self.izatot > 0
            && self.mttot >= 0
            && ngrin >= -19
            && ngrin <= mg
            && insp != 8
            && nthin >= 0
            && nthin <= mg
            && self.denset > 0.0)
        {
            let d = dash72();
            let s = format!(
                "{d}\n ERROR IN INPUT PARAMETERS...CHECK THE FOLLOWING\n{d}\n TOTAL ZA AND MT--------- MUST BE GREATER THAN ZERO\n \
                 TOTAL DENSITY----------- MUST BE POSITIVE         \n THICKNESSES------------- MUST BE 1 TO {}\n \
                 TALLY GROUPS------------ MUST BE -19 TO {}\n SPECTRUM POINTS--------- MUST BE GREATER THAN -6  \n \
                 BLACKBODY TEMPERATURE--- MUST BE POSITIVE         \n{d}\n EXECUTION TERMINATED",
                ffmt::i(mg, 6),
                ffmt::i(mg, 6)
            );
            self.both(s);
            self.io.enderror();
        }
        // label 140: thicknesses
        if nthin <= 0 {
            if self.nthick == 0 {
                self.both(" NO PRECEDING CASE DEFINING NUMBER OF THICKNESSES\n EXECUTION TERMINATED");
                self.io.enderror();
            }
        } else {
            self.nthick = nthin as usize;
            let n = self.nthick;
            self.io.listiv(u, &mut self.thicki[1..], n);
            let d = dash72();
            self.both(format!("{d}\n THICKNESSES (CM)\n{d}"));
            let mut ierr = 0;
            let mut goof6 = ["          "; 7];
            let mut i1 = 1;
            while i1 <= n {
                let i2 = (i1 + 5).min(n);
                let mut ii = 0;
                let mut kerr = 0;
                for k in i1..=i2 {
                    ii += 1;
                    let t = self.thicki[k];
                    self.o9(t, ii);
                    if k != 1 && !(self.thicki[k] > self.thicki[k - 1]) {
                        kerr = 1;
                        goof6[ii] = "**ERROR***";
                    } else {
                        goof6[ii] = "          ";
                    }
                }
                let s = self.fx(1, ii);
                self.both(s);
                if kerr > 0 {
                    ierr = 1;
                    let mut s = String::new();
                    for k in 1..=ii {
                        s.push(' ');
                        s.push_str(goof6[k]);
                    }
                    self.both(s);
                }
                i1 += 6;
            }
            if ierr > 0 {
                let d = dash72();
                self.both(format!("{d}\n ERROR = THICKNESSES ARE NOT IN ASCENDING ORDER. EXECUTION TERMINATED\n{d}"));
                self.io.enderror();
            }
        }
        // label 190: group structure
        if ngrin <= 0 {
            self.ngroup = grope(&mut self.egroup, -ngrin);
        } else {
            self.ngroup = ngrin as usize;
            self.gropin();
        }
        self.ngpp1 = self.ngroup + 1;
        // weighting spectrum
        let xlow = 0.999 * self.egroup[1];
        let xhigh = 1.001 * self.egroup[self.ngpp1];
        if nptsp != -5 {
            self.thickl = 0.0;
            self.imopen = 0;
        }
        if nptsp > 0 {
            // label 290
            self.nptab[3] = nptsp as usize;
            let ti = self.io.inp;
            self.pagin3(ti, 3, 1.0);
        } else {
            let bi = (1 - nptsp) as usize;
            let mut l270 = true;
            match bi {
                1 => l270 = false,
                2 => {
                    self.nptab[3] = 2;
                    let (x, y) = (&mut self.xtab[3], &mut self.ytab[3]);
                    x[1] = xlow;
                    x[2] = xhigh;
                    y[1] = 1.0 / (xhigh - xlow);
                    y[2] = y[1];
                }
                3 => {
                    self.nptab[3] = MAXGROUP;
                    overe(&mut self.xtab[3], &mut self.ytab[3], MAXGROUP, xlow, xhigh);
                }
                4 | 5 => {
                    let mut n = MAXGROUP;
                    bbody(tempk, &mut self.xtab[3], &mut self.ytab[3], &mut n, xlow, xhigh, bi as i32 - 3);
                    self.nptab[3] = n;
                }
                _ => {
                    self.transi();
                    l270 = false;
                }
            }
            if l270 {
                let ii = self.nptab[3];
                self.emin[3] = self.xtab[3][1];
                self.emax[3] = self.xtab[3][ii];
            }
        }
        // label 300
        let (eg1, egn) = (self.egroup[1], self.egroup[self.ngpp1]);
        if !(self.emin[3] <= eg1 && self.emax[3] >= egn) {
            let (a, b) = (self.emin[3], self.emax[3]);
            self.o9(a, 1);
            self.o9(b, 2);
            self.o9(eg1, 3);
            self.o9(egn, 4);
            let s = L::new()
                .s(&dash72())
                .s("\n WARNING...SPECTRUM ENERGY RANGE  ")
                .b(&self.fieldx[1])
                .s(" TO ")
                .b(&self.fieldx[2])
                .s(" eV\n DOES NOT SPAN ENERGY GROUP RANGE ")
                .b(&self.fieldx[3])
                .s(" TO ")
                .b(&self.fieldx[4])
                .s(" eV\n WILL TRUNCATE RANGE OF CALCULATION TO OVERLAPPING ENERGY RANGE");
            self.both(s);
        }
        // label 310
        let (a, b) = (self.emin[3], self.emax[3]);
        self.o9(eg1, 1);
        self.o9(egn, 2);
        self.o9(a, 3);
        self.o9(b, 4);
        let d = dash72();
        let s = L::new()
            .s(&format!("{d}\n SUMMARY OF DATA USED\n{d}\n TYPE                        POINTS ENERGY RANGE\n{d}\n"))
            .s(&format!(" GROUPS------------------{}", ffmt::i(self.ngroup as i32, 10)))
            .b(&self.fieldx[1])
            .s(" TO ")
            .b(&self.fieldx[2])
            .s(" eV\n")
            .s(&format!(" SPECTRUM----------------{}", ffmt::i(self.nptab[3] as i32, 10)))
            .b(&self.fieldx[3])
            .s(" TO ")
            .b(&self.fieldx[4])
            .s(" eV");
        self.both(s);
        self.io.maxie0();
        self.getza();
        self.nohits();
        self.io.maxie3(1);
        self.io.maxie4(1);
        self.io.endit();
    }

    // ------------------------------------------------------------------
    // GETZA

    fn tot_line(&self, n: usize) -> L {
        L::new()
            .s(&format!(" TOTAL-------------------{}", ffmt::i(n as i32, 10)))
            .b(&self.fieldx[1])
            .s(" TO ")
            .b(&self.fieldx[2])
            .s(" eV")
    }

    fn rea_line(&self, n: usize) -> L {
        L::new()
            .s(&format!(" REACTION----------------{}", ffmt::i(n as i32, 10)))
            .b(&self.fieldx[1])
            .s(" TO ")
            .b(&self.fieldx[2])
            .s(" eV\n")
            .s(&dash72())
    }

    fn getza(&mut self) {
        if self.izatot == self.lzatot
            && self.izarac == self.lzarac
            && self.mttot == self.lttot
            && self.mtract == self.ltract
        {
            let (a, b) = (self.emin[1], self.emax[1]);
            self.o9(a, 1);
            self.o9(b, 2);
            let s = self.tot_line(self.nptab[1]);
            self.both(s);
            if self.mtract <= 0 {
                self.both(dash72());
                return;
            }
            let (a, b) = (self.emin[2], self.emax[2]);
            self.o9(a, 1);
            self.o9(b, 2);
            let s = self.rea_line(self.nptab[2]);
            self.both(s);
            return;
        }
        // label 20
        self.lzatot = self.izatot;
        self.lzarac = self.izarac;
        self.lttot = self.mttot;
        self.ltract = self.mtract;
        self.nptab[1] = 0;
        self.nptab[2] = 0;
        let t = self.io.itape;
        self.io.u.rewind(t);
        self.io.skip1();
        #[derive(Clone, Copy)]
        enum S {
            L30,
            L50,
            L70,
            L80,
            L90,
        }
        let mut st = S::L30;
        let mut iza = 0;
        let mut awrin = 0.0;
        loop {
            match st {
                S::L30 => {
                    self.io.conti();
                    let h = self.io.h;
                    if h.mt > 0 {
                        // label 40
                        awrin = h.c2;
                        iza = fint(h.c1);
                        if iza == self.izatot || iza == self.izarac {
                            st = S::L50;
                        } else {
                            self.io.skipm();
                        }
                    } else if h.mat < 0 {
                        // label 160
                        let s = format!(" CANNOT LOCATE ZA={}", ffmt::i(self.izatot, 6));
                        self.both(s);
                        self.io.enderror();
                    }
                }
                S::L50 => {
                    let mf = self.io.h.mf;
                    if mf == 3 || mf == 23 {
                        st = S::L80;
                    } else if mf > 23 {
                        self.no_xs();
                    } else {
                        self.io.skipf();
                        st = S::L70;
                    }
                }
                S::L70 => {
                    self.io.conti();
                    let h = self.io.h;
                    if h.mt > 0 {
                        st = S::L50;
                    } else if h.mat <= 0 {
                        self.no_xs();
                    }
                }
                S::L80 => {
                    let mt = self.io.h.mt;
                    let index = if iza == self.izatot && mt == self.mttot {
                        1
                    } else if iza == self.izarac && mt == self.mtract {
                        2
                    } else {
                        self.io.skips();
                        st = S::L90;
                        continue;
                    };
                    // labels 100-120
                    // black_box: LLVM must not do the division before the
                    // ZA is found (AWR = 0 sets the divide-by-zero flag)
                    let awr = std::hint::black_box(1.008665 * awrin);
                    let factm = 0.6022 / awr;
                    let (_c1, _c2, _l1, _l2, n1, n2) = self.io.cardi_ld();
                    self.io.terpi(&mut self.nbt[1..], &mut self.int[1..], n1.max(0) as usize);
                    self.io.terptest(&self.nbt[1..], &self.int[1..], n1, n2, 3);
                    self.nptab[index] = n2.max(0) as usize;
                    let ti = self.io.itape;
                    self.pagin3(ti, index, factm);
                    let h = self.io.h;
                    self.io.maxie1(h.mat, h.mf, h.mt);
                    let em = self.emax[index];
                    self.io.maxie2(em, 1.0);
                    let (a, b) = (self.emin[index], self.emax[index]);
                    self.o9(a, 1);
                    self.o9(b, 2);
                    let s = if index == 1 { self.tot_line(n2 as usize) } else { self.rea_line(n2 as usize) };
                    self.both(s);
                    if self.nptab[1] == 0 {
                        st = S::L30;
                        continue;
                    }
                    if self.nptab[2] > 0 {
                        return;
                    }
                    if self.mtract <= 0 {
                        // label 140
                        self.both(dash72());
                        return;
                    }
                    if self.izatot == self.izarac && self.mttot == self.mtract {
                        // label 130
                        self.nptab[2] = self.nptab[1];
                        self.emin[2] = self.emin[1];
                        self.emax[2] = self.emax[1];
                        let (a, b) = (self.emin[2], self.emax[2]);
                        self.o9(a, 1);
                        self.o9(b, 2);
                        let s = self.rea_line(self.nptab[2]);
                        self.both(s);
                        return;
                    }
                    st = S::L30;
                }
                S::L90 => {
                    self.io.conti();
                    let h = self.io.h;
                    if h.mt > 0 {
                        st = S::L80;
                    } else if h.mf <= 0 {
                        self.no_xs();
                    }
                }
            }
        }
    }

    /// GETZA label 170.
    fn no_xs(&mut self) -> ! {
        let s = format!(" CANNOT LOCATE CROSS SECTIONS OF ZA={}", ffmt::i(self.izatot, 6));
        self.both(s);
        self.io.enderror();
    }

    // ------------------------------------------------------------------
    // MYDENS

    fn mydens(&mut self) {
        let myway = self.imflat.wrapping_abs() + 1;
        let n = self.nthick;
        let (dt, dr) = (self.denset, self.denser);
        let neg = self.imflat < 0;
        if myway == 1 {
            for i in 1..=n {
                let x = self.thicki[i];
                self.wttp[i] = dt;
                self.wtti[i] = x * dt;
                self.wtrp[i] = 0.0;
                self.wrtp[i] = 0.0;
                self.wrti[i] = 0.0;
                self.wrrp[i] = dr;
                self.dentab[i] = dt;
            }
            return;
        }
        for i in 1..=n {
            let x = self.thicki[i];
            match myway {
                2 => {
                    self.wttp[i] = dt;
                    self.wtti[i] = x * dt;
                    self.wrtp[i] = dr;
                    self.wrti[i] = x * dr;
                }
                3 => {
                    let xp = x / self.thicki[n];
                    self.wttp[i] = dt;
                    self.wtti[i] = x * dt;
                    if !neg {
                        self.wrtp[i] = 2.0 * xp * dr;
                        self.wrti[i] = xp * x * dr;
                    } else {
                        self.wrtp[i] = (2.0 - 2.0 * xp) * dr;
                        self.wrti[i] = (2.0 - xp) * x * dr;
                    }
                }
                4 => {
                    let xp = x / self.thicki[n];
                    if !neg {
                        self.wttp[i] = (2.0 - 2.0 * xp) * dt;
                        self.wtti[i] = (2.0 - xp) * x * dt;
                        self.wrtp[i] = 2.0 * xp * dr;
                        self.wrti[i] = xp * x * dr;
                    } else {
                        self.wrtp[i] = (2.0 - 2.0 * xp) * dr;
                        self.wrti[i] = (2.0 - xp) * x * dr;
                        self.wttp[i] = 2.0 * xp * dt;
                        self.wtti[i] = xp * x * dt;
                    }
                }
                5 => {
                    let xp = x / self.thicki[n];
                    let xp2 = xp * xp;
                    self.wttp[i] = dt;
                    self.wtti[i] = x * dt;
                    if !neg {
                        self.wrtp[i] = 3.0 * xp2 * dr;
                        self.wrti[i] = xp2 * x * dr;
                    } else {
                        self.wrtp[i] = (3.0 - 3.0 * xp2) * dr / 2.0;
                        self.wrti[i] = (3.0 - xp2) * x * dr / 2.0;
                    }
                }
                6 => {
                    let xp = x / self.thicki[n];
                    let xp2 = xp * xp;
                    if !neg {
                        self.wttp[i] = (3.0 - 3.0 * xp2) * dt / 2.0;
                        self.wtti[i] = (3.0 - xp2) * x * dt / 2.0;
                        self.wrtp[i] = 3.0 * xp2 * dr;
                        self.wrti[i] = xp2 * x * dr;
                    } else {
                        self.wrtp[i] = (3.0 - 3.0 * xp2) * dr / 2.0;
                        self.wrti[i] = (3.0 - xp2) * x * dr / 2.0;
                        self.wttp[i] = 3.0 * xp2 * dt;
                        self.wtti[i] = xp2 * x * dt;
                    }
                }
                7 => {
                    let xp = x / self.thicki[n];
                    let xp3 = xp * xp * xp;
                    self.wttp[i] = dt;
                    self.wtti[i] = x * dt;
                    if !neg {
                        self.wrtp[i] = 4.0 * xp3 * dr;
                        self.wrti[i] = xp3 * x * dr;
                    } else {
                        self.wrtp[i] = (4.0 - 4.0 * xp3) * dr / 3.0;
                        self.wrti[i] = (4.0 - xp3) * x * dr / 3.0;
                    }
                }
                _ => {
                    let xp = x / self.thicki[n];
                    let xp3 = xp * xp * xp;
                    if !neg {
                        self.wttp[i] = (4.0 - 4.0 * xp3) * dt / 3.0;
                        self.wtti[i] = (4.0 - xp3) * x * dt / 3.0;
                        self.wrtp[i] = 4.0 * xp3 * dr;
                        self.wrti[i] = xp3 * x * dr;
                    } else {
                        self.wrtp[i] = (4.0 - 4.0 * xp3) * dr / 3.0;
                        self.wrti[i] = (4.0 - xp3) * x * dr / 3.0;
                        self.wttp[i] = 4.0 * xp3 * dt;
                        self.wtti[i] = xp3 * x * dt;
                    }
                }
            }
        }
        // label 230
        for i in 1..=n {
            self.wtrp[i] = self.wttp[i];
            self.wrrp[i] = self.wrtp[i];
            self.dentab[i] = self.wttp[i] + self.wrtp[i];
        }
    }

    // ------------------------------------------------------------------
    // NOHITS

    fn plot2(&mut self, x: f64, y: f64) {
        self.o9(x, 1);
        self.o9(y, 2);
        let s = self.fx(1, 2);
        self.plot(s);
    }

    fn nohits(&mut self) {
        let blank = format!("{}(BLANK LINE)", " ".repeat(30));
        self.mydens();
        let n = self.nthick;
        self.ntran = 0;
        let mut ktran = 0usize;
        let mut ltran = 0usize;
        self.espmax = 0.0;
        let kmout = self.imout[4];
        if kmout > 0 {
            let s = L::new().s("Transmission: ").b(&self.title[..72]);
            self.plot(s);
        }
        for i in 1..=n {
            self.fluxint[i] = 0.0;
            self.reactint[i] = 0.0;
        }
        self.point1();
        let mut ipoint = 0;
        // locals kept from one interval to the next (as in the Fortran)
        let mut sout1 = 0.0f64;
        let mut zexp1 = 0.0f64;
        let c = self.ctab;
        let spnorm = self.spnorm;
        for igroup in self.ngrlow..=self.ngrhi {
            self.egp2 = self.egroup[igroup + 1];
            if self.egp2 > self.eghigh {
                self.egp2 = self.eghigh;
            }
            for i in 1..=n {
                self.flux[i] = 0.0;
                self.react[i] = 0.0;
            }
            loop {
                // label 30
                self.pointn();
                let (e1, e2) = (self.xlast, self.xnow);
                let (xct1, xcr1, s1) = (self.ylast[1], self.ylast[2], self.ylast[3]);
                let (xct2, xcr2, s2) = (self.ynow[1], self.ynow[2], self.ynow[3]);
                if ltran == 0 {
                    let arg1 = xct1 * self.wtti[n] + xcr1 * self.wrti[n];
                    zexp1 = crate::fmath::exp(-arg1);
                    sout1 = s1 * zexp1;
                    self.etran[1] = e1;
                    self.stran[1] = sout1;
                    if !(sout1 < self.splow) {
                        ktran = 1;
                        ltran = 1;
                        self.espmax = e1;
                    }
                }
                // label 40
                ktran += 1;
                let arg2 = xct2 * self.wtti[n] + xcr2 * self.wrti[n];
                let zexp2 = crate::fmath::exp(-arg2);
                let mut sout2 = s2 * zexp2;
                self.etran[ktran] = e2;
                self.stran[ktran] = sout2;
                if ltran == 0 {
                    if sout2 < self.splow {
                        ktran = 0;
                    } else {
                        ktran = 1;
                        ltran = 1;
                        self.espmax = e2;
                    }
                } else if !(sout2 < self.splow) {
                    ltran = self.ntran + ktran;
                    self.espmax = e2;
                }
                // label 70 (the page goes to scratch in the Fortran)
                if ktran >= self.npage {
                    self.ntran += self.npage;
                    ktran = 0;
                }
                // label 80
                if kmout > 0 {
                    match kmout {
                        1 => {
                            sout1 = spnorm * s1;
                            sout2 = spnorm * s2;
                        }
                        2 => {
                            sout1 = spnorm * sout1;
                            sout2 = spnorm * sout2;
                        }
                        3 => {
                            let rout = xct1 * self.wtrp[1] + xcr1 * self.wrrp[1];
                            sout1 = spnorm * s1 * rout / self.dentab[1];
                            let rout = xct2 * self.wtrp[1] + xcr2 * self.wrrp[1];
                            sout2 = spnorm * s2 * rout / self.dentab[1];
                        }
                        4 => {
                            let rout = xct1 * self.wtrp[n] + xcr1 * self.wrrp[n];
                            sout1 = spnorm * s1 * rout * zexp1 / self.dentab[n];
                            let rout = xct2 * self.wtrp[n] + xcr2 * self.wrrp[n];
                            sout2 = spnorm * s2 * rout * zexp2 / self.dentab[n];
                        }
                        5 => {
                            sout1 = xct1;
                            sout2 = xct2;
                        }
                        _ => {
                            sout1 = xcr1;
                            sout2 = xcr2;
                        }
                    }
                    // label 150
                    if ipoint == 0 && !(sout1 <= 0.0) {
                        if sout1 < 1.0e-10 {
                            sout1 = 0.0;
                        }
                        self.plot2(e1, sout1);
                    }
                    // label 160
                    if !(sout2 <= 0.0) {
                        if sout2 < 1.0e10 {
                            sout2 = 0.0;
                        }
                        self.plot2(e2, sout2);
                    }
                    sout1 = std::hint::black_box(sout1);
                }
                // label 170
                ipoint = 1;
                let de = e2 - e1;
                if !(de <= 0.0) {
                    let avxct = (xct2 + xct1) / 2.0;
                    let avxcr = (xcr2 + xcr1) / 2.0;
                    let avs = (s2 + s1) / 2.0;
                    let dxct = (xct2 - xct1) / 2.0;
                    let dxcr = (xcr2 - xcr1) / 2.0;
                    let ds = (s2 - s1) / 2.0;
                    for it in 1..=n {
                        let xavxct = avxct * self.wtti[it] + avxcr * self.wrti[it];
                        if xavxct > 50.0 {
                            continue;
                        }
                        let front = de * crate::fmath::exp(-xavxct) / 2.0;
                        let avxcrp = avxct * self.wtrp[it] + avxcr * self.wrrp[it];
                        let dxcrp = dxct * self.wtrp[it] + dxcr * self.wrrp[it];
                        let p1 = avxcrp * avs;
                        let p2 = avxcrp * ds + avs * dxcrp;
                        let p3 = dxcrp * ds;
                        let a = dxct * self.wtti[it] + dxcr * self.wrti[it];
                        let aa = a * a;
                        let (f1, f2, f3);
                        if !(a.abs() < 0.1) {
                            let aaa = aa * a;
                            let back1 = crate::fmath::exp(a);
                            let back2 = 1.0 / back1;
                            f1 = (back1 - back2) / a;
                            f2 = ((1.0 - a) * back1 - (1.0 + a) * back2) / aa;
                            f3 = ((2.0 - 2.0 * a + aa) * back1 - (2.0 + 2.0 * a + aa) * back2) / aaa;
                        } else {
                            f1 = (((aa * c[5][1] + c[4][1]) * aa + c[3][1]) * aa + c[2][1]) * aa + c[1][1];
                            f2 = -(a * ((((aa * c[5][2] + c[4][2]) * aa + c[3][2]) * aa + c[2][2]) * aa + c[1][2]));
                            f3 = (((aa * c[5][3] + c[4][3]) * aa + c[3][3]) * aa + c[2][3]) * aa + c[1][3];
                        }
                        self.flux[it] += front * (avs * f1 + ds * f2);
                        self.react[it] += front * (p1 * f1 + p2 * f2 + p3 * f3);
                    }
                }
                // label 210
                if !(e2 < self.egp2) {
                    break;
                }
            }
            for it in 1..=n {
                self.fluxint[it] += self.flux[it];
                self.reactint[it] += self.react[it];
            }
        }
        if kmout != 0 {
            self.plot(&blank);
        }
        let mut lp = 1;
        if self.mtract > 0 {
            lp = 3;
            // AVXCINT(ITHICK) with ITHICK = NTHICK+1 after the loops
            for i in 1..=n {
                self.avxcint[n + 1] = 0.0;
                if self.fluxint[i] > 0.0 {
                    self.avxcint[i] = self.reactint[i] / self.fluxint[i];
                }
            }
        }
        for l in 1..=lp {
            if self.imout[l] <= 0 {
                continue;
            }
            if self.imopen == 0 {
                self.imopen = 1;
            }
            let tag = ["", "Flux: ", "Reactions: ", "Cross Section: "][l];
            let s = L::new().s(tag).b(&self.title[..72]);
            self.plot(s);
            for kk in 1..=n {
                let thicko = self.thicki[kk] + self.thickl;
                let threeo = match l {
                    1 => self.fluxint[kk] * self.fluxnr,
                    2 => self.reactint[kk] * self.spnorm,
                    _ => self.avxcint[kk],
                };
                self.plot2(thicko, threeo);
            }
            self.plot(&blank);
        }
        self.thickl += self.thicki[n];
        self.ntran = ltran;
    }

    // ------------------------------------------------------------------
    // POINT1, POINTN, TRANSI, GROPIN

    fn point1(&mut self) {
        let mut found = None;
        let mut g = 2;
        while g <= self.ngpp1 {
            if self.egroup[g] == self.emin[3] {
                found = Some(g);
                break;
            }
            if self.egroup[g] > self.emin[3] {
                found = Some(g - 1);
                break;
            }
            g += 1;
        }
        let Some(g) = found else { self.no_overlap() };
        self.ngrlow = g;
        self.eglow = self.emin[3];
        if self.eglow < self.egroup[1] {
            self.eglow = self.egroup[1];
        }
        self.ngrhi = self.ngroup;
        let mut ok = false;
        for _ in 1..=self.ngroup {
            if self.egroup[self.ngrhi] < self.emax[3] {
                ok = true;
                break;
            }
            if self.egroup[self.ngrhi] == self.emax[3] {
                if self.ngrhi < self.ngroup {
                    self.ngrhi += 1;
                }
                ok = true;
                break;
            }
            self.ngrhi -= 1;
        }
        if !ok {
            self.no_overlap();
        }
        // label 60
        self.eghigh = self.emax[3];
        if self.eghigh > self.egroup[self.ngpp1] {
            self.eghigh = self.egroup[self.ngpp1];
        }
        self.xnow = self.eglow;
        for it in 1..=3 {
            let same = self.nptab[it] == 0 || (it == 2 && self.izatot == self.izarac && self.mttot == self.mtract);
            if same {
                // label 70
                self.xstart[2] = self.xstart[1];
                self.ystart[2] = self.ystart[1];
                self.xfin[2] = self.xfin[1];
                self.yfin[2] = self.yfin[1];
                self.ynow[2] = self.ynow[1];
                self.iptab[2] = self.iptab[1];
                continue;
            }
            // label 80
            let npt = self.nptab[it];
            let (mut e1b, mut xc1) = (0.0, 0.0);
            let mut hit = None;
            for ipt in 1..=npt {
                let (e2b, xc2) = self.pagout(ipt, it);
                if e2b > self.xnow {
                    hit = Some((ipt, e2b, xc2));
                    break;
                }
                e1b = e2b;
                xc1 = xc2;
            }
            let xnow = self.xnow;
            match hit {
                None => {
                    self.xstart[it] = xnow;
                    self.ystart[it] = 0.0;
                    self.xfin[it] = xnow;
                    self.yfin[it] = 0.0;
                    self.ynow[it] = 0.0;
                    self.iptab[it] = npt;
                }
                Some((1, e2b, _)) => {
                    self.xstart[it] = xnow;
                    self.ystart[it] = 0.0;
                    self.xfin[it] = e2b;
                    self.yfin[it] = 0.0;
                    self.ynow[it] = 0.0;
                    self.iptab[it] = 0;
                }
                Some((ipt, e2b, xc2)) => {
                    self.xstart[it] = xnow;
                    let de21 = e2b - e1b;
                    if de21 > 0.0 {
                        self.ystart[it] = ((xnow - e1b) * xc2 + (e2b - xnow) * xc1) / de21;
                    } else {
                        self.ystart[it] = xc2;
                    }
                    self.xfin[it] = e2b;
                    self.yfin[it] = xc2;
                    self.ynow[it] = self.ystart[it];
                    self.iptab[it] = ipt;
                }
            }
        }
    }

    fn no_overlap(&mut self) -> ! {
        self.both(" SOURCE AND TALLY GROUPS DO NOT OVERLAP\n EXECUTION TERMINATED.");
        self.io.enderror();
    }

    fn pointn(&mut self) {
        self.xlast = self.xnow;
        self.xnow = self.egp2;
        for it in 1..=3 {
            let mut copy = self.nptab[it] == 0;
            if !copy {
                self.ylast[it] = self.ynow[it];
                copy = it == 2 && self.izatot == self.izarac && self.mtract == self.mttot;
            }
            if copy {
                // label 10
                self.ylast[2] = self.ylast[1];
                self.ynow[2] = self.ynow[1];
                self.xstart[2] = self.xstart[1];
                self.ystart[2] = self.ystart[1];
                self.xfin[2] = self.xfin[1];
                self.yfin[2] = self.yfin[1];
                continue;
            }
            // label 20
            if !(self.xfin[it] > self.xlast) {
                self.xstart[it] = self.xfin[it];
                if self.iptab[it] < self.nptab[it] {
                    // label 30
                    let ipt = self.iptab[it] + 1;
                    self.iptab[it] = ipt;
                    self.ystart[it] = self.yfin[it];
                    let (x, y) = self.pagout(ipt, it);
                    self.xfin[it] = x;
                    self.yfin[it] = y;
                } else {
                    self.ystart[it] = 0.0;
                    self.xfin[it] = self.eghigh;
                    self.yfin[it] = 0.0;
                }
            }
            // label 40
            if self.xfin[it] < self.xnow {
                self.xnow = self.xfin[it];
            }
        }
        for it in 1..=3 {
            let dx = self.xfin[it] - self.xstart[it];
            if dx > 0.0 {
                self.ynow[it] = ((self.xnow - self.xstart[it]) * self.yfin[it]
                    + (self.xfin[it] - self.xnow) * self.ystart[it])
                    / dx;
            } else {
                self.ynow[it] = self.yfin[it];
            }
        }
    }

    /// TRANSI. In the first (and only) case there is no transmitted
    /// spectrum: NTRAN = 0, so the in-core branch copies no points.
    fn transi(&mut self) {
        let n = self.ntran;
        for i in 1..=n {
            self.xtab[3][i] = self.etran[i];
            self.ytab[3][i] = self.stran[i];
        }
        self.nptab[3] = n;
        self.emin[3] = self.etran[1];
        self.emax[3] = self.espmax;
    }

    fn gropin(&mut self) {
        let d = dash72();
        self.both(format!("{d}\n GROUP ENERGY BOUNDARIES\n{d}\n{}\n{d}", "   ENERGY-eV".repeat(6)));
        self.ngpp1 = self.ngroup + 1;
        let n = self.ngpp1;
        let u = self.io.inp;
        self.io.listiv(u, &mut self.egroup[1..], n);
        let mut i = 1;
        while i <= n {
            let ii = (i + 5).min(n);
            let mut j = 0;
            for k in i..=ii {
                j += 1;
                let e = self.egroup[k];
                self.o9(e, j);
            }
            let mut s = L::new();
            for k in 1..=j {
                s.push(" ");
                s.pushb(&self.fieldx[k]);
            }
            self.both(s);
            i += 6;
        }
        let mut ierr = 0;
        for i in 2..=n {
            if self.egroup[i] > self.egroup[i - 1] {
                continue;
            }
            let (a, b) = (self.egroup[i - 1], self.egroup[i]);
            self.o9(a, 1);
            self.o9(b, 2);
            let s = L::new()
                .s(&format!(" GROUP{} ", ffmt::i(i as i32, 5)))
                .b(&self.fieldx[1])
                .s(" TO ")
                .b(&self.fieldx[2])
                .s(" eV");
            if ierr == 0 {
                self.both(format!("{d}\n GROUP BOUNDARIES ARE NOT IN ASCENDING ENERGY ORDER"));
            }
            self.both(s);
            ierr = 1;
        }
        if ierr > 0 {
            self.both(format!(" EXECUTION TERMINATED\n{d}"));
            self.io.enderror();
        }
    }

    // ------------------------------------------------------------------
    // PAGIN3, PAGOUT

    fn pagin3(&mut self, ntape: i32, it: usize, factor: f64) {
        if it == 3 {
            let d = dash72();
            self.both(format!(
                "{d}\n WEIGHTING SPECTRUM (LINEARLY INTERPOLABLE)\n{d}\n   ENERGY-eV   SPECTRUM    ENERGY-eV   SPECTRUM    ENERGY-eV   SPECTRUM\n{d}"
            ));
        }
        let isave = self.io.itape;
        self.io.itape = ntape;
        self.io.elast = 0.0;
        let mut sum = 0.0f64;
        let n2now = self.nptab[it];
        if self.xtab[it].len() < n2now + 2 {
            self.xtab[it].resize(n2now + 2, 0.0);
            self.ytab[it].resize(n2now + 2, 0.0);
        }
        let (mut xlasts, mut ylasts) = (0.0f64, 0.0f64);
        let mut ihigh = 0;
        let mut npt = 1;
        while npt <= n2now {
            let nnpt = (npt + self.npage - 1).min(n2now);
            ihigh = nnpt - npt + 1;
            // page local index I is global index NPT-1+I
            let o = npt - 1;
            {
                let (x, y) = (&mut self.xtab[it], &mut self.ytab[it]);
                self.io.pointi(&mut x[o + 1..], &mut y[o + 1..], ihigh);
                for i in 1..=ihigh {
                    y[o + i] = factor * y[o + i];
                }
            }
            if it == 3 {
                let mut i = 1;
                while i <= ihigh {
                    let ii = (i + 5).min(ihigh);
                    let mut j = 0;
                    for iii in i..=ii {
                        j += 1;
                        let x = self.xtab[3][o + iii];
                        self.o9(x, j);
                        j += 1;
                        let y = self.ytab[3][o + iii];
                        self.o9(y, j);
                    }
                    // (1X,3(22A1,2X)): three points to a line
                    let mut s = L::new();
                    for p in 0..j / 2 {
                        if p % 3 == 0 {
                            if p > 0 {
                                s.push("\n");
                            }
                            s.push(" ");
                        } else {
                            s.push("  ");
                        }
                        s.pushb(&self.fieldx[2 * p + 1]);
                        s.pushb(&self.fieldx[2 * p + 2]);
                    }
                    self.both(s);
                    i += 3;
                }
                for i in 1..=ihigh {
                    let xnows = self.xtab[3][o + i];
                    let ynows = self.ytab[3][o + i];
                    if !(npt == 1 && i == 1) {
                        sum += (xnows - xlasts) * (ynows + ylasts);
                    }
                    xlasts = xnows;
                    ylasts = ynows;
                }
            }
            if npt == 1 {
                self.emin[it] = self.xtab[it][1];
            }
            npt += self.npage;
        }
        // EMAX = XTAB(IHIGH) of the last page
        self.emax[it] = if n2now > 0 { self.xtab[it][n2now] } else { self.xtab[it][ihigh] };
        self.io.itape = isave;
        if it == 3 {
            self.ynorm[3] = 2.0 / sum;
        }
    }

    fn pagout(&mut self, i: usize, it: usize) -> (f64, f64) {
        if !(i > 0 && i <= self.nptab[it]) {
            let s =
                format!(" PAGOUT..INDEX={} (MUST BE 1 TO{})", ffmt::i(i as i32, 6), ffmt::i(self.nptab[it] as i32, 6));
            self.both(s);
            return (0.0, 0.0);
        }
        (self.xtab[it][i], self.ynorm[it] * self.ytab[it][i])
    }
}

/// OVERE: N points of 1/E with equal lethargy steps, normalized to unit
/// integral.
fn overe(e: &mut [f64], s: &mut [f64], n: usize, elow: f64, ehigh: f64) {
    let fn_ = (n - 1) as f64;
    let de = crate::fmath::exp(crate::fmath::log(ehigh / elow) / fn_);
    e[1] = elow;
    s[1] = 1.0 / elow;
    for j in 2..=n {
        e[j] = de * e[j - 1];
        s[j] = 1.0 / e[j];
    }
    e[n] = ehigh;
    s[n] = 1.0 / ehigh;
    let mut sum = 0.0;
    for i in 2..=n {
        sum += (e[i] - e[i - 1]) * (s[i] + s[i - 1]);
    }
    sum /= 2.0;
    for i in 1..=n {
        s[i] /= sum;
    }
}

/// BBODY: blackbody photon (ITYPE=1) or energy (ITYPE=2) spectrum,
/// normalized to unit integral. IPT is the point count (in and out).
fn bbody(tempk: f64, xtab: &mut [f64], ytab: &mut [f64], ipt: &mut usize, xlow: f64, xhigh: f64, itype: i32) {
    let fn_ = (*ipt - 1) as f64;
    let dx = crate::fmath::exp(crate::fmath::log(xhigh / xlow) / fn_);
    let kpower = 1 + itype;
    let tempn = 1.0 / (6.4940 * tempk);
    let mut x = xlow;
    let mut cut = None;
    for kpt in 1..=*ipt {
        let xk = x / tempk;
        // XK**KPOWER as libgcc __powidf2 does it
        let p = if kpower == 2 { xk * xk } else { xk * (xk * xk) };
        let y = tempn * p / (crate::fmath::exp(xk) - 1.0);
        if xk > 2.822 && y < 1.0e-25 {
            cut = Some(kpt);
            break;
        }
        xtab[kpt] = x;
        ytab[kpt] = y;
        x = dx * x;
    }
    match cut {
        None => xtab[*ipt] = xhigh,
        Some(kpt) => {
            xtab[kpt] = x;
            ytab[kpt] = 0.0;
            *ipt = kpt;
        }
    }
    let mut sum = 0.0;
    for i in 2..=*ipt {
        sum += (xtab[i] - xtab[i - 1]) * (ytab[i] + ytab[i - 1]);
    }
    sum /= 2.0;
    for i in 1..=*ipt {
        ytab[i] /= sum;
    }
}

pub fn run() -> ! {
    let mut v = Virgin::new();
    v.main()
}
