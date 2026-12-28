//! Port of SIXPAK (PREPRO 2026-1): checks double differential data
//! (MF=6) and translates them to MF=3, 4, 5, 9, 12, 14 and 15.
//! Input `SIXPAK.INP`, listing `SIXPAK.LST`, outputs `ENDFB.MF3`,
//! `ENDFB.MF4`, `ENDFB.MF5`, `ENDFB.MF9`, `ENDFB.M12`, `ENDFB.M14` and
//! `ENDFB.M15`.
//!
//! Arrays are 1-based as in the Fortran (index 0 is not used). The plot
//! routines are not ported: NPLOT is always 0 in the Fortran, so they
//! never do anything.

use crate::prustpro::endfio::{dp, ep1, highend, out9, terpit, zahol, zaholm, Endf};
use crate::ffmt::i;
use crate::prustpro::fio::{self, Rd};

const MAXPOINT: usize = 120000;
const MAXMT5: usize = 10000;

const OTAPE3: i32 = 20;
const OTAPE4: i32 = 11;
const OTAPE5: i32 = 12;
const OTAPE9: i32 = 19;
const OTAPE12: i32 = 17;
const OTAPE14: i32 = 18;
const OTAPE15: i32 = 14;
const MF3: i32 = 3;
const MF4: i32 = 4;
const MF5: i32 = 5;
const MF9: i32 = 9;
const MF12: i32 = 12;
const MF14: i32 = 14;
const MF15: i32 = 15;

const E20MEV: f64 = 1.999e7;
const ERROK: f64 = 1.0e-2;
const F0UNIT: f64 = 1.0;

fn dash() -> String {
    format!(" {}", "-".repeat(78))
}
fn eqs() -> String {
    format!(" {}", "=".repeat(78))
}
/// `1PE11.4`.
fn pe(x: f64) -> crate::ffmt::Text {
    ep1(x, 11, 4)
}
/// `1PE12.4`.
fn pe12(x: f64) -> crate::ffmt::Text {
    ep1(x, 12, 4)
}

/// Blank COMMON (the arrays used; SPECTA is only for plots).
struct Arr {
    x1: Vec<f64>,
    y1: Vec<f64>,
    x3: Vec<f64>,
    y3: Vec<f64>,
    x4: Vec<f64>,
    y4: Vec<f64>,
    x5: Vec<f64>,
    y5: Vec<f64>,
    yy3lst: Vec<f64>,
    yy3: Vec<f64>,
    xx5: Vec<f64>,
    yy5: Vec<f64>,
    y3last: Vec<f64>,
    xlist: Vec<f64>,
    emt5: Vec<f64>,
    csmt5: Vec<f64>,
    partmt5: Vec<f64>,
}

/// /HIGHE45/ and the SAVEd locals of TAB2O.
#[derive(Default)]
struct Hi {
    n2x4: i32,
    n2x5: i32,
    i2x4: i32,
    i2x5: i32,
    lastmat4: i32,
    lastmf4: i32,
    lastmt4: i32,
    lastmat5: i32,
    lastmf5: i32,
    lastmt5: i32,
}

/// HEAD or LEADER values C1..N2.
#[derive(Clone, Copy, Default)]
struct Six {
    c1: f64,
    c2: f64,
    l1: i32,
    l2: i32,
    n1: i32,
    n2: i32,
}

/// An integer array with a Default (arrays over 32 have none).
#[derive(Clone, Copy)]
struct Ia<const N: usize>([i32; N]);
impl<const N: usize> Default for Ia<N> {
    fn default() -> Self {
        Ia([0; N])
    }
}
impl<const N: usize> std::ops::Deref for Ia<N> {
    type Target = [i32; N];
    fn deref(&self) -> &[i32; N] {
        &self.0
    }
}
impl<const N: usize> std::ops::DerefMut for Ia<N> {
    fn deref_mut(&mut self) -> &mut [i32; N] {
        &mut self.0
    }
}

#[derive(Default)]
struct Sx {
    io: Option<Endf>,
    // /MATZA/
    matmin: Ia<102>,
    mtmin: Ia<102>,
    matmax: Ia<102>,
    mtmax: Ia<102>,
    nmat: i32,
    istat1: i32,
    istat2: i32,
    namein: Vec<u8>,
    // /TYPLAW/
    lawin: [[i32; 14]; 9],
    lawout: [[i32; 14]; 9],
    nout: [[i32; 14]; 5],
    nyield: [[i32; 3]; 9],
    maxleg: [i32; 9],
    maxmu: [i32; 9],
    nangle: [[i32; 4]; 9],
    ndist: [[i32; 4]; 9],
    // /PARTIO/
    awret: f64,
    iverse: i32,
    izai: i32,
    izat: i32,
    izap: i32,
    nzat: i32,
    // /HEADMT5/, /LEADMT5/, /NBTINT/
    hmt5: Six,
    lmt5: Six,
    nbtmt5: Ia<101>,
    intmt5: Ia<101>,
    // /PARMS/
    nk: i32,
    ni: i32,
    ne: i32,
    ie: i32,
    nd: i32,
    na: i32,
    nl: i32,
    lip: i32,
    ltp: i32,
    nmu: i32,
    nep: i32,
    lidp: i32,
    imu: i32,
    lang: i32,
    lep: i32,
    law: i32,
    lct: i32,
    lctin: i32,
    ipi: i32,
    ipo: i32,
    imout: i32,
    liso: i32,
    // /YIELD/, /INNER/, /FILE4/, /FILE5/, /LISTER/, /TAB2ER/, /TAB4ER/
    nbt1: Ia<101>,
    int1: Ia<101>,
    np1: i32,
    nr1: i32,
    nbt3: Ia<101>,
    int3: Ia<101>,
    np3: i32,
    nr3: i32,
    npt4: i32,
    npt5: i32,
    nw: i32,
    nbt2: Ia<101>,
    int2: Ia<101>,
    nr2: i32,
    nbt4: Ia<101>,
    int4: Ia<101>,
    nr4: i32,
    // /SPAC3D/, /KMPARM/
    ei: f64,
    ep: f64,
    xmu: f64,
    f0: f64,
    rkm: f64,
    fkm: f64,
    hi: Hi,
    // SAVEd locals
    lstmat: i32,
    lstzai: i32,
    lstzat: i32,
    /// LSTMAT of CONT4, CONT5, CONT12, CONT14, CONT15, CONT9, CONT3.
    cont_lstmat: [i32; 7],
    eilst: f64,
    // OHMANN
    oh_ratcm: f64,
    oh_ambm: f64,
    oh_sa: f64,
    oh_sb: f64,
    oh_a: f64,
    oh_fnorm1: f64,
    oh_fnorm2: f64,
    // TESTY
    xmulst: f64,
    nall: i32,
    ndall: i32,
    langx: i32,
    lepx: i32,
    lang1: i32,
    nap2: i32,
    nwx: i32,
    ltpx: i32,
    aa0: f64,
}

pub fn run() -> ! {
    XINT2_IPT2.with(|c| c.set(0));
    let v = || vec![0.0; MAXPOINT + 1];
    let a = Arr {
        x1: v(),
        y1: v(),
        x3: v(),
        y3: v(),
        x4: v(),
        y4: v(),
        x5: v(),
        y5: v(),
        yy3lst: v(),
        yy3: v(),
        xx5: v(),
        yy5: v(),
        y3last: v(),
        xlist: vec![0.0; 3 * MAXPOINT + 1],
        emt5: vec![0.0; MAXMT5 + 1],
        csmt5: vec![0.0; MAXMT5 + 1],
        partmt5: vec![0.0; MAXMT5 + 1],
    };
    let mut s = Box::new(Sx::default());
    s.io = Some(Endf::new("SIXPAK  "));
    s.main(a)
}

/// The 13 law types of the summary tables: (sub-header line before the
/// row, row label).
const LAWROWS: [(&str, &str); 13] = [
    ("", " (0) Unknown................"),
    (
        " (1) Continuum Energy-Angle",
        "      Legendre..............",
    ),
    ("", "      Kalbach-Mann.........."),
    ("", "      Tabulated............."),
    (" (2) Discrete 2 Body", "      Legendre.............."),
    ("", "      Tabulated............."),
    ("", " (3) Isotropic Discrete....."),
    ("", " (4) Discrete 2 Body Recoil."),
    (
        " (5) Charged Particle Elastic",
        "      Legendre..............",
    ),
    ("", "      Tabulated............."),
    ("", " (6) n-Body Phase-Space....."),
    ("", " (7) Laboratory Angle-Energy"),
    ("", " Not 0 to 7 (WARNING if Any)"),
];

fn i6s(v: &[i32]) -> String {
    v.iter().map(|&x| i(x, 6)).collect()
}

impl Sx {
    fn io(&mut self) -> &mut Endf {
        self.io.as_mut().unwrap()
    }
    fn lst<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io().lst(s);
    }
    fn both<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io().both(s);
    }

    fn main(&mut self, mut a: Arr) -> ! {
        self.io().timer();
        self.filio1();
        self.both(format!(
            " Process ENDF/B Double Differential Data - MF=6 (SIXPAK 2026-1)\n{}",
            eqs()
        ));
        self.hi.n2x4 = -9999;
        self.hi.n2x5 = -9999;
        self.hi.lastmat4 = -9999;
        self.hi.lastmf4 = -9999;
        self.hi.lastmt4 = -9999;
        self.hi.lastmat5 = -9999;
        self.hi.lastmf5 = -9999;
        self.hi.lastmt5 = -9999;
        self.lstmat = -9999;
        self.lstzai = -9999;
        self.lstzat = -9999;
        self.cont_lstmat = [-9999; 7];
        self.readin();
        let labout = format!("{:<66}", " Program SIXPAK (2026-1) Output");
        for u in [OTAPE4, OTAPE5, OTAPE12, OTAPE14, OTAPE15, OTAPE9, OTAPE3] {
            let io = self.io();
            io.otape = u;
            io.h.mat = 4000;
            io.h.mf = 0;
            io.h.mt = 0;
            io.hollyo(labout.as_bytes());
        }
        self.io().otape = 0;
        self.io().copyl();
        {
            let io = self.io();
            let mut l = format!(
                "{}\n Terminology\n{}\n LCT  = Reference System (Lab or Center-of-Mass)\n LIP  = Product Modifier, e.g., for Isomeric States\n LAW  = Representation of Data - see, List at End of Output\n LANG = 1     = Legendre     (LAW 1)\n      = 2     = Kalbach-Mann (LAW 1)\n      = 11-15 = Tabulated    (LAW 1)\n      = 0     = Legendre     (LAW 2)\n      = 11-15 = Tabulated    (LAW 2)\n LTP  = 1-2   = Legendre     (LAW 5)\n      = 11-15 = Tabulated    (LAW 5)\n LEP  = Secondary Energy Interpolation Type(1 to 5)\n{}\n Tape Label\n{}\n ",
                eqs(),
                dash(),
                eqs(),
                dash()
            )
            .into_bytes();
            l.extend_from_slice(&io.card);
            l.extend_from_slice(i(io.mfield[0], 4).as_bytes());
            io.both(&l);
        }
        let mut lab = 60;
        loop {
            match lab {
                60 => {
                    self.io().conti();
                    let h = self.io().h;
                    if h.mt > 0 {
                        lab = 70;
                    } else if h.mat < 0 {
                        if self.lstmat > 0 {
                            self.io().maxie3(1);
                        }
                        lab = 160;
                    }
                }
                70 => {
                    let mat = self.io().h.mat;
                    if mat != self.lstmat {
                        if self.lstmat > 0 {
                            self.io().maxie3(1);
                        }
                        self.lstmat = mat;
                        self.iverse = 0;
                        self.lmt5.n2 = 0;
                        self.io().maxie0();
                    }
                    lab = 80;
                }
                80 => {
                    let h = self.io().h;
                    let myway = self.iwant(h.mat, h.mt);
                    lab = if myway < 0 {
                        160
                    } else if myway == 0 {
                        150
                    } else if h.mf == 1 && h.mt == 451 {
                        90
                    } else if h.mf == 3 {
                        if h.mt == 5 {
                            self.file3(&mut a);
                        }
                        130
                    } else if h.mf < 6 {
                        140
                    } else if h.mf == 6 {
                        100
                    } else {
                        150
                    };
                }
                90 => {
                    self.file1();
                    lab = if self.iverse != 6 { 150 } else { 140 };
                }
                100 => {
                    let h = self.io().h;
                    if h.mt == 5 {
                        self.both(format!(
                            "{}\n WARNING: MT=5 is ALLOWED in MF=6, but NOT in MF=4 or 5\n          (see ENDF-102). Strictly for diagnostic purposes\n          this code will Translate MF=6 Data to MF=3, 4 and 5\n          data - but be WARNED - the MF=3 or 4 or 5 results\n          MUST NOT be used in any REAL APPLICATIONS.\n{}",
                            dash(),
                            dash()
                        ));
                    }
                    if self.iwant(h.mat, h.mt) != 2 {
                        lab = 130;
                    } else {
                        if self.iverse <= 0 {
                            self.iverse = 6;
                            self.izai = 1;
                        }
                        self.file6(&mut a);
                        lab = 60;
                    }
                }
                130 => {
                    self.io().skips();
                    lab = 60;
                }
                140 => {
                    self.io().skipf();
                    lab = 60;
                }
                150 => {
                    self.io().skipm();
                    lab = 60;
                }
                _ => break,
            }
        }
        // 160: summary
        let mut out = String::new();
        for (k, title) in [(0, "Incident"), (1, "Emitted")] {
            let t = if k == 0 { &self.lawin } else { &self.lawout };
            out.push_str(&format!(
                "{}\n Laws by {} Particle\n{}\n Law Number and Definition   Photon    n     p     d     t  He-3  He-4 Other\n{}",
                eqs(),
                title,
                dash(),
                dash()
            ));
            for (m, (sub, lbl)) in LAWROWS.iter().enumerate() {
                if !sub.is_empty() {
                    out.push('\n');
                    out.push_str(sub);
                }
                let row: Vec<i32> = (1..=8).map(|j| t[j][m + 1]).collect();
                out.push('\n');
                out.push_str(lbl);
                out.push_str(&i6s(&row));
            }
            out.push('\n');
        }
        let col = |t: &[[i32; 3]; 9], c: usize| -> Vec<i32> { (1..=8).map(|j| t[j][c]).collect() };
        out.push_str(&format!(
            "{}\n Summary of Emitted Particle Yields\n{}\n Energy Independent.........{}\n Energy Dependent...........{}\n",
            dash(),
            dash(),
            i6s(&col(&self.nyield, 1)),
            i6s(&col(&self.nyield, 2))
        ));
        let col4 = |t: &[[i32; 4]; 9], c: usize| -> Vec<i32> { (1..=8).map(|j| t[j][c]).collect() };
        out.push_str(&format!(
            "{}\n Summary of Angular Distributions\n{}\n Isotropic..................{}\n Nonisotropic...............{}\n Mixed......................{}\n{}\n Maximum Legendre Order.....{}\n Maximum Number of Cosines..{}\n",
            dash(),
            dash(),
            i6s(&col4(&self.nangle, 1)),
            i6s(&col4(&self.nangle, 2)),
            i6s(&col4(&self.nangle, 3)),
            dash(),
            i6s(&self.maxleg[1..]),
            i6s(&self.maxmu[1..])
        ));
        out.push_str(&format!(
            "{}\n Summary of Energy Distributions\n{}\n Continuous.................{}\n Discrete...................{}\n Mixed......................{}\n{}\n",
            dash(),
            dash(),
            i6s(&col4(&self.ndist, 1)),
            i6s(&col4(&self.ndist, 2)),
            i6s(&col4(&self.ndist, 3)),
            dash()
        ));
        out.push_str(&format!(
            "{}\n Summary of Incident Neutron with Photon or Neutron Emitted Data\n{}\n Law Number and Definition   Output        Not Output \n{}\n                             Photon    n   Photon    n\n{}",
            eqs(),
            dash(),
            dash(),
            dash()
        ));
        for (m, (sub, lbl)) in LAWROWS.iter().enumerate() {
            if !sub.is_empty() {
                out.push('\n');
                out.push_str(sub);
            }
            let n = &self.nout;
            out.push_str(&format!(
                "\n{}{}{}  {}{}",
                lbl,
                i(n[1][m + 1], 6),
                i(n[2][m + 1], 6),
                i(n[3][m + 1], 6),
                i(n[4][m + 1], 6)
            ));
        }
        out.push_str(&format!("\n{}\n End of Run", eqs()));
        // the listing gets formats 200..240 then 250 and 260; the same
        // lines go to the screen
        self.both(&out);
        self.io().h.mat = -1;
        for k in 0..6 {
            self.cont_x(k, 0);
        }
        self.cont_x(6, 0);
        self.io().maxie4(1);
        for u in [OTAPE4, OTAPE5, OTAPE15, OTAPE12, OTAPE14, OTAPE9, OTAPE3] {
            self.io().u.close(u);
        }
        self.io().endit()
    }

    fn iwant(&self, matx: i32, mtx: i32) -> i32 {
        let mut iway = -1;
        for k in 1..=self.nmat.max(0) as usize {
            if matx > self.matmax[k] {
                continue;
            }
            if iway < 0 {
                iway = 0;
            }
            if matx < self.matmin[k] {
                continue;
            }
            if iway < 1 {
                iway = 1;
            }
            if mtx >= self.mtmin[k] && mtx <= self.mtmax[k] {
                return 2;
            }
        }
        iway
    }

    fn filio1(&mut self) {
        let io = self.io();
        io.inp = 2;
        io.outp = 3;
        io.itape = 10;
        io.otape = 0;
        io.u.open(3, "SIXPAK.LST");
        io.u.open(OTAPE4, "ENDFB.MF4");
        io.u.open(OTAPE5, "ENDFB.MF5");
        io.u.open(OTAPE15, "ENDFB.M15");
        io.u.open(OTAPE12, "ENDFB.M12");
        io.u.open(OTAPE14, "ENDFB.M14");
        io.u.open(OTAPE9, "ENDFB.MF9");
        io.u.open(OTAPE3, "ENDFB.MF3");
        let ok = io.u.open_old(2, "SIXPAK.INP");
        self.istat1 = if ok { 0 } else { 1 };
    }

    /// One input line of format (I6,2X,I3,I6,2X,I3); None for END= or
    /// ERR= (the items read before an error do not matter here).
    fn read_range(&mut self) -> Option<[i32; 4]> {
        match self.io().u.read(2) {
            Rd::Eof => None,
            Rd::Line(l) => {
                let mut v = [0; 4];
                for (k, (s, w)) in [(0, 6), (8, 3), (11, 6), (19, 3)].iter().enumerate() {
                    v[k] = crate::prustpro::linear::rdi(&l, *s, *w)?;
                }
                Some(v)
            }
        }
    }

    fn readin(&mut self) {
        let mut ok = false;
        if self.istat1 != 1 {
            if let Rd::Line(l) = self.io().u.read(2) {
                let mut n = fio::rd_a(&l, 0, 72);
                if crate::prustpro::linear::blank(&n) {
                    n = fio::rd_a(b"ENDFB.IN", 0, 72);
                }
                self.namein = n;
                ok = true;
            }
        }
        if !ok {
            self.namein = fio::rd_a(b"ENDFB.IN", 0, 72);
            self.istat1 = 1;
        }
        let mut l = b" ENDF/B Input Data Filename\n ".to_vec();
        l.extend_from_slice(&self.namein);
        l.extend_from_slice(format!("\n{}", dash()).as_bytes());
        self.both(&l);
        let name = String::from_utf8_lossy(&self.namein).trim_end().to_string();
        let ok = self.io().u.open_old(10, &name);
        self.istat2 = if ok { 0 } else { 1 };
        if self.istat2 == 1 {
            let mut l = b"\n\n ERROR - Opening ENDF/B data file\n ".to_vec();
            l.extend_from_slice(&self.namein);
            l.extend_from_slice(b"\n\n");
            self.both(&l);
            self.io().enderror();
        }
        self.lst(format!(
            " Requested Ranges\n{}\n    Minimum    Maximum   \n    MAT  MT    MAT  MT\n{}",
            dash(),
            dash()
        ));
        let r = if self.istat1 == 1 {
            None
        } else {
            self.read_range()
        };
        match r {
            Some(v) => {
                self.matmin[1] = v[0];
                self.mtmin[1] = v[1];
                self.matmax[1] = v[2];
                self.mtmax[1] = v[3];
            }
            None => {
                self.istat1 = 1;
                self.matmin[1] = 0;
                self.mtmin[1] = 0;
                self.matmax[1] = 0;
                self.mtmax[1] = 0;
            }
        }
        let fmt140 = |a: i32, b: i32, c: i32, d: i32| {
            format!("{}{}{}{}", i(a, 7), i(b, 4), i(c, 7), i(d, 4))
        };
        if self.matmin[1] <= 0 {
            self.matmin[1] = 0;
        }
        if self.mtmin[1] <= 0 {
            self.mtmin[1] = 0;
        }
        if !(self.matmin[1] > 0 || self.mtmin[1] > 0 || self.matmax[1] > 0 || self.mtmax[1] > 0) {
            self.matmax[1] = 9999;
            self.mtmax[1] = 999;
            let l = format!(
                "{} (Default Option)",
                fmt140(self.matmin[1], self.mtmin[1], self.matmax[1], self.mtmax[1])
            );
            self.lst(l);
            self.nmat = 1;
            return;
        }
        if self.matmax[1] < self.matmin[1] {
            self.matmax[1] = self.matmin[1];
        }
        if self.matmax[1] <= 0 {
            self.matmax[1] = 9999;
        }
        if self.mtmax[1] <= 0 {
            self.mtmax[1] = 999;
        }
        let l = fmt140(self.matmin[1], self.mtmin[1], self.matmax[1], self.mtmax[1]);
        self.lst(l);
        for n in 2..=101usize {
            if self.istat1 == 1 {
                self.nmat = n as i32 - 1;
                return;
            }
            let v = match self.read_range() {
                None => {
                    self.nmat = n as i32 - 1;
                    return;
                }
                Some(v) => v,
            };
            self.matmin[n] = v[0];
            self.mtmin[n] = v[1];
            self.matmax[n] = v[2];
            self.mtmax[n] = v[3];
            if v.iter().all(|&x| x <= 0) {
                self.nmat = n as i32 - 1;
                return;
            }
            if self.matmin[n] <= 0 {
                self.matmin[n] = 0;
            }
            if self.mtmin[n] <= 0 {
                self.mtmin[n] = 0;
            }
            if self.matmax[n] < self.matmin[n] {
                self.matmax[n] = self.matmin[n];
            }
            if self.matmax[n] <= 0 {
                self.matmax[n] = 9999;
            }
            if self.mtmax[n] <= 0 {
                self.mtmax[n] = 999;
            }
            let l = fmt140(self.matmin[n], self.mtmin[n], self.matmax[n], self.mtmax[n]);
            self.lst(l);
        }
        self.both("  Over 100 Ranges----Execution Terminated");
        self.io().enderror();
    }

    fn outer(&mut self) {
        let mth = self.io().h.mt;
        self.imout = 0;
        if self.izai != 1 {
            return;
        }
        let charged = matches!(self.izap, 1001 | 1002 | 1003 | 2003 | 2004);
        if self.law == 2 || self.law == 3 {
            if self.izap == 1 {
                self.imout = 2;
            }
            if (600..=849).contains(&mth) && charged {
                self.imout = 2;
            }
        } else if self.law == 1 || self.law == 7 {
            if self.izap == 0 {
                self.imout = 1;
            }
            if self.izap == 1 {
                self.imout = 3;
            }
            if (600..=849).contains(&mth) && charged {
                self.imout = 2;
            }
        }
    }

    fn next1(&mut self) {
        if !(self.lstzai == self.izai && self.lstzat == self.izat) {
            self.both(format!(
                "{}\n Projectile   Target      Emitted    MAT  MT LCT LIP LAW LANG  LEP  ENDF/B\n{}LTP       Output\n{}",
                eqs(),
                " ".repeat(58),
                eqs()
            ));
            self.lstzai = self.izai;
            self.lstzat = self.izat;
        }
        let zi = zahol(self.izai);
        let zp = zahol(self.izap);
        let zt = zaholm(self.izat, self.liso);
        let mut ilct = self.lctin;
        if self.lct < 1 || self.lct > 3 {
            ilct = 4;
        }
        const SYS: [&str; 5] = ["", "Lab", "cm ", "cm ", "ERR"];
        const NOYES: [&str; 4] = ["    ", "Yes ", "Yes ", "Yes "];
        let h = self.io().h;
        let mut l = b" ".to_vec();
        l.extend_from_slice(&zi);
        l.push(b' ');
        l.extend_from_slice(&zt);
        l.push(b' ');
        l.extend_from_slice(&zp);
        l.extend_from_slice(
            format!(
                "{}{} {}{}{}",
                i(h.mat, 5),
                i(h.mt, 4),
                SYS[ilct as usize],
                i(self.lip, 4),
                i(self.law, 4)
            )
            .as_bytes(),
        );
        let ny = NOYES[self.imout as usize];
        let tail = match self.law {
            1 => format!("{}{}  {}", i(self.lang, 5), i(self.lep, 5), ny),
            2 => format!("{}       {}", i(self.lang, 5), ny),
            5 => format!("{}       {}", i(self.ltp, 5), ny),
            _ => format!("{}{}", " ".repeat(12), ny),
        };
        l.extend_from_slice(tail.as_bytes());
        self.both(&l);
        if ilct == 4 {
            let l = format!(
                "{}\n ERROR: LCT={} (MUST be 1=Lab or 2 or 3=cm)\n{}",
                dash(),
                i(self.lctin, 6),
                dash()
            );
            self.both(l);
        }
    }

    fn stats(&mut self) {
        let mytype = match self.law {
            0 => 1,
            1 => {
                if self.lang == 1 {
                    2
                } else if self.lang == 2 {
                    3
                } else {
                    4
                }
            }
            2 => {
                if self.lang == 0 {
                    5
                } else {
                    6
                }
            }
            3 => 7,
            4 => 8,
            5 => {
                if self.ltp <= 2 {
                    9
                } else {
                    10
                }
            }
            6 => 11,
            7 => 12,
            _ => 13,
        };
        self.lawin[self.ipi as usize][mytype] += 1;
        self.lawout[self.ipo as usize][mytype] += 1;
        if self.izai != 1 {
            return;
        }
        if self.izap == 0 {
            if self.imout == 1 {
                self.nout[1][mytype] += 1;
            }
            if self.imout != 1 {
                self.nout[3][mytype] += 1;
            }
        } else if self.izap == 1 {
            if self.imout >= 2 {
                self.nout[2][mytype] += 1;
            }
            if self.imout < 2 {
                self.nout[4][mytype] += 1;
            }
        }
    }

    fn file1(&mut self) {
        self.izai = 1;
        self.liso = 0;
        let r = self.io().cardi_ld();
        self.iverse = 4;
        let lisox = r.3;
        if r.4 > 0 && r.5 == 0 {
            return;
        }
        let n2x = r.5;
        let r = self.io().cardi_ld();
        let n1x = r.4;
        self.iverse = 5;
        if n2x <= 0 {
            return;
        }
        self.io().cardi_ld();
        self.iverse = 6;
        self.liso = lisox;
        self.izai = n1x / 10;
    }

    fn file3(&mut self, a: &mut Arr) {
        let h = self.io().h;
        self.hmt5 = Six {
            c1: h.c1,
            c2: h.c2,
            l1: h.l1,
            l2: h.l2,
            n1: h.n1,
            n2: h.n2,
        };
        let r = self.io().cardi_ld();
        self.lmt5 = Six {
            c1: r.0,
            c2: r.1,
            l1: r.2,
            l2: r.3,
            n1: r.4,
            n2: r.5,
        };
        let n1 = self.lmt5.n1.max(0) as usize;
        {
            let (nbt, int) = (&mut self.nbtmt5, &mut self.intmt5);
            self.io
                .as_mut()
                .unwrap()
                .terpi(&mut nbt[1..], &mut int[1..], n1);
        }
        if self.lmt5.n1 != 1 || self.nbtmt5[1] == 2 {
            self.lst(format!(
                "{}\n MF/MT=3/5 Cross Sections MUST be LINEARIZED to\n Allow MF=6 Decomposition into MT=3 Cross Sections.\n suggest you first run LINEAR and then re-run SIXPAK.\n =========== MF=6 Decomposition SKIPPED =============",
                "WARNING..".repeat(8)
            ));
            self.lmt5.n2 = 0;
            return;
        }
        if self.lmt5.n2 > MAXMT5 as i32 {
            self.lst(format!(
                "{}\n MF/MT=3/5 Cross Sections exceeds{} Energies.\n =========== MF=6 Decomposition SKIPPED =============",
                "WARNING..".repeat(8),
                i(MAXMT5 as i32, 6)
            ));
            self.lmt5.n2 = 0;
            return;
        }
        let n2 = self.lmt5.n2.max(0) as usize;
        let io = self.io.as_mut().unwrap();
        io.pointi(&mut a.emt5[1..], &mut a.csmt5[1..], n2);
        io.otape = OTAPE3;
        self.cont_x(6, 0);
        let m = self.lmt5;
        let io = self.io.as_mut().unwrap();
        io.cardo(m.c1, m.c2, m.l1, m.l2, m.n1, m.n2);
        io.terpo(&self.nbtmt5[1..], &self.intmt5[1..], n1);
        io.pointo(&a.emt5[1..], &a.csmt5[1..], n2);
    }

    /// ENTRY OUTMT5(XY,YY,NY,MTMT5) with XY = X1, YY = Y1, NY = NP1.
    fn outmt5(&mut self, a: &mut Arr, mtmt5: i32) {
        let n2mt5 = self.lmt5.n2;
        if n2mt5 <= 0 {
            return;
        }
        let ny = self.np1;
        let (xy, yy) = (&a.x1, &a.y1);
        let mut nout1 = 1;
        while nout1 <= n2mt5 {
            if a.emt5[nout1 as usize] >= xy[1] {
                break;
            }
            nout1 += 1;
        }
        if nout1 > n2mt5 {
            return;
        }
        let mut ii = 1usize;
        let xylast = xy[ii];
        let yylast = yy[ii];
        let mut nout2 = nout1;
        let mut ended = false;
        'outer: while nout2 <= n2mt5 {
            let k = nout2 as usize;
            loop {
                if a.emt5[k] > xy[ii] {
                    if ii as i32 >= ny {
                        ended = true;
                        break 'outer;
                    }
                    ii += 1;
                    continue;
                }
                if a.emt5[k] == xy[ii] {
                    a.partmt5[k] = a.csmt5[k] * yy[ii];
                } else {
                    let yyterp = terpit(a.emt5[k], xylast, xy[ii], yylast, yy[ii], 2);
                    a.partmt5[k] = a.csmt5[k] * yyterp;
                }
                break;
            }
            nout2 += 1;
        }
        if ended {
            nout2 -= 1;
        } else {
            nout2 = n2mt5;
        }
        let io = self.io.as_mut().unwrap();
        io.otape = OTAPE3;
        io.h.mf = 3;
        io.h.mt = mtmt5;
        let n2out = (nout2 - nout1) + 1;
        self.cont_x(6, 0);
        let m = self.lmt5;
        let io = self.io.as_mut().unwrap();
        io.cardo(m.c1, m.c2, m.l1, m.l2, 1, n2out);
        io.terpo(&[n2out], &[2], 1);
        let s = nout1 as usize;
        io.pointo(&a.emt5[s..], &a.partmt5[s..], n2out.max(0) as usize);
        io.h.mf = 6;
        io.h.mt = 5;
    }

    /// CONT4(LTT), CONT5(NK), CONT12(NC), CONT14(NC), CONT15(NC),
    /// CONT9(NC), CONT3 for k = 0..6.
    fn cont_x(&mut self, k: usize, n: i32) {
        const UNITS: [i32; 7] = [OTAPE4, OTAPE5, OTAPE12, OTAPE14, OTAPE15, OTAPE9, OTAPE3];
        const MFS: [i32; 7] = [MF4, MF5, MF12, MF14, MF15, MF9, MF3];
        let lst = self.cont_lstmat[k];
        let hm = self.hmt5;
        let io = self.io.as_mut().unwrap();
        io.otape = UNITS[k];
        io.h.mf = MFS[k];
        if lst > 0 {
            io.outs(lst, MFS[k]);
        }
        if lst <= 0 || io.h.mat != lst {
            if lst > 0 {
                io.outf(lst);
                io.outm();
            }
            self.cont_lstmat[k] = io.h.mat;
        }
        if io.h.mat <= 0 {
            io.outt();
            return;
        }
        let (c1, c2) = (io.h.c1, io.h.c2);
        match k {
            0 => io.cardo(c1, c2, 0, n, 0, 0),
            1 => io.cardo(c1, c2, 0, 0, n, 0),
            2 => io.cardo(c1, c2, 1, 0, n, 0),
            3 => io.cardo(c1, c2, 1, 0, n, 0),
            4 | 5 => io.cardo(c1, c2, 0, 0, n, 0),
            _ => io.cardo(hm.c1, hm.c2, hm.l1, hm.l2, hm.n1, hm.n2),
        }
    }
}

// ---------------------------------------------------------------------
// Output of TAB1, TAB2 and LIST records (free functions: the arrays are
// borrowed apart from the state).

fn fixint(int: &mut [i32]) {
    for v in int.iter_mut() {
        let mut ii = *v;
        if ii > 10 {
            ii -= 10 * (ii / 10);
        }
        if !(1..=5).contains(&ii) {
            ii = 2;
        }
        *v = ii;
    }
}

/// CARDOUT.
fn cardout(
    io: &mut Endf,
    otape: i32,
    c1: f64,
    c2: f64,
    l1: i32,
    l2: i32,
    n1: i32,
    n2: i32,
    mf: i32,
) {
    io.otape = otape;
    io.h.mf = mf;
    io.cardo(c1, c2, l1, l2, n1, n2);
}

/// TAB1O. `x`, `y`, `nbt`, `int` start at element 1 (index 0 = X(1)).
#[allow(clippy::too_many_arguments)]
fn tab1o(
    io: &mut Endf,
    hi: &mut Hi,
    otape: i32,
    c1: f64,
    c2: f64,
    l1: i32,
    l2: i32,
    n1: i32,
    n2: i32,
    x: &[f64],
    y: &[f64],
    nbt: &[i32],
    int: &[i32],
    mf: i32,
) {
    if n1 <= 0 || n2 <= 0 {
        io.both(format!(
            " N1/N2={}{} Program ERROR in TAB1O",
            i(n1, 8),
            i(n2, 8)
        ));
        io.enderror();
    }
    let n1u = n1 as usize;
    let n2u = n2 as usize;
    let mut nbtout = [0i32; 100];
    let mut intout = [0i32; 100];
    for k in 0..n1u {
        nbtout[k] = nbt[k];
        // out of the caller's array (OUT1 passes a 1-element INTY): 2
        intout[k] = if k < int.len() { int[k] } else { 2 };
    }
    if nbtout[n1u - 1] != n2 {
        nbtout[n1u - 1] = n2;
    }
    fixint(&mut intout[..n1u]);
    io.otape = otape;
    io.h.mf = mf;
    let mut myorder = 0;
    for k in 2..=n2u {
        if x[k - 1] < x[k - 2] {
            if myorder == 0 {
                io.both(dash());
            }
            let l = format!(
                "    ERROR - Energy Order{}{}{} MF={} MT={}",
                i(k as i32 - 1, 8),
                dp(x[k - 2], 12, 5),
                dp(x[k - 1], 12, 5),
                i(io.h.mf, 2),
                i(io.h.mt, 3)
            );
            io.both(l);
            myorder += 1;
        }
    }
    io.cardo(c1, c2, l1, l2, n1, n2);
    io.terpo(&nbtout, &intout, n1u);
    io.pointo(x, y, n2u);
    let (mat, mfh, mth) = (io.h.mat, io.h.mf, io.h.mt);
    if (mfh == 4 || mfh == 14) && c2 > 0.0 {
        hi.i2x4 += 1;
        if hi.i2x4 == hi.n2x4 {
            io.maxie1(mat, mfh, mth);
            io.maxie2(c2, 1.0);
        }
    }
    if mfh == 5 || mfh == 9 {
        io.maxie1(mat, mfh, mth);
        io.maxie2(x[n2u - 1], y[n2u - 1]);
    }
    if (mfh == 5 || mfh == 15) && c2 > 0.0 {
        hi.i2x5 += 1;
        if hi.i2x5 == hi.n2x5 {
            io.maxie1(mat, mfh, mth);
            io.maxie2(c2, 1.0);
        }
    }
}

/// TAB2O.
#[allow(clippy::too_many_arguments)]
fn tab2o(
    io: &mut Endf,
    hi: &mut Hi,
    otape: i32,
    c1: f64,
    c2: f64,
    l1: i32,
    l2: i32,
    n1: i32,
    n2: i32,
    nbt: &[i32],
    int: &[i32],
    mf: i32,
) {
    if n1 <= 0 || n2 <= 0 {
        io.both(format!(
            " N1/N2={}{} Program ERROR in TAB2O",
            i(n1, 8),
            i(n2, 8)
        ));
        io.enderror();
    }
    let n1u = n1 as usize;
    let mut nbtout = [0i32; 100];
    let mut intout = [0i32; 100];
    nbtout[..n1u].copy_from_slice(&nbt[..n1u]);
    intout[..n1u].copy_from_slice(&int[..n1u]);
    if nbtout[n1u - 1] != n2 {
        nbtout[n1u - 1] = n2;
    }
    fixint(&mut intout[..n1u]);
    io.otape = otape;
    io.h.mf = mf;
    io.cardo(c1, c2, l1, l2, n1, n2);
    io.terpo(&nbtout, &intout, n1u);
    let (mat, mfh, mth) = (io.h.mat, io.h.mf, io.h.mt);
    if mfh == 9 || mfh == 12 {
        hi.n2x5 = -9999;
    }
    if (mfh == 4 || mfh == 14) && (hi.lastmat4 != mat || hi.lastmf4 != mfh || hi.lastmt4 != mth) {
        hi.lastmat4 = mat;
        hi.lastmf4 = mfh;
        hi.lastmt4 = mth;
        hi.n2x4 = n2;
        hi.i2x4 = 0;
    }
    if (mfh == 5 || mfh == 15) && (hi.lastmat5 != mat || hi.lastmf5 != mfh || hi.lastmt5 != mth) {
        hi.lastmat5 = mat;
        hi.lastmf5 = mfh;
        hi.lastmt5 = mth;
        hi.n2x5 = n2;
        hi.i2x5 = 0;
    }
}

/// LISTOUT.
#[allow(clippy::too_many_arguments)]
fn listout(
    io: &mut Endf,
    hi: &mut Hi,
    otape: i32,
    c1: f64,
    c2: f64,
    l1: i32,
    l2: i32,
    n1: i32,
    n2: i32,
    xlist: &[f64],
    mf: i32,
) {
    if n1 <= 0 {
        io.both(format!(" N1={} Program ERROR in LISTOUT", i(n1, 8)));
        io.enderror();
    }
    io.otape = otape;
    io.h.mf = mf;
    io.cardo(c1, c2, l1, l2, n1, n2);
    io.listo(xlist, n1 as usize);
    let (mat, mfh, mth) = (io.h.mat, io.h.mf, io.h.mt);
    if (mfh == 4 || mfh == 14) && c2 > 0.0 {
        hi.i2x4 += 1;
        if hi.i2x4 == hi.n2x4 {
            io.maxie1(mat, mfh, mth);
            io.maxie2(c2, 1.0);
        }
    }
}

/// A message between two dashed lines.
fn bx(s: &str) -> String {
    format!("{}\n{}\n{}", dash(), s, dash())
}
/// A message after a dashed line.
fn bx1(s: &str) -> String {
    format!("{}\n{}", dash(), s)
}

impl Sx {
    /// TAB1I into X1/Y1 (k = 1) or X3/Y3 (k = 3).
    fn tab1i(&mut self, a: &mut Arr, k: i32) -> (f64, f64, i32, i32) {
        let io = self.io.as_mut().unwrap();
        let (c1, c2, l1, l2, n1, n2) = io.cardi();
        if n2 > MAXPOINT as i32 {
            io.both(format!(
                " TAB1I Memory Exceeded...N2={} (MAX {})\n TAB1I Memory Exceeded...N2={} (MAX ",
                i(n1, 8),
                i(n2, 8),
                i(MAXPOINT as i32, 8)
            ));
            io.enderror();
        }
        io.elast = -1.0;
        let (x, y, nbt, int) = if k == 1 {
            (&mut a.x1, &mut a.y1, &mut self.nbt1, &mut self.int1)
        } else {
            (&mut a.x3, &mut a.y3, &mut self.nbt3, &mut self.int3)
        };
        let n1u = n1.max(0) as usize;
        io.terpi(&mut nbt[1..], &mut int[1..], n1u);
        io.terptest(&nbt[1..], &int[1..], n1, n2, 0);
        io.pointi(&mut x[1..], &mut y[1..], n2.max(0) as usize);
        if k == 1 {
            self.nr1 = n1;
            self.np1 = n2;
        } else {
            self.nr3 = n1;
            self.np3 = n2;
        }
        (c1, c2, l1, l2)
    }

    /// TAB2I into NBT2/INT2 (k = 2) or NBT4/INT4 (k = 4); returns C1..N2.
    fn tab2i(&mut self, k: i32) -> (f64, f64, i32, i32, i32, i32) {
        let io = self.io.as_mut().unwrap();
        let r = io.cardi();
        let (nbt, int) = if k == 2 {
            (&mut self.nbt2, &mut self.int2)
        } else {
            (&mut self.nbt4, &mut self.int4)
        };
        io.terpi(&mut nbt[1..], &mut int[1..], r.4.max(0) as usize);
        io.terptest(&nbt[1..], &int[1..], r.4, r.5, 0);
        if k == 2 {
            self.nr2 = r.4;
        } else {
            self.nr4 = r.4;
        }
        r
    }

    /// LISTIN into XLIST.
    fn listin(&mut self, a: &mut Arr) -> (f64, f64, i32, i32, i32, i32) {
        let io = self.io.as_mut().unwrap();
        let r = io.cardi();
        if r.4 > 600000 {
            io.both(format!(" LISTI Memory Exceeded...{} (MAX ", i(r.4, 6)));
            io.enderror();
        }
        io.listi(&mut a.xlist[1..], r.4.max(0) as usize);
        r
    }

    fn file6(&mut self, a: &mut Arr) {
        let h = self.io().h;
        self.izat = h.c1 as i32;
        self.awret = h.c2;
        if self.izat % 1000 != 0 {
            self.nzat = self.izat;
        } else {
            let iatdum = (self.awret + 0.5) as i32;
            self.nzat = self.izat + iatdum;
        }
        self.lctin = h.l2;
        self.nk = h.n1;
        self.lct = self.lctin;
        if self.lctin == 3 {
            self.lct = 2;
        }
        if h.mt == 5 {
            let nk = self.nk;
            self.cont_x(5, nk);
        }
        self.ni = 1;
        while self.ni <= self.nk {
            self.npt4 = 0;
            self.npt5 = 0;
            let (zap, _awp, lip, law) = self.tab1i(a, 1);
            self.lip = lip;
            self.law = law;
            self.izap = zap as i32;
            self.ipi = mypart(self.izai);
            self.ipo = mypart(self.izap);
            self.outer();
            match self.law {
                0 => {
                    self.next1();
                    self.testy(a);
                    self.stats();
                    self.test0();
                }
                1 => {
                    let r = self.tab2i(2);
                    self.lang = r.2;
                    self.lep = r.3;
                    self.ne = r.5;
                    self.next1();
                    self.testy(a);
                    self.teste();
                    self.stats();
                    self.ie = 1;
                    while self.ie <= self.ne {
                        let r = self.listin(a);
                        self.ei = r.1;
                        self.nd = r.2;
                        self.na = r.3;
                        self.nw = r.4;
                        self.nep = r.5;
                        self.test1(a);
                        self.ie += 1;
                    }
                    self.e20();
                }
                2 => {
                    let r = self.tab2i(2);
                    self.ne = r.5;
                    self.ie = 1;
                    while self.ie <= self.ne {
                        let r = self.listin(a);
                        self.ei = r.1;
                        self.lang = r.2;
                        self.nw = r.4;
                        self.nl = r.5;
                        if self.ie == 1 {
                            self.next1();
                            self.testy(a);
                            self.teste();
                            self.stats();
                        }
                        self.test2(a);
                        self.ie += 1;
                    }
                    self.e20();
                }
                3 => {
                    self.next1();
                    self.testy(a);
                    self.stats();
                    self.test3(a);
                }
                4 => {
                    self.next1();
                    self.testy(a);
                    self.stats();
                    self.test0();
                }
                5 => {
                    let r = self.tab2i(2);
                    self.lidp = r.2;
                    self.ne = r.5;
                    self.ie = 1;
                    while self.ie <= self.ne {
                        let r = self.listin(a);
                        self.ei = r.1;
                        self.ltp = r.2;
                        self.nw = r.4;
                        self.nl = r.5;
                        if self.ie == 1 {
                            self.next1();
                            self.testy(a);
                            self.teste();
                            self.stats();
                        }
                        self.test5(a);
                        self.ie += 1;
                    }
                    self.e20();
                }
                6 => {
                    self.io().cardi_ld();
                    self.next1();
                    self.testy(a);
                    self.stats();
                    if self.izai == 1 && (self.izap == 0 || self.izap == 1) {
                        self.lst(bx(" WARNING - Law= 6 Data is NOT Output by this Code"));
                    }
                }
                7 => {
                    let r = self.tab2i(2);
                    self.ne = r.5;
                    self.next1();
                    self.testy(a);
                    self.teste();
                    self.stats();
                    self.ie = 1;
                    while self.ie <= self.ne {
                        let r = self.tab2i(4);
                        self.ei = r.1;
                        self.nmu = r.5;
                        self.imu = 1;
                        while self.imu <= self.nmu {
                            let r = self.tab1i(a, 3);
                            self.xmu = r.1;
                            self.test7(a);
                            self.imu += 1;
                        }
                        self.ie += 1;
                    }
                    self.e20();
                }
                _ => {
                    self.next1();
                    let l = bx(&format!(
                        " WARNING: Law={} Assume Nu-Bar Data - Section Skipped",
                        i(self.law, 5)
                    ));
                    self.lst(l);
                    self.stats();
                    self.io().skips();
                    return;
                }
            }
            self.ni += 1;
        }
    }

    fn e20(&mut self) {
        if self.ei < E20MEV {
            let l = bx(&format!(
                " WARNING - Maximum Incident Energy={} eV (Expect at Least 20 MeV)",
                pe12(self.ei)
            ));
            self.lst(l);
        }
    }

    fn out1(&mut self, a: &mut Arr) {
        if self.imout <= 0 {
            return;
        }
        if self.imout != 2 && self.ipo == 2 {
            let np1 = self.np1.max(1) as usize;
            let mut ymin = a.y1[1];
            let mut ymax = a.y1[1];
            for k in 2..=np1 {
                if a.y1[k] < ymin {
                    ymin = a.y1[k];
                }
                if a.y1[k] > ymax {
                    ymax = a.y1[k];
                }
            }
            if !((ymax - ymin).abs() <= 0.001 * ymax) {
                let l = format!("{}\n WARNING - Energy Dependent Yield={} to {}\n           Expect Constant\n{}", dash(), pe(ymin), pe(ymax), dash());
                self.lst(l);
            } else {
                let iymin = ymin as i32;
                let ymax = iymin as f64;
                if (ymax - ymin).abs() > 0.001 * ymax {
                    let l = bx(&format!(
                        " WARNING - Yield={} (Expect Integer Yield)",
                        pe(ymin)
                    ));
                    self.lst(l);
                }
            }
        }
        let xy = [a.x1[1], a.x1[self.np1.max(1) as usize]];
        let yy = [1.0, 1.0];
        let nbty = [self.np1];
        let inty = [2];
        if self.imout < 2 {
            self.cont_x(2, 1);
            let io = self.io.as_mut().unwrap();
            tab1o(
                io,
                &mut self.hi,
                OTAPE12,
                0.0,
                0.0,
                0,
                1,
                self.nr1,
                self.np1,
                &a.x1[1..],
                &a.y1[1..],
                &self.nbt1[1..],
                &inty,
                MF12,
            );
            self.cont_x(3, 1);
            self.cont_x(4, 1);
            let io = self.io.as_mut().unwrap();
            tab1o(
                io,
                &mut self.hi,
                OTAPE15,
                0.0,
                0.0,
                0,
                1,
                1,
                2,
                &xy,
                &yy,
                &nbty,
                &inty,
                MF15,
            );
            let n2 = self.nbt2[self.nr2.max(1) as usize];
            tab2o(
                io,
                &mut self.hi,
                OTAPE15,
                0.0,
                0.0,
                0,
                0,
                self.nr2,
                n2,
                &self.nbt2[1..],
                &self.int2[1..],
                MF15,
            );
            return;
        }
        let mut ltt = 2;
        if self.law == 1 && self.lang == 1 {
            ltt = 1;
        }
        if self.law == 3 {
            ltt = 0;
        }
        if self.law == 2 && self.lang == 0 {
            ltt = 1;
        }
        if self.law == 5 && self.ltp <= 2 {
            ltt = 1;
        }
        let li = if ltt == 0 { 1 } else { 0 };
        self.cont_x(0, ltt);
        let io = self.io.as_mut().unwrap();
        let c2h = io.h.c2;
        cardout(io, OTAPE4, 0.0, c2h, li, self.lct, 0, 0, MF4);
        if ltt != 0 {
            let n2 = self.nbt2[self.nr2.max(1) as usize];
            tab2o(
                io,
                &mut self.hi,
                OTAPE4,
                0.0,
                0.0,
                0,
                0,
                self.nr2,
                n2,
                &self.nbt2[1..],
                &self.int2[1..],
                MF4,
            );
        }
        if self.imout < 3 {
            return;
        }
        self.cont_x(1, 1);
        let io = self.io.as_mut().unwrap();
        tab1o(
            io,
            &mut self.hi,
            OTAPE5,
            0.0,
            0.0,
            0,
            1,
            1,
            2,
            &xy,
            &yy,
            &nbty,
            &inty,
            MF5,
        );
        let n2 = self.nbt2[self.nr2.max(1) as usize];
        tab2o(
            io,
            &mut self.hi,
            OTAPE5,
            0.0,
            0.0,
            0,
            0,
            self.nr2,
            n2,
            &self.nbt2[1..],
            &self.int2[1..],
            MF5,
        );
    }

    /// CM2LAB on X4/Y4 (k = 4) or X5/Y5 (k = 5).
    fn cm2lab(&mut self, a: &mut Arr, k: i32) {
        if self.lct != 2 {
            return;
        }
        let mut ratcm = 1.0 / (self.awret + 1.0);
        ratcm *= ratcm;
        let ecm = self.ei * ratcm;
        let (x, y, nbt, int, nr, np) = if k == 4 {
            (
                &mut a.x4, &mut a.y4, &self.nbt4, &self.int4, self.nr4, self.npt4,
            )
        } else {
            (
                &mut a.x5, &mut a.y5, &self.nbt3, &self.int3, self.nr3, self.npt5,
            )
        };
        let np = np.max(0) as usize;
        for j in 1..=np {
            x[j] += ecm;
        }
        let xintep = xint2(x, y, nbt, int, nr);
        renorm(y, np, xintep);
        if x[np] > self.ei {
            let mut f = [b' '; 33];
            out9(x[np], &mut f[0..11]);
            out9(self.ei, &mut f[11..22]);
            out9(ecm, &mut f[22..33]);
            let mut l = format!("{}\n WARNING: Highest Emission Energy=", dash()).into_bytes();
            l.extend_from_slice(&f[0..11]);
            l.extend_from_slice(b" eV\n          Exceeds Incident Energy=");
            l.extend_from_slice(&f[11..22]);
            l.extend_from_slice(b" eV\n          Center-of-Mass Energy  =");
            l.extend_from_slice(&f[22..33]);
            l.extend_from_slice(format!(" eV\n{}", dash()).as_bytes());
            self.lst(&l);
        }
    }

    fn ohmann(&mut self) {
        const IZATAB: [i32; 6] = [1, 1001, 1002, 1003, 2003, 2004];
        const BRATAB: [f64; 6] = [0.0, 0.0, 2.22, 8.48, 7.72, 28.3];
        const AMTAB: [f64; 6] = [1.0, 1.0, 1.0, 1.0, 1.0, 0.0];
        const BMTAB: [f64; 6] = [0.5, 1.0, 1.0, 1.0, 1.0, 2.0];
        const AWRTAB: [f64; 6] = [1.008665, 1.007825, 2.014102, 3.016050, 3.016030, 4.002603];
        let mut ip1 = 0usize;
        let mut ip2 = 0usize;
        for k in 0..6 {
            if self.izai == IZATAB[k] {
                ip1 = k + 1;
            }
            if self.izap == IZATAB[k] {
                ip2 = k + 1;
            }
        }
        if !(ip1 > 0 && ip2 > 0) {
            let l = format!(
                "{}\n Projectile={} Emitted={} Cannot Define Kalbach-Mann\n Parameters for this Combination - Will use Neutron Parameters\n{}",
                dash(),
                i(self.izai, 7),
                i(self.izap, 7),
                dash()
            );
            self.lst(l);
            if ip1 == 0 {
                ip1 = 1;
            }
            if ip2 == 0 {
                ip1 = 2;
            }
        }
        // an index 0 (outside the tables in the Fortran) is taken as 0
        let t = |tab: &[f64; 6], k: usize| if k == 0 { 0.0 } else { tab[k - 1] };
        let mut ratcm = self.awret / (self.awret + t(&AWRTAB, ip1) / AWRTAB[0]);
        ratcm *= ratcm;
        self.oh_ratcm = ratcm;
        let breaka = t(&BRATAB, ip1);
        let breakb = t(&BRATAB, ip2);
        self.oh_ambm = t(&AMTAB, ip1) * t(&BMTAB, ip2);
        let iza = self.nzat / 1000;
        let iaa = self.nzat - 1000 * iza;
        let ina = iaa - iza;
        let aa = iaa as f64;
        let za2 = (iza * iza) as f64;
        let cnmza = ((ina - iza) * (ina - iza)) as f64 / aa;
        let izac = self.nzat + self.izai;
        let izc = izac / 1000;
        let iac = izac - 1000 * izc;
        let inc = iac - izc;
        let ac = iac as f64;
        let zc2 = (izc * izc) as f64;
        let cnmzc = ((inc - izc) * (inc - izc)) as f64 / ac;
        let izab = izac - self.izap;
        let izb = izab / 1000;
        let iab = izab - 1000 * izb;
        let inb = iab - izb;
        let ab = iab as f64;
        let zb2 = (izb * izb) as f64;
        let cnmzb = ((inb - izb) * (inb - izb)) as f64 / ab;
        let con1 = 1.0 / 3.0;
        let aa13 = crate::fmath::pow(aa, con1);
        let ab13 = crate::fmath::pow(ab, con1);
        let ac13 = crate::fmath::pow(ac, con1);
        self.oh_sa = 15.68 * (ac - aa) - 28.07 * (cnmzc - cnmza) - 18.56 * (ac / ac13 - aa / aa13)
            + 33.22 * (cnmzc / ac13 - cnmza / aa13)
            - 0.717 * (zc2 / ac13 - za2 / aa13)
            + 1.211 * (zc2 / ac - za2 / aa)
            - breaka;
        self.oh_sb = 15.68 * (ac - ab) - 28.07 * (cnmzc - cnmzb) - 18.56 * (ac / ac13 - ab / ab13)
            + 33.22 * (cnmzc / ac13 - cnmzb / ab13)
            - 0.717 * (zc2 / ac13 - zb2 / ab13)
            + 1.211 * (zc2 / ac - zb2 / ab)
            - breakb;
    }

    fn hemann(&mut self) {
        let eimev = 1.0e-6 * self.oh_ratcm * self.ei;
        let epmev = 1.0e-6 * self.ep;
        let ea = eimev + self.oh_sa;
        let eb = epmev + self.oh_sb;
        let mut xkm1 = eb;
        let mut xkm3 = eb;
        if ea > 41.0 {
            xkm3 = 41.0 * eb / ea;
            if ea > 130.0 {
                xkm1 = 130.0 * eb / ea;
            }
        }
        let x2 = xkm3 * xkm3;
        let a = xkm1 * (4.0e-2 + 1.8e-6 * xkm1 * xkm1) + 6.7e-7 * self.oh_ambm * (x2 * x2);
        self.oh_a = a;
        let aa = a * a;
        let fnorm = if aa < 1.0e-2 {
            0.5 / (((((aa / 72.0 + aa) / 42.0 + aa) / 20.0) + aa) / 3.0 + 2.0)
        } else {
            let akmexp = crate::fmath::exp(a);
            0.5 * a / (akmexp - 1.0 / akmexp)
        };
        self.oh_fnorm1 = fnorm * (1.0 + self.rkm);
        self.oh_fnorm2 = fnorm * (1.0 - self.rkm);
    }

    fn gomann(&mut self) {
        let arg = self.oh_a * self.xmu;
        let bkmexp = crate::fmath::exp(arg);
        self.fkm = self.oh_fnorm1 * bkmexp + self.oh_fnorm2 / bkmexp;
    }

    fn testy(&mut self, a: &mut Arr) {
        let io = self.io.as_mut().unwrap();
        check1(
            io,
            self.ei,
            self.ep,
            &a.x1,
            &a.y1,
            &mut self.nbt1,
            &mut self.int1,
            self.nr1,
            self.np1,
            1,
        );
        let mut ymin = a.y1[1];
        let mut ymax = a.y1[1];
        for k in 1..=self.np1.max(0) as usize {
            if a.y1[k] < ymin {
                ymin = a.y1[k];
            }
            if a.y1[k] > ymax {
                ymax = a.y1[k];
            }
        }
        let ipo = self.ipo as usize;
        if (ymax - ymin).abs() <= 0.001 * ymax {
            self.nyield[ipo][1] += 1;
        }
        if (ymax - ymin).abs() > 0.001 * ymax {
            self.nyield[ipo][2] += 1;
        }
        if self.io().h.mt == 5 {
            let io = self.io.as_mut().unwrap();
            tab1o(
                io,
                &mut self.hi,
                OTAPE9,
                0.0,
                0.0,
                self.izap,
                self.lip,
                self.nr1,
                self.np1,
                &a.x1[1..],
                &a.y1[1..],
                &self.nbt1[1..],
                &self.int1[1..],
                MF9,
            );
            let mtmt5 = match self.izap {
                1 => 4,
                2 => 16,
                1001 => 103,
                1002 => 104,
                1003 => 105,
                2003 => 106,
                2004 => 107,
                0 => 102,
                _ => 0,
            };
            if mtmt5 > 0 {
                self.outmt5(a, mtmt5);
            }
        }
    }

    /// TEST0 and TEST4.
    fn test0(&mut self) {
        if self.izai != 1 {
            return;
        }
        if self.izap == 0 || self.izap == 1 {
            let l = bx(&format!(
                " WARNING: Law={} Assume Nu-Bar Data - Section Skipped",
                i(self.law, 5)
            ));
            self.lst(l);
        }
    }

    fn test1(&mut self, a: &mut Arr) {
        self.checke();
        let ei = self.ei;
        if self.ie <= 1 {
            if self.ipo != 1 && self.nd > 1 {
                let l = bx(&format!(
                    " E={} ND={} (More than 1 Discrete Energy)",
                    pe(ei),
                    i(self.nd, 5)
                ));
                self.lst(l);
            }
            if self.nd > 0 && self.nep != self.nd {
                let l = bx(&format!(
                    " E={} ND={} NEP={} (Discrete and Continuous Distributions Mixed)",
                    pe(ei),
                    i(self.nd, 5),
                    i(self.nep, 5)
                ));
                self.lst(l);
            }
            if self.nd == 0 && self.nep < 2 {
                let l = bx(&format!(
                    " E={} NEP={} (No Secondary Energy Range)",
                    pe(ei),
                    i(self.nep, 5)
                ));
                self.lst(l);
            }
            self.nall = if self.na != 0 { 1 } else { 0 };
            self.ndall = 0;
            if self.nd > 0 && self.nd == self.nep {
                self.ndall = 1;
            }
            if self.nd > 0 && self.nd != self.nep {
                self.ndall = 2;
            }
            if self.imout != 0 {
                self.out1(a);
            }
            if self.lang == 2 {
                if self.na != 1 {
                    let l = bx(&format!(
                        " E={} LANG/NA={}{} (Expect NA=1)",
                        pe(ei),
                        i(self.lang, 5),
                        i(self.na, 5)
                    ));
                    self.lst(l);
                }
                if self.izat % 1000 == 0 {
                    let l = bx(&format!(
                        " Expect Kalbach-Mann ONLY for Isotopes\n For Actual ZA={} Will Use Dummy ZA={} to define Parameters",
                        i(self.izat, 6),
                        i(self.nzat, 6)
                    ));
                    self.lst(l);
                }
                if self.lct != 2 {
                    self.lst(bx(" Expect Kalbach-Mann ONLY in c.m. System"));
                }
                self.ohmann();
            }
            self.langx = self.lang;
            if !(self.lang == 1 || self.lang == 2 || (11..=15).contains(&self.lang)) {
                if self.langx >= 11 {
                    self.langx -= 10 * (self.langx / 10);
                }
                if self.langx < 1 || self.langx > 5 {
                    self.langx = 2;
                }
                let l = bx(&format!(
                    " LANG={} (Expect 1, 2 or 11 to 15. Will Use{})",
                    i(self.lang, 6),
                    i(self.langx, 6)
                ));
                self.lst(l);
            }
        }
        self.lepx = self.lep;
        if !(1..=5).contains(&self.lep) {
            if self.lepx >= 11 {
                self.lepx -= 10 * (self.lepx / 10);
            }
            if self.lepx < 1 || self.lepx > 5 {
                self.lepx = 2;
            }
            let l = bx(&format!(
                " LEP={} (Expect 1 to 5. WILL USE{})",
                i(self.lep, 6),
                i(self.lepx, 6)
            ));
            self.lst(l);
        }
        self.nap2 = self.na + 2;
        self.nwx = self.nep * self.nap2;
        if self.nw != self.nwx {
            let l = bx(&format!(
                " E={} NW/NEP/NA={}{}{} (Expect NW = NEP*(NA+2))",
                pe(ei),
                i(self.nw, 5),
                i(self.nep, 5),
                i(self.na, 5)
            ));
            self.lst(l);
        }
        if self.nep < self.nd {
            let l = bx(&format!(
                " E={} NEP/ND={}{} (expect NEP.ge.ND)",
                pe(ei),
                i(self.nep, 5),
                i(self.nd, 5)
            ));
            self.lst(l);
        }
        let ipo = self.ipo as usize;
        let nallx = if self.na != 0 { 1 } else { 0 };
        if nallx != self.nall {
            self.nall = 2;
        }
        if self.ie == self.ne {
            self.nangle[ipo][(self.nall + 1) as usize] += 1;
        }
        let mut ndallx = 0;
        if self.nd > 0 && self.nd == self.nep {
            ndallx = 1;
        }
        if self.nd > 0 && self.nd != self.nep {
            ndallx = 2;
        }
        if ndallx != self.ndall {
            self.ndall = 2;
        }
        if self.ie == self.ne {
            self.ndist[ipo][(self.ndall + 1) as usize] += 1;
        }
        if self.nw != self.nwx {
            return;
        }
        self.npt4 = 0;
        self.npt5 = 0;
        self.nr4 = 1;
        self.nbt4[1] = self.nep;
        self.int4[1] = self.lepx;
        if self.lang == 2 {
            self.nr3 = 1;
            self.np3 = 41;
            self.nbt3[1] = self.np3;
            self.int3[1] = 4;
            let mut ii = -self.np3 / 2;
            let dmu = (-ii) as f64;
            for k in 1..=self.np3 as usize {
                a.x3[k] = ii as f64;
                a.x3[k] /= dmu;
                ii += 1;
            }
            a.x3[self.np3 as usize] = 1.0;
        }
        let nap2 = self.nap2;
        let ntrip = if nap2 > 0 {
            (self.nw - 1 + nap2) / nap2
        } else {
            0
        };
        let mut ix = 1i32;
        for _ in 0..ntrip.max(0) {
            let iu = ix as usize;
            self.npt4 += 1;
            self.ep = a.xlist[iu];
            self.f0 = a.xlist[iu + 1];
            if self.f0 != 0.0 && !(self.f0 > 0.0) {
                let l = bx(&format!(
                    " E={} EP={} F0={} (F0 Negative Set=0)",
                    pe(ei),
                    pe(self.ep),
                    pe(self.f0)
                ));
                self.lst(l);
                self.f0 = 0.0;
            }
            let n4 = self.npt4 as usize;
            a.x4[n4] = self.ep.abs();
            a.y4[n4] = self.f0;
            if self.ep < 0.0 {
                let l = bx(&format!(" E={} EP={} (Negative EP)", pe(ei), pe(self.ep)));
                self.lst(l);
            }
            self.ep = 0.0; // EP=EPLST (always 0)
            let mut lab;
            if self.na <= 0 {
                if self.lang != 1 {
                    self.np3 = 2;
                    a.x3[1] = -1.0;
                    a.y3[1] = 0.5;
                    a.x3[2] = 1.0;
                    a.y3[2] = 0.5;
                    self.nbt3[1] = 2;
                    self.int3[1] = self.langx;
                    self.nr3 = 1;
                    lab = 170;
                } else {
                    self.np3 = 1;
                    a.x3[1] = 1.0;
                    a.y3[1] = 0.0;
                    self.nbt3[1] = 1;
                    self.int3[1] = 2;
                    self.nr3 = 1;
                    lab = 140;
                }
            } else {
                let i2 = ix + 2;
                let i3 = ix + 1 + self.na;
                if self.lang >= 11 {
                    let na2 = self.na / 2;
                    if na2 > self.maxmu[ipo] {
                        self.maxmu[ipo] = na2;
                    }
                    self.lsttab(a, i2, i3, self.langx);
                    lab = 170;
                } else if self.lang == 1 {
                    self.np3 = 0;
                    for k in i2..=i3 {
                        self.np3 += 1;
                        a.x3[self.np3 as usize] = self.np3 as f64;
                        a.y3[self.np3 as usize] = a.xlist[k as usize];
                    }
                    self.nbt3[1] = self.np3;
                    self.int3[1] = 2;
                    self.nr3 = 1;
                    let mut f0 = self.f0;
                    let np3 = self.np3;
                    self.checkl(&mut f0, &mut a.y3, 1, np3, 1);
                    self.f0 = f0;
                    lab = 140;
                } else if self.lang == 2 {
                    self.rkm = a.xlist[i2 as usize];
                    if self.rkm < 0.0 || self.rkm > 1.0 {
                        let l = bx(&format!(
                            " E={} EP={} R={} (Expect 0 TO 1)",
                            pe(ei),
                            pe(self.ep),
                            pe(self.rkm)
                        ));
                        self.lst(l);
                    }
                    self.hemann();
                    for k in 1..=self.np3.max(0) as usize {
                        self.xmu = a.x3[k];
                        self.gomann();
                        a.y3[k] = self.fkm;
                    }
                    lab = 170;
                } else {
                    lab = 210;
                }
            }
            if lab == 140 {
                let io = self.io.as_mut().unwrap();
                check1(
                    io,
                    self.ei,
                    self.ep,
                    &a.x3,
                    &a.y3,
                    &mut self.nbt3,
                    &mut self.int3,
                    self.nr3,
                    self.np3,
                    5,
                );
                lab = 190;
            }
            if lab == 170 {
                let io = self.io.as_mut().unwrap();
                check1(
                    io,
                    self.ei,
                    self.ep,
                    &a.x3,
                    &a.y3,
                    &mut self.nbt3,
                    &mut self.int3,
                    self.nr3,
                    self.np3,
                    4,
                );
                let xintmu = xint2(&a.x3, &a.y3, &self.nbt3, &self.int3, self.nr3);
                if (xintmu - 1.0).abs() > ERROK {
                    let l = bx(&format!(
                        " E={} EP={} Integral={} (Expect Integral=1)",
                        pe(ei),
                        pe(self.ep),
                        pe(xintmu)
                    ));
                    self.lst(l);
                }
                for k in 1..=self.np3.max(0) as usize {
                    a.y3[k] *= self.f0;
                }
                lab = 190;
            }
            if lab == 190 {
                if self.npt4 > 1 {
                    self.merge2(a);
                } else {
                    self.merge1(a);
                }
            }
            ix += nap2;
        }
        if self.npt4 <= 1 {
            for k in 1..=self.np3.max(0) as usize {
                a.x5[k] = a.x3[k];
                a.y5[k] = a.y3[k];
            }
            self.npt4 = 3;
            self.nr4 = 1;
            self.int4[1] = 2;
            self.nbt4[1] = self.npt4;
            self.ep = self.ep.abs();
            if !(self.ep > 0.0) {
                let l = bx(&format!(
                    " E={} EP={} (Discrete Energy NOT Positive)",
                    pe(ei),
                    pe(self.ep)
                ));
                self.lst(l);
                self.ep = 1.0;
            }
            let dep = 0.001 * self.ep;
            a.x4[1] = self.ep - dep;
            a.x4[2] = self.ep;
            a.x4[3] = self.ep + dep;
            a.y4[1] = 0.0;
            a.y4[2] = self.f0 / dep;
            a.y4[3] = 0.0;
        }
        if self.imout == 1 {
            sortd(&mut a.x4, &mut a.y4, self.npt4);
        }
        {
            let io = self.io.as_mut().unwrap();
            shole(
                io, self.ei, &a.x4, &mut a.y4, &self.nbt4, &self.int4, self.nr4,
            );
        }
        let xintep = xint2(&a.x4, &a.y4, &self.nbt4, &self.int4, self.nr4);
        if self.ipo != 1 {
            if (xintep - 1.0).abs() > ERROK {
                let l = bx(&format!(
                    " E={} Spectrum Integral={} (Expect Integral=1)",
                    pe(ei),
                    pe(xintep)
                ));
                self.lst(l);
            }
            renorm(&mut a.y4, self.npt4.max(0) as usize, xintep);
        }
        let np3 = self.np3;
        if self.lang == 1 {
            renorm(&mut a.y5, np3.max(0) as usize, xintep);
            let mut f0u = F0UNIT;
            self.checkl(&mut f0u, &mut a.y5, 1, np3, 5);
        } else {
            {
                let io = self.io.as_mut().unwrap();
                ahole(
                    io, self.ei, &a.x5, &mut a.y5, &self.nbt3, &self.int3, self.nr3,
                );
            }
            let xintmu = xint2(&a.x5, &a.y5, &self.nbt3, &self.int3, self.nr3);
            if (xintmu - 1.0).abs() > ERROK {
                let l = bx(&format!(
                    " E={} Angular Integral={} (Expect Integral=1)",
                    pe(ei),
                    pe(xintmu)
                ));
                self.lst(l);
            }
            renorm(&mut a.y5, np3.max(0) as usize, xintmu);
        }
        if self.imout < 1 {
            return;
        }
        let io = self.io.as_mut().unwrap();
        if self.imout == 1 {
            tab1o(
                io,
                &mut self.hi,
                OTAPE15,
                0.0,
                ei,
                0,
                0,
                self.nr4,
                self.npt4,
                &a.x4[1..],
                &a.y4[1..],
                &self.nbt4[1..],
                &self.int4[1..],
                MF15,
            );
            return;
        }
        if self.lang != 1 {
            tab1o(
                io,
                &mut self.hi,
                OTAPE4,
                0.0,
                ei,
                0,
                0,
                self.nr3,
                self.np3,
                &a.x5[1..],
                &a.y5[1..],
                &self.nbt3[1..],
                &self.int3[1..],
                MF4,
            );
        }
        if self.lang == 1 {
            listout(
                io,
                &mut self.hi,
                OTAPE4,
                0.0,
                ei,
                0,
                0,
                self.np3,
                0,
                &a.y5[1..],
                MF4,
            );
        }
        if self.imout != 3 {
            return;
        }
        let mut n2 = self.npt4.max(0) as usize;
        highend(
            &mut a.x4[1..],
            &mut a.y4[1..],
            &mut self.nbt4[1..],
            &self.int4[1..],
            self.nr4.max(0) as usize,
            &mut n2,
        );
        self.npt4 = n2 as i32;
        self.cm2lab(a, 4);
        let io = self.io.as_mut().unwrap();
        tab1o(
            io,
            &mut self.hi,
            OTAPE5,
            0.0,
            ei,
            0,
            0,
            self.nr4,
            self.npt4,
            &a.x4[1..],
            &a.y4[1..],
            &self.nbt4[1..],
            &self.int4[1..],
            MF5,
        );
    }

    fn test2(&mut self, a: &mut Arr) {
        let ei = self.ei;
        self.npt4 += 1;
        a.x4[self.npt4 as usize] = ei;
        if self.ie == 1 && self.imout != 0 {
            self.out1(a);
        }
        self.nwx = self.nl;
        if self.lang > 0 {
            self.nwx = self.nl + self.nl;
        }
        if self.nw != self.nwx {
            let l = format!(
                "{}\n E={} NW/NL/LANG={}{}{}\n (Expect NW ={})\n{}",
                dash(),
                pe(ei),
                i(self.nw, 5),
                i(self.nl, 5),
                i(self.lang, 5),
                i(self.nwx, 6),
                dash()
            );
            self.lst(l);
            return;
        }
        self.langx = self.lang;
        if !(0..=5).contains(&self.lang) {
            if self.langx >= 11 {
                self.langx -= 10 * (self.langx / 10);
            }
            if self.langx < 1 || self.langx > 5 {
                self.langx = 2;
            }
        }
        if self.imout >= 2 {
            if self.ie == 1 {
                self.lang1 = self.lang;
            }
            if self.lang1 > 0 && self.lang != self.lang1 {
                self.lang1 = 0;
                self.lst(bx(
                    " Both Tabulated and Legendre Data - ENDF/B Output Incorrect",
                ));
            }
        }
        if self.lang == 0 {
            let mut f0u = F0UNIT;
            let nw = self.nw;
            self.checkl(&mut f0u, &mut a.xlist, 1, nw, 2);
            if self.imout >= 2 {
                let io = self.io.as_mut().unwrap();
                listout(
                    io,
                    &mut self.hi,
                    OTAPE4,
                    0.0,
                    ei,
                    0,
                    0,
                    self.nw,
                    0,
                    &a.xlist[1..],
                    MF4,
                );
            }
            return;
        }
        let nw = self.nw;
        self.lsttab(a, 1, nw, self.langx);
        let io = self.io.as_mut().unwrap();
        check1(
            io,
            self.ei,
            self.ep,
            &a.x3,
            &a.y3,
            &mut self.nbt3,
            &mut self.int3,
            self.nr3,
            self.np3,
            4,
        );
        let xintmu = xint2(&a.x3, &a.y3, &self.nbt3, &self.int3, self.nr3);
        if self.ipo != 1 {
            if (xintmu - 1.0).abs() > ERROK {
                let l = bx(&format!(
                    " E={} Integral={} (Expect Integral=1)",
                    pe(ei),
                    pe(xintmu)
                ));
                self.lst(l);
            }
            renorm(&mut a.y3, self.np3.max(0) as usize, xintmu);
        }
        let ipo = self.ipo as usize;
        if self.nl > self.maxmu[ipo] {
            self.maxmu[ipo] = self.nl;
        }
        if self.imout >= 2 {
            let io = self.io.as_mut().unwrap();
            tab1o(
                io,
                &mut self.hi,
                OTAPE4,
                0.0,
                ei,
                0,
                0,
                self.nr3,
                self.np3,
                &a.x3[1..],
                &a.y3[1..],
                &self.nbt3[1..],
                &self.int3[1..],
                MF4,
            );
        }
    }

    fn test3(&mut self, a: &mut Arr) {
        if self.imout == 2 {
            self.out1(a);
        }
    }

    fn test5(&mut self, a: &mut Arr) {
        let ei = self.ei;
        self.npt4 += 1;
        a.x4[self.npt4 as usize] = ei;
        if self.izai == 1 && (self.izap == 0 || self.izap == 1) {
            let l = bx(&format!(
                " WARNING: Law={} Assume Nu-Bar Data - Section Skipped",
                i(self.law, 5)
            ));
            self.lst(l);
        }
        self.checke();
        self.ltpx = self.ltp;
        if !(self.ltp == 1 || self.ltp == 2 || (11..=15).contains(&self.ltp)) {
            if self.ltpx >= 11 {
                self.ltpx -= 10 * (self.ltpx / 10);
            }
            if self.ltpx < 1 || self.ltpx > 5 {
                self.ltpx = 2;
            }
            let l = bx(&format!(
                " LTP={} (Expect 1, 2 or 11 to 15. WILL USE{})",
                i(self.ltp, 6),
                i(self.ltpx, 6)
            ));
            self.lst(l);
        }
        if self.izai == self.izat && self.lidp != 1 {
            let l = bx1(&format!(
                " LIDP={} (Expect 1 when ZAP = ZA)",
                i(self.lidp, 5)
            ));
            self.lst(l);
        }
        if self.izai != self.izat && self.lidp != 0 {
            let l = bx1(&format!(
                " LIDP={} (Expect 0 when ZAP NOT = ZA)",
                i(self.lidp, 5)
            ));
            self.lst(l);
        }
        let nl = self.nl;
        if self.ltp == 1 && self.lidp == 0 {
            self.nwx = 4 * nl + 3;
        }
        if self.ltp == 1 && self.lidp == 1 {
            self.nwx = 3 * nl + 3;
        }
        if self.ltp == 2 {
            self.nwx = nl + 1;
        }
        if self.ltp > 2 {
            self.nwx = 2 * nl;
        }
        let nw = self.nw;
        if nw != self.nwx {
            let l = format!(
                "{}\n E={} NW/NL/LTP/LIDP={}{}{}{}\n (Expect NW ={})\n{}",
                dash(),
                pe(ei),
                i(nw, 5),
                i(nl, 5),
                i(self.ltp, 5),
                i(self.lidp, 5),
                i(self.nwx, 6),
                dash()
            );
            self.lst(l);
            return;
        }
        if self.ltp == 2 {
            let mut c0 = a.xlist[1];
            self.checkl(&mut c0, &mut a.xlist, 2, nw, 4);
            return;
        }
        if self.ltp < 2 {
            let nlp1 = if self.lidp == 0 { nl + nl + 1 } else { nl + 1 };
            let mut b0 = a.xlist[1];
            self.checkl(&mut b0, &mut a.xlist, 2, nlp1, 3);
            self.checkl(&mut b0, &mut a.xlist, nlp1 + 1, nw, 6);
            return;
        }
        let x1 = a.xlist[1];
        let xn = a.xlist[(nw - 1).max(0) as usize];
        if self.lidp != 0 {
            if x1 != 0.0 || xn != 1.0 {
                let l = bx1(&format!(
                    " E={} Cos={} to {} (Expect 0 TO +1)",
                    pe(ei),
                    pe(x1),
                    pe(xn)
                ));
                self.lst(l);
            }
        } else if x1 != -1.0 || xn != 1.0 {
            let l = bx1(&format!(
                " E={} Cos={} to {} (Expect -1 TO +1)",
                pe(ei),
                pe(x1),
                pe(xn)
            ));
            self.lst(l);
        }
        self.lsttab(a, 1, nw, self.ltpx);
        let io = self.io.as_mut().unwrap();
        check1(
            io,
            self.ei,
            self.ep,
            &a.x3,
            &a.y3,
            &mut self.nbt3,
            &mut self.int3,
            self.nr3,
            self.np3,
            4,
        );
        let xintmu = xint2(&a.x3, &a.y3, &self.nbt3, &self.int3, self.nr3);
        if self.ipo != 1 && (xintmu - 1.0).abs() > ERROK {
            let l = bx(&format!(
                " E={} Integral={} (Expect Integral=1)",
                pe(ei),
                pe(xintmu)
            ));
            self.lst(l);
        }
        let ipo = self.ipo as usize;
        if nl > self.maxmu[ipo] {
            self.maxmu[ipo] = nl;
        }
    }

    fn test7(&mut self, a: &mut Arr) {
        let ei = self.ei;
        let ipo = self.ipo as usize;
        if self.imu == 1 {
            self.checke();
            if self.ie == 1 && self.imout != 0 {
                self.out1(a);
            }
            self.npt4 = 0;
            self.npt5 = 0;
            if self.nmu > self.maxmu[ipo] {
                self.maxmu[ipo] = self.nmu;
            }
            let io = self.io.as_mut().unwrap();
            check2(io, &mut self.nbt4, &mut self.int4, self.nr4, self.nmu, 4);
            self.merge1(a);
        }
        if self.xmu.abs() > 1.0 {
            let l = bx(&format!(
                " E={} Cos={} (Cos NOT -1 to +1)",
                pe(ei),
                pe(self.xmu)
            ));
            self.lst(l);
        }
        if self.imu > 1 && self.xmu <= self.xmulst {
            let l = format!(
                "{}\n Cosines NOT in Ascending Order\n E={} Cos={}{}\n{}",
                dash(),
                pe(ei),
                pe(self.xmu),
                pe(self.xmulst),
                dash()
            );
            self.lst(l);
        }
        self.xmulst = self.xmu;
        let io = self.io.as_mut().unwrap();
        check1(
            io,
            self.ei,
            self.ep,
            &a.x3,
            &a.y3,
            &mut self.nbt3,
            &mut self.int3,
            self.nr3,
            self.np3,
            2,
        );
        let xintep = xint2(&a.x3, &a.y3, &self.nbt3, &self.int3, self.nr3);
        self.npt4 = self.imu;
        a.x4[self.npt4 as usize] = self.xmu;
        a.y4[self.npt4 as usize] = xintep;
        if self.imu != 1 {
            self.merge2(a);
        }
        if self.imu != self.nmu {
            return;
        }
        {
            let io = self.io.as_mut().unwrap();
            ahole(
                io, self.ei, &a.x4, &mut a.y4, &self.nbt4, &self.int4, self.nr4,
            );
        }
        let sum4 = xint2(&a.x4, &a.y4, &self.nbt4, &self.int4, self.nr4);
        if (sum4 - 1.0).abs() > ERROK {
            let l = bx(&format!(
                " E={} Angular Integral={} (Expect Integral=1)",
                pe(ei),
                pe(sum4)
            ));
            self.lst(l);
        }
        renorm(&mut a.y4, self.npt4.max(0) as usize, sum4);
        {
            let io = self.io.as_mut().unwrap();
            shole(
                io, self.ei, &a.x5, &mut a.y5, &self.nbt3, &self.int3, self.nr3,
            );
        }
        let sum5 = xint2(&a.x5, &a.y5, &self.nbt3, &self.int3, self.nr3);
        if self.ipo != 1 {
            if (sum5 - 1.0).abs() > ERROK {
                let l = bx(&format!(
                    " E={} Spectrum Integral={} (Expect Integral=1)",
                    pe(ei),
                    pe(sum5)
                ));
                self.lst(l);
            }
            renorm(&mut a.y5, self.npt5.max(0) as usize, sum4);
        }
        if self.imout < 1 {
            return;
        }
        let io = self.io.as_mut().unwrap();
        if self.imout == 1 {
            tab1o(
                io,
                &mut self.hi,
                OTAPE15,
                0.0,
                ei,
                0,
                0,
                self.nr3,
                self.npt5,
                &a.x5[1..],
                &a.y5[1..],
                &self.nbt3[1..],
                &self.int3[1..],
                MF15,
            );
            return;
        }
        tab1o(
            io,
            &mut self.hi,
            OTAPE4,
            0.0,
            ei,
            0,
            0,
            self.nr4,
            self.npt4,
            &a.x4[1..],
            &a.y4[1..],
            &self.nbt4[1..],
            &self.int4[1..],
            MF4,
        );
        if self.imout != 3 {
            return;
        }
        let mut n2 = self.npt5.max(0) as usize;
        highend(
            &mut a.x5[1..],
            &mut a.y5[1..],
            &mut self.nbt3[1..],
            &self.int3[1..],
            self.nr3.max(0) as usize,
            &mut n2,
        );
        self.npt5 = n2 as i32;
        self.cm2lab(a, 5);
        let io = self.io.as_mut().unwrap();
        tab1o(
            io,
            &mut self.hi,
            OTAPE5,
            0.0,
            ei,
            0,
            0,
            self.nr3,
            self.npt5,
            &a.x5[1..],
            &a.y5[1..],
            &self.nbt3[1..],
            &self.int3[1..],
            MF5,
        );
    }

    fn teste(&mut self) {
        let io = self.io.as_mut().unwrap();
        check2(io, &mut self.nbt2, &mut self.int2, self.nr2, self.ne, 2);
    }

    fn checke(&mut self) {
        let ei = self.ei;
        if ei < 0.0 {
            self.lst(bx(&format!(" E={} (E Negative)", pe(ei))));
        }
        if self.ie > 1 && ei < self.eilst {
            let l = bx(&format!(" E={}{} (NOT Increasing)", pe(self.eilst), pe(ei)));
            self.lst(l);
        }
        self.eilst = ei;
    }

    fn lsttab(&mut self, a: &mut Arr, i1: i32, i2: i32, intx: i32) {
        self.np3 = 0;
        let mut k = i1;
        while k <= i2 {
            self.np3 += 1;
            a.x3[self.np3 as usize] = a.xlist[k as usize];
            a.y3[self.np3 as usize] = a.xlist[k as usize + 1];
            k += 2;
        }
        self.nbt3[1] = self.np3;
        self.int3[1] = intx;
        if self.int3[1] > 10 {
            self.int3[1] -= 10 * (self.int3[1] / 10);
        }
        self.nr3 = 1;
    }
}

fn mypart(izax: i32) -> i32 {
    const IZATAB: [i32; 7] = [0, 1, 1001, 1002, 1003, 2003, 2004];
    for (k, &z) in IZATAB.iter().enumerate() {
        if z == izax {
            return k as i32 + 1;
        }
    }
    8
}

impl Sx {
    fn checkl(&mut self, f0: &mut f64, fl: &mut [f64], i1: i32, i2: i32, itype: i32) {
        const WAYS: [&str; 4] = ["", "Cos=-1  ", "Cos= 0  ", "Cos=+1  "];
        let ei = self.ei;
        let ep = self.ep;
        if itype == 6 {
            let mut k = i1;
            while k <= i2 {
                let ku = k as usize;
                let aa = fl[ku] * fl[ku] + fl[ku + 1] * fl[ku + 1];
                if k <= i1 {
                    self.aa0 = aa;
                } else if aa > self.aa0 {
                    let l = bx(&format!(
                        " E={} AN**2={} Exceeds A0**2={} Set=0",
                        pe(ei),
                        pe(aa),
                        pe(self.aa0)
                    ));
                    self.lst(l);
                    fl[ku] = 0.0;
                    fl[ku + 1] = 0.0;
                }
                k += 2;
            }
            return;
        }
        if i2 > 30 {
            self.both(format!(" WARNING - {} Legendre Coefficients. Using more\n{} than 30 gives NONSENSE Results", i(i2, 5), " ".repeat(16)));
        }
        if !(*f0 >= 0.0) {
            let l = match itype {
                2 => Some(format!(" E={} F0={} F0 Negative Set=0", pe(ei), pe(*f0))),
                3 => Some(format!(" E={} B0={} B0 Negative Set=0", pe(ei), pe(*f0))),
                4 => Some(format!(" E={} C0={} C0 Negative Set=0", pe(ei), pe(*f0))),
                5 => Some(format!(
                    " E={} Average F0={} F0 Negative Set=0",
                    pe(ei),
                    pe(*f0)
                )),
                _ => None,
            };
            if let Some(l) = l {
                self.lst(bx(&l));
            }
            *f0 = 0.0;
        }
        let f = *f0;
        for k in i1..=i2 {
            let ku = k as usize;
            if fl[ku].abs() <= f {
                continue;
            }
            let v = fl[ku];
            let l = match itype {
                1 => Some(format!(
                    " E={} EP={} FN={} Exceeds F0={} Set=0",
                    pe(ei),
                    pe(ep),
                    pe(v),
                    pe(f)
                )),
                2 => Some(format!(" E={} FN={} Exceeds 1.0 Set=0", pe(ei), pe(v))),
                3 => Some(format!(
                    " E={} BN={} Exceeds B0={} Set=0",
                    pe(ei),
                    pe(v),
                    pe(f)
                )),
                4 => Some(format!(
                    " E={} CN={} Exceeds C0={} Set=0",
                    pe(ei),
                    pe(v),
                    pe(f)
                )),
                5 => Some(format!(
                    " E={} Average FN={} Exceeds F0={} Set=0",
                    pe(ei),
                    pe(v),
                    pe(f)
                )),
                _ => None,
            };
            if let Some(l) = l {
                self.lst(bx(&l));
            }
            fl[ku] = 0.0;
        }
        let mut il = 0;
        if f > 0.0 {
            let ild = if itype == 3 { 2 } else { 1 };
            let dfltim = if itype == 3 { 2.0 } else { 1.0 };
            let mut fltime = 0.5;
            let mut plnow = fltime * f;
            let mut ds = [0.0, plnow, plnow, plnow];
            let mut p0 = 1.0;
            let mut clp1 = 1.0;
            let mut clp2 = 2.0;
            for k in i1..=i2 {
                il += ild;
                fltime += dfltim;
                plnow = fltime * fl[k as usize];
                ds[3] += plnow;
                if il % 2 != 0 {
                    ds[1] -= plnow;
                } else {
                    p0 = -clp1 * p0 / clp2;
                    ds[2] += plnow * p0;
                    clp1 += 2.0;
                    clp2 += 2.0;
                    ds[1] += plnow;
                }
            }
            let itop = if itype == 3 { 2 } else { 3 };
            for iway in 1..=itop {
                if ds[iway] >= 0.0 {
                    continue;
                }
                let l = match itype {
                    1 => format!(
                        " E={} EP={} Angular Distribution Negative at {}",
                        pe(ei),
                        pe(ep),
                        WAYS[iway]
                    ),
                    5 => format!(
                        " E={} EP Averaged Angular Distribution Negative at {}",
                        pe(ei),
                        WAYS[iway]
                    ),
                    _ => format!(
                        " E={} Angular Distribution Negative at {}",
                        pe(ei),
                        WAYS[iway]
                    ),
                };
                self.lst(bx1(&l));
            }
        }
        let ipo = self.ipo as usize;
        if itype != 5 && il > self.maxleg[ipo] {
            self.maxleg[ipo] = il;
        }
    }

    fn merge1(&mut self, a: &mut Arr) {
        self.npt5 = self.np3;
        for k in 1..=self.npt5.max(0) as usize {
            a.x5[k] = a.x3[k];
            a.y5[k] = 0.0;
            a.y3last[k] = a.y3[k];
        }
    }

    fn merge2(&mut self, a: &mut Arr) {
        let np3 = self.np3.max(0) as usize;
        let npt5 = self.npt5.max(0) as usize;
        let mut np55 = 0usize;
        let mut ip3 = 1usize;
        let mut ip5 = 1usize;
        loop {
            np55 += 1;
            if np55 > MAXPOINT {
                self.both(format!(
                    "{}\n MERGE2...Memory Exceeded..Execution Terminated\n{}",
                    eqs(),
                    eqs()
                ));
                self.io().enderror();
            }
            if ip3 <= np3 && (ip5 > npt5 || !(a.x3[ip3] == a.x5[ip5] || a.x3[ip3] > a.x5[ip5])) {
                a.xx5[np55] = a.x3[ip3];
                ip3 += 1;
            } else if ip3 <= np3 && a.x3[ip3] == a.x5[ip5] {
                a.xx5[np55] = a.x5[ip5];
                ip3 += 1;
                ip5 += 1;
            } else {
                a.xx5[np55] = a.x5[ip5];
                ip5 += 1;
            }
            if !(ip3 <= np3 || ip5 <= npt5) {
                break;
            }
        }
        if np55 != npt5 {
            ip3 = 1;
            ip5 = 1;
            for k in 1..=np55 {
                let xk = a.xx5[k];
                loop {
                    if ip3 > np3 {
                        a.yy3[k] = 0.0;
                        break;
                    }
                    if a.x3[ip3] == xk {
                        a.yy3[k] = a.y3[ip3];
                        ip3 += 1;
                        break;
                    }
                    if a.x3[ip3] > xk {
                        if ip3 > 1 {
                            a.yy3[k] =
                                terpit(xk, a.x3[ip3], a.x3[ip3 - 1], a.y3[ip3], a.y3[ip3 - 1], 2);
                        } else {
                            a.yy3[k] = 0.0;
                        }
                        break;
                    }
                    ip3 += 1;
                }
                loop {
                    if ip5 > npt5 {
                        a.yy5[k] = 0.0;
                        a.yy3lst[k] = 0.0;
                        break;
                    }
                    if a.x5[ip5] == xk {
                        a.yy5[k] = a.y5[ip5];
                        a.yy3lst[k] = a.y3last[ip5];
                        ip5 += 1;
                        break;
                    }
                    if a.x5[ip5] > xk {
                        if ip5 > 1 {
                            a.yy5[k] =
                                terpit(xk, a.x5[ip5], a.x5[ip5 - 1], a.y5[ip5], a.y5[ip5 - 1], 2);
                            a.yy3lst[k] = terpit(
                                xk,
                                a.x5[ip5],
                                a.x5[ip5 - 1],
                                a.y3last[ip5],
                                a.y3last[ip5 - 1],
                                2,
                            );
                        } else {
                            a.yy5[k] = 0.0;
                            a.yy3lst[k] = 0.0;
                        }
                        break;
                    }
                    ip5 += 1;
                }
            }
            self.npt5 = np55 as i32;
            self.np3 = np55 as i32;
            self.nbt3[self.nr3.max(0) as usize] = self.np3;
            for k in 1..=np55 {
                a.x5[k] = a.xx5[k];
                a.y5[k] = a.yy5[k];
                a.x3[k] = a.xx5[k];
                a.y3[k] = a.yy3[k];
                a.y3last[k] = a.yy3lst[k];
            }
        }
        let intd3 = myterp(self.npt4, &self.nbt4, &self.int4, self.nr4);
        let n4 = self.npt4 as usize;
        let xs = [a.x4[n4 - 1], a.x4[n4]];
        let npt5 = self.npt5.max(0) as usize;
        {
            let io = self.io.as_mut().unwrap();
            check3(io, xs, &a.y3last, &a.y3, npt5, intd3);
        }
        int3d(xs, &a.y3last, &a.y3, &mut a.y5, npt5, intd3);
        for k in 1..=npt5 {
            a.y3last[k] = a.y3[k];
        }
    }
}

fn myterp(ipt: i32, nbt: &[i32; 101], int: &[i32; 101], ir: i32) -> i32 {
    let ir = ir.max(0) as usize;
    let mut k = 1;
    while k <= ir {
        if ipt <= nbt[k] {
            break;
        }
        k += 1;
    }
    if k > ir {
        k = ir;
    }
    let mut intx = int[k];
    if intx > 10 {
        intx -= 10 * (intx / 10);
    }
    if !(1..=5).contains(&intx) {
        intx = 2;
    }
    intx
}

fn sortd(x: &mut [f64], y: &mut [f64], np: i32) {
    if np < 2 {
        return;
    }
    let np = np as usize;
    let mut ltop = np + 1;
    for _ in 2..=np {
        let mut switch = false;
        ltop -= 1;
        let mut lbig = 1;
        for j in 2..=ltop {
            if x[lbig] > x[j] {
                switch = true;
            } else {
                lbig = j;
            }
        }
        if !switch {
            return;
        }
        x.swap(lbig, ltop);
        y.swap(lbig, ltop);
    }
}

fn renorm(y: &mut [f64], n: usize, yint: f64) {
    if yint <= 0.0 {
        return;
    }
    for v in y[1..=n].iter_mut() {
        *v /= yint;
    }
}

const LAWNAMES: [&str; 6] = [
    "",
    "Yield",
    "Incident Energy",
    "Secondary Energy",
    "Cosine",
    "Legendre",
];

/// CHECK1 (arrays 1-based).
#[allow(clippy::too_many_arguments)]
fn check1(
    io: &mut Endf,
    ei: f64,
    ep: f64,
    x: &[f64],
    y: &[f64],
    nbt: &mut [i32; 101],
    int: &mut [i32; 101],
    nr: i32,
    np: i32,
    itype: i32,
) {
    let mut igoof3 = 0;
    let mut intbad = [0i32; 101];
    let mut ipt1 = 1i32;
    let nru = nr.max(0) as usize;
    for k in 1..=nru {
        let ipt2 = nbt[k];
        let mut intx = int[k];
        intbad[k] = intx;
        if !(1..=5).contains(&intx) {
            igoof3 = 1;
            if intx > 10 {
                intx -= 10 * (intx / 10);
            }
            if !(1..=5).contains(&intx) {
                intx = 2;
            }
            int[k] = intx;
        }
        if k != 1 && nbt[k] <= nbt[k - 1] {
            igoof3 = 1;
        }
        let mut igoof1 = false;
        let mut igoof2 = false;
        let (mut xa, mut xb, mut ya, mut yb) = (0.0, 0.0, 0.0, 0.0);
        let mut j = ipt1;
        while j <= ipt2 {
            let ju = j as usize;
            if itype > 4 {
                j += 1;
                continue;
            }
            let (xj, yj) = (x[ju], y[ju]);
            if itype == 4 {
                if xj.abs() > 1.0 {
                    io.lst(bx(&format!(
                        " E={} EP={} Cos={} (Cos NOT -1 to +1)",
                        pe(ei),
                        pe(ep),
                        pe(xj)
                    )));
                }
            } else if !(xj >= 0.0) {
                let l = match itype {
                    1 => format!(" Yield E={} (Negative E)", pe(xj)),
                    2 => format!(" E={} (Negative E)", pe(xj)),
                    _ => format!(" E={} EP={} (Negative EP)", pe(ei), pe(xj)),
                };
                io.lst(bx(&l));
            }
            if !(yj >= 0.0) {
                let l = match itype {
                    1 => format!(" Yield E={} F={} (Negative F)", pe(xj), pe(yj)),
                    2 => format!(" E={} F={} (Negative F)", pe(xj), pe(yj)),
                    3 => format!(" E={} EP={} F={} (Negative F)", pe(ei), pe(xj), pe(yj)),
                    _ => format!(
                        " E={} EP={} Cos={} F={} (Negative F)",
                        pe(ei),
                        pe(ep),
                        pe(xj),
                        pe(yj)
                    ),
                };
                io.lst(bx(&l));
            }
            if j != 1 && !(xj >= x[ju - 1]) {
                let xp = x[ju - 1];
                let l = match itype {
                    1 => format!(" YIELD E={}{} (NOT Ascending)", pe(xp), pe(xj)),
                    2 => format!(" E={}{} (NOT Ascending)", pe(xp), pe(xj)),
                    3 => format!(" E={} EP={}{} (NOT Ascending)", pe(ei), pe(xp), pe(xj)),
                    _ => format!(
                        " E={} EP={} Cos={}{} (NOT Ascending)",
                        pe(ei),
                        pe(ep),
                        pe(xp),
                        pe(xj)
                    ),
                };
                io.lst(bx(&l));
            }
            if (intx == 3 || intx == 5) && !(xj > 0.0) {
                if xa <= 0.0 {
                    xa = xj;
                }
                xb = xj;
                igoof1 = true;
            }
            if (intx == 4 || intx == 5) && !(yj > 0.0) {
                if ya <= 0.0 {
                    ya = xj;
                }
                yb = xj;
                igoof2 = true;
            }
            j += 1;
        }
        if igoof1 {
            let l = match itype {
                1 => Some(format!(
                    " Yield E={} to {}(Illegal Log E Interpolation)",
                    pe(xa),
                    pe(xb)
                )),
                2 => Some(format!(
                    " E={} to {}(Illegal Log E Interpolation)",
                    pe(xa),
                    pe(xb)
                )),
                3 => Some(format!(
                    " EP={} to {}(Illegal Log EP Interpolation)",
                    pe(xa),
                    pe(xb)
                )),
                4 => Some(format!(
                    " Cos={} to {}(Illegal Log COS Interpolation)",
                    pe(xa),
                    pe(xb)
                )),
                _ => None,
            };
            if let Some(l) = l {
                io.lst(bx1(&l));
            }
        }
        if igoof2 {
            let w = match itype {
                1 => Some(" Yield E="),
                2 => Some(" E="),
                3 => Some(" EP="),
                4 => Some(" Cos="),
                _ => None,
            };
            if let Some(w) = w {
                io.lst(bx1(&format!(
                    "{}{} to {} (Illegal Log F Interpolation)",
                    w,
                    pe(ya),
                    pe(yb)
                )));
            }
        }
        ipt1 = ipt2;
    }
    if nbt[nru] != np {
        igoof3 = 1;
    }
    if igoof3 != 0 {
        if (1..=5).contains(&itype) {
            let l = format!(
                "{}\n {} Interpolation Law\n{}\n NR/NP={}{}\n   NBT   INT   INT\n        Read   Use",
                dash(),
                LAWNAMES[itype as usize],
                dash(),
                i(nr, 6),
                i(np, 6)
            );
            io.lst(l);
        }
        let mut v = Vec::new();
        for k in 1..=nru {
            v.push(nbt[k]);
            v.push(intbad[k]);
            v.push(int[k]);
        }
        io.lst(rows(&v, 3));
        io.lst(dash());
        nbt[nru] = np;
    }
}

/// Integers in I6 fields, `n` to a line (format reversion); an empty
/// list gives one empty line.
fn rows(v: &[i32], n: usize) -> String {
    if v.is_empty() {
        return String::new();
    }
    v.chunks(n).map(i6s).collect::<Vec<_>>().join("\n")
}

/// CHECK2 (arrays 1-based).
fn check2(io: &mut Endf, nbt: &mut [i32; 101], int: &mut [i32; 101], nr: i32, np: i32, itype: i32) {
    let nru = nr.max(0) as usize;
    let mut igoof = false;
    for k in 1..=nru {
        if int[k] < 1 || int[k] > 25 {
            igoof = true;
        }
        if k > 1 && nbt[k] <= nbt[k - 1] {
            igoof = true;
        }
    }
    if nbt[nru] != np {
        igoof = true;
    }
    if igoof {
        let name = match itype {
            1 => Some("Yield"),
            2 => Some("Incident Energy"),
            3 => Some("Secondary Energy"),
            4 => Some("Cosine"),
            _ => None,
        };
        if let Some(n) = name {
            io.lst(format!(
                "{}\n {} Interpolation Law ERROR\n{}\n NR/NP={}{}\n   NBT   INT",
                dash(),
                n,
                dash(),
                i(nr, 6),
                i(np, 6)
            ));
        }
        let mut v = Vec::new();
        for k in 1..=nru {
            v.push(nbt[k]);
            v.push(int[k]);
        }
        io.lst(rows(&v, 2));
        io.lst(dash());
        nbt[nru] = np;
    }
    let mut ipass = false;
    for k in 1..=nru {
        if (1..=5).contains(&int[k]) {
            continue;
        }
        let mut intx = int[k] % 10;
        if !(1..=5).contains(&intx) {
            intx = 2;
        }
        if itype != 2 {
            if !ipass {
                ipass = true;
                let n = match itype {
                    1 => Some("Yield"),
                    3 => Some("Secondary Energy"),
                    4 => Some("Cosine"),
                    _ => None,
                };
                if let Some(n) = n {
                    io.lst(format!("{}\n {} Interpolation Law", dash(), n));
                }
            }
            io.lst(format!(
                " Replaced Interpolation={} by {}",
                i(int[k], 3),
                i(intx, 3)
            ));
        }
        int[k] = intx;
    }
    if ipass {
        io.lst(dash());
    }
}

/// CHECK3.
fn check3(io: &mut Endf, x: [f64; 2], y1: &[f64], y2: &[f64], kmax: usize, intx: i32) {
    let mut interp = intx;
    if interp > 10 {
        interp -= 10 * (interp / 10);
    }
    let msg_x = |io: &mut Endf| {
        io.lst(bx(&format!(
            " X={} to {} INT={} (Illegal Interpolation)",
            pe(x[0]),
            pe(x[1]),
            i(intx, 5)
        )))
    };
    let msg_y = |io: &mut Endf, a: f64, b: f64| {
        io.lst(bx(&format!(
            " X={} to {} Y1={} Y2={} INT={} (Illegal Interpolation)",
            pe(x[0]),
            pe(x[1]),
            pe(a),
            pe(b),
            i(intx, 5)
        )))
    };
    match interp {
        1 | 2 => {}
        3 => {
            if !(x[0] > 0.0 && x[1] > 0.0) {
                msg_x(io);
            }
        }
        4 | 5 => {
            if interp == 5 && !(x[0] > 0.0 && x[1] > 0.0) {
                msg_x(io);
            }
            for k in 1..=kmax {
                if !(y1[k] > 0.0 && y2[k] > 0.0) {
                    msg_y(io, y1[k], y2[k]);
                }
            }
        }
        _ => msg_x(io),
    }
}

/// SHOLE (arrays 1-based).
fn shole(
    io: &mut Endf,
    ei: f64,
    es: &[f64],
    sp: &mut [f64],
    nbts: &[i32; 101],
    ints: &[i32; 101],
    nrs: i32,
) {
    let mut emess = 0.0;
    let mut ipt1 = 1i32;
    for ir in 1..=nrs.max(0) as usize {
        let ipt2 = nbts[ir];
        let mut intx = ints[ir];
        if intx > 10 {
            intx -= 10 * (intx / 10);
        }
        let mut k = ipt1;
        while k <= ipt2 {
            let ku = k as usize;
            k += 1;
            if sp[ku] > 0.0 {
                continue;
            }
            if sp[ku] != 0.0 {
                if emess != ei {
                    io.lst(dash());
                }
                emess = ei;
                io.lst(format!(
                    " E={} ES={} Spectrum ={} (Set=0)",
                    pe(ei),
                    pe12(es[ku]),
                    pe12(sp[ku])
                ));
                sp[ku] = 0.0;
            }
            if intx == 4 || intx == 5 {
                if emess != ei {
                    io.lst(dash());
                }
                emess = ei;
                io.lst(format!(
                    " E={} ES={} Spectrum = 0 Illegal Log Interpolation",
                    pe(ei),
                    pe12(es[ku])
                ));
            }
        }
        ipt1 = ipt2;
    }
    if emess != 0.0 {
        io.lst(dash());
    }
}

/// AHOLE (arrays 1-based).
fn ahole(
    io: &mut Endf,
    ei: f64,
    es: &[f64],
    sp: &mut [f64],
    nbts: &[i32; 101],
    ints: &[i32; 101],
    nrs: i32,
) {
    let mut ipt1 = 1i32;
    let mut eslast = es[1];
    for ir in 1..=nrs.max(0) as usize {
        let ipt2 = nbts[ir];
        let mut intx = ints[ir];
        if intx > 10 {
            intx -= 10 * (intx / 10);
        }
        let mut k = ipt1;
        while k <= ipt2 {
            let ku = k as usize;
            k += 1;
            if es[ku] < eslast {
                io.lst(bx(&format!(
                    " E={} Cos={} to {} Cos Order ERROR",
                    pe(ei),
                    pe12(eslast),
                    pe12(es[ku])
                )));
            }
            eslast = es[ku];
            if sp[ku] == 0.0 {
                if intx == 4 || intx == 5 {
                    io.lst(bx(&format!(
                        " E={} Cos={} Distribution = 0 Illegal Log Interpolation",
                        pe(ei),
                        pe12(es[ku])
                    )));
                }
            } else if !(sp[ku] > 0.0) {
                io.lst(bx(&format!(
                    " E={} Cos={} Distribution ={} (Set=0)",
                    pe(ei),
                    pe12(es[ku]),
                    pe12(sp[ku])
                )));
                sp[ku] = 0.0;
            }
        }
        ipt1 = ipt2;
    }
}

thread_local! {
    static XINT2_IPT2: std::cell::Cell<i32> = const { std::cell::Cell::new(0) };
}

/// XINT2 (arrays 1-based).
fn xint2(x: &[f64], y: &[f64], nbt: &[i32; 101], int: &[i32; 101], nr: i32) -> f64 {
    let mut yint = 0.0;
    let mut ipt1 = 1i32;
    let mut ipt2 = XINT2_IPT2.with(|c| c.get());
    for ir in 1..=nr.max(0) as usize {
        ipt2 = nbt[ir];
        let kpt = (ipt2 - ipt1) + 1;
        let mut intx = int[ir];
        if intx > 10 {
            intx -= 10 * (intx / 10);
        }
        let s = ipt1.max(0) as usize;
        yint += int2d(&x[s..], &y[s..], kpt, intx);
        ipt1 = ipt2;
    }
    XINT2_IPT2.with(|c| c.set(ipt2));
    if x[1] > x[ipt2.max(0) as usize] {
        yint = -yint;
    }
    yint
}

const C3: f64 = 1.0 / 3.0;
const C5: f64 = 1.0 / 5.0;
const C7: f64 = 1.0 / 7.0;
const C9: f64 = 1.0 / 9.0;
const C11: f64 = 1.0 / 11.0;
const C13: f64 = 1.0 / 13.0;
const RATMIN: f64 = 0.1;

fn expo(r: f64) -> f64 {
    ((((C13 * r + C11) * r + C9) * r + C7) * r + C5) * r + C3
}
fn q1(r: f64) -> f64 {
    1.0 / ((((((C13 * r + C11) * r + C9) * r + C7) * r + C5) * r + C3) * r + 1.0)
}

/// INT2D with NPOWER = 0 (the only use, through XINT2). `x[0]` is X(1).
fn int2d(x: &[f64], y: &[f64], kmax: i32, interp: i32) -> f64 {
    if !(1..=5).contains(&interp) || kmax < 2 {
        return 0.0;
    }
    let kmax = kmax as usize;
    let mut sum = 0.0;
    let mut sum1 = 0.0;
    let mut xlast = x[0];
    let mut ylast = y[0];
    match interp {
        1 => {
            for k in 1..kmax {
                let xnow = x[k];
                sum += (xnow - xlast) * y[k - 1];
                xlast = xnow;
            }
            sum
        }
        2 => {
            for k in 1..kmax {
                let (xnow, ynow) = (x[k], y[k]);
                sum += (xnow - xlast) * (ynow + ylast);
                xlast = xnow;
                ylast = ynow;
            }
            sum / 2.0
        }
        4 => {
            for k in 1..kmax {
                let (xnow, ynow) = (x[k], y[k]);
                if ylast > 0.0 && ynow > 0.0 {
                    let dx = xnow - xlast;
                    let dy = ynow - ylast;
                    let avy = ynow + ylast;
                    let raty = dy / avy;
                    if raty.abs() <= RATMIN {
                        let qy1 = q1(raty * raty);
                        sum1 += dx * avy * qy1;
                    } else {
                        let qy1 = raty / crate::fmath::log(ynow / ylast);
                        sum += dx * avy * qy1;
                    }
                }
                xlast = xnow;
                ylast = ynow;
            }
            sum + sum1 / 2.0
        }
        3 => {
            for k in 1..kmax {
                let (xnow, ynow) = (x[k], y[k]);
                if xlast > 0.0 {
                    let dx = xnow - xlast;
                    let avx = xnow + xlast;
                    let dy = ynow - ylast;
                    let avy = ynow + ylast;
                    let ratx = dx / avx;
                    let qx2 = if ratx.abs() <= RATMIN {
                        let ratx2 = ratx * ratx;
                        let exlog1 = expo(ratx2);
                        let exlog2 = 1.0 + ratx2 * exlog1;
                        ratx2 * exlog1 / exlog2
                    } else {
                        1.0 - 2.0 * ratx / crate::fmath::log(xnow / xlast)
                    };
                    sum = sum + dx * avy + dy * avx * qx2;
                } else if xnow > 0.0 {
                    sum += xnow * ynow;
                }
                xlast = xnow;
                ylast = ynow;
            }
            sum / 2.0
        }
        _ => {
            let mut zlast = y[0] * xlast;
            for k in 1..kmax {
                let (xnow, ynow) = (x[k], y[k]);
                let znow = ynow * xnow;
                if xlast > 0.0 {
                    if ylast > 0.0 && ynow > 0.0 {
                        let dz = znow - zlast;
                        let avz = znow + zlast;
                        let ratz = dz / avz;
                        if ratz.abs() <= RATMIN {
                            let qz1 = q1(ratz * ratz);
                            sum1 += avz * qz1 * crate::fmath::log(xnow / xlast);
                        } else {
                            let qz1 = ratz / crate::fmath::log(znow / zlast);
                            sum += avz * qz1 * crate::fmath::log(xnow / xlast);
                        }
                    }
                } else if !(xnow <= 0.0 || ynow <= 0.0) && !(ylast < 0.0) {
                    let mut xpower = 1.0;
                    if ylast == 0.0 {
                        xpower += 1.0;
                    }
                    sum += xnow * znow / xpower;
                }
                xlast = xnow;
                ylast = ynow;
                zlast = znow;
            }
            sum + sum1 / 2.0
        }
    }
}

/// INT3D: Y3 += integral from X(1) to X(2) of Y1..Y2 (arrays 1-based).
fn int3d(x: [f64; 2], y1: &[f64], y2: &[f64], y3: &mut [f64], kmax: usize, intx: i32) {
    let mut interp = intx;
    if interp > 10 {
        interp -= 10 * (interp / 10);
    }
    match interp {
        1 => {
            let dx = x[1] - x[0];
            for k in 1..=kmax {
                y3[k] += dx * y1[k];
            }
        }
        2 => {
            let dx = (x[1] - x[0]) / 2.0;
            for k in 1..=kmax {
                y3[k] += dx * (y2[k] + y1[k]);
            }
        }
        4 => {
            let dx = x[1] - x[0];
            for k in 1..=kmax {
                if y1[k] > 0.0 && y2[k] > 0.0 {
                    let dy = y2[k] - y1[k];
                    let avy = y2[k] + y1[k];
                    let raty = dy / avy;
                    let qy1 = if raty.abs() <= RATMIN {
                        q1(raty * raty) / 2.0
                    } else {
                        raty / crate::fmath::log(y2[k] / y1[k])
                    };
                    y3[k] += dx * avy * qy1;
                }
            }
        }
        3 => {
            let dx = x[1] - x[0];
            let avx = x[1] + x[0];
            if !(x[1] > 0.0) {
                return;
            }
            if !(x[0] > 0.0) {
                for k in 1..=kmax {
                    y3[k] += x[1] * y2[k];
                }
                return;
            }
            for k in 1..=kmax {
                let dy = y2[k] - y1[k];
                let avy = y2[k] + y1[k];
                let ratx = dx / avx;
                let qx2 = if ratx.abs() <= RATMIN {
                    let ratx2 = ratx * ratx;
                    let exlog1 = expo(ratx2);
                    let exlog2 = 1.0 + ratx2 * exlog1;
                    ratx2 * exlog1 / exlog2
                } else {
                    1.0 - 2.0 * ratx / crate::fmath::log(x[1] / x[0])
                };
                y3[k] += (dx * avy + dy * avx * qx2) / 2.0;
            }
        }
        5 => {
            if !(x[1] > 0.0) {
                return;
            }
            if !(x[0] > 0.0) {
                for k in 1..=kmax {
                    if y2[k] <= 0.0 || y1[k] < 0.0 {
                        continue;
                    }
                    let mut xpower = 1.0;
                    if y1[k] == 0.0 {
                        xpower += 1.0;
                    }
                    y3[k] += x[1] * x[1] * y2[k] / xpower;
                }
                return;
            }
            for k in 1..=kmax {
                let zlast = y1[k] * x[0];
                let znow = y2[k] * x[1];
                if y1[k] > 0.0 && y2[k] > 0.0 {
                    let dz = znow - zlast;
                    let avz = znow + zlast;
                    let ratz = dz / avz;
                    let qz1 = if ratz.abs() <= RATMIN {
                        q1(ratz * ratz) / 2.0
                    } else {
                        ratz / crate::fmath::log(znow / zlast)
                    };
                    y3[k] += avz * qz1 * crate::fmath::log(x[1] / x[0]);
                }
            }
        }
        _ => {}
    }
}
