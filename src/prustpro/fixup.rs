//! Port of FIXUP (PREPRO 2026-1): test and correct ENDF data. Input
//! `FIXUP.INP`, listing `FIXUP.LST`, MT definitions `MT.DAT`.

use crate::prustpro::endfio::{in9, out9, zaholm, Endf};
use crate::ffmt::i;
use crate::prustpro::fio::{self, Rd, Val, L};
use crate::prustpro::linear::rdi;

const MAXPOINT: usize = 120000;

fn dash() -> String {
    format!(" {}", "-".repeat(78))
}

/// Number of trips of `DO I=1,N,NPAGE`.
fn pages(n: i32, npage: i32) -> i32 {
    if n >= 1 {
        (n - 1) / npage + 1
    } else {
        0
    }
}

/// Format 960: I6,' =',(6(A1,'(',I3,',',I3,')'))/(6X,6(...))/(6X,6(...)).
fn fmt960(mt: i32, items: &[(u8, i32, i32)]) -> String {
    let mut s = format!("{} =", i(mt, 6));
    for (k, &(c, a, b)) in items.iter().enumerate() {
        if k > 0 && k % 6 == 0 {
            s.push_str("\n      ");
        }
        s.push(c as char);
        s.push('(');
        s.push_str(&i(a, 3));
        s.push(',');
        s.push_str(&i(b, 3));
        s.push(')');
    }
    // the list ends at a group end: "/" is still done, the 6X is not
    // written at the end of a record
    if !items.is_empty() && items.len() % 6 == 0 && items.len() < 18 {
        s.push('\n');
    }
    s
}

type Tab3<const N: usize> = [[[i32; N]; 16]; 4];

pub struct Fx {
    io: Endf,
    // /LAST1/
    matlst: i32,
    mflst: i32,
    mtlst: i32,
    izalst: i32,
    awrlst: f64,
    matin: i32,
    mfin: i32,
    mtin: i32,
    matout: i32,
    mfout: i32,
    mtout: i32,
    imops: [i32; 15],
    xmax: f64,
    fmthol: [u8; 16],
    temp1: f64,
    temp3: f64,
    iverse: i32,
    // /MAKERN/ etc.: mtadd[j][k][i] = MTADD(J,K,I)
    make: i32,
    mtmake: [i32; 21],
    mtrang: [i32; 21],
    mtadd: Tab3<21>,
    makep: i32,
    mtmakp: [i32; 11],
    mtranp: [i32; 11],
    mtaddp: Tab3<11>,
    mtran5: [i32; 21],
    mtadd5: Tab3<21>,
    mtran6: [i32; 21],
    mtadd6: Tab3<21>,
    idel: i32,
    mtdel: [[i32; 21]; 3],
    mfcore: i32,
    mtcore: i32,
    n2core: i32,
    field6: [[u8; 11]; 7],
    npage: i32,
    npagem1: i32,
    awi: f64,
    liso: i32,
    nbt: [i32; 101],
    int: [i32; 101],
    xa: Vec<f64>,
    xb: Vec<f64>,
    xc: Vec<f64>,
    xcore: Vec<f64>,
    ya: Vec<f64>,
    yb: Vec<f64>,
    yc: Vec<f64>,
    ycore: Vec<f64>,
    istat1: i32,
    istat2: i32,
    mtread: [[i32; 16]; 3],
    msign: [u8; 21],
    // /MAKTAB/
    c1htab: [f64; 51],
    c2htab: [f64; 51],
    c1tab: [f64; 51],
    c2tab: [f64; 51],
    l1htab: [i32; 51],
    l2htab: [i32; 51],
    mattab: [i32; 51],
    mttab: [i32; 51],
    l1tab: [i32; 51],
    l2tab: [i32; 51],
    imused: [i32; 51],
    makct: i32,
    // /XYINS/
    xins: [f64; 51],
    matins: [i32; 51],
    mtins: [i32; 51],
    nxins: i32,
    namein: Vec<u8>,
    nameout: Vec<u8>,
    iscra: i32,
    iscrb: i32,
    iscrc: i32,
    iscrd: i32,
    iscre: i32,
    mfhin: i32,
    xanow: f64,
    xalast: f64,
    yanow: f64,
    yalast: f64,
    xbnow: f64,
    xblast: f64,
    ybnow: f64,
    yblast: f64,
    xcnow: f64,
    xclast: f64,
    ycnow: f64,
    yclast: f64,
    i2a: i32,
    n2a: i32,
    ipa1: i32,
    ipa2: i32,
    i2b: i32,
    n2b: i32,
    ipb1: i32,
    ipb2: i32,
    i2c: i32,
    n2c: i32,
    ipc1: i32,
    ipc2: i32,
    mtc: i32,
    mtcx: i32,
    n2tabc: [i32; 1001],
    mttabc: [i32; 1001],
    mtd: i32,
    mtdx: i32,
    n2tabd: [i32; 21],
    mttabd: [i32; 21],
    mte: i32,
    mtex: i32,
    n2tabe: [i32; 21],
    mttabe: [i32; 21],
    weight: f64,
    myrats: i32,
    mttaba: Vec<[u8; 40]>,
    mttabb: [[i32; 1001]; 6],
    // SAVE'd locals
    p1_nsave: i32,
    p1_isave: [i32; 8],
    p1_c1hs: f64,
    p1_c2hs: f64,
    f1a_nsub: i32,
    progdoc: [[u8; 66]; 16],
    fx_makes: i32,
    fx_mtmaks: [i32; 21],
    fx_mtrans: [i32; 21],
    fx_mtadds: Tab3<21>,
    e_n2tabx: [i32; 21],
    e_mttabx: [i32; 21],
}

const PROGDOC: [&str; 15] = [
    " ***************** Program FIXUP (Version 2026-1) ************",
    " Corrected ZA/AWR in All Sections-----------------------------",
    " Corrected Thresholds-----------------------------------------",
    " Extended Cross Sections to 20 MeV----------------------------",
    " Allow Cross Section Deletion---------------------------------",
    " Allow Cross Section Reconstruction---------------------------",
    " Make All Cross Sections Non-Negative-------------------------",
    " Delete Energies Not in Ascending Order-----------------------",
    " Deleted Duplicate Points-------------------------------------",
    " Check for Ascending MAT/MF/MT Order--------------------------",
    " Check for Legal MF/MT Numbers--------------------------------",
    " Allow Creation of Missing Sections---------------------------",
    " Allow Insertion of Energy Points-----------------------------",
    " Uniform Energy Grid for ALL MT-------------------------------",
    " Delete Section if Cross Section =0 at All Energies-----------",
];

// Built-in tables of XBLOCK as (MT1,MT2) pairs.
const MTMAKX: [i32; 11] = [4, 103, 104, 105, 106, 107, 16, 27, 19, 3, 1];
const MTADD5X: [&[(i32, i32)]; 11] = [
    &[(51, 91)],
    &[(700, 718)],
    &[(720, 738)],
    &[(740, 758)],
    &[(760, 778)],
    &[(780, 798)],
    &[(875, 891)],
    &[(18, 18), (101, 101)],
    &[(18, 18), (-20, -21), (-38, -38)],
    &[(4, 5), (6, 9), (16, 17), (22, 37)],
    &[(2, 3)],
];
const MTADD6X: [&[(i32, i32)]; 11] = [
    &[(50, 91)],
    &[(600, 649)],
    &[(650, 699)],
    &[(700, 749)],
    &[(750, 799)],
    &[(800, 849)],
    &[(875, 891)],
    &[(18, 18), (102, 109), (111, 117), (155, 155), (182, 182), (191, 193), (197, 197)],
    &[(18, 18), (-20, -21), (-38, -38)],
    &[
        (4, 5),
        (11, 11),
        (16, 17),
        (22, 25),
        (27, 30),
        (32, 37),
        (41, 42),
        (44, 45),
        (152, 154),
        (156, 181),
        (183, 190),
        (194, 196),
        (198, 200),
    ],
    &[(2, 3)],
];
const MTMAPX: [i32; 3] = [516, 522, 501];
const MTADPX: [&[(i32, i32)]; 3] = [
    &[(515, 515), (517, 517)],
    &[(534, 572)],
    &[(502, 502), (504, 504), (516, 516), (522, 522), (526, 528)],
];

pub fn run() -> ! {
    let mut f = Box::new(Fx::new());
    f.main()
}

impl Fx {
    fn new() -> Fx {
        let mut progdoc = [[b' '; 66]; 16];
        for (k, s) in PROGDOC.iter().enumerate() {
            progdoc[k + 1][..s.len()].copy_from_slice(s.as_bytes());
        }
        let v = || vec![0.0; MAXPOINT + 1];
        Fx {
            io: Endf::new("FIXUP   "),
            matlst: 0,
            mflst: 0,
            mtlst: 0,
            izalst: 0,
            awrlst: 0.0,
            matin: 0,
            mfin: 0,
            mtin: 0,
            matout: 0,
            mfout: 0,
            mtout: 0,
            imops: [0; 15],
            xmax: 0.0,
            fmthol: [0; 16],
            temp1: 0.0,
            temp3: 0.0,
            iverse: 0,
            make: 0,
            mtmake: [0; 21],
            mtrang: [0; 21],
            mtadd: [[[0; 21]; 16]; 4],
            makep: 0,
            mtmakp: [0; 11],
            mtranp: [0; 11],
            mtaddp: [[[0; 11]; 16]; 4],
            mtran5: [0; 21],
            mtadd5: [[[0; 21]; 16]; 4],
            mtran6: [0; 21],
            mtadd6: [[[0; 21]; 16]; 4],
            idel: 0,
            mtdel: [[0; 21]; 3],
            mfcore: 0,
            mtcore: 0,
            n2core: 0,
            field6: [[0; 11]; 7],
            npage: 0,
            npagem1: 0,
            awi: 0.0,
            liso: 0,
            nbt: [0; 101],
            int: [0; 101],
            xa: v(),
            xb: v(),
            xc: v(),
            xcore: v(),
            ya: v(),
            yb: v(),
            yc: v(),
            ycore: v(),
            istat1: 0,
            istat2: 0,
            mtread: [[0; 16]; 3],
            msign: [0; 21],
            c1htab: [0.0; 51],
            c2htab: [0.0; 51],
            c1tab: [0.0; 51],
            c2tab: [0.0; 51],
            l1htab: [0; 51],
            l2htab: [0; 51],
            mattab: [0; 51],
            mttab: [0; 51],
            l1tab: [0; 51],
            l2tab: [0; 51],
            imused: [0; 51],
            makct: 0,
            xins: [0.0; 51],
            matins: [0; 51],
            mtins: [0; 51],
            nxins: 0,
            namein: vec![0; 72],
            nameout: vec![0; 72],
            iscra: 0,
            iscrb: 0,
            iscrc: 0,
            iscrd: 0,
            iscre: 0,
            mfhin: 0,
            xanow: 0.0,
            xalast: 0.0,
            yanow: 0.0,
            yalast: 0.0,
            xbnow: 0.0,
            xblast: 0.0,
            ybnow: 0.0,
            yblast: 0.0,
            xcnow: 0.0,
            xclast: 0.0,
            ycnow: 0.0,
            yclast: 0.0,
            i2a: 0,
            n2a: 0,
            ipa1: 0,
            ipa2: 0,
            i2b: 0,
            n2b: 0,
            ipb1: 0,
            ipb2: 0,
            i2c: 0,
            n2c: 0,
            ipc1: 0,
            ipc2: 0,
            mtc: 0,
            mtcx: 0,
            n2tabc: [0; 1001],
            mttabc: [0; 1001],
            mtd: 0,
            mtdx: 0,
            n2tabd: [0; 21],
            mttabd: [0; 21],
            mte: 0,
            mtex: 0,
            n2tabe: [0; 21],
            mttabe: [0; 21],
            weight: 0.0,
            myrats: 0,
            mttaba: vec![[0; 40]; 1001],
            mttabb: [[0; 1001]; 6],
            p1_nsave: 0,
            p1_isave: [0; 8],
            p1_c1hs: 0.0,
            p1_c2hs: 0.0,
            f1a_nsub: 0,
            progdoc,
            fx_makes: 0,
            fx_mtmaks: [0; 21],
            fx_mtrans: [0; 21],
            fx_mtadds: [[[0; 21]; 16]; 4],
            e_n2tabx: [0; 21],
            e_mttabx: [0; 21],
        }
    }

    fn lst<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io.lst(s);
    }

    fn both<S: AsRef<[u8]>>(&mut self, s: S) {
        self.io.both(s);
    }

    fn f6(&mut self, k: usize, x: f64) {
        out9(x, &mut self.field6[k]);
    }

    fn f6s(&self, k: usize) -> String {
        String::from_utf8_lossy(&self.field6[k]).into_owned()
    }

    // ------------------------------------------------------------------
    // main program
    // ------------------------------------------------------------------

    fn main(&mut self) -> ! {
        self.io.timer();
        self.npage = MAXPOINT as i32;
        self.npagem1 = self.npage - 1;
        self.filio1();
        self.xblock();
        self.xmax = 1.0e9;
        self.readin();
        if self.mtreadin() != 0 {
            self.mtchek();
        }
        self.matlst = -99999;
        self.mflst = -99999;
        self.mtlst = -99999;
        self.matin = 0;
        self.mfin = 0;
        self.mtin = 0;
        self.matout = 0;
        self.mfout = 0;
        self.mtout = 0;
        let mut mt451 = 0;
        self.mfcore = 0;
        self.mtcore = 0;
        self.n2core = 0;
        self.fmthol = [b' '; 16];
        self.temp1 = 0.0;
        self.temp3 = 0.0;
        self.iverse = 6;
        self.io.copyl();
        let mut ierr = 0;
        let mut lab = 20;
        loop {
            match lab {
                20 => {
                    self.contif();
                    if self.io.h.mt > 0 {
                        lab = 30;
                        continue;
                    }
                    self.outsf();
                    if self.io.h.mat < 0 {
                        lab = 260;
                        continue;
                    }
                    lab = 20;
                }
                30 => {
                    if self.io.h.mat == self.matlst {
                        lab = 160;
                        continue;
                    }
                    self.izalst = self.io.h.c1 as i32;
                    self.awrlst = self.io.h.c2;
                    self.fmthol = [b' '; 16];
                    self.temp1 = 0.0;
                    self.temp3 = 0.0;
                    self.iverse = 6;
                    self.liso = 0;
                    mt451 = 0;
                    self.mfcore = 0;
                    self.mtcore = 0;
                    self.n2core = 0;
                    self.awi = 1.0;
                    if self.imops[5] == 2 {
                        for ii in 1..=20 {
                            self.mtrang[ii] = self.mtran6[ii];
                            for k in 1..=15 {
                                for j in 1..=2 {
                                    self.mtadd[j][k][ii] = self.mtadd6[j][k][ii];
                                }
                                self.mtadd[3][k][ii] = 0;
                            }
                        }
                    }
                    if self.io.h.mf == 1 && self.io.h.mt == 451 {
                        self.file1a();
                        mt451 = 1;
                    }
                    let zabcd = zaholm(self.izalst, self.liso);
                    let a = self.awrlst;
                    self.f6(1, a);
                    let s = L::new()
                        .s(&dash())
                        .s("\n Reading ")
                        .b(&zabcd)
                        .s(" MAT=")
                        .s(&i(self.io.h.mat, 5))
                        .s(" AWRE=")
                        .b(&self.field6[1])
                        .s(" ")
                        .b(&self.fmthol)
                        .s("\n")
                        .s(&dash())
                        .s("\n MF  MT  Points      Kelvin     Q-Value Message\n")
                        .s(&dash());
                    self.both(&s.0);
                    if !(self.imops[9] <= 0 || self.io.h.mat > self.matlst) {
                        let s = format!(
                            "{} WARNING...MAT={} Less than Last MAT={}",
                            " ".repeat(39),
                            i(self.io.h.mat, 5),
                            i(self.matlst, 5)
                        );
                        self.lst(s);
                    }
                    self.matlst = self.io.h.mat;
                    self.mflst = self.io.h.mf;
                    self.mtlst = self.io.h.mt;
                    ierr = 0;
                    if self.imops[1] <= 0 || (self.izalst > 0 && self.awrlst > 0.0) {
                        lab = 210;
                        continue;
                    }
                    // format 310 with no list: an empty line
                    self.both("");
                    if mt451 > 0 {
                        mt451 = 0;
                    } else {
                        self.contof();
                        self.copysf();
                    }
                    lab = 120;
                }
                120 => {
                    self.contif();
                    self.contof();
                    if self.io.h.mt <= 0 && self.io.h.mat <= 0 {
                        lab = 20;
                        continue;
                    }
                    if self.imops[9] > 0 {
                        self.warn330();
                    }
                    self.copysf();
                    lab = 20;
                }
                160 => {
                    if self.imops[9] > 0 {
                        self.warn330();
                    }
                    let izanow = self.io.h.c1 as i32;
                    let awrnow = self.io.h.c2;
                    if self.imops[1] <= 0 || (izanow == self.izalst && awrnow == self.awrlst) {
                        lab = 210;
                        continue;
                    }
                    if self.io.h.mf > 3 {
                        if ierr <= 0 {
                            let a = self.awrlst;
                            self.f6(1, a);
                            let s = format!(
                                "{}\n Continue Reading ZA={} MAT={} AWRE={}\n{}\n MF  MT  Points Messages\n{}",
                                dash(),
                                i(self.izalst, 7),
                                i(self.io.h.mat, 5),
                                self.f6s(1),
                                dash(),
                                dash()
                            );
                            self.both(s);
                        }
                        ierr += 1;
                    }
                    self.f6(1, awrnow);
                    let a = self.awrlst;
                    self.f6(2, a);
                    let s = format!(
                        "{}{}{} ZA={} AWRE={} Changed to\n{} ZA={} AWRE={}",
                        i(self.io.h.mf, 3),
                        i(self.io.h.mt, 4),
                        " ".repeat(32),
                        i(izanow, 7),
                        self.f6s(1),
                        " ".repeat(39),
                        i(self.izalst, 7),
                        self.f6s(2)
                    );
                    self.both(s);
                    self.io.h.c1 = self.izalst as f64;
                    self.io.h.c2 = self.awrlst;
                    lab = 210;
                }
                210 => {
                    if self.io.h.mf == 1 && self.io.h.mt == 452 {
                        self.file1b();
                        lab = 20;
                        continue;
                    }
                    let mf = self.io.h.mf;
                    if mf >= 3 && (mf == 3 || mf == 23) {
                        self.filex();
                        lab = 20;
                        continue;
                    }
                    if mt451 > 0 {
                        mt451 = 0;
                        lab = 20;
                        continue;
                    }
                    self.contof();
                    self.copysf();
                    lab = 20;
                }
                _ => {
                    // 260
                    self.io.maxie4(1);
                    let s = format!("{}\n End of Run\n{}", dash(), dash());
                    self.both(s);
                    self.io.endit();
                }
            }
        }
    }

    /// Format 330 when MF/MT is not above the last one; then remember it.
    fn warn330(&mut self) {
        let h = self.io.h;
        if !(h.mf > self.mflst || h.mt > self.mtlst) {
            let s = format!(
                "{}{}{} WARNING...MF/MT Less than Last MF/MT={}{}",
                i(h.mf, 3),
                i(h.mt, 4),
                " ".repeat(32),
                i(self.mflst, 3),
                i(self.mtlst, 4)
            );
            self.lst(s);
        }
        self.mflst = h.mf;
        self.mtlst = h.mt;
    }

    // ------------------------------------------------------------------
    // input
    // ------------------------------------------------------------------

    fn rd_inp(&mut self) -> Option<Vec<u8>> {
        let u = self.io.inp;
        match self.io.u.read(u) {
            Rd::Line(l) => Some(l),
            Rd::Eof => None,
        }
    }

    fn readin(&mut self) {
        let s = format!(
            " Test and Correct Data in the ENDF FORMAT (FIXUP 2026-1)\n{}\n Interpretation of Input Test/Correction Options\n{}",
            dash(),
            dash()
        );
        self.both(s);
        // READ(INP,'(14I1)',END=20,ERR=20) IMOPS
        let mut ok = false;
        if self.istat1 != 1 {
            if let Some(l) = self.rd_inp() {
                ok = true;
                for k in 1..=14 {
                    match rdi(&l, k - 1, 1) {
                        Some(v) => self.imops[k] = v,
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
            }
        }
        if !ok {
            self.istat1 = 1;
            self.imops = [0, 1, 0, 0, 0, 2, 1, 1, 1, 1, 1, 1, 0, 0, 1];
        }
        self.imops[1] = 1;
        if self.imops[2] != 0 {
            let s = format!(
                "{}\n WARNING - Threshold Correction is no longer allowed.\n           This option has resulted in far too much\n           misinterpretation and as such it is judged to\n           be too dangerous to be allowed in this code.\n           For example, the Laboratory frame of reference\n           threshold is temperature dependent = it is not\n           uniquely defined by Q value and atomic weight.\n           This OPTION is IGNORED.\n{}",
                dash(),
                dash()
            );
            self.both(s);
            self.imops[2] = 0;
        }
        if self.imops[3] != 0 {
            let s = format!(
                " WARNING - Extension to 20 MeV is no longer allowed.\n           This option has resulted in far too much\n           misinterpretation and as such it is judged to\n           be too dangerous to be allowed in this code.\n           If the data is not defined by the evaluator\n           this code will not attempt EVALUATION that may\n           not agree with the intent of the evaluator.\n           If you require data to higher energy contact the\n           evaluator.\n           This OPTION is IGNORED.\n{}",
                dash()
            );
            self.both(s);
            self.imops[3] = 0;
        }
        const ANSWER: [&str; 3] = [" No", "Yes", "Yes"];
        const HOWMT: [&str; 3] = ["                    ", "(Read as Input)     ", "(Use Built-in Table)"];
        const TEXT: [&str; 14] = [
            " Correct ZA/AWR in All Sections----------",
            " Correct Thresholds----------------------",
            " Extend Cross Section to 20 MeV----------",
            " Allow Cross Section Deletion------------",
            " Allow Cross Section Reconstruction------",
            " Make All Cross Sections Non-Negative----",
            " Delete Energies Not in Ascending Order--",
            " Delete Duplicate Points-----------------",
            " Check for Ascending MAT/MF/MT Order-----",
            " Check for Legal MF/MT Numbers-----------",
            " Allow Creation of Missing Sections------",
            " Allow Insertion of Energy Points--------",
            " Uniform Energy Grid for ALL MT----------",
            " Delete Section if Cross Section =0------",
        ];
        for k in 1..=14 {
            if self.imops[k] > 2 {
                self.imops[k] = 0;
            }
            let kops = self.imops[k] as usize;
            let mut s = format!("{}  {}", TEXT[k - 1], ANSWER[kops]);
            match k {
                1 => s.push_str(" (Required for ALL ENDF Data)"),
                2 | 3 => s.push_str(" (No Longer Allowed)"),
                4 | 5 => {
                    s.push(' ');
                    s.push_str(HOWMT[kops]);
                }
                _ => {}
            }
            self.lst(s);
        }
        if self.imops[5] < 1 || self.imops[5] > 2 {
            self.both(
                "\n\n\n ERROR - FIXUP Cross Section Reconstruction is MANDATORY.\n         You MUST define option (5) to be 1 or 2.\n         1) YOU input summation rules, or,\n         2) Use built-in summation rules.\n            2) is RECOMMENDED unless you have special\n               summation needs = CAVEAT EMPTOR)\n\n\n",
            );
            self.io.enderror();
        }
        // file names
        let mut got = 0;
        if self.istat1 != 1 {
            if let Some(l) = self.rd_inp() {
                self.namein = fio::rd_a(&l, 0, 72);
                if linear_blank(&self.namein) {
                    self.namein = pad72(b"ENDFB.IN");
                }
                got = 1;
                if let Some(l) = self.rd_inp() {
                    self.nameout = fio::rd_a(&l, 0, 72);
                    if linear_blank(&self.nameout) {
                        self.nameout = pad72(b"ENDFB.OUT");
                    }
                    got = 2;
                }
            }
        }
        if got < 2 {
            if got == 0 {
                self.namein = pad72(b"ENDFB.IN");
            }
            self.nameout = pad72(b"ENDFB.OUT");
            self.istat1 = 1;
        }
        let s = L::new()
            .s(&dash())
            .s("\n ENDF Input and Output Data FilenameS\n ")
            .b(&self.namein)
            .s("\n ")
            .b(&self.nameout);
        self.both(&s.0);
        self.filio2();
        if self.istat2 == 1 {
            let s = L::new().s("\n\n ERROR - Opening ENDF formatted file\n ").b(&self.namein).s("\n\n");
            self.both(&s.0);
            self.io.enderror();
        }
        self.rules();
        self.tables();
    }

    /// Input and built-in summation/deletion rules (READIN, 280-660).
    fn rules(&mut self) {
        let mut indel = 0;
        let mut inmake = 0;
        let mut ierr = 0;
        if self.imops[4] != 2 {
            self.idel = 0;
        }
        if self.imops[5] != 2 {
            self.make = 0;
        }
        if self.imops[4] == 1 || self.imops[5] == 1 {
            let head = format!(
                "{}\n Input Summation/Deletion/Threshold Exclusion Rules\n{}\n    MT = MT Ranges and Messages\n{}",
                dash(),
                dash(),
                dash()
            );
            self.both(head);
            loop {
                // 290
                let mut linein = [b' '; 73];
                let mut have = false;
                if self.istat1 != 1 {
                    if let Some(l) = self.rd_inp() {
                        linein[1..].copy_from_slice(&fio::rd_a(&l, 0, 72));
                        have = true;
                    }
                }
                if !have {
                    self.istat1 = 1;
                }
                let (mti, itype, krange) = self.scaner(&linein);
                if mti <= 0 && krange <= 0 {
                    break;
                }
                if itype == 1 {
                    for k in 1..=krange as usize {
                        indel += 1;
                        let ii = (indel as usize).min(20);
                        self.mtdel[1][ii] = self.mtread[1][k].abs();
                        self.mtdel[2][ii] = self.mtread[2][k].abs();
                        let s = self.fmt910(self.mtdel[1][ii], self.mtdel[2][ii]);
                        self.lst(s);
                        if self.mtdel[1][ii] > self.mtdel[2][ii] {
                            self.lst(ERR1070);
                            ierr += 1;
                        }
                    }
                    if self.imops[4] != 1 {
                        ierr += 1;
                        self.lst(ERR1000);
                        continue;
                    }
                    if indel < 20 {
                        continue;
                    }
                    ierr += 1;
                    self.lst(format!("{}ERROR---Over 20 Deletion Requests.", " ".repeat(12)));
                    continue;
                }
                // 350: summation, ratio or product
                let mut makep1 = inmake;
                inmake += 1;
                if inmake <= 20 {
                    makep1 = inmake;
                }
                let m = (makep1 as usize).min(20);
                self.mtmake[m] = mti;
                self.mtrang[m] = krange;
                for j in 1..=krange as usize {
                    self.mtadd[1][j][m] = self.mtread[1][j];
                    self.mtadd[2][j][m] = self.mtread[2][j];
                    self.mtadd[3][j][m] = 0;
                    self.msign[j] = b'+';
                    if itype == 3 {
                        self.msign[j] = b'X';
                    }
                    if itype == 4 {
                        self.msign[j] = b'/';
                    }
                    if self.mtread[1][j] < 0 {
                        self.msign[j] = b'-';
                    }
                    self.mtread[1][j] = self.mtread[1][j].abs();
                    self.mtread[2][j] = self.mtread[2][j].abs();
                }
                if itype == 3 || itype == 4 {
                    self.mtadd[3][1][m] = itype;
                    self.mtrang[m] = 1;
                    let (a, b) = (self.mtread[1][1], self.mtread[2][1]);
                    if itype == 3 {
                        if b < a {
                            self.mtadd[3][1][m] = -3;
                        }
                        self.lst(format!("{} = ({}/{}) WARNING - Defining a Ratio", i(mti, 6), i(a, 3), i(b, 3)));
                    } else {
                        self.lst(format!("{} = ({}*{}) WARNING - Defining a Product", i(mti, 6), i(a, 3), i(b, 3)));
                    }
                    if a == b {
                        self.lst(format!(
                            "{} 2 Different MT Numbers Required for Ratio or Product",
                            " ".repeat(12)
                        ));
                        ierr += 1;
                    }
                } else {
                    let items: Vec<(u8, i32, i32)> = (1..=krange as usize)
                        .map(|k| (self.msign[k], self.mtread[1][k], self.mtread[2][k]))
                        .collect();
                    self.lst(fmt960(mti, &items));
                    for k in 1..=krange as usize {
                        if self.mtread[1][k] > self.mtread[2][k] {
                            self.lst(ERR1070);
                            ierr += 1;
                        }
                    }
                }
                // 400
                if self.imops[5] != 1 {
                    ierr += 1;
                    self.lst(ERR1000);
                    continue;
                }
                if inmake <= 20 {
                    continue;
                }
                ierr += 1;
                self.lst(format!("{}ERROR---Input Summations Not Allowed.", " ".repeat(12)));
            }
            // 420
            if ierr > 0 {
                let s = format!("{}\n ERRORS in Input Data---Execution Terminated\n{}", dash(), dash());
                self.both(s);
                self.io.enderror();
            }
            if indel > 0 {
                self.idel = 0;
            }
            if inmake > 0 {
                self.make = 0;
            }
        }
        // 440
        if self.idel > 0 || self.make > 0 {
            let head = format!(
                "{}\n Built-in Summation/Deletion/Threshold Exclusion Rules\n{}\n    MT = MT Ranges and Messages\n{}",
                dash(),
                dash(),
                dash()
            );
            self.lst(head);
            ierr = 0;
            for m in 1..=self.idel.max(0) as usize {
                let s = self.fmt910(self.mtdel[1][m], self.mtdel[2][m]);
                self.lst(s);
                if self.mtdel[1][m] <= 0 {
                    self.lst(format!("{}ERROR---MT MUST be Positive (Check Blank Common)", " ".repeat(12)));
                    ierr += 1;
                }
            }
            if self.make > 0 {
                self.lst(format!(
                    "{}\n Neutrons - ENDF-5 and Earlier Versions of ENDF\n{}",
                    dash(),
                    dash()
                ));
                for m in 1..=self.make as usize {
                    let (mt, k) = (self.mtmake[m], self.mtran5[m]);
                    let add = self.mtadd5;
                    ierr += self.show_rule(mt, k, |j, n| add[j][n][m]);
                }
                self.lst(format!("{}\n Neutrons - ENDF-6\n{}", dash(), dash()));
                for m in 1..=self.make as usize {
                    let (mt, k) = (self.mtmake[m], self.mtran6[m]);
                    let add = self.mtadd6;
                    ierr += self.show_rule(mt, k, |j, n| add[j][n][m]);
                }
                self.lst(format!(
                    "{}\n Photons, Electrons and Positrons - ENDF-6\n{}",
                    dash(),
                    dash()
                ));
                for m in 1..=self.makep.max(0) as usize {
                    let (mt, k) = (self.mtmakp[m], self.mtranp[m]);
                    let add = self.mtaddp;
                    ierr += self.show_rule(mt, k, |j, n| add[j][n][m]);
                }
            }
        }
        // 650
        self.lst(dash());
        if ierr > 0 {
            let s = format!(" ERRORS in Built-in Data---Execution Terminated\n{}", dash());
            self.both(s);
            self.io.enderror();
        }
        if self.make <= 0 {
            self.make = inmake;
        }
        if self.idel <= 0 {
            self.idel = indel;
        }
    }

    /// One built-in rule of READIN (labels 470-520); returns errors.
    fn show_rule(&mut self, mt: i32, k: i32, add: impl Fn(usize, usize) -> i32) -> i32 {
        let mut ierr = 0;
        if k > 0 {
            for j in 1..=k as usize {
                self.mtread[1][j] = add(1, j).abs();
                self.mtread[2][j] = add(2, j).abs();
                self.msign[j] = if add(1, j) < 0 { b'-' } else { b'+' };
            }
            let items: Vec<(u8, i32, i32)> =
                (1..=k as usize).map(|j| (self.msign[j], self.mtread[1][j], self.mtread[2][j])).collect();
            self.lst(fmt960(mt, &items));
        } else {
            self.lst(fmt960(mt, &[]));
        }
        if !(mt > 0 && k > 0) {
            self.lst(fmt960(mt, &[]));
            self.lst(format!(
                "{}ERROR---MT and Number of Ranges MUST be Positive (Check Blank Commen)",
                " ".repeat(12)
            ));
            return 1;
        }
        for j in 1..=k as usize {
            if self.mtread[1][j] > self.mtread[2][j] {
                self.lst(ERR1070);
                ierr += 1;
            }
        }
        ierr
    }

    fn fmt910(&self, a: i32, b: i32) -> String {
        format!("{}({},{}) WARNING - Defining Deletion", " ".repeat(9), i(a, 3), i(b, 3))
    }

    /// Sections to create and energies to insert (READIN, 670-860).
    fn tables(&mut self) {
        if self.imops[11] <= 0 {
            self.makct = 0;
        } else {
            let mut ii = 1;
            'outer: while ii <= 50 {
                // 680
                let mut got = false;
                if self.istat1 != 1 {
                    if let Some(l) = self.rd_inp() {
                        let (ok, v) = self.read690(&l, 4);
                        self.l1htab[ii] = v[0].unwrap_or(self.l1htab[ii]);
                        self.l2htab[ii] = v[1].unwrap_or(self.l2htab[ii]);
                        self.mattab[ii] = v[2].unwrap_or(self.mattab[ii]);
                        self.mttab[ii] = v[3].unwrap_or(self.mttab[ii]);
                        if ok {
                            self.c1htab[ii] = in9(&self.field6[1]);
                            self.c2htab[ii] = in9(&self.field6[2]);
                            got = true;
                        }
                    }
                }
                if !got {
                    self.istat1 = 1;
                    self.mattab[ii] = 0;
                    self.mttab[ii] = 0;
                }
                if self.mttab[ii] <= 0 {
                    break 'outer;
                }
                if ii == 1 {
                    self.lst(format!(
                        " If Not Present the Following Sections will be Created\n{}\n{}C1{}C2{}L1{}L2  MAT  MT\n{}",
                        dash(),
                        " ".repeat(10),
                        " ".repeat(9),
                        " ".repeat(9),
                        " ".repeat(9),
                        dash()
                    ));
                }
                let (a, b) = (self.c1htab[ii], self.c2htab[ii]);
                self.f6(1, a);
                self.f6(2, b);
                let s = self.fmt1090(self.l1htab[ii], self.l2htab[ii], self.mattab[ii], self.mttab[ii]);
                self.lst(s);
                let mut got = false;
                if self.istat1 != 1 {
                    if let Some(l) = self.rd_inp() {
                        let (ok, v) = self.read690(&l, 2);
                        self.l1tab[ii] = v[0].unwrap_or(self.l1tab[ii]);
                        self.l2tab[ii] = v[1].unwrap_or(self.l2tab[ii]);
                        if ok {
                            self.c1tab[ii] = in9(&self.field6[1]);
                            self.c2tab[ii] = in9(&self.field6[2]);
                            got = true;
                        }
                    }
                }
                if !got {
                    self.istat1 = 1;
                    self.c1tab[ii] = 0.0;
                    self.c2tab[ii] = 0.0;
                    self.l1tab[ii] = 0;
                    self.l2tab[ii] = 0;
                }
                let (a, b) = (self.c1tab[ii], self.c2tab[ii]);
                self.f6(1, a);
                self.f6(2, b);
                let s = self.fmt1090(self.l1tab[ii], self.l2tab[ii], self.mattab[ii], self.mttab[ii]);
                self.lst(s);
                if ii > 1 {
                    let dup = (1..ii).any(|j| self.mattab[j] == self.mattab[ii] && self.mttab[j] == self.mttab[ii]);
                    if dup {
                        self.both(format!("{} Duplicate MAT/MT Ignored", " ".repeat(54)));
                        continue 'outer;
                    }
                }
                ii += 1;
            }
            self.makct = ii as i32 - 1;
            if self.makct == 0 {
                self.both(format!("{}\n No Sections Will be Created", dash()));
            }
        }
        // 780
        self.nxins = 0;
        if self.imops[12] > 0 {
            let mut n = 1;
            while n <= 50 {
                if self.istat1 == 1 {
                    break;
                }
                let l = match self.rd_inp() {
                    Some(l) => l,
                    None => break,
                };
                let fld = fio::rd_a(&l, 0, 11);
                let a = rdi(&l, 11, 4);
                if let Some(a) = a {
                    self.matins[n] = a;
                }
                let b = if a.is_some() { rdi(&l, 15, 3) } else { None };
                if let Some(b) = b {
                    self.mtins[n] = b;
                }
                if a.is_none() || b.is_none() {
                    break;
                }
                self.xins[n] = in9(&fld);
                if self.xins[n] <= 0.0 {
                    break;
                }
                if n == 1 {
                    self.lst(format!(
                        "{}\n If Not Present the Following Energies Will be Inserted\n{}\n   Energy-eV   MAT    MT\n{}",
                        dash(),
                        dash(),
                        dash()
                    ));
                }
                let x = self.xins[n];
                self.f6(1, x);
                let s = format!(" {}{}{}", self.f6s(1), i(self.matins[n], 6), i(self.mtins[n], 6));
                self.lst(s);
                n += 1;
            }
            self.nxins = n as i32 - 1;
            if self.nxins > 1 {
                let mut kx = self.nxins as usize;
                for _ in 2..=self.nxins {
                    let mut ibig = 1;
                    for j in 2..=kx {
                        if self.xins[j] >= self.xins[ibig] {
                            ibig = j;
                        }
                    }
                    if ibig != kx {
                        self.xins.swap(ibig, kx);
                        self.matins.swap(ibig, kx);
                        self.mtins.swap(ibig, kx);
                    }
                    kx -= 1;
                }
            }
            if self.nxins <= 0 {
                self.lst(format!("{}\n No Energy Points Will be Inserted", dash()));
            }
        }
        self.both(dash());
    }

    /// READ(INP,'(22A1,2I11,I4,I3)') FIELD6(1:2), and `n` integers.
    /// Returns whether the read worked and the integers read before an
    /// error.
    fn read690(&mut self, l: &[u8], n: usize) -> (bool, [Option<i32>; 4]) {
        let a = fio::rd_a(l, 0, 22);
        self.field6[1].copy_from_slice(&a[..11]);
        self.field6[2].copy_from_slice(&a[11..]);
        let cols = [(22, 11), (33, 11), (44, 4), (48, 3)];
        let mut v = [None; 4];
        for k in 0..n {
            match rdi(l, cols[k].0, cols[k].1) {
                Some(x) => v[k] = Some(x),
                None => return (false, v),
            }
        }
        (true, v)
    }

    fn fmt1090(&self, l1: i32, l2: i32, mat: i32, mt: i32) -> String {
        format!(" {}{}{}{}{}{}", self.f6s(1), self.f6s(2), i(l1, 11), i(l2, 11), i(mat, 5), i(mt, 4))
    }

    /// SCANER: interpret one rule line; MTREAD gets the MT ranges.
    fn scaner(&mut self, linein: &[u8; 73]) -> (i32, i32, i32) {
        const TYPEIT: &[u8; 5] = b"SDTRP";
        let mut itype = 0;
        let mut mti = 0;
        for n in 1..=5 {
            let c = linein[n];
            if mti == 0 {
                if let Some(it) = TYPEIT.iter().position(|&t| t == c) {
                    itype = it as i32;
                    if itype == 2 {
                        let s = format!(
                            " {}\n ERROR - Threshold Correction is no longer allowed.\n         Correct Input Parameters and re-run.\n {}",
                            "=".repeat(78),
                            "=".repeat(78)
                        );
                        self.both(s);
                        self.io.enderror();
                    }
                    continue;
                }
            }
            if c.is_ascii_digit() {
                mti = 10 * mti + (c - b'0') as i32;
            }
        }
        let mut krange = 0;
        let mut kfield = 3;
        let mut idigit = 0;
        let mut mdig = 0;
        let mut isign = 1;
        for n in 6..=72 {
            let c = linein[n];
            if c.is_ascii_digit() {
                idigit += 1;
                mdig = 10 * mdig + (c - b'0') as i32;
                continue;
            }
            if idigit > 0 {
                kfield += 1;
                if kfield >= 3 {
                    if krange >= 10 {
                        return (mti, itype, krange);
                    }
                    krange += 1;
                    kfield = 1;
                }
                self.mtread[kfield][krange as usize] = isign * mdig;
                idigit = 0;
                mdig = 0;
                isign = 1;
            }
            if c == b'-' {
                isign = -1;
            }
        }
        if idigit > 0 {
            kfield += 1;
            if kfield >= 3 {
                if krange >= 10 {
                    return (mti, itype, krange);
                }
                krange += 1;
                kfield = 1;
            }
            self.mtread[kfield][krange as usize] = isign * mdig;
        }
        if kfield == 1 {
            self.mtread[2][krange as usize] = 0;
        }
        (mti, itype, krange)
    }

    fn filio1(&mut self) {
        self.io.inp = 2;
        self.io.outp = 3;
        self.io.itape = 10;
        self.io.otape = 11;
        self.iscra = 12;
        self.iscrb = 14;
        self.iscrc = 15;
        self.iscrd = 16;
        self.iscre = 17;
        self.io.u.open(3, "FIXUP.LST");
        for u in [12, 14, 15, 16, 17] {
            self.io.u.open_scratch(u);
        }
        self.istat1 = if self.io.u.open_old(2, "FIXUP.INP") { 0 } else { 1 };
    }

    fn filio2(&mut self) {
        let out = name_str(&self.nameout);
        let inn = name_str(&self.namein);
        let o = self.io.otape;
        self.io.u.open(o, &out);
        let t = self.io.itape;
        self.istat2 = if self.io.u.open_old(t, &inn) { 0 } else { 1 };
    }

    fn xblock(&mut self) {
        self.idel = 1;
        self.mtdel[1][1] = 3;
        self.mtdel[2][1] = 3;
        self.make = MTMAKX.len() as i32;
        let mut a5 = [[[0; 21]; 16]; 4];
        let mut a6 = [[[0; 21]; 16]; 4];
        for m in 1..=11 {
            for (k, &(x, y)) in MTADD5X[m - 1].iter().enumerate() {
                a5[1][k + 1][m] = x;
                a5[2][k + 1][m] = y;
            }
            for (k, &(x, y)) in MTADD6X[m - 1].iter().enumerate() {
                a6[1][k + 1][m] = x;
                a6[2][k + 1][m] = y;
            }
        }
        for m in 1..=11 {
            self.mtran5[m] = (1..=15).rev().find(|&k| a5[2][k][m] != 0).unwrap_or(0) as i32;
            self.mtran6[m] = (1..=15).rev().find(|&k| a6[2][k][m] != 0).unwrap_or(0) as i32;
        }
        for m in 1..=11 {
            self.mtmake[m] = MTMAKX[m - 1];
            self.mtrang[m] = self.mtran6[m];
            for k in 1..=15 {
                for j in 1..=2 {
                    self.mtadd[j][k][m] = a6[j][k][m];
                    self.mtadd5[j][k][m] = a5[j][k][m];
                    self.mtadd6[j][k][m] = a6[j][k][m];
                }
                self.mtadd[3][k][m] = 0;
            }
        }
        self.makep = MTMAPX.len() as i32;
        for m in 1..=3 {
            self.mtmakp[m] = MTMAPX[m - 1];
            let mut ap = [[0; 16]; 3];
            for (k, &(x, y)) in MTADPX[m - 1].iter().enumerate() {
                ap[1][k + 1] = x;
                ap[2][k + 1] = y;
            }
            self.mtranp[m] = (1..=15).rev().find(|&k| ap[2][k] != 0).unwrap_or(0) as i32;
            for j in 1..=2 {
                for l in 1..=10 {
                    self.mtaddp[j][l][m] = ap[j][l];
                }
            }
        }
    }

    fn mtreadin(&mut self) -> i32 {
        for k in 1..=1000 {
            self.mttaba[k] = [b' '; 40];
            for j in 1..=5 {
                self.mttabb[j][k] = 0;
            }
        }
        let mut exempt: Vec<usize> = vec![1, 10, 18, 19, 101, 151];
        exempt.extend(201..=218);
        exempt.push(222);
        exempt.extend(251..=255);
        exempt.extend(301..=452);
        exempt.extend(454..=460);
        exempt.extend([500, 501, 505, 506, 523, 525, 533]);
        exempt.extend(851..=870);
        for j in exempt {
            self.mttabb[4][j] = 1;
        }
        if !self.io.u.open_old(9, "MT.DAT") {
            let s = format!(
                "{}\n WARNING - ERROR opening MT Definitions (MT.DAT).\n           Cannot Check MT Summation rules.\n           Will continue processing.\n{}",
                dash(),
                dash()
            );
            fio::out(&s);
            self.lst(&s);
            return 0;
        }
        for _ in 1..=1000 {
            let l = match self.io.u.read(9) {
                Rd::Line(l) => l,
                Rd::Eof => break,
            };
            let m1 = fio::rd_i(&l, 0, 4, 9);
            let m2 = fio::rd_i(&l, 4, 4, 9);
            let t = fio::rd_a(&l, 17, 40);
            if m1 <= 0 {
                continue;
            }
            for j in m1..=m2 {
                if (1..=1000).contains(&j) {
                    self.mttabb[1][j as usize] = 1;
                    self.mttaba[j as usize].copy_from_slice(&t);
                }
            }
        }
        self.io.u.close(9);
        1
    }

    fn tabb(&self, j: usize, k: i32) -> i32 {
        if (1..=1000).contains(&k) {
            self.mttabb[j][k as usize]
        } else {
            0
        }
    }

    fn tabb_inc(&mut self, j: usize, k: i32) {
        if (1..=1000).contains(&k) {
            self.mttabb[j][k as usize] += 1;
        }
    }

    fn mtchek(&mut self) {
        if self.imops[4] == 2 && self.idel > 0 {
            for m in 1..=self.idel as usize {
                for j in self.mtdel[1][m]..=self.mtdel[2][m] {
                    if self.tabb(1, j) > 0 {
                        continue;
                    }
                    let s = format!(" WARNING...MT={} Not Defined for DELETION", i(j, 5));
                    fio::out(&s);
                    self.lst(s);
                }
            }
        }
        if self.imops[5] != 2 {
            return;
        }
        for (pass, n, kmax) in [(1, self.make, 15), (2, self.makep, 10)] {
            let msg = if pass == 1 {
                " WARING...MT={} Not Defined for Neutron SUMMATION"
            } else {
                " WARNING...MT={} Not Defined for Photon SUMMATION"
            };
            let warn = |mt: i32| msg.replace("{}", &i(mt, 5));
            for m in 1..=n.max(0) as usize {
                let mtuse = if pass == 1 { self.mtmake[m] } else { self.mtmakp[m] };
                self.tabb_inc(2, mtuse);
                if self.tabb(1, mtuse) <= 0 {
                    let s = warn(mtuse);
                    fio::out(&s);
                    self.lst(s);
                }
                for k in 1..=kmax {
                    let (a, b) = if pass == 1 {
                        (self.mtadd[1][k][m], self.mtadd[2][k][m])
                    } else {
                        (self.mtaddp[1][k][m], self.mtaddp[2][k][m])
                    };
                    let (jj1, jj2) = (a.abs(), b.abs());
                    if jj1 <= 0 {
                        break;
                    }
                    for j in jj1..=jj2 {
                        if self.tabb(4, j) > 0 {
                            continue;
                        }
                        self.tabb_inc(3, j);
                        if self.tabb(3, j) > 1 {
                            let what = if pass == 1 { " #1 neutrons" } else { " #2 photons" };
                            fio::out(format!(" k/j/#={}{}{}{}", i(k as i32, 5), i(j, 5), i(self.tabb(3, j), 5), what));
                        }
                        if self.tabb(1, j) > 0 {
                            continue;
                        }
                        let s = warn(j);
                        fio::out(&s);
                        self.lst(s);
                    }
                }
            }
        }
        for k in 1..=1000 {
            if self.mttabb[4][k] > 0 || self.mttabb[1][k] <= 0 {
                continue;
            }
            if self.mttabb[3][k] <= 0 {
                let s = L::new()
                    .s(" WARNING...MT=")
                    .s(&i(k as i32, 5))
                    .s(" ")
                    .b(&self.mttaba[k])
                    .s(" Not Used in SUMMATION");
                self.lst(&s.0);
                fio::out(&s.0);
            }
        }
        for k in 1..=1000 {
            if self.mttabb[1][k] <= 0 {
                continue;
            }
            if self.mttabb[3][k] > 1 {
                let s = L::new()
                    .s(" WARNING..MT=")
                    .s(&i(k as i32, 5))
                    .s(" ")
                    .b(&self.mttaba[k])
                    .s(" Used")
                    .s(&i(self.mttabb[3][k], 2))
                    .s(" Times in SUMMATION");
                self.lst(&s.0);
                fio::out(&s.0);
            }
        }
    }
}

const ERR1000: &str = "            ERROR---Input Deletions Not Allowed.";
const ERR1070: &str = "            ERROR---MT Range is Not in Ascending Order.";

fn linear_blank(b: &[u8]) -> bool {
    crate::prustpro::linear::blank(b)
}

fn pad72(s: &[u8]) -> Vec<u8> {
    let mut v = vec![b' '; 72];
    v[..s.len()].copy_from_slice(s);
    v
}

/// A CHARACTER*72 file name as gfortran uses it (trailing blanks off).
fn name_str(b: &[u8]) -> String {
    let s = String::from_utf8_lossy(b).into_owned();
    s.trim_end_matches(' ').to_string()
}

// ----------------------------------------------------------------------
// sections
// ----------------------------------------------------------------------

impl Fx {
    fn temp_logic(&mut self) {
        if self.iverse == 6 {
            return;
        }
        if self.io.ld.l2 > 0 {
            self.temp3 = self.temp1;
        } else {
            self.temp3 = self.io.ld.c1;
            if self.io.h.mt == 1 {
                self.temp1 = self.temp3;
            }
        }
    }

    /// Formats 460-490, 150-180: I3,I4,I8,1X,11A1,1X,11A1 and a message.
    fn line_pts(&mut self, n2: i32, msg: &str) {
        let (t, c2) = (self.temp3, self.io.ld.c2);
        self.f6(1, t);
        self.f6(2, c2);
        let s = format!(
            "{}{}{} {} {}{}",
            i(self.io.h.mf, 3),
            i(self.io.h.mt, 4),
            i(n2, 8),
            self.f6s(1),
            self.f6s(2),
            msg
        );
        self.both(s);
    }

    fn file1a(&mut self) {
        self.contof();
        self.cardif();
        self.iverse = 4;
        let lisox = self.io.ld.l2;
        if !(self.io.ld.n1 > 0 && self.io.ld.n2 == 0) {
            let n2in = self.io.ld.n2;
            self.cardof();
            self.cardif();
            self.iverse = 5;
            if n2in > 0 {
                self.awi = self.io.ld.c1;
                if self.awi <= 0.0 {
                    self.awi = 0.0;
                }
                self.f1a_nsub = self.io.ld.n1;
                self.cardof();
                self.cardif();
                self.iverse = 6;
                self.liso = lisox;
                self.temp3 = self.io.ld.c1;
            }
        }
        // 10
        const FMTTAB: [&[u8; 16]; 3] = [b"ENDF-4 FORMAT   ", b"ENDF-5 FORMAT   ", b"ENDF-6 FORMAT   "];
        self.fmthol = *FMTTAB[(self.iverse - 4) as usize];
        if !(self.iverse == 6 || self.imops[5] != 2) {
            for ii in 1..=20 {
                self.mtrang[ii] = self.mtran5[ii];
                for k in 1..=15 {
                    for j in 1..=2 {
                        self.mtadd[j][k][ii] = self.mtadd5[j][k][ii];
                    }
                    self.mtadd[3][k][ii] = 0;
                }
            }
        } else if self.f1a_nsub == 3 {
            self.make = self.makep;
            for ii in 1..=self.make.max(0) as usize {
                self.mtmake[ii] = self.mtmakp[ii];
                self.mtrang[ii] = self.mtranp[ii];
                for k in 1..=15 {
                    for j in 1..=2 {
                        self.mtadd[j][k][ii] = self.mtaddp[j][k][ii];
                    }
                    self.mtadd[3][k][ii] = 0;
                }
            }
        }
        // 100
        let n1in = self.io.ld.n1;
        self.io.ld.n1 += 15;
        for p in 0..14 {
            let ip = p + 2;
            let yes: &[u8; 3] = if self.imops[p + 1] > 0 { b"Yes" } else { b"No " };
            self.progdoc[ip][62..65].copy_from_slice(yes);
        }
        self.progdoc[1][62..66].copy_from_slice(b"****");
        self.cardof();
        for _ in 0..n1in.max(0) {
            self.io.copy1();
        }
        for k in 1..=15 {
            let p = self.progdoc[k];
            self.io.hollyo(&p);
        }
        self.copysf();
    }

    fn file1b(&mut self) {
        self.contof();
        self.cardif();
        self.cardof();
        self.io.elast = 0.0;
        let (mf, mt) = (self.io.h.mf, self.io.h.mt);
        if self.io.h.l2 != 2 {
            let s = format!(
                "{}{}{}{} Not Tabulated, Linear Interpolable\n{} EXECUTION TERMINATED",
                i(mf, 3),
                i(mt, 4),
                i(self.io.ld.n2, 8),
                " ".repeat(24),
                " ".repeat(39)
            );
            self.both(s);
            self.io.enderror();
        }
        let n1 = self.io.ld.n1;
        let n2 = self.io.ld.n2;
        self.io.terpi(&mut self.nbt[1..], &mut self.int[1..], (n1.max(0) as usize).min(100));
        self.io.terptest(&self.nbt[1..], &self.int[1..], n1, n2, 3);
        self.io.terpo(&self.nbt[1..], &self.int[1..], (n1.max(0) as usize).min(100));
        if n2 > self.npage {
            let s = format!(
                "{}{}{}{} Over{} Energy Points\n{} EXECUTION TERMINATED",
                i(mf, 3),
                i(mt, 4),
                i(n2, 8),
                " ".repeat(24),
                i(self.npage, 6),
                " ".repeat(39)
            );
            self.both(s);
            self.io.enderror();
        }
        self.mfcore = mf;
        self.mtcore = mt;
        self.n2core = n2;
        self.both(format!("{}{}{}{} Nu-Bar", i(mf, 3), i(mt, 4), i(n2, 8), " ".repeat(24)));
        let n = n2.max(0) as usize;
        self.io.pointi(&mut self.xcore[1..], &mut self.ycore[1..], n);
        self.io.pointo(&self.xcore[1..], &self.ycore[1..], n);
        self.copysf();
    }

    fn filex(&mut self) {
        self.io.maxie0();
        self.mfhin = self.io.h.mf;
        if self.mfhin != 3 {
            self.fx_makes = self.make;
            for ii in 1..=self.make.max(0) as usize {
                self.fx_mtmaks[ii] = self.mtmake[ii];
                self.fx_mtrans[ii] = self.mtrang[ii];
                for j in 1..=2 {
                    for k in 1..=15 {
                        self.fx_mtadds[j][k][ii] = self.mtadd[j][k][ii];
                    }
                }
            }
            self.make = self.makep;
            for ii in 1..=self.make.max(0) as usize {
                self.mtmake[ii] = self.mtmakp[ii];
                self.mtrang[ii] = self.mtranp[ii];
                for j in 1..=2 {
                    for k in 1..=15 {
                        self.mtadd[j][k][ii] = self.mtaddp[j][k][ii];
                    }
                }
            }
        }
        self.pass1();
        self.pass2();
        self.pass3();
        self.pass4();
        if self.mfhin != 3 {
            self.make = self.fx_makes;
            for ii in 1..=self.make.max(0) as usize {
                self.mtmake[ii] = self.fx_mtmaks[ii];
                self.mtrang[ii] = self.fx_mtrans[ii];
                for k in 1..=15 {
                    for j in 1..=2 {
                        self.mtadd[j][k][ii] = self.fx_mtadds[j][k][ii];
                    }
                    self.mtadd[3][k][ii] = 0;
                }
            }
        }
    }

    fn incore(&self) -> [i32; 8] {
        let h = self.io.h;
        [0, h.l1, h.l2, h.n1, h.n2, h.mat, h.mf, h.mt]
    }

    fn set_incore(&mut self, v: [i32; 8]) {
        let h = &mut self.io.h;
        h.l1 = v[1];
        h.l2 = v[2];
        h.n1 = v[3];
        h.n2 = v[4];
        h.mat = v[5];
        h.mf = v[6];
        h.mt = v[7];
    }

    fn write_head(&mut self, u: i32) {
        let (h, d) = (self.io.h, self.io.ld);
        let rec = vec![
            Val::D(h.c1),
            Val::D(h.c2),
            Val::I(h.l1),
            Val::I(h.l2),
            Val::I(h.n1),
            Val::I(h.n2),
            Val::I(h.mat),
            Val::I(h.mf),
            Val::I(h.mt),
            Val::D(d.c1),
            Val::D(d.c2),
            Val::I(d.l1),
            Val::I(d.l2),
            Val::I(d.n1),
            Val::I(d.n2),
        ];
        self.io.u.uwrite(u, rec);
    }

    fn read_head(&mut self, u: i32) {
        let r = self.io.u.uread_req(u);
        let h = &mut self.io.h;
        h.c1 = r[0].d();
        h.c2 = r[1].d();
        h.l1 = r[2].i();
        h.l2 = r[3].i();
        h.n1 = r[4].i();
        h.n2 = r[5].i();
        h.mat = r[6].i();
        h.mf = r[7].i();
        h.mt = r[8].i();
        let d = &mut self.io.ld;
        d.c1 = r[9].d();
        d.c2 = r[10].d();
        d.l1 = r[11].i();
        d.l2 = r[12].i();
        d.n1 = r[13].i();
        d.n2 = r[14].i();
    }

    fn wr_a(&mut self, u: i32) {
        self.io.u.uwrite_arrs(u, &[&self.xa, &self.ya]);
    }
    fn rd_a(&mut self, u: i32) {
        self.io.u.uread_arrs_req(u, &mut [&mut self.xa, &mut self.ya]);
    }
    fn wr_b(&mut self, u: i32) {
        self.io.u.uwrite_arrs(u, &[&self.xb, &self.yb]);
    }
    fn rd_b(&mut self, u: i32) {
        self.io.u.uread_arrs_req(u, &mut [&mut self.xb, &mut self.yb]);
    }
    fn wr_c(&mut self, u: i32) {
        self.io.u.uwrite_arrs(u, &[&self.xc, &self.yc]);
    }
    fn rd_c(&mut self, u: i32) {
        self.io.u.uread_arrs_req(u, &mut [&mut self.xc, &mut self.yc]);
    }

    fn pass1(&mut self) {
        self.mtcx = 0;
        self.mtdx = 0;
        self.mtex = 0;
        for k in 1..=self.makct.max(0) as usize {
            self.imused[k] = 0;
        }
        self.p1_nsave = 0;
        let c = self.iscrc;
        self.io.u.rewind(c);
        let mut lab = 90;
        let mut ii: usize = 0;
        let mut lxins1 = 0usize;
        let mut lxins2 = 0usize;
        loop {
            match lab {
                10 => {
                    if self.p1_nsave > 0 {
                        self.io.h.c1 = self.p1_c1hs;
                        self.io.h.c2 = self.p1_c2hs;
                        let v = self.p1_isave;
                        self.set_incore(v);
                        self.p1_nsave = 0;
                        lab = 50;
                    } else {
                        self.p1_nsave = 0;
                        lab = 40;
                    }
                }
                40 => {
                    self.contif();
                    lab = 50;
                }
                50 => {
                    if self.io.h.mt > 0 {
                        lab = 70;
                        continue;
                    }
                    if self.io.h.mf > 0 {
                        lab = 40;
                        continue;
                    }
                    lab = 450;
                    for k in 1..=self.makct.max(0) as usize {
                        if self.imused[k] != 0 {
                            continue;
                        }
                        if self.mattab[k] <= 0 || self.io.h.mat == self.mattab[k] {
                            ii = k;
                            lab = 120;
                            break;
                        }
                    }
                }
                70 => {
                    if self.imops[9] > 0 {
                        let h = self.io.h;
                        if !(h.mat == self.matlst && h.mf == self.mflst) {
                            let s = format!(
                                "{}{}{} MAT={} WARNING... Expect Same MAT/MF as Last MAT/MF={}{}",
                                i(h.mf, 3),
                                i(h.mt, 4),
                                " ".repeat(32),
                                i(h.mat, 5),
                                i(self.matlst, 5),
                                i(self.mflst, 3)
                            );
                            self.lst(s);
                        }
                        if h.mt <= self.mtlst {
                            let s = format!(
                                "{}{}{} WARNING...Expect MT Greater than Last MT={}",
                                i(h.mf, 3),
                                i(h.mt, 4),
                                " ".repeat(32),
                                i(self.mtlst, 4)
                            );
                            self.lst(s);
                        }
                    }
                    lab = 90;
                }
                90 => {
                    self.matlst = self.io.h.mat;
                    self.mflst = self.io.h.mf;
                    self.mtlst = self.io.h.mt;
                    lab = 180;
                    for k in 1..=self.makct.max(0) as usize {
                        if self.imused[k] != 0 {
                            continue;
                        }
                        if self.mattab[k] > 0 && self.io.h.mat != self.mattab[k] {
                            continue;
                        }
                        if self.io.h.mt == self.mttab[k] {
                            ii = k;
                            lab = 160;
                            break;
                        }
                        if self.io.h.mt > self.mttab[k] {
                            ii = k;
                            lab = 120;
                            break;
                        }
                    }
                }
                120 => {
                    for j in ii..=self.makct.max(0) as usize {
                        if self.imused[j] != 0 {
                            continue;
                        }
                        if self.mattab[j] > 0 && self.io.h.mat != self.mattab[j] {
                            continue;
                        }
                        if self.mttab[j] < self.mttab[ii] {
                            ii = j;
                        }
                    }
                    self.p1_nsave = 1;
                    self.p1_c1hs = self.io.h.c1;
                    self.p1_c2hs = self.io.h.c2;
                    self.p1_isave = self.incore();
                    let h = &mut self.io.h;
                    h.c1 = self.c1htab[ii];
                    h.c2 = self.c2htab[ii];
                    h.l1 = self.l1htab[ii];
                    h.l2 = self.l2htab[ii];
                    h.n1 = 0;
                    h.n2 = 0;
                    let d = &mut self.io.ld;
                    d.c1 = self.c1tab[ii];
                    d.c2 = self.c2tab[ii];
                    d.l1 = self.l1tab[ii];
                    d.l2 = self.l2tab[ii];
                    d.n1 = 0;
                    d.n2 = 0;
                    self.io.h.mt = self.mttab[ii];
                    self.io.h.mf = self.mfhin;
                    self.mtlst = self.io.h.mt;
                    self.mflst = self.io.h.mf;
                    self.imused[ii] = 1;
                    lab = 230;
                }
                160 => {
                    self.p1_nsave = -1;
                    self.imused[ii] = 1;
                    self.cardif();
                    self.imused[ii] = 1;
                    lab = 230;
                }
                180 => {
                    self.cardif();
                    lab = 230;
                    let mt = self.io.h.mt;
                    for k in 1..=self.idel.max(0) as usize {
                        if mt >= self.mtdel[1][k] && mt <= self.mtdel[2][k] {
                            lab = 200;
                            break;
                        }
                    }
                }
                200 => {
                    self.temp_logic();
                    let n2 = self.io.ld.n2;
                    self.line_pts(n2, " Section Deleted");
                    self.io.skips();
                    lab = 10;
                }
                230 => {
                    self.temp_logic();
                    let n2 = self.io.ld.n2;
                    match self.p1_nsave {
                        0 => self.line_pts(n2, ""),
                        n if n > 0 => self.line_pts(n2, " Section Created"),
                        _ => self.line_pts(n2, " Section Present - Create Command Ignored"),
                    }
                    let h = self.io.h;
                    if !(h.mat == self.matlst && h.mf == self.mflst) {
                        let s = format!(
                            "{}MAT/MF={}{} Changed to {}{}",
                            " ".repeat(39),
                            i(h.mat, 5),
                            i(h.mf, 3),
                            i(self.matlst, 5),
                            i(self.mflst, 3)
                        );
                        self.lst(s);
                        self.io.h.mat = self.matlst;
                        self.io.h.mf = self.mflst;
                    }
                    let izanow = self.io.h.c1 as i32;
                    let awrnow = self.io.h.c2;
                    if !(self.imops[1] <= 0 || (izanow == self.izalst && awrnow == self.awrlst)) {
                        self.f6(1, awrnow);
                        let a = self.awrlst;
                        self.f6(2, a);
                        let s = format!(
                            "{} ZA={} AWRE={} Changed to\n{} ZA={} AWRE={}",
                            " ".repeat(39),
                            i(izanow, 7),
                            self.f6s(1),
                            " ".repeat(39),
                            i(self.izalst, 7),
                            self.f6s(2)
                        );
                        self.lst(s);
                        self.io.h.c1 = self.izalst as f64;
                        self.io.h.c2 = self.awrlst;
                    }
                    if self.p1_nsave != 1 {
                        let n1 = self.io.ld.n1;
                        let n2 = self.io.ld.n2;
                        self.io.terpi(&mut self.nbt[1..], &mut self.int[1..], (n1.max(0) as usize).min(100));
                        self.io.terptest(&self.nbt[1..], &self.int[1..], n1, n2, 3);
                    }
                    let c = self.iscrc;
                    self.write_head(c);
                    if self.p1_nsave > 0 {
                        self.n2c = 0;
                        lab = 440;
                        continue;
                    }
                    self.n2a = self.io.ld.n2;
                    self.i2a = -1;
                    self.n2c = -1;
                    lxins1 = 0;
                    lxins2 = 0;
                    for kx in 1..=self.nxins.max(0) as usize {
                        if self.matins[kx] > 0 && self.matins[kx] != self.io.h.mat {
                            continue;
                        }
                        if self.mtins[kx] > 0 && self.mtins[kx] != self.io.h.mt {
                            continue;
                        }
                        if lxins1 == 0 {
                            lxins1 = kx;
                        }
                        lxins2 = kx;
                    }
                    self.geta();
                    if self.io.h.mf == 23 && self.yanow != 0.0 {
                        self.xcnow = self.xanow;
                        self.ycnow = 0.0;
                        self.savec();
                    }
                    self.xcnow = self.xanow;
                    self.ycnow = self.yanow;
                    self.savec();
                    lab = 370;
                }
                370 => {
                    self.geta();
                    if lxins1 > 0 {
                        let mut jxins = lxins1 - 1;
                        for kx in lxins1..=lxins2 {
                            if self.xins[kx] <= self.xalast {
                                jxins = kx;
                                continue;
                            }
                            if self.xins[kx] >= self.xanow {
                                break;
                            }
                            if self.matins[kx] > 0 && self.matins[kx] != self.io.h.mat {
                                continue;
                            }
                            if self.mtins[kx] > 0 && self.mtins[kx] != self.io.h.mt {
                                continue;
                            }
                            let x = self.xins[kx];
                            self.xcnow = x;
                            self.ycnow = ((x - self.xalast) * self.yanow + (self.xanow - x) * self.yalast)
                                / (self.xanow - self.xalast);
                            self.f6(1, x);
                            let s = format!("{} E={} eV. Inserted Point.", " ".repeat(39), self.f6s(1));
                            self.lst(s);
                            self.savec();
                            jxins = kx;
                        }
                        lxins1 = jxins + 1;
                        if lxins1 > lxins2 {
                            lxins1 = 0;
                        }
                    }
                    self.xcnow = self.xanow;
                    self.ycnow = self.yanow;
                    self.savec();
                    if self.i2a < self.n2a {
                        continue;
                    }
                    let c = self.iscrc;
                    self.wr_c(c);
                    lab = 440;
                }
                440 => {
                    self.mtcx += 1;
                    let m = (self.mtcx as usize).min(1000);
                    self.n2tabc[m] = self.n2c;
                    self.mttabc[m] = self.io.h.mt;
                    lab = 10;
                }
                _ => {
                    // 450
                    let c = self.iscrc;
                    self.io.u.endfile(c);
                    self.io.maxie3(1);
                    return;
                }
            }
        }
    }

    fn pass2(&mut self) {
        if self.imops[13] <= 0 {
            return;
        }
        let s = format!(
            "{}\n Creating Uniform Energy Grid\n{}\n MF  MT Original  Uniform\n          Points   Points\n{}",
            dash(),
            dash(),
            dash()
        );
        self.both(s);
        self.n2b = 0;
        for u in [self.iscra, self.iscrb, self.iscrc] {
            self.io.u.rewind(u);
        }
        let np = self.npage;
        for mtc in 1..=self.mtcx {
            self.mtc = mtc;
            self.n2c = self.n2tabc[mtc as usize];
            let c = self.iscrc;
            self.read_head(c);
            if self.n2c <= 0 {
                continue;
            }
            let mth = self.io.h.mt;
            if (251..=255).contains(&mth) {
                for _ in 0..pages(self.n2c, np) {
                    self.rd_c(c);
                }
                continue;
            }
            if self.n2b <= 0 {
                self.n2b = self.n2c;
                for _ in 0..pages(self.n2c, np) {
                    self.rd_c(c);
                    let b = self.iscrb;
                    self.io.u.uwrite_arrs(b, &[&self.xc]);
                }
                let b = self.iscrb;
                self.io.u.endfile(b);
                continue;
            }
            // 40: merge the grid in B with the energies of C into A
            self.n2a = 0;
            self.i2a = 0;
            self.i2c = 1;
            self.rd_c(c);
            let b = self.iscrb;
            self.io.u.rewind(b);
            let n2btot = self.n2b;
            let mut i3b = np;
            let mut i1b = 1;
            while i1b <= n2btot {
                self.io.u.uread_arrs_req(b, &mut [&mut self.xb]);
                if i3b > self.n2b {
                    i3b = self.n2b;
                }
                if self.xb[i3b as usize] >= self.xc[1] {
                    break;
                }
                if i3b == self.n2b {
                    break;
                }
                let a = self.iscra;
                self.io.u.uwrite_arrs(a, &[&self.xb]);
                self.n2a += i3b;
                self.n2b -= i3b;
                i1b += np;
            }
            // 60
            self.i2b = i3b + 1;
            for i2b in 1..=i3b {
                if self.xb[i2b as usize] >= self.xc[1] {
                    self.i2b = i2b;
                    break;
                }
                self.i2a += 1;
                self.xa[self.i2a as usize] = self.xb[i2b as usize];
            }
            let mut lab = 80;
            loop {
                match lab {
                    80 => {
                        self.i2a += 1;
                        if self.i2a > np {
                            let a = self.iscra;
                            self.io.u.uwrite_arrs(a, &[&self.xa]);
                            self.n2a += np;
                            self.i2a = 1;
                        }
                        if self.i2b > self.n2b {
                            lab = 120;
                            continue;
                        }
                        if self.i2c > self.n2c {
                            lab = 100;
                            continue;
                        }
                        let (xb, xc) = (self.xb[self.i2b as usize], self.xc[self.i2c as usize]);
                        lab = if xb == xc {
                            110
                        } else if xb > xc {
                            120
                        } else {
                            100
                        };
                    }
                    100 => {
                        self.xa[self.i2a as usize] = self.xb[self.i2b as usize];
                        self.i2b += 1;
                        if self.i2b <= self.n2b && self.i2b > np {
                            let b = self.iscrb;
                            self.io.u.uread_arrs_req(b, &mut [&mut self.xb]);
                            self.n2b -= np;
                            self.i2b = 1;
                        }
                        lab = 130;
                    }
                    110 => {
                        self.i2b += 1;
                        if self.i2b <= self.n2b && self.i2b > np {
                            let b = self.iscrb;
                            self.io.u.uread_arrs_req(b, &mut [&mut self.xb]);
                            self.n2b -= np;
                            self.i2b = 1;
                        }
                        lab = 120;
                    }
                    120 => {
                        self.xa[self.i2a as usize] = self.xc[self.i2c as usize];
                        self.i2c += 1;
                        if self.i2c <= self.n2c && self.i2c > np {
                            let c = self.iscrc;
                            self.rd_c(c);
                            self.n2c -= np;
                            self.i2c = 1;
                        }
                        lab = 130;
                    }
                    _ => {
                        // 130
                        if self.i2b <= self.n2b || self.i2c <= self.n2c {
                            lab = 80;
                            continue;
                        }
                        break;
                    }
                }
            }
            let a = self.iscra;
            self.io.u.uwrite_arrs(a, &[&self.xa]);
            self.io.u.endfile(a);
            self.io.u.rewind(a);
            let b = self.iscrb;
            self.io.u.rewind(b);
            std::mem::swap(&mut self.iscra, &mut self.iscrb);
            self.n2b = self.n2a + self.i2a;
        }
        // second step: every section on the grid
        let (a, c) = (self.iscra, self.iscrc);
        self.io.u.rewind(a);
        self.io.u.rewind(c);
        let n2btot = self.n2b;
        for mtc in 1..=self.mtcx {
            self.mtc = mtc;
            self.n2c = self.n2tabc[mtc as usize];
            let (a, c) = (self.iscra, self.iscrc);
            self.read_head(c);
            self.write_head(a);
            if self.n2c <= 0 {
                continue;
            }
            if (251..=255).contains(&self.io.h.mt) {
                for _ in 0..pages(self.n2c, np) {
                    self.rd_c(c);
                    self.io.u.uwrite_arrs(a, &[&self.xc, &self.yc]);
                }
                continue;
            }
            self.rd_c(c);
            let b = self.iscrb;
            self.io.u.rewind(b);
            self.n2b = n2btot;
            let mut i3b = 0;
            let mut i1b = 1;
            while i1b <= n2btot {
                self.io.u.uread_arrs_req(b, &mut [&mut self.xb]);
                let mut i2b = i1b + self.npagem1;
                if i2b > n2btot {
                    i2b = n2btot;
                }
                i3b = (i2b - i1b) + 1;
                if self.xb[i3b as usize] >= self.xc[1] {
                    break;
                }
                self.n2b -= i3b;
                i1b += np;
            }
            // 180
            self.i2b = i3b + 1;
            for i2b in 1..=i3b {
                if self.xb[i2b as usize] >= self.xc[1] {
                    self.i2b = i2b;
                    break;
                }
            }
            self.n2a = 0;
            self.i2a = 0;
            self.i2c = 1;
            let mut lab = 210;
            loop {
                match lab {
                    210 => {
                        self.i2a += 1;
                        if self.i2a > np {
                            let a = self.iscra;
                            self.wr_a(a);
                            self.n2a += np;
                            self.i2a = 1;
                        }
                        if self.i2b > self.n2b {
                            lab = 260;
                            continue;
                        }
                        if self.i2c > self.n2c {
                            let k = self.i2a as usize;
                            self.xa[k] = self.xb[self.i2b as usize];
                            self.ya[k] = 0.0;
                            lab = 240;
                            continue;
                        }
                        let (xb, xc) = (self.xb[self.i2b as usize], self.xc[self.i2c as usize]);
                        if xb == xc {
                            lab = 250;
                            continue;
                        }
                        if xb > xc {
                            lab = 260;
                            continue;
                        }
                        let k = self.i2a as usize;
                        let ic = self.i2c as usize;
                        self.xa[k] = xb;
                        self.ya[k] = ((self.xa[k] - self.xclast) * self.yc[ic] + (self.xc[ic] - self.xa[k]) * self.yclast)
                            / (self.xc[ic] - self.xclast);
                        lab = 240;
                    }
                    240 => {
                        self.i2b += 1;
                        if self.i2b <= self.n2b && self.i2b > np {
                            let b = self.iscrb;
                            self.io.u.uread_arrs_req(b, &mut [&mut self.xb]);
                            self.n2b -= np;
                            self.i2b = 1;
                        }
                        lab = 270;
                    }
                    250 => {
                        self.i2b += 1;
                        if self.i2b <= self.n2b && self.i2b > np {
                            let b = self.iscrb;
                            self.io.u.uread_arrs_req(b, &mut [&mut self.xb]);
                            self.n2b -= np;
                            self.i2b = 1;
                        }
                        lab = 260;
                    }
                    260 => {
                        let (k, ic) = (self.i2a as usize, self.i2c as usize);
                        self.xa[k] = self.xc[ic];
                        self.ya[k] = self.yc[ic];
                        self.xclast = self.xc[ic];
                        self.yclast = self.yc[ic];
                        self.i2c += 1;
                        if self.i2c <= self.n2c && self.i2c > np {
                            let c = self.iscrc;
                            self.rd_c(c);
                            self.n2c -= np;
                            self.i2c = 1;
                        }
                        lab = 270;
                    }
                    _ => {
                        if self.i2b <= self.n2b || self.i2c <= self.n2c {
                            lab = 210;
                            continue;
                        }
                        break;
                    }
                }
            }
            let a = self.iscra;
            self.wr_a(a);
            self.n2a += self.i2a;
            let s = format!(
                "{}{}{}{}",
                i(self.io.h.mf, 3),
                i(self.io.h.mt, 4),
                i(self.n2tabc[mtc as usize], 9),
                i(self.n2a, 9)
            );
            self.both(s);
            self.n2tabc[mtc as usize] = self.n2a;
        }
        let (a, b, c) = (self.iscra, self.iscrb, self.iscrc);
        self.io.u.endfile(a);
        self.io.u.rewind(a);
        self.io.u.rewind(b);
        self.io.u.rewind(c);
        std::mem::swap(&mut self.iscra, &mut self.iscrc);
    }

    fn pass3(&mut self) {
        self.mtdx = 0;
        self.mtex = 0;
        if self.make <= 0 {
            return;
        }
        let c = self.iscrc;
        self.io.u.rewind(c);
        self.mtc = 1;
        let d = self.iscrd;
        self.io.u.rewind(d);
        self.mtdx = 0;
        let e = self.iscre;
        self.io.u.rewind(e);
        self.mtex = 0;
        self.mte = 0;
        let mtcx = self.mtcx.max(0) as usize;
        let immt18 = (1..=mtcx).any(|k| self.mttabc[k] == 18);
        for imake in 1..=self.make {
            let im = imake as usize;
            let mtnow = self.mtmake[im];
            if mtnow == 19 && !immt18 {
                continue;
            }
            if mtnow == 18 && immt18 {
                continue;
            }
            self.n2a = 0;
            let mut iaddin = 0;
            if !(1..=mtcx).any(|k| self.mttabc[k] == mtnow) {
                if self.need(imake, self.make, mtnow) == 0 {
                    continue;
                }
            }
            // 40
            let m3 = self.mtadd[3][1][im];
            if m3 != 0 {
                let (a1, a2) = (self.mtadd[1][1][im], self.mtadd[2][1][im]);
                let mut both = [a1 == 452 && self.n2core > 0, a2 == 452 && self.n2core > 0];
                for k in 1..=mtcx {
                    if self.n2tabc[k] <= 0 {
                        continue;
                    }
                    if a1 == self.mttabc[k] {
                        both[0] = true;
                    }
                    if a2 == self.mttabc[k] {
                        both[1] = true;
                    }
                }
                if !(both[0] && both[1]) && self.mtex > 0 {
                    for k in 1..=self.mtex as usize {
                        if self.n2tabe[k] <= 0 {
                            continue;
                        }
                        if a1 == self.mttabe[k] {
                            both[0] = true;
                        }
                        if a2 == self.mttabe[k] {
                            both[1] = true;
                        }
                    }
                }
                if !(both[0] && both[1]) {
                    let what = if m3.abs() == 3 {
                        Some("Ratio")
                    } else if m3 == 4 {
                        Some("Product")
                    } else {
                        None
                    };
                    if let Some(w) = what {
                        let s = format!(
                            "{}\n MT={} No Reconstruction of {} - Required MT Missing\n{}",
                            dash(),
                            i(mtnow, 4),
                            w,
                            dash()
                        );
                        self.lst(s);
                    }
                    continue;
                }
                if a1 == 452 || a2 == 452 {
                    self.lst(fmt240(mtnow));
                    iaddin = 1;
                    self.core2a();
                }
            }
            // 90
            for mtx in 1..=self.mtcx {
                let mttry = self.mttabc[mtx as usize];
                self.n2c = self.n2tabc[mtx as usize];
                if (1..=self.mtex.max(0) as usize).any(|k| self.mttabe[k] == mttry) {
                    continue;
                }
                let mtlist = self.need(imake, imake, mttry);
                if mtlist == 0 {
                    continue;
                }
                if iaddin == 0 {
                    self.lst(fmt240(mtnow));
                }
                iaddin = 1;
                if self.n2c <= 0 {
                    let s = self.fmt310(mtlist);
                    self.lst(s);
                    continue;
                }
                self.findc(mtx);
                if self.n2a <= 0 {
                    self.copc2a();
                } else {
                    let b = self.iscrb;
                    self.copa2x(b);
                    self.addb2c();
                }
                let s = self.fmt270(mtlist, "");
                self.lst(s);
            }
            if self.mtex > 0 {
                std::mem::swap(&mut self.iscrc, &mut self.iscre);
                let c = self.iscrc;
                self.io.u.rewind(c);
                for mtx in 1..=self.mtex {
                    let mttry = self.mttabe[mtx as usize];
                    self.n2c = self.n2tabe[mtx as usize];
                    let mtlist = self.need(imake, imake, mttry);
                    if mtlist == 0 {
                        continue;
                    }
                    if iaddin == 0 {
                        self.lst(fmt240(mtnow));
                    }
                    iaddin = 1;
                    if self.n2c <= 0 {
                        let s = self.fmt310(mtlist);
                        self.lst(s);
                        continue;
                    }
                    self.finde(mtx);
                    if self.n2a <= 0 {
                        self.copc2a();
                    } else {
                        let b = self.iscrb;
                        self.copa2x(b);
                        self.addb2c();
                    }
                    let s = self.fmt270(mtlist, " Reconstructed");
                    self.lst(s);
                }
                std::mem::swap(&mut self.iscrc, &mut self.iscre);
            }
            // 180
            if self.n2a <= 0 {
                if (1..=mtcx).any(|k| self.mttabc[k] == mtnow) {
                    let s = format!(
                        "{}\n MT={} No Contributing Sections. Will Use and Output Original MT={}.",
                        dash(),
                        i(mtnow, 4),
                        i(mtnow, 4)
                    );
                    self.lst(s);
                }
                continue;
            }
            self.mtdx += 1;
            let m = (self.mtdx as usize).min(20);
            self.n2tabd[m] = self.n2a;
            self.mttabd[m] = mtnow;
            let s = format!(
                "{}\n{}{}{}{} Summation\n{}",
                dash(),
                i(self.mfhin, 3),
                i(mtnow, 4),
                " ".repeat(9),
                i(self.n2a, 9),
                dash()
            );
            self.lst(s);
            let d = self.iscrd;
            self.copa2x(d);
            if imake >= self.make {
                continue;
            }
            if self.need(imake + 1, self.make, mtnow) == 0 {
                continue;
            }
            self.copa2e(mtnow);
        }
    }

    fn fmt270(&self, mtlist: i32, msg: &str) -> String {
        format!("{}{}{}{}{}", i(self.mfhin, 3), i(mtlist, 4), i(self.n2c, 9), i(self.n2a, 9), msg)
    }

    fn fmt310(&self, mtlist: i32) -> String {
        format!(
            "{} WARNING...Section Required for Summation CREATED.\n{}           Cannot be Added to Sum.",
            self.fmt270(mtlist, ""),
            " ".repeat(23)
        )
    }

    fn pass4(&mut self) {
        let s = format!(
            "{}\n Description of Output Cross Sections\n{}\n MF  MT  Points      Kelvin     Q-Value Messages\n{}",
            dash(),
            dash(),
            dash()
        );
        self.both(s);
        let c = self.iscrc;
        self.io.u.rewind(c);
        self.mtc = 1;
        if self.mtdx > 0 {
            let d = self.iscrd;
            self.io.u.endfile(d);
            self.io.u.rewind(d);
            self.mtd = 1;
        }
        let np = self.npage;
        for mtc in 1..=self.mtcx {
            self.mtc = mtc;
            let c = self.iscrc;
            self.read_head(c);
            self.io.ld.n2 = self.n2tabc[mtc as usize];
            let mth = self.io.h.mt;
            let found = (1..=self.mtdx.max(0)).find(|&k| self.mttabd[k as usize] == mth);
            match found {
                None => {
                    self.temp_logic();
                    let n2 = self.io.ld.n2;
                    if n2 > 0 {
                        self.line_pts(n2, "");
                        self.tabout(c, n2);
                    } else {
                        self.line_pts(n2, " Cannot Create Section");
                    }
                }
                Some(mtx) => {
                    let n2 = self.io.ld.n2;
                    for _ in 0..pages(n2, np) {
                        self.rd_c(c);
                    }
                    self.io.ld.n2 = self.n2tabd[mtx as usize];
                    self.temp_logic();
                    let n2 = self.io.ld.n2;
                    if n2 > 0 {
                        self.line_pts(n2, " Reconstructed");
                        self.findd(mtx);
                        let d = self.iscrd;
                        self.tabout(d, n2);
                    } else {
                        self.line_pts(n2, " Cannot Create Section");
                    }
                }
            }
        }
        self.io.h.mf = 0;
        self.outsf();
        let s = format!("{}\n All Cross Sections Output\n{}", dash(), dash());
        self.both(s);
        self.io.timer();
    }

    fn okmfmt(&mut self, mf: i32, mt: i32) {
        const MFOK5: [(i32, i32); 3] = [(1, 10), (12, 27), (31, 33)];
        const MTOK5: [(i32, i32); 19] = [
            (1, 4),
            (6, 9),
            (16, 30),
            (32, 38),
            (46, 49),
            (51, 91),
            (101, 109),
            (111, 114),
            (120, 120),
            (151, 151),
            (203, 207),
            (251, 253),
            (451, 459),
            (501, 502),
            (504, 504),
            (515, 518),
            (532, 533),
            (602, 602),
            (700, 799),
        ];
        const MFOK6: [(i32, i32); 6] = [(1, 10), (12, 15), (23, 23), (26, 27), (31, 35), (39, 40)];
        const MTOK6: [(i32, i32); 24] = [
            (1, 5),
            (10, 10),
            (11, 26),
            (27, 30),
            (32, 38),
            (41, 45),
            (50, 91),
            (101, 109),
            (111, 117),
            (151, 200),
            (201, 207),
            (251, 255),
            (301, 452),
            (454, 459),
            (501, 502),
            (504, 504),
            (505, 506),
            (515, 517),
            (522, 523),
            (526, 528),
            (534, 572),
            (600, 849),
            (851, 870),
            (875, 891),
        ];
        let inr = |t: &[(i32, i32)], v: i32| t.iter().any(|&(a, b)| v >= a && v <= b);
        let (mferr, mterr) = if self.iverse >= 6 {
            (!inr(&MFOK6, mf), !inr(&MTOK6, mt))
        } else {
            (!inr(&MFOK5, mf), !inr(&MTOK5, mt))
        };
        let head = format!("{}{}{}", i(mf, 3), i(mt, 4), " ".repeat(32));
        if mferr {
            if mterr {
                self.lst(format!("{head} WARNING...MF and MT Are Not Defined in ENDF"));
            } else {
                self.lst(format!("{head} WARNING...MF is Not Defined in ENDF"));
            }
        } else if mterr {
            self.lst(format!("{head} WARNING...MT is Not Defined in ENDF"));
        }
    }

    fn findc(&mut self, mtx: i32) {
        let np = self.npage;
        let c = self.iscrc;
        if self.mtc > self.mtcx {
            self.io.u.rewind(c);
            self.mtc = 1;
        }
        loop {
            self.read_head(c);
            if mtx == self.mtc {
                self.mtc += 1;
                return;
            }
            if mtx > self.mtc {
                let n2 = self.n2tabc[self.mtc as usize];
                self.io.ld.n2 = n2;
                self.mtc += 1;
                for _ in 0..pages(n2, np) {
                    self.rd_c(c);
                }
            } else {
                self.io.u.rewind(c);
                self.mtc = 1;
            }
        }
    }

    fn findd(&mut self, mtx: i32) {
        let np = self.npage;
        let d = self.iscrd;
        loop {
            if mtx == self.mtd {
                self.mtd += 1;
                return;
            }
            if mtx > self.mtd {
                let n2x = self.n2tabd[self.mtd as usize];
                self.mtd += 1;
                for _ in 0..pages(n2x, np) {
                    self.rd_c(d);
                }
            } else {
                self.io.u.rewind(d);
                self.mtd = 1;
            }
        }
    }

    fn finde(&mut self, mtx: i32) {
        let np = self.npage;
        let c = self.iscrc;
        loop {
            if mtx == self.mte {
                self.mte += 1;
                return;
            }
            if mtx > self.mte {
                let n2x = self.n2tabe[self.mte.max(0) as usize];
                self.mte += 1;
                for _ in 0..pages(n2x, np) {
                    self.rd_c(c);
                }
            } else {
                self.io.u.rewind(c);
                self.mte = 1;
            }
        }
    }

    fn need(&mut self, make1: i32, make2: i32, mt: i32) -> i32 {
        for mr in make1..=make2 {
            let mr = mr as usize;
            let nrange = self.mtrang[mr].min(15);
            for nr in 1..=nrange.max(0) as usize {
                let (a1, a2, a3) = (self.mtadd[1][nr][mr], self.mtadd[2][nr][mr], self.mtadd[3][nr][mr]);
                let hit = if a3 != 0 {
                    mt == a1 || mt == a2
                } else {
                    !(mt < a1.abs()) && (mt == a1.abs() || mt <= a2.abs())
                };
                if hit {
                    self.weight = 1.0;
                    let mut mtlist = mt;
                    if a1 < 0 {
                        self.weight = -1.0;
                        mtlist = -mt;
                    }
                    self.myrats = a3;
                    return mtlist;
                }
            }
        }
        0
    }

    fn addb2c(&mut self) {
        self.i2b = -1;
        self.i2c = -1;
        self.n2a = -1;
        self.getb();
        self.getc();
        loop {
            if self.xbnow == self.xcnow {
                self.xanow = self.xbnow;
                self.yanow = if self.myrats == 0 {
                    self.ybnow + self.ycnow
                } else {
                    self.ratios(self.ybnow, self.ycnow)
                };
                self.getb();
                self.getc();
            } else if self.xbnow > self.xcnow {
                self.xanow = self.xcnow;
                if self.i2b > 1 {
                    let ybterp = ((self.xcnow - self.xblast) * self.ybnow + (self.xbnow - self.xcnow) * self.yblast)
                        / (self.xbnow - self.xblast);
                    self.yanow = if self.myrats == 0 {
                        ybterp + self.ycnow
                    } else {
                        self.ratios(ybterp, self.ycnow)
                    };
                } else {
                    self.yanow = if self.myrats != 0 { 0.0 } else { self.ycnow };
                }
                self.getc();
            } else {
                self.xanow = self.xbnow;
                if self.i2c > 1 {
                    let ycterp = ((self.xbnow - self.xclast) * self.ycnow + (self.xcnow - self.xbnow) * self.yclast)
                        / (self.xcnow - self.xclast);
                    self.yanow = if self.myrats == 0 {
                        self.ybnow + ycterp
                    } else {
                        self.ratios(self.ybnow, ycterp)
                    };
                } else {
                    self.yanow = if self.myrats != 0 { 0.0 } else { self.ybnow };
                }
                self.getb();
            }
            self.savea();
            if !(self.i2b <= self.n2b || self.i2c <= self.n2c) {
                break;
            }
        }
        self.enda();
    }

    fn ratios(&self, ybin: f64, ycin: f64) -> f64 {
        if self.myrats == 4 {
            return ybin * ycin;
        }
        let (ybuse, ycuse) = if self.myrats < 0 { (ycin, ybin) } else { (ybin, ycin) };
        if ycuse != 0.0 {
            ybuse / ycuse
        } else if ybuse != 0.0 {
            0.0
        } else {
            1.0
        }
    }

    fn geta(&mut self) {
        const OKDIFF: f64 = 1.0e-9;
        let np = self.npage;
        let mut lab = if self.i2a >= 0 { 10 } else { 0 };
        loop {
            match lab {
                0 => {
                    self.i2a = 1;
                    self.ipa1 = 0;
                    self.ipa2 = np;
                    let h = self.io.h;
                    self.io.maxie1(h.mat, h.mf, h.mt);
                    self.io.elast = 0.0;
                    if self.ipa2 > self.n2a {
                        self.ipa2 = self.n2a;
                    }
                    let ipa3 = (self.ipa2 - self.ipa1).max(0) as usize;
                    self.io.pointi(&mut self.xa[1..], &mut self.ya[1..], ipa3);
                    self.io.maxie2(self.xa[ipa3], self.ya[ipa3]);
                    self.xalast = 0.0;
                    self.yalast = 0.0;
                    self.xanow = self.xa[1];
                    self.yanow = self.ya[1];
                    lab = 50;
                }
                10 => {
                    self.i2a += 1;
                    self.xalast = self.xanow;
                    self.yalast = self.yanow;
                    if self.i2a <= self.n2a {
                        if self.i2a > self.ipa2 {
                            self.ipa1 = self.ipa2;
                            self.ipa2 += np;
                            if self.ipa2 > self.n2a {
                                self.ipa2 = self.n2a;
                            }
                            let ipa3 = (self.ipa2 - self.ipa1).max(0) as usize;
                            self.io.pointi(&mut self.xa[1..], &mut self.ya[1..], ipa3);
                            self.io.maxie2(self.xa[ipa3], self.ya[ipa3]);
                        }
                        let k = (self.i2a - self.ipa1) as usize;
                        self.xanow = self.xa[k];
                        self.yanow = self.ya[k];
                    } else if self.i2a > self.n2a + 1 || self.yanow == 0.0 {
                        self.xanow = self.xmax;
                    } else {
                        self.yanow = 0.0;
                    }
                    lab = 50;
                }
                _ => {
                    // 50
                    if !(self.imops[6] <= 0 || self.yanow >= 0.0) {
                        let (x, y) = (self.xanow, self.yanow);
                        self.f6(1, x);
                        self.f6(2, y);
                        let s = format!(
                            "{} E={} eV. Cross Section={} (Set to Zero)",
                            " ".repeat(39),
                            self.f6s(1),
                            self.f6s(2)
                        );
                        self.lst(s);
                        self.yanow = 0.0;
                    }
                    if !(self.imops[7] <= 0 || self.xanow >= self.xalast) {
                        if (self.xalast - self.xanow).abs() <= OKDIFF * self.xalast {
                            self.xanow = self.xalast;
                        } else {
                            let (a, b) = (self.xalast, self.xanow);
                            self.f6(1, a);
                            self.f6(2, b);
                            let s = format!(
                                "{} E={} Next Point E={} Deleted",
                                " ".repeat(39),
                                self.f6s(1),
                                self.f6s(2)
                            );
                            self.lst(s);
                            lab = 10;
                            continue;
                        }
                    }
                    if self.imops[8] > 0 && self.xanow == self.xalast && self.yanow == self.yalast {
                        let a = self.xalast;
                        self.f6(1, a);
                        let s = format!("{} E={} Duplicate Point Deleted", " ".repeat(39), self.f6s(1));
                        self.lst(s);
                        lab = 10;
                        continue;
                    }
                    return;
                }
            }
        }
    }

    fn getb(&mut self) {
        let np = self.npage;
        if self.i2b <= 0 {
            self.i2b = 1;
            self.ipb1 = 0;
            self.ipb2 = np;
            if self.ipb2 > self.n2b {
                self.ipb2 = self.n2b;
            }
            if self.n2b > np {
                let b = self.iscrb;
                self.io.u.rewind(b);
                self.rd_b(b);
            }
            self.xblast = self.xb[1];
            self.yblast = self.yb[1];
        } else {
            self.i2b += 1;
            self.xblast = self.xbnow;
            self.yblast = self.ybnow;
            if self.i2b > self.n2b {
                if self.i2b > self.n2b + 1 || self.ybnow == 0.0 {
                    self.xbnow = self.xmax;
                } else {
                    self.ybnow = 0.0;
                }
                return;
            }
            if self.i2b > self.ipb2 {
                self.ipb1 = self.ipb2;
                self.ipb2 += np;
                if self.ipb2 > self.n2b {
                    self.ipb2 = self.n2b;
                }
                let b = self.iscrb;
                self.rd_b(b);
            }
        }
        let k = (self.i2b - self.ipb1) as usize;
        self.xbnow = self.xb[k];
        self.ybnow = self.yb[k];
    }

    fn getc(&mut self) {
        let np = self.npage;
        if self.i2c <= 0 {
            self.i2c = 1;
            self.ipc1 = 0;
            self.ipc2 = np;
            if self.ipc2 > self.n2c {
                self.ipc2 = self.n2c;
            }
            let c = self.iscrc;
            self.rd_c(c);
            self.xclast = self.xc[1];
            self.yclast = self.yc[1];
        } else {
            self.i2c += 1;
            self.xclast = self.xcnow;
            self.yclast = self.ycnow;
            if self.i2c > self.n2c {
                if self.i2c > self.n2c + 1 || self.ycnow == 0.0 {
                    self.xcnow = self.xmax;
                } else {
                    self.ycnow = 0.0;
                }
                return;
            }
            if self.i2c > self.ipc2 {
                self.ipc1 = self.ipc2;
                self.ipc2 += np;
                if self.ipc2 > self.n2c {
                    self.ipc2 = self.n2c;
                }
                let c = self.iscrc;
                self.rd_c(c);
            }
        }
        let k = (self.i2c - self.ipc1) as usize;
        self.xcnow = self.xc[k];
        self.ycnow = self.weight * self.yc[k];
    }

    fn savec(&mut self) {
        let np = self.npage;
        if self.n2c <= 0 {
            self.n2c = 0;
            self.ipc1 = 0;
            self.ipc2 = np;
        }
        self.n2c += 1;
        if self.n2c > self.ipc2 {
            self.ipc1 = self.ipc2;
            self.ipc2 += np;
            let c = self.iscrc;
            self.wr_c(c);
        }
        let k = (self.n2c - self.ipc1) as usize;
        self.xc[k] = self.xcnow;
        self.yc[k] = self.ycnow;
    }

    fn core2a(&mut self) {
        if self.n2core <= 0 {
            return;
        }
        self.n2a = self.n2core;
        let n = self.n2a as usize;
        self.xa[1..=n].copy_from_slice(&self.xcore[1..=n]);
        self.ya[1..=n].copy_from_slice(&self.ycore[1..=n]);
        let s = format!(
            "{}{}{}{}",
            i(self.mfcore, 3),
            i(self.mtcore, 4),
            i(self.n2core, 9),
            i(self.n2a, 9)
        );
        self.lst(s);
    }

    fn copc2a(&mut self) {
        let np = self.npage;
        self.n2a = self.n2c;
        let a = self.iscra;
        if self.n2a > np {
            self.io.u.rewind(a);
        }
        let mut ip = 1;
        while ip <= self.n2a {
            let c = self.iscrc;
            self.rd_a(c);
            if self.weight != 1.0 {
                let ii = (ip + self.npagem1).min(self.n2a);
                let iii = (ii - ip + 1) as usize;
                for j in 1..=iii {
                    self.ya[j] *= self.weight;
                }
            }
            if self.n2a <= np {
                return;
            }
            self.wr_a(a);
            ip += np;
        }
        self.io.u.endfile(a);
        self.io.u.rewind(a);
    }

    fn savea(&mut self) {
        let np = self.npage;
        let a = self.iscra;
        if self.n2a <= 0 {
            self.n2a = 0;
            self.ipa1 = 0;
            self.ipa2 = np;
            self.io.u.rewind(a);
        }
        self.n2a += 1;
        if self.n2a > self.ipa2 {
            self.ipa1 = self.ipa2;
            self.ipa2 += np;
            self.wr_a(a);
        }
        let k = (self.n2a - self.ipa1) as usize;
        self.xa[k] = self.xanow;
        self.ya[k] = self.yanow;
    }

    fn enda(&mut self) {
        if self.n2a > self.npage {
            let a = self.iscra;
            self.wr_a(a);
            self.io.u.endfile(a);
            self.io.u.rewind(a);
        }
    }

    fn copa2x(&mut self, iscrx: i32) {
        let np = self.npage;
        if self.n2a <= np {
            if iscrx == self.iscrb {
                let n = self.n2a.max(0) as usize;
                self.xb[1..=n].copy_from_slice(&self.xa[1..=n]);
                self.yb[1..=n].copy_from_slice(&self.ya[1..=n]);
                self.n2b = self.n2a;
            } else {
                self.wr_a(iscrx);
            }
            return;
        }
        if iscrx == self.iscrb {
            self.io.u.rewind(iscrx);
        }
        let a = self.iscra;
        for _ in 0..pages(self.n2a, np) {
            self.rd_a(a);
            self.wr_a(iscrx);
        }
        if iscrx != self.iscrb {
            return;
        }
        self.io.u.endfile(iscrx);
        self.io.u.rewind(iscrx);
        self.n2b = self.n2a;
    }

    fn copa2e(&mut self, mta: i32) {
        let np = self.npage;
        let b = self.iscrb;
        self.io.u.rewind(b);
        self.mte = 1;
        let mut mtxx = 0usize;
        if self.mtex > 0 {
            let e = self.iscre;
            self.io.u.rewind(e);
            let mut mte = 1;
            let mut done = false;
            while mte <= self.mtex {
                self.mte = mte;
                let mtx = self.mttabe[mte as usize];
                let n2x = self.n2tabe[mte as usize];
                if mta < mtx {
                    done = true;
                    break;
                }
                if mta == mtx {
                    for _ in 0..pages(n2x, np) {
                        self.rd_b(e);
                    }
                    done = true;
                    break;
                }
                for _ in 0..pages(n2x, np) {
                    self.rd_b(e);
                    self.wr_b(b);
                }
                mtxx += 1;
                self.e_mttabx[mtxx.min(20)] = mtx;
                self.e_n2tabx[mtxx.min(20)] = n2x;
                mte += 1;
            }
            if !done {
                self.mte = self.mtex + 1;
            }
        }
        // 50
        if self.n2a <= np {
            self.wr_a(b);
        } else {
            let a = self.iscra;
            self.io.u.rewind(a);
            for _ in 0..pages(self.n2a, np) {
                self.rd_a(a);
                self.wr_a(b);
            }
        }
        mtxx += 1;
        self.e_mttabx[mtxx.min(20)] = mta;
        self.e_n2tabx[mtxx.min(20)] = self.n2a;
        if self.mte <= self.mtex {
            let e = self.iscre;
            for m in self.mte..=self.mtex {
                let n2x = self.n2tabe[m as usize];
                for _ in 0..pages(n2x, np) {
                    self.rd_b(e);
                    self.wr_b(b);
                }
                mtxx += 1;
                self.e_mttabx[mtxx.min(20)] = self.mttabe[m as usize];
                self.e_n2tabx[mtxx.min(20)] = n2x;
            }
        }
        self.io.u.endfile(b);
        self.io.u.rewind(b);
        std::mem::swap(&mut self.iscre, &mut self.iscrb);
        self.mtex = mtxx as i32;
        for k in 1..=mtxx.min(20) {
            self.mttabe[k] = self.e_mttabx[k];
            self.n2tabe[k] = self.e_n2tabx[k];
        }
        self.mte = 1;
    }

    fn tabout(&mut self, iscrx: i32, ixy: i32) {
        let np = self.npage;
        let mut imload = 0;
        if !(self.io.ld.n2 > np || self.imops[14] <= 0) {
            imload = 1;
            self.rd_a(iscrx);
            let n2 = self.io.ld.n2.max(0) as usize;
            if (1..=n2).all(|k| self.ya[k] == 0.0) {
                self.lst(format!(
                    "{} WARNING...Cross Section = 0 at All\n{}           Energies. Section Deleted",
                    " ".repeat(39),
                    " ".repeat(39)
                ));
                return;
            }
        }
        self.io.ld.n2 = ixy;
        let mut nbto = ixy;
        self.io.ld.n1 = 1;
        if self.io.ld.mf == 23 && self.xa[1] == self.xa[2] && self.ya[1] == 0.0 {
            let n2 = (self.io.ld.n2.max(0) as usize).min(MAXPOINT);
            for k in 2..=n2 {
                self.xa[k - 1] = self.xa[k];
                self.ya[k - 1] = self.ya[k];
            }
            self.io.ld.n2 -= 1;
            nbto = self.io.ld.n2;
        }
        self.io.elast = 0.0;
        self.io.minus3 = 0;
        self.io.implus = 0;
        self.contof();
        self.cardof();
        self.io.terpo(&[nbto], &[2], 1);
        let n2 = self.io.ld.n2;
        let mut ip1 = 1;
        while ip1 <= n2 {
            let ip2 = (ip1 + self.npagem1).min(n2);
            let icore = (ip2 - ip1 + 1) as usize;
            if imload <= 0 {
                self.rd_a(iscrx);
            }
            imload = 0;
            for k in 1..=icore {
                if self.xa[k] < self.io.elast {
                    let (a, b) = (self.io.elast, self.xa[k]);
                    self.f6(1, a);
                    self.f6(2, b);
                    let s = format!(
                        "{} ERROR...Last Point E={} eV\n{}         Next Point E={} eV\n{}         Energy Order ERROR",
                        " ".repeat(39),
                        self.f6s(1),
                        " ".repeat(39),
                        self.f6s(2),
                        " ".repeat(39)
                    );
                    self.lst(s);
                }
                self.io.elast = self.xa[k];
            }
            self.io.pointo(&self.xa[1..], &self.ya[1..], icore);
            ip1 += np;
        }
        self.outsf();
        if self.io.minus3 > 0 {
            let s = format!(
                "{} WARNING...Above Cross Section is Negative at{}          {} Energies",
                " ".repeat(39),
                " ".repeat(39),
                i(self.io.minus3, 6)
            );
            self.lst(s);
        }
        if self.io.implus <= 0 {
            self.lst(format!(
                "{} WARNING...Cross Section is Not Positive\n{}           at Any Energies. Section Output",
                " ".repeat(39),
                " ".repeat(39)
            ));
        }
    }

    // ------------------------------------------------------------------
    // checked I/O of control lines
    // ------------------------------------------------------------------

    fn contif(&mut self) {
        self.io.conti();
        self.samein();
        if self.io.h.mt > 0 && self.imops[10] > 0 {
            let (mf, mt) = (self.io.h.mf, self.io.h.mt);
            self.okmfmt(mf, mt);
        }
    }

    fn contof(&mut self) {
        if self.io.h.mt <= 0 {
            self.io.conto();
            return;
        }
        if self.samout() > 0 {
            if self.imops[10] > 0 {
                let (mf, mt) = (self.io.h.mf, self.io.h.mt);
                self.okmfmt(mf, mt);
            }
            self.io.conto();
        }
    }

    fn cardif(&mut self) {
        self.io.cardi_ld();
    }

    fn cardof(&mut self) {
        if self.io.h.mt <= 0 {
            self.outsf();
            return;
        }
        if self.samout() > 0 {
            let d = self.io.ld;
            self.io.cardo(d.c1, d.c2, d.l1, d.l2, d.n1, d.n2);
        }
    }

    fn copysf(&mut self) {
        loop {
            self.io.linein();
            self.samein();
            if self.io.h.mt <= 0 {
                break;
            }
            self.io.lineout();
        }
        if self.samout() > 0 {
            let (m, f) = (self.io.h.mat, self.io.h.mf);
            self.io.outs(m, f);
        }
    }

    fn outsf(&mut self) {
        self.io.h.mt = 0;
        if self.samout() > 0 {
            if self.io.h.mat <= 0 {
                self.io.h.mf = 0;
            }
            let (m, f) = (self.io.h.mat, self.io.h.mf);
            self.io.outs(m, f);
        }
    }

    fn norm_head(&mut self) {
        let h = &mut self.io.h;
        if h.mat < 0 {
            h.mat = -1;
        }
    }

    fn samein(&mut self) {
        self.norm_head();
        let h = self.io.h;
        let (mat, mf, mt) = (h.mat, h.mf, h.mt);
        let msg = if self.mtin > 0 {
            let ok = if mt == 0 {
                mat == self.matin && mf == self.mfin
            } else {
                mat == self.matin && mf == self.mfin && mt == self.mtin
            };
            (!ok).then_some("Expected SEND or Line With Same MAT/MF/MT")
        } else if self.mfin > 0 {
            let ok = if mt == 0 && mf == 0 {
                mat == self.matin
            } else {
                mat == self.matin && mf == self.mfin && mt > 0
            };
            (!ok).then_some("Expected FEND or Line With Same MAT/MF AND POSITIVE MT")
        } else if self.matin > 0 {
            let ok = if mt == 0 && mf == 0 && mat == 0 {
                mat >= 0
            } else {
                mat == self.matin && mf > 0 && mt > 0
            };
            (!ok).then_some("Expected MEND or Line With Same MAT and Positive MF/MT")
        } else if self.matin == 0 {
            let ok = (mt == 0 && mf == 0 && mat < 0) || (mat > 0 && mf > 0 && mt > 0);
            (!ok).then_some("Expected TEND or Line With Positive MAT/MF/MT")
        } else {
            Some("Do Not Expect Any Lines After TEND Line")
        };
        if let Some(m) = msg {
            let found = if self.mfin > 0 && self.mtin <= 0 { "FoudD" } else { "Found" };
            let s = format!(
                "{} Input WARNING...After MAT/MF/MT={}{}{}\n{}                 {} MAT/MF/MT={}{}{}\n{} {}",
                " ".repeat(39),
                i(self.matin, 5),
                i(self.mfin, 3),
                i(self.mtin, 4),
                " ".repeat(39),
                found,
                i(mat, 5),
                i(mf, 3),
                i(mt, 4),
                " ".repeat(39),
                m
            );
            self.lst(s);
        }
        self.matin = mat;
        self.mfin = mf;
        self.mtin = mt;
    }

    /// SAMOUT: check the order of output lines; 0 = skip this end line.
    fn samout(&mut self) -> i32 {
        self.norm_head();
        let h = self.io.h;
        let (mat, mf, mt) = (h.mat, h.mf, h.mt);
        let warn = |me: &mut Fx, m: &str| {
            let s = format!(
                "{} Output WARNING...After MAT/MF/MT={}{}{}\n{}                  Found MAT/MF/MT={}{}{}\n{} {}",
                " ".repeat(39),
                i(me.matout, 5),
                i(me.mfout, 3),
                i(me.mtout, 4),
                " ".repeat(39),
                i(mat, 5),
                i(mf, 3),
                i(mt, 4),
                " ".repeat(39),
                m
            );
            me.lst(s);
        };
        // true: go to 190 (accept); false: go to 120 (fix up)
        let accept = if self.mtout > 0 {
            let ok = if mt == 0 {
                mat == self.matout && mf == self.mfout
            } else {
                mat == self.matout && mf == self.mfout && mt == self.mtout
            };
            if !ok {
                warn(self, "Expected SEND or Line With Same MAT/MF/MT");
            }
            ok
        } else if self.mfout > 0 {
            let ok = if mt == 0 && mf == 0 {
                mat == self.matout
            } else {
                mat == self.matout && mf == self.mfout && mt > 0
            };
            if !ok {
                warn(self, "Expected FEND or Line With Same MAT/MF and Positive MT");
            }
            ok
        } else if self.matout > 0 {
            let ok = if mt == 0 && mf == 0 && mat == 0 {
                mat >= 0
            } else {
                mat == self.matout && mf > 0 && mt > 0
            };
            if !ok {
                warn(self, "Expected MEND or Line With Same MAT and Positive MF/MT");
            }
            ok
        } else if self.matout == 0 {
            let ok = (mt == 0 && mf == 0 && mat < 0) || (mat > 0 && mf > 0 && mt > 0);
            if !ok {
                warn(self, "Expected TEND or Line With Positive MAT/MF/MT");
            }
            ok
        } else {
            warn(self, "Do Not Expect Any Lines After TEND LINE");
            true
        };
        let mut doit = 1;
        if !accept {
            // 120
            let dup = if self.matout <= 0 && mat == 0 {
                true
            } else if mat != self.matout {
                self.end_lines(3);
                false
            } else if self.mfout <= 0 && mf == 0 {
                true
            } else if mf != self.mfout {
                self.end_lines(2);
                false
            } else if self.mtout <= 0 && mt == 0 {
                true
            } else {
                if mt != self.mtout {
                    self.end_lines(1);
                }
                false
            };
            if dup {
                doit = 0;
                self.lst(format!("{} Duplicate End Line Skipped", " ".repeat(39)));
            }
        }
        self.matout = mat;
        self.mfout = mf;
        self.mtout = mt;
        doit
    }

    /// Missing SEND (1), SEND+FEND (2) or SEND+FEND+MEND (3) lines.
    fn end_lines(&mut self, n: i32) {
        let (mat, mf, mt) = (self.matout, self.mfout, self.mtout);
        if self.mtout > 0 {
            self.lst(format!(
                "{} Output SEND Line for MAT/MF/MT={}{}{}",
                " ".repeat(39),
                i(mat, 5),
                i(mf, 3),
                i(mt, 4)
            ));
            self.io.outs(mat, mf);
        }
        if n >= 2 && self.mfout > 0 {
            self.lst(format!("{} Output FEND Line for MAT/MF   ={}{}", " ".repeat(39), i(mat, 5), i(mf, 3)));
            self.io.outs(mat, 0);
        }
        if n >= 3 && self.matout > 0 {
            self.lst(format!("{} Output MEND Line for MAT      ={}", " ".repeat(39), i(mat, 5)));
            self.io.outs(0, 0);
        }
    }
}

fn fmt240(mt: i32) -> String {
    format!(
        "{}\n MT={} Reconstructed Using the Following MT Numbers\n{}\n MF  MT   POINTS   POINTS\n           ADDED      SUM\n{}",
        dash(),
        i(mt, 4),
        dash(),
        dash()
    )
}
