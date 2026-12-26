//! PREPRO RECENT (version 2026-1): cross sections from resonance parameters,
//! added to the background (MF=3). A statement-by-statement port of
//! `recent.f`; the output is the same, byte for byte, as the Fortran built
//! with gfortran on Linux x86-64.
//!
//! This file: the main program, the input, MF=1, the MF=2 driver (FILE2,
//! READ2) and the MF=3 merge (FILE3). `readers.rs` reads the resonance
//! parameters, `sigma.rs` computes the cross sections, `rml.rs` is the
//! R-Matrix Limited (LRF=7) code.

mod file3;
mod prefetch;
mod readers;
mod rml;
mod sigma;
mod sx;
mod times;

use crate::fmath::acos;
use crate::prustpro::endfio_sr::{in9, incore10, out9, seterror, zaholm, Card, Endf, ErrorCom, InFile, OutFile, L};

pub(crate) const MAXNREACT: usize = 11;
pub(crate) const MAXRHO: usize = 5000;
pub(crate) const MAXRES: usize = 100000;
pub(crate) const MAXSEC: usize = 100;
pub(crate) const MAXPTX: usize = 120000;
pub(crate) const MAXPTXP1: usize = 120001;
pub(crate) const MAXSAVE: usize = 2000;

// the blank COMMON of recent.h, in one vector (Fortran order), so that an
// index just outside an array reaches its neighbour as in the Fortran
const PAD: usize = 16;
const O_ENRES: usize = 0;
const O_SHIFT2: usize = O_ENRES + MAXRES;
const O_ENODE: usize = O_SHIFT2 + MAXRES;
const O_WIDNOD: usize = O_ENODE + MAXRES;
const O_RESTAB: usize = O_WIDNOD + MAXRES;
const O_RESJTAB: usize = O_RESTAB + 12 * MAXRES;
const O_ETAB2: usize = O_RESJTAB + MAXRES;
const O_SIG2: usize = O_ETAB2 + MAXPTXP1;
const O_ETAB3: usize = O_SIG2 + MAXNREACT * MAXPTXP1;
const O_SIG3: usize = O_ETAB3 + MAXPTX;
const O_ETAB23: usize = O_SIG3 + MAXPTX;
const O_SIG23: usize = O_ETAB23 + MAXPTX;
const O_SIGMID: usize = O_SIG23 + MAXPTX;
const O_ESAVE: usize = O_SIGMID + MAXNREACT;
const O_SIGSAVE: usize = O_ESAVE + MAXSAVE;
const O_END: usize = O_SIGSAVE + MAXNREACT * MAXSAVE;

#[inline]
fn a1(o: usize, i: i32) -> usize {
    (PAD as isize + o as isize + i as isize - 1) as usize
}
#[inline]
fn a2(o: usize, n1: usize, i: i32, j: i32) -> usize {
    (PAD as isize + o as isize + (j as isize - 1) * n1 as isize + i as isize - 1) as usize
}
#[inline]
pub(crate) fn x_enres(i: i32) -> usize {
    a1(O_ENRES, i)
}
#[inline]
pub(crate) fn x_shift2(i: i32) -> usize {
    a1(O_SHIFT2, i)
}
#[inline]
pub(crate) fn x_enode(i: i32) -> usize {
    a1(O_ENODE, i)
}
#[inline]
pub(crate) fn x_widnod(i: i32) -> usize {
    a1(O_WIDNOD, i)
}
#[inline]
pub(crate) fn x_restab(k: i32, i: i32) -> usize {
    a2(O_RESTAB, 12, k, i)
}
#[inline]
pub(crate) fn x_resjtab(i: i32) -> usize {
    a1(O_RESJTAB, i)
}
#[inline]
pub(crate) fn x_etab2(i: i32) -> usize {
    a1(O_ETAB2, i)
}
#[inline]
pub(crate) fn x_sig2(ir: i32, i: i32) -> usize {
    a2(O_SIG2, MAXNREACT, ir, i)
}
#[inline]
pub(crate) fn x_etab3(i: i32) -> usize {
    a1(O_ETAB3, i)
}
#[inline]
pub(crate) fn x_sig3(i: i32) -> usize {
    a1(O_SIG3, i)
}
#[inline]
pub(crate) fn x_etab23(i: i32) -> usize {
    a1(O_ETAB23, i)
}
#[inline]
pub(crate) fn x_sig23(i: i32) -> usize {
    a1(O_SIG23, i)
}
#[inline]
pub(crate) fn x_sigmid(ir: i32) -> usize {
    a1(O_SIGMID, ir)
}
#[inline]
pub(crate) fn x_esave(i: i32) -> usize {
    a1(O_ESAVE, i)
}
#[inline]
pub(crate) fn x_sigsave(ir: i32, i: i32) -> usize {
    a2(O_SIGSAVE, MAXNREACT, ir, i)
}

/// A Fortran unformatted scratch file (records of reals).
#[derive(Default)]
pub(crate) struct Scratch {
    recs: Vec<Vec<f64>>,
    pos: usize,
}

impl Scratch {
    fn write(&mut self, parts: &[&[f64]]) {
        self.recs.truncate(self.pos);
        let n: usize = parts.iter().map(|p| p.len()).sum();
        let mut r = Vec::with_capacity(n);
        for p in parts {
            r.extend_from_slice(p);
        }
        self.recs.push(r);
        self.pos += 1;
    }
    fn read(&mut self, out: &mut [&mut [f64]]) {
        if self.pos >= self.recs.len() {
            crate::prustpro::endfio_sr::fatal("Fortran runtime error: End of file");
        }
        let r = &self.recs[self.pos];
        let mut k = 0;
        for o in out.iter_mut() {
            let n = o.len();
            o.copy_from_slice(&r[k..k + n]);
            k += n;
        }
        self.pos += 1;
    }
    fn rewind(&mut self) {
        self.pos = 0;
    }
    fn endfile(&mut self) {
        self.recs.truncate(self.pos);
    }
}

/// The COMMON blocks and SAVEd values of RECENT.
pub struct Recent {
    pub(crate) e: Endf,
    pub(crate) b: Vec<f64>,
    pub(crate) nsave: i32,
    // /CONJOB/
    pub(crate) pi: f64,
    pub(crate) pi2: f64,
    pub(crate) zero: f64,
    pub(crate) half: f64,
    pub(crate) one: f64,
    pub(crate) two: f64,
    pub(crate) three: f64,
    pub(crate) four: f64,
    pub(crate) eight: f64,
    pub(crate) ten: f64,
    // /MAXIE/ (in the Fortran order NEDSEC, NEDRES, NEDNOD)
    pub(crate) nedsec: i32,
    pub(crate) nedres: i32,
    pub(crate) nednod: i32,
    // /PAGER/
    pub(crate) npage: i32,
    pub(crate) npagp1: i32,
    pub(crate) npagm1: i32,
    // /FISSY/
    pub(crate) lfwx: i32,
    pub(crate) lfi: i32,
    pub(crate) mt451: i32,
    pub(crate) lfwsum: i32,
    // /MINNIE/
    pub(crate) emin: f64,
    pub(crate) emax: f64,
    pub(crate) demin: f64,
    // /IWATCH/
    pub(crate) imedit: i32,
    pub(crate) makeplus: i32,
    pub(crate) monitr: i32,
    pub(crate) imback: i32,
    // /LISOCOM/
    pub(crate) liso: i32,
    // /IOSTATUS/
    istat1: i32,
    istat2: i32,
    // /MATZA/
    modget: i32,
    nmatza: i32,
    matmin: [i32; 102],
    matmax: [i32; 102],
    // /OKERR3/
    pub(crate) ener3: Vec<f64>,
    pub(crate) er3: Vec<f64>,
    pub(crate) maxer3: i32,
    pub(crate) noerr: i32,
    // /ERRORCOM/
    pub(crate) ec: ErrorCom,
    // /FIXPOT/
    pub(crate) mypot: i32,
    // /NAMEX/
    namein: String,
    nameout: String,
    // /WHATZA/
    pub(crate) izanow: i32,
    pub(crate) matnow: i32,
    pub(crate) temp3: f64,
    pub(crate) iverse: i32,
    pub(crate) int45: i32,
    // /HOLFMT/
    pub(crate) fmthol: [u8; 4],
    pub(crate) zabcd: [u8; 12],
    // /UNITS/
    iscr2: Scratch,
    iscr23: Scratch,
    // /SUBS/
    pub(crate) esub: Vec<f64>,
    pub(crate) enodp: f64,
    pub(crate) enodm: f64,
    pub(crate) widp: f64,
    pub(crate) widm: f64,
    pub(crate) isub: i32,
    pub(crate) nsub: i32,
    // /POINTN/
    pub(crate) npoint: i32,
    pub(crate) kpoint: i32,
    // /EDGES/
    pub(crate) erange: [f64; 51],
    pub(crate) nodlow: [i32; 51],
    pub(crate) nodhi: [i32; 51],
    pub(crate) nrange: i32,
    pub(crate) irange: i32,
    // /FILE2COM/
    pub(crate) za: f64,
    pub(crate) awr: f64,
    pub(crate) zai: f64,
    pub(crate) abn: f64,
    pub(crate) spi: f64,
    pub(crate) ap: f64,
    pub(crate) awri: f64,
    pub(crate) qx: f64,
    pub(crate) nrs: i32,
    pub(crate) nis: i32,
    pub(crate) lfw: i32,
    pub(crate) ner: i32,
    pub(crate) lru: i32,
    pub(crate) lrf: i32,
    pub(crate) lrfin: i32,
    pub(crate) nls: i32,
    // /outmt/
    pub(crate) qreact: [f64; 12],
    pub(crate) mtreact: [i32; 12],
    pub(crate) negtab: [i32; 12],
    pub(crate) nreact: i32,
    pub(crate) imfissy: i32,
    pub(crate) lrf7: i32,
    // /NEG1COM/
    pub(crate) neg1: i32,
    // /THRESCOM/
    pub(crate) nthres: [i32; 12],
    // /RMBAKCOM/
    pub(crate) rmbk: [[f64; 21]; 6],
    pub(crate) iskip: i32,
    pub(crate) nskip: i32,
    pub(crate) kbk: i32,
    // /NAPRHO/
    pub(crate) nro: i32,
    pub(crate) naps: i32,
    // /ETABS/
    pub(crate) nodes: i32,
    // /RANGER/
    pub(crate) low: i32,
    pub(crate) lhi: i32,
    // /INDATD/
    pub(crate) elx: f64,
    pub(crate) ehx: f64,
    // /LRUNOW/
    pub(crate) lruin: i32,
    // /ZABCDCOM/
    pub(crate) zabcdi: [u8; 12],
    // /TABRHO/
    pub(crate) erhotb: Vec<f64>,
    pub(crate) rhotab: Vec<f64>,
    pub(crate) aptab: Vec<f64>,
    pub(crate) nrho: Vec<i32>,
    pub(crate) nbtrho: Vec<i32>,
    pub(crate) intrho: Vec<i32>,
    pub(crate) inxrho: Vec<[i32; 5]>,
    pub(crate) numrho: i32,
    // /SECTON1/
    pub(crate) beta: Vec<f64>,
    pub(crate) rhox2: Vec<f64>,
    pub(crate) rhoc2: Vec<f64>,
    pub(crate) rhop1: Vec<f64>,
    pub(crate) gjtab: Vec<f64>,
    pub(crate) qvalue: Vec<f64>,
    pub(crate) excite: Vec<[f64; 5]>,
    pub(crate) nlow: Vec<i32>,
    pub(crate) nhigh: Vec<i32>,
    pub(crate) lvalue: Vec<i32>,
    pub(crate) lvaluec: Vec<i32>,
    pub(crate) lrxtab: Vec<i32>,
    pub(crate) naptab: Vec<i32>,
    pub(crate) ngrtab: Vec<[i32; 3]>,
    pub(crate) npptab: Vec<i32>,
    // /SECTON2/
    pub(crate) el: Vec<f64>,
    pub(crate) eh: Vec<f64>,
    pub(crate) potl: Vec<f64>,
    pub(crate) addl: Vec<f64>,
    pub(crate) mode: Vec<i32>,
    pub(crate) isect: i32,
    pub(crate) nsect: i32,
    // /GOFISH/
    pub(crate) lfwl: Vec<i32>,
    // /NBTINT/ (INT first, then NBT)
    pub(crate) int: [i32; 101],
    pub(crate) nbt: [i32; 101],
    // /comresol/
    pub(crate) ereslow: f64,
    pub(crate) ereshigh: f64,
    pub(crate) quse_sum: [f64; 12],
    pub(crate) kres_sum: i32,
    pub(crate) kgr_sum: i32,
    pub(crate) ngr1: i32,
    pub(crate) ngr2: i32,
    pub(crate) mtuse_sum: [i32; 12],
    pub(crate) npp_sum: i32,
    // SAVEd locals
    file1_inpart: i32,
    iuse2: i32,
    iuse23: i32,
    f3: File3Save,
    miner2: i32,
    // the other parts
    pub(crate) rd: readers::ReadSave,
    pub(crate) sg: sigma::SigmaSave,
    pub(crate) sx: sx::Sx,
    pub(crate) pfmap: std::collections::HashMap<u64, [f64; MAXNREACT + 1]>,
    pub(crate) rm: rml::Rml,
}

struct File3Save {
    mreact: [i32; 21],
    mtadd: [i32; 21],
    reacts: [[u8; 8]; 21],
    qadd: [f64; 12],
    negadd: [i32; 12],
    isave1: [i32; 7],
    save1: [f64; 2],
    temp1: f64,
}

impl Recent {
    fn new() -> Box<Recent> {
        let mut reacts = [*b" Others "; 21];
        reacts[1] = *b"   Total";
        reacts[2] = *b" Elastic";
        reacts[3] = *b" Fission";
        reacts[4] = *b" (n,f) 1";
        reacts[5] = *b" Capture";
        let mut mreact = [0i32; 21];
        mreact[1..6].copy_from_slice(&[1, 2, 4, 4, 3]);
        let mut mtadd = [0i32; 21];
        mtadd[1..6].copy_from_slice(&[1, 2, 18, 19, 102]);
        Box::new(Recent {
            e: Endf::new(b"RECENT  "),
            b: vec![0.0; O_END + 2 * PAD],
            nsave: 0,
            pi: 0.0,
            pi2: 0.0,
            zero: 0.0,
            half: 0.0,
            one: 0.0,
            two: 0.0,
            three: 0.0,
            four: 0.0,
            eight: 0.0,
            ten: 0.0,
            nedsec: 0,
            nedres: 0,
            nednod: 0,
            npage: 0,
            npagp1: 0,
            npagm1: 0,
            lfwx: 0,
            lfi: 0,
            mt451: 0,
            lfwsum: 0,
            emin: 0.0,
            emax: 0.0,
            demin: 0.0,
            imedit: 0,
            makeplus: 0,
            monitr: 0,
            imback: 0,
            liso: 0,
            istat1: 0,
            istat2: 0,
            modget: 0,
            nmatza: 0,
            matmin: [0; 102],
            matmax: [0; 102],
            ener3: vec![0.0; 1001],
            er3: vec![0.0; 1001],
            maxer3: 0,
            noerr: 0,
            ec: ErrorCom::default(),
            mypot: 0,
            namein: String::new(),
            nameout: String::new(),
            izanow: 0,
            matnow: 0,
            temp3: 0.0,
            iverse: 0,
            int45: 0,
            fmthol: *b"    ",
            zabcd: [b' '; 12],
            iscr2: Scratch::default(),
            iscr23: Scratch::default(),
            esub: vec![0.0; 3001],
            enodp: 0.0,
            enodm: 0.0,
            widp: 0.0,
            widm: 0.0,
            isub: 0,
            nsub: 0,
            npoint: 0,
            kpoint: 0,
            erange: [0.0; 51],
            nodlow: [0; 51],
            nodhi: [0; 51],
            nrange: 0,
            irange: 0,
            za: 0.0,
            awr: 0.0,
            zai: 0.0,
            abn: 0.0,
            spi: 0.0,
            ap: 0.0,
            awri: 0.0,
            qx: 0.0,
            nrs: 0,
            nis: 0,
            lfw: 0,
            ner: 0,
            lru: 0,
            lrf: 0,
            lrfin: 0,
            nls: 0,
            qreact: [0.0; 12],
            mtreact: [0; 12],
            negtab: [0; 12],
            nreact: 0,
            imfissy: 0,
            lrf7: 0,
            neg1: 0,
            nthres: [0; 12],
            rmbk: [[0.0; 21]; 6],
            iskip: 0,
            nskip: 0,
            kbk: 0,
            nro: 0,
            naps: 0,
            nodes: 0,
            low: 0,
            lhi: 0,
            elx: 0.0,
            ehx: 0.0,
            lruin: 0,
            zabcdi: [b' '; 12],
            erhotb: vec![0.0; MAXRHO + 2],
            rhotab: vec![0.0; MAXRHO + 2],
            aptab: vec![0.0; MAXRHO + 2],
            nrho: vec![0; MAXSEC + 2],
            nbtrho: vec![0; MAXSEC + 2],
            intrho: vec![0; MAXSEC + 2],
            inxrho: vec![[0; 5]; MAXSEC + 2],
            numrho: 0,
            beta: vec![0.0; MAXSEC + 2],
            rhox2: vec![0.0; MAXSEC + 2],
            rhoc2: vec![0.0; MAXSEC + 2],
            rhop1: vec![0.0; MAXSEC + 2],
            gjtab: vec![0.0; MAXSEC + 2],
            qvalue: vec![0.0; MAXSEC + 2],
            excite: vec![[0.0; 5]; MAXSEC + 2],
            nlow: vec![0; MAXSEC + 2],
            nhigh: vec![0; MAXSEC + 2],
            lvalue: vec![0; MAXSEC + 2],
            lvaluec: vec![0; MAXSEC + 2],
            lrxtab: vec![0; MAXSEC + 2],
            naptab: vec![0; MAXSEC + 2],
            ngrtab: vec![[0; 3]; MAXSEC + 2],
            npptab: vec![0; MAXSEC + 2],
            el: vec![0.0; MAXSEC + 2],
            eh: vec![0.0; MAXSEC + 2],
            potl: vec![0.0; MAXSEC + 2],
            addl: vec![0.0; MAXSEC + 2],
            mode: vec![0; MAXSEC + 2],
            isect: 0,
            nsect: 0,
            lfwl: vec![0; MAXSEC + 2],
            int: [0; 101],
            nbt: [0; 101],
            ereslow: 0.0,
            ereshigh: 0.0,
            quse_sum: [0.0; 12],
            kres_sum: 0,
            kgr_sum: 0,
            ngr1: 0,
            ngr2: 0,
            mtuse_sum: [0; 12],
            npp_sum: 0,
            file1_inpart: 0,
            iuse2: 0,
            iuse23: 0,
            f3: File3Save {
                mreact,
                mtadd,
                reacts,
                qadd: [0.0; 12],
                negadd: [0; 12],
                isave1: [0; 7],
                save1: [0.0; 2],
                temp1: 0.0,
            },
            miner2: 2,
            rd: readers::ReadSave::default(),
            sg: sigma::SigmaSave::default(),
            sx: sx::Sx::default(),
            pfmap: std::collections::HashMap::new(),
            rm: rml::Rml::new(),
        })
    }
}

pub(crate) fn rule(c: char, n: usize) -> String {
    let mut s = String::with_capacity(n + 1);
    s.push(' ');
    for _ in 0..n {
        s.push(c);
    }
    s
}

pub(crate) fn warn7(t: &mut L) {
    t.s(" ").rep(7, "WARNING...").s("WARNING").nl();
}

/// The RECENT program.
pub fn main() -> ! {
    let mut p = Recent::new();
    crate::prustpro::endfio_sr::register(&mut p.e);
    p.run()
}

impl Recent {
    fn run(&mut self) -> ! {
        self.e.timer();
        self.fileio();
        self.npage = MAXPTX as i32;
        self.npagp1 = self.npage + 1;
        self.npagm1 = self.npage - 1;
        self.nedsec = 0;
        self.nedres = 0;
        self.nednod = 0;
        self.emin = 1.0e-5;
        self.emax = 1.0e+10;
        self.demin = 1.0e-05;
        self.zero = 0.0;
        self.half = 0.5;
        self.one = 1.0;
        self.two = 2.0;
        self.three = 3.0;
        self.four = 4.0;
        self.eight = 8.0;
        self.ten = 1.0e1;
        self.pi = acos(-1.0);
        self.pi2 = self.two * self.pi;
        let mut t = L::new();
        t.s(" Calculate Cross Sections from Resonance Parameters (RECENT 2026-1)").nl().s(&rule('=', 78)).nl();
        self.e.both(&t);
        self.readin();
        self.e.copyl();
        let mut t = L::new();
        t.s(&rule('=', 78)).nl().s(" ENDF/B Tape Label").nl().s(&rule('=', 78)).nl();
        t.s(" ").b(&self.e.card.clone()).i(self.e.mfield[0], 4).nl();
        self.e.both(&t);
        let mut lbl = 10;
        let mut imdone = 0;
        loop {
            match lbl {
                10 => {
                    self.lfi = 0;
                    self.mt451 = 0;
                    self.nxtmat();
                    lbl = if self.e.h.mat > 0 { 40 } else { 20 };
                }
                20 => {
                    let mut t = L::new();
                    t.s(" Core Allocation and Requirements").nl().s(&rule('=', 78)).nl();
                    t.x(9).s("Sections   Nodes Parameter").nl().x(28).s("Storage").nl().s(&rule('=', 78)).nl();
                    t.s(" Allocated").i(MAXSEC as i32, 7).i(MAXRES as i32, 8).i(MAXRES as i32, 10).nl();
                    t.s(" Required ")
                        .i(self.nedsec, 7)
                        .i(self.nednod, 8)
                        .i(self.nedres, 10)
                        .nl()
                        .s(&rule('=', 78))
                        .nl();
                    let mut w = L::new();
                    if self.nedsec > MAXSEC as i32 || self.nednod > MAXRES as i32 || self.nedres > MAXRES as i32 {
                        warn7(&mut w);
                        w.s(" WARNING...Before Using this Program to Calculate").nl();
                        w.s("           Cross Sections the Core Allocation MUST").nl();
                        w.s("           be Increased to at Least the Requirements").nl();
                        w.s("           Described Above. Failure to do this Will").nl();
                        w.s("           Cause the Program to Abort During Eexecution").nl();
                        w.s(&rule('=', 78)).nl();
                    }
                    let mut z = L::new();
                    z.s(" End of Run").nl().s(&rule('=', 78)).nl();
                    self.e.lst(&t);
                    self.e.lst(&w);
                    self.e.lst(&z);
                    self.e.tty(&t);
                    self.e.tty(&w);
                    self.e.tty(&z);
                    self.e.maxie4(1);
                    self.e.endit();
                }
                30 => {
                    self.e.conti();
                    if self.e.h.mt > 0 {
                        lbl = 40;
                        continue;
                    }
                    self.e.conto();
                    if self.e.h.mat < 0 {
                        lbl = 20;
                    } else if self.e.h.mat == 0 {
                        lbl = 10;
                    } else {
                        lbl = 30;
                    }
                }
                40 => {
                    let h = self.e.h;
                    if h.mf < 1 {
                        lbl = 70;
                    } else if h.mf == 1 {
                        if h.mt < 451 {
                            self.e.conto();
                            self.e.copys();
                            lbl = 30;
                        } else if h.mt == 451 {
                            lbl = 110;
                        } else {
                            lbl = 70;
                        }
                    } else if h.mf == 2 {
                        lbl = 120;
                    } else {
                        self.e.conto();
                        lbl = 100;
                    }
                }
                70 => {
                    self.e.conto();
                    lbl = 80;
                }
                80 => {
                    self.e.copyf();
                    lbl = 30;
                }
                100 => {
                    self.e.copym();
                    lbl = 10;
                }
                110 => {
                    self.mt451 = 1;
                    self.file1(&mut imdone);
                    if self.imedit == 2 {
                        lbl = 80;
                    } else if imdone <= 0 {
                        lbl = 100;
                    } else {
                        lbl = 80;
                    }
                }
                _ => {
                    // 120
                    if self.mt451 <= 0 {
                        let mut t = L::new();
                        warn7(&mut t);
                        t.s(" No Section MF=1, MT=451.").nl();
                        t.s(" (1) Cannot Determine ENDF/B Format Version. Will").nl();
                        t.s("     Assume and Use ALL ENDF/B-6 Conventions.").nl();
                        t.s(" (2) Cannot Determine if there are Resonance Parameters(LRP).").nl();
                        t.s(" (3) Cannot Determine if Material is Fissile (LFI).").nl();
                        t.s(" Will Read Data to Answer Points (2) AND (3).").nl();
                        self.e.lst(&t);
                    }
                    self.e.conto();
                    self.file2();
                    self.file3();
                    lbl = 10;
                }
            }
        }
    }

    fn inp_rec(&mut self) -> Option<Vec<u8>> {
        self.e.inp.as_mut().and_then(|f| f.next().map(|r| r.to_vec()))
    }

    /// `READIN`
    fn readin(&mut self) {
        let errmin = 1.0e-3f64;
        let xcinp = 1.0e-30f64;
        let mess1: [&[u8; 4]; 2] = [b" MAT", b"  ZA"];
        let mess2: [[&[u8; 4]; 9]; 2] = [
            [b"  No", b" Out", b"put ", b"    ", b"    ", b"    ", b"    ", b"    ", b"    "],
            [b"    ", b" Out", b"put ", b"(Res", b"onan", b"ce C", b"ontr", b"ibut", b"ion)"],
        ];
        let mess3: [[&[u8; 4]; 10]; 3] = [
            [b" Cal", b"cula", b"te. ", b"Mini", b"mum ", b"Outp", b"ut L", b"isti", b"ng. ", b"    "],
            [b" Cal", b"cula", b"te. ", b"List", b" Res", b"onan", b"ce P", b"aram", b"eter", b"s.  "],
            [b" Edi", b"t Mo", b"de. ", b"List", b" Res", b"onan", b"ce P", b"aram", b"eter", b"s.  "],
        ];
        let mess4: [[&[u8; 4]; 9]; 2] = [
            [b"  No", b" Cha", b"nge ", b"(All", b"ow N", b"egat", b"ive ", b"Outp", b"ut) "],
            [b"  Ma", b"ke =", b" 0 (", b"No N", b"egat", b"ive ", b"Outp", b"ut) ", b"    "],
        ];
        let mess6: [&[u8; 4]; 2] = [b" Off", b"  On"];
        self.noerr = 0;
        let mut ok = false;
        if self.istat1 != 1 {
            if let Some(r) = self.inp_rec() {
                // FORMAT(I11,11A1,2I11,I11,I11)
                let g = |a: usize| -> Option<i32> {
                    let mut b = [b' '; 11];
                    for k in 0..11 {
                        b[k] = *r.get(a + k).unwrap_or(&b' ');
                    }
                    crate::ffmt::read_i(&b).ok()
                };
                if let Some(v) = g(0) {
                    self.modget = v;
                    let mut f = [b' '; 11];
                    for k in 0..11 {
                        f[k] = *r.get(11 + k).unwrap_or(&b' ');
                    }
                    if let (Some(a), Some(b2), Some(c), Some(d)) = (g(22), g(33), g(44), g(55)) {
                        self.imback = a;
                        self.imedit = b2;
                        self.makeplus = c;
                        self.monitr = d;
                        self.ec.xclow = in9(&f, &mut self.e.tty);
                        self.ec.xclow = xcinp;
                        ok = true;
                    }
                }
            }
        }
        if !ok {
            self.istat1 = 1;
            self.modget = 0;
            self.ec.xclow = xcinp;
            self.imback = 1;
            self.imedit = 1;
            self.makeplus = 1;
            self.monitr = 1;
        }
        // 30
        if self.modget != 0 {
            self.modget = 1;
        }
        if self.imback != 0 {
            self.imback = 1;
        }
        if self.makeplus != 0 {
            self.makeplus = 1;
        }
        self.mypot = 1;
        if self.imedit >= 10 {
            self.mypot = 0;
            self.imedit = self.imedit - 10 * (self.imedit / 10);
        }
        if self.imedit < 0 || self.imedit > 2 {
            self.imedit = 2;
        }
        if self.imedit == 2 {
            self.e.otape_unit = 0;
        } else {
            self.e.otape_unit = 11;
        }
        if self.monitr <= 0 {
            self.monitr = 0;
        }
        if self.monitr > 0 {
            self.monitr = 1;
        }
        if !(self.ec.xclow > 0.0) {
            self.ec.xclow = xcinp;
        }
        let mut f1 = [b' '; 11];
        out9(self.ec.xclow, &mut f1);
        let mut t = L::new();
        t.s(" Retrieval Criteria-----------").x(7).a(mess1[self.modget as usize], 4).nl();
        t.s(" File 2 Mimimum Cross Section-").b(&f1).s(" (No Longer an Input Option)").nl();
        t.s(" Reactions with No Background-");
        for j in 0..9 {
            t.a(mess2[self.imback as usize][j], 4);
        }
        t.nl();
        let mut u = L::new();
        u.s(" Calculate/Edit Mode----------").x(1);
        for j in 0..10 {
            u.a(mess3[self.imedit as usize][j], 4);
        }
        u.nl().s(" Negative Cross Sections------").x(1);
        for j in 0..9 {
            u.a(mess4[self.makeplus as usize][j], 4);
        }
        u.nl().s(" Monitor Mode-----------------").x(7).a(mess6[self.monitr as usize], 4).nl();
        self.e.lst(&t);
        self.e.lst(&u);
        self.e.tty(&t);
        self.e.tty(&u);
        if self.mypot == 0 {
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" WARNING - You Have Turned on the Override NOT to Add Missing").nl();
            t.s(" or Duplicate (L,S,J) Sequences to Account for their Potential").nl();
            t.s(" Contribution. This is NOT Recommended, Based on the Decision").nl();
            t.s(" of the National Nuclear Data Center, Brookhaven National Lab,").nl();
            t.s(" Private Communication, Charles Dunford, (April 1991)").nl();
            t.s(&rule('=', 78)).nl();
            self.e.lst(&t);
        }
        // the file names
        if self.istat1 != 1 {
            match self.inp_rec() {
                None => {
                    self.namein = "ENDFB.IN".into();
                    self.nameout = "ENDFB.OUT".into();
                    self.istat1 = 1;
                }
                Some(r) => {
                    self.namein = a72(&r);
                    if self.namein.trim().is_empty() {
                        self.namein = "ENDFB.IN".into();
                    }
                    match self.inp_rec() {
                        None => {
                            self.nameout = "ENDFB.OUT".into();
                            self.istat1 = 1;
                        }
                        Some(r) => {
                            self.nameout = a72(&r);
                            if self.nameout.trim().is_empty() {
                                self.nameout = "ENDFB.OUT".into();
                            }
                        }
                    }
                }
            }
        } else {
            self.namein = "ENDFB.IN".into();
            self.nameout = "ENDFB.OUT".into();
            self.istat1 = 1;
        }
        let mut t = L::new();
        t.s(&rule('=', 78)).nl().s(" ENDF/B Input and Output Data Filenames").nl();
        t.s(" ").a(pad72(&self.namein).as_bytes(), 72).nl().s(" ").a(pad72(&self.nameout).as_bytes(), 72).nl();
        self.e.both(&t);
        self.filio2();
        if self.istat2 == 1 {
            let mut t = L::new();
            t.nl()
                .nl()
                .s(" ERROR - open ENDF/B data file")
                .nl()
                .s(" ")
                .a(pad72(&self.namein).as_bytes(), 72)
                .nl()
                .nl()
                .nl();
            self.e.lst(&t);
            self.e.tty(&t);
            self.e.enderror();
        }
        let mut t = L::new();
        if self.modget == 0 {
            t.s(&rule('=', 78))
                .nl()
                .s(" Requested MAT Ranges")
                .nl()
                .s(&rule('=', 78))
                .nl()
                .x(4)
                .s("Mimimum")
                .x(4)
                .s("Maximum")
                .nl()
                .s(&rule('=', 78))
                .nl();
        } else {
            t.s(&rule('=', 78))
                .nl()
                .s(" Requested ZA Ranges")
                .nl()
                .s(&rule('=', 78))
                .nl()
                .x(4)
                .s("Mimimum")
                .x(4)
                .s("Maximum")
                .nl()
                .s(&rule('=', 78))
                .nl();
        }
        self.e.lst(&t);
        self.e.tty(&t);
        let lbl;
        if self.istat1 == 1 {
            self.istat1 = 1;
            self.matmin[1] = 0;
            self.matmax[1] = 0;
            lbl = 160;
        } else {
            // READ(INP,120) with no END= or ERR=
            let r = match self.inp_rec() {
                Some(r) => r,
                None => crate::prustpro::endfio_sr::fatal("Fortran runtime error: End of file"),
            };
            let rr = crate::prustpro::endfio_sr::Rec(&r);
            self.matmin[1] = rr.int(0, 11, 2);
            self.matmax[1] = rr.int(11, 11, 2);
            let mut f = [[b' '; 11]; 2];
            rr.col(22, 11, &mut f[0]);
            rr.col(33, 11, &mut f[1]);
            // 140
            let epart1 = in9(&f[0], &mut self.e.tty);
            let epart2 = in9(&f[1], &mut self.e.tty);
            let mut npart = 0;
            if epart1 > 0.0 {
                npart = 1;
            }
            if epart2 > 0.0 {
                npart = 2;
            }
            if npart > 0 {
                out9(epart1, &mut f[0]);
                out9(epart2, &mut f[1]);
                let mut t = L::new();
                t.nl().nl().nl().s(" ERROR - You Have Tried to Turned on the Override to ONLY Process a").nl();
                t.s("         Portion of the Resonance Region ").b(&f[0]).s(" to ").b(&f[1]).s(" eV.").nl();
                t.s("         This option is no longer allowed.").nl();
                t.s("         Execution Terminated.").nl().nl().nl().nl();
                self.e.both(&t);
                self.e.enderror();
            }
            lbl = 160;
        }
        if lbl == 160 {
            if self.matmin[1] > 0 || self.matmax[1] > 0 {
                if self.matmax[1] < self.matmin[1] {
                    self.matmax[1] = self.matmin[1];
                }
                let mut t = L::new();
                t.i(self.matmin[1], 11).i(self.matmax[1], 11).nl();
                self.e.both(&t);
            } else {
                self.matmax[1] = 9999;
                self.modget = 0;
                self.nmatza = 2;
                let mut t = L::new();
                t.i(self.matmin[1], 11).i(self.matmax[1], 11).s(" (Default Option)").nl();
                self.e.both(&t);
            }
        }
        // 180
        let mut done = false;
        for n in 2..=101usize {
            self.nmatza = n as i32;
            if self.istat1 == 1 {
                done = true;
                break;
            }
            match self.inp_rec().map(|r| read_2i11(&r)) {
                None | Some(None) => {
                    self.istat1 = 1;
                    done = true;
                    break;
                }
                Some(Some((a, b))) => {
                    self.matmin[n] = a;
                    self.matmax[n] = b;
                    if a <= 0 && b <= 0 {
                        done = true;
                        break;
                    }
                    if self.matmax[n] < self.matmin[n] {
                        self.matmax[n] = self.matmin[n];
                    }
                    let mut t = L::new();
                    t.i(self.matmin[n], 11).i(self.matmax[n], 11).nl();
                    self.e.both(&t);
                }
            }
        }
        if !done {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Over 100 Ranges----Execution Terminated").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        // 210
        self.nmatza -= 1;
        self.readin_errors(errmin);
    }

    /// READIN statements 210-320: the uncertainty table.
    fn readin_errors(&mut self, errmin: f64) {
        let read2 = |s: &mut Recent| -> Option<(f64, f64)> {
            let r = s.inp_rec()?;
            let mut f = [[b' '; 11]; 2];
            for j in 0..11 {
                f[0][j] = *r.get(j).unwrap_or(&b' ');
                f[1][j] = *r.get(11 + j).unwrap_or(&b' ');
            }
            let a = in9(&f[0], &mut s.e.tty);
            let b = in9(&f[1], &mut s.e.tty);
            Some((a, b))
        };
        let mut first = true;
        'restart: loop {
            // 210 / 230
            let mut got = None;
            if first && self.istat1 != 1 {
                got = read2(self);
            }
            first = false;
            match got {
                Some((a, b)) => {
                    self.ener3[1] = a;
                    self.er3[1] = b;
                }
                None => {
                    self.istat1 = 1;
                    self.ener3[1] = 0.0;
                    self.er3[1] = 0.0;
                }
            }
            // 240
            if self.ener3[1] < 0.0 {
                self.ener3[1] = 0.0;
            }
            let mut f = [[b' '; 11]; 2];
            out9(self.ener3[1], &mut f[0]);
            let go260;
            if !(self.er3[1] > 0.0) {
                self.er3[1] = errmin;
                let percnt = 100.0 * errmin;
                out9(self.er3[1], &mut f[1]);
                let mut t = L::new();
                t.s(&rule('=', 78)).nl().s(" File 2 Reconstruction Error").nl().s(&rule('=', 78)).nl();
                t.x(6).s("Energy").x(6).s("Error").x(3).s("per-cent").nl().s(&rule('=', 78)).nl();
                t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 3).s(" (Default Option)").nl();
                self.e.both(&t);
                if self.ener3[1] > 0.0 {
                    go260 = true;
                } else {
                    self.maxer3 = 2;
                    go260 = false;
                }
            } else {
                let percnt = 100.0 * self.er3[1];
                out9(self.er3[1], &mut f[1]);
                let mut t = L::new();
                t.s(&rule('=', 78)).nl().s(" Allowable Uncertainty").nl().s(&rule('=', 78)).nl();
                t.x(6).s("Energy").s(" Uncertainty").x(3).s("per-cent").nl().s(&rule('=', 78)).nl();
                t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 3).nl();
                self.e.both(&t);
                go260 = true;
            }
            if go260 {
                let mut ended = false;
                for m in 2..=1000usize {
                    self.maxer3 = m as i32;
                    if self.istat1 == 1 {
                        ended = true;
                        break;
                    }
                    let (a, b) = match read2(self) {
                        Some(v) => v,
                        None => {
                            // END= / ERR= 230
                            continue 'restart;
                        }
                    };
                    self.ener3[m] = a;
                    self.er3[m] = b;
                    if a <= 0.0 && b <= 0.0 {
                        ended = true;
                        break;
                    }
                    let mut f = [[b' '; 11]; 2];
                    out9(self.ener3[m], &mut f[0]);
                    let mut t = L::new();
                    if self.er3[m] <= 0.0 {
                        self.er3[m] = errmin;
                        let percnt = 100.0 * errmin;
                        out9(self.er3[m], &mut f[1]);
                        t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 3).s(" (Default Option)").nl();
                    } else {
                        let percnt = 100.0 * self.er3[m];
                        out9(self.er3[m], &mut f[1]);
                        t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 3).nl();
                    }
                    self.e.both(&t);
                    if self.ener3[m] < self.ener3[m - 1] {
                        let mut t = L::new();
                        t.s(" Energies MUST be in Ascending Order----Execution Terminated").nl();
                        self.e.both(&t);
                        self.e.enderror();
                    }
                }
                if !ended {
                    let mut t = L::new();
                    t.s(" Over 1000 Ranges--Execution Terminated").nl();
                    self.e.both(&t);
                    self.e.enderror();
                }
            }
            break;
        }
        // 300
        self.maxer3 -= 1;
        self.ec.errxc3 = self.er3[self.maxer3 as usize];
        let mut any = false;
        for i in 1..=self.maxer3 as usize {
            if self.er3[i] < 1.0 {
                any = true;
                break;
            }
        }
        if !any {
            self.noerr = 1;
            let mut t = L::new();
            t.s(" WARNING...No Iteration to Convergence").nl();
            self.e.both(&t);
        }
        seterror(&mut self.ec, 2);
    }

    /// `NXTMAT`
    fn nxtmat(&mut self) {
        loop {
            self.e.conti();
            if self.e.h.mt <= 0 {
                if self.e.h.mat < 0 {
                    break;
                }
                continue;
            }
            self.izanow = self.e.h.c1 as i32;
            let mut imhigh = 0;
            let mut hit = false;
            for i in 1..=self.nmatza as usize {
                let key = if self.modget != 0 { self.izanow } else { self.e.h.mat };
                if key < self.matmin[i] {
                    imhigh = 1;
                    continue;
                }
                if key == self.matmin[i] || key <= self.matmax[i] {
                    hit = true;
                    break;
                }
            }
            if hit {
                self.matnow = self.e.h.mat;
                self.fmthol = *b" V  ";
                self.iverse = 6;
                self.temp3 = 0.0;
                self.int45 = 2;
                self.liso = 0;
                let mut z = [b' '; 12];
                zaholm(self.izanow, self.liso, &mut z);
                self.zabcd = z;
                return;
            }
            if imhigh <= 0 {
                break;
            }
            self.e.skipm();
        }
        // 60
        self.e.h.mat = -1;
        self.e.h.mf = 0;
        self.e.h.mt = 0;
        self.e.outt();
        let mut t = L::new();
        t.s(&rule('*', 78)).nl().s(" End of ENDF/B Input Data").nl().s(&rule('*', 78)).nl();
        self.e.both(&t);
    }

    /// `FILE1`: MF=1/MT=451.
    fn file1(&mut self, imdone: &mut i32) {
        let fmttab: [&[u8; 4]; 3] = [b"4   ", b"5   ", b"6   "];
        let docs: [&str; 9] = [
            " ***************** Program RECENT (VERSION 2063-1) ***********",
            " Only Process12345678901 to12345678901 eV                     ",
            " for All Data Greater than12345678901 barns in Absolute Value ",
            " Data Linearized to within an Accuracy of12345678901 per-cent ",
            " Data Linearized Using Energy Dependent Uncertainty           ",
            "      Energy    Accuracy                                      ",
            "        (eV)  (per-cent)                                      ",
            " ----------- -----------                                      ",
            " 12345678901 12345678901                                      ",
        ];
        let mut doc = [[b' '; 66]; 9];
        for (k, d) in docs.iter().enumerate() {
            let b = d.as_bytes();
            let n = b.len().min(66);
            doc[k][..n].copy_from_slice(&b[..n]);
        }
        for c in 62..66 {
            doc[0][c] = b'*';
        }
        *imdone = 1;
        let lrp = self.e.h.l1;
        self.lfi = self.e.h.l2;
        let mut a = self.e.cardi();
        let lisox = a.l2;
        let n1x;
        if a.n1 <= 0 || a.n2 != 0 {
            // 30
            let mut b = self.e.cardi();
            if a.n2 > 0 {
                // 60
                let mut c = self.e.cardi();
                let n1out;
                if lrp == 1 {
                    self.e.h.l1 = 2;
                    let mut n = c.n1 + 3;
                    if self.maxer3 > 1 {
                        n = n + self.maxer3 + 3;
                    }
                    n1out = n;
                } else {
                    n1out = c.n1;
                }
                self.e.conto();
                self.e.cardo(&mut a);
                self.e.cardo(&mut b);
                n1x = c.n1;
                self.fmthol = *fmttab[2];
                self.iverse = 6;
                self.liso = lisox;
                self.int45 = 2;
                self.temp3 = c.c1;
                self.file1_inpart = b.n1 / 10;
                c.l1 = 1;
                c.n1 = n1out;
                self.e.cardo(&mut c);
            } else {
                let n1out;
                if lrp == 1 {
                    self.e.h.l1 = 2;
                    let mut n = b.n1 + 3;
                    if self.maxer3 > 1 {
                        n = n + self.maxer3 + 3;
                    }
                    n1out = n;
                } else {
                    n1out = b.n1;
                }
                self.e.conto();
                self.e.cardo(&mut a);
                n1x = b.n1;
                b.n1 = n1out;
                self.e.cardo(&mut b);
                self.fmthol = *fmttab[1];
                self.iverse = 5;
                self.int45 = 2;
            }
        } else {
            let n1out;
            if lrp == 1 {
                self.e.h.l1 = 2;
                let mut n = a.n1 + 3;
                if self.maxer3 > 1 {
                    n = n + self.maxer3 + 3;
                }
                n1out = n;
            } else {
                n1out = a.n1;
            }
            self.e.conto();
            n1x = a.n1;
            let mut a2 = a;
            a2.n1 = n1out;
            self.e.cardo(&mut a2);
            self.fmthol = *fmttab[0];
            self.iverse = 4;
            self.int45 = 5;
        }
        // 90
        if lrp != 1 {
            *imdone = 0;
        } else if self.e.otape_unit > 0 {
            for _ in 1..=n1x {
                self.e.copy1();
            }
            self.e.hollyo(&doc[0]);
            out9(self.ec.xclow, &mut doc[2][26..37]);
            self.e.hollyo(&doc[2]);
            if self.maxer3 > 1 {
                self.e.hollyo(&doc[4]);
                self.e.hollyo(&doc[5]);
                self.e.hollyo(&doc[6]);
                self.e.hollyo(&doc[7]);
                for i in 1..=self.maxer3 as usize {
                    let percnt = 100.0 * self.er3[i];
                    out9(self.ener3[i], &mut doc[8][1..12]);
                    out9(percnt, &mut doc[8][13..24]);
                    self.e.hollyo(&doc[8]);
                }
            } else {
                let percnt = 100.0 * self.er3[1];
                out9(percnt, &mut doc[3][41..52]);
                self.e.hollyo(&doc[3]);
            }
        }
        // 140
        let mut z = [b' '; 12];
        zaholm(self.izanow, self.liso, &mut z);
        self.zabcd = z;
        let mut t = L::new();
        t.s(&rule('*', 78))
            .nl()
            .s(" Processing ")
            .b(&self.zabcd.clone())
            .s(" MAT=")
            .i(self.matnow, 5)
            .nl()
            .s(&rule('*', 78))
            .nl();
        self.e.both(&t);
        let mut t = L::new();
        t.s(" Based on the Format and Contents of MF/MT=1/451")
            .nl()
            .s(" (1) ENDF/B-")
            .a(&self.fmthol.clone(), 2)
            .s(" Format.")
            .nl();
        self.e.both(&t);
        let m190 = " (2) Material is NOT Fissile (LFI=0).\n";
        let m200 = " (2) Material is Fissile (LFI=1).\n";
        let m210 = " (3) No Resonance Parameters Given (LRP=0). MAT Copied.\n";
        let m220 = " (3) Resonance Parameters are Given (LRP=1).\n";
        let m230 = " (3) Resonance Data Already Added to Background Cross\n     Section (LRP=2). MAT Copied.\n";
        let m240 = " (3) Resonance Data Already Added to Background Cross\n     Section (LRP=2).\n";
        let mut t = L::new();
        if self.lfi == 0 {
            t.s(m190);
        }
        if self.lfi > 0 {
            t.s(m200);
        }
        if lrp == 0 {
            t.s(m210);
        }
        if lrp == 1 {
            t.s(m220);
        }
        if lrp == 2 && self.imedit != 2 {
            t.s(m230);
        }
        if lrp == 2 && self.imedit == 2 {
            t.s(m240);
        }
        // the Fortran writes these to OUTP, then the same to *
        let a1 = t;
        self.e.lst(&a1);
        self.e.tty(&a1);
        if self.iverse == 6 {
            let inpart = self.file1_inpart;
            let mut t = L::new();
            if inpart == 1 {
                t.s(" (4) Projectile ZA =").i(inpart, 7).s(" (Neutron).").nl();
            } else {
                t.s(" (4) Projectile ZA =").i(inpart, 7).s(" (Expect Neutron = 1).").nl();
            }
            self.e.both(&t);
            let mut f = [b' '; 11];
            out9(self.temp3, &mut f);
            let mut t = L::new();
            t.s(" (5) Background Temperature ").b(&f).s(" Kelvin.").nl();
            self.e.both(&t);
            if self.temp3 != 0.0 {
                let mut t = L::new();
                t.s(" ").rep(9, "ERROR===").s("ERROR==").nl();
                t.s(" This code calculates 0 Kelvin cross section and Outputs them to MF=3.").nl();
                t.s(" To be COMPATIBLE the Background Temperature included in MF/MT=1/451").nl();
                t.s(" MUST be 0 Kelvin. PLEASE correct the Temperature in MF/MT=1/451 and").nl();
                t.s(" re-run this code.").nl().s(&rule('=', 79)).nl().s(" EXECUTION TERMINATED.").nl();
                self.e.both(&t);
                self.e.enderror();
            }
        }
    }

    /// `ERROK2`: the uncertainty at energy e.
    pub(crate) fn errok2(&mut self, e: f64) {
        let mut m = self.miner2;
        self.ec.errxc3 = errok2_val(e, &self.ener3, &self.er3, self.maxer3, &mut m);
        self.miner2 = m;
    }

    /// The first page of ETAB2/SIG2 as the record of WRITE(ISCR2) ETAB2X,SIG2X.
    fn iscr2_write(&mut self) {
        let e0 = x_etab2(1);
        let s0 = x_sig2(1, 1);
        let (a, b) = (&self.b[e0..e0 + MAXPTX], &self.b[s0..s0 + MAXNREACT * MAXPTX]);
        self.iscr2.write(&[a, b]);
    }
    fn iscr2_read(&mut self) {
        let e0 = x_etab2(1);
        let s0 = x_sig2(1, 1);
        let mut a = vec![0.0f64; MAXPTX];
        let mut b = vec![0.0f64; MAXNREACT * MAXPTX];
        self.iscr2.read(&mut [&mut a, &mut b]);
        self.b[e0..e0 + MAXPTX].copy_from_slice(&a);
        self.b[s0..s0 + MAXNREACT * MAXPTX].copy_from_slice(&b);
    }
    fn iscr23_write(&mut self) {
        let e0 = x_etab23(1);
        let s0 = x_sig23(1);
        let (a, b) = (&self.b[e0..e0 + MAXPTX], &self.b[s0..s0 + MAXPTX]);
        self.iscr23.write(&[a, b]);
    }
    fn iscr23_read(&mut self) {
        let e0 = x_etab23(1);
        let s0 = x_sig23(1);
        let mut a = vec![0.0f64; MAXPTX];
        let mut b = vec![0.0f64; MAXPTX];
        self.iscr23.read(&mut [&mut a, &mut b]);
        self.b[e0..e0 + MAXPTX].copy_from_slice(&a);
        self.b[s0..s0 + MAXPTX].copy_from_slice(&b);
    }

    fn monitor(&mut self, n: i32, e1: f64, e2: f64, w10: bool) {
        let mut f1 = [b' '; 11];
        let mut f2 = [b' '; 11];
        out9(e1, &mut f1);
        out9(e2, &mut f2);
        let seconds = self.e.timer1();
        let mut t = L::new();
        if w10 {
            // FORMAT(25X,I10,1X,11A1,' to',11A1,' eV',F10.2,' Sec.')
            t.x(25).i(n, 10).x(1).b(&f1).s(" to").b(&f2).s(" eV").f(seconds as f64, 10, 2).s(" Sec.").nl();
        } else {
            // FORMAT(25X,I10,11A1,' to',11A1,' eV',F11.2,' Sec.')
            t.x(25).i(n, 10).b(&f1).s(" to").b(&f2).s(" eV").f(seconds as f64, 11, 2).s(" Sec.").nl();
        }
        self.e.both(&t);
    }

    /// The NEGTAB search of FILE2 (statements 140-170 and the like).
    fn neg_search(&mut self, n: i32) {
        if self.neg1 != 0 {
            return;
        }
        self.neg1 = 1;
        for ii in 1..=self.nreact {
            if self.negtab[ii as usize] != 0 {
                continue;
            }
            let mut found = 0;
            for i in 1..=n {
                if self.b[x_sig2(ii, i)] > 0.0 {
                    found = i;
                    break;
                }
            }
            if found == 0 {
                self.neg1 = 0;
                continue;
            }
            let i = found;
            self.negtab[ii as usize] = i + self.npoint;
            if i > 1 {
                self.negtab[ii as usize] = i - 1;
            }
        }
    }

    /// `FILE2`: reconstruct the resonance cross sections.
    fn file2(&mut self) {
        self.iskip = 0;
        self.nskip = 0;
        self.kbk = 0;
        self.same0();
        self.read2();
        self.answer1();
        for ir in 1..=self.nreact as usize {
            self.nthres[ir] = if self.mtreact[ir] > 102 { 0 } else { 1 };
        }
        self.build_sx();
        self.npoint = 0;
        self.kpoint = 0;
        let mut kptp1 = 1i32;
        let mut nbase = 0i32;
        self.neg1 = 0;
        if self.nsect <= 0 {
            let mut t = L::new();
            t.s(&rule('=', 78))
                .nl()
                .s(" No Resonance Contribution to Add to Background Cross Section. MAT Copied.")
                .nl();
            self.e.both(&t);
            return;
        }
        if self.imedit == 2 {
            return;
        }
        let mut t = L::new();
        t.s(&rule('=', 78))
            .nl()
            .s(" Reconstructing Cross Sections from Resonance Parameters")
            .nl()
            .s(&rule('=', 78))
            .nl();
        t.s("        E-Low     E-High   Points   Type of Resonance Region").nl();
        t.s("        (eV)       (eV)   Generated Messages").nl().s(&rule('=', 78)).nl();
        self.e.both(&t);
        self.nsave = 0;
        let nreact = self.nreact;
        let nrange = self.nrange;
        let mut emid = 0.0f64;
        let mut ea = 0.0f64;
        let mut eb = 0.0f64;
        for irange in 2..=nrange {
            self.irange = irange;
            let irm1 = irange - 1;
            let mut ir = 0;
            let mut iu = 0;
            for i in 1..=self.nsect as usize {
                if self.el[i] < self.erange[irange as usize] && self.eh[i] > self.erange[irm1 as usize] {
                    self.mode[i] = self.mode[i].abs();
                    if self.mode[i] < 11 {
                        ir = 1;
                    }
                    if self.mode[i] >= 11 {
                        iu = 1;
                    }
                } else {
                    self.mode[i] = -self.mode[i].abs();
                }
            }
            let nreg = 1 + ir + 2 * iu;
            self.sx.mode.clone_from(&self.mode);
            let node1 = self.nodlow[irange as usize] + 1;
            let node2 = self.nodhi[irange as usize];
            let mut ra = self.start_prefetch(node1, node2);
            for knode in node1..=node2 {
                if let Some(r) = ra.as_mut() {
                    if let Some(m) = r.take((knode - node1) as usize) {
                        self.pfmap = m;
                    }
                }
                self.enodm = self.b[x_enode(knode - 1)];
                self.widm = self.b[x_widnod(knode - 1)];
                self.enodp = self.b[x_enode(knode)];
                self.widp = self.b[x_widnod(knode)];
                self.subint();
                let mut lbl;
                if self.kpoint <= 0 {
                    // 40
                    if self.erange[1] <= 1.001 * self.emin {
                        lbl = 60;
                    } else {
                        self.kpoint = 1;
                        kptp1 = 2;
                        self.b[x_etab2(1)] = self.erange[1];
                        for ir in 1..=nreact {
                            self.b[x_sig2(ir, 1)] = 0.0;
                        }
                        lbl = 60;
                    }
                } else if knode <= node1 {
                    lbl = 60;
                } else {
                    lbl = 70;
                }
                loop {
                    match lbl {
                        60 => {
                            self.isub = 1;
                            self.b[x_etab2(kptp1)] = self.esub[1];
                            self.sigma_at_etab2(kptp1);
                            lbl = 140;
                        }
                        70 => {
                            self.isub = 2;
                            lbl = 80;
                        }
                        80 => {
                            self.b[x_etab2(kptp1)] = self.esub[self.isub as usize];
                            self.sigma_at_etab2(kptp1);
                            if self.noerr > 0 {
                                lbl = 140;
                                continue;
                            }
                            lbl = 90;
                        }
                        90 => {
                            ea = self.b[x_etab2(self.kpoint)];
                            eb = self.b[x_etab2(kptp1)];
                            emid = self.half * (ea + eb);
                            incore10(&mut emid);
                            if emid <= ea || emid >= eb {
                                lbl = 140;
                                continue;
                            }
                            self.sigma_at_mid(emid);
                            lbl = 100;
                        }
                        100 => {
                            if self.maxer3 > 1 {
                                self.errok2(emid);
                            }
                            let de = eb - ea;
                            let wta = (eb - emid) / de;
                            let wtb = (emid - ea) / de;
                            let mut conv = true;
                            for ir in 1..=nreact {
                                let mtnow = self.mtreact[ir as usize];
                                let siga = self.b[x_sig2(ir, self.kpoint)];
                                let sigb = self.b[x_sig2(ir, kptp1)];
                                let sigm = self.b[x_sigmid(ir)];
                                let siglin = wta * siga + wtb * sigb;
                                if siga < 0.0 || sigb < 0.0 {
                                    continue;
                                }
                                if sigm <= 1.0e-10 {
                                    continue;
                                }
                                let ec = self.ec;
                                if mtnow > 102 {
                                    if sigm <= 1.0e-5 {
                                        continue;
                                    }
                                    if (sigm - siglin).abs() <= (ec.ersoft * sigm).abs() {
                                        continue;
                                    }
                                    conv = false;
                                    break;
                                }
                                if sigm > siga && sigm > sigb {
                                    if (sigm - siglin).abs() <= (ec.erminmax * sigm).abs() {
                                        continue;
                                    }
                                    conv = false;
                                    break;
                                }
                                if sigm < siga && sigm < sigb {
                                    if (sigm - siglin).abs() <= (ec.erminmax * sigm).abs() {
                                        continue;
                                    }
                                    conv = false;
                                    break;
                                }
                                if siga > 0.0 && sigb > 0.0 && (siga > 1.1 * sigb || sigb > 1.1 * siga) {
                                    conv = false;
                                    break;
                                }
                                if mtnow == 2 {
                                    if (sigm - siglin).abs() <= (ec.ermt2 * sigm).abs() {
                                        continue;
                                    }
                                    conv = false;
                                    break;
                                }
                                if mtnow == 18 || mtnow == 102 {
                                    if (sigm - siglin).abs() <= (ec.ermt102 * sigm).abs() {
                                        continue;
                                    }
                                    conv = false;
                                    break;
                                }
                                if (sigm - siglin).abs() > (ec.errxc3 * sigm).abs() {
                                    conv = false;
                                    break;
                                }
                            }
                            if conv {
                                lbl = 140;
                                continue;
                            }
                            // 120
                            if (self.nsave as usize) < MAXSAVE {
                                self.nsave += 1;
                            }
                            let ns = self.nsave;
                            self.b[x_esave(ns)] = self.b[x_etab2(kptp1)];
                            self.b[x_etab2(kptp1)] = emid;
                            for ir in 1..=nreact {
                                self.b[x_sigsave(ir, ns)] = self.b[x_sig2(ir, kptp1)];
                                self.b[x_sig2(ir, kptp1)] = self.b[x_sigmid(ir)];
                            }
                            lbl = 90;
                        }
                        140 => {
                            if self.kpoint >= self.npage {
                                if self.npoint == 0 && self.iuse2 > 0 {
                                    self.iscr2.rewind();
                                }
                                let np = self.npage;
                                self.neg_search(np);
                                self.iscr2_write();
                                self.npoint += self.npage;
                                if self.monitr != 0 {
                                    let (a, b) = (self.b[x_etab2(1)], self.b[x_etab2(self.npage)]);
                                    self.monitor(self.npoint, a, b, true);
                                }
                                self.b[x_etab2(1)] = self.b[x_etab2(self.npagp1)];
                                for ir in 1..=nreact {
                                    self.b[x_sig2(ir, 1)] = self.b[x_sig2(ir, self.npagp1)];
                                }
                                kptp1 = 1;
                            }
                            // 210
                            self.kpoint = kptp1;
                            kptp1 = self.kpoint + 1;
                            if self.nsave < 1 {
                                lbl = 250;
                                continue;
                            }
                            if self.nsave == 1 {
                                self.b[x_etab2(kptp1)] = self.b[x_esave(1)];
                                for ir in 1..=nreact {
                                    self.b[x_sig2(ir, kptp1)] = self.b[x_sigsave(ir, 1)];
                                }
                                self.nsave = 0;
                                lbl = 90;
                                continue;
                            }
                            // 230
                            let nsavm1 = self.nsave - 1;
                            let ns = self.nsave;
                            self.b[x_etab2(kptp1)] = self.b[x_esave(nsavm1)];
                            emid = self.b[x_esave(ns)];
                            for ir in 1..=nreact {
                                self.b[x_sig2(ir, kptp1)] = self.b[x_sigsave(ir, nsavm1)];
                                self.b[x_sigmid(ir)] = self.b[x_sigsave(ir, ns)];
                            }
                            self.nsave -= 2;
                            ea = self.b[x_etab2(self.kpoint)];
                            eb = self.b[x_etab2(kptp1)];
                            if emid <= ea || emid >= eb {
                                lbl = 140;
                                continue;
                            }
                            lbl = 100;
                        }
                        _ => {
                            // 250
                            self.isub += 1;
                            if self.isub <= self.nsub {
                                lbl = 80;
                                continue;
                            }
                            break;
                        }
                    }
                }
            }
            drop(ra);
            self.pfmap.clear();
            // after the nodes of this range
            if irange >= nrange {
                if self.kpoint >= self.npage {
                    if self.npoint <= 0 && self.iuse2 > 0 {
                        self.iscr2.rewind();
                    }
                    let np = self.npage;
                    self.neg_search(np);
                    self.iscr2_write();
                    self.npoint += self.npage;
                    if self.monitr != 0 {
                        let (a, b) = (self.b[x_etab2(1)], self.b[x_etab2(self.npage)]);
                        self.monitor(self.npoint, a, b, true);
                    }
                    kptp1 = 1;
                }
                // 320
                self.kpoint = kptp1;
                kptp1 = self.kpoint + 1;
                self.b[x_etab2(self.kpoint)] = self.erange[irange as usize];
                for ir in 1..=nreact {
                    self.b[x_sig2(ir, self.kpoint)] = 0.0;
                }
                let kp = self.kpoint;
                self.neg_search(kp);
                self.npoint += self.kpoint;
                if self.npoint > self.npage {
                    self.iscr2_write();
                    self.iscr2.endfile();
                    self.iscr2.rewind();
                    self.iuse2 = 1;
                    if self.monitr != 0 {
                        let (a, b) = (self.b[x_etab2(1)], self.b[x_etab2(self.kpoint)]);
                        self.monitor(self.npoint, a, b, true);
                    }
                }
                self.kpoint = 0;
            }
            // 390
            let nkpont = self.npoint + self.kpoint;
            nbase = nkpont - nbase;
            let mut f = [[b' '; 11]; 2];
            out9(self.erange[irm1 as usize], &mut f[0]);
            out9(self.erange[irange as usize], &mut f[1]);
            let mut t = L::new();
            t.x(2).b(&f[0]).b(&f[1]).i(nbase, 11);
            match nreg {
                1 => {
                    t.s(" Not in Any Resonance Region").nl().x(35).s(" (WARNING - Not Expected - Check Data)").nl();
                }
                2 => {
                    t.s(" Resolved").nl();
                }
                3 => {
                    t.s(" Unresolved").nl();
                }
                _ => {
                    t.s(" Overlapping Resolved/Unresolved").nl().x(35).s(" (WARNING - This is Illegal in ENDF/B)").nl();
                }
            }
            if nreg >= 1 && nreg <= 4 {
                self.e.both(&t);
            }
            nbase = nkpont;
        }
        self.irange = nrange + 1;
        let mut t = L::new();
        t.s(&rule('=', 78))
            .nl()
            .s(" Entire Resonance Region")
            .i(self.npoint, 11)
            .s(" Points")
            .nl()
            .s(&rule('=', 78))
            .nl();
        self.e.both(&t);
    }

    /// CALL SIGMA(ETAB2(K),SIG2(1,K))
    fn sigma_at_etab2(&mut self, k: i32) {
        let e = self.b[x_etab2(k)];
        let mut s = [0.0f64; MAXNREACT + 1];
        for ir in 1..=MAXNREACT as i32 {
            s[ir as usize] = self.b[x_sig2(ir, k)];
        }
        self.sigma(e, &mut s);
        for ir in 1..=MAXNREACT as i32 {
            self.b[x_sig2(ir, k)] = s[ir as usize];
        }
    }
    /// CALL SIGMA(EMID,SIGMID)
    fn sigma_at_mid(&mut self, e: f64) {
        let mut s = [0.0f64; MAXNREACT + 1];
        for ir in 1..=MAXNREACT as i32 {
            s[ir as usize] = self.b[x_sigmid(ir)];
        }
        self.sigma(e, &mut s);
        for ir in 1..=MAXNREACT as i32 {
            self.b[x_sigmid(ir)] = s[ir as usize];
        }
    }

    /// `FILEIO`
    fn fileio(&mut self) {
        self.e.outp = OutFile::create("RECENT.LST");
        match InFile::open("RECENT.INP", 2) {
            Some(f) => {
                self.e.inp = Some(f);
                self.istat1 = 0;
            }
            None => self.istat1 = 1,
        }
    }
    /// `FILIO2`
    fn filio2(&mut self) {
        self.e.otape = OutFile::create(&self.nameout.clone());
        match InFile::open(&self.namein.clone(), 10) {
            Some(f) => {
                self.e.itape = Some(f);
                self.istat2 = 0;
            }
            None => self.istat2 = 1,
        }
    }

    pub(crate) fn leader_set(&mut self, c: &Card) {
        let ld = &mut self.e.ld;
        ld.c1 = c.c1;
        ld.c2 = c.c2;
        ld.l1 = c.l1;
        ld.l2 = c.l2;
        ld.n1 = c.n1;
        ld.n2 = c.n2;
    }
}

/// A72 read of a record (blank padded to 72).
fn a72(r: &[u8]) -> String {
    let mut b = [b' '; 72];
    for k in 0..72 {
        b[k] = *r.get(k).unwrap_or(&b' ');
    }
    String::from_utf8_lossy(&b).into_owned()
}

fn pad72(s: &str) -> String {
    let mut t: String = s.chars().take(72).collect();
    while t.len() < 72 {
        t.push(' ');
    }
    t
}

/// FORMAT(2I11,22A1) read of the MAT ranges; None for a bad value (ERR=).
fn read_2i11(r: &[u8]) -> Option<(i32, i32)> {
    let g = |a: usize| -> Option<i32> {
        let mut b = [b' '; 11];
        for k in 0..11 {
            b[k] = *r.get(a + k).unwrap_or(&b' ');
        }
        crate::ffmt::read_i(&b).ok()
    };
    Some((g(0)?, g(11)?))
}

/// `ERROK2` as a function: the uncertainty at e (miner2: the saved search start).
pub(crate) fn errok2_val(e: f64, ener3: &[f64], er3: &[f64], maxer3: i32, miner2: &mut i32) -> f64 {
    if e <= ener3[1] {
        *miner2 = 2;
        return er3[1];
    }
    let mut now2 = *miner2;
    let mut found = false;
    while now2 <= maxer3 {
        if e < ener3[now2 as usize] {
            found = true;
            break;
        }
        if e == ener3[now2 as usize] {
            *miner2 = now2;
            return er3[now2 as usize];
        }
        now2 += 1;
    }
    if !found {
        *miner2 = maxer3;
        return er3[maxer3 as usize];
    }
    let mut now1 = now2 - 1;
    if e == ener3[now1 as usize] {
        *miner2 = now1;
        if *miner2 <= 1 {
            *miner2 = 2;
        }
        return er3[now1 as usize];
    }
    if !(e > ener3[now1 as usize]) {
        let mut found = false;
        now2 = 2;
        while now2 <= maxer3 {
            if e < ener3[now2 as usize] {
                found = true;
                break;
            }
            if e == ener3[now2 as usize] {
                *miner2 = now2;
                return er3[now2 as usize];
            }
            now2 += 1;
        }
        if !found {
            *miner2 = maxer3;
            return er3[maxer3 as usize];
        }
        now1 = now2 - 1;
    }
    let (n2, n1) = (now2 as usize, now1 as usize);
    *miner2 = now2;
    ((ener3[n2] - e) * er3[n1] + (e - ener3[n1]) * er3[n2]) / (ener3[n2] - ener3[n1])
}
