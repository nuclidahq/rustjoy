//! PREPRO SIGMA1 (version 2026-1): Doppler broadening of tabulated (MF=3)
//! cross sections, kernel broadening with tabulated complementary error
//! functions. A statement-by-statement port of `sigma1.f`; the output is the
//! same, byte for byte, as the Fortran built with gfortran on Linux x86-64.

use crate::fmath::{acos, exp, log, sqrt};
use crate::prustpro::endfio_sr::{in9, incore10, out9, terpit, zaholm, Card, Endf, InFile, OutFile, L};
use crate::simd2::{Lanes, F2};
use std::sync::Arc;

const MAXSAVE: usize = 12000;
const MAXPAGE: i32 = 120000;
const MAXPAGT3: usize = 360000;

// offsets of the arrays of the blank COMMON (ECOLD, YCOLD, EHOT, XCCOLD,
// DCOLD, XCHOT), kept in one vector so that an index just outside one array
// reaches its neighbour, as in the Fortran
const EC: usize = 0;
const YC: usize = MAXPAGT3;
const EH: usize = 2 * MAXPAGT3;
const XCC: usize = 3 * MAXPAGT3;
const DC: usize = 4 * MAXPAGT3;
const XCH: usize = 5 * MAXPAGT3;
const PAD: usize = 8;

/// The tabulated erfc of TABERFC (COMMON/ERFCCOM/): for each IX2, the row
/// (F0, F1, F2, F3) in one place. ERFCX(IX2) is 1.0E-03*IX2.
#[derive(Clone)]
struct Erfc {
    t: Vec<[f64; 4]>,
}

impl Erfc {
    /// erfc(arg) from the table (the cubic of statement 10 of BROADL etc.)
    #[inline(always)]
    fn val(&self, arg: f64, expv: f64) -> f64 {
        let ix2 = (1.0e3 * arg) as i32;
        let r = &self.t[ix2 as usize];
        let z = arg - 1.0e-03 * (ix2 as f64);
        expv * (((r[3] * z + r[2]) * z + r[1]) * z + r[0])
    }

    /// `val` for the lanes `arg[k..]`.
    #[inline(always)]
    fn val_lanes<V: Lanes>(&self, arg: &[f64], k: usize, expv: V) -> V {
        let mut x = [0.0f64; 4];
        let mut r = [&self.t[0]; 4];
        for j in 0..V::N {
            let ix2 = (1.0e3 * arg[k + j]) as i32;
            r[j] = &self.t[ix2 as usize];
            x[j] = 1.0e-03 * (ix2 as f64);
        }
        let z = V::up(arg, k) - V::up(&x, 0);
        let [f0, f1, f2, f3] = V::columns(r);
        expv * (((f3 * z + f2) * z + f1) * z + f0)
    }
}

/// `TERFC`: erfc(x) by Chebyshev series (SLATEC).
struct Terfc {
    nterf: usize,
    nterfc: usize,
    nterc2: usize,
    xsml: f64,
    xmax: f64,
    sqeps: f64,
}

const ERFCS: [f64; 21] = [
    -0.49046121234691808039984544033376e-1,
    -0.14226120510371364237824741899631e+0,
    0.10035582187599795575754676712933e-1,
    -0.57687646997674847650827025509167e-3,
    0.27419931252196061034422160791471e-4,
    -0.11043175507344507604135381295905e-5,
    0.38488755420345036949961311498174e-7,
    -0.11808582533875466969631751801581e-8,
    0.32334215826050909646402930953354e-10,
    -0.79910159470045487581607374708595e-12,
    0.17990725113961455611967245486634e-13,
    -0.37186354878186926382316828209493e-15,
    0.71035990037142529711689908394666e-17,
    -0.12612455119155225832495424853333e-18,
    0.20916406941769294369170500266666e-20,
    -0.32539731029314072982364160000000e-22,
    0.47668672097976748332373333333333e-24,
    -0.65980120782851343155199999999999e-26,
    0.86550114699637626197333333333333e-28,
    -0.10788925177498064213333333333333e-29,
    0.12811883993017002666666666666666e-31,
];

const ERC2CS: [f64; 49] = [
    -0.6960134660230950112739150826197e-1,
    -0.4110133936262089348982212084666e-1,
    0.3914495866689626881561143705244e-2,
    -0.4906395650548979161280935450774e-3,
    0.7157479001377036380760894141825e-4,
    -0.1153071634131232833808232847912e-4,
    0.1994670590201997635052314867709e-5,
    -0.3642666471599222873936118430711e-6,
    0.6944372610005012589931277214633e-7,
    -0.1371220902104366019534605141210e-7,
    0.2788389661007137131963860348087e-8,
    -0.5814164724331161551864791050316e-9,
    0.1238920491752753181180168817950e-9,
    -0.2690639145306743432390424937889e-10,
    0.5942614350847910982444709683840e-11,
    -0.1332386735758119579287754420570e-11,
    0.3028046806177132017173697243304e-12,
    -0.6966648814941032588795867588954e-13,
    0.1620854541053922969812893227628e-13,
    -0.3809934465250491999876913057729e-14,
    0.9040487815978831149368971012975e-15,
    -0.2164006195089607347809812047003e-15,
    0.5222102233995854984607980244172e-16,
    -0.1269729602364555336372415527780e-16,
    0.3109145504276197583836227412951e-17,
    -0.7663762920320385524009566714811e-18,
    0.1900819251362745202536929733290e-18,
    -0.4742207279069039545225655999965e-19,
    0.1189649200076528382880683078451e-19,
    -0.3000035590325780256845271313066e-20,
    0.7602993453043246173019385277098e-21,
    -0.1935909447606872881569811049130e-21,
    0.4951399124773337881000042386773e-22,
    -0.1271807481336371879608621989888e-22,
    0.3280049600469513043315841652053e-23,
    -0.8492320176822896568924792422399e-24,
    0.2206917892807560223519879987199e-24,
    -0.5755617245696528498312819507199e-25,
    0.1506191533639234250354144051199e-25,
    -0.3954502959018796953104285695999e-26,
    0.1041529704151500979984645051733e-26,
    -0.2751487795278765079450178901333e-27,
    0.7290058205497557408997703680000e-28,
    -0.1936939645915947804077501098666e-28,
    0.5160357112051487298370054826666e-29,
    -0.1378419322193094099389644800000e-29,
    0.3691326793107069042251093333333e-30,
    -0.9909389590624365420653226666666e-31,
    0.2666491705195388413323946666666e-31,
];

const ERFCCS: [f64; 59] = [
    0.715179310202924774503697709496e-1,
    -0.265324343376067157558893386681e-1,
    0.171115397792085588332699194606e-2,
    -0.163751663458517884163746404749e-3,
    0.198712935005520364995974806758e-4,
    -0.284371241276655508750175183152e-5,
    0.460616130896313036969379968464e-6,
    -0.822775302587920842057766536366e-7,
    0.159214187277090112989358340826e-7,
    -0.329507136225284321486631665072e-8,
    0.722343976040055546581261153890e-9,
    -0.166485581339872959344695966886e-9,
    0.401039258823766482077671768814e-10,
    -0.100481621442573113272170176283e-10,
    0.260827591330033380859341009439e-11,
    -0.699111056040402486557697812476e-12,
    0.192949233326170708624205749803e-12,
    -0.547013118875433106490125085271e-13,
    0.158966330976269744839084032762e-13,
    -0.472689398019755483920369584290e-14,
    0.143587337678498478672873997840e-14,
    -0.444951056181735839417250062829e-15,
    0.140481088476823343737305537466e-15,
    -0.451381838776421089625963281623e-16,
    0.147452154104513307787018713262e-16,
    -0.489262140694577615436841552532e-17,
    0.164761214141064673895301522827e-17,
    -0.562681717632940809299928521323e-18,
    0.194744338223207851429197867821e-18,
    -0.682630564294842072956664144723e-19,
    0.242198888729864924018301125438e-19,
    -0.869341413350307042563800861857e-20,
    0.315518034622808557122363401262e-20,
    -0.115737232404960874261239486742e-20,
    0.428894716160565394623737097442e-21,
    -0.160503074205761685005737770964e-21,
    0.606329875745380264495069923027e-22,
    -0.231140425169795849098840801367e-22,
    0.888877854066188552554702955697e-23,
    -0.344726057665137652230718495566e-23,
    0.134786546020696506827582774181e-23,
    -0.531179407112502173645873201807e-24,
    0.210934105861978316828954734537e-24,
    -0.843836558792378911598133256738e-25,
    0.339998252494520890627359576337e-25,
    -0.137945238807324209002238377110e-25,
    0.563449031183325261513392634811e-26,
    -0.231649043447706544823427752700e-26,
    0.958446284460181015263158381226e-27,
    -0.399072288033010972624224850193e-27,
    0.167212922594447736017228709669e-27,
    -0.704599152276601385638803782587e-28,
    0.297976840286420635412357989444e-28,
    -0.126252246646061929722422632994e-28,
    0.539543870454248793985299653154e-29,
    -0.238099288253145918675346190062e-29,
    0.109905283010276157359726683750e-29,
    -0.486771374164496572732518677435e-30,
    0.152587726411035756763200828211e-30,
];

const SQRTPI: f64 = 1.7724538509055160272981674833411;

fn d1mach(i: i32) -> f64 {
    match i {
        1 => 2.22507385e-100,
        2 => 1.79769313e+100,
        3 => 1.11022302e-16,
        4 => 2.22044605e-16,
        _ => 0.30103001e+0,
    }
}

fn initds(os: &[f64], nos: usize, eta: f64) -> usize {
    let mut err = 0.0f64;
    for i in (1..=nos).rev() {
        err = err + os[i - 1].abs();
        if err <= eta {
            return i;
        }
    }
    1
}

fn dcsevl(x: f64, cs: &[f64], n: usize) -> f64 {
    let mut b1 = 0.0f64;
    let mut b0 = 0.0f64;
    let mut b2 = 0.0f64;
    let twox = 2.0 * x;
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        let ni = n + 1 - i;
        b0 = twox * b1 - b2 + cs[ni - 1];
    }
    0.5 * (b0 - b2)
}

impl Terfc {
    fn new() -> Terfc {
        let eta = 0.1 * d1mach(3);
        let nterf = initds(&ERFCS, 21, eta);
        let nterfc = initds(&ERFCCS, 59, eta);
        let nterc2 = initds(&ERC2CS, 49, eta);
        let xsml = -sqrt(-log(SQRTPI * d1mach(3)));
        let txmax = sqrt(-log(SQRTPI * d1mach(1)));
        let xmax = txmax - 0.5 * log(txmax) / txmax - 0.01;
        let sqeps = sqrt(2.0 * d1mach(3));
        Terfc { nterf, nterfc, nterc2, xsml, xmax, sqeps }
    }
    fn eval(&self, x: f64) -> f64 {
        let mut terfc = 0.0f64;
        if x <= self.xsml {
            terfc = 2.0;
        } else if x <= self.xmax {
            let mut y = x.abs();
            if y <= 1.0 {
                if y < self.sqeps {
                    terfc = 1.0 - 2.0 * x / SQRTPI;
                }
                if y >= self.sqeps {
                    terfc = 1.0 - x * (1.0 + dcsevl(2.0 * x * x - 1.0, &ERFCS, self.nterf));
                }
            } else {
                y = y * y;
                if y <= 4.0 {
                    terfc = exp(-y) / x.abs() * (0.5 + dcsevl((8.0 / y - 5.0) / 3.0, &ERC2CS, self.nterc2));
                }
                if y > 4.0 {
                    terfc = exp(-y) / x.abs() * (0.5 + dcsevl(8.0 / y - 1.0, &ERFCCS, self.nterfc));
                }
                if x < 0.0 {
                    terfc = 2.0 - terfc;
                }
            }
        } else {
            terfc = 0.0;
        }
        terfc
    }
}

/// `TABERFC`
fn taberfc() -> Erfc {
    let t = Terfc::new();
    let mut tab = vec![0.0f64; 10004];
    let mut x = vec![0.0f64; 10004];
    for ix in -1..=10002i32 {
        let mut xx = ix as f64;
        xx = 1.0e-03 * xx;
        x[(ix + 1) as usize] = xx;
        tab[(ix + 1) as usize] = t.eval(xx) * exp(xx * xx);
    }
    let d = 1.0e-03f64;
    let ddd = d * d * d;
    let n = 10001usize;
    let (mut e1, mut e2, mut e3, mut e4) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for ix in 0..=10000usize {
        e1[ix] = -tab[ix] / (6.0 * ddd);
        e2[ix] = tab[ix + 1] / (2.0 * ddd);
        e3[ix] = -tab[ix + 2] / (2.0 * ddd);
        e4[ix] = tab[ix + 3] / (6.0 * ddd);
    }
    let (mut f0, mut f1, mut f2, mut f3) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for i in 0..=10000usize {
        f3[i] = e1[i] + e2[i] + e3[i] + e4[i];
        f2[i] = -d * (3.0 * e1[i] + 2.0 * e2[i] + e3[i]);
        f1[i] = (d * d) * (2.0 * e1[i] - e2[i] - 2.0 * e3[i] - e4[i]);
        f0[i] = 2.0 * d * d * d * e2[i];
    }
    let t = (0..=10000usize).map(|i| [f0[i], f1[i], f2[i], f3[i]]).collect();
    Erfc { t }
}

/// Process-wide cached `Erfc` table (constant across all SIGMA1 runs).
fn cached_erfc() -> Arc<Erfc> {
    static TABLE: std::sync::OnceLock<Arc<Erfc>> = std::sync::OnceLock::new();
    Arc::clone(TABLE.get_or_init(|| Arc::new(taberfc())))
}

/// A Fortran unformatted scratch file (records of reals).
#[derive(Default)]
struct Scratch {
    recs: Vec<Vec<f64>>,
    pos: usize,
}

impl Scratch {
    fn write(&mut self, a: &[f64], b: &[f64]) {
        self.recs.truncate(self.pos);
        let mut r = Vec::with_capacity(a.len() + b.len());
        r.extend_from_slice(a);
        r.extend_from_slice(b);
        self.recs.push(r);
        self.pos += 1;
    }
    fn read(&mut self, a: &mut [f64], b: &mut [f64]) {
        if self.pos >= self.recs.len() {
            crate::prustpro::endfio_sr::fatal("Fortran runtime error: End of file");
        }
        let r = &self.recs[self.pos];
        a.copy_from_slice(&r[..a.len()]);
        b.copy_from_slice(&r[a.len()..a.len() + b.len()]);
        self.pos += 1;
    }
    fn rewind(&mut self) {
        self.pos = 0;
    }
    fn endfile(&mut self) {
        self.recs.truncate(self.pos);
    }
}

/// All the COMMON blocks and SAVEd local values of SIGMA1.
pub struct Sigma1 {
    e: Endf,
    erfc: Arc<Erfc>,
    scr: Scratch,
    b: Vec<f64>,
    esave: Vec<f64>,
    xcsave: Vec<f64>,
    nbt: [i32; 101],
    int: [i32; 101],
    // /HOTS/
    alpha: f64,
    hotsy1: f64,
    hotsy2: f64,
    tempk: f64,
    tempef: f64,
    n2tapi: i32,
    n2tapo: i32,
    // /MATTOT/
    matin: i32,
    matout: i32,
    // /CONTAC/
    ovpi: f64,
    ovpi2: f64,
    atop: f64,
    // /EXTEND/
    dtmax: f64,
    mess: i32,
    // /THRESH/
    ethres: f64,
    emin: f64,
    // /INDEX/
    cold1: i32,
    cold2: i32,
    cold1p: i32,
    cold2p: i32,
    hot1: i32,
    hot2: i32,
    hot3: i32,
    hot3m1: i32,
    n2in: i32,
    n2tot: i32,
    n2scr: i32,
    // /PAGER/
    npage: i32,
    npt2: i32,
    npt3: i32,
    np1p1: i32,
    np2p1: i32,
    // /RESOLV/
    eulow: f64,
    euhigh: f64,
    ureval: i32,
    ureact: i32,
    unres1: i32,
    unres2: i32,
    il: i32,
    ih: i32,
    // /MAXTEMP/
    demaxc: f64,
    demaxh: f64,
    demaxlow: f64,
    demaxhi: f64,
    // /PARTIN/
    atwtp: f64,
    inpart: i32,
    // /OKERRT/, /ERRCOT/
    ener3t: [f64; 22],
    er3t: [f64; 22],
    kerr3t: i32,
    maxert: i32,
    erxc3t: f64,
    // /OKERR3/
    ener3c: [f64; 22],
    er3c: [f64; 22],
    kerr3c: i32,
    maxerc: i32,
    // /ERRCOM/ (not the /ERRORCOM/ of SETERROR: ERMINMAX stays 0)
    errxc3: f64,
    erminmax: f64,
    xclow: f64,
    // /HIGHESTE/
    ehighest: f64,
    emillion: f64,
    // /MATMF2COM/
    matmf2: i32,
    // /IWATCH/
    monitr: i32,
    makeplus: i32,
    myunres: i32,
    // /HOLFMT/
    fmthol: [u8; 4],
    prohol: [u8; 4],
    // /TEMPO/
    temp3: f64,
    iverse: i32,
    // /LISOCOM/
    liso: i32,
    // /WHATZA/
    iza: i32,
    // /LOGLOGE/
    eloglog: f64,
    // /FILLER/
    n2left: i32,
    toohi: i32,
    ithres: i32,
    load1: i32,
    load2: i32,
    // /SLIM/
    istart: i32,
    nothin: i32,
    ithin1: i32,
    ithin2: i32,
    ithin3: i32,
    mtend: i32,
    // /POINT1/
    ein1: f64,
    euse1: f64,
    // /READN2/
    n2read: i32,
    // /INDICE/
    loheat: i32,
    hiheat: i32,
    // /MATZA/
    modget: i32,
    nmatza: i32,
    matmin: [i32; 102],
    matmax: [i32; 102],
    // /IOSTATUS/
    istat1: i32,
    istat2: i32,
    // /NAMEX/
    namein: String,
    nameout: String,
    // /FILLXY/
    ein: Vec<f64>,
    xcin: Vec<f64>,
    // SAVEd locals
    f3_temp1: f64,
    fl: FillupSave,
    bn: BroadnSave,
    th: ThinitSave,
    er_miner3: i32,
    er_minerd: i32,
}

#[derive(Default)]
struct FillupSave {
    xckm1: f64,
    ekm1: f64,
    ipass: i32,
    imgood: i32,
    nfill: i32,
    ifill: i32,
    signt: f64,
    enext: f64,
    ax: f64,
    xculow: f64,
    xcuhi: f64,
}

#[derive(Clone, Copy, Default)]
struct BroadnSave {
    sigy: f64,
    xcihm1: f64,
    enext: f64,
    eihm1: f64,
    dsignt: f64,
}

#[derive(Default)]
struct ThinitSave {
    imused: i32,
    dsignt: f64,
    slpmax: f64,
    slpmin: f64,
}

impl Sigma1 {
    #[inline]
    fn g(&self, o: usize, i: i32) -> f64 {
        self.b[(PAD as isize + o as isize + i as isize - 1) as usize]
    }
    #[inline]
    fn s(&mut self, o: usize, i: i32, v: f64) {
        self.b[(PAD as isize + o as isize + i as isize - 1) as usize] = v;
    }

    fn new() -> Sigma1 {
        Sigma1 {
            e: Endf::new(b"SIGMA1  "),
            erfc: Arc::new(Erfc { t: vec![] }),
            scr: Scratch::default(),
            b: vec![0.0; 6 * MAXPAGT3 + 2 * PAD],
            esave: vec![0.0; MAXSAVE + 1],
            xcsave: vec![0.0; MAXSAVE + 1],
            nbt: [0; 101],
            int: [0; 101],
            alpha: 0.0,
            hotsy1: 0.0,
            hotsy2: 0.0,
            tempk: 0.0,
            tempef: 0.0,
            n2tapi: 0,
            n2tapo: 0,
            matin: 0,
            matout: 0,
            ovpi: 0.0,
            ovpi2: 0.0,
            atop: 0.0,
            dtmax: 0.0,
            mess: 0,
            ethres: 0.0,
            emin: 0.0,
            cold1: 0,
            cold2: 0,
            cold1p: 0,
            cold2p: 0,
            hot1: 0,
            hot2: 0,
            hot3: 0,
            hot3m1: 0,
            n2in: 0,
            n2tot: 0,
            n2scr: 0,
            npage: 0,
            npt2: 0,
            npt3: 0,
            np1p1: 0,
            np2p1: 0,
            eulow: 0.0,
            euhigh: 0.0,
            ureval: 0,
            ureact: 0,
            unres1: 0,
            unres2: 0,
            il: 0,
            ih: 0,
            demaxc: 0.0,
            demaxh: 0.0,
            demaxlow: 0.0,
            demaxhi: 0.0,
            atwtp: 0.0,
            inpart: 0,
            ener3t: [0.0; 22],
            er3t: [0.0; 22],
            kerr3t: 0,
            maxert: 0,
            erxc3t: 0.0,
            ener3c: [0.0; 22],
            er3c: [0.0; 22],
            kerr3c: 0,
            maxerc: 0,
            errxc3: 0.0,
            erminmax: 0.0,
            xclow: 0.0,
            ehighest: 0.0,
            emillion: 0.0,
            matmf2: 0,
            monitr: 0,
            makeplus: 0,
            myunres: 0,
            fmthol: *b"    ",
            prohol: *b"    ",
            temp3: 0.0,
            iverse: 0,
            liso: 0,
            iza: 0,
            eloglog: 0.0,
            n2left: 0,
            toohi: 0,
            ithres: 0,
            load1: 0,
            load2: 0,
            istart: 0,
            nothin: 0,
            ithin1: 0,
            ithin2: 0,
            ithin3: 0,
            mtend: 0,
            ein1: 0.0,
            euse1: 0.0,
            n2read: 0,
            loheat: 0,
            hiheat: 0,
            modget: 0,
            nmatza: 0,
            matmin: [0; 102],
            matmax: [0; 102],
            istat1: 0,
            istat2: 0,
            namein: String::new(),
            nameout: String::new(),
            ein: vec![0.0; 1003],
            xcin: vec![0.0; 1003],
            f3_temp1: 0.0,
            fl: FillupSave::default(),
            bn: BroadnSave::default(),
            th: ThinitSave::default(),
            er_miner3: 2,
            er_minerd: 2,
        }
    }
}

fn rule(n: usize) -> String {
    format!(" {}", "-".repeat(n))
}

/// The SIGMA1 program.
pub fn main() -> ! {
    let mut p = Box::new(Sigma1::new());
    crate::prustpro::endfio_sr::register(&mut p.e);
    p.run()
}

impl Sigma1 {
    fn run(&mut self) -> ! {
        let _pi = acos(-1.0);
        let pi = _pi;
        self.ehighest = 10.1e6;
        self.emillion = 1.0e6;
        self.e.timer();
        self.erfc = cached_erfc();
        self.fileio();
        let mut matnow = 0i32;
        self.hotsy1 = 8.0;
        self.hotsy2 = 1000.0;
        self.cold1 = 1;
        self.npage = MAXPAGE;
        self.npt2 = 2 * self.npage;
        self.npt3 = 3 * self.npage;
        self.np1p1 = self.npage + 1;
        self.np2p1 = self.npt2 + 1;
        self.emin = 1.0e-05;
        self.ethres = 1.0;
        self.atop = 5.0;
        self.ovpi = 1.0 / sqrt(pi);
        self.ovpi2 = 2.0 * self.ovpi;
        self.dtmax = 0.0;
        self.n2tapi = 0;
        self.n2tapo = 0;
        let mut t = L::new();
        t.s(" Doppler Broaden ENDF/B Cross Sections (SIGMA1 2026-1)").nl().s(&rule(79)).nl();
        self.e.both(&t);
        self.readin();
        self.demaxlow = espace(self.er3t[1]);
        self.demaxhi = espace(self.er3t[self.maxert as usize]);
        self.e.copyl();
        let mut t = L::new();
        t.s(&rule(79)).nl().s(" ENDF/B Tape Label").nl().s(&rule(79)).nl();
        t.s(" ").b(&self.e.card.clone()).i(self.e.mfield[0], 4).nl();
        t.s(&rule(79)).nl();
        t.s(" Projectile").x(4).s("    MAT  MT ENDF/B").x(5).s("Kelvin").x(5).s("Q-Value   Points   Points").nl();
        t.s("       Material").x(11).s(" Format").x(9).s("In").x(10).s("eV").s("       In").s("      Out").nl();
        t.s(&rule(79)).nl();
        self.e.both(&t);
        let mut lbl = 10;
        loop {
            match lbl {
                10 => {
                    self.nxtmat();
                    self.e.conto();
                    if self.e.h.mat == matnow {
                        lbl = 60;
                        continue;
                    }
                    if matnow > 0 {
                        let mut t = L::new();
                        if self.ureval > 0 {
                            let mut f1 = [b' '; 11];
                            let mut f2 = [b' '; 11];
                            out9(self.eulow, &mut f1);
                            out9(self.euhigh, &mut f2);
                            t.s(&rule(79))
                                .nl()
                                .s(" Unresolved ")
                                .b(&f1)
                                .s(" to")
                                .b(&f2)
                                .s(" eV")
                                .x(6)
                                .s("MAT Totals")
                                .i(self.matin, 9)
                                .i(self.matout, 9)
                                .nl()
                                .s(&rule(79))
                                .nl();
                        } else {
                            t.s(&rule(79))
                                .nl()
                                .s(" No Unresolved Region")
                                .x(25)
                                .s("MAT Totals")
                                .i(self.matin, 9)
                                .i(self.matout, 9)
                                .nl()
                                .s(&rule(79))
                                .nl();
                        }
                        self.e.both(&t);
                        self.e.timemat();
                        self.e.maxie3(1);
                        self.n2tapi += self.matin;
                        self.n2tapo += self.matout;
                    }
                    // 40
                    if self.e.h.mat <= 0 {
                        lbl = 130;
                        continue;
                    }
                    matnow = self.e.h.mat;
                    self.matin = 0;
                    self.matout = 0;
                    self.e.maxie0();
                    self.inpart = 1;
                    self.whatin();
                    self.ureval = 0;
                    self.eulow = -1000.0;
                    self.euhigh = -1000.0;
                    lbl = 60;
                }
                50 => {
                    self.e.conti();
                    self.e.conto();
                    if self.e.h.mat <= 0 {
                        lbl = 10;
                        continue;
                    }
                    lbl = 60;
                }
                60 => {
                    let h = self.e.h;
                    if h.mf < 1 {
                        lbl = 50;
                        continue;
                    }
                    if h.mf == 1 {
                        if h.mt != 451 {
                            lbl = 100;
                            continue;
                        }
                        self.file1();
                        lbl = 110;
                        continue;
                    }
                    if h.mf == 2 {
                        self.matmf2 = h.mat;
                        if h.mt != 151 {
                            lbl = 100;
                            continue;
                        }
                        if self.myunres != 0 {
                            lbl = 110;
                            continue;
                        }
                        self.file2();
                        lbl = 110;
                        continue;
                    }
                    if h.mf > 3 {
                        lbl = 120;
                        continue;
                    }
                    if self.matmf2 != h.mat {
                        let mut t = L::new();
                        t.s(" ").rep(7, "WARNING...").nl();
                        t.s(" CANNOT Doppler broaden without MF=2 Resonance Parameters").nl();
                        t.s(" Current MAT = ").i(h.mat, 5).s(" MAT of LAST MF=2 data read=").i(self.matmf2, 5).nl();
                        t.s(" EXECUTION TERMINATED - add MF=2 data and execute again.").nl();
                        t.s(" ").rep(7, "WARNING...").nl();
                        self.e.tty(&t);
                        self.e.lst(&t);
                        self.e.enderror_silent();
                    }
                    self.e.maxie1(h.mat, h.mf, h.mt);
                    self.file3();
                    lbl = 100;
                }
                100 => {
                    self.e.copys();
                    lbl = 50;
                }
                110 => {
                    self.e.copyf();
                    lbl = 50;
                }
                120 => {
                    self.e.copym();
                    lbl = 10;
                }
                _ => {
                    // 130
                    if matnow <= 0 {
                        let mut t = L::new();
                        t.s(" WARNING - No Data Found that Satisfied Retrieval Criteria.").nl();
                        t.x(12).s(" Therefore No Data was Broadened or Written to Output File.").nl();
                        t.s(&rule(79)).nl();
                        self.e.both(&t);
                        self.e.enderror();
                    }
                    let mut t = L::new();
                    t.s(&rule(79))
                        .nl()
                        .x(45)
                        .s("Tape Totals")
                        .i(self.n2tapi, 9)
                        .i(self.n2tapo, 9)
                        .nl()
                        .s(&rule(79))
                        .nl();
                    self.e.both(&t);
                    if self.dtmax > 0.0 {
                        let mut f1 = [b' '; 11];
                        out9(self.dtmax, &mut f1);
                        let mut t = L::new();
                        t.nl().nl().nl().s(" Extension").nl().s(&rule(9)).nl();
                        t.s(" Cross Section Extension Can be Avoided by").nl();
                        t.s(" Thinning Data or Doppler Broadening in Steps").nl();
                        t.s(" of Less than").b(&f1).s(" Kelvin").nl();
                        self.e.both(&t);
                    }
                    self.e.maxie4(1);
                    self.e.endit();
                }
            }
        }
    }

    /// `WHATIN`: the mass of the incident particle.
    fn whatin(&mut self) {
        let npart = [1, 1001, 1002, 1003, 2003, 2004];
        let atwtn = [1.00866491578f64, 1.00727646688, 2.01355321271, 3.01604926800, 3.01493223469, 4.00150617470];
        let protab: [&[u8; 4]; 6] = [b"n   ", b"p   ", b"d   ", b"t   ", b"He3 ", b"He4 "];
        for i in 0..6 {
            if self.inpart == npart[i] {
                self.atwtp = atwtn[i] / atwtn[0];
                self.prohol = *protab[i];
                return;
            }
        }
        let mut t = L::new();
        t.nl().nl().nl().s(" ERROR...Incident Particle ZA=").i(self.inpart, 6).s(" CANNOT be Doppler Broadened.").nl();
        t.s("         Correct DATA and RE-TRY.").nl().nl().nl().nl();
        self.e.tty(&t);
        self.e.lst(&t);
        self.e.enderror();
    }

    fn leader_set(&mut self, c: &Card) {
        let ld = &mut self.e.ld;
        ld.c1 = c.c1;
        ld.c2 = c.c2;
        ld.l1 = c.l1;
        ld.l2 = c.l2;
        ld.n1 = c.n1;
        ld.n2 = c.n2;
    }

    /// `FILE1`: MF=1/MT=451, with the program's comment lines added.
    fn file1(&mut self) {
        let fmttab: [&[u8; 4]; 3] = [b"4   ", b"5   ", b"6   "];
        let docs: [&str; 9] = [
            " ***************** Program SIGMA1 (VERSION 2026-1) ***********",
            " Data Doppler Broadened to12345678901 Kelvin                  ",
            " for All Data Greater than12345678901 barns in Absolute Value ",
            " Data Linearized to Within an Accuracy of12345678901 per-cent ",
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
        let c = self.e.cardi();
        self.leader_set(&c);
        self.iverse = 4;
        let lisox = self.e.ld.l2;
        let mut go20 = false;
        if self.e.ld.n1 > 0 && self.e.ld.n2 == 0 {
            go20 = true;
        }
        if !go20 {
            let n2x = self.e.ld.n2;
            let mut c = self.leader_card();
            self.e.cardo(&mut c);
            let c = self.e.cardi();
            self.leader_set(&c);
            self.iverse = 5;
            if n2x <= 0 {
                go20 = true;
            }
            if !go20 {
                let n1x = self.e.ld.n1;
                let mut c = self.leader_card();
                self.e.cardo(&mut c);
                let c = self.e.cardi();
                self.leader_set(&c);
                self.iverse = 6;
                self.liso = lisox;
                self.inpart = n1x / 10;
                if self.inpart <= 0 {
                    self.inpart = 0;
                }
                self.whatin();
                self.temp3 = self.e.ld.c1;
                if self.tempk >= self.e.ld.c1 {
                    self.e.ld.c1 = self.tempk;
                } else {
                    let mut f1 = [b' '; 11];
                    let mut f2 = [b' '; 11];
                    out9(self.temp3, &mut f1);
                    out9(self.tempk, &mut f2);
                    let mut t = L::new();
                    t.s(" ").rep(9, "ERROR===").s("ERROR==").nl();
                    t.s(" Input temperature from MF/MT=1/451......").b(&f1).s(" Kelvin").nl();
                    t.s(" Exceeds Requested Output Temperarure....").b(&f2).s(" Kelvin").nl();
                    t.s(" PLEASE correct data and re-run this code.").nl();
                    t.s(" ").rep(79, "=").nl().s(" EXECUTION TERMINATED").nl();
                    self.e.lst(&t);
                    self.e.tty(&t);
                    self.e.enderror();
                }
                if self.e.ld.c1 > 0.0 {
                    self.e.ld.l1 = 1;
                }
            }
        }
        // 20
        self.fmthol = *fmttab[(self.iverse - 4) as usize];
        let mut n1out = 0;
        let n1 = self.e.ld.n1;
        if self.maxert <= 1 {
            n1out = n1 + 4;
        }
        if self.maxert > 1 {
            n1out = n1 + 7 + self.maxert;
        }
        let mut c = self.leader_card();
        c.n1 = n1out;
        self.e.cardo(&mut c);
        for _ in 1..=n1 {
            self.e.copy1();
        }
        self.e.hollyo(&doc[0]);
        out9(self.tempk, &mut doc[1][26..37]);
        self.e.hollyo(&doc[1]);
        out9(self.xclow, &mut doc[2][26..37]);
        self.e.hollyo(&doc[2]);
        if self.maxert <= 1 {
            let percnt = 100.0 * self.er3t[1];
            out9(percnt, &mut doc[3][41..52]);
            self.e.hollyo(&doc[3]);
            return;
        }
        self.e.hollyo(&doc[4]);
        self.e.hollyo(&doc[5]);
        self.e.hollyo(&doc[6]);
        self.e.hollyo(&doc[7]);
        for i in 1..=self.maxert as usize {
            let percnt = 100.0 * self.er3t[i];
            out9(self.ener3t[i], &mut doc[8][1..12]);
            out9(percnt, &mut doc[8][13..24]);
            self.e.hollyo(&doc[8]);
        }
    }

    fn leader_card(&self) -> Card {
        self.e.ld
    }

    /// `FILE2`: copy MF=2/MT=151 and find the unresolved energy range.
    fn file2(&mut self) {
        let mut ibad = 0;
        let nis = self.e.h.n1;
        let mut erlow = 0.0f64;
        let mut erhigh = 0.0f64;
        'is: for _is in 1..=nis {
            let c = self.e.cardio();
            self.e.h.c1 = c.c1;
            self.e.h.c2 = c.c2;
            self.e.h.l1 = c.l1;
            let lfw = c.l2;
            let ner = c.n1;
            self.e.h.n2 = c.n2;
            for _jer in 1..=ner {
                let c = self.e.cardio();
                let el = c.c1;
                let eh = c.c2;
                let mut lru = c.l1;
                let lrf = c.l2;
                self.e.h.n1 = c.n1;
                self.e.h.n2 = c.n2;
                if lru > 3 {
                    lru -= 3;
                }
                if lru == 1 {
                    erlow = el;
                    erhigh = eh;
                    if nis <= 1 && ner <= 1 {
                        self.ureval = 0;
                        self.eulow = 0.0;
                        self.euhigh = 0.0;
                        let (a, b, cc, d) = (erlow, erhigh, self.eulow, self.euhigh);
                        self.e.list2(a, b, cc, d);
                        return;
                    }
                }
                if lru > 1 {
                    self.ureval = 1;
                    self.eulow = el;
                    self.euhigh = eh;
                    if nis <= 1 {
                        let (a, b, cc, d) = (erlow, erhigh, self.eulow, self.euhigh);
                        self.e.list2(a, b, cc, d);
                        return;
                    }
                }
                let nro = self.e.h.n1;
                if nro == 1 {
                    let c = self.e.cardio();
                    self.leader_set(&c);
                    let (n1, n2) = (c.n1, c.n2);
                    let mut i = 1;
                    while i <= n1 {
                        self.e.copy1();
                        i += 3;
                    }
                    let mut i = 1;
                    while i <= n2 {
                        self.e.copy1();
                        i += 3;
                    }
                }
                let mut lbl;
                if lru == 1 {
                    lbl = 60;
                } else if lru > 1 {
                    lbl = 10;
                } else {
                    let c = self.e.cardio();
                    self.header_set6(&c);
                    continue;
                }
                loop {
                    match lbl {
                        10 => {
                            if self.ureval <= 0 {
                                self.ureval = 1;
                                self.eulow = el;
                                self.euhigh = eh;
                                lbl = 60;
                                continue;
                            }
                            if (self.eulow - el).abs() <= 0.0001 * self.eulow.abs()
                                && (self.euhigh - eh).abs() <= 0.0001 * self.euhigh.abs()
                            {
                                lbl = 60;
                                continue;
                            }
                            if !((self.euhigh - eh).abs() > 0.0001 * self.euhigh.abs()) {
                                // (the test is EUHIGH-EL in the Fortran)
                            }
                            if (self.euhigh - el).abs() > 0.0001 * self.euhigh.abs() {
                                // 30
                                if (self.eulow - eh).abs() > 0.0001 * self.eulow.abs() {
                                    ibad = 1;
                                    lbl = 60;
                                    continue;
                                }
                                let mut t = L::new();
                                comb_msg(&mut t, el, eh, self.eulow, self.euhigh);
                                self.e.both(&t);
                                self.eulow = el;
                                lbl = 60;
                                continue;
                            }
                            let mut t = L::new();
                            comb_msg(&mut t, self.eulow, self.euhigh, el, eh);
                            self.e.both(&t);
                            self.euhigh = eh;
                            lbl = 60;
                        }
                        _ => {
                            // 60
                            if lru != 1 {
                                if lru != 2 {
                                    break 'is;
                                }
                                if lrf == 1 {
                                    // 180
                                    if lfw > 0 {
                                        // 200
                                        let c = self.e.cardio();
                                        self.header_set4(&c);
                                        let ne = c.n1;
                                        let nls = c.n2;
                                        let mut i = 1;
                                        while i <= ne {
                                            self.e.copy1();
                                            i += 6;
                                        }
                                        for _ in 1..=nls {
                                            let c = self.e.cardio();
                                            self.header_set5(&c);
                                            let njs = c.n1;
                                            for _ in 1..=njs {
                                                let c = self.e.cardio();
                                                self.header_set5(&c);
                                                let nep6 = c.n1;
                                                let mut k = 1;
                                                while k <= nep6 {
                                                    self.e.copy1();
                                                    k += 6;
                                                }
                                            }
                                        }
                                        break;
                                    }
                                    let c = self.e.cardio();
                                    self.header_set5(&c);
                                    let nls = c.n1;
                                    for _ in 1..=nls {
                                        let c = self.e.cardio();
                                        self.header_set4(&c);
                                        self.e.h.n1 = c.n1;
                                        let njs = c.n2;
                                        for _ in 1..=njs {
                                            self.e.copy1();
                                        }
                                    }
                                    break;
                                }
                                if lrf == 2 {
                                    // 240
                                    let c = self.e.cardio();
                                    self.header_set5(&c);
                                    let nls = c.n1;
                                    for _ in 1..=nls {
                                        let c = self.e.cardio();
                                        self.header_set5(&c);
                                        let njs = c.n1;
                                        for _ in 1..=njs {
                                            let c = self.e.cardio();
                                            self.header_set5(&c);
                                            let ne6p6 = c.n1;
                                            let mut k = 1;
                                            while k <= ne6p6 {
                                                self.e.copy1();
                                                k += 6;
                                            }
                                        }
                                    }
                                    break;
                                }
                                break 'is;
                            }
                            if lrf == 1 || lrf == 2 || lrf == 3 {
                                // 80
                                let c = self.e.cardio();
                                self.header_set5(&c);
                                let nls = c.n1;
                                for _ in 1..=nls {
                                    let c = self.e.cardio();
                                    self.header_set4(&c);
                                    let nrs = c.n2;
                                    let _nrs6 = c.n1;
                                    for _ in 1..=nrs {
                                        self.e.copy1();
                                    }
                                }
                                break;
                            }
                            if lrf == 4 {
                                // 110
                                let c = self.e.cardio();
                                self.header_set5(&c);
                                let nls = c.n1;
                                let c = self.e.cardio();
                                self.header_set5(&c);
                                let nx6 = c.n1;
                                let mut i = 1;
                                while i <= nx6 {
                                    self.e.copy1();
                                    i += 6;
                                }
                                for _ in 1..=nls {
                                    let c = self.e.cardio();
                                    self.header_set5(&c);
                                    let njs = c.n1;
                                    for _ in 1..=njs {
                                        let c = self.e.cardio();
                                        self.header_set4(&c);
                                        self.e.h.n1 = c.n1;
                                        let nlj = c.n2;
                                        for _ in 1..=nlj {
                                            self.e.copy1();
                                            self.e.copy1();
                                        }
                                    }
                                }
                                break;
                            }
                            if lrf == 7 {
                                // 160
                                let c = self.e.cardio();
                                self.leader_set(&c);
                                let njs = c.n1;
                                let c = self.e.cardio();
                                self.leader_set(&c);
                                let npp12 = c.n1;
                                let mut n = 1;
                                while n <= npp12 {
                                    self.e.copy1();
                                    n += 6;
                                }
                                for _ in 1..=njs {
                                    let c = self.e.cardio();
                                    self.leader_set(&c);
                                    let nch6 = c.n1;
                                    let mut n = 1;
                                    while n <= nch6 {
                                        self.e.copy1();
                                        n += 6;
                                    }
                                    let c = self.e.cardio();
                                    self.leader_set(&c);
                                    let nrs = c.n2;
                                    for _ in 1..=nrs {
                                        self.e.copy1();
                                    }
                                }
                                break 'is;
                            }
                            break 'is;
                        }
                    }
                }
            }
        }
        // 280
        if self.ureval > 0 {
            if !(self.eulow < self.euhigh) {
                self.ureval = 0;
                let mut t = L::new();
                unres_msg(&mut t, self.iza, self.e.h.mat, self.e.h.mt, &self.fmthol, false);
                self.e.both(&t);
                return;
            }
            if ibad > 0 {
                let mut t = L::new();
                unres_msg(&mut t, self.iza, self.e.h.mat, self.e.h.mt, &self.fmthol, true);
                self.e.lst(&t);
                self.e.tty(&t);
            }
        }
    }

    /// CARDIO(C1H,C2H,L1H,L2H,N1H,N2H): all of HEADER but MAT, MF, MT
    fn header_set6(&mut self, c: &Card) {
        let h = &mut self.e.h;
        h.c1 = c.c1;
        h.c2 = c.c2;
        h.l1 = c.l1;
        h.l2 = c.l2;
        h.n1 = c.n1;
        h.n2 = c.n2;
    }
    /// CARDIO(C1H,C2H,L1H,L2H,x,y)
    fn header_set4(&mut self, c: &Card) {
        let h = &mut self.e.h;
        h.c1 = c.c1;
        h.c2 = c.c2;
        h.l1 = c.l1;
        h.l2 = c.l2;
    }
    /// CARDIO(C1H,C2H,L1H,L2H,x,N2H)
    fn header_set5(&mut self, c: &Card) {
        self.header_set4(c);
        self.e.h.n2 = c.n2;
    }

    /// `FILE3`: broaden one MF=3 section.
    fn file3(&mut self) {
        let boltzm = 8.617385e-05f64;
        self.demaxc = self.demaxlow;
        self.demaxh = self.demaxlow;
        let c = self.e.cardi();
        self.leader_set(&c);
        let n1 = self.e.ld.n1;
        let n2 = self.e.ld.n2;
        let (mut nbt, mut int) = (self.nbt, self.int);
        self.e.terpi(&mut nbt[1..], &mut int[1..], n1);
        self.nbt = nbt;
        self.int = int;
        let (nbt, int) = (self.nbt, self.int);
        self.e.terptest(&nbt[1..], &int[1..], n1, n2, 3);
        self.mess = 1;
        self.toohi = -1;
        self.n2read = n2;
        let mth = self.e.h.mt;
        if mth >= 251 && mth <= 253 {
            self.toohi = 1;
        }
        if self.iverse == 6 {
            self.tempef = self.tempk - self.temp3;
        } else if self.e.ld.l2 > 0 {
            self.temp3 = self.f3_temp1;
            self.tempef = self.tempk - self.temp3;
        } else {
            self.temp3 = self.e.ld.c1;
            if mth == 1 {
                self.f3_temp1 = self.temp3;
            }
            self.tempef = self.tempk - self.temp3;
            if self.tempef > 0.0 && self.toohi < 0 {
                self.e.ld.c1 = self.tempk;
            }
        }
        // 30
        if self.tempk < self.temp3 {
            let mut zabcd = [b' '; 12];
            zaholm(self.iza, self.liso, &mut zabcd);
            let mut f1 = [b' '; 11];
            let mut f2 = [b' '; 11];
            out9(self.temp3, &mut f1);
            out9(self.tempk, &mut f2);
            let mut t = L::new();
            t.s(" ")
                .a(&self.prohol, 4)
                .b(&zabcd)
                .i(self.e.h.mat, 5)
                .i(self.e.h.mt, 4)
                .x(2)
                .a(&self.fmthol, 2)
                .x(3)
                .b(&f1)
                .nl();
            t.s(" ").rep(9, "ERROR===").s("ERROR==").nl();
            t.s(" Input temperature.......................").b(&f1).s(" Kelvin").nl();
            t.s(" Exceeds Requested Output Temperarure....").b(&f2).s(" Kelvin").nl();
            t.s(" PLEASE correct data and re-run this code.").nl();
            t.s(" ").rep(79, "=").nl().s(" EXECUTION TERMINATED").nl();
            self.e.lst(&t);
            self.e.tty(&t);
            self.e.enderror();
        }
        if !(self.tempef > 0.0) {
            self.toohi = 1;
        } else {
            let awr = self.e.h.c2;
            if awr <= 0.0 {
                let h = self.e.h;
                let mut t = L::new();
                t.s(" ").rep(79, "=").nl();
                t.s(" MAT/MF/MT=")
                    .i(h.mat, 5)
                    .i(h.mf, 3)
                    .i(h.mt, 4)
                    .s(" AWR=")
                    .d1p(awr, 11, 4)
                    .s(" (Must be Positive.")
                    .nl();
                t.s(" Execution Terminated").nl().s(" ").rep(79, "=").nl();
                self.e.both(&t);
                self.e.enderror();
            }
            self.alpha = (awr / self.atwtp) / (boltzm * self.tempef);
            if mth <= 2 {
                self.eloglog = 0.0;
            } else {
                self.eloglog = 1.0 * (self.atwtp / awr);
            }
        }
        // 70
        self.istart = 1;
        self.n2in = n2;
        self.n2left = n2;
        self.hot1 = 1;
        self.hot2 = self.npt2;
        self.mtend = 0;
        self.ithin1 = 1;
        self.ithin2 = 2;
        self.ithin3 = 2;
        self.n2scr = 0;
        self.e.elast = 0.0;
        self.ureact = self.ureval;
        self.unres1 = 10000000;
        self.unres2 = 10000000;
        self.il = 0;
        self.ih = 0;
        if self.ureact > 0 && mth != 1 && mth != 2 && mth != 18 && mth != 19 && mth != 102 {
            self.ureact = 0;
        }
        loop {
            // 80
            self.fillup();
            if self.toohi > 0 {
                if self.mtend != 0 {
                    break;
                }
                self.thinit();
                self.hot1 = self.np1p1;
                continue;
            }
            // 90
            self.cold1p = self.cold1;
            self.cold2p = self.cold2;
            if self.hot1 <= self.unres1 && self.unres1 <= self.cold2 {
                self.cold2p = self.unres1;
            }
            if self.hot1 >= self.unres2 && self.unres2 > 0 {
                self.cold1p = self.unres2;
            }
            self.broadn();
            if self.mtend != 0 {
                break;
            }
            let mut kk = 0;
            for k in self.np1p1..=self.cold2 {
                kk += 1;
                let v = self.g(EC, k);
                self.s(EC, kk, v);
                let v = self.g(YC, k);
                self.s(YC, kk, v);
                let v = self.g(XCC, k);
                self.s(XCC, kk, v);
                let v = self.g(DC, k);
                self.s(DC, kk, v);
            }
            self.hot1 = self.np1p1;
            if self.ureact <= 0 {
                continue;
            }
            self.unres1 -= self.npage;
            self.unres2 -= self.npage;
        }
        // 110
        self.mtend = 1;
        self.thinit();
        self.copout();
    }

    /// `FILLUP`: read the cold data into the cold pages.
    fn fillup(&mut self) {
        let ethermal = 2.53e-02f64;
        let mut k;
        if self.hot1 <= 1 {
            self.fl.ipass = 0;
            self.fl.imgood = 0;
            self.fl.nfill = 1002;
            self.fl.ifill = self.fl.nfill + 1;
            self.load1 = 1;
            self.load2 = self.npt3;
            self.fl.signt = 1.0;
            self.hot3 = 0;
            self.hot3m1 = -1;
        } else {
            self.load1 = self.np2p1;
        }
        k = self.load1;
        let mut ipath = 0;
        let mut lbl = 30;
        loop {
            match lbl {
                30 => {
                    if self.fl.ifill <= self.fl.nfill {
                        lbl = 50;
                        continue;
                    }
                    if self.n2left <= self.fl.nfill {
                        if self.n2left <= 0 {
                            // 310
                            self.load2 = k - 1;
                            self.hot2 = self.load2;
                            self.mtend = -1;
                            break;
                        }
                        self.fl.nfill = self.n2left;
                    }
                    // 40
                    self.n2left -= self.fl.nfill;
                    let nfill = self.fl.nfill;
                    let (mut ein, mut xcin) = (std::mem::take(&mut self.ein), std::mem::take(&mut self.xcin));
                    self.e.pointi(&mut ein[1..], &mut xcin[1..], nfill);
                    self.ein = ein;
                    self.xcin = xcin;
                    let (a, b) = (self.ein[nfill as usize], self.xcin[nfill as usize]);
                    self.e.maxie2(a, b);
                    if self.fl.imgood <= 0 {
                        for kk in 1..=nfill as usize {
                            if self.xcin[kk] > 0.0 {
                                self.fl.imgood = 1;
                            }
                        }
                    }
                    if self.makeplus == 1 {
                        for kp in 1..=nfill as usize {
                            if self.xcin[kp] < 0.0 {
                                self.xcin[kp] = 0.0;
                            }
                        }
                    }
                    self.fl.ifill = 1;
                    if self.fl.ipass == 0 {
                        self.fl.ipass = 1;
                        self.ein1 = self.ein[1];
                    }
                    lbl = 50;
                }
                50 => {
                    if self.toohi == 0 {
                        lbl = 150;
                        continue;
                    }
                    if self.toohi > 0 {
                        lbl = 90;
                        continue;
                    }
                    let mut go70 = false;
                    if self.n2left <= 0 && self.fl.imgood <= 0 {
                        self.fl.ifill = 1;
                        go70 = true;
                    }
                    if !go70 {
                        let nfill = self.fl.nfill;
                        let mut found = false;
                        let mut ifl = 1;
                        while ifl <= nfill {
                            if self.xcin[ifl as usize].abs() > 0.0 {
                                found = true;
                                break;
                            }
                            ifl += 1;
                        }
                        if !found {
                            self.fl.ifill = nfill + 1;
                            lbl = 30;
                            continue;
                        }
                        self.fl.ifill = ifl;
                    }
                    // 70
                    self.fl.ifill -= 1;
                    if self.fl.ifill <= 0 {
                        self.fl.ifill = 1;
                    }
                    let ifl = self.fl.ifill as usize;
                    self.fl.ax = self.alpha * self.ein[ifl];
                    self.toohi = 1;
                    self.ithres = 0;
                    let go80 = if self.n2left <= 0 && self.fl.imgood <= 0 {
                        true
                    } else if self.ein[ifl] > self.ehighest {
                        true
                    } else {
                        !(self.fl.ax < self.emillion || self.n2read >= 1000)
                    };
                    if go80 {
                        self.ureact = 0;
                        self.mess = 3;
                        lbl = 90;
                        continue;
                    }
                    // 100
                    self.toohi = 0;
                    if self.xcin[ifl] < 0.0 {
                        self.fl.signt = -1.0;
                    }
                    let mut go120 = false;
                    if self.ein[ifl] <= self.ethres {
                        go120 = true;
                    } else if self.ureact > 0 && self.ein[ifl] >= self.eulow {
                        go120 = true;
                    }
                    if go120 {
                        lbl = 120;
                        continue;
                    }
                    // 110
                    self.ithres = 1;
                    let v = sqrt(self.fl.ax) - self.atop;
                    self.fl.enext = v * v / self.alpha;
                    if self.fl.enext < self.ethres || v <= 0.0 {
                        self.fl.enext = self.emin;
                    }
                    let en = self.fl.enext;
                    self.s(EC, k, en);
                    let arg = self.alpha * self.g(EC, k);
                    self.s(YC, k, sqrt(arg));
                    self.s(XCC, k, 0.0);
                    if k == self.load1 {
                        self.euse1 = self.g(EC, k);
                    }
                    k += 1;
                    if self.xcin[ifl] == 0.0 {
                        lbl = 120;
                        continue;
                    }
                    let v = self.ein[ifl];
                    self.s(EC, k, v);
                    let arg = self.alpha * self.g(EC, k);
                    self.s(YC, k, sqrt(arg));
                    self.s(XCC, k, 0.0);
                    if k == self.load1 {
                        self.euse1 = self.g(EC, k);
                    }
                    lbl = 130;
                }
                90 => {
                    self.hot3m1 = self.hot3;
                    self.hot3 += 1;
                    let ifl = self.fl.ifill as usize;
                    let (a, b) = (self.ein[ifl], self.xcin[ifl]);
                    let h3 = self.hot3;
                    self.s(EH, h3, a);
                    self.s(XCH, h3, b);
                    self.fl.ifill += 1;
                    lbl = 300;
                }
                120 => {
                    let ifl = self.fl.ifill as usize;
                    let (a, b) = (self.ein[ifl], self.xcin[ifl]);
                    self.s(EC, k, a);
                    self.s(XCC, k, b);
                    let arg = self.alpha * self.g(EC, k);
                    self.s(YC, k, sqrt(arg));
                    self.fl.ifill += 1;
                    if k == self.load1 {
                        self.euse1 = self.g(EC, k);
                    }
                    lbl = 130;
                }
                130 => {
                    if self.ureact <= 0 {
                        lbl = 270;
                        continue;
                    }
                    if !(self.g(EC, self.load1) < self.euhigh) {
                        self.ureact = 0;
                        lbl = 270;
                        continue;
                    }
                    if self.g(EC, self.load1) < self.eulow {
                        lbl = 270;
                        continue;
                    }
                    self.il = 2;
                    self.unres1 = 1;
                    lbl = 270;
                }
                150 => {
                    let ifl = self.fl.ifill as usize;
                    let ein_i = self.ein[ifl];
                    let xcin_i = self.xcin[ifl];
                    // the unresolved range boundaries
                    if self.ureact > 0 && !(ein_i < self.eulow) {
                        if !(ein_i > self.eulow) {
                            if self.il == 0 {
                                self.unres1 = k;
                            }
                            ipath = 1;
                            self.fl.xculow = xcin_i;
                            // 180
                            self.s(EC, k, self.eulow);
                            self.s(XCC, k, self.fl.xculow);
                            let arg = self.alpha * self.g(EC, k);
                            self.s(YC, k, sqrt(arg));
                            self.il += 1;
                            lbl = 260;
                            continue;
                        }
                        // 160
                        if self.il == 1 || self.il < 1 {
                            if self.il < 1 {
                                self.unres1 = k;
                                self.fl.xculow = ((ein_i - self.eulow) * self.fl.xckm1
                                    + (self.eulow - self.fl.ekm1) * xcin_i)
                                    / (ein_i - self.fl.ekm1);
                            }
                            // 170
                            ipath = 0;
                            self.s(EC, k, self.eulow);
                            self.s(XCC, k, self.fl.xculow);
                            let arg = self.alpha * self.g(EC, k);
                            self.s(YC, k, sqrt(arg));
                            self.il += 1;
                            lbl = 260;
                            continue;
                        }
                        // 190
                        if ein_i < self.euhigh {
                            lbl = 240;
                            continue;
                        }
                        if !(ein_i > self.euhigh) {
                            self.fl.xcuhi = xcin_i;
                            ipath = 1;
                            // 220
                            self.s(EC, k, self.euhigh);
                            self.s(XCC, k, self.fl.xcuhi);
                            let arg = self.alpha * self.g(EC, k);
                            self.s(YC, k, sqrt(arg));
                            self.unres2 = k;
                            self.ih += 1;
                            lbl = 260;
                            continue;
                        }
                        // 200
                        if self.ih == 1 || self.ih < 1 {
                            if self.ih < 1 {
                                self.fl.xcuhi = ((ein_i - self.euhigh) * self.fl.xckm1
                                    + (self.euhigh - self.fl.ekm1) * xcin_i)
                                    / (ein_i - self.fl.ekm1);
                            }
                            // 210
                            ipath = 0;
                            self.s(EC, k, self.euhigh);
                            self.s(XCC, k, self.fl.xcuhi);
                            let arg = self.alpha * self.g(EC, k);
                            self.s(YC, k, sqrt(arg));
                            self.unres2 = k;
                            self.ih += 1;
                            lbl = 260;
                            continue;
                        }
                        // ih > 1: 230
                    }
                    // 230
                    if !(self.fl.signt * xcin_i >= 0.0) {
                        self.fl.signt = -self.fl.signt;
                        if self.fl.xckm1 != 0.0 {
                            ipath = 0;
                            self.s(XCC, k, 0.0);
                            let mut ek = (xcin_i * self.fl.ekm1 - self.fl.xckm1 * ein_i) / (xcin_i - self.fl.xckm1);
                            if ek < self.fl.ekm1 {
                                ek = self.fl.ekm1;
                            }
                            if ek > ein_i {
                                ek = ein_i;
                            }
                            self.s(EC, k, ek);
                            let arg = self.alpha * self.g(EC, k);
                            self.s(YC, k, sqrt(arg));
                            lbl = 260;
                            continue;
                        }
                    }
                    lbl = 240;
                }
                240 => {
                    let ifl = self.fl.ifill as usize;
                    let ein_i = self.ein[ifl];
                    let xcin_i = self.xcin[ifl];
                    if ein_i <= self.fl.enext {
                        // 250
                        ipath = 1;
                        self.s(EC, k, ein_i);
                        self.s(XCC, k, xcin_i);
                        let arg = self.alpha * self.g(EC, k);
                        self.s(YC, k, sqrt(arg));
                        lbl = 260;
                        continue;
                    }
                    ipath = 0;
                    let mut ek = self.fl.enext;
                    if ek < self.fl.ekm1 {
                        ek = self.fl.ekm1;
                    }
                    if ek > ein_i {
                        ek = ein_i;
                    }
                    self.s(EC, k, ek);
                    let mut iterp = 2;
                    if self.fl.enext < self.eloglog && xcin_i > 0.0 && self.fl.xckm1 > 0.0 {
                        iterp = 5;
                    }
                    let v = terpit(self.fl.enext, ein_i, self.fl.ekm1, xcin_i, self.fl.xckm1, iterp);
                    self.s(XCC, k, v);
                    let arg = self.alpha * self.g(EC, k);
                    self.s(YC, k, sqrt(arg));
                    lbl = 260;
                }
                260 => {
                    self.fl.ifill += ipath;
                    lbl = 270;
                }
                270 => {
                    if k > 1 {
                        let dx = self.g(YC, k) - self.g(YC, k - 1);
                        let dscold = self.g(XCC, k) - self.g(XCC, k - 1);
                        if dx == 0.0 {
                            self.s(DC, k - 1, 0.0);
                        } else {
                            let v = dscold / (dx * (self.g(YC, k) + self.g(YC, k - 1)));
                            self.s(DC, k - 1, v);
                        }
                    }
                    // 290
                    self.fl.ekm1 = self.g(EC, k);
                    self.fl.xckm1 = self.g(XCC, k);
                    lbl = 300;
                }
                _ => {
                    // 300
                    self.fl.enext = self.demaxc * self.g(EC, k);
                    if self.fl.ekm1 >= 1.0 {
                        self.demaxc = self.demaxhi;
                    }
                    if self.g(EC, k) < ethermal && self.fl.enext > ethermal {
                        self.fl.enext = ethermal;
                    }
                    k += 1;
                    if k <= self.load2 {
                        lbl = 30;
                        continue;
                    }
                    if self.n2left <= 0 && self.fl.ifill > self.fl.nfill {
                        // 320
                        self.hot2 = self.load2;
                        self.mtend = -1;
                    }
                    break;
                }
            }
        }
        // 330
        self.cold2 = self.load2;
        if self.cold2 > 0 {
            let c2 = self.cold2;
            self.s(DC, c2, 0.0);
        }
    }

    fn kern(&self) -> Kern<'_> {
        let a = PAD + YC;
        let b = PAD + XCC;
        let c = PAD + DC;
        Kern {
            yc: &self.b[a..a + MAXPAGT3 + 1],
            xcc: &self.b[b..b + MAXPAGT3 + 1],
            dc: &self.b[c..c + MAXPAGT3 + 1],
            erfc: &self.erfc,
            hiheat: self.hiheat,
            loheat: self.loheat,
            cold1p: self.cold1p,
            ovpi: self.ovpi,
            ovpi2: self.ovpi2,
            atop: self.atop,
            hotsy1: self.hotsy1,
            hotsy2: self.hotsy2,
            #[cfg(target_arch = "x86_64")]
            avx2: crate::simd2::has_f4(),
        }
    }

    fn broad(&mut self, y: f64, sigy: f64, heatm1: i32, heatm2: i32) -> f64 {
        self.kern().broad(y, sigy, heatm1, heatm2)
    }

    /// Values of BROAD for `broadn` on the cold points `lo..=hi`, computed in
    /// parallel. `broadn` selects each hot point from the one before, so a
    /// worker cannot know where a block of points starts exactly. A first
    /// walk, without BROAD, gives a start that is right or nearly right, and
    /// from it the walk of the worker comes to the points of `broadn` after
    /// a few steps. `broadn` uses a value only if its arguments are exactly
    /// the same, and computes the others itself.
    fn broad_ahead(&self, lo: i32, hi: i32) -> Ahead {
        let nthr = crate::prefetch::threads();
        if nthr <= 1 || hi < lo || (hi - lo + 1) < 64 {
            return Ahead::default();
        }
        let hot3 = self.hot3;
        let mut w = Walk {
            bn: self.bn,
            demaxh: self.demaxh,
            enext2: 0.0,
            hotend: 0,
            nlow: if lo > 1 { lo - 1 } else { lo },
            eh: if hot3 > 0 { self.g(EH, hot3) } else { 0.0 },
            xch: if hot3 > 0 { Last::Value(self.g(XCH, hot3)) } else { Last::Value(0.0) },
            count: 0,
        };
        // the start of each block: every BLOCK hot points
        const BLOCK: usize = 256;
        let mut blocks: Vec<(i32, Walk)> = Vec::new();
        for iheat in lo..=hi {
            if w.count >= blocks.len() * BLOCK {
                blocks.push((iheat, w));
            }
            self.walk(&mut w, iheat, hi, None);
        }
        if w.count < 64 {
            return Ahead::default();
        }
        let kern = self.kern();
        in_parallel(nthr, blocks.len(), |b, out| {
            let (first, mut w) = blocks[b];
            let end = blocks.get(b + 1).map_or(hi + 1, |n| n.0);
            for iheat in first..end {
                self.walk(&mut w, iheat, hi, Some((&kern, &mut *out)));
            }
        })
        .into_iter()
        .collect()
    }

    /// The statements of `broadn` for the cold point `iheat` that select the
    /// hot points. With `run` it calls BROAD for them and for the midpoints,
    /// as `broadn` does; without, it assumes that one midpoint is sufficient.
    fn walk(&self, w: &mut Walk, iheat: i32, hi: i32, mut run: Option<(&Kern, &mut Vec<(BroadKey, f64)>)>) {
        let e1mev = 1.0e6f64;
        let ethermal = 2.53e-2f64;
        let iheatm = iheat - 1;
        let eih = self.g(EC, iheat);
        let xcih = self.g(XCC, iheat);
        let next = |w: &mut Walk| {
            w.bn.enext = w.demaxh * w.eh;
            if w.eh >= 1.0 {
                w.demaxh = self.demaxhi;
            }
            if w.eh < ethermal && w.bn.enext > ethermal {
                w.bn.enext = ethermal;
            }
        };
        // labels 70 (true) and 100 (false) for a point that is not the end
        let mut select = true;
        let mut point = None;
        if eih >= self.ehighest {
            (w.eh, w.xch) = (eih, Last::Value(xcih));
            w.hotend = 0;
            w.nlow = iheat;
            w.bn.sigy = xcih;
            next(w);
            select = false;
        } else if iheat == self.cold1p {
            w.bn.dsignt = if self.g(DC, iheat) < 0.0 { -1.0 } else { 1.0 };
            w.hotend = 1;
            point = Some(100);
        } else if iheat >= hi || iheat >= self.cold2p {
            point = Some(100);
        } else if w.bn.dsignt * self.g(DC, iheatm) < 0.0 {
            w.bn.dsignt = -w.bn.dsignt;
            if w.bn.eihm1 <= w.eh {
                select = false;
            } else {
                point = Some(90);
            }
        }
        // (`select` does not change: the loop ends with a `break`)
        #[allow(clippy::while_immutable_condition)]
        while select {
            let kind = point.take().or_else(|| {
                // 70
                let sigy = w.bn.sigy;
                if w.eh >= eih {
                    None
                } else if eih >= e1mev || xcih <= 0.0 {
                    Some(100)
                } else if eih > w.bn.enext {
                    Some(110)
                } else if !(xcih <= 1.5 * sigy && sigy <= 1.5 * xcih) || eih > w.enext2 || (iheat - w.nlow) >= 10 {
                    Some(100)
                } else {
                    None
                }
            });
            let Some(kind) = kind else { break };
            let (eh, y, h1, h2);
            match kind {
                90 => {
                    (eh, y, h1, h2) = (w.bn.eihm1, self.g(YC, iheatm), iheatm, iheatm);
                    w.bn.sigy = w.bn.xcihm1;
                }
                100 => {
                    (eh, y, h1, h2) = (eih, self.g(YC, iheat), iheat, iheat);
                    w.bn.sigy = xcih;
                }
                _ => {
                    let (en, bn) = (w.bn.enext, w.bn);
                    (eh, y, h1, h2) = (en, sqrt(self.alpha * en), iheat, iheatm);
                    w.bn.sigy = ((eih - en) * bn.xcihm1 + (en - bn.eihm1) * xcih) / (eih - bn.eihm1);
                }
            }
            w.count += 1;
            // 120
            let key: BroadKey = (y.to_bits(), w.bn.sigy.to_bits(), h1, h2);
            let mut heatm1 = h1;
            let before = (w.eh, w.xch);
            (w.eh, w.xch) = (eh, Last::Key(key));
            if let Some((kern, out)) = run.as_mut() {
                let v = kern.broad_key(key);
                out.push((key, v));
                w.xch = Last::Value(v);
                if w.hotend == 0 {
                    let v0 = match before.1 {
                        Last::Value(v) => v,
                        Last::Key(k) => kern.broad_key(k),
                    };
                    if let Some(h) = self.midpoints(kern, (before.0, v0), (eh, v), w.nlow, iheat, out) {
                        heatm1 = h;
                    }
                }
            } else if w.hotend == 0 {
                if let Some((_, k)) = self.midpoint(before.0, eh, w.nlow, iheat) {
                    heatm1 = k.2;
                }
            }
            if w.hotend == 0 {
                // 270
                w.nlow = heatm1;
                w.enext2 = sqrt(self.alpha * w.eh) + self.atop;
                w.enext2 = w.enext2 * w.enext2 / self.alpha;
                next(w);
                if kind != 100 {
                    continue;
                }
            }
            // 280
            w.hotend = 0;
            w.nlow = iheat;
            w.bn.sigy = xcih;
            next(w);
            break;
        }
        // 290
        w.bn.eihm1 = eih;
        w.bn.xcihm1 = xcih;
    }

    /// The midpoint of the energies `a` and `b` (labels 160 to 220 of
    /// `broadn`): EMID and the arguments of BROAD. None if there is no
    /// energy of 10 digits between them.
    fn midpoint(&self, a: f64, b: f64, nlow: i32, iheat: i32) -> Option<(f64, BroadKey)> {
        if b <= a {
            return None;
        }
        let mut emid = 5.0e-1 * (b + a);
        incore10(&mut emid);
        if emid <= a || emid >= b {
            return None;
        }
        let ymid = sqrt(self.alpha * emid);
        let mut n = nlow;
        while n <= iheat && !(ymid <= self.g(YC, n)) {
            n += 1;
        }
        if n > iheat || ymid == self.g(YC, n) {
            let n = n.min(iheat);
            return Some((emid, (ymid.to_bits(), self.g(XCC, n).to_bits(), n, n)));
        }
        let wt1 = (self.g(EC, n) - emid) / (self.g(EC, n) - self.g(EC, n - 1));
        let wt2 = 1.0 - wt1;
        let sigmid = wt1 * self.g(XCC, n - 1) + wt2 * self.g(XCC, n);
        Some((emid, (ymid.to_bits(), sigmid.to_bits(), n, n - 1)))
    }

    /// Labels 160 to 260 of `broadn`: BROAD for the midpoints between the
    /// hot points `a` and `b`. Gives HEATM1 of the last one, if any.
    fn midpoints(
        &self,
        kern: &Kern,
        mut a: (f64, f64),
        mut b: (f64, f64),
        nlow: i32,
        iheat: i32,
        out: &mut Vec<(BroadKey, f64)>,
    ) -> Option<i32> {
        let mut last = None;
        let mut errxc3 = self.errxc3;
        let mut save: Vec<(f64, f64)> = Vec::new();
        loop {
            // 160
            let mut split = None;
            let small = b.1.abs() < self.xclow && a.1.abs() < self.xclow;
            if !small {
                if let Some((emid, key)) = self.midpoint(a.0, b.0, nlow, iheat) {
                    let x = kern.broad_key(key);
                    out.push((key, x));
                    last = Some(key.2);
                    // 230
                    let (x3, x3m1) = (b.1, a.1);
                    let good = if x < 0.0 || x.abs() <= self.xclow {
                        true
                    } else if x3 > 0.0 && x3m1 > 0.0 && (x3m1 > 1.1 * x3 || x3 > 1.1 * x3m1) {
                        false
                    } else {
                        let wt1 = (b.0 - emid) / (b.0 - a.0);
                        let wt2 = 1.0 - wt1;
                        let xclin = wt1 * x3m1 + wt2 * x3;
                        if self.kerr3c != 0 {
                            errxc3 = errok(emid, &self.ener3c, &self.er3c, self.maxerc, 2).0;
                        }
                        let turn = (x < x3 && x < x3m1) || (x > x3 && x > x3m1);
                        (x - xclin).abs() <= ((if turn { self.erminmax } else { errxc3 }) * x).abs()
                    };
                    if !good {
                        split = Some((emid, x));
                    }
                }
            }
            if let Some(m) = split {
                save.push(b);
                b = m;
                continue;
            }
            // 260
            a = b;
            match save.pop() {
                Some(p) => b = p,
                None => return last,
            }
        }
    }

    /// `BROADN`: broaden the points of the current page.
    fn broadn(&mut self) {
        let e1mev = 1.0e6f64;
        let half = 5.0e-1f64;
        let ethermal = 2.53e-2f64;
        let mut enext2 = 0.0f64;
        if self.hot1 != self.cold1 {
            let mut dx = self.g(YC, self.np1p1) - self.g(YC, 1);
            if dx < self.atop {
                dx = dx / self.atop;
                let dtmax2 = self.tempef * dx * dx;
                if self.dtmax <= 0.0 || dtmax2 < self.dtmax {
                    self.dtmax = dtmax2;
                }
                self.mess = 2;
            }
        }
        if self.hot2 != self.cold2 {
            let mut dx = self.g(YC, self.npt3) - self.g(YC, self.npt2);
            if !(dx > self.atop) {
                dx = dx / self.atop;
                let dtmax2 = self.tempef * dx * dx;
                if self.dtmax <= 0.0 || dtmax2 < self.dtmax {
                    self.dtmax = dtmax2;
                }
                self.mess = 2;
            }
        }
        let mut hotend = 0;
        let mut nlow = self.hot1;
        if nlow > 1 {
            nlow -= 1;
        }
        self.loheat = self.cold1p + 1;
        self.hiheat = self.cold2p - 1;
        let (hot1, hot2) = (self.hot1, self.hot2);
        let mut ahead = if hot1 <= self.unres1 {
            self.broad_ahead(hot1, hot2.min(self.unres1))
        } else if hot1 > self.unres2 {
            self.broad_ahead(hot1, hot2)
        } else {
            Ahead::default()
        };
        let mut y = 0.0f64;
        let mut heatm1 = 0i32;
        let mut heatm2 = 0i32;
        let mut nhigh = 0i32;
        let mut isave: usize = 0;
        let mut emid = 0.0f64;
        let mut xcmid = 0.0f64;
        for iheat in hot1..=hot2 {
            crate::cancel::check();
            let iheatm = iheat - 1;
            let eih = self.g(EC, iheat);
            let xcih = self.g(XCC, iheat);
            let mut lbl;
            if eih >= self.ehighest {
                lbl = 30;
            } else if iheat <= self.unres1 {
                lbl = 50;
            } else if iheat == self.unres2 {
                lbl = 40;
            } else if iheat > self.unres2 {
                lbl = 50;
            } else {
                lbl = 30;
            }
            loop {
                match lbl {
                    30 => {
                        self.hot3m1 = self.hot3;
                        self.hot3 += 1;
                        let h3 = self.hot3;
                        self.s(EH, h3, eih);
                        self.s(XCH, h3, xcih);
                        if self.hot3 > self.npt2 {
                            self.thinit();
                        }
                        lbl = 280;
                    }
                    40 => {
                        self.cold1p = self.unres2;
                        self.cold2p = self.cold2;
                        self.loheat = self.cold1p + 1;
                        self.hiheat = self.cold2p - 1;
                        ahead = self.broad_ahead(self.unres2, hot2);
                        lbl = 50;
                    }
                    50 => {
                        if iheat != self.cold1p {
                            lbl = 60;
                            continue;
                        }
                        self.bn.dsignt = 1.0;
                        if self.g(DC, self.cold1p) < 0.0 {
                            self.bn.dsignt = -1.0;
                        }
                        hotend = 1;
                        lbl = 100;
                    }
                    60 => {
                        if iheat >= self.hot2 || iheat >= self.cold2p {
                            lbl = 100;
                            continue;
                        }
                        if self.bn.dsignt * self.g(DC, iheatm) >= 0.0 {
                            lbl = 70;
                            continue;
                        }
                        self.bn.dsignt = -self.bn.dsignt;
                        if self.bn.eihm1 <= self.g(EH, self.hot3) {
                            lbl = 290;
                            continue;
                        }
                        lbl = 90;
                    }
                    70 => {
                        if self.g(EH, self.hot3) >= eih {
                            lbl = 290;
                            continue;
                        }
                        if eih >= e1mev || xcih <= 0.0 {
                            lbl = 100;
                            continue;
                        }
                        let sigy = self.bn.sigy;
                        if xcih <= 1.5 * sigy && sigy <= 1.5 * xcih {
                            // 80
                            if eih > self.bn.enext {
                                lbl = 110;
                                continue;
                            }
                            if eih > enext2 {
                                lbl = 100;
                                continue;
                            }
                            if (iheat - nlow) >= 10 {
                                lbl = 100;
                                continue;
                            }
                            lbl = 290;
                            continue;
                        }
                        if eih <= self.bn.enext {
                            lbl = 100;
                            continue;
                        }
                        lbl = 110;
                    }
                    90 => {
                        self.hot3m1 = self.hot3;
                        self.hot3 += 1;
                        let h3 = self.hot3;
                        let v = self.bn.eihm1;
                        self.s(EH, h3, v);
                        y = self.g(YC, iheatm);
                        self.bn.sigy = self.bn.xcihm1;
                        heatm1 = iheatm;
                        heatm2 = iheatm;
                        nhigh = iheatm;
                        lbl = 120;
                    }
                    100 => {
                        self.hot3m1 = self.hot3;
                        self.hot3 += 1;
                        let h3 = self.hot3;
                        self.s(EH, h3, eih);
                        y = self.g(YC, iheat);
                        self.bn.sigy = xcih;
                        heatm1 = iheat;
                        heatm2 = iheat;
                        nhigh = iheat;
                        lbl = 120;
                    }
                    110 => {
                        self.hot3m1 = self.hot3;
                        self.hot3 += 1;
                        let h3 = self.hot3;
                        let en = self.bn.enext;
                        self.s(EH, h3, en);
                        let arg = self.alpha * self.g(EH, h3);
                        y = sqrt(arg);
                        self.bn.sigy =
                            ((eih - en) * self.bn.xcihm1 + (en - self.bn.eihm1) * xcih) / (eih - self.bn.eihm1);
                        heatm1 = iheat;
                        heatm2 = iheatm;
                        nhigh = iheatm;
                        lbl = 120;
                    }
                    120 => {
                        isave = 0;
                        let sigy = self.bn.sigy;
                        let key = (y.to_bits(), sigy.to_bits(), heatm1, heatm2);
                        let v = match ahead.get(&key) {
                            Some(&v) => v,
                            None => self.broad(y, sigy, heatm1, heatm2),
                        };
                        let h3 = self.hot3;
                        self.s(XCH, h3, v);
                        if hotend > 0 {
                            lbl = 280;
                            continue;
                        }
                        lbl = 160;
                    }
                    160 => {
                        let (h3, h3m1) = (self.hot3, self.hot3m1);
                        let (eh3, eh3m1) = (self.g(EH, h3), self.g(EH, h3m1));
                        if eh3 <= eh3m1 {
                            lbl = 260;
                            continue;
                        }
                        if self.g(XCH, h3).abs() < self.xclow && self.g(XCH, h3m1).abs() < self.xclow {
                            lbl = 260;
                            continue;
                        }
                        emid = half * (eh3 + eh3m1);
                        incore10(&mut emid);
                        if emid <= eh3m1 || emid >= eh3 {
                            lbl = 260;
                            continue;
                        }
                        let arg = self.alpha * emid;
                        let ymid = sqrt(arg);
                        let mut nuse = nlow;
                        let mut found = 0;
                        while nuse <= iheat {
                            let yc = self.g(YC, nuse);
                            if ymid < yc {
                                found = 190;
                                break;
                            }
                            if ymid == yc {
                                found = 180;
                                break;
                            }
                            nuse += 1;
                        }
                        let sigmid;
                        if found == 0 {
                            nuse = iheat;
                            found = 180;
                        }
                        if found == 180 {
                            sigmid = self.g(XCC, nuse);
                            heatm1 = nuse;
                            heatm2 = nuse;
                        } else {
                            heatm1 = nuse;
                            heatm2 = nuse - 1;
                            let wt1 = (self.g(EC, nuse) - emid) / (self.g(EC, nuse) - self.g(EC, heatm2));
                            let wt2 = 1.0 - wt1;
                            sigmid = wt1 * self.g(XCC, heatm2) + wt2 * self.g(XCC, nuse);
                        }
                        xcmid = match ahead.get(&(ymid.to_bits(), sigmid.to_bits(), heatm1, heatm2)) {
                            Some(&v) => v,
                            None => self.broad(ymid, sigmid, heatm1, heatm2),
                        };
                        // 230
                        if xcmid < 0.0 || xcmid.abs() <= self.xclow {
                            lbl = 250;
                            continue;
                        }
                        let (x3, x3m1) = (self.g(XCH, h3), self.g(XCH, h3m1));
                        if x3 > 0.0 && x3m1 > 0.0 && (x3m1 > 1.1 * x3 || x3 > 1.1 * x3m1) {
                            lbl = 240;
                            continue;
                        }
                        let wt1 = (eh3 - emid) / (eh3 - eh3m1);
                        let wt2 = 1.0 - wt1;
                        let xclin = wt1 * x3m1 + wt2 * x3;
                        if self.kerr3c != 0 {
                            self.errokc(emid);
                        }
                        if xcmid.abs() <= self.xclow {
                            lbl = 250;
                            continue;
                        }
                        if xcmid < x3 && xcmid < x3m1 {
                            lbl = if (xcmid - xclin).abs() <= (self.erminmax * xcmid).abs() { 250 } else { 240 };
                            continue;
                        }
                        if xcmid > x3 && xcmid > x3m1 {
                            lbl = if (xcmid - xclin).abs() <= (self.erminmax * xcmid).abs() { 250 } else { 240 };
                            continue;
                        }
                        if (xcmid - xclin).abs() <= (self.errxc3 * xcmid).abs() {
                            lbl = 250;
                            continue;
                        }
                        lbl = 240;
                    }
                    240 => {
                        if isave < MAXSAVE {
                            isave += 1;
                        }
                        let h3 = self.hot3;
                        self.esave[isave] = self.g(EH, h3);
                        self.xcsave[isave] = self.g(XCH, h3);
                        self.s(EH, h3, emid);
                        self.s(XCH, h3, xcmid);
                        lbl = 160;
                    }
                    250 => {
                        if self.nothin > 0 {
                            lbl = 260;
                            continue;
                        }
                        let h3 = self.hot3;
                        let (a, b) = (self.g(EH, h3), self.g(XCH, h3));
                        self.s(EH, h3 + 1, a);
                        self.s(XCH, h3 + 1, b);
                        self.s(EH, h3, emid);
                        self.s(XCH, h3, xcmid);
                        self.hot3m1 = self.hot3;
                        self.hot3 += 1;
                        lbl = 260;
                    }
                    260 => {
                        if self.hot3 > self.npt2 {
                            self.thinit();
                        }
                        if isave == 0 {
                            lbl = 270;
                            continue;
                        }
                        if self.esave[isave] <= self.g(EH, self.hot3) {
                            isave -= 1;
                            lbl = 160;
                            continue;
                        }
                        self.hot3m1 = self.hot3;
                        self.hot3 += 1;
                        let h3 = self.hot3;
                        let (a, b) = (self.esave[isave], self.xcsave[isave]);
                        self.s(EH, h3, a);
                        self.s(XCH, h3, b);
                        isave -= 1;
                        lbl = 160;
                    }
                    270 => {
                        nlow = heatm1;
                        let eh3 = self.g(EH, self.hot3);
                        self.bn.enext = self.demaxh * eh3;
                        enext2 = sqrt(self.alpha * eh3) + self.atop;
                        enext2 = enext2 * enext2 / self.alpha;
                        if eh3 >= 1.0 {
                            self.demaxh = self.demaxhi;
                        }
                        if eh3 < ethermal && self.bn.enext > ethermal {
                            self.bn.enext = ethermal;
                        }
                        if nhigh != iheat {
                            lbl = 70;
                            continue;
                        }
                        lbl = 280;
                    }
                    280 => {
                        hotend = 0;
                        nlow = iheat;
                        self.bn.sigy = xcih;
                        let eh3 = self.g(EH, self.hot3);
                        self.bn.enext = self.demaxh * eh3;
                        if eh3 >= 1.0 {
                            self.demaxh = self.demaxhi;
                        }
                        if eh3 < ethermal && self.bn.enext > ethermal {
                            self.bn.enext = ethermal;
                        }
                        lbl = 290;
                    }
                    _ => {
                        // 290
                        self.bn.eihm1 = eih;
                        self.bn.xcihm1 = xcih;
                        break;
                    }
                }
            }
        }
    }

    fn page_write(&mut self, page: i32) {
        let np = self.npage;
        let a0 = PAD + EH + ((page - 1) * np) as usize;
        let b0 = PAD + XCH + ((page - 1) * np) as usize;
        let n = np as usize;
        let (a, b) = (&self.b[a0..a0 + n], &self.b[b0..b0 + n]);
        self.scr.write(a, b);
    }
    fn page_read(&mut self, page: i32) {
        let np = self.npage;
        let a0 = PAD + EH + ((page - 1) * np) as usize;
        let b0 = PAD + XCH + ((page - 1) * np) as usize;
        let n = np as usize;
        let mut a = vec![0.0f64; n];
        let mut b = vec![0.0f64; n];
        self.scr.read(&mut a, &mut b);
        self.b[a0..a0 + n].copy_from_slice(&a);
        self.b[b0..b0 + n].copy_from_slice(&b);
    }

    fn monitor_line(&mut self, n: i32, e1: f64, e2: f64) {
        let mut f1 = [b' '; 11];
        let mut f2 = [b' '; 11];
        out9(e1, &mut f1);
        out9(e2, &mut f2);
        let mut t = L::new();
        t.x(33).i(n, 9).b(&f1).s(" to").b(&f2).s(" eV Finished").nl();
        self.e.both(&t);
    }

    /// `THINIT`: thin the hot points and move full pages to scratch.
    fn thinit(&mut self) {
        let ethermal = 2.53e-02f64;
        let mut lbl0 = 190;
        if self.nothin <= 0 && self.toohi <= 0 {
            lbl0 = 10;
        } else {
            self.ithin1 = self.hot3;
        }
        if lbl0 == 10 {
            if self.ithin2 <= self.hot3 {
                if self.istart > 0 {
                    self.istart = 0;
                    self.th.dsignt = 1.0;
                    if self.g(XCH, 1) > self.g(XCH, 2) {
                        self.th.dsignt = -1.0;
                    }
                }
                let hot3 = self.hot3;
                for m in self.ithin2..=hot3 {
                    let mm1 = m - 1;
                    let mut lbl;
                    let dxc = self.g(XCH, m) - self.g(XCH, mm1);
                    if dxc * self.th.dsignt >= 0.0 {
                        lbl = 30;
                    } else {
                        self.th.dsignt = -self.th.dsignt;
                        if self.g(EH, m) <= self.g(EH, mm1) {
                            lbl = 50;
                        } else if mm1 >= self.ithin3 {
                            lbl = 130;
                        } else {
                            lbl = 30;
                        }
                    }
                    loop {
                        match lbl {
                            30 => {
                                if !(self.g(XCH, m) * self.g(XCH, mm1) >= 0.0) {
                                    lbl = if m <= self.ithin3 { 150 } else { 140 };
                                    continue;
                                }
                                // 40
                                if self.g(EH, m) > self.g(EH, mm1) {
                                    lbl = 80;
                                    continue;
                                }
                                lbl = 50;
                            }
                            50 => {
                                let dxc = (self.g(XCH, m) - self.g(XCH, mm1)).abs();
                                if m != self.ithin3 {
                                    // 60
                                    if dxc > 0.0 {
                                        lbl = 140;
                                        continue;
                                    }
                                } else if dxc <= 0.0 {
                                    lbl = 160;
                                    continue;
                                }
                                // 70
                                lbl = if m <= self.ithin3 { 150 } else { 140 };
                            }
                            80 => {
                                let em = self.g(EH, m);
                                if !(em < self.ehighest) {
                                    lbl = if m <= self.ithin3 { 150 } else { 140 };
                                    continue;
                                }
                                if em == ethermal {
                                    lbl = if m <= self.ithin3 { 150 } else { 140 };
                                    continue;
                                }
                                if self.ureact > 0 && !(em < self.eulow || em > self.euhigh) {
                                    lbl = if m <= self.ithin3 { 150 } else { 140 };
                                    continue;
                                }
                                // 110
                                let de = em - self.g(EH, self.ithin1);
                                let slope = (self.g(XCH, m) - self.g(XCH, self.ithin1)) / de;
                                if m == self.ithin3 {
                                    if self.kerr3t != 0 {
                                        self.errokt(em);
                                    }
                                    let dslope = self.erxc3t * self.g(XCH, m) / de;
                                    self.th.slpmax = slope + dslope;
                                    self.th.slpmin = slope - dslope;
                                    break;
                                }
                                // 120
                                if slope > self.th.slpmax || slope < self.th.slpmin {
                                    lbl = 130;
                                    continue;
                                }
                                if self.kerr3t != 0 {
                                    self.errokt(em);
                                }
                                let dslope = self.erxc3t * self.g(XCH, m) / de;
                                let slp1 = slope + dslope;
                                if slp1 < self.th.slpmax {
                                    self.th.slpmax = slp1;
                                }
                                let slp2 = slope - dslope;
                                if slp2 > self.th.slpmin {
                                    self.th.slpmin = slp2;
                                }
                                break;
                            }
                            130 => {
                                self.ithin1 += 1;
                                let (a, b) = (self.g(EH, mm1), self.g(XCH, mm1));
                                let i1 = self.ithin1;
                                self.s(EH, i1, a);
                                self.s(XCH, i1, b);
                                self.ithin3 = m;
                                lbl = 80;
                            }
                            140 => {
                                self.ithin1 += 1;
                                let (a, b) = (self.g(EH, mm1), self.g(XCH, mm1));
                                let i1 = self.ithin1;
                                self.s(EH, i1, a);
                                self.s(XCH, i1, b);
                                lbl = 150;
                            }
                            150 => {
                                self.ithin1 += 1;
                                let (a, b) = (self.g(EH, m), self.g(XCH, m));
                                let i1 = self.ithin1;
                                self.s(EH, i1, a);
                                self.s(XCH, i1, b);
                                lbl = 160;
                            }
                            _ => {
                                // 160
                                self.ithin3 = m + 1;
                                break;
                            }
                        }
                    }
                }
                if self.ithin3 <= self.hot3 {
                    self.ithin1 += 1;
                    let h3 = self.hot3;
                    let (a, b) = (self.g(EH, h3), self.g(XCH, h3));
                    let i1 = self.ithin1;
                    self.s(EH, i1, a);
                    self.s(XCH, i1, b);
                }
            }
            // 180
            self.hot3 = self.ithin1;
            self.hot3m1 = self.hot3 - 1;
        }
        // 190
        if self.mtend <= 0 {
            if self.ithin1 > self.npage {
                if self.n2scr == 0 && self.th.imused > 0 {
                    self.scr.rewind();
                }
                self.th.imused = 1;
                self.n2scr += self.npage;
                self.page_write(1);
                if self.monitr > 0 {
                    let (a, b) = (self.g(EH, 1), self.g(EH, self.npage));
                    self.monitor_line(self.n2scr, a, b);
                }
                let mut k = 0;
                for j in self.np1p1..=self.ithin1 {
                    k += 1;
                    let (a, b) = (self.g(EH, j), self.g(XCH, j));
                    self.s(EH, k, a);
                    self.s(XCH, k, b);
                }
                self.ithin1 = k;
                self.hot3 = k;
                self.hot3m1 = self.hot3 - 1;
            }
            // 220
            self.ithin2 = self.hot3 + 1;
            self.ithin3 = self.hot3 + 1;
            return;
        }
        // 230
        if self.n2scr > 0 {
            if self.monitr > 0 {
                let mut itop = self.ithin1;
                if itop > self.npage {
                    itop = self.npage;
                }
                let (a, b) = (self.g(EH, 1), self.g(EH, itop));
                self.monitor_line(self.n2scr + itop, a, b);
            }
            self.page_write(1);
            if self.ithin1 > self.npage {
                if self.monitr > 0 {
                    let mut itop = self.ithin1;
                    if itop > self.npt2 {
                        itop = self.npt2;
                    }
                    let (a, b) = (self.g(EH, self.npage + 1), self.g(EH, itop));
                    self.monitor_line(self.n2scr + itop, a, b);
                }
                self.page_write(2);
                if self.ithin1 > self.npt2 {
                    if self.monitr > 0 {
                        let (a, b) = (self.g(EH, self.npt2 + 1), self.g(EH, self.ithin1));
                        self.monitor_line(self.n2scr + self.ithin1, a, b);
                    }
                    self.page_write(3);
                }
            }
            // 270
            self.n2scr += self.ithin1;
            self.ithin1 = 0;
            self.scr.endfile();
            self.scr.rewind();
        }
        // 280
        self.n2tot = self.ithin1 + self.n2scr;
    }

    /// `COPOUT`: write the broadened section.
    fn copout(&mut self) {
        let messag: [[&[u8; 4]; 3]; 3] =
            [[b"    ", b"    ", b"    "], [b"Exte", b"nsio", b"n   "], [b"Copi", b"ed  ", b"    "]];
        if self.toohi > 0 {
            self.mess = 3;
        }
        self.e.minus3 = 0;
        self.e.implus = 0;
        let mut c = self.e.ld;
        c.n2 = self.n2tot;
        self.e.cardo(&mut c);
        let nbto = [self.n2tot];
        let into = [2];
        self.e.terpo(&nbto, &into, 1);
        let mut iout = self.n2tot;
        if self.n2scr > 0 {
            iout = self.npt3;
        }
        let mut lp = 1;
        loop {
            if self.n2scr > 0 {
                self.page_read(1);
                if self.n2scr > self.npage {
                    self.page_read(2);
                    if self.n2scr > self.npt2 {
                        self.page_read(3);
                    }
                }
                if self.n2scr < iout {
                    iout = self.n2scr;
                }
                self.n2scr -= self.npt3;
            }
            // 30
            if self.ithres > 0 {
                self.ithres = 0;
                if self.g(EH, 1) > 1.1 * self.emin {
                    self.s(XCH, 1, 0.0);
                }
            }
            if self.euse1 > self.ein1 {
                self.s(XCH, 1, 0.0);
                self.euse1 = -10.0;
                self.ein1 = 10.0;
            }
            if self.makeplus == 1 {
                for kp in 1..=iout {
                    if self.g(XCH, kp) < 0.0 {
                        self.s(XCH, kp, 0.0);
                    }
                }
            }
            let n = iout.max(0) as usize;
            let a0 = PAD + EH;
            let b0 = PAD + XCH;
            let x: Vec<f64> = self.b[a0..a0 + n].to_vec();
            let y: Vec<f64> = self.b[b0..b0 + n].to_vec();
            self.e.pointo(&x, &y, iout);
            lp += self.npt3;
            if lp > self.n2tot {
                break;
            }
        }
        let mut zabcd = [b' '; 12];
        zaholm(self.iza, self.liso, &mut zabcd);
        let mut f1 = [b' '; 11];
        let mut f2 = [b' '; 11];
        out9(self.temp3, &mut f1);
        out9(self.e.ld.c2, &mut f2);
        let ms = &messag[(self.mess - 1) as usize];
        let mut t = L::new();
        t.s(" ").a(&self.prohol, 4).b(&zabcd).i(self.e.h.mat, 5).i(self.e.h.mt, 4).x(2).a(&self.fmthol, 2).x(2);
        t.x(1).b(&f1).x(1).b(&f2).i(self.n2in, 9).i(self.n2tot, 9).x(1).a(ms[0], 4).a(ms[1], 4).a(ms[2], 1).nl();
        self.e.both(&t);
        self.matin += self.n2in;
        self.matout += self.n2tot;
        if self.e.minus3 > 0 {
            let mut t = L::new();
            t.x(19).s("WARNING - Above Cross Section Negative at").i(self.e.minus3, 9).s(" Energies").nl();
            self.e.both(&t);
            if self.makeplus == 1 {
                let mut t = L::new();
                t.x(19).s("          As per INPUT Option, Negative set = 0.").nl();
                self.e.both(&t);
            }
        }
        if self.e.implus <= 0 {
            let mut t = L::new();
            t.x(19).s("WARNING - Above Cross Section NOT Positive at ANY Energy").nl();
            self.e.lst(&t);
            self.e.tty(&t);
        }
    }

    /// Read a record of SIGMA1.INP: None at the end of the file.
    fn inp_rec(&mut self) -> Option<Vec<u8>> {
        self.e.inp.as_mut().and_then(|f| f.next().map(|r| r.to_vec()))
    }

    /// `READIN`: read and list the input parameters.
    fn readin(&mut self) {
        let mess1: [&[u8; 4]; 2] = [b" MAT", b"  ZA"];
        let mess2: [&[u8; 4]; 2] = [b" Off", b"  On"];
        let xcinp = 1.0e-30f64;
        let mut f6 = [[b' '; 11]; 2];
        let mut ok = false;
        if self.istat1 != 1 {
            if let Some(rec) = self.inp_rec() {
                // FORMAT(2I11,22A1,2I11), ERR= to the defaults
                let g = |a: usize, w: usize| -> Option<i32> {
                    let mut b = [b' '; 16];
                    for k in 0..w {
                        b[k] = *rec.get(a + k).unwrap_or(&b' ');
                    }
                    crate::ffmt::read_i(&b[..w]).ok()
                };
                if let (Some(a), Some(b)) = (g(0, 11), g(11, 11)) {
                    self.modget = a;
                    self.monitr = b;
                    for j in 0..11 {
                        f6[0][j] = *rec.get(22 + j).unwrap_or(&b' ');
                        f6[1][j] = *rec.get(33 + j).unwrap_or(&b' ');
                    }
                    if let (Some(c), Some(d)) = (g(44, 11), g(55, 11)) {
                        self.makeplus = c;
                        self.myunres = d;
                        self.tempk = in9(&f6[0], &mut self.e.tty);
                        self.xclow = in9(&f6[1], &mut self.e.tty);
                        self.xclow = xcinp;
                        ok = true;
                    }
                }
            }
        }
        if !ok {
            self.istat1 = 1;
            self.modget = 0;
            self.monitr = 0;
            self.tempk = 293.6;
            self.xclow = xcinp;
            self.makeplus = 1;
            self.myunres = 0;
        }
        // 30
        if self.modget != 0 {
            self.modget = 1;
        }
        if self.monitr != 0 {
            self.monitr = 1;
        }
        out9(self.tempk, &mut f6[0]);
        out9(self.xclow, &mut f6[1]);
        let mut t = L::new();
        t.s(" Retrieval Criteria-----------").x(7).a(mess1[self.modget as usize], 4).nl();
        t.s(" Monitor Mode-----------------").x(7).a(mess2[self.monitr as usize], 4).nl();
        t.s(" Temperature------------------").b(&f6[0]).s(" KELVIN").nl();
        t.s(" Mimimum Cross Section--------").b(&f6[1]).s(" (No Longer an Input Option)").nl();
        self.e.both(&t);
        if self.makeplus != 0 {
            self.makeplus = 1;
        }
        let mut t = L::new();
        if self.makeplus == 0 {
            t.s(" Negative Cross Section------- No Change (Allow Negative Outout)").nl();
        } else {
            t.s(" Negative Cross Section------- Make = 0 (No Negative Outout)").nl();
        }
        self.e.both(&t);
        if self.myunres != 0 {
            self.myunres = 1;
        }
        let mut t = L::new();
        if self.myunres == 0 {
            t.s(" Unresolved Resonances Region- Copy (No Broadening)").nl();
        } else {
            t.s(" Unresolved Resonances Region- Ignore (Broaden)").nl();
        }
        self.e.both(&t);
        // the file names
        let mut names_ok = false;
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
                            names_ok = true;
                        }
                    }
                }
            }
        } else {
            self.namein = "ENDFB.IN".into();
            self.nameout = "ENDFB.OUT".into();
            self.istat1 = 1;
        }
        let _ = names_ok;
        let mut t = L::new();
        t.s(&rule(79)).nl().s(" ENDF/B Input and Output Data Filenames").nl().s(&rule(79)).nl();
        t.s(" ").a(pad72(&self.namein).as_bytes(), 72).nl().s(" ").a(pad72(&self.nameout).as_bytes(), 72).nl();
        self.e.both(&t);
        self.filio2();
        if self.istat2 == 1 {
            let mut t = L::new();
            t.nl()
                .nl()
                .s(" ERROR - Opening ENDF/B formatted file")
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
            t.s(&rule(79))
                .nl()
                .s(" Requested MAT Ranges")
                .nl()
                .s(&rule(79))
                .nl()
                .x(5)
                .s("Mimimum")
                .x(4)
                .s("Maximum")
                .nl()
                .s(&rule(79))
                .nl();
        } else {
            t.s(&rule(79))
                .nl()
                .s(" Requested ZA Ranges")
                .nl()
                .s(&rule(79))
                .nl()
                .x(5)
                .s("Minimum")
                .x(4)
                .s("Maximum")
                .nl()
                .s(&rule(79))
                .nl();
        }
        self.e.lst(&t);
        self.e.tty(&t);
        // the MAT (or ZA) ranges
        let mut lbl = if self.istat1 == 1 { 120 } else { 0 };
        if lbl == 0 {
            match self.inp_rec().map(|r| read_2i11(&r)) {
                None | Some(None) => {
                    self.istat1 = 1;
                    lbl = 120;
                }
                Some(Some((a, b))) => {
                    self.matmin[1] = a;
                    self.matmax[1] = b;
                    lbl = if a > 0 || b > 0 { 130 } else { 120 };
                }
            }
        }
        if lbl == 120 {
            self.matmax[1] = 9999;
            self.modget = 0;
            self.nmatza = 2;
            let mut t = L::new();
            t.s(" ").i(self.matmin[1], 11).i(self.matmax[1], 11).s(" (Default Option)").nl();
            self.e.both(&t);
        } else {
            if self.matmax[1] < self.matmin[1] {
                self.matmax[1] = self.matmin[1];
            }
            let mut t = L::new();
            t.s(" ").i(self.matmin[1], 11).i(self.matmax[1], 11).nl();
            self.e.both(&t);
            let mut done = false;
            for n in 2..=101usize {
                self.nmatza = n as i32;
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
                        t.s(" ").i(self.matmin[n], 11).i(self.matmax[n], 11).nl();
                        self.e.both(&t);
                    }
                }
            }
            if !done {
                let mut t = L::new();
                t.s(&rule(79)).nl().s(" Over 100 Ranges----Execution Terminated").nl();
                self.e.both(&t);
                self.e.enderror();
            }
        }
        // 160
        self.nmatza -= 1;
        // the uncertainty table
        let mut lbl = 0;
        if self.istat1 == 1 {
            lbl = 180;
        } else {
            match self.inp_rec() {
                None => lbl = 180,
                Some(r) => {
                    let mut f = [[b' '; 11]; 2];
                    for j in 0..11 {
                        f[0][j] = *r.get(j).unwrap_or(&b' ');
                        f[1][j] = *r.get(11 + j).unwrap_or(&b' ');
                    }
                    self.ener3t[1] = in9(&f[0], &mut self.e.tty);
                    self.er3t[1] = in9(&f[1], &mut self.e.tty);
                }
            }
        }
        if lbl == 180 {
            self.istat1 = 1;
            self.ener3t[1] = 0.0;
            self.er3t[1] = 0.0;
        }
        // 190
        if self.ener3t[1] <= 0.0 {
            self.ener3t[1] = 0.0;
        }
        if self.er3t[1] <= 0.0 {
            self.er3t[1] = 0.0;
        }
        let head = |t: &mut L| {
            t.s(&rule(79)).nl().s(" Allowable Uncertainty").nl().s(&rule(79)).nl();
            t.x(6).s("Energy").x(1).s("Uncertainty").x(3).s("per-cent").nl().s(&rule(79)).nl();
        };
        if !(self.ener3t[1] > 0.0 || self.er3t[1] > 0.0) {
            self.maxert = 2;
            self.ener3t[1] = 0.0;
            self.er3t[1] = 0.001;
            let percnt = 100.0 * self.er3t[1];
            let mut f = [[b' '; 11]; 2];
            out9(self.ener3t[1], &mut f[0]);
            out9(self.er3t[1], &mut f[1]);
            let mut t = L::new();
            head(&mut t);
            t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 4).s(" (Default Option)").nl();
            self.e.both(&t);
        } else {
            // 200
            if self.er3t[1] <= 0.0 {
                self.er3t[1] = 0.001;
            }
            let percnt = 100.0 * self.er3t[1];
            let mut f = [[b' '; 11]; 2];
            out9(self.ener3t[1], &mut f[0]);
            out9(self.er3t[1], &mut f[1]);
            let mut t = L::new();
            head(&mut t);
            t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 4).nl();
            self.e.both(&t);
            let mut ended = false;
            for m in 2..=21usize {
                self.maxert = m as i32;
                let r = match self.inp_rec() {
                    None => {
                        // 180: (ISTAT1=1, then ENER3T(1)=ER3T(1)=0 and 190)
                        self.istat1 = 1;
                        self.ener3t[1] = 0.0;
                        self.er3t[1] = 0.0;
                        return self.readin_190_again();
                    }
                    Some(r) => r,
                };
                let mut f = [[b' '; 11]; 2];
                for j in 0..11 {
                    f[0][j] = *r.get(j).unwrap_or(&b' ');
                    f[1][j] = *r.get(11 + j).unwrap_or(&b' ');
                }
                self.ener3t[m] = in9(&f[0], &mut self.e.tty);
                self.er3t[m] = in9(&f[1], &mut self.e.tty);
                if self.ener3t[m] <= 0.0 && self.er3t[m] <= 0.0 {
                    ended = true;
                    break;
                }
                if self.er3t[m] <= 0.0 {
                    self.er3t[m] = 0.001;
                }
                let percnt = 100.0 * self.er3t[m];
                out9(self.ener3t[m], &mut f[0]);
                out9(self.er3t[m], &mut f[1]);
                let mut t = L::new();
                t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 4).nl();
                self.e.both(&t);
                if self.ener3t[m] < self.ener3t[m - 1] {
                    let mut t = L::new();
                    t.s(" Energies MUST be in Ascending Order----Execution Terminated").nl();
                    self.e.both(&t);
                    self.e.enderror();
                }
            }
            if !ended {
                let mut t = L::new();
                t.s(&rule(79)).nl().s(" Over 20 Ranges----Execution Terminated").nl();
                self.e.both(&t);
                self.e.enderror();
            }
        }
        self.readin_230();
    }

    /// READIN after an end of file in the uncertainty table: statement 180,
    /// then 190 and the default table.
    fn readin_190_again(&mut self) {
        let head = |t: &mut L| {
            t.s(&rule(79)).nl().s(" Allowable Uncertainty").nl().s(&rule(79)).nl();
            t.x(6).s("Energy").x(1).s("Uncertainty").x(3).s("per-cent").nl().s(&rule(79)).nl();
        };
        self.maxert = 2;
        self.ener3t[1] = 0.0;
        self.er3t[1] = 0.001;
        let percnt = 100.0 * self.er3t[1];
        let mut f = [[b' '; 11]; 2];
        out9(self.ener3t[1], &mut f[0]);
        out9(self.er3t[1], &mut f[1]);
        let mut t = L::new();
        head(&mut t);
        t.s(" ").b(&f[0]).x(1).b(&f[1]).f(percnt, 11, 4).s(" (Default Option)").nl();
        self.e.both(&t);
        self.readin_230();
    }

    fn readin_230(&mut self) {
        self.maxert -= 1;
        self.kerr3t = 0;
        if self.maxert > 1 {
            self.kerr3t = 1;
        }
        self.maxerc = self.maxert;
        self.kerr3c = self.kerr3t;
        for i in 1..=self.maxert as usize {
            self.ener3c[i] = self.ener3t[i];
            self.er3c[i] = self.er3t[i];
        }
        self.erxc3t = self.er3t[self.maxert as usize];
        self.errxc3 = self.er3c[self.maxert as usize];
        // CALL SETERROR(3): it sets COMMON/ERRORCOM/, which SIGMA1 does not read
        self.nothin = 0;
    }

    /// `NXTMAT`: find the next requested MAT.
    fn nxtmat(&mut self) {
        loop {
            self.e.conti();
            if self.e.h.mt <= 0 {
                if self.e.h.mat < 0 {
                    break;
                }
                continue;
            }
            self.iza = self.e.h.c1 as i32;
            let mut low = 0;
            let mut hit = false;
            for i in 1..=self.nmatza as usize {
                let key = if self.modget != 0 { self.iza } else { self.e.h.mat };
                if key < self.matmin[i] {
                    low = 1;
                    continue;
                }
                if key == self.matmin[i] || key <= self.matmax[i] {
                    hit = true;
                    break;
                }
            }
            if hit {
                self.fmthol = *b"6   ";
                self.iverse = 6;
                self.temp3 = 0.0;
                return;
            }
            if low <= 0 {
                break;
            }
            self.e.skipm();
        }
        // 60
        self.e.h.mat = -1;
        self.e.h.mf = 0;
        self.e.h.mt = 0;
        self.fmthol = *b"6   ";
        self.iverse = 6;
        self.temp3 = 0.0;
    }

    /// `ERROKT`: the thinning uncertainty at energy e.
    fn errokt(&mut self, e: f64) {
        let (er, ee, maxe) = (&self.er3t, &self.ener3t, self.maxert);
        let (v, m) = errok(e, ee, er, maxe, self.er_miner3);
        self.erxc3t = v;
        self.er_miner3 = m;
    }
    /// `ERROKC`: the convergence uncertainty at energy e.
    fn errokc(&mut self, e: f64) {
        let (er, ee, maxe) = (&self.er3c, &self.ener3c, self.maxerc);
        let (v, m) = errok(e, ee, er, maxe, self.er_minerd);
        self.errxc3 = v;
        self.er_minerd = m;
    }

    /// `FILEIO`
    fn fileio(&mut self) {
        self.e.outp = OutFile::create("SIGMA1.LST");
        match InFile::open("SIGMA1.INP", 2) {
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
        self.e.otape_unit = 11;
        match InFile::open(&self.namein.clone(), 10) {
            Some(f) => {
                self.e.itape = Some(f);
                self.istat2 = 0;
            }
            None => self.istat2 = 1,
        }
    }
}

/// ERROKT / ERROKC: interpolate the uncertainty table at e (min: the saved
/// search start). Returns the value and the new search start.
fn errok(e: f64, ee: &[f64; 22], er: &[f64; 22], maxe: i32, min0: i32) -> (f64, i32) {
    if e <= ee[1] {
        return (er[1], 2);
    }
    let mut now = min0;
    let mut lbl = 0;
    while now <= maxe {
        if e < ee[now as usize] {
            lbl = 20;
            break;
        }
        if e == ee[now as usize] {
            return (er[now as usize], now);
        }
        now += 1;
    }
    if lbl == 0 {
        return (er[maxe as usize], maxe);
    }
    // 20
    let mut nm1 = now - 1;
    if e == ee[nm1 as usize] {
        let mut m = nm1;
        if m <= 1 {
            m = 2;
        }
        return (er[nm1 as usize], m);
    }
    if !(e > ee[nm1 as usize]) {
        let mut found = false;
        now = 2;
        while now <= maxe {
            if e < ee[now as usize] {
                found = true;
                break;
            }
            if e == ee[now as usize] {
                return (er[now as usize], now);
            }
            now += 1;
        }
        if !found {
            return (er[maxe as usize], maxe);
        }
        nm1 = now - 1;
    }
    // 50
    let (n, m) = (now as usize, nm1 as usize);
    let v = ((ee[n] - e) * er[m] + (e - ee[m]) * er[n]) / (ee[n] - ee[m]);
    (v, now)
}

/// `ESPACE`
fn espace(error: f64) -> f64 {
    let errtab = [1.0e-2f64, 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6];
    let detab = [1.04888250f64, 1.01410820, 1.00423800, 1.00134370, 1.00041050];
    if !(error < errtab[0]) {
        return detab[0];
    }
    for i in 0..5 {
        if error >= errtab[i] {
            return detab[i];
        }
    }
    detab[4]
}

fn comb_msg(t: &mut L, a: f64, b: f64, c: f64, d: f64) {
    t.s(&rule(79)).nl();
    t.s(" WARNING - Combining Adjacent Unresolved Ranges").nl();
    t.s("          ").d1p(a, 11, 4).s(" eV to ").d1p(b, 11, 4).s(" eV and").nl();
    t.s("          ").d1p(c, 11, 4).s(" eV to ").d1p(d, 11, 4).s(" eV").nl();
    t.s(&rule(79)).nl();
}

fn unres_msg(t: &mut L, iza: i32, mat: i32, mt: i32, fmthol: &[u8; 4], ibad: bool) {
    t.s(" ").i(iza, 6).i(mat, 5).i(mt, 5).x(2).a(fmthol, 2);
    t.s(" WARNING - Unresolved Resonance Energy Range NOT the Same").nl();
    t.x(29).s(" for ALL Isotopes and Spin States. This Violates ENDF/B").nl();
    if ibad {
        t.x(29).s(" Conventions. The Unresolved Resonance Energy Range").nl();
        t.x(29).s(" will be Considered to Extend from the Maximum Lower").nl();
        t.x(29).s(" Energy Limit up to the Mimimum Upper Energy Limit").nl();
        t.x(29).s(" of ALL the Unresolved Ranges Defined for this MAT.").nl();
    } else {
        t.x(29).s(" Conventions. Cannot Locate ANY Energy Range that").nl();
        t.x(29).s(" ONLY Contains Unresolved Resonances. Will Ignor").nl();
        t.x(29).s(" Unresolved Resonance Region.").nl();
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

/// FORMAT(2I11) read; None for a bad value (ERR=).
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

/// The arguments (y, sigy, heatm1, heatm2) of a call of BROAD, by their bits.
type BroadKey = (u64, u64, i32, i32);

/// Values of BROAD computed ahead of `broadn`.
type Ahead = std::collections::HashMap<BroadKey, f64>;

/// What `broadn` keeps from one cold point to the next.
#[derive(Clone, Copy)]
struct Walk {
    bn: BroadnSave,
    demaxh: f64,
    enext2: f64,
    hotend: i32,
    nlow: i32,
    /// the last hot point
    eh: f64,
    xch: Last,
    /// the hot points up to now
    count: usize,
}

/// The cross section of the last hot point, or how to compute it.
#[derive(Clone, Copy)]
enum Last {
    Value(f64),
    Key(BroadKey),
}

/// Call `f(i, out)` for i in 0..n on `nthr` threads and give all that was
/// put in `out`.
fn in_parallel<R: Send>(nthr: usize, n: usize, f: impl Fn(usize, &mut Vec<R>) + Sync) -> Vec<R> {
    use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};
    let (next, fpe) = (AtomicUsize::new(0), AtomicU32::new(0));
    let watch = crate::cancel::Watch::here();
    let work = || {
        crate::prustpro::fio::fpe_clear();
        let mut out = Vec::new();
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n || watch.is_cancelled() {
                break;
            }
            f(i, &mut out);
        }
        fpe.fetch_or(crate::prustpro::fio::fpe_flags(), Ordering::Relaxed);
        out
    };
    let all = std::thread::scope(|s| {
        let h: Vec<_> = (0..nthr.min(n)).map(|_| s.spawn(work)).collect();
        h.into_iter().flat_map(|h| h.join().expect("SIGMA1 worker")).collect()
    });
    crate::cancel::check();
    let f = fpe.into_inner();
    if f != 0 {
        crate::prustpro::fio::record_worker_fpe(f);
    }
    all
}

/// The broadening kernels (BROADL, BROADH, BROADS) on the cold page: they
/// read only the cold arrays and the constants, so worker threads can call
/// them on a copy.
pub(crate) struct Kern<'a> {
    yc: &'a [f64],
    xcc: &'a [f64],
    dc: &'a [f64],
    erfc: &'a Erfc,
    hiheat: i32,
    loheat: i32,
    cold1p: i32,
    ovpi: f64,
    ovpi2: f64,
    atop: f64,
    hotsy1: f64,
    hotsy2: f64,
    /// the processor has AVX2
    #[cfg(target_arch = "x86_64")]
    avx2: bool,
}

/// What a loop of BROADH or BROADS keeps from one point to the next: the
/// point (A or B) and its cross section, F2 (BROADH) or ERFC (BROADS) and
/// F4 there, the sums (DUMMY1, DUMMY2), and ERFC and EXP of the last point.
struct Run {
    p: f64,
    sig: f64,
    g: f64,
    f4: f64,
    sum: [f64; 2],
    er: f64,
    ex: f64,
}

impl<'a> Kern<'a> {
    #[inline(always)]
    fn yc(&self, i: i32) -> f64 {
        self.yc[(i - 1) as usize]
    }
    #[inline(always)]
    fn xcc(&self, i: i32) -> f64 {
        self.xcc[(i - 1) as usize]
    }
    #[inline(always)]
    fn dc(&self, i: i32) -> f64 {
        self.dc[(i - 1) as usize]
    }

    fn broad(&self, y: f64, sigy: f64, heatm1: i32, heatm2: i32) -> f64 {
        if y <= self.hotsy1 {
            self.broadl(y, sigy, heatm1, heatm2)
        } else if y <= self.hotsy2 {
            self.broadh(y, sigy, heatm1, heatm2)
        } else {
            self.broads(y, sigy, heatm1, heatm2)
        }
    }

    fn broad_key(&self, (y, sigy, heatm1, heatm2): BroadKey) -> f64 {
        self.broad(f64::from_bits(y), f64::from_bits(sigy), heatm1, heatm2)
    }

    /// `BROADL`: broadening for y <= 8 (both tails of the kernel).
    fn broadl(&self, y: f64, sigy: f64, heatm1: i32, heatm2: i32) -> f64 {
        let (zero, half, one, two, four) = (0.0f64, 0.5f64, 1.0f64, 2.0f64, 4.0f64);
        let (ovpi, ovpi2, atop) = (self.ovpi, self.ovpi2, self.atop);
        let y2 = y + y;
        let yy = y * y;
        let yya = yy + half;
        let mut dummy1 = zero;
        let (expy2, erfcy2);
        if y2 <= atop {
            expy2 = exp(-y2 * y2);
            erfcy2 = self.erfc.val(y2, expy2);
        } else {
            expy2 = zero;
            erfcy2 = zero;
        }
        let mut f2a = yya * (one - erfcy2) + ovpi2 * y;
        let mut siga = sigy;
        let hiheat = self.hiheat;
        let mut heater = heatm2;
        let mut early = false;
        while heater <= hiheat + 1 {
            let (mut b, mut bmy, mut sigb);
            if heater > hiheat {
                b = y + atop;
                bmy = atop;
                sigb = siga;
            } else {
                b = self.yc(heater + 1);
                sigb = self.xcc(heater + 1);
                bmy = b - y;
                if bmy > atop {
                    let yh = self.yc(heater);
                    let xxa = yh * yh;
                    let xxb = b * b;
                    bmy = atop;
                    b = y + atop;
                    let bs = b * b;
                    sigb = ((bs - xxb) * siga + (xxa - bs) * sigb) / (xxa - xxb);
                }
            }
            let expbm = exp(-bmy * bmy);
            let erfcbm = self.erfc.val(bmy, expbm);
            let bpy = b + y;
            let f2b;
            if bpy > atop {
                f2b = yya * erfcbm + ovpi * bpy * expbm;
            } else {
                let expbp = exp(-bpy * bpy);
                let erfcbp = self.erfc.val(bpy, expbp);
                f2b = yya * (erfcbm - erfcbp) + ovpi * (b * (expbm - expbp) + y * (expbm + expbp));
            }
            dummy1 = dummy1 + (siga + sigb) * (f2a - f2b);
            if bmy >= atop {
                early = true;
                break;
            }
            f2a = f2b;
            siga = sigb;
            heater += 1;
        }
        let _ = early;
        // 70
        let cold1p = self.cold1p;
        if heatm1 <= cold1p {
            // 120
            let adder = self.xcc(cold1p) * self.yc(cold1p) * two * (y * (one - erfcy2) - ovpi * (one - expy2));
            if adder > 0.0 {
                dummy1 = dummy1 + adder;
            }
            return dummy1 / (four * yy);
        }
        let mut f2b = yya * (one + erfcy2) - ovpi2 * y;
        let mut sigb = sigy;
        let mut heater = heatm1;
        let (mut erfcam, mut erfcap, mut expam, mut expap) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut ll = self.loheat;
        while ll <= heatm1 {
            heater -= 1;
            let mut a = self.yc(heater);
            let mut siga = self.xcc(heater);
            let mut yma = y - a;
            if yma > atop {
                let yh = self.yc(heater + 1);
                let xxb = yh * yh;
                let xxa = a * a;
                yma = atop;
                a = y - atop;
                let as_ = a * a;
                siga = ((as_ - xxb) * siga + (xxa - as_) * sigb) / (xxa - xxb);
            }
            expam = exp(-yma * yma);
            erfcam = self.erfc.val(yma, expam);
            let ypa = y + a;
            let f2a;
            if ypa > atop {
                expap = zero;
                erfcap = zero;
                f2a = yya * erfcam - ovpi * ypa * expam;
            } else {
                expap = exp(-ypa * ypa);
                erfcap = self.erfc.val(ypa, expap);
                f2a = yya * (erfcam + erfcap) - ovpi * (a * (expam - expap) + y * (expam + expap));
            }
            dummy1 = dummy1 + (siga + sigb) * (f2b - f2a);
            if yma >= atop {
                return dummy1 / (four * yy);
            }
            f2b = f2a;
            sigb = siga;
            ll += 1;
        }
        let adder = self.xcc(cold1p) * self.yc(cold1p) * two * (y * (erfcam - erfcap) - ovpi * (expam - expap));
        if adder > 0.0 {
            dummy1 = dummy1 + adder;
        }
        dummy1 / (four * yy)
    }

    /// Points of a loop of BROADH (H true) or BROADS (H false), away from y:
    /// up (UP true, points YCOLD(i+1), YCOLD(i+2), ...) or down (points
    /// YCOLD(i-1), YCOLD(i-2), ...), `max` at most. It does the statements
    /// of the loop on the points nearer to y than ATOP, some at a time, and
    /// gives the number of points done. The other points, where the kernel
    /// is cut off, are left to the statements of the loop.
    #[inline(always)]
    fn run<const H: bool, const UP: bool>(&self, y: f64, i: i32, max: i32, r: &mut Run) -> i32 {
        if max < 2 {
            return 0;
        }
        #[cfg(target_arch = "x86_64")]
        if self.avx2 {
            // SAFETY: the processor has AVX2.
            return unsafe { self.run_avx2::<H, UP>(y, i, max, r) };
        }
        self.run_lanes::<F2, H, UP>(y, i, max, r)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn run_avx2<const H: bool, const UP: bool>(&self, y: f64, i: i32, max: i32, r: &mut Run) -> i32 {
        self.run_lanes::<crate::simd2::F4, H, UP>(y, i, max, r)
    }

    #[inline(always)]
    fn run_lanes<V: Lanes, const H: bool, const UP: bool>(&self, y: f64, i: i32, max: i32, r: &mut Run) -> i32 {
        const BATCH: usize = 64;
        let mut p = [0.0f64; BATCH];
        let mut d = [0.0f64; BATCH];
        let mut e = [0.0f64; BATCH];
        let (yy, v15, v25) = (y * y, V::all(1.5), V::all(2.5));
        let yya = yy + 0.5;
        let (vyya, vyyb) = (V::all(yya), V::all(2.5 * yy + 0.75));
        let (vy, vovpi) = (V::all(y), V::all(self.ovpi));
        let mut sum = F2::load(&r.sum);
        let mut yp = V::all((y - r.p) * (y + r.p));
        let (mut g, mut f4, mut sig, mut er) = (V::all(r.g), V::all(r.f4), V::all(r.sig), V::all(0.0));
        // the index of point j in YCOLD, from 0
        let at = |j: usize| if UP { i as usize + j } else { i as usize - 2 - j };
        let mut done = 0usize;
        loop {
            // the points of this batch, and exp(-distance**2)
            let mut n = 0;
            while n < BATCH && done + n < max as usize {
                let x = self.yc[at(done + n)];
                let dist = if UP { x - y } else { y - x };
                if !(dist < self.atop) {
                    break;
                }
                p[n] = x;
                d[n] = dist;
                n += 1;
            }
            let full = n == BATCH;
            n -= n % V::N;
            for j in 0..n {
                e[j] = exp(-d[j] * d[j]);
            }
            for j in (0..n).step_by(V::N) {
                let k = at(done + j);
                let x = V::up(&p, j);
                let ex = V::up(&e, j);
                er = self.erfc.val_lanes(&d, j, ex);
                // XCCOLD of the point, DCOLD of the interval to it
                let (sg, dc) = if UP {
                    (V::up(self.xcc, k), V::up(self.dc, k - 1))
                } else {
                    (V::down(self.xcc, k), V::down(self.dc, k))
                };
                // (Y-X)*(Y+X) of the point and of the point before
                let yq = (vy - x) * (vy + x);
                let yb = yp.before(yq);
                let (g1, fb, fq);
                if H {
                    let x15 = x * x + v15;
                    let xpy = x + vy;
                    let a = vovpi * xpy * ex;
                    let b = vovpi * (xpy * (x15 + yb) + vy) * ex;
                    let q = vovpi * (xpy * (x15 + yq) + vy) * ex;
                    let (cb, cq) = ((vyya * yb + vyyb) * er, (vyya * yq + vyyb) * er);
                    (g1, fb, fq) = if UP { (vyya * er + a, cb + b, cq + q) } else { (vyya * er - a, cb - b, cq - q) };
                } else {
                    let a = vovpi * (x + vy) * ex;
                    let (cb, cq) = ((yb + v25) * er, (yq + v25) * er);
                    (g1, fb, fq) = if UP { (er, cb + a, cq + a) } else { (er, cb - a, cq - a) };
                }
                let t1 = sig.before(sg) * (g.before(g1) - g1);
                let t2 = dc * (f4.before(fq) - fb);
                sum = V::add_to(sum, t1, t2);
                (yp, g, f4, sig) = (yq, g1, fq, sg);
            }
            if n > 0 {
                (r.p, r.ex) = (p[n - 1], e[n - 1]);
                done += n;
            }
            if !full {
                break;
            }
        }
        if done > 0 {
            (r.sig, r.g, r.f4, r.er, r.sum) = (sig.last(), g.last(), f4.last(), er.last(), sum.get());
        }
        done as i32
    }

    /// `BROADH`: broadening for 8 < y <= 1000 (one tail).
    fn broadh(&self, y: f64, sigy: f64, heatm1: i32, heatm2: i32) -> f64 {
        let (zero, half, quart3, onep5, two, twop5) = (0.0f64, 0.5f64, 0.75f64, 1.5f64, 2.0f64, 2.5f64);
        let (ovpi, ovpi2, atop) = (self.ovpi, self.ovpi2, self.atop);
        let yy = y * y;
        let yya = yy + half;
        let yyb = twop5 * yy + quart3;
        let yyc = ovpi2 * y;
        let yyd = yyc * (yy + two);
        let mut dummy1 = zero;
        let mut dummy2 = zero;
        let mut a = y;
        let mut siga = sigy;
        let mut f2a = yya + yyc;
        let mut f4a = yyb + yyd;
        let hiheat = self.hiheat;
        let mut heater = heatm2;
        while heater <= hiheat + 1 {
            let mut r = Run { p: a, sig: siga, g: f2a, f4: f4a, sum: [dummy1, dummy2], er: 0.0, ex: 0.0 };
            let n = self.run::<true, true>(y, heater, hiheat - heater + 1, &mut r);
            if n > 0 {
                (a, siga, f2a, f4a, [dummy1, dummy2]) = (r.p, r.sig, r.g, r.f4, r.sum);
                heater += n;
                continue;
            }
            let (b, bmy);
            if heater > hiheat {
                bmy = atop;
                b = y + atop;
            } else {
                let b0 = self.yc(heater + 1);
                let bmy0 = b0 - y;
                if bmy0 > atop {
                    bmy = atop;
                    b = y + atop;
                } else {
                    bmy = bmy0;
                    b = b0;
                }
            }
            let bb1p5 = b * b + onep5;
            let bpy = b + y;
            let expbm = exp(-bmy * bmy);
            let erfcbm = self.erfc.val(bmy, expbm);
            let f2b = yya * erfcbm + ovpi * bpy * expbm;
            let mut yymaa = (y - a) * (y + a);
            dummy1 = dummy1 + siga * (f2a - f2b);
            if heater <= hiheat {
                let f4b = (yya * yymaa + yyb) * erfcbm + ovpi * (bpy * (bb1p5 + yymaa) + y) * expbm;
                dummy2 = dummy2 + self.dc(heater) * (f4a - f4b);
            }
            if bmy >= atop {
                break;
            }
            a = b;
            siga = self.xcc(heater + 1);
            f2a = f2b;
            yymaa = (y - a) * (y + a);
            f4a = (yya * yymaa + yyb) * erfcbm + ovpi * (bpy * (bb1p5 + yymaa) + y) * expbm;
            heater += 1;
        }
        // 30
        let cold1p = self.cold1p;
        if heatm1 <= cold1p {
            let adder = self.xcc(cold1p) * self.yc(cold1p) * (y - ovpi);
            if adder > 0.0 {
                dummy1 = dummy1 + adder;
            }
            return half * (dummy1 + dummy2) / yy;
        }
        let mut b = y;
        let mut sigb = sigy;
        let mut f2b = yya - yyc;
        let mut f4b = yyb - yyd;
        let mut heater = heatm1;
        let (mut erfcam, mut expam) = (0.0f64, 0.0f64);
        let mut ll = self.loheat;
        while ll <= heatm1 {
            let mut r = Run { p: b, sig: sigb, g: f2b, f4: f4b, sum: [dummy1, dummy2], er: 0.0, ex: 0.0 };
            let n = self.run::<true, false>(y, heater, heatm1 - ll + 1, &mut r);
            if n > 0 {
                (b, sigb, f2b, f4b, [dummy1, dummy2]) = (r.p, r.sig, r.g, r.f4, r.sum);
                (erfcam, expam) = (r.er, r.ex);
                heater -= n;
                ll += n;
                continue;
            }
            heater -= 1;
            let mut a = self.yc(heater);
            let mut yma = y - a;
            if yma > atop {
                yma = atop;
                a = y - atop;
            }
            let aa1p5 = a * a + onep5;
            let ypa = y + a;
            expam = exp(-yma * yma);
            erfcam = self.erfc.val(yma, expam);
            let f2a = yya * erfcam - ovpi * ypa * expam;
            let mut yymbb = (y - b) * (y + b);
            let f4a = (yya * yymbb + yyb) * erfcam - ovpi * (ypa * (aa1p5 + yymbb) + y) * expam;
            dummy1 = dummy1 + sigb * (f2b - f2a);
            dummy2 = dummy2 + self.dc(heater) * (f4b - f4a);
            if yma >= atop {
                return half * (dummy1 + dummy2) / yy;
            }
            b = a;
            sigb = self.xcc(heater);
            f2b = f2a;
            yymbb = (y - b) * (y + b);
            f4b = (yya * yymbb + yyb) * erfcam - ovpi * (ypa * (aa1p5 + yymbb) + y) * expam;
            ll += 1;
        }
        let adder = self.xcc(cold1p) * self.yc(cold1p) * (y * erfcam - ovpi * expam);
        if adder > 0.0 {
            dummy1 = dummy1 + adder;
        }
        half * (dummy1 + dummy2) / yy
    }

    /// `BROADS`: broadening for y > 1000.
    fn broads(&self, y: f64, sigy: f64, heatm1: i32, heatm2: i32) -> f64 {
        let (zero, half, one, twop5) = (0.0f64, 0.5f64, 1.0f64, 2.5f64);
        let (ovpi, ovpi2, atop) = (self.ovpi, self.ovpi2, self.atop);
        let yy = y * y;
        let yya = ovpi2 * y;
        let mut dummy1 = zero;
        let mut dummy2 = zero;
        let mut a = y;
        let mut siga = sigy;
        let mut erfcam = one;
        let mut f4a = twop5 + yya;
        let hiheat = self.hiheat;
        let mut heater = heatm2;
        while heater <= hiheat + 1 {
            let mut r = Run { p: a, sig: siga, g: erfcam, f4: f4a, sum: [dummy1, dummy2], er: 0.0, ex: 0.0 };
            let n = self.run::<false, true>(y, heater, hiheat - heater + 1, &mut r);
            if n > 0 {
                (a, siga, erfcam, f4a, [dummy1, dummy2]) = (r.p, r.sig, r.g, r.f4, r.sum);
                heater += n;
                continue;
            }
            let (b, bmy);
            if heater > hiheat {
                bmy = atop;
                b = y + atop;
            } else {
                let b0 = self.yc(heater + 1);
                let bmy0 = b0 - y;
                if bmy0 > atop {
                    bmy = atop;
                    b = y + atop;
                } else {
                    bmy = bmy0;
                    b = b0;
                }
            }
            let expbm = exp(-bmy * bmy);
            let erfcbm = self.erfc.val(bmy, expbm);
            let f2b = ovpi * (b + y) * expbm;
            dummy1 = dummy1 + siga * (erfcam - erfcbm);
            if heater <= hiheat {
                let f4b = ((y - a) * (y + a) + twop5) * erfcbm + f2b;
                dummy2 = dummy2 + self.dc(heater) * (f4a - f4b);
            }
            if bmy >= atop {
                break;
            }
            a = b;
            siga = self.xcc(heater + 1);
            erfcam = erfcbm;
            f4a = ((y - a) * (y + a) + twop5) * erfcbm + f2b;
            heater += 1;
        }
        let cold1p = self.cold1p;
        if heatm1 <= cold1p {
            let adder = self.xcc(cold1p) * self.yc(cold1p) * (y - ovpi) / yy;
            if adder > 0.0 {
                dummy1 = dummy1 + adder;
            }
            return half * (dummy1 + dummy2);
        }
        let mut b = y;
        let mut sigb = sigy;
        let mut erfcbm = one;
        let mut f4b = twop5 - yya;
        let mut heater = heatm1;
        let (mut erfcam, mut expam) = (0.0f64, 0.0f64);
        let mut ll = self.loheat;
        while ll <= heatm1 {
            let mut r = Run { p: b, sig: sigb, g: erfcbm, f4: f4b, sum: [dummy1, dummy2], er: 0.0, ex: 0.0 };
            let n = self.run::<false, false>(y, heater, heatm1 - ll + 1, &mut r);
            if n > 0 {
                (b, sigb, erfcbm, f4b, [dummy1, dummy2]) = (r.p, r.sig, r.g, r.f4, r.sum);
                (erfcam, expam) = (r.er, r.ex);
                heater -= n;
                ll += n;
                continue;
            }
            heater -= 1;
            let mut a = self.yc(heater);
            let mut yma = y - a;
            if yma > atop {
                yma = atop;
                a = y - atop;
            }
            expam = exp(-yma * yma);
            erfcam = self.erfc.val(yma, expam);
            let f2a = ovpi * (y + a) * expam;
            let f4a = ((y - b) * (y + b) + twop5) * erfcam - f2a;
            dummy1 = dummy1 + sigb * (erfcbm - erfcam);
            dummy2 = dummy2 + self.dc(heater) * (f4b - f4a);
            if yma >= atop {
                return half * (dummy1 + dummy2);
            }
            b = a;
            sigb = self.xcc(heater);
            erfcbm = erfcam;
            f4b = ((y - b) * (y + b) + twop5) * erfcam - f2a;
            ll += 1;
        }
        let adder = self.xcc(cold1p) * self.yc(cold1p) * (y * erfcam - ovpi * expam) / yy;
        if adder > 0.0 {
            dummy1 = dummy1 + adder;
        }
        half * (dummy1 + dummy2)
    }
}
