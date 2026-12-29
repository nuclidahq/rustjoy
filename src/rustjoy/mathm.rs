//! The parts of NJOY2016 `mathm.f90` that the ported modules use: `erfc`
//! (SLATEC derfc) with its helpers `csevl` and `initds`, `legndr`, and
//! `e1` and `gami` (with their SLATEC helpers) for the Madland-Nix spectrum.

use crate::endf::Ctx;
use crate::fmath::{exp, log, sqrt};
use crate::simd2::F2;
use std::sync::OnceLock;

include!("mathm_tables.rs");

struct ErfcInit {
    nterf: i32,
    nterfc: i32,
    nterc2: i32,
    xsml: f64,
    xmax: f64,
    sqeps: f64,
}

/// SLATEC `initds`. The Fortran adds `abs(real(os(i)))`: `real()` gives a
/// default (single precision) real, so each term is rounded to f32 first.
/// (Its message for a too-short series is never reached with these tables.)
fn initds(os: &[f64], nos: i32, eta: f64) -> i32 {
    let mut err = 0.0f64;
    let mut ii = 0;
    let mut i = 0;
    while err <= eta && ii < nos {
        ii += 1;
        i = nos + 1 - ii;
        err = err + ((os[(i - 1) as usize] as f32).abs() as f64);
    }
    i
}

/// SLATEC `dcsevl` as in mathm.f90 (its range checks never fail here).
fn csevl(x: f64, cs: &[f64], n: i32) -> f64 {
    let mut b1 = 0.0f64;
    let mut b0 = 0.0f64;
    let mut b2 = 0.0f64;
    let twox = 2.0 * x;
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        let ni = n + 1 - i;
        b0 = twox * b1 - b2 + cs[(ni - 1) as usize];
    }
    (b0 - b2) / 2.0
}

/// `csevl` at two points, side by side (the same operations for each).
fn csevl2(x: [f64; 2], cs: &[f64], n: i32) -> [f64; 2] {
    let mut b1 = [0.0f64; 2];
    let mut b0 = [0.0f64; 2];
    let mut b2 = [0.0f64; 2];
    let twox = [2.0 * x[0], 2.0 * x[1]];
    for &c in cs[..n as usize].iter().rev() {
        for k in 0..2 {
            b2[k] = b1[k];
            b1[k] = b0[k];
            b0[k] = twox[k] * b1[k] - b2[k] + c;
        }
    }
    [(b0[0] - b2[0]) / 2.0, (b0[1] - b2[1]) / 2.0]
}

fn init() -> &'static ErfcInit {
    static I: OnceLock<ErfcInit> = OnceLock::new();
    I.get_or_init(|| {
        let one = 1.0f64;
        let d1mach1 = f64::MIN_POSITIVE; // tiny(one)
        let d1mach3 = 2.0f64.powi(-53); // two**(-digits(one)), exact
        let eta = d1mach3 / 10.0;
        let sqrtpi = SQRTPI;
        let txmax = sqrt(-log(sqrtpi * d1mach1));
        ErfcInit {
            nterf: initds(&ERFCS, 21, eta),
            nterfc: initds(&ERFCCS, 59, eta),
            nterc2: initds(&ERC2CS, 49, eta),
            xsml: -sqrt(-log(sqrtpi * d1mach3)),
            xmax: txmax - log(txmax) / (2.0 * txmax) - one / 10.0,
            sqeps: sqrt(2.0 * d1mach3),
        }
    })
}

const SQRTPI: f64 = 1.77245385090551602729816748334115e0;

/// Complementary error function, as `erfc` in NJOY2016 mathm.f90.
pub fn erfc(x: f64) -> f64 {
    erfc_e(x, None)
}

/// What is left of `erfc(x)` once the branch is chosen: either the value,
/// or a Chebyshev series `csevl(arg, table, n)` and how to finish it.
enum ErfcPart {
    Done(f64),
    /// erfc = 1 - x*(1 + cs)
    Small { x: f64, arg: f64 },
    /// erfc = pre*(1/2 + cs), then 2 - erfc when x < 0
    Large { x: f64, pre: f64, arg: f64, mid: bool },
}

fn erfc_part(c: &ErfcInit, x: f64, emx2: Option<f64>) -> ErfcPart {
    let one = 1.0f64;
    if x <= c.xsml {
        ErfcPart::Done(2.0)
    } else if x <= c.xmax {
        let mut y = x.abs();
        if y <= one {
            if y < c.sqeps {
                ErfcPart::Done(1.0 - 2.0 * x / SQRTPI)
            } else {
                ErfcPart::Small { x, arg: 2.0 * x * x - 1.0 }
            }
        } else {
            y = y * y;
            let pre = emx2.unwrap_or_else(|| exp(-y)) / x.abs();
            if y <= 4.0 * one {
                ErfcPart::Large { x, pre, arg: (8.0 / y - 5.0) / 3.0, mid: true }
            } else {
                ErfcPart::Large { x, pre, arg: 8.0 / y - 1.0, mid: false }
            }
        }
    } else {
        ErfcPart::Done(0.0)
    }
}

/// The table and the number of terms of a part's series.
fn erfc_series(c: &ErfcInit, p: &ErfcPart) -> Option<(f64, &'static [f64], i32)> {
    match *p {
        ErfcPart::Done(_) => None,
        ErfcPart::Small { arg, .. } => Some((arg, &ERFCS[..], c.nterf)),
        ErfcPart::Large { arg, mid: true, .. } => Some((arg, &ERC2CS[..], c.nterc2)),
        ErfcPart::Large { arg, mid: false, .. } => Some((arg, &ERFCCS[..], c.nterfc)),
    }
}

fn erfc_finish(p: &ErfcPart, cs: f64) -> f64 {
    match *p {
        ErfcPart::Done(v) => v,
        ErfcPart::Small { x, .. } => 1.0 - x * (1.0 + cs),
        ErfcPart::Large { x, pre, .. } => {
            let erfc = pre * (1.0 / 2.0 + cs);
            if x < 0.0 {
                2.0 - erfc
            } else {
                erfc
            }
        }
    }
}

/// `erfc`, with exp(-x*x) given when the caller has it (the same value that
/// erfc would compute: |x|*|x| and x*x are the same number).
pub fn erfc_e(x: f64, emx2: Option<f64>) -> f64 {
    let c = init();
    let p = erfc_part(c, x, emx2);
    let cs = match erfc_series(c, &p) {
        Some((arg, tab, n)) => csevl(arg, tab, n),
        None => 0.0,
    };
    erfc_finish(&p, cs)
}

/// `erfc_e` at two points. When both use the same series, the two
/// recurrences run side by side (each is a chain of dependent operations,
/// so two chains take about the time of one). Each value gets exactly the
/// operations of `erfc_e`.
pub fn erfc_e2(x: [f64; 2], emx2: [Option<f64>; 2]) -> [f64; 2] {
    let c = init();
    let p = [erfc_part(c, x[0], emx2[0]), erfc_part(c, x[1], emx2[1])];
    let s = [erfc_series(c, &p[0]), erfc_series(c, &p[1])];
    let cs = match s {
        [Some((a0, t0, n0)), Some((a1, t1, n1))] if n0 == n1 && std::ptr::eq(t0, t1) => csevl2([a0, a1], t0, n0),
        _ => [
            s[0].map_or(0.0, |(a, t, n)| csevl(a, t, n)),
            s[1].map_or(0.0, |(a, t, n)| csevl(a, t, n)),
        ],
    };
    [erfc_finish(&p[0], cs[0]), erfc_finish(&p[1], cs[1])]
}

/// `legndr`: Legendre polynomials at x by recursion; p(l+1) = P_l(x).
/// (p(1) and p(2) are always set.)
pub fn legndr(x: f64, p: &mut [f64], np: i32) {
    // p is 1-based in the Fortran: p(k) is p[k-1]
    p[0] = 1.0;
    p[1] = x;
    if np < 2 {
        return;
    }
    let (mut p0, mut p1) = (1.0f64, x);
    for (i, p) in (2..).zip(&mut p[2..=np as usize]) {
        let g = x * p1;
        let h = g - p0;
        (p0, p1) = (p1, h + g - h / i as f64);
        *p = p1;
    }
}

/// `legndr` at two points at once (the same operations for each).
pub fn legndr2(x: F2, p: &mut [F2], np: i32) {
    p[0] = F2::splat(1.0);
    p[1] = x;
    if np < 2 {
        return;
    }
    let (mut p0, mut p1) = (p[0], x);
    for (i, p) in (2..).zip(&mut p[2..=np as usize]) {
        let g = x * p1;
        let h = g - p0;
        (p0, p1) = (p1, h + g - h / F2::splat(i as f64));
        *p = p1;
    }
}

/// The SLATEC machine constants used by mathm.f90.
const D1MACH3: f64 = 1.1102230246251565e-16; // two**(-digits(one)) = 2**-53
const D1MACH4: f64 = 2.220446049250313e-16; // two**(1-digits(one)) = 2**-52

struct E1Init {
    ntae10: i32,
    ntae11: i32,
    ntae12: i32,
    nte11: i32,
    nte12: i32,
    ntae13: i32,
    ntae14: i32,
    xmax: f64,
}

fn e1_init() -> &'static E1Init {
    static I: OnceLock<E1Init> = OnceLock::new();
    I.get_or_init(|| {
        let eta = D1MACH3 / 10.0;
        let xmaxt = -log(f64::MIN_POSITIVE);
        E1Init {
            ntae10: initds(&AE10CS, 50, eta),
            ntae11: initds(&AE11CS, 60, eta),
            ntae12: initds(&AE12CS, 41, eta),
            nte11: initds(&E11CS, 29, eta),
            nte12: initds(&E12CS, 25, eta),
            ntae13: initds(&AE13CS, 50, eta),
            ntae14: initds(&AE14CS, 64, eta),
            xmax: xmaxt - log(xmaxt),
        }
    })
}

/// `e1`: the exponential integral E1(x) (SLATEC de1), as in mathm.f90.
pub fn e1(c: &mut Ctx, x: f64) -> f64 {
    let t = e1_init();
    let one = 1.0f64;
    let zero = 0.0f64;
    let c1 = 0.6875e0f64;
    if x <= -32.0 * one {
        let xx = 64.0 / x + 1.0;
        exp(-x) / x * (1.0 + csevl(xx, &AE10CS, t.ntae10))
    } else if x <= -8.0 * one {
        let xx = (64.0 / x + 5.0) / 3.0;
        exp(-x) / x * (1.0 + csevl(xx, &AE11CS, t.ntae11))
    } else if x <= -4.0 * one {
        let xx = 16.0 / x + 3.0;
        exp(-x) / x * (1.0 + csevl(xx, &AE12CS, t.ntae12))
    } else if x <= -one {
        let xx = (2.0 * x + 5.0) / 3.0;
        -log(-x) + csevl(xx, &E11CS, t.nte11)
    } else if x <= one {
        if x == zero {
            c.error("e1", "x is 0", " ");
        }
        (-log(x.abs()) - c1 + x) + csevl(x, &E12CS, t.nte12)
    } else if x <= 4.0 * one {
        let xx = (8.0 / x - 5.0) / 3.0;
        exp(-x) / x * (1.0 + csevl(xx, &AE13CS, t.ntae13))
    } else if x <= t.xmax {
        let xx = 8.0 / x - 1.0;
        exp(-x) / x * (1.0 + csevl(xx, &AE14CS, t.ntae14))
    } else {
        0.0
    }
}

/// `gami`: the incomplete gamma function (SLATEC dgami).
pub fn gami(c: &mut Ctx, a: f64, x: f64) -> f64 {
    let zero = 0.0f64;
    if a <= zero {
        c.error("gami", "a must be gt zero", " ");
    }
    if x < zero {
        c.error("gami", "x must be ge zero", " ");
    }
    let mut gami = 0.0;
    if x != zero {
        let factor = exp(dlngam(c, a) + a * log(x));
        gami = factor * dgamit(c, a, x);
    }
    gami
}

/// Fortran `aint`.
fn aint(x: f64) -> f64 {
    x.trunc()
}

/// Fortran `sign(a,b)`.
fn fsign(a: f64, b: f64) -> f64 {
    if b >= 0.0 && !(b == 0.0 && b.is_sign_negative()) {
        a.abs()
    } else {
        -a.abs()
    }
}

/// SLATEC `dlgams`.
fn dlgams(c: &mut Ctx, x: f64, dlgam: &mut f64, sgngam: &mut f64) {
    let zero = 0.0f64;
    let two = 2.0f64;
    let tenth = 0.1e0f64;
    *dlgam = dlngam(c, x);
    *sgngam = 1.0;
    if x > zero {
        return;
    }
    let intx = ((-aint(x)) % two + tenth) as i32;
    if intx == 0 {
        *sgngam = -1.0;
    }
}

/// The values that the gamma functions get from the machine constants. The
/// Fortran calculates them again in each call.
struct GammaInit {
    /// `xmax` of `dlngam`.
    lngam_xmax: f64,
    /// `nalgm` and `xmax` of `d9lgmc`.
    nalgm: i32,
    lgmc_xmax: f64,
    /// `ngam`, `xmin` and `xmax` of `dgamma`.
    ngam: i32,
    xmin: f64,
    xmax: f64,
    /// `alneps` of `dgamit`.
    alneps: f64,
    /// `bot` of `d9gmit`.
    bot: f64,
}

fn gamma_init() -> &'static GammaInit {
    static INIT: OnceLock<GammaInit> = OnceLock::new();
    INIT.get_or_init(|| {
        let (xmin, xmax) = dgamlm();
        let temp = 1.0 / log(f64::MAX);
        GammaInit {
            lngam_xmax: temp * f64::MAX,
            nalgm: initds(&ALGMCS, 15, D1MACH3),
            lgmc_xmax: exp((log(f64::MAX / 12.0)).min(-log(12.0 * f64::MIN_POSITIVE))),
            ngam: initds(&GAMCS, 42, D1MACH3 / 10.0),
            xmin,
            xmax,
            alneps: -log(D1MACH3),
            bot: log(f64::MIN_POSITIVE),
        }
    })
}

/// SLATEC `dlngam`. The arguments of the Madland-Nix spectrum are always the
/// same three, so those values are kept.
fn dlngam(c: &mut Ctx, x: f64) -> f64 {
    static HALVES: OnceLock<[f64; 3]> = OnceLock::new();
    let i = if x == 1.5 {
        0
    } else if x == 2.5 {
        1
    } else if x == 3.5 {
        2
    } else {
        return dlngam_any(c, x);
    };
    HALVES.get_or_init(|| [1.5, 2.5, 3.5].map(|x| dlngam_any(c, x)))[i]
}

fn dlngam_any(c: &mut Ctx, x: f64) -> f64 {
    let sq2pil = 0.91893853320467274178032973640562e0f64;
    let sqpi2l = 0.225791352644727432363097614947441e0f64;
    let pi = 3.14159265358979323846264338327950e0f64;
    let zero = 0.0f64;
    let one = 1.0f64;
    let xmax = gamma_init().lngam_xmax;
    let dxrel = sqrt(D1MACH4);
    let y = x.abs();
    let z = (2.0 * x - 1.0) / 2.0;
    if y <= 10.0 * one {
        log(dgamma(c, x).abs())
    } else {
        if y > xmax {
            c.error("dlngam", "abs(x) so big dlngam overflows", " ");
        }
        if x > zero {
            sq2pil + z * log(x) - x + d9lgmc(c, y)
        } else {
            let sinpiy = crate::fmath::sin(pi * y).abs();
            if sinpiy == zero {
                c.error("dlngam", "x is a negative integer", " ");
            }
            if ((x - aint(z)) / x).abs() < dxrel {
                c.mess("dlngam", "answer lt half precision because x too near", "negative integer");
            }
            sqpi2l + z * log(y) - x - log(sinpiy) - d9lgmc(c, y)
        }
    }
}

/// SLATEC `d9lgit`.
fn d9lgit(c: &mut Ctx, a: f64, x: f64, algap1: f64) -> f64 {
    let zero = 0.0f64;
    let eps = D1MACH3 / 2.0;
    let sqeps = sqrt(D1MACH4);
    if x <= zero || a < x {
        c.error("d9lgit", "x should be gt 0.0 and le a", " ");
    }
    let ax = a + x;
    let a1x = ax + 1.0;
    let mut r = 0.0f64;
    let mut p = 1.0f64;
    let mut s = p;
    let mut k = 0;
    while p.abs() >= eps * s {
        k += 1;
        if k > 200 {
            c.error("d9lgit", "no convergence in 200 terms of continued fraction", " ");
        }
        let fk = k as f64;
        let t = (a + fk) * x * (1.0 + r);
        r = t / ((ax + fk) * (a1x + fk) - t);
        p = r * p;
        s = s + p;
    }
    let hstar = 1.0 - x * s / a1x;
    if hstar < sqeps {
        c.mess("d9lgit", "result less than half precision", " ");
    }
    -x - algap1 - log(hstar)
}

/// SLATEC `d9lgmc`.
fn d9lgmc(c: &mut Ctx, x: f64) -> f64 {
    let one = 1.0f64;
    let nalgm = gamma_init().nalgm;
    let xbig = 1.0 / sqrt(D1MACH4);
    let xmax = gamma_init().lgmc_xmax;
    if x < 10.0 * one {
        c.error("d9lgmc", "x must be ge 10", " ");
    }
    if x < xmax {
        let mut d = 1.0 / (12.0 * x);
        if x < xbig {
            let q = 10.0 / x;
            let xx = 2.0 * (q * q) - 1.0;
            d = csevl(xx, &ALGMCS, nalgm) / x;
        }
        d
    } else {
        0.0
    }
}

/// SLATEC `dgamit`: Tricomi's form of the incomplete gamma function.
#[allow(unused_assignments)]
fn dgamit(c: &mut Ctx, a: f64, x: f64) -> f64 {
    let zero = 0.0f64;
    let one = 1.0f64;
    let alneps = gamma_init().alneps;
    let sqeps = sqrt(D1MACH4);
    if x < zero {
        c.error("dgamit", "x is negative", " ");
    }
    let mut alx = 0.0f64;
    if x != zero {
        alx = log(x);
    }
    let mut sga = 1.0f64;
    if a != zero {
        sga = fsign(one, a);
    }
    let ainta = aint(a + sga / 2.0);
    let aeps = a - ainta;
    let (mut algap1, mut sgngam) = (0.0f64, 0.0f64);
    if x <= zero {
        let mut d = 0.0;
        if ainta > zero || aeps != zero {
            d = dgamr(c, a + 1.0);
        }
        d
    } else if x <= one {
        if a >= -one / 2.0 || aeps != zero {
            dlgams(c, a + 1.0, &mut algap1, &mut sgngam);
        }
        d9gmit(c, a, x, algap1, sgngam, alx)
    } else if a >= x {
        let y = dlngam(c, a + 1.0);
        let t = d9lgit(c, a, x, y);
        exp(t)
    } else {
        let alng = d9lgic(c, a, x, alx);
        // evaluate dgamit in terms of log (dgamic (a, x))
        let mut h = 1.0f64;
        if aeps == zero && ainta <= zero {
            let t = -a * alx + log(h.abs());
            fsign(exp(t), h)
        } else {
            dlgams(c, a + 1.0, &mut algap1, &mut sgngam);
            let mut t = log(a.abs()) + alng - algap1;
            if t > alneps {
                t = t - a * alx;
                -sga * sgngam * exp(t)
            } else {
                if t > -alneps {
                    h = 1.0 - sga * sgngam * exp(t);
                }
                if h.abs() <= sqeps {
                    c.mess("dgamit", "result lt half precision", " ");
                }
                t = -a * alx + log(h.abs());
                fsign(exp(t), h)
            }
        }
    }
}

/// SLATEC `dgamlm`: the smallest and the largest argument of `dgamma`. (Its
/// two messages for no convergence after 10 steps cannot occur: nothing here
/// depends on the input.)
fn dgamlm() -> (f64, f64) {
    let (mut xmin, mut xmax);
    let one = 1.0f64;
    let c1 = 0.2258e0f64;
    let c2 = 0.9189e0f64;
    let mut xold = 0.0f64;
    let alnsml = log(f64::MIN_POSITIVE);
    xmin = -alnsml;
    while (xmin - xold).abs() >= one / 200.0 {
        xold = xmin;
        let xln = log(xmin);
        xmin = xmin - xmin * ((xmin + one / 2.0) * xln - xmin - c1 + alnsml) / (xmin * xln + one / 2.0);
    }
    xmin = -xmin + one / 100.0;
    let alnbig = log(f64::MAX);
    xmax = alnbig;
    while (xmax - xold).abs() >= one / 200.0 {
        xold = xmax;
        let xln = log(xmax);
        xmax = xmax - xmax * ((xmax - one / 2.0) * xln - xmax + c2 - alnbig) / (xmax * xln - one / 2.0);
    }
    xmax = xmax - one / 100.0;
    (xmin.max(-xmax + 1.0), xmax)
}

/// SLATEC `dgamma`: the complete gamma function.
fn dgamma(c: &mut Ctx, x: f64) -> f64 {
    let pi = 3.14159265358979323846264338327950e0f64;
    let sq2pil = 0.91893853320467274178032973640562e0f64;
    let zero = 0.0f64;
    let one = 1.0f64;
    let c1 = 0.9375e0f64;
    let &GammaInit { ngam, xmin, xmax, .. } = gamma_init();
    let dxrel = sqrt(D1MACH4);

    let mut y = x.abs();
    let mut dgamma;
    if y <= 10.0 * one {
        // compute gamma(x) for -xbnd .le. x .le. xbnd.  reduce interval
        //  and find gamma(1+y) for 0.0 .le. y .lt. 1.0 first of all.
        let mut n = x as i32;
        if x < zero {
            n -= 1;
        }
        y = x - n as f64;
        n -= 1;
        let xx = 2.0 * y - 1.0;
        dgamma = c1 + csevl(xx, &GAMCS, ngam);
        if n < 0 {
            n = -n;
            if x == zero {
                c.error("dgamma", "x is 0", " ");
            }
            if x < zero && x + n as f64 - 2.0 == zero {
                c.error("dgamma", "x is a negative integer", " ");
            }
            if x < -one / 2.0 && ((x - aint(x - one / 2.0)) / x).abs() < dxrel {
                c.mess("dgamma", "answer lt half precision because x too near", " negative integer");
            }
            for i in 1..=n {
                dgamma = dgamma / (x + i as f64 - 1.0);
            }
        } else if n > 0 {
            for i in 1..=n {
                dgamma = (y + i as f64) * dgamma;
            }
        }
    } else {
        // gamma(x) for abs(x) .gt. 10.0.  recall y = abs(x).
        if x > xmax {
            c.error("dgamma", "x so big gamma overflows", " ");
        }
        dgamma = 0.0;
        if x >= xmin {
            dgamma = exp((y - one / 2.0) * log(y) - y + sq2pil + d9lgmc(c, y));
            if x <= zero {
                if ((x - aint(x - one / 2.0)) / x).abs() < dxrel {
                    c.mess("dgamma", "answer lt half precision, x too near", " negative integer");
                }
                let sinpiy = crate::fmath::sin(pi * y);
                if sinpiy == zero {
                    c.error("dgamma", "x is a negative integer", " ");
                }
                dgamma = -pi / (y * sinpiy * dgamma);
            }
        }
    }
    dgamma
}

/// SLATEC `dgamr`: the reciprocal of the gamma function.
fn dgamr(c: &mut Ctx, x: f64) -> f64 {
    let zero = 0.0f64;
    let one = 1.0f64;
    if x <= zero && aint(x) == x {
        return 0.0;
    }
    if x.abs() <= 10.0 * one {
        1.0 / dgamma(c, x)
    } else {
        let (mut alngx, mut sgngx) = (0.0f64, 0.0f64);
        dlgams(c, x, &mut alngx, &mut sgngx);
        sgngx * exp(-alngx)
    }
}

/// SLATEC `d9gmit`: Tricomi's incomplete gamma function for small x.
fn d9gmit(c: &mut Ctx, a: f64, x: f64, algap1: f64, sgngam: f64, alx: f64) -> f64 {
    let _ = alx;
    let zero = 0.0f64;
    let one = 1.0f64;
    let eps = D1MACH3 / 2.0;
    let bot = gamma_init().bot;
    if x <= zero {
        c.error("d9gmit", "x should be gt 0", " ");
    }
    let mut ma = (a + one / 2.0) as i32;
    if a < zero {
        ma = (a - one / 2.0) as i32;
    }
    let aeps = a - ma as f64;
    let mut ae = a;
    if a < -one / 2.0 {
        ae = aeps;
    }
    let mut t = 1.0f64;
    let mut te = ae;
    let mut s = t;
    let mut k = 0;
    while t.abs() >= eps * s.abs() {
        k += 1;
        if k > 200 {
            c.error("d9gmit", "no convergence in 200 terms of taylor-s series", " ");
        }
        let fk = k as f64;
        te = -x * te / fk;
        t = te / (ae + fk);
        s = s + t;
    }
    if a >= -one / 2.0 {
        let algs = -algap1 + log(s);
        exp(algs)
    } else {
        let mut algs = -dlngam(c, 1.0 + aeps) + log(s);
        s = 1.0;
        let m = -ma - 1;
        if m != 0 {
            t = 1.0;
            k = 0;
            while t.abs() >= eps * s.abs() && k < m {
                k += 1;
                t = x * t / (aeps - (m + 1 - k) as f64);
                s = s + t;
            }
        }
        let mut d = 0.0;
        algs = -(ma as f64) * log(x) + algs;
        if s == zero || aeps == zero {
            d = exp(algs);
        } else {
            let sgng2 = sgngam * fsign(one, s);
            let alg2 = -x - algap1 + log(s.abs());
            if alg2 > bot {
                d = sgng2 * exp(alg2);
            }
            if algs > bot {
                d = d + exp(algs);
            }
        }
        d
    }
}

/// SLATEC `d9lgic`: the log complementary incomplete gamma function
/// for large x and a .le. x.
fn d9lgic(c: &mut Ctx, a: f64, x: f64, alx: f64) -> f64 {
    let eps = D1MACH3 / 2.0;
    let xpa = x + 1.0 - a;
    let xma = x - 1.0 - a;
    let mut r = 0.0f64;
    let mut p = 1.0f64;
    let mut s = p;
    let mut k = 0;
    while p.abs() >= eps * s {
        k += 1;
        if k > 300 {
            c.error("d9lgic", "no convergence in 300 terms of continued fraction", " ");
        }
        let fk = k as f64;
        let t = fk * (a - fk) * (1.0 + r);
        r = -t / ((xma + 2.0 * fk) * (xpa + 2.0 * fk) + t);
        p = r * p;
        s = s + p;
    }
    a * alx - x + log(s / xpa)
}

#[cfg(test)]
mod tests {
    use crate::kernels::check;
    use super::*;

    #[test]
    fn as_the_fortran() {
        let mut c = Ctx::new(crate::fio::Io::detached());
        check("mathm.legndr", |i, r| {
            let m = i.pick(0, 20);
            let x = i.flat(-1.0, 1.0);
            let mut p = [0.0; 22];
            legndr(x, &mut p, m);
            r.puts(&p[..=m as usize]);
        });
        check("mathm.e1", |i, r| r.put(e1(&mut c, i.mag(-12, 6))));
        check("mathm.gami", |i, r| {
            let a = i.flat(0.5, 3.0);
            let x = i.mag(-8, 5);
            r.put(gami(&mut c, a, x));
        });
        check("mathm.erfc", |i, r| r.put(erfc(i.flat(-7.0, 27.0))));
    }
}
