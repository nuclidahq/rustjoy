//! PREPRO `endfio.f` (version 2026-1): the ENDF/B card input and output,
//! the 11-column number forms and the small helpers that RECENT and SIGMA1
//! share. Each routine follows the Fortran statement by statement, so the
//! output is the same, byte for byte, as the codes built with gfortran.
//!
//! This is a separate port of endfio.f from the one in `endfio.rs`: SIGMA1
//! and RECENT were ported on their own and use this one.

use crate::ffmt;
use crate::fmath::{exp, log, log10, sqrt};
use crate::prustpro::fio::{self, PreproExit};
use std::cell::Cell;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::sync::OnceLock;

thread_local! {
    static ENDF: Cell<*mut Endf> = const { Cell::new(std::ptr::null_mut()) };
}

/// Record the I/O state, so that a run-time error can flush the files.
pub fn register(e: &mut Endf) {
    ENDF.with(|c| c.set(e as *mut _));
}

/// Flush the output files (before a run-time error stops the program).
pub fn flush_all() {
    ENDF.with(|c| {
        let p = c.get();
        if !p.is_null() {
            unsafe { (*p).flush() };
        }
    });
}

// ------------------------------------------------------------ tables --

struct Tabs {
    /// TENS(i) at [i + 99], made as in the Fortran (repeated *10 and /10)
    tens: [f64; 199],
    /// ROUNDER(i) of OUT9, OUT9G, OUT10 and OUT7 at [i + 99]
    rounder: [f64; 199],
}

fn tabs() -> &'static Tabs {
    static T: OnceLock<Tabs> = OnceLock::new();
    T.get_or_init(|| {
        let mut tens = [0.0f64; 199];
        let mut rounder = [0.0f64; 199];
        tens[99] = 1.0;
        for i in 1..=99usize {
            tens[99 + i] = tens[99 + i - 1] * 10.0;
            tens[99 - i] = tens[99 + 1 - i] / 10.0;
            rounder[99 + i] = 5.001e-05;
        }
        for i in -99..=-10i32 {
            rounder[(99 + i) as usize] = 5.001e-05;
        }
        for i in -9..=-4i32 {
            rounder[(99 + i) as usize] = 5.001e-06;
        }
        rounder[99 - 3] = 5.001e-07;
        rounder[99 - 2] = 5.001e-08;
        rounder[99 - 1] = 5.001e-09;
        rounder[99] = 5.001e-09;
        for i in 1..=8usize {
            rounder[99 + i] = 5.001e-09;
        }
        rounder[99 + 9] = 5.001e-06;
        Tabs { tens, rounder }
    })
}

#[inline]
fn tens(i: i32) -> f64 {
    tabs().tens[(i + 99) as usize]
}
#[inline]
fn rounder(i: i32) -> f64 {
    tabs().rounder[(i + 99) as usize]
}

const DIGITS: &[u8; 10] = b"0123456789";
const ZEROH: &[u8; 11] = b" 0.0       ";

/// Fortran `INTEGER = REAL` (truncation toward zero, as gfortran's cvttsd2si
/// for values in range).
#[inline]
fn ifix(x: f64) -> i32 {
    x as i32
}
#[inline]
fn kfix(x: f64) -> i64 {
    x as i64
}

// --------------------------------------------------- number to text --

/// `OUT9`: 11 columns, 9 digits in F form when 1e-3 < |x| < 1e9, else E form.
pub fn out9(zin: f64, field: &mut [u8]) {
    let t = tabs();
    let _ = t;
    let zlow = 1.0e-03f64;
    let zhigh = 1.0e+09f64;
    let tenth = 1.0e-01f64;
    let (inman4, inman5, inman6, inman8, inman9) = (10000i64, 100000i64, 1000000i64, 100000000i64, 1000000000i64);
    if zin.abs() <= 0.0 || zin.abs() < 1.0e-99 || zin.abs() > 1.0e+99 {
        field[..11].copy_from_slice(ZEROH);
        return;
    }
    let mut z;
    if zin < 0.0 {
        field[0] = b'-';
        z = -zin;
    } else {
        field[0] = b' ';
        z = zin;
    }
    let mut iexp = ifix(log10(z));
    if z < 1.0 {
        iexp -= 1;
    }
    if iexp.abs() > 97 {
        field[..11].copy_from_slice(ZEROH);
        return;
    }
    let mut zn;
    if zin < 0.0 {
        zn = z * tens(-iexp) + rounder(iexp);
    } else if z <= zlow || z >= zhigh {
        zn = z * tens(-iexp) + tenth * rounder(iexp);
    } else {
        zn = z * tens(-iexp) + rounder(iexp);
    }
    if zn == 1.0 {
    } else if zn > 1.0 {
        if zn >= 10.0 {
            iexp += 1;
            zn = zn / 10.0;
        }
    } else {
        iexp -= 1;
    }
    z = zn * tens(iexp);
    if !(z <= zlow || z >= zhigh) {
        let mut ipower = 8 - iexp;
        if iexp < 0 {
            ipower = 8;
        }
        let mut inmant = kfix(z * tens(ipower));
        if inmant >= inman9 {
            inmant = inman8;
            iexp += 1;
        }
        let mut idot = 3 + iexp;
        if idot <= 2 {
            idot = 2;
            inmant = kfix(z * 10.0 * tens(ipower));
        }
        field[(idot - 1) as usize] = b'.';
        let mut ii = 11;
        for _ in 2..=11 {
            if ii != idot {
                let innext = inmant / 10;
                let i3 = inmant - 10 * innext;
                field[(ii - 1) as usize] = DIGITS[i3 as usize];
                inmant = innext;
            }
            ii -= 1;
        }
        return;
    }
    // 160 -> 180: E form with 5 or 4 digits after the point
    e_form_180(field, zn, iexp, (inman4, inman5, inman6));
}

/// Statements 180-250 of OUT9 / OUT9G / OUT7 / OUT10 (point in column 3).
fn e_form_180(field: &mut [u8], zn: f64, iexp0: i32, m: (i64, i64, i64)) {
    let (inman4, inman5, inman6) = m;
    let mut iexp = iexp0;
    field[2] = b'.';
    let kdot = 3;
    let istart = 2;
    let id;
    let mut inmant;
    'blk: {
        if iexp.abs() < 10 {
            let id8 = 8;
            inmant = kfix(1.0e+05 * zn);
            if inmant < inman6 {
                id = id8;
                break 'blk;
            }
            inmant = inman5;
            iexp += 1;
            if iexp.abs() < 10 {
                id = id8;
                break 'blk;
            }
        }
        id = 7;
        inmant = kfix(1.0e+04 * zn);
        if inmant >= inman5 {
            inmant = inman4;
            iexp += 1;
        }
    }
    e_digits(field, inmant, iexp, id, kdot, istart);
}

/// Statements 200-250: the mantissa digits, 'E', the sign and the exponent.
fn e_digits(field: &mut [u8], mut inmant: i64, mut iexp: i32, id: i32, kdot: i32, istart: i32) {
    let mut iexps = id + 1;
    let mut ii = id;
    for _ in istart..=id {
        if ii != kdot {
            let innext = inmant / 10;
            let i3 = inmant - 10 * innext;
            field[(ii - 1) as usize] = DIGITS[i3 as usize];
            inmant = innext;
        }
        ii -= 1;
    }
    field[(iexps - 1) as usize] = b'E';
    iexps += 1;
    if iexp < 0 {
        iexp = -iexp;
        field[(iexps - 1) as usize] = b'-';
    } else {
        field[(iexps - 1) as usize] = b'+';
    }
    if iexp >= 10 {
        let kexp = iexp / 10;
        field[9] = DIGITS[kexp as usize];
        iexp %= 10;
    }
    field[10] = DIGITS[iexp as usize];
}

/// `OUT9G`: as OUT9, with the standard rounding for all values.
pub fn out9g(zin: f64, field: &mut [u8]) {
    let zlow = 1.0e-03f64;
    let zhigh = 1.0e+09f64;
    let (inman4, inman5, inman6, inman8, inman9) = (10000i64, 100000i64, 1000000i64, 100000000i64, 1000000000i64);
    if zin.abs() <= 0.0 || zin.abs() < 1.0e-99 || zin.abs() > 1.0e+99 {
        field[..11].copy_from_slice(ZEROH);
        return;
    }
    let mut z;
    if zin < 0.0 {
        field[0] = b'-';
        z = -zin;
    } else {
        field[0] = b' ';
        z = zin;
    }
    let mut iexp = ifix(log10(z));
    if z < 1.0 {
        iexp -= 1;
    }
    if iexp.abs() > 97 {
        field[..11].copy_from_slice(ZEROH);
        return;
    }
    let mut zn = z * tens(-iexp) + rounder(iexp);
    if zn == 1.0 {
    } else if zn > 1.0 {
        if zn >= 10.0 {
            iexp += 1;
            zn = zn / 10.0;
        }
    } else {
        iexp -= 1;
    }
    z = zn * tens(iexp);
    if !(z <= zlow || z >= zhigh) {
        let mut ipower = 8 - iexp;
        if iexp < 0 {
            ipower = 8;
        }
        let mut inmant = kfix(z * tens(ipower));
        if inmant >= inman9 {
            inmant = inman8;
            iexp += 1;
        }
        let mut idot = 3 + iexp;
        if idot <= 2 {
            idot = 2;
            inmant = kfix(z * 10.0 * tens(ipower));
        }
        field[(idot - 1) as usize] = b'.';
        let mut ii = 11;
        for _ in 2..=11 {
            if ii != idot {
                let innext = inmant / 10;
                let i3 = inmant - 10 * innext;
                field[(ii - 1) as usize] = DIGITS[i3 as usize];
                inmant = innext;
            }
            ii -= 1;
        }
        return;
    }
    e_form_180(field, zn, iexp, (inman4, inman5, inman6));
}

/// `OUT10`: positive values with 10 digits in F form (negative: OUT9).
pub fn out10(zin: f64, field: &mut [u8]) {
    let zlow = 1.0e-03f64;
    let zhigh = 1.0e+09f64;
    let tenth = 1.0e-01f64;
    let inman4 = 10000i64;
    let inman5 = 10 * inman4;
    let inman6 = 10 * inman5;
    let inman7 = 10 * inman6;
    let inman9 = 100 * inman7;
    let inman10 = 10 * inman9;
    if zin.abs() <= 0.0 || zin.abs() < 1.0e-99 || zin.abs() > 1.0e+99 {
        field[..11].copy_from_slice(ZEROH);
        return;
    }
    if zin < 0.0 {
        out9(zin, field);
        return;
    }
    field[0] = b' ';
    let mut z = zin;
    let mut iexp = ifix(log10(z));
    if iexp.abs() > 97 {
        field[..11].copy_from_slice(ZEROH);
        return;
    }
    if z < 1.0 {
        iexp -= 1;
    }
    let mut zn = if zin < 0.0 { z * tens(-iexp) + rounder(iexp) } else { z * tens(-iexp) + tenth * rounder(iexp) };
    if zn == 1.0 {
    } else if zn > 1.0 {
        if zn >= 10.0 {
            iexp += 1;
            zn = zn / 10.0;
        }
    } else {
        iexp -= 1;
    }
    z = zn * tens(iexp);
    if !(z <= zlow || z >= zhigh) {
        let mut ipower = 9 - iexp;
        if iexp < 0 {
            ipower = 9;
        }
        let mut inmant = kfix(z * tens(ipower));
        if inmant >= inman10 {
            inmant = inman9;
            iexp += 1;
        }
        let mut idot = 2 + iexp;
        if idot <= 1 {
            idot = 1;
            inmant = kfix(z * 10.0 * tens(ipower));
        }
        field[(idot - 1) as usize] = b'.';
        let mut ii = 11;
        for _ in 1..=11 {
            if ii != idot {
                let innext = inmant / 10;
                let i3 = inmant - 10 * innext;
                field[(ii - 1) as usize] = DIGITS[i3 as usize];
                inmant = innext;
            }
            ii -= 1;
        }
        return;
    }
    // 150: (zin is positive here)
    field[1] = b'.';
    let mut kdot = 2;
    let mut istart = 1;
    let mut id;
    let mut inmant;
    // labels 160 / 170 / 180 / 190 of the Fortran
    let mut lbl = if iexp.abs() >= 10 { 160 } else { 0 };
    loop {
        match lbl {
            0 => {
                id = 8;
                inmant = kfix(1.0e+06 * zn);
                if inmant < inman7 {
                    break;
                }
                inmant = inman6;
                iexp += 1;
                if iexp.abs() < 10 {
                    break;
                }
                lbl = 160;
            }
            160 => {
                id = 7;
                inmant = kfix(1.0e+05 * zn);
                if inmant < inman6 {
                    break;
                }
                inmant = inman5;
                iexp += 1;
                lbl = 170;
            }
            170 => {
                field[2] = b'.';
                kdot = 3;
                istart = 2;
                if iexp.abs() >= 10 {
                    lbl = 180;
                    continue;
                }
                id = 8;
                inmant = kfix(1.0e+05 * zn);
                if inmant < inman6 {
                    break;
                }
                inmant = inman5;
                iexp += 1;
                if iexp.abs() < 10 {
                    break;
                }
                lbl = 180;
            }
            _ => {
                id = 7;
                inmant = kfix(1.0e+04 * zn);
                if inmant >= inman5 {
                    inmant = inman4;
                    iexp += 1;
                }
                break;
            }
        }
    }
    e_digits(field, inmant, iexp, id, kdot, istart);
}

// --------------------------------------------------- rounding in core --

fn incore_common(zin: &mut f64, round: f64, ndig: i32) {
    if *zin == 0.0 {
        return;
    }
    let pzin = zin.abs();
    let mut iexp = ifix(log10(pzin));
    if pzin < 1.0 {
        iexp -= 1;
    }
    if iexp.abs() > 99 {
        return;
    }
    let mut znorm = pzin * tens(-iexp) + round;
    if znorm >= 10.0 {
        iexp += 1;
        znorm = 1.0;
    }
    let mut zz = znorm * tens(ndig - 1);
    let ii = kfix(zz);
    zz = ii as f64;
    if *zin < 0.0 {
        zz = -zz;
    }
    *zin = zz * tens(iexp - (ndig - 1));
}

/// `INCORE10`: round to 10 digits (positive), 9 digits (negative).
pub fn incore10(zin: &mut f64) {
    if *zin == 0.0 {
        return;
    }
    if *zin > 0.0 {
        let mut iexp = ifix(log10(*zin));
        if *zin < 1.0 {
            iexp -= 1;
        }
        if iexp.abs() > 99 {
            return;
        }
        let mut znorm = *zin * tens(-iexp) + 5.0e-10;
        if znorm >= 10.0 {
            iexp += 1;
            znorm = 1.0;
        }
        let mut z10 = znorm * tens(9);
        let i10 = kfix(z10);
        z10 = i10 as f64;
        *zin = z10 * tens(iexp - 9);
        return;
    }
    incore9(zin);
}

/// `INCORE9`: round to 9 digits.
pub fn incore9(zin: &mut f64) {
    incore_common(zin, 5.0e-09, 9);
}

/// `INCORE7`: round to 7 digits.
pub fn incore7(zin: &mut f64) {
    incore_common(zin, 5.0e-07, 7);
}

// --------------------------------------------------- text to number --

/// `IN9`: an 11-column field to a number, as the Fortran reads it.
/// `tty` gets the message for a field that is not a number.
pub fn in9(field: &[u8], tty: &mut dyn Write) -> f64 {
    let f = |j: usize| -> u8 {
        if j >= 1 && j <= 11 {
            field[j - 1]
        } else {
            b' '
        }
    };
    let mut i = 1usize;
    while i <= 11 && f(i) == b' ' {
        i += 1;
    }
    if i > 11 {
        return 0.0;
    }
    let mut sign = 1.0f64;
    if f(i) == b'-' {
        sign = -1.0;
        i += 1;
    } else if f(i) == b'+' {
        i += 1;
    }
    let mut x9in = 0.0f64;
    let mut ipt: i32 = -20;
    let mut imzero = 0;
    let mut j = i;
    let bad = |j: usize, tty: &mut dyn Write| -> f64 {
        let mut mess = [b' '; 11];
        if j >= 1 && j <= 11 {
            mess[j - 1] = b'*';
        }
        let mut s = Vec::new();
        s.push(b' ');
        s.extend_from_slice(&field[..11]);
        s.extend_from_slice(b"\n ");
        s.extend_from_slice(&mess);
        s.extend_from_slice(b"\n ERROR in Input Data...Translated as 0.\n");
        let _ = tty.write_all(&s);
        0.0
    };
    // 0: the mantissa loop; then 150 (end), 160/170/180/190 (exponent)
    let mut exp_at: Option<(usize, i32)> = None; // (first column of digits, sign)
    'mant: while j <= 11 {
        let c = f(j);
        if c.is_ascii_digit() {
            let k = (c - b'0') as i32;
            if ipt >= 0 {
                if k == 0 {
                    imzero += 1;
                    j += 1;
                    continue;
                }
                while imzero > 0 {
                    x9in = 10.0 * x9in;
                    ipt += 1;
                    imzero -= 1;
                }
            }
            x9in = 10.0 * x9in + k as f64;
            ipt += 1;
            j += 1;
            continue;
        }
        if c == b'.' {
            ipt = 0;
            j += 1;
            continue;
        }
        if c == b' ' {
            // 130: only an exponent may follow
            let i2 = j + 1;
            if i2 > 11 {
                break 'mant;
            }
            for jj in i2..=11 {
                let c = f(jj);
                if c == b' ' {
                    continue;
                }
                if c == b'e' || c == b'E' || c == b'd' || c == b'D' {
                    exp_at = Some(start_exp(&f, jj));
                    break 'mant;
                }
                if c == b'-' {
                    exp_at = Some((jj + 1, -1));
                    break 'mant;
                }
                if c == b'+' {
                    exp_at = Some((jj + 1, 1));
                    break 'mant;
                }
                return bad(jj, tty);
            }
            break 'mant;
        }
        if c == b'e' || c == b'E' || c == b'd' || c == b'D' {
            exp_at = Some(start_exp(&f, j));
            break 'mant;
        }
        if c == b'-' {
            exp_at = Some((j + 1, -1));
            break 'mant;
        }
        if c == b'+' {
            exp_at = Some((j + 1, 1));
            break 'mant;
        }
        return bad(j, tty);
    }
    match exp_at {
        None => {
            let mut e = x9in;
            if ipt > 0 {
                e = e / tens(ipt);
            }
            sign * e
        }
        Some((j0, isign)) => {
            let mut iexp = 0i32;
            for ii in j0..=11 {
                let c = f(ii);
                if c == b' ' {
                    continue;
                }
                if !c.is_ascii_digit() {
                    return bad(ii, tty);
                }
                iexp = 10 * iexp + (c - b'0') as i32;
            }
            let e = x9in;
            iexp = isign * iexp;
            if ipt > 0 {
                iexp -= ipt;
            }
            if iexp.abs() <= 99 {
                sign * e * tens(iexp)
            } else {
                0.0
            }
        }
    }
}

/// Statements 160-190 of IN9: after an 'E' or 'D' in column j.
fn start_exp(f: &dyn Fn(usize) -> u8, j: usize) -> (usize, i32) {
    let j1 = j + 1;
    let c = f(j1);
    if c == b'-' {
        return (j1 + 1, -1);
    }
    if c == b'+' {
        return (j1 + 1, 1);
    }
    (j1, 1)
}

// ------------------------------------------------------ interpolation --

/// `TERPIT`: interpolate between (x1,y1) and (x2,y2) with ENDF law interp.
pub fn terpit(x: f64, x1: f64, x2: f64, y1: f64, y2: f64, interp: i32) -> f64 {
    let oned = 1.0f64;
    let zerod = 0.0f64;
    if x == x1 {
        return y1;
    }
    if x == x2 {
        return y2;
    }
    if x1 == x2 || y1 == y2 {
        return y1;
    }
    let lin = || {
        let wt2 = (x - x1) / (x2 - x1);
        let wt1 = oned - wt2;
        wt2 * y2 + wt1 * y1
    };
    match interp {
        1 => y1,
        2 => lin(),
        3 => {
            if x <= zerod || x1 <= zerod || x2 <= zerod {
                return lin();
            }
            let wt2 = log(x / x1) / log(x2 / x1);
            let wt1 = oned - wt2;
            wt2 * y2 + wt1 * y1
        }
        4 => {
            if y1 <= zerod || y2 <= zerod {
                return lin();
            }
            let wt2 = (x - x1) / (x2 - x1);
            let wt1 = oned - wt2;
            exp(wt2 * log(y2) + wt1 * log(y1))
        }
        5 => {
            if x <= zerod || x1 <= zerod || x2 <= zerod {
                return lin();
            }
            if y1 <= zerod || y2 <= zerod {
                return lin();
            }
            let wt2 = log(x / x1) / log(x2 / x1);
            let wt1 = oned - wt2;
            exp(wt2 * log(y2) + wt1 * log(y1))
        }
        6 => {
            if x <= zerod || x1 <= zerod || x2 <= zerod {
                return lin();
            }
            if y1 <= zerod || y2 <= zerod {
                return lin();
            }
            let wt2 = (oned / sqrt(x) - oned / sqrt(x1)) / (oned / sqrt(x2) - oned / sqrt(x1));
            let wt1 = oned - wt2;
            exp(wt2 * log(x2 * y2) + wt1 * log(x1 * y1)) / x
        }
        // a computed GO TO out of range falls through to statement 10
        _ => y1,
    }
}

// ------------------------------------------------------------ names --

const ZATAB: &[u8; 236] = b"H HeLiBeB C N O F NeNaMgAlSiP S ClArK CaScTiV CrMnFeCoNiCuZnGaGeAsSeBrKrRbSrY ZrNbMoTcRuRhPdAgCdInSnSbTeI XeCsBaLaCePrNdPmSmEuGdTbDyHoErTmYbLuHfTaW ReOsIrPtAuHgTlPbBiPoAtRnFrRaAcThPaU NpPuAmCmBkCfEsFmMdNoLrRfDbSgBhHsMtDsRgCnNhFlMcLvTsOg";

/// `ZAHOL`: ZA to a 10-character name, such as "  26-Fe- 56".
pub fn zahol(za: i32, zabcd: &mut [u8]) {
    if za == 1 {
        zabcd[..10].copy_from_slice(b" Neutron  ");
        return;
    }
    if za == 99120 || za == 99125 {
        zabcd[..10].copy_from_slice(b"Fiss.Prod.");
        return;
    }
    if za == 0 {
        zabcd[..10].copy_from_slice(b" Photon   ");
        return;
    }
    for c in zabcd[..10].iter_mut() {
        *c = b' ';
    }
    let mut z = za / 1000;
    let mut a = za - 1000 * z;
    zabcd[3] = b'-';
    zabcd[6] = b'-';
    let mut skip_digits = false;
    if z > 0 && z <= 118 {
        zabcd[4] = ZATAB[(2 * (z - 1)) as usize];
        zabcd[5] = ZATAB[(2 * (z - 1) + 1) as usize];
    } else {
        zabcd[4] = b'?';
        zabcd[5] = b'?';
        if z < 0 || z > 999 {
            skip_digits = true;
        }
    }
    if !skip_digits {
        let mut ii = 3;
        for _ in 1..=3 {
            let nextz = z / 10;
            let kz = z - 10 * nextz;
            zabcd[ii - 1] = DIGITS[kz as usize];
            z = nextz;
            if z <= 0 {
                break;
            }
            ii -= 1;
        }
    }
    if a <= 0 {
        zabcd[7] = b'N';
        zabcd[8] = b'a';
        zabcd[9] = b't';
        return;
    }
    let mut idiv = 100;
    let mut imon = 0;
    let mut ii = 7;
    for _ in 1..=3 {
        let ia = a / idiv;
        if !(ia == 0 && imon == 0) {
            imon = 1;
            ii += 1;
            zabcd[ii - 1] = DIGITS[ia as usize];
        }
        a -= idiv * ia;
        idiv /= 10;
    }
}

/// `ZAHOLM`: ZAHOL, then 'm', 'n' or 'm#' for an isomer (12 characters).
pub fn zaholm(za: i32, liso: i32, zabcd: &mut [u8]) {
    for c in zabcd[..12].iter_mut() {
        *c = b' ';
    }
    zahol(za, zabcd);
    if liso <= 0 {
        return;
    }
    let mut i = 0usize;
    for k in (1..=10).rev() {
        if zabcd[k - 1] != b' ' {
            i = k;
            break;
        }
    }
    if i == 0 {
        return;
    }
    i += 1;
    zabcd[i - 1] = b'm';
    if liso == 2 {
        zabcd[i - 1] = b'n';
    }
    if liso > 9 {
        zabcd[i] = b'?';
    }
    if (3..=9).contains(&liso) {
        zabcd[i] = DIGITS[liso as usize];
    }
}

/// `NXTSEQ`
pub fn nxtseq(nnseq: i32) -> i32 {
    let mut nn = nnseq + 1;
    if nn == 100000 {
        nn = 1;
    }
    nn
}

// --------------------------------------------------- Fortran files --

/// A formatted input file read as records (lines).
pub struct InFile {
    data: std::sync::Arc<Vec<u8>>,
    pos: usize,
    pub unit: i32,
    path: String,
    /// A READ found the end of the file (gfortran's EOF marker)
    eof: bool,
}

impl InFile {
    pub fn open(path: &str, unit: i32) -> Option<InFile> {
        let p = path.trim_end();
        if fio::mem_active() {
            let data = fio::mem_read_file(p)?;
            return Some(InFile { data, pos: 0, unit, path: p.to_string(), eof: false });
        }
        let mut f = File::open(p).ok()?;
        let mut data = Vec::new();
        f.read_to_end(&mut data).ok()?;
        Some(InFile { data: std::sync::Arc::new(data), pos: 0, unit, path: p.to_string(), eof: false })
    }
    /// The next record, or None at the end of the file. A READ after the
    /// end of the file was found is a gfortran run-time error (an END=
    /// branch does not catch it).
    pub fn next(&mut self) -> Option<&[u8]> {
        crate::cancel::check();
        if self.pos >= self.data.len() {
            if self.eof {
                fatal(&format!(
                    "At line 0 of file endfio.f (unit = {}, file = '{}')\nFortran runtime error: Sequential READ or WRITE not allowed after EOF marker, possibly use REWIND or BACKSPACE",
                    self.unit, self.path
                ));
            }
            self.eof = true;
            return None;
        }
        let start = self.pos;
        let end = match self.data[start..].iter().position(|&c| c == b'\n') {
            Some(k) => start + k,
            None => self.data.len(),
        };
        self.pos = end + 1;
        let mut e = end;
        if e > start && self.data[e - 1] == b'\r' {
            e -= 1;
        }
        Some(&self.data[start..e])
    }
}

/// A record padded with blanks (Fortran PAD='YES').
pub struct Rec<'a>(pub &'a [u8]);

impl<'a> Rec<'a> {
    /// Columns [a, a+w) (0-based start), blank padded, as a byte array.
    pub fn col(&self, a: usize, w: usize, out: &mut [u8]) {
        for k in 0..w {
            out[k] = *self.0.get(a + k).unwrap_or(&b' ');
        }
    }
    /// An `Iw` field at 0-based column a.
    pub fn int(&self, a: usize, w: usize, unit: i32) -> i32 {
        let mut b = [b' '; 16];
        self.col(a, w, &mut b);
        match ffmt::read_i(&b[..w]) {
            Ok(v) => v,
            Err(_) => {
                fatal(&format!("At line ? of file fort.{}\nFortran runtime error: Bad value during integer read", unit))
            }
        }
    }
}

/// A Fortran run-time error: gfortran prints a message and exits with status 2.
pub fn fatal(msg: &str) -> ! {
    flush_all();
    if fio::mem_active() {
        std::panic::resume_unwind(Box::new(PreproExit::RuntimeError(msg.to_string())));
    }
    eprintln!("{}", msg);
    std::process::exit(2);
}

enum OutSink {
    File(BufWriter<File>),
    Mem { path: String, buf: Option<Vec<u8>> },
}

/// A formatted output file.
pub struct OutFile {
    w: OutSink,
}

impl Drop for OutFile {
    fn drop(&mut self) {
        self.flush();
    }
}

impl OutFile {
    pub fn create(path: &str) -> Option<OutFile> {
        let p = path.trim_end();
        if fio::mem_active() {
            fio::mem_create_empty_if_missing(p);
            return Some(OutFile { w: OutSink::Mem { path: p.to_string(), buf: Some(Vec::with_capacity(64 * 1024)) } });
        }
        let f = File::create(p).ok()?;
        Some(OutFile { w: OutSink::File(BufWriter::with_capacity(1 << 20, f)) })
    }
    pub fn write_raw(&mut self, s: &[u8]) {
        match &mut self.w {
            OutSink::File(w) => {
                let _ = w.write_all(s);
            }
            OutSink::Mem { path, buf } => {
                let b = buf.get_or_insert_with(|| {
                    fio::mem_read_file(path).map(|a| (*a).clone()).unwrap_or_else(|| Vec::with_capacity(64 * 1024))
                });
                b.extend_from_slice(s);
            }
        }
    }
    pub fn line(&mut self, s: &[u8]) {
        crate::cancel::check();
        match &mut self.w {
            OutSink::File(w) => {
                let _ = w.write_all(s);
                let _ = w.write_all(b"\n");
            }
            OutSink::Mem { path, buf } => {
                let b = buf.get_or_insert_with(|| {
                    fio::mem_read_file(path).map(|a| (*a).clone()).unwrap_or_else(|| Vec::with_capacity(64 * 1024))
                });
                b.extend_from_slice(s);
                b.push(b'\n');
            }
        }
    }
    pub fn text(&mut self, s: &str) {
        self.write_raw(s.as_bytes());
    }
    pub fn flush(&mut self) {
        match &mut self.w {
            OutSink::File(w) => {
                let _ = w.flush();
            }
            OutSink::Mem { path, buf } => {
                if let Some(b) = buf.take() {
                    fio::mem_write_file(path, b);
                }
            }
        }
    }
}

pub enum TtySink {
    Stdout(BufWriter<std::io::Stdout>),
    Mem,
}

impl Write for TtySink {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            TtySink::Stdout(w) => w.write(buf),
            TtySink::Mem => {
                fio::mem_write_tty(buf);
                Ok(buf.len())
            }
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            TtySink::Stdout(w) => w.flush(),
            TtySink::Mem => Ok(()),
        }
    }
}

/// An output line built from Fortran edit descriptors.
#[derive(Default)]
pub struct L(pub Vec<u8>);

impl L {
    pub fn new() -> L {
        L(Vec::with_capacity(96))
    }
    pub fn s(&mut self, t: &str) -> &mut Self {
        self.0.extend_from_slice(t.as_bytes());
        self
    }
    pub fn b(&mut self, t: &[u8]) -> &mut Self {
        self.0.extend_from_slice(t);
        self
    }
    /// `Iw`
    pub fn i(&mut self, v: i32, w: usize) -> &mut Self {
        let mut buf = [b' '; 16];
        ffmt::i_into(v, &mut buf[..w]);
        self.0.extend_from_slice(&buf[..w]);
        self
    }
    /// `nX`
    pub fn x(&mut self, n: usize) -> &mut Self {
        for _ in 0..n {
            self.0.push(b' ');
        }
        self
    }
    /// `n('...')`
    pub fn rep(&mut self, n: usize, t: &str) -> &mut Self {
        for _ in 0..n {
            self.0.extend_from_slice(t.as_bytes());
        }
        self
    }
    /// `Fw.d`
    pub fn f(&mut self, v: f64, w: usize, d: usize) -> &mut Self {
        self.0.extend_from_slice(ffmt::f(v, w, d).as_bytes());
        self
    }
    /// `1PDw.d`
    pub fn d1p(&mut self, v: f64, w: usize, d: usize) -> &mut Self {
        let t = ffmt::ep(v, w, d, 1).replace('E', "D");
        self.0.extend_from_slice(t.as_bytes());
        self
    }
    /// `Aw` of a character value of length len(t)
    pub fn a(&mut self, t: &[u8], w: usize) -> &mut Self {
        if w <= t.len() {
            self.0.extend_from_slice(&t[..w]);
        } else {
            self.x(w - t.len());
            self.0.extend_from_slice(t);
        }
        self
    }
    /// end of record ('/' or the end of the format)
    pub fn nl(&mut self) -> &mut Self {
        self.0.push(b'\n');
        self
    }
}

/// The value of the COMMON blocks HEADER and LEADER.
#[derive(Clone, Copy, Default, Debug)]
pub struct Card {
    pub c1: f64,
    pub c2: f64,
    pub l1: i32,
    pub l2: i32,
    pub n1: i32,
    pub n2: i32,
    pub mat: i32,
    pub mf: i32,
    pub mt: i32,
}

/// endfio's I/O state: the units of COMMON/ENDFIO/ and the COMMON blocks
/// that the endfio routines share with the codes.
pub struct Endf {
    pub inp: Option<InFile>,
    pub outp: Option<OutFile>,
    pub itape: Option<InFile>,
    pub otape: Option<OutFile>,
    /// the value of OTAPE (a unit number; output is off when <= 0)
    pub otape_unit: i32,
    pub tty: TtySink,
    /// COMMON/HEADER/
    pub h: Card,
    /// COMMON/LEADER/
    pub ld: Card,
    /// COMMON/COPC/CARD (columns 1-66)
    pub card: [u8; 66],
    /// COMMON/COPI/MFIELD
    pub mfield: [i32; 3],
    /// COMMON/LASTE/ELAST
    pub elast: f64,
    /// COMMON/FLAGS/MINUS3,IMPLUS
    pub minus3: i32,
    pub implus: i32,
    pointo_ipass: i32,
    conto_lastmat: i32,
    pub maxie: Maxie,
    pub codename: [u8; 8],
    timer_start: f32,
    timer_ipass: i32,
}

impl Drop for Endf {
    fn drop(&mut self) {
        let self_ptr = self as *mut Endf;
        ENDF.with(|c| {
            if c.get() == self_ptr {
                c.set(std::ptr::null_mut());
            }
        });
    }
}

#[derive(Default)]
pub struct Maxie {
    x: Vec<f64>,
    y: Vec<f64>,
    mat: Vec<i32>,
    mf: Vec<i32>,
    mt: Vec<i32>,
    n: usize,
    mypass: i32,
    mygoof: i32,
    xminimum: f64,
    xsmallest: f64,
    /// COMMON/emaxcom/xmaximum
    pub xmaximum: f64,
}

/// The CPU time of the process (s), as ETIME's user + system.
fn cpu_time() -> f32 {
    extern "C" {
        fn clock() -> std::os::raw::c_long;
    }
    // CLOCKS_PER_SEC: 1000000 in POSIX, 1000 in the Windows C runtime
    let per_sec = if cfg!(windows) { 1.0e3 } else { 1.0e6 };
    (unsafe { clock() } as f64 / per_sec) as f32
}

impl Endf {
    pub fn new(codename: &[u8; 8]) -> Endf {
        let tty = if fio::mem_active() {
            TtySink::Mem
        } else {
            TtySink::Stdout(BufWriter::with_capacity(1 << 16, std::io::stdout()))
        };
        Endf {
            inp: None,
            outp: None,
            itape: None,
            otape: None,
            otape_unit: 0,
            tty,
            h: Card::default(),
            ld: Card::default(),
            card: [b' '; 66],
            mfield: [0; 3],
            elast: 0.0,
            minus3: 0,
            implus: 0,
            pointo_ipass: 0,
            conto_lastmat: -100000,
            maxie: Maxie {
                x: vec![0.0; 1000],
                y: vec![0.0; 1000],
                mat: vec![0; 1000],
                mf: vec![0; 1000],
                mt: vec![0; 1000],
                ..Default::default()
            },
            codename: *codename,
            timer_start: 0.0,
            timer_ipass: 0,
        }
    }

    // ---- output helpers
    /// WRITE(OUTP,...)
    pub fn lst(&mut self, t: &L) {
        if let Some(o) = self.outp.as_mut() {
            o.write_raw(&t.0);
        }
    }
    /// WRITE(*,...)
    pub fn tty(&mut self, t: &L) {
        let _ = self.tty.write_all(&t.0);
    }
    /// WRITE(OUTP,...) and WRITE(*,...)
    pub fn both(&mut self, t: &L) {
        self.lst(t);
        self.tty(t);
    }
    fn otape_line(&mut self, t: &[u8]) {
        if let Some(o) = self.otape.as_mut() {
            o.line(t);
        }
    }
    pub fn flush(&mut self) {
        if let Some(o) = self.outp.as_mut() {
            o.flush();
        }
        if let Some(o) = self.otape.as_mut() {
            o.flush();
        }
        let _ = self.tty.flush();
    }

    // ---- reading ITAPE
    /// One record of ITAPE; at the end of the file, None.
    fn itape_rec(&mut self) -> Option<Vec<u8>> {
        self.itape.as_mut().and_then(|f| f.next().map(|r| r.to_vec()))
    }
    fn itape_rec_or_die(&mut self) -> Vec<u8> {
        match self.itape_rec() {
            Some(r) => r,
            None => fatal("Fortran runtime error: End of file"),
        }
    }

    /// FORMAT(22A1,4I11,I4,I2,I3) read: (c1, c2, l1, l2, n1, n2, mat, mf, mt)
    fn read_cont(&mut self, rec: &[u8]) -> Card {
        let r = Rec(rec);
        let u = 10;
        let mut f1 = [b' '; 11];
        let mut f2 = [b' '; 11];
        r.col(0, 11, &mut f1);
        r.col(11, 11, &mut f2);
        let l1 = r.int(22, 11, u);
        let l2 = r.int(33, 11, u);
        let n1 = r.int(44, 11, u);
        let n2 = r.int(55, 11, u);
        let mat = r.int(66, 4, u);
        let mf = r.int(70, 2, u);
        let mt = r.int(72, 3, u);
        let c1 = in9(&f1, &mut self.tty);
        let c2 = in9(&f2, &mut self.tty);
        Card { c1, c2, l1, l2, n1, n2, mat, mf, mt }
    }

    /// `CONTI`: read a CONT record into HEADER (MATH=-1 at the end of file).
    pub fn conti(&mut self) {
        match self.itape_rec() {
            None => {
                self.h.mat = -1;
                self.h.mf = 0;
                self.h.mt = 0;
            }
            Some(rec) => {
                let c = self.read_cont(&rec);
                self.h = c;
                fix0(&mut self.h);
            }
        }
    }

    fn cont_text(c: &Card, mat: i32, mf: i32, mt: i32) -> Vec<u8> {
        let mut f = [b' '; 22];
        out9(c.c1, &mut f[0..11]);
        out9(c.c2, &mut f[11..22]);
        let mut t = L::new();
        t.b(&f).i(c.l1, 11).i(c.l2, 11).i(c.n1, 11).i(c.n2, 11).i(mat, 4).i(mf, 2).i(mt, 3);
        t.0
    }

    /// `CONTO`: write HEADER as a CONT record (or a SEND line when MTH <= 0).
    pub fn conto(&mut self) {
        if self.otape_unit <= 0 {
            return;
        }
        if self.h.mt <= 0 {
            let (m, f) = (self.h.mat, self.h.mf);
            self.outs(m, f);
            return;
        }
        fix0(&mut self.h);
        if self.h.mat != self.conto_lastmat {
            self.conto_lastmat = self.h.mat;
        }
        let h = self.h;
        let t = Self::cont_text(&h, h.mat, h.mf, h.mt);
        self.otape_line(&t);
    }

    /// `CARDI`: read a CONT record (MAT, MF, MT go to LEADER).
    pub fn cardi(&mut self) -> Card {
        let rec = self.itape_rec_or_die();
        let mut c = self.read_cont(&rec);
        self.ld.mat = c.mat;
        self.ld.mf = c.mf;
        self.ld.mt = c.mt;
        fix0(&mut c);
        c
    }

    /// `CARDO`: write a CONT record with the MAT, MF, MT of HEADER.
    pub fn cardo(&mut self, c: &mut Card) {
        if self.otape_unit <= 0 {
            return;
        }
        if self.h.mt <= 0 {
            let (m, f) = (self.h.mat, self.h.mf);
            self.outs(m, f);
            return;
        }
        fix0(c);
        let h = self.h;
        let t = Self::cont_text(c, h.mat, h.mf, h.mt);
        self.otape_line(&t);
    }

    /// `CARDIO`: CARDI then CARDO.
    pub fn cardio(&mut self) -> Card {
        let mut c = self.cardi();
        self.cardo(&mut c);
        c
    }

    /// `TERPI`: read n1 (NBT, INT) pairs.
    pub fn terpi(&mut self, nbt: &mut [i32], int: &mut [i32], n1: i32) {
        // FORMAT(6I11), re-used for each 3 pairs
        let mut i = 0usize;
        let n = n1.max(0) as usize;
        while i < n {
            let rec = self.itape_rec_or_die();
            let r = Rec(&rec);
            for k in 0..3 {
                if i >= n {
                    break;
                }
                nbt[i] = r.int(22 * k, 11, 10);
                int[i] = r.int(22 * k + 11, 11, 10);
                i += 1;
            }
        }
    }

    /// `TERPO`: write n1 (NBT, INT) pairs.
    pub fn terpo(&mut self, nbt: &[i32], int: &[i32], n1: i32) {
        if self.otape_unit <= 0 {
            return;
        }
        let h = self.h;
        let mut i1 = 1;
        while i1 <= n1 {
            let mut i2 = i1 + 2;
            if i2 > n1 {
                i2 = n1;
            }
            let mut t = L::new();
            for ii in i1..=i2 {
                t.i(nbt[(ii - 1) as usize], 11).i(int[(ii - 1) as usize], 11);
            }
            t.x((22 * (3 - (i2 - i1 + 1))) as usize);
            t.i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
            self.otape_line(&t.0);
            i1 += 3;
        }
    }

    /// `TERPTEST`: check an interpolation table; stops on an error.
    pub fn terptest(&mut self, nbt: &[i32], int: &[i32], n1: i32, n2: i32, mypath: i32) {
        let maxterp = 100;
        let ld = self.ld;
        let head = |t: &mut L| {
            t.s(" ").rep(9, "ERROR===").s("ERROR==").nl();
        };
        let pairs = |t: &mut L| {
            t.s("      NBT  INT").nl();
            for k in 0..n1.max(0) as usize {
                t.i(nbt[k], 9).i(int[k], 5).nl();
            }
        };
        let mut t = L::new();
        let mut stop = true;
        'chk: {
            if n1 <= 0 {
                head(&mut t);
                t.s(" MAT/MF/MT/N1/N2=").i(ld.mat, 5).i(ld.mf, 3).i(ld.mt, 4).i(n1, 10).i(n2, 10).nl();
                t.s(" No Interpolation Law - N1 MUST be Positive").nl();
                break 'chk;
            }
            if n1 > maxterp {
                head(&mut t);
                t.s(" MAT/MF/MT/N1/N2=").i(ld.mat, 5).i(ld.mf, 3).i(ld.mt, 4).i(n1, 10).i(n2, 10).nl();
                t.s(" Interpolation Law N1 Exceeds Dimension").i(maxterp, 5).nl();
                break 'chk;
            }
            let mt_line = |t: &mut L| {
                t.s(" MAT/MF/MT/N2=").i(ld.mat, 5).i(ld.mf, 3).i(ld.mt, 4).i(n2, 10).nl();
            };
            if n2 < 2 {
                head(&mut t);
                mt_line(&mut t);
                t.s(" Point Count (N2) MUST be 2 or More").nl();
                pairs(&mut t);
                break 'chk;
            }
            if n2 != nbt[(n1 - 1) as usize] {
                head(&mut t);
                mt_line(&mut t);
                t.s(" Point Count (N2) and Interpolation Law do not Agree").nl();
                pairs(&mut t);
                break 'chk;
            }
            let mut nbtlast = 0;
            for k in 0..n1 as usize {
                let ik = int[k];
                if mypath == 0 {
                    if (1..=6).contains(&ik) || (11..=15).contains(&ik) || (21..=25).contains(&ik) {
                        continue;
                    }
                    head(&mut t);
                    mt_line(&mut t);
                    t.s(" Interpolation Law (INT) MUST be 1 to 6, 11 to 15, or 21 to 25").nl();
                    pairs(&mut t);
                    break 'chk;
                }
                if mypath == 1 && (ik < 1 || ik > 6) {
                    t.s(" ").rep(9, "WARNING=").s("WARNING").nl();
                    mt_line(&mut t);
                    t.s(" Interpolation Law (INT) Expected 1 to 6").nl();
                    pairs(&mut t);
                    stop = false;
                    break 'chk;
                }
                let lin_msg = |t: &mut L| {
                    t.s(" You MUST Linearize this data before using this code.").nl();
                    t.s(" We recommend to linearize ENDF formatted data use,").nl();
                    t.s(" LINEAR  for MF=3 Cross Sections.").nl();
                    t.s(" LEGEND  for MF=4 Angular Distributions.").nl();
                    t.s(" SPECTRA for MF=5 Energy Spectra.").nl();
                };
                if mypath == 2 && (ik < 1 || ik > 2) {
                    head(&mut t);
                    mt_line(&mut t);
                    t.s(" Interpolation Law (INT) MUST be 1 or 2").nl();
                    pairs(&mut t);
                    // the two WRITEs of FORMAT 150, then the two of 180
                    let a = std::mem::take(&mut t);
                    let mut m = L::new();
                    lin_msg(&mut m);
                    self.lst(&a);
                    self.tty(&a);
                    self.lst(&m);
                    self.tty(&m);
                    self.terptest_stop();
                }
                if mypath == 3 && ik != 2 {
                    head(&mut t);
                    mt_line(&mut t);
                    t.s(" Interpolation Law (INT) MUST be 2").nl();
                    pairs(&mut t);
                    let a = std::mem::take(&mut t);
                    let mut m = L::new();
                    lin_msg(&mut m);
                    self.lst(&a);
                    self.tty(&a);
                    self.lst(&m);
                    self.tty(&m);
                    self.terptest_stop();
                }
                if nbt[k] <= nbtlast {
                    head(&mut t);
                    mt_line(&mut t);
                    t.s(" Interpolation Boundary (NBT) MUST be in Ascending Order").nl();
                    pairs(&mut t);
                    break 'chk;
                }
                nbtlast = nbt[k];
            }
            return;
        }
        self.lst(&t);
        self.tty(&t);
        if stop {
            self.terptest_stop();
        }
    }

    fn terptest_stop(&mut self) -> ! {
        let mut t = L::new();
        t.s(" Execution Terminated").nl();
        self.lst(&t);
        self.tty(&t);
        self.enderror();
    }

    /// `POINTI`: read ixy (x, y) pairs; x must not decrease.
    pub fn pointi(&mut self, x: &mut [f64], y: &mut [f64], ixy: i32) {
        let okdiff = 1.0e-09f64;
        let n = ixy as usize;
        let mut i = 0usize;
        while i < n {
            let rec = self.itape_rec_or_die();
            let r = Rec(&rec);
            let mut fld = [b' '; 11];
            for k in 0..3 {
                if i >= n {
                    break;
                }
                r.col(22 * k, 11, &mut fld);
                x[i] = in9(&fld, &mut self.tty);
                r.col(22 * k + 11, 11, &mut fld);
                y[i] = in9(&fld, &mut self.tty);
                i += 1;
            }
        }
        for i in 0..n {
            if x[i] < self.elast {
                if !((self.elast - x[i]).abs() <= okdiff * self.elast) {
                    let mut f1 = [b' '; 11];
                    let mut f2 = [b' '; 11];
                    out9(self.elast, &mut f1);
                    out9(x[i], &mut f2);
                    let h = self.h;
                    let mut t = L::new();
                    t.x(2).rep(78, "-").nl();
                    t.i(h.mat, 5).i(h.mf, 3).i(h.mt, 4).nl();
                    t.s(" Energies Not in Ascending Energy Order").nl();
                    t.s("  Index      Energy").nl();
                    t.i(i as i32, 7).x(1).b(&f1).nl();
                    t.i(i as i32 + 1, 7).x(1).b(&f2).nl();
                    t.x(19).s(" Execution Terminated.").nl();
                    t.x(2).rep(78, "-").nl();
                    self.lst(&t);
                }
                x[i] = self.elast;
            }
            self.elast = x[i];
        }
    }

    /// `POINTO`: write ixy (x, y) pairs (MF=3: x with 10 digits).
    pub fn pointo(&mut self, x: &[f64], y: &[f64], ixy: i32) {
        if self.pointo_ipass == 0 {
            self.minus3 = 0;
            // as the Fortran (not a swap): both are 0 after this
            #[allow(clippy::almost_swapped)]
            {
                self.implus = self.minus3;
                self.minus3 = self.implus;
            }
            self.pointo_ipass = 1;
        }
        if self.otape_unit <= 0 || ixy <= 0 {
            return;
        }
        let h = self.h;
        let n = ixy as usize;
        let mut line = [b' '; 75];
        let mut tail = L::new();
        tail.i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
        line[66..75].copy_from_slice(&tail.0);
        let o = match self.otape.as_mut() {
            Some(o) => o,
            None => return,
        };
        let mut i1 = 0usize;
        while i1 < n {
            for c in line[..66].iter_mut() {
                *c = b' ';
            }
            let i2 = (i1 + 3).min(n);
            let mut k = 0usize;
            for ii in i1..i2 {
                if h.mf != 27 || h.mt != 506 {
                    if y[ii] < 0.0 {
                        self.minus3 += 1;
                    }
                }
                if y[ii] > 0.0 {
                    self.implus = 1;
                }
                if h.mf == 3 {
                    out10(x[ii], &mut line[11 * k..11 * k + 11]);
                } else {
                    out9g(x[ii], &mut line[11 * k..11 * k + 11]);
                }
                k += 1;
                out9g(y[ii], &mut line[11 * k..11 * k + 11]);
                k += 1;
            }
            o.line(&line);
            i1 += 3;
        }
    }

    /// `POINTO9`: as POINTO, x and y with OUT9G.
    pub fn pointo9(&mut self, x: &[f64], y: &[f64], ixy: i32) {
        if self.otape_unit <= 0 || ixy <= 0 {
            return;
        }
        let h = self.h;
        let n = ixy as usize;
        let mut i1 = 0usize;
        while i1 < n {
            let mut line = [b' '; 66];
            let i2 = (i1 + 3).min(n);
            let mut k = 0usize;
            for ii in i1..i2 {
                if h.mf != 27 || h.mt != 506 {
                    if y[ii] < 0.0 {
                        self.minus3 += 1;
                    }
                }
                if y[ii] > 0.0 {
                    self.implus = 1;
                }
                out9g(x[ii], &mut line[11 * k..11 * k + 11]);
                k += 1;
                out9g(y[ii], &mut line[11 * k..11 * k + 11]);
                k += 1;
            }
            let mut t = L::new();
            t.b(&line).i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
            self.otape_line(&t.0);
            i1 += 3;
        }
    }

    /// `LISTI`: read ix numbers, 6 to a line.
    pub fn listi(&mut self, x: &mut [f64], ix: i32) {
        let n = ix.max(0) as usize;
        let mut i = 0usize;
        while i < n {
            let rec = self.itape_rec_or_die();
            let r = Rec(&rec);
            let mut fld = [b' '; 11];
            for k in 0..6 {
                if i >= n {
                    break;
                }
                r.col(11 * k, 11, &mut fld);
                x[i] = in9(&fld, &mut self.tty);
                i += 1;
            }
        }
    }

    /// `LISTO`: write ix numbers, 6 to a line (MF=2: the first of a line
    /// with 10 digits).
    pub fn listo(&mut self, x: &[f64], ix: i32) {
        if self.otape_unit <= 0 || ix <= 0 {
            return;
        }
        let h = self.h;
        let n = ix as usize;
        let mut i1 = 0usize;
        while i1 < n {
            let mut line = [b' '; 66];
            let i2 = (i1 + 6).min(n);
            for (k, l) in (i1..i2).enumerate() {
                if h.mf == 2 && k == 0 {
                    out10(x[l], &mut line[0..11]);
                } else {
                    out9(x[l], &mut line[11 * k..11 * k + 11]);
                }
            }
            let mut t = L::new();
            t.b(&line).i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
            self.otape_line(&t.0);
            i1 += 6;
        }
    }

    /// `LISTO9`: as LISTO, with OUT9G.
    pub fn listo9(&mut self, x: &[f64], ix: i32) {
        if self.otape_unit <= 0 || ix <= 0 {
            return;
        }
        let h = self.h;
        let n = ix as usize;
        let mut i1 = 0usize;
        while i1 < n {
            let mut line = [b' '; 66];
            let i2 = (i1 + 6).min(n);
            for (k, l) in (i1..i2).enumerate() {
                out9g(x[l], &mut line[11 * k..11 * k + 11]);
            }
            let mut t = L::new();
            t.b(&line).i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
            self.otape_line(&t.0);
            i1 += 6;
        }
    }

    /// `LISTIO`
    pub fn listio(&mut self, x: &mut [f64], ix: i32) {
        self.listi(x, ix);
        self.listo(x, ix);
    }
    /// `LISTIO9`
    pub fn listio9(&mut self, x: &mut [f64], ix: i32) {
        self.listi(x, ix);
        self.listo9(x, ix);
    }

    /// `LISTSKIP`: skip the lines of ix numbers.
    pub fn listskip(&mut self, ix: i32) {
        let mut i = 1;
        while i <= ix {
            self.itape_rec_or_die();
            i += 6;
        }
    }

    /// `LINEIN`: read a line into CARD and MAT, MF, MT of HEADER.
    pub fn linein(&mut self) {
        let rec = self.itape_rec_or_die();
        let r = Rec(&rec);
        r.col(0, 66, &mut self.card);
        self.h.mat = r.int(66, 4, 10);
        self.h.mf = r.int(70, 2, 10);
        self.h.mt = r.int(72, 3, 10);
    }

    /// `LINEOUT`
    pub fn lineout(&mut self) {
        if self.otape_unit <= 0 {
            return;
        }
        let h = self.h;
        if h.mt <= 0 {
            self.outs(h.mat, h.mf);
            return;
        }
        let mut t = L::new();
        t.b(&self.card).i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
        self.otape_line(&t.0);
    }

    /// FORMAT(16A4,A2,I4,I2,I3) read into CARD and MFIELD
    fn read_copy(&mut self) {
        let rec = self.itape_rec_or_die();
        let r = Rec(&rec);
        r.col(0, 66, &mut self.card);
        self.mfield[0] = r.int(66, 4, 10);
        self.mfield[1] = r.int(70, 2, 10);
        self.mfield[2] = r.int(72, 3, 10);
    }
    fn write_copy(&mut self) {
        let mut t = L::new();
        t.b(&self.card).i(self.mfield[0], 4).i(self.mfield[1], 2).i(self.mfield[2], 3);
        self.otape_line(&t.0);
    }
    fn copy_one(&mut self) {
        self.read_copy();
        if self.otape_unit > 0 {
            if self.mfield[2] > 0 {
                self.write_copy();
            } else {
                let (m, f) = (self.mfield[0], self.mfield[1]);
                self.outs(m, f);
            }
        }
    }
    /// `COPYT`: copy to the end of the tape.
    pub fn copyt(&mut self) {
        loop {
            self.copy_one();
            if self.mfield[0] < 0 {
                return;
            }
        }
    }
    /// `COPYM`: copy to the end of the MAT.
    pub fn copym(&mut self) {
        loop {
            self.copy_one();
            if self.mfield[0] <= 0 {
                return;
            }
        }
    }
    /// `COPYF`: copy to the end of the MF.
    pub fn copyf(&mut self) {
        loop {
            self.copy_one();
            if self.mfield[1] <= 0 {
                return;
            }
        }
    }
    /// `COPYS`: copy to the end of the section.
    pub fn copys(&mut self) {
        loop {
            self.copy_one();
            if self.mfield[2] <= 0 {
                return;
            }
        }
    }
    /// `COPYL`: copy the tape label.
    pub fn copyl(&mut self) {
        self.read_copy();
        if self.otape_unit <= 0 {
            return;
        }
        if self.mfield[0] == 0 {
            self.mfield[0] = 7000;
        }
        self.mfield[1] = 0;
        self.mfield[2] = 0;
        self.write_copy();
    }
    /// `COPY1`: copy one line.
    pub fn copy1(&mut self) {
        self.copy_one();
    }

    /// `OUTT`
    pub fn outt(&mut self) {
        if self.otape_unit <= 0 {
            return;
        }
        let mut t = L::new();
        t.x(66).s("  -1 0  0");
        self.otape_line(&t.0);
    }
    /// `OUTM`
    pub fn outm(&mut self) {
        if self.otape_unit <= 0 {
            return;
        }
        let mut t = L::new();
        t.x(66).s("   0 0  0");
        self.otape_line(&t.0);
    }
    /// `OUTF`
    pub fn outf(&mut self, matout: i32) {
        if self.otape_unit <= 0 {
            return;
        }
        let mut t = L::new();
        t.x(66).i(matout, 4).s(" 0  0");
        self.otape_line(&t.0);
    }
    /// `OUTS`
    pub fn outs(&mut self, matout: i32, mfout: i32) {
        if self.otape_unit <= 0 {
            return;
        }
        let mut t = L::new();
        if mfout <= 0 {
            t.x(66).i(matout, 4).s(" 0  0");
        } else {
            t.x(66).i(matout, 4).i(mfout, 2).s("  0");
        }
        self.otape_line(&t.0);
    }

    fn skip_read(&mut self) {
        let rec = self.itape_rec_or_die();
        let r = Rec(&rec);
        self.mfield[0] = r.int(66, 4, 10);
        self.mfield[1] = r.int(70, 2, 10);
        self.mfield[2] = r.int(72, 3, 10);
    }
    /// `SKIPT`
    pub fn skipt(&mut self) {
        loop {
            self.skip_read();
            if self.mfield[0] < 0 {
                return;
            }
        }
    }
    /// `SKIPM`
    pub fn skipm(&mut self) {
        loop {
            self.skip_read();
            if self.mfield[0] <= 0 {
                return;
            }
        }
    }
    /// `SKIPF`
    pub fn skipf(&mut self) {
        loop {
            self.skip_read();
            if self.mfield[1] <= 0 {
                return;
            }
        }
    }
    /// `SKIPS`
    pub fn skips(&mut self) {
        loop {
            self.skip_read();
            if self.mfield[2] <= 0 {
                return;
            }
        }
    }
    /// `SKIPL` / `SKIP1`
    pub fn skip1(&mut self) {
        self.skip_read();
    }

    /// `HOLLYI`
    pub fn hollyi(&mut self, line66: &mut [u8]) {
        let rec = self.itape_rec_or_die();
        let r = Rec(&rec);
        r.col(0, 66, line66);
        // the I4,I2,I3 items are read with nothing to store them in
    }
    /// `HOLLYO`
    pub fn hollyo(&mut self, line66: &[u8]) {
        if self.otape_unit <= 0 {
            return;
        }
        let h = self.h;
        let mut t = L::new();
        t.b(&line66[..66]).i(h.mat, 4).i(h.mf, 2).i(h.mt, 3);
        self.otape_line(&t.0);
    }

    // ---- maxie
    /// `MAXIE0`
    pub fn maxie0(&mut self) {
        let m = &mut self.maxie;
        m.mypass = 1;
        m.n = 0;
        m.xmaximum = 0.0;
        m.xminimum = 0.0;
    }
    /// `MAXIE1`
    pub fn maxie1(&mut self, matm: i32, mfm: i32, mtm: i32) {
        let m = &mut self.maxie;
        if m.mypass <= 0 {
            m.mypass = 1;
            m.n = 0;
            m.xmaximum = 0.0;
            m.xminimum = 0.0;
        }
        if m.n < 999 {
            m.n += 1;
        }
        let k = m.n;
        m.mat[k] = matm;
        m.mf[k] = mfm;
        m.mt[k] = mtm;
        m.x[k] = 0.0;
        m.y[k] = 0.0;
    }
    /// `MAXIE2`
    pub fn maxie2(&mut self, xm: f64, ym: f64) {
        if xm <= 0.0 {
            return;
        }
        let m = &mut self.maxie;
        if m.mypass <= 0 {
            m.mypass = 1;
            m.n = 1;
            m.xmaximum = 0.0;
            m.xminimum = 0.0;
            m.mat[1] = 0;
            m.mf[1] = 0;
            m.mt[1] = 0;
        }
        let k = m.n;
        m.x[k] = xm;
        m.y[k] = ym;
        if m.mf[k] == 27 || m.mf[k] == 26 {
            m.y[k] = 0.0;
        }
    }
    /// `MAXIE3`
    pub fn maxie3(&mut self, itty: i32) {
        if self.maxie.mypass <= 0 || self.maxie.n == 0 {
            return;
        }
        let n = self.maxie.n;
        {
            let m = &mut self.maxie;
            m.xmaximum = 0.0;
            m.xminimum = 0.0;
            for imt in 1..=n {
                if m.x[imt] > m.xmaximum {
                    m.xmaximum = m.x[imt];
                }
                if m.y[imt] > 0.0 {
                    if m.xminimum <= 0.0 {
                        m.xminimum = m.x[imt];
                    } else if m.x[imt] < m.xminimum {
                        m.xminimum = m.x[imt];
                    }
                }
            }
            if m.xminimum <= 0.0 {
                for imt in 1..=n {
                    if m.x[imt] > m.xminimum {
                        m.xminimum = m.x[imt];
                    }
                }
            }
        }
        if self.maxie.xminimum <= 0.0 || self.maxie.xmaximum <= 0.0 {
            return;
        }
        let mut f2 = [b' '; 11];
        out9(self.maxie.xmaximum, &mut f2);
        let mut t = L::new();
        t.s(" ").rep(78, "-").nl();
        t.s(" All Cross Sections Read. Maximum Tabulated Energy = ").b(&f2).s(" eV").nl();
        t.s(" ").rep(78, "-").nl();
        self.lst(&t);
        if itty > 0 {
            self.tty(&t);
        }
        if self.maxie.xminimum >= self.maxie.xmaximum {
            return;
        }
        self.maxie.mygoof = 1;
        let mut t = L::new();
        t.s(" WARNING - The Following MTs Stop below the Maximum Tabulated Energy").nl();
        t.s(" ").rep(78, "-").nl();
        t.s("  MAT MF  MT  This MT     Maximum E").nl();
        t.s(" ").rep(78, "-").nl();
        self.lst(&t);
        if itty > 0 {
            self.tty(&t);
        }
        for imt in 1..=n {
            let m = &self.maxie;
            if m.y[imt] > 0.0 && m.x[imt] < m.xmaximum {
                let mut f1 = [b' '; 11];
                out9(m.x[imt], &mut f1);
                let mut t = L::new();
                t.i(m.mat[imt], 5).i(m.mf[imt], 3).i(m.mt[imt], 4).x(1).b(&f1).x(1).b(&f2).nl();
                self.lst(&t);
                if itty > 0 {
                    self.tty(&t);
                }
            }
        }
        let mut f1 = [b' '; 11];
        out9(self.maxie.xminimum, &mut f1);
        let mut t = L::new();
        t.s(" ").rep(78, "-").nl();
        t.s(" WARNING - Data between").b(&f1).s(" and ").b(&f2).s(" are NOT Reliable").nl();
        t.s(" ").rep(78, "-").nl();
        self.lst(&t);
        if itty > 0 {
            self.tty(&t);
        }
        let m = &mut self.maxie;
        if m.xsmallest <= 0.0 {
            m.xsmallest = m.xminimum;
        } else if m.xminimum < m.xsmallest {
            m.xsmallest = m.xminimum;
        }
    }
    /// `MAXIE4`
    pub fn maxie4(&mut self, jtty: i32) {
        let m = &self.maxie;
        if m.mypass <= 0 || m.mygoof <= 0 || m.xsmallest <= 0.0 {
            return;
        }
        let mut f1 = [b' '; 11];
        out9(m.xsmallest, &mut f1);
        let mut t = L::new();
        t.s(" ").rep(78, "-").nl();
        t.s(" WARNING - The ENDF Output is NOT Relialble above").b(&f1).s(" eV,").nl();
        t.s("           because it is NOT Consistently Defined for ALL MTs.").nl();
        t.s("           It is STRONGLY recommended that you NOT use this").nl();
        t.s("           data above this energy. If you need data up to").nl();
        t.s("           energies higher than this PLEASE correct the data").nl();
        t.s("           and only then try re-running this code.").nl();
        t.s(" ").rep(78, "-").nl();
        self.lst(&t);
        if jtty > 0 {
            self.tty(&t);
        }
    }

    // ---- timing and the end
    fn timeit() -> f32 {
        cpu_time()
    }
    /// `TIMER`: the first call starts the clock; later calls print the time.
    pub fn timer(&mut self) {
        let tnow = Self::timeit();
        if self.timer_ipass == 0 {
            self.timer_start = tnow;
        }
        self.timer_ipass += 1;
        if self.timer_ipass <= 1 {
            return;
        }
        let mut t = L::new();
        t.s(" ").rep(79, "=").nl();
        t.s(" ")
            .b(&self.codename.clone())
            .s(" Total Execution Time")
            .f((tnow - self.timer_start) as f64, 20, 2)
            .s(" Seconds")
            .nl();
        t.s(" ").rep(79, "=").nl();
        // FORMATs 10 and 20 are two WRITEs; the lines are the same
        self.lst(&t);
        if self.otape_unit > 0 {
            self.tty(&t);
        }
    }
    /// `TIMER1(SECONDS)`
    pub fn timer1(&mut self) -> f32 {
        Self::timeit() - self.timer_start
    }
    /// `TIMEMAT`
    pub fn timemat(&mut self) {
        let tnow = Self::timeit();
        let mut t = L::new();
        t.s(" ").rep(79, "=").nl();
        t.s(" ").s("     MAT").s(" Total Execution Time").f((tnow - self.timer_start) as f64, 20, 2).s(" Seconds").nl();
        t.s(" ").rep(79, "=").nl();
        self.lst(&t);
        if self.otape_unit > 0 {
            self.tty(&t);
        }
    }
    /// `TIMEERR`
    pub fn timeerr(&mut self) {
        let tnow = Self::timeit();
        let mut t = L::new();
        t.s(" ").rep(79, "=").nl();
        t.s(" ").s("   ERROR").s(" Total Execution Time").f((tnow - self.timer_start) as f64, 20, 2).s(" Seconds").nl();
        t.s(" ").rep(79, "=").nl();
        self.lst(&t);
        if self.otape_unit > 0 {
            self.tty(&t);
        }
    }
    /// `ENDIT`: print the time, close the files and stop.
    pub fn endit(&mut self) -> ! {
        self.timer();
        self.flush();
        if fio::mem_active() {
            std::panic::resume_unwind(Box::new(PreproExit::Ok));
        }
        fio::fpe_note();
        std::process::exit(0);
    }
    /// `ENDERROR`: as ENDIT after an error.
    pub fn enderror(&mut self) -> ! {
        self.timeerr();
        self.flush();
        if fio::mem_active() {
            std::panic::resume_unwind(Box::new(PreproExit::Error));
        }
        fio::fpe_note();
        std::process::exit(0);
    }
    /// Stop on an error without printing the timeerr banner (used by SIGMA1).
    pub fn enderror_silent(&mut self) -> ! {
        self.flush();
        if fio::mem_active() {
            std::panic::resume_unwind(Box::new(PreproExit::Error));
        }
        fio::fpe_note();
        std::process::exit(0);
    }

    /// `LIST2`
    pub fn list2(&mut self, res1: f64, res2: f64, ures1: f64, ures2: f64) {
        let mut t = L::new();
        t.s(" ").rep(79, "=").nl();
        t.s(" Resolved   Resonance Region Lowes Energy Limit").d1p(res1, 11, 4).s(" eV").nl();
        t.s(" Resolved   Resonance Region Upper Energy Limit").d1p(res2, 11, 4).s(" eV").nl();
        t.s(" Unresolved Resonance Region Lowes Energy Limit").d1p(ures1, 11, 4).s(" eV").nl();
        t.s(" Unresolved Resonance Region Upper Energy Limit").d1p(ures2, 11, 4).s(" eV").nl();
        t.s(" ").rep(79, "=").nl();
        self.lst(&t);
        if self.otape_unit > 0 {
            self.tty(&t);
        }
    }
}

/// `IF(IABS(L1).LE.0) L1=0` etc. (turns -0 into 0; a no-op for integers)
fn fix0(c: &mut Card) {
    if c.l1.abs() <= 0 {
        c.l1 = 0;
    }
    if c.l2.abs() <= 0 {
        c.l2 = 0;
    }
    if c.n1.abs() <= 0 {
        c.n1 = 0;
    }
    if c.n2.abs() <= 0 {
        c.n2 = 0;
    }
}

/// `HIGHEND`: end a table at y = 0 (adds a point or ends a step).
pub fn highend(x: &mut [f64], y: &mut [f64], nbt: &mut [i32], int: &[i32], n1: i32, n2: &mut i32) {
    let k = (*n2 - 1) as usize;
    if y[k] == 0.0 {
        return;
    }
    let j = (n1 - 1) as usize;
    if int[j] == 1 {
        if x[k] != x[k - 1] {
            y[k] = 0.0;
        } else {
            *n2 -= 1;
            y[(*n2 - 1) as usize] = 0.0;
            nbt[j] = *n2;
        }
        return;
    }
    *n2 += 1;
    let k = (*n2 - 1) as usize;
    x[k] = x[k - 1];
    y[k] = 0.0;
    nbt[j] = *n2;
}

/// COMMON/ERRORCOM/ of SETERROR.
#[derive(Default, Clone, Copy)]
pub struct ErrorCom {
    pub errxc3: f64,
    pub erminmax: f64,
    pub ermt2: f64,
    pub ermt102: f64,
    pub ersoft: f64,
    pub xclow: f64,
}

/// `SETERROR`
pub fn seterror(e: &mut ErrorCom, icode: i32) {
    if e.errxc3 <= 0.0 {
        e.errxc3 = 1.0e-3;
    }
    if e.xclow <= 0.0 {
        e.xclow = 1.0e-30;
    }
    if icode == 1 {
        e.erminmax = e.errxc3;
        e.ermt2 = e.errxc3;
        e.ermt102 = e.errxc3;
        e.ersoft = e.errxc3;
        return;
    }
    if icode > 1 {
        e.erminmax = 0.1 * e.errxc3;
        e.ermt2 = 0.8 * e.errxc3;
        e.ermt102 = 0.5 * e.errxc3;
        e.ersoft = 1.0e1 * e.errxc3;
        if e.errxc3 <= 1.0e-4 {
            e.ermt2 = e.errxc3;
            e.ermt102 = e.errxc3;
            if e.erminmax < 1.0e-5 {
                e.erminmax = 1.0e-5;
            }
            if e.ersoft > 1.0e-3 {
                e.ersoft = 1.0e-3;
            }
            if e.ersoft < e.errxc3 {
                e.ersoft = e.errxc3;
            }
        }
    }
}
