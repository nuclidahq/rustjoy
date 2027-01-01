//! Fortran formatted-I/O editing, matching libgfortran.
//!
//! Output: `Iw`, `Fw.d` (with `kP` scale factor), `Ew.d` (with `kP`), `Aw`.
//! Input:  `Iw`, `Fw.d`/`Ew.d` (blank-null mode, which is gfortran's default).
//!
//! All decimal conversions are exact and round-half-even on exact ties, which
//! is what both libgfortran (via glibc printf) and Rust's formatter do.

#![allow(dead_code)]

/// The text of one edited field: on the stack, unless it is very wide. A
/// module can write millions of fields, and a heap string for each takes
/// longer than some of the conversions.
#[derive(Clone)]
pub struct Text(Kept);

#[derive(Clone)]
enum Kept {
    /// ASCII characters, and how many
    Short([u8; SHORT], u8),
    Long(String),
}

const SHORT: usize = 30;

impl Text {
    /// A field of `w` characters, which `put` writes.
    #[inline]
    pub(crate) fn of(w: usize, put: impl FnOnce(&mut [u8])) -> Text {
        if w <= SHORT {
            let mut b = [b' '; SHORT];
            put(&mut b[..w]);
            assert!(b.is_ascii());
            Text(Kept::Short(b, w as u8))
        } else {
            let mut b = vec![b' '; w];
            put(&mut b);
            Text(Kept::Long(String::from_utf8(b).unwrap()))
        }
    }
}

impl std::ops::Deref for Text {
    type Target = str;
    #[inline]
    fn deref(&self) -> &str {
        match &self.0 {
            // SAFETY: `of` checked that the characters are ASCII.
            Kept::Short(b, n) => unsafe { std::str::from_utf8_unchecked(&b[..*n as usize]) },
            Kept::Long(s) => s,
        }
    }
}

impl std::fmt::Display for Text {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.pad(self)
    }
}

impl std::fmt::Debug for Text {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Debug::fmt(&**self, f)
    }
}

impl Default for Text {
    fn default() -> Text {
        Text(Kept::Short([b' '; SHORT], 0))
    }
}

impl From<&str> for Text {
    fn from(s: &str) -> Text {
        match s.len() <= SHORT && s.is_ascii() {
            true => Text::of(s.len(), |b| b.copy_from_slice(s.as_bytes())),
            false => Text(Kept::Long(s.to_string())),
        }
    }
}

impl From<String> for Text {
    fn from(s: String) -> Text {
        Text(Kept::Long(s))
    }
}

impl From<Text> for String {
    fn from(t: Text) -> String {
        match t.0 {
            Kept::Long(s) => s,
            _ => (*t).to_string(),
        }
    }
}

/// A line of several fields.
impl FromIterator<Text> for String {
    fn from_iter<I: IntoIterator<Item = Text>>(fields: I) -> String {
        let mut s = String::with_capacity(88);
        s.extend(fields);
        s
    }
}

impl Extend<Text> for String {
    fn extend<I: IntoIterator<Item = Text>>(&mut self, fields: I) {
        for f in fields {
            self.push_str(&f);
        }
    }
}

impl AsRef<[u8]> for Text {
    fn as_ref(&self) -> &[u8] {
        self.as_bytes()
    }
}

impl AsRef<str> for Text {
    fn as_ref(&self) -> &str {
        self
    }
}

impl PartialEq<str> for Text {
    fn eq(&self, other: &str) -> bool {
        **self == *other
    }
}

impl PartialEq<&str> for Text {
    fn eq(&self, other: &&str) -> bool {
        **self == **other
    }
}

impl PartialEq<String> for Text {
    fn eq(&self, other: &String) -> bool {
        **self == **other
    }
}

/// Small stack buffer used to build one edited field without heap
/// allocation. `push` reports overflow; callers then use the `_ref` code.
struct Buf {
    b: [u8; 96],
    n: usize,
    over: bool,
}

impl Buf {
    #[inline]
    fn new() -> Buf {
        Buf { b: [0; 96], n: 0, over: false }
    }
    #[inline]
    fn push(&mut self, c: u8) {
        if self.n < self.b.len() {
            self.b[self.n] = c;
            self.n += 1;
        } else {
            self.over = true;
        }
    }
    #[inline]
    fn bytes(&self) -> &[u8] {
        &self.b[..self.n]
    }
}

impl std::fmt::Write for Buf {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        for &c in s.as_bytes() {
            self.push(c);
        }
        if self.over { Err(std::fmt::Error) } else { Ok(()) }
    }
}

// ------------------------------------------------------------------
// Exact decimal digits with integer arithmetic. These give the same
// digits as Rust's `{:.*e}` and `{:.*}` (exact value, round half to even)
// without its general-purpose machinery; when a value needs more than 128
// bits they return None and the callers use the formatter.

/// ax = m*2^e for a finite ax >= 0.
#[inline]
fn decompose(ax: f64) -> (u64, i32) {
    let b = ax.to_bits();
    let ex = ((b >> 52) & 0x7ff) as i32;
    let fr = b & ((1u64 << 52) - 1);
    if ex == 0 {
        (fr, -1074)
    } else {
        (fr | (1u64 << 52), ex - 1075)
    }
}

const POW10: [u128; 39] = {
    let mut t = [1u128; 39];
    let mut i = 1;
    while i < 39 {
        t[i] = t[i - 1] * 10;
        i += 1;
    }
    t
};

/// floor(m*2^e*10^s) and where the remainder r lies: 0 if r=0, 1 if
/// 0<r<1/2, 2 if r=1/2, 3 if r>1/2. None if it does not fit in u128.
#[inline]
fn scaled(m: u64, e: i32, s: i32) -> Option<(u128, u8)> {
    if m == 0 {
        return Some((0, 0));
    }
    let cmp = |r: u128, den: u128| -> u8 {
        if r == 0 {
            0
        } else {
            // den < 2^127, so 2r does not overflow
            match (2 * r).cmp(&den) {
                std::cmp::Ordering::Less => 1,
                std::cmp::Ordering::Equal => 2,
                std::cmp::Ordering::Greater => 3,
            }
        }
    };
    if s >= 0 {
        let p = *POW10.get(s as usize)?;
        let num = (m as u128).checked_mul(p)?;
        if e >= 0 {
            if e >= 127 || num.leading_zeros() <= e as u32 {
                return None;
            }
            return Some((num << e, 0));
        }
        let sh = (-e) as u32;
        if sh >= 127 {
            return None;
        }
        let den = 1u128 << sh;
        Some((num >> sh, cmp(num & (den - 1), den)))
    } else {
        let p = *POW10.get((-s) as usize)?;
        let (num, den) = if e >= 0 {
            if e >= 127 || (m as u128).leading_zeros() <= e as u32 {
                return None;
            }
            ((m as u128) << e, p)
        } else {
            let sh = (-e) as u32;
            if sh >= 127 || p.leading_zeros() <= sh + 1 {
                return None;
            }
            (m as u128, p << sh)
        };
        if den >= 1u128 << 126 {
            return None;
        }
        Some((num / den, cmp(num % den, den)))
    }
}

#[inline]
fn round_even(q: u128, f: u8) -> u128 {
    if f == 3 || (f == 2 && q & 1 == 1) {
        q + 1
    } else {
        q
    }
}

/// The n significant digits of a finite ax > 0 as Rust's `{:.(n-1)e}`
/// gives them: (q, k) with 10^(n-1) <= q < 10^n and exponent k.
fn sci_digits(ax: f64, n: usize) -> Option<(u64, i32)> {
    if !(1..=19).contains(&n) || !(ax > 0.0) || !ax.is_finite() {
        return None;
    }
    let (m, e) = decompose(ax);
    let lo = POW10[n - 1];
    let hi = POW10[n];
    let mut k = ax.log10().floor() as i32;
    for _ in 0..4 {
        let s = n as i32 - 1 - k;
        let (q, f) = scaled(m, e, s)?;
        if q < lo {
            k -= 1;
            continue;
        }
        if q >= hi {
            k += 1;
            continue;
        }
        let mut q = round_even(q, f);
        if q == hi {
            q = lo;
            k += 1;
        }
        return Some((q as u64, k));
    }
    None
}

/// Rust's `{:.dd}` of a finite ax >= 0 into b.
fn fixed_digits(ax: f64, dd: usize, b: &mut Buf) -> bool {
    if !ax.is_finite() || dd > 38 {
        return false;
    }
    let (m, e) = decompose(ax);
    let q = match scaled(m, e, dd as i32) {
        Some((q, f)) => round_even(q, f),
        None => return false,
    };
    let mut dg = [0u8; 40];
    let mut nd = 0;
    let mut v = q;
    while v > 0 {
        dg[nd] = b'0' + (v % 10) as u8;
        v /= 10;
        nd += 1;
    }
    // digits most significant first: dg[nd-1] .. dg[0]
    let digit = |j: usize| -> u8 { if j < nd { dg[j] } else { b'0' } };
    let nint = if nd > dd { nd - dd } else { 1 };
    for j in (dd..dd + nint).rev() {
        b.push(digit(j));
    }
    if dd > 0 {
        b.push(b'.');
        for j in (0..dd).rev() {
            b.push(digit(j));
        }
    }
    !b.over
}

/// Right-justify `s` in a field of width w (stars if it does not fit).
#[inline]
fn rjust_bytes(s: &[u8], w: usize) -> Text {
    Text::of(w, |dst| rjust_into(s, dst))
}

fn stars(w: usize) -> Text {
    Text::of(w, |dst| dst.fill(b'*'))
}

/// `Iw`.
pub fn i(v: i32, w: usize) -> Text {
    Text::of(w, |dst| i_into(v, dst))
}

/// `I0`.
pub fn i0(v: i32) -> String {
    v.to_string()
}

/// Characters as a `String` with one `char` (up to U+00FF) for each byte. A
/// Fortran character is a byte, and text does not have to be UTF-8: with this
/// the lengths, the cuts and the bytes are those of the Fortran. [`bytes`]
/// gives the bytes again.
pub fn text(b: &[u8]) -> String {
    match std::str::from_utf8(b) {
        Ok(s) if b.is_ascii() => s.to_string(),
        _ => b.iter().map(|&c| char::from(c)).collect(),
    }
}

/// The bytes of a string from [`text`]: one for each `char`.
pub fn bytes(s: &str) -> std::borrow::Cow<'_, [u8]> {
    if s.is_ascii() {
        s.as_bytes().into()
    } else {
        s.chars().map(|c| c as u32 as u8).collect()
    }
}

/// Such a text for the caller: UTF-8, with U+FFFD for bytes that are not.
pub fn utf8(s: &str) -> String {
    String::from_utf8_lossy(&bytes(s)).into_owned()
}

/// Fortran `trim`: `s` without the blanks at its end, and only the blanks
/// (`str::trim_end` also removes U+00A0 and U+0085, which are bytes of text
/// here).
pub fn trim(s: &str) -> &str {
    s.trim_end_matches(' ')
}

/// The first `n` characters of `s`.
pub fn cut(s: &str, n: usize) -> &str {
    s.char_indices().nth(n).map_or(s, |(i, _)| &s[..i])
}

/// `Aw` output of a string (Fortran semantics: if the string is longer than w,
/// the leftmost w characters are written; if shorter, it is right-justified).
pub fn a(s: &str, w: usize) -> String {
    a_ref(s, w)
}

/// `kP,Fw.d`. Same rules as `fp_ref` (the digits come from Rust's exact
/// decimal conversion in both); only the string handling differs.
fn fp_core(x: f64, w: usize, d: usize, k: i32) -> Option<Buf> {
    use std::fmt::Write;
    let neg = x.is_sign_negative();
    let ax = x.abs();
    let dd = (d as i32 + k).max(0) as usize;
    let mut raw = Buf::new();
    if !fixed_digits(ax, dd, &mut raw) {
        raw = Buf::new();
        if write!(raw, "{:.*}", dd, ax).is_err() {
            return None;
        }
    }
    let raw = raw.bytes();
    // body: the decimal string with the point moved right by k
    let mut body = Buf::new();
    if k == 0 {
        for &c in raw {
            body.push(c);
        }
    } else {
        let p = raw.iter().position(|&c| c == b'.');
        let (ip, fpart) = match p {
            Some(p) => (&raw[..p], &raw[p + 1..]),
            None => (raw, &raw[raw.len()..]),
        };
        let nd = ip.len() + fpart.len();
        let digit = |j: usize| if j < ip.len() { ip[j] } else { fpart[j - ip.len()] };
        let mut point = ip.len() as i32 + k;
        // digits padded with zeros at the end (point > nd) or the front
        let lead = if point < 0 { (-point) as usize } else { 0 };
        if point < 0 {
            point = 0;
        }
        let total = (nd + lead).max(point as usize);
        let get = |j: usize| -> u8 {
            if j < lead {
                b'0'
            } else if j - lead < nd {
                digit(j - lead)
            } else {
                b'0'
            }
        };
        let point = point as usize;
        // integer part without leading zeros ("0" if empty)
        let mut j0 = 0;
        while j0 < point && get(j0) == b'0' {
            j0 += 1;
        }
        if j0 == point {
            body.push(b'0');
        } else {
            for j in j0..point {
                body.push(get(j));
            }
        }
        body.push(b'.');
        for j in point..total {
            body.push(get(j));
        }
    }
    if body.over {
        return None;
    }
    if d == 0 && !body.bytes().ends_with(b".") && !body.bytes().contains(&b'.') {
        body.push(b'.');
    }
    let bb = body.bytes();
    let sl = bb.len() + neg as usize;
    let drop0 = sl > w && bb.starts_with(b"0.");
    let mut s = Buf::new();
    if neg {
        s.push(b'-');
    }
    for &c in if drop0 { &bb[1..] } else { bb } {
        s.push(c);
    }
    if s.over {
        return None;
    }
    Some(s)
}

pub fn fp(x: f64, w: usize, d: usize, k: i32) -> Text {
    Text::of(w, |dst| fp_into(x, d, k, dst))
}

/// Right-justify `s` into dst (stars if it does not fit).
#[inline]
fn rjust_into(s: &[u8], dst: &mut [u8]) {
    let w = dst.len();
    if s.len() > w {
        dst.fill(b'*');
    } else {
        dst[..w - s.len()].fill(b' ');
        dst[w - s.len()..].copy_from_slice(s);
    }
}

/// The digits of `kP,Fw.d`: the integer nearest to |x|*10**(d+k), where a
/// real product is sufficient to know it. The rounding error of the product
/// is below 2**-9 here; None if the exact value can be that near to a tie,
/// where the exact conversion must decide.
#[inline]
fn quick_digits(ax: f64, dd: i32) -> Option<u64> {
    const TEN: [f64; 13] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12];
    let p = ax * *TEN.get(usize::try_from(dd).ok()?)?;
    if !(p < 8_796_093_022_208.0) {
        return None; // 2**43
    }
    let q = p as u64;
    let r = p - q as f64;
    if (r - 0.5).abs() < 0.00390625 {
        return None;
    }
    Some(q + (r > 0.5) as u64)
}

/// `kP,Fw.d` into dst by `quick_digits`, for 0 < d < w; false (dst is not
/// changed) if it does not apply or the text does not fit.
#[inline]
fn quick_into(x: f64, d: usize, k: i32, dst: &mut [u8]) -> bool {
    let w = dst.len();
    if d == 0 || k < 0 || w > 20 {
        return false;
    }
    let Some(mut q) = quick_digits(x.abs(), d as i32 + k) else { return false };
    let mut t = [b' '; 20];
    let t = &mut t[..w];
    let mut j = w;
    // d decimals, the point, then the integer part (at least "0", which is
    // left out if there is no room for it)
    for n in 0.. {
        if n == d {
            if j == 0 {
                return false;
            }
            j -= 1;
            t[j] = b'.';
        }
        if n > d && q == 0 {
            break;
        }
        if j == 0 {
            if n == d && q == 0 && !x.is_sign_negative() {
                break;
            }
            return false;
        }
        j -= 1;
        t[j] = b'0' + (q % 10) as u8;
        q /= 10;
    }
    if x.is_sign_negative() {
        if j == 0 {
            // the sign takes the place of a "0" before the point
            if t[0] != b'0' || t[1] != b'.' {
                return false;
            }
        } else {
            j -= 1;
        }
        t[j] = b'-';
    }
    dst.copy_from_slice(t);
    true
}

/// `fp` written into dst (w = dst.len()) without a heap string.
pub fn fp_into(x: f64, d: usize, k: i32, dst: &mut [u8]) {
    if quick_into(x, d, k, dst) {
        return;
    }
    let w = dst.len();
    if !x.is_finite() {
        let r = fp_ref(x, w, d, k);
        dst.copy_from_slice(r.as_bytes());
        return;
    }
    match fp_core(x, w, d, k) {
        Some(s) => rjust_into(s.bytes(), dst),
        None => {
            let r = fp_ref(x, w, d, k);
            rjust_into(r.as_bytes(), dst)
        }
    }
}

/// `i` written into dst (w = dst.len()) without a heap string.
pub fn i_into(v: i32, dst: &mut [u8]) {
    let mut d = [0u8; 12];
    let mut n = 0;
    let mut u = (v as i64).unsigned_abs();
    loop {
        d[n] = b'0' + (u % 10) as u8;
        n += 1;
        u /= 10;
        if u == 0 {
            break;
        }
    }
    let mut s = [0u8; 12];
    let mut m = 0;
    if v < 0 {
        s[0] = b'-';
        m = 1;
    }
    for k in (0..n).rev() {
        s[m] = d[k];
        m += 1;
    }
    rjust_into(&s[..m], dst)
}

/// `Fw.d` (scale factor 0).
pub fn f(x: f64, w: usize, d: usize) -> Text {
    fp(x, w, d, 0)
}

/// `kP,Ew.d` with the default exponent field (gfortran). Same rules as
/// `ep_ref`, without heap strings.
pub fn ep(x: f64, w: usize, d: usize, k: i32) -> Text {
    use std::fmt::Write;
    let neg = x.is_sign_negative();
    let ax = x.abs();
    if !ax.is_finite() {
        return ep_ref(x, w, d, k).into();
    }
    let nsig: usize = if k > 0 { d + 1 } else { d };
    let mut mant = Buf::new();
    let mut e10: i32;
    if ax == 0.0 {
        e10 = 0;
    } else if let Some((q, k10)) = sci_digits(ax, nsig.saturating_sub(1) + 1) {
        let n = nsig.saturating_sub(1) + 1;
        let mut dg = [0u8; 20];
        let mut v = q;
        for j in (0..n).rev() {
            dg[j] = b'0' + (v % 10) as u8;
            v /= 10;
        }
        for &c in &dg[..n] {
            mant.push(c);
        }
        e10 = k10;
    } else {
        let mut raw = Buf::new();
        if write!(raw, "{:.*e}", nsig.saturating_sub(1), ax).is_err() {
            return ep_ref(x, w, d, k).into();
        }
        let r = raw.bytes();
        let p = r.iter().position(|&c| c == b'e').unwrap();
        for &c in &r[..p] {
            if c != b'.' {
                mant.push(c);
            }
        }
        let (eneg, ed) = if r[p + 1] == b'-' { (true, &r[p + 2..]) } else { (false, &r[p + 1..]) };
        let mut ev = 0i32;
        for &c in ed {
            ev = ev * 10 + (c - b'0') as i32;
        }
        e10 = if eneg { -ev } else { ev };
    }
    let mut body = Buf::new();
    if ax == 0.0 {
        e10 = 0;
        if k > 0 {
            let kk = k as usize;
            if kk > d + 1 {
                return ep_ref(x, w, d, k).into();
            }
            for _ in 0..kk {
                body.push(b'0');
            }
            body.push(b'.');
            for _ in 0..(d + 1 - kk) {
                body.push(b'0');
            }
        } else {
            body.push(b'0');
            body.push(b'.');
            for _ in 0..d {
                body.push(b'0');
            }
        }
    } else if k > 0 {
        let kk = k as usize;
        let m = mant.bytes();
        if kk > m.len() {
            return ep_ref(x, w, d, k).into();
        }
        for &c in &m[..kk] {
            body.push(c);
        }
        body.push(b'.');
        for &c in &m[kk..] {
            body.push(c);
        }
        e10 = e10 - (k - 1);
    } else {
        body.push(b'0');
        body.push(b'.');
        for &c in mant.bytes() {
            body.push(c);
        }
        e10 += 1;
    }
    let mut ex = Buf::new();
    let ae = e10.unsigned_abs();
    if ae <= 99 {
        ex.push(b'E');
        ex.push(if e10 < 0 { b'-' } else { b'+' });
        ex.push(b'0' + (ae / 10) as u8);
        ex.push(b'0' + (ae % 10) as u8);
    } else if ae <= 999 {
        ex.push(if e10 < 0 { b'-' } else { b'+' });
        ex.push(b'0' + (ae / 100) as u8);
        ex.push(b'0' + (ae / 10 % 10) as u8);
        ex.push(b'0' + (ae % 10) as u8);
    } else {
        return stars(w);
    }
    if body.over || mant.over {
        return ep_ref(x, w, d, k).into();
    }
    let bb = body.bytes();
    let sl = neg as usize + bb.len() + ex.n;
    let drop0 = sl > w && bb.starts_with(b"0.");
    let mut s = Buf::new();
    if neg {
        s.push(b'-');
    }
    for &c in if drop0 { &bb[1..] } else { bb } {
        s.push(c);
    }
    for &c in ex.bytes() {
        s.push(c);
    }
    if s.over {
        return ep_ref(x, w, d, k).into();
    }
    rjust_bytes(s.bytes(), w)
}

/// `Ew.d` (scale factor 0).
pub fn e(x: f64, w: usize, d: usize) -> Text {
    ep(x, w, d, 0)
}

/// `1P,Ew.d`, the common NJOY form.
pub fn e1p(x: f64, w: usize, d: usize) -> Text {
    ep(x, w, d, 1)
}

// Reference versions (the code before the allocation-free rewrite, checked
// against gfortran). The fast versions above fall back to them for fields
// longer than the stack buffer, and `examples/ffmt_check.rs` compares the two.

fn stars_ref(w: usize) -> String {
    "*".repeat(w)
}

fn rjust_ref(s: &str, w: usize) -> String {
    if s.len() > w {
        stars_ref(w)
    } else {
        format!("{:>w$}", s, w = w)
    }
}

/// `Iw`.
pub fn i_ref(v: i32, w: usize) -> String {
    rjust_ref(&v.to_string(), w)
}

/// `I0`.
pub fn i0_ref(v: i32) -> String {
    v.to_string()
}

/// `Aw` output of a string (Fortran semantics: if the string is longer than w,
/// the leftmost w characters are written; if shorter, it is right-justified).
pub fn a_ref(s: &str, w: usize) -> String {
    if s.chars().count() >= w {
        cut(s, w).to_string()
    } else {
        format!("{:>w$}", s, w = w)
    }
}

/// Shift the decimal point of a plain decimal string ("123.4567") right by k.
fn shift_point_ref(s: &str, k: i32) -> String {
    if k == 0 {
        return s.to_string();
    }
    let (ip, fp) = match s.find('.') {
        Some(p) => (&s[..p], &s[p + 1..]),
        None => (s, ""),
    };
    let mut digits: Vec<u8> = ip.bytes().chain(fp.bytes()).collect();
    let mut point = ip.len() as i32 + k;
    while point > digits.len() as i32 {
        digits.push(b'0');
    }
    while point < 0 {
        digits.insert(0, b'0');
        point += 1;
    }
    let point = point as usize;
    let mut ipart: String = String::from_utf8(digits[..point].to_vec()).unwrap();
    let fpart: String = String::from_utf8(digits[point..].to_vec()).unwrap();
    let trimmed = ipart.trim_start_matches('0').to_string();
    ipart = if trimmed.is_empty() { "0".to_string() } else { trimmed };
    if fpart.is_empty() {
        format!("{}.", ipart)
    } else {
        format!("{}.{}", ipart, fpart)
    }
}

/// gfortran output of Inf and NaN in an F or E field of width `w`
/// (libgfortran `build_infnan_string`). None for a finite value.
fn infnan(x: f64, w: usize) -> Option<String> {
    if x.is_finite() {
        return None;
    }
    if w < 3 {
        return Some("*".repeat(w));
    }
    if x.is_nan() {
        return Some(format!("{:>w$}", "NaN", w = w));
    }
    let neg = x < 0.0;
    if neg && w == 3 {
        return Some("*".repeat(w));
    }
    let word = if w >= 8 + neg as usize { "Infinity" } else { "Inf" };
    let t = if neg { format!("-{}", word) } else { word.to_string() };
    Some(format!("{:>w$}", t, w = w))
}

/// `kP,Fw.d`.
pub fn fp_ref(x: f64, w: usize, d: usize, k: i32) -> String {
    if let Some(s) = infnan(x, w) {
        return s;
    }
    let neg = x.is_sign_negative();
    let ax = x.abs();
    let dd = (d as i32 + k).max(0) as usize;
    let body = format!("{:.*}", dd, ax);
    let mut body = shift_point_ref(&body, k);
    if d == 0 && !body.ends_with('.') {
        // shift_point always leaves a point; with d=0 Rust gives no point.
        if !body.contains('.') {
            body.push('.');
        }
    }
    // gfortran prints a minus sign for negative values, including -0 and
    // values that round to zero.
    let sign = if neg { "-" } else { "" };
    let mut s = format!("{}{}", sign, body);
    if s.len() > w && body.starts_with("0.") {
        body = body[1..].to_string();
        s = format!("{}{}", sign, body);
    }
    rjust_ref(&s, w)
}

/// `Fw.d` (scale factor 0).
pub fn f_ref(x: f64, w: usize, d: usize) -> String {
    fp_ref(x, w, d, 0)
}

/// `kP,Ew.d` with the default exponent field (gfortran).
pub fn ep_ref(x: f64, w: usize, d: usize, k: i32) -> String {
    if let Some(s) = infnan(x, w) {
        return s;
    }
    let neg = x.is_sign_negative();
    let ax = x.abs();
    // number of significant digits
    let nsig: usize = if k > 0 { d + 1 } else { d };
    let (mant, mut e10) = if ax == 0.0 {
        ("0".repeat(nsig.max(1)), 0i32)
    } else {
        let s = format!("{:.*e}", nsig.saturating_sub(1), ax);
        let p = s.find('e').unwrap();
        let m: String = s[..p].chars().filter(|c| *c != '.').collect();
        let e: i32 = s[p + 1..].parse().unwrap();
        (m, e)
    };
    let body;
    if ax == 0.0 {
        e10 = 0;
        if k > 0 {
            let kk = k as usize;
            body = format!("{}.{}", &"0".repeat(kk), "0".repeat(d + 1 - kk));
        } else {
            body = format!("0.{}", "0".repeat(d));
        }
    } else if k > 0 {
        let kk = k as usize;
        body = format!("{}.{}", &mant[..kk], &mant[kk..]);
        e10 = e10 - (k - 1);
    } else {
        // k == 0: 0.dddd
        body = format!("0.{}", mant);
        e10 += 1;
    }
    let exp = if e10.abs() <= 99 {
        format!("E{}{:02}", if e10 < 0 { '-' } else { '+' }, e10.abs())
    } else if e10.abs() <= 999 {
        format!("{}{:03}", if e10 < 0 { '-' } else { '+' }, e10.abs())
    } else {
        return stars_ref(w);
    };
    let sign = if neg { "-" } else { "" };
    let mut s = format!("{}{}{}", sign, body, exp);
    if s.len() > w && body.starts_with("0.") {
        s = format!("{}{}{}", sign, &body[1..], exp);
    }
    rjust_ref(&s, w)
}

/// `Ew.d` (scale factor 0).
pub fn e_ref(x: f64, w: usize, d: usize) -> String {
    ep_ref(x, w, d, 0)
}

/// `1P,Ew.d`, the common NJOY form.
pub fn e1p_ref(x: f64, w: usize, d: usize) -> String {
    ep_ref(x, w, d, 1)
}

// ----------------------------------------------------------------- input --

/// Return bytes [start, start+w) of a record, padded with blanks.
pub fn field(rec: &[u8], start: usize, w: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(w);
    for j in start..start + w {
        v.push(if j < rec.len() { rec[j] } else { b' ' });
    }
    v
}

#[derive(Debug)]
pub struct ReadError(pub String);

/// A field of a record, blank padded (for the numeric fields of ENDF lines;
/// `field` is the heap version): the bytes of the record, or a copy if the
/// record ends before the field does.
pub enum Fixed<'a> {
    #[doc(hidden)]
    There(&'a [u8]),
    #[doc(hidden)]
    Padded([u8; 128], usize),
}

impl std::ops::Deref for Fixed<'_> {
    type Target = [u8];
    #[inline]
    fn deref(&self) -> &[u8] {
        match self {
            Fixed::There(b) => b,
            Fixed::Padded(b, n) => &b[..*n],
        }
    }
}

/// `field` without heap allocation (w <= 128).
#[inline]
pub fn fieldx(rec: &[u8], start: usize, w: usize) -> Fixed<'_> {
    match rec.get(start..start + w) {
        Some(b) => Fixed::There(b),
        None => padded(rec, start, w),
    }
}

#[cold]
fn padded(rec: &[u8], start: usize, w: usize) -> Fixed<'_> {
    assert!(w <= 128);
    let mut b = [b' '; 128];
    let rest = rec.get(start..).unwrap_or(&[]);
    b[..rest.len()].copy_from_slice(rest);
    Fixed::Padded(b, w)
}

/// `Iw` input (blank-null). Fast path for plain integers; anything else is
/// handed to `read_i_ref`, so results and error messages are the same.
pub fn read_i(fld: &[u8]) -> Result<i32, ReadError> {
    let mut neg = false;
    let mut v: i64 = 0;
    let mut nd = 0;
    let mut seen = false;
    for &c in fld {
        if c == b' ' || c == b'\t' {
            continue;
        }
        if !seen && (c == b'+' || c == b'-') {
            neg = c == b'-';
            seen = true;
            continue;
        }
        seen = true;
        if c.is_ascii_digit() && nd < 18 {
            v = v * 10 + (c - b'0') as i64;
            nd += 1;
        } else {
            return read_i_ref(fld);
        }
    }
    if !seen {
        return Ok(0);
    }
    if nd == 0 {
        return read_i_ref(fld);
    }
    Ok((if neg { -v } else { v }) as i32)
}

/// `Fw.d` / `Ew.d` input (blank-null). Builds the same decimal text as
/// `read_f_ref` on the stack and parses it the same way; any field that is
/// not a plain number goes to `read_f_ref`.
pub fn read_f(fld: &[u8], d: usize) -> Result<f64, ReadError> {
    let mut s = [0u8; 128];
    let mut n = 0;
    for &c in fld {
        if c != b' ' && c != b'\t' {
            if n == s.len() {
                return read_f_ref(fld, d);
            }
            s[n] = c;
            n += 1;
        }
    }
    let s = &s[..n];
    if s.is_empty() {
        return Ok(0.0);
    }
    let mut i = 0;
    let mut neg = false;
    if s[i] == b'+' || s[i] == b'-' {
        neg = s[i] == b'-';
        i += 1;
    }
    let ip0 = i;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    let ipart = &s[ip0..i];
    let mut seen_point = false;
    let mut fpart: &[u8] = &s[i..i];
    if i < s.len() && s[i] == b'.' {
        seen_point = true;
        i += 1;
        let f0 = i;
        while i < s.len() && s[i].is_ascii_digit() {
            i += 1;
        }
        fpart = &s[f0..i];
    }
    if ipart.is_empty() && fpart.is_empty() && !seen_point {
        return read_f_ref(fld, d);
    }
    let mut expo: i64 = 0;
    if i < s.len() {
        let c = s[i];
        let mut j = i;
        let letter = matches!(c, b'e' | b'E' | b'd' | b'D' | b'q' | b'Q');
        if letter {
            j += 1;
        }
        let mut eneg = false;
        if j < s.len() && (s[j] == b'+' || s[j] == b'-') {
            eneg = s[j] == b'-';
            j += 1;
        } else if !letter {
            return read_f_ref(fld, d);
        }
        if j >= s.len() || s.len() - j > 9 {
            return read_f_ref(fld, d);
        }
        let mut ev: i64 = 0;
        while j < s.len() {
            if !s[j].is_ascii_digit() {
                return read_f_ref(fld, d);
            }
            ev = ev * 10 + (s[j] - b'0') as i64;
            j += 1;
        }
        expo = if eneg { -ev } else { ev };
    }
    if !seen_point && d > 0 {
        expo -= d as i64;
    }
    // text: [-]ipart[.fpart]e<expo>, as read_f_ref builds it
    let mut t = [0u8; 200];
    let mut m = 0;
    if neg {
        t[m] = b'-';
        m += 1;
    }
    if ipart.is_empty() {
        t[m] = b'0';
        m += 1;
    } else {
        t[m..m + ipart.len()].copy_from_slice(ipart);
        m += ipart.len();
    }
    if !fpart.is_empty() {
        t[m] = b'.';
        m += 1;
        t[m..m + fpart.len()].copy_from_slice(fpart);
        m += fpart.len();
    }
    t[m] = b'e';
    m += 1;
    let mut ed = [0u8; 24];
    let mut ne = 0;
    let neg_e = expo < 0;
    let mut u = expo.unsigned_abs();
    loop {
        ed[ne] = b'0' + (u % 10) as u8;
        ne += 1;
        u /= 10;
        if u == 0 {
            break;
        }
    }
    if neg_e {
        t[m] = b'-';
        m += 1;
    }
    for k in (0..ne).rev() {
        t[m] = ed[k];
        m += 1;
    }
    match std::str::from_utf8(&t[..m]).ok().and_then(|x| x.parse::<f64>().ok()) {
        Some(v) => Ok(v),
        None => read_f_ref(fld, d),
    }
}

/// `Iw` input (blank-null).
pub fn read_i_ref(fld: &[u8]) -> Result<i32, ReadError> {
    let s: String = fld
        .iter()
        .filter(|c| **c != b' ' && **c != b'\t')
        .map(|c| *c as char)
        .collect();
    if s.is_empty() {
        return Ok(0);
    }
    let t = s.strip_prefix('+').unwrap_or(&s);
    t.parse::<i64>()
        .map(|v| v as i32)
        .map_err(|_| ReadError(format!("Bad value during integer read: '{}'", s)))
}

/// `Fw.d` / `Ew.d` input (blank-null), for the given d.
pub fn read_f_ref(fld: &[u8], d: usize) -> Result<f64, ReadError> {
    let s: Vec<u8> = fld
        .iter()
        .copied()
        .filter(|c| *c != b' ' && *c != b'\t')
        .collect();
    if s.is_empty() {
        return Ok(0.0);
    }
    let bad = || ReadError(format!("Bad value during floating point read: '{}'", String::from_utf8_lossy(fld)));
    let mut i = 0;
    let mut neg = false;
    if s[i] == b'+' || s[i] == b'-' {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut ipart = String::new();
    let mut fpart = String::new();
    let mut seen_point = false;
    let mut ndig = 0;
    while i < s.len() {
        let c = s[i];
        if c.is_ascii_digit() {
            if seen_point { fpart.push(c as char) } else { ipart.push(c as char) }
            ndig += 1;
            i += 1;
        } else if c == b'.' && !seen_point {
            seen_point = true;
            i += 1;
        } else {
            break;
        }
    }
    // gfortran accepts special values
    if ndig == 0 && !seen_point {
        let rest: String = s[i..].iter().map(|c| (*c as char).to_ascii_lowercase()).collect();
        if rest == "inf" || rest == "infinity" {
            return Ok(if neg { f64::NEG_INFINITY } else { f64::INFINITY });
        }
        if rest.starts_with("nan") {
            return Ok(f64::NAN);
        }
        return Err(bad());
    }
    let mut expo: i64 = 0;
    if i < s.len() {
        let c = s[i];
        let mut j = i;
        if matches!(c, b'e' | b'E' | b'd' | b'D' | b'q' | b'Q') {
            j += 1;
            if j >= s.len() {
                // gfortran treats a missing exponent after the letter as 0
                return Err(bad());
            }
        }
        let mut eneg = false;
        if j < s.len() && (s[j] == b'+' || s[j] == b'-') {
            eneg = s[j] == b'-';
            j += 1;
        } else if !matches!(c, b'e' | b'E' | b'd' | b'D' | b'q' | b'Q') {
            return Err(bad());
        }
        if j >= s.len() {
            return Err(bad());
        }
        let mut ev: i64 = 0;
        while j < s.len() {
            if !s[j].is_ascii_digit() {
                return Err(bad());
            }
            ev = ev.saturating_mul(10).saturating_add((s[j] - b'0') as i64);
            j += 1;
        }
        expo = if eneg { -ev } else { ev };
    } else {
        // no exponent
    }
    // implied decimal point
    if !seen_point && d > 0 {
        expo -= d as i64;
    }
    if ipart.is_empty() {
        ipart.push('0');
    }
    let txt = format!(
        "{}{}{}e{}",
        if neg { "-" } else { "" },
        ipart,
        if fpart.is_empty() { String::new() } else { format!(".{}", fpart) },
        expo
    );
    txt.parse::<f64>().map_err(|_| bad())
}

#[cfg(test)]
mod infnan_tests {
    use super::*;

    /// Values checked against gfortran 13 (-O0).
    #[test]
    fn inf_and_nan() {
        let inf = f64::INFINITY;
        assert_eq!(e1p(inf, 14, 4), "      Infinity");
        assert_eq!(e1p(inf, 8, 1), "Infinity");
        assert_eq!(e1p(-inf, 8, 1), "    -Inf");
        assert_eq!(e1p(-inf, 9, 1), "-Infinity");
        assert_eq!(e1p(-inf, 10, 1), " -Infinity");
        assert_eq!(f(inf, 9, 2), " Infinity");
        assert_eq!(f(-inf, 4, 1), "-Inf");
        assert_eq!(f(-inf, 3, 1), "***");
        assert_eq!(f(f64::NAN, 6, 1), "   NaN");
    }
}
