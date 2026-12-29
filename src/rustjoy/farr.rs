//! 1-based array views, so that ported code can keep the Fortran index
//! expressions unchanged: `a[k]` here is `a(k)` in the Fortran source.
//!
//! A Fortran actual argument `res(jnow)` passed to a dummy `a(*)` becomes
//! `res.at(jnow)`, a view whose element 1 is `res(jnow)`.

#![allow(dead_code)]

use std::ops::{Index, IndexMut};

/// Arrays from this number of bytes on are cleared by the system. (Most
/// arrays with a margin after them, `SLACK`, are larger.)
const LARGE: usize = 1 << 17;

/// A type whose value 0 has only zero bits, and which needs no drop.
///
/// # Safety
/// Memory of zero bytes must be valid values of the type.
pub(crate) unsafe trait Zero: Copy + Default {}
// SAFETY: numbers.
unsafe impl Zero for f64 {}
unsafe impl Zero for i32 {}
unsafe impl Zero for u32 {}

/// `vec![0; n]`. For a large n there is no write to each value: memory that
/// was in use before goes back to the system, which gives zeros at the first
/// use of a page. (The work arrays are as large as in the Fortran, and a run
/// uses only the first part of most.)
pub(crate) fn zeros<T: Zero>(n: usize) -> Vec<T> {
    // (valgrind does not know that the advice clears memory: `checked` builds
    // clear it here)
    if n * std::mem::size_of::<T>() < LARGE || cfg!(debug_assertions) {
        return vec![T::default(); n];
    }
    #[cfg(target_os = "linux")]
    {
        extern "C" {
            fn madvise(addr: *mut std::ffi::c_void, length: usize, advice: i32) -> i32;
        }
        const MADV_DONTNEED: i32 = 4;
        // (a multiple of each page size)
        const PAGE: usize = if cfg!(target_arch = "x86_64") { 1 << 12 } else { 1 << 16 };
        let mut v: Vec<T> = Vec::with_capacity(n);
        let start = v.as_mut_ptr().cast::<u8>();
        let bytes = n * std::mem::size_of::<T>();
        let from = start.align_offset(PAGE).min(bytes);
        let to = from + (bytes - from) / PAGE * PAGE;
        // SAFETY: the whole pages from..to are in this allocation, which
        // nothing else uses, and it is private memory of the process without
        // a file, so that they are zero after the advice; if it fails they
        // are cleared here. The other bytes are cleared too, and zero bytes
        // are values of the type.
        unsafe {
            if madvise(start.add(from).cast(), to - from, MADV_DONTNEED) != 0 {
                std::ptr::write_bytes(start.add(from), 0, to - from);
            }
            std::ptr::write_bytes(start, 0, from);
            std::ptr::write_bytes(start.add(to), 0, bytes - to);
            v.set_len(n);
        }
        v
    }
    #[cfg(not(target_os = "linux"))]
    vec![T::default(); n]
}

/// Say that the values of a work array are not set: the code sets each one
/// before it reads it, so there is no need to clear them. This does nothing,
/// but a build with debug assertions (`--profile checked`) sets them to NaN,
/// so that a read of an old value changes the results of the tests.
#[inline]
pub(crate) fn unset(v: &mut [f64]) {
    if cfg!(debug_assertions) {
        v.fill(f64::NAN);
    }
}

/// Owning 1-based real array (`real(kr),dimension(:),allocatable`).
#[derive(Clone, Default, Debug)]
pub struct RV(pub Vec<f64>);

impl RV {
    pub fn new(n: usize) -> Self {
        RV(zeros(n))
    }
    pub fn len(&self) -> i32 {
        self.0.len() as i32
    }
    /// View starting at Fortran index j.
    pub fn at(&mut self, j: i32) -> F<'_> {
        F(&mut self.0[(j - 1) as usize..])
    }
    pub fn all(&mut self) -> F<'_> {
        F(&mut self.0[..])
    }
}

impl Index<i32> for RV {
    type Output = f64;
    #[inline]
    fn index(&self, i: i32) -> &f64 {
        &self.0[(i - 1) as usize]
    }
}
impl IndexMut<i32> for RV {
    #[inline]
    fn index_mut(&mut self, i: i32) -> &mut f64 {
        &mut self.0[(i - 1) as usize]
    }
}

/// Owning 1-based integer array.
#[derive(Clone, Default, Debug)]
pub struct IV(pub Vec<i32>);

impl IV {
    pub fn new(n: usize) -> Self {
        IV(zeros(n))
    }
}
impl Index<i32> for IV {
    type Output = i32;
    #[inline]
    fn index(&self, i: i32) -> &i32 {
        &self.0[(i - 1) as usize]
    }
}
impl IndexMut<i32> for IV {
    #[inline]
    fn index_mut(&mut self, i: i32) -> &mut i32 {
        &mut self.0[(i - 1) as usize]
    }
}

/// Borrowed 1-based view (`real(kr)::a(*)`).
pub struct F<'a>(pub &'a mut [f64]);

impl<'a> F<'a> {
    pub fn at(&mut self, j: i32) -> F<'_> {
        F(&mut self.0[(j - 1) as usize..])
    }
    pub fn len(&self) -> i32 {
        self.0.len() as i32
    }
}

impl<'a> Index<i32> for F<'a> {
    type Output = f64;
    #[inline]
    fn index(&self, i: i32) -> &f64 {
        &self.0[(i - 1) as usize]
    }
}
impl<'a> IndexMut<i32> for F<'a> {
    #[inline]
    fn index_mut(&mut self, i: i32) -> &mut f64 {
        &mut self.0[(i - 1) as usize]
    }
}

/// Column-major 2-D real array with 1-based indices (`a(n1,n2)`).
#[derive(Clone, Default, Debug)]
pub struct RM {
    pub n1: usize,
    pub v: Vec<f64>,
}

impl RM {
    pub fn new(n1: usize, n2: usize) -> Self {
        RM { n1, v: zeros(n1 * n2) }
    }
    /// The column `a(1:n1,j)`.
    #[inline]
    pub fn col_mut(&mut self, j: i32) -> &mut [f64] {
        let o = (j - 1) as usize * self.n1;
        &mut self.v[o..o + self.n1]
    }
}
impl Index<(i32, i32)> for RM {
    type Output = f64;
    #[inline]
    fn index(&self, (i, j): (i32, i32)) -> &f64 {
        &self.v[(i - 1) as usize + (j - 1) as usize * self.n1]
    }
}
impl IndexMut<(i32, i32)> for RM {
    #[inline]
    fn index_mut(&mut self, (i, j): (i32, i32)) -> &mut f64 {
        &mut self.v[(i - 1) as usize + (j - 1) as usize * self.n1]
    }
}

/// Column-major 3-D real array with 1-based indices (`a(n1,n2,n3)`).
#[derive(Clone, Default, Debug)]
pub struct R3 {
    pub n1: usize,
    pub n2: usize,
    pub v: Vec<f64>,
}

impl R3 {
    pub fn new(n1: usize, n2: usize, n3: usize) -> Self {
        R3 { n1, n2, v: zeros(n1 * n2 * n3) }
    }
    pub fn empty() -> Self {
        R3 { n1: 0, n2: 0, v: Vec::new() }
    }
}
impl Index<(i32, i32, i32)> for R3 {
    type Output = f64;
    #[inline]
    fn index(&self, (i, j, k): (i32, i32, i32)) -> &f64 {
        &self.v[(i - 1) as usize + self.n1 * ((j - 1) as usize + self.n2 * (k - 1) as usize)]
    }
}
impl IndexMut<(i32, i32, i32)> for R3 {
    #[inline]
    fn index_mut(&mut self, (i, j, k): (i32, i32, i32)) -> &mut f64 {
        &mut self.v[(i - 1) as usize + self.n1 * ((j - 1) as usize + self.n2 * (k - 1) as usize)]
    }
}

/// Pack 4-character Hollerith text into the bytes of a real array, as a
/// Fortran `equivalence` of `character(4)::t(17)` with `real(kr)::r(17)` does:
/// the 68 characters occupy the first 68 bytes of the 136-byte array.
pub fn pack_text(text68: &[u8], r: &mut [f64]) {
    let mut bytes: Vec<u8> = Vec::with_capacity(r.len() * 8);
    for x in r.iter() {
        bytes.extend_from_slice(&x.to_le_bytes());
    }
    for (i, b) in text68.iter().enumerate() {
        bytes[i] = *b;
    }
    for (i, x) in r.iter_mut().enumerate() {
        *x = f64::from_le_bytes(bytes[8 * i..8 * i + 8].try_into().unwrap());
    }
}

/// The first 68 bytes of a 17-word real array, as text.
pub fn unpack_text(r: &[f64]) -> Vec<u8> {
    let mut bytes: Vec<u8> = Vec::with_capacity(136);
    for x in r.iter().take(17) {
        bytes.extend_from_slice(&x.to_le_bytes());
    }
    bytes.truncate(68);
    bytes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_large_array_is_zero_after_memory_was_used() {
        for n in [LARGE - 1, LARGE, LARGE + 1, 3 * LARGE + 777, 2_004_096] {
            for _ in 0..4 {
                let mut a = RV::new(n);
                assert_eq!(a.0.len(), n);
                assert!(a.0.iter().all(|x| x.to_bits() == 0));
                a.0.fill(1.0);
            }
        }
    }
}
