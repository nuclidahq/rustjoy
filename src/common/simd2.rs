//! Two `f64` values at a time (SSE2 on x86-64, NEON on arm64, plain code on
//! other processors), for the hot loops; and four at a time (AVX2), for the
//! loops that check first that the processor has it.
//!
//! IEEE add, subtract, multiply, divide and square root give the same bits
//! for each lane as the scalar operation. There is no fused multiply-add
//! here: a product is rounded before it is added, as in the Fortran. So a
//! loop that does the same operations on the same values in the same order
//! gives the same result, only faster (mostly because the processor does two
//! divisions or square roots in the time of one).

use std::ops::{Add, Div, Mul, Sub};

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;
#[cfg(target_arch = "aarch64")]
use std::arch::aarch64::*;

/// Two `f64` lanes.
#[derive(Clone, Copy)]
pub struct F2(
    #[cfg(target_arch = "x86_64")] __m128d,
    #[cfg(target_arch = "aarch64")] float64x2_t,
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))] [f64; 2],
);

/// `F2(op(a, b))` for each processor.
macro_rules! lanes {
    ($a:expr, $b:expr, $x86:ident, $arm:ident, $f:expr) => {{
        // SAFETY: SSE2 and NEON are always there on x86-64 and arm64.
        #[cfg(target_arch = "x86_64")]
        unsafe {
            F2($x86($a.0, $b.0))
        }
        #[cfg(target_arch = "aarch64")]
        unsafe {
            F2($arm($a.0, $b.0))
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        {
            let f: fn(f64, f64) -> f64 = $f;
            F2([f($a.0[0], $b.0[0]), f($a.0[1], $b.0[1])])
        }
    }};
}

macro_rules! op {
    ($tr:ident, $m:ident, $x86:ident, $arm:ident, $f:expr) => {
        impl $tr for F2 {
            type Output = F2;
            #[inline(always)]
            fn $m(self, o: F2) -> F2 {
                lanes!(self, o, $x86, $arm, $f)
            }
        }
    };
}

op!(Add, add, _mm_add_pd, vaddq_f64, |a, b| a + b);
op!(Sub, sub, _mm_sub_pd, vsubq_f64, |a, b| a - b);
op!(Mul, mul, _mm_mul_pd, vmulq_f64, |a, b| a * b);
op!(Div, div, _mm_div_pd, vdivq_f64, |a, b| a / b);

impl F2 {
    /// Lane 0 is `a`, lane 1 is `b`.
    #[inline(always)]
    pub fn new(a: f64, b: f64) -> F2 {
        F2::load(&[a, b])
    }

    /// `x` in both lanes.
    #[inline(always)]
    pub fn splat(x: f64) -> F2 {
        F2::new(x, x)
    }

    #[inline(always)]
    pub fn load(v: &[f64; 2]) -> F2 {
        // SAFETY: `v` is two readable f64; the loads need no alignment.
        #[cfg(target_arch = "x86_64")]
        unsafe {
            F2(_mm_loadu_pd(v.as_ptr()))
        }
        #[cfg(target_arch = "aarch64")]
        unsafe {
            F2(vld1q_f64(v.as_ptr()))
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        F2(*v)
    }

    /// `v[k]` and `v[k + 1]`.
    #[inline(always)]
    pub fn at(v: &[f64], k: usize) -> F2 {
        F2::load(v[k..k + 2].first_chunk().unwrap())
    }

    #[inline(always)]
    pub fn get(self) -> [f64; 2] {
        #[cfg(target_arch = "x86_64")]
        {
            let mut v = [0.0f64; 2];
            // SAFETY: `v` is two writable f64; the store needs no alignment.
            unsafe { _mm_storeu_pd(v.as_mut_ptr(), self.0) };
            v
        }
        #[cfg(target_arch = "aarch64")]
        {
            let mut v = [0.0f64; 2];
            // SAFETY: `v` is two writable f64.
            unsafe { vst1q_f64(v.as_mut_ptr(), self.0) };
            v
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        self.0
    }

    #[inline(always)]
    pub fn sqrt(self) -> F2 {
        // SAFETY: as in `lanes!`.
        #[cfg(target_arch = "x86_64")]
        unsafe {
            F2(_mm_sqrt_pd(self.0))
        }
        #[cfg(target_arch = "aarch64")]
        unsafe {
            F2(vsqrtq_f64(self.0))
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        F2([self.0[0].sqrt(), self.0[1].sqrt()])
    }

    /// Each lane of `self` where `keep` is true, else +0.
    #[inline(always)]
    pub fn only(self, keep: &[bool; 2]) -> F2 {
        let bits = keep.map(|k| f64::from_bits((k as u64).wrapping_neg()));
        #[cfg(target_arch = "x86_64")]
        // SAFETY: as in `lanes!`.
        unsafe {
            F2(_mm_and_pd(self.0, _mm_loadu_pd(bits.as_ptr())))
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let v = self.get();
            F2::new(
                f64::from_bits(v[0].to_bits() & bits[0].to_bits()),
                f64::from_bits(v[1].to_bits() & bits[1].to_bits()),
            )
        }
    }

    /// (lane 0 of `self`, lane 0 of `o`)
    #[inline(always)]
    pub fn lo(self, o: F2) -> F2 {
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        return lanes!(self, o, _mm_unpacklo_pd, vzip1q_f64, |a, _| a);
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        F2([self.0[0], o.0[0]])
    }

    /// (lane 1 of `self`, lane 1 of `o`)
    #[inline(always)]
    pub fn hi(self, o: F2) -> F2 {
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        return lanes!(self, o, _mm_unpackhi_pd, vzip2q_f64, |a, _| a);
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        F2([self.0[1], o.0[1]])
    }

    /// (lane 1 of `self`, lane 0 of `o`): the value before each lane of `o`
    /// when `self` holds the two values before `o`.
    #[inline(always)]
    pub fn shift_in(self, o: F2) -> F2 {
        #[cfg(target_arch = "x86_64")]
        // SAFETY: as in `lanes!`.
        unsafe {
            F2(_mm_shuffle_pd::<1>(self.0, o.0))
        }
        #[cfg(target_arch = "aarch64")]
        // SAFETY: as in `lanes!`.
        unsafe {
            F2(vextq_f64::<1>(self.0, o.0))
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        F2([self.0[1], o.0[0]])
    }
}

/// `N` lanes of `f64`, for a loop that is written once for `F2` and `F4`.
pub trait Lanes:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self>
{
    const N: usize;
    /// `x` in all the lanes.
    fn all(x: f64) -> Self;
    /// `v[k..k + N]`.
    fn up(v: &[f64], k: usize) -> Self;
    /// Set `v[k..k + N]`.
    fn put(self, v: &mut [f64], k: usize);
    /// `v[k]`, `v[k - 1]`, ... (N values).
    fn down(v: &[f64], k: usize) -> Self;
    /// The last lane.
    fn last(self) -> f64;
    /// The last lane of `self`, then the lanes of `o` without its last: the
    /// value before each lane of `o` when `self` holds the N values before.
    fn before(self, o: Self) -> Self;
    /// `sum + (a[0], b[0]) + (a[1], b[1]) + ...`, in this order.
    fn add_to(sum: F2, a: Self, b: Self) -> F2;
    /// The columns of the rows `r[0..N]`.
    fn columns(r: [&[f64; 4]; 4]) -> [Self; 4];
}

impl Lanes for F2 {
    const N: usize = 2;
    #[inline(always)]
    fn all(x: f64) -> F2 {
        F2::splat(x)
    }
    #[inline(always)]
    fn up(v: &[f64], k: usize) -> F2 {
        F2::at(v, k)
    }
    #[inline(always)]
    fn put(self, v: &mut [f64], k: usize) {
        v[k..k + 2].copy_from_slice(&self.get());
    }
    #[inline(always)]
    fn down(v: &[f64], k: usize) -> F2 {
        F2::new(v[k], v[k - 1])
    }
    #[inline(always)]
    fn last(self) -> f64 {
        self.get()[1]
    }
    #[inline(always)]
    fn before(self, o: F2) -> F2 {
        self.shift_in(o)
    }
    #[inline(always)]
    fn add_to(sum: F2, a: F2, b: F2) -> F2 {
        sum + a.lo(b) + a.hi(b)
    }
    #[inline(always)]
    fn columns(r: [&[f64; 4]; 4]) -> [F2; 4] {
        let half = |v: &[f64; 4], k: usize| F2::at(v, k);
        let (a, b) = (half(r[0], 0), half(r[1], 0));
        let (c, d) = (half(r[0], 2), half(r[1], 2));
        [a.lo(b), a.hi(b), c.lo(d), c.hi(d)]
    }
}

/// Four `f64` lanes. Use it only in a function with
/// `#[target_feature(enable = "avx2")]`, after a check that the processor
/// has AVX2 ([`has_f4`]).
#[cfg(target_arch = "x86_64")]
#[derive(Clone, Copy)]
pub struct F4(__m256d);

/// True if the processor can use `F4`.
#[cfg(target_arch = "x86_64")]
pub fn has_f4() -> bool {
    std::arch::is_x86_feature_detected!("avx2")
}

#[cfg(target_arch = "x86_64")]
macro_rules! op4 {
    ($tr:ident, $m:ident, $x86:ident) => {
        impl $tr for F4 {
            type Output = F4;
            #[inline(always)]
            fn $m(self, o: F4) -> F4 {
                // SAFETY: an F4 is used only where the processor has AVX2.
                unsafe { F4($x86(self.0, o.0)) }
            }
        }
    };
}
#[cfg(target_arch = "x86_64")]
op4!(Add, add, _mm256_add_pd);
#[cfg(target_arch = "x86_64")]
op4!(Sub, sub, _mm256_sub_pd);
#[cfg(target_arch = "x86_64")]
op4!(Mul, mul, _mm256_mul_pd);
#[cfg(target_arch = "x86_64")]
op4!(Div, div, _mm256_div_pd);

// SAFETY of the blocks below: an F4 is used only where the processor has
// AVX2, and the loads and stores use 4 values of a slice that has them.
#[cfg(target_arch = "x86_64")]
impl Lanes for F4 {
    const N: usize = 4;
    #[inline(always)]
    fn all(x: f64) -> F4 {
        unsafe { F4(_mm256_set1_pd(x)) }
    }
    #[inline(always)]
    fn up(v: &[f64], k: usize) -> F4 {
        unsafe { F4(_mm256_loadu_pd(v[k..k + 4].as_ptr())) }
    }
    #[inline(always)]
    fn put(self, v: &mut [f64], k: usize) {
        unsafe { _mm256_storeu_pd(v[k..k + 4].as_mut_ptr(), self.0) }
    }
    #[inline(always)]
    fn down(v: &[f64], k: usize) -> F4 {
        unsafe { F4(_mm256_permute4x64_pd::<0b00_01_10_11>(F4::up(v, k - 3).0)) }
    }
    #[inline(always)]
    fn last(self) -> f64 {
        unsafe { F2(_mm256_extractf128_pd::<1>(self.0)).get()[1] }
    }
    #[inline(always)]
    fn before(self, o: F4) -> F4 {
        unsafe {
            // (self[2], self[3], o[0], o[1]), then one lane on
            let m = _mm256_permute2f128_pd::<0x21>(self.0, o.0);
            F4(_mm256_shuffle_pd::<0b0101>(m, o.0))
        }
    }
    #[inline(always)]
    fn add_to(sum: F2, a: F4, b: F4) -> F2 {
        unsafe {
            let (l, h) = (_mm256_unpacklo_pd(a.0, b.0), _mm256_unpackhi_pd(a.0, b.0));
            sum + F2(_mm256_castpd256_pd128(l))
                + F2(_mm256_castpd256_pd128(h))
                + F2(_mm256_extractf128_pd::<1>(l))
                + F2(_mm256_extractf128_pd::<1>(h))
        }
    }
    #[inline(always)]
    fn columns(r: [&[f64; 4]; 4]) -> [F4; 4] {
        unsafe {
            let [a, b, c, d] = r.map(|r| _mm256_loadu_pd(r.as_ptr()));
            let (ab0, ab1) = (_mm256_unpacklo_pd(a, b), _mm256_unpackhi_pd(a, b));
            let (cd0, cd1) = (_mm256_unpacklo_pd(c, d), _mm256_unpackhi_pd(c, d));
            [
                F4(_mm256_permute2f128_pd::<0x20>(ab0, cd0)),
                F4(_mm256_permute2f128_pd::<0x20>(ab1, cd1)),
                F4(_mm256_permute2f128_pd::<0x31>(ab0, cd0)),
                F4(_mm256_permute2f128_pd::<0x31>(ab1, cd1)),
            ]
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each lane has the bits of the scalar operation, also for values
    /// that are not normal numbers.
    #[test]
    fn the_lanes_are_the_scalar_operations() {
        let special = [0.0, -0.0, 1.0, -1.5, 1e-310, 5e-324, 1e308, f64::INFINITY, f64::NEG_INFINITY, f64::NAN];
        let mut t = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = |i: usize| {
            t ^= t << 13;
            t ^= t >> 7;
            t ^= t << 17;
            match i % 3 {
                0 => special[(t % 10) as usize],
                1 => f64::from_bits(t),
                _ => (t >> 11) as f64 / (1u64 << 53) as f64 - 0.5,
            }
        };
        let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
        for i in 0..200_000 {
            let (a, b) = ([next(i), next(i + 1)], [next(i / 3), next(i / 3 + 2)]);
            let (x, y) = (F2::load(&a), F2::load(&b));
            let r = [(x + y).get(), (x - y).get(), (x * y).get(), (x / y).get(), x.sqrt().get()];
            for q in 0..2 {
                let s = [a[q] + b[q], a[q] - b[q], a[q] * b[q], a[q] / b[q], a[q].sqrt()];
                for (k, v) in s.iter().enumerate() {
                    assert!(same(r[k][q], *v), "op {} of {:e} {:e}: {:e} {:e}", k, a[q], b[q], r[k][q], v);
                }
            }
        }
    }

    /// The lanes of `v`, through `add_to` (which gives the partial sums).
    fn list<V: Lanes>(v: V) -> Vec<f64> {
        // v.before(v) moves the lanes one on: the last lane is lane N-1, N-2, ...
        let mut out = vec![0.0; V::N];
        let mut w = v;
        for k in (0..V::N).rev() {
            out[k] = w.last();
            w = w.before(w);
        }
        out
    }

    fn check_lanes<V: Lanes>() {
        let v: Vec<f64> = (0..16).map(|i| i as f64).collect();
        let n = V::N;
        assert_eq!(list(V::up(&v, 5)), v[5..5 + n]);
        assert_eq!(list(V::down(&v, 9)), (0..n).map(|k| 9.0 - k as f64).collect::<Vec<_>>());
        assert_eq!(list(V::all(3.0)), vec![3.0; n]);
        let b = V::up(&v, 0).before(V::up(&v, n));
        assert_eq!(list(b), v[n - 1..2 * n - 1]);
        let (a, b) = (V::up(&v, 2), V::up(&v, 7));
        assert_eq!(list(a + b), (0..n).map(|k| v[2 + k] + v[7 + k]).collect::<Vec<_>>());
        assert_eq!(list(a - b), vec![-5.0; n]);
        assert_eq!(list(a * b), (0..n).map(|k| v[2 + k] * v[7 + k]).collect::<Vec<_>>());
        // the order of the additions changes the last bits of these sums
        let w: Vec<f64> = (0..16).map(|i| 0.1 * 7f64.powi(i % 5) * if i % 3 == 0 { -1.0 } else { 1.0 }).collect();
        let (mut s, mut t) = (0.3f64, 0.7f64);
        for k in 0..n {
            s += w[k];
            t += w[8 + k];
        }
        assert_eq!(V::add_to(F2::new(0.3, 0.7), V::up(&w, 0), V::up(&w, 8)).get(), [s, t]);
        let r: [[f64; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|j| (10 * i + j) as f64));
        let c = V::columns([&r[0], &r[1], &r[2], &r[3]]);
        for (j, c) in c.into_iter().enumerate() {
            assert_eq!(list(c), (0..n).map(|i| r[i][j]).collect::<Vec<_>>());
        }
    }

    #[test]
    fn two_and_four_lanes_do_the_same() {
        check_lanes::<F2>();
        #[cfg(target_arch = "x86_64")]
        if has_f4() {
            check_lanes::<F4>();
        }
    }

    #[test]
    fn the_lanes_move() {
        let (x, y) = (F2::new(1.0, 2.0), F2::new(3.0, 4.0));
        assert_eq!(x.lo(y).get(), [1.0, 3.0]);
        assert_eq!(x.hi(y).get(), [2.0, 4.0]);
        assert_eq!(x.shift_in(y).get(), [2.0, 3.0]);
        assert_eq!(F2::splat(5.0).get(), [5.0, 5.0]);
        assert_eq!(F2::at(&[1.0, 2.0, 3.0], 1).get(), [2.0, 3.0]);
    }
}
